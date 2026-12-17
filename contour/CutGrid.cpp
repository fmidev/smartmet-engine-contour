#include "CutGrid.h"
#include <gis/Box.h>
#include <gis/CoordinateMatrix.h>
#include <gis/CoordinateMatrixAnalysis.h>
#include <gis/CoordinateTransformation.h>
#include <gis/SpatialReference.h>
#include <macgyver/Exception.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
namespace
{
// ----------------------------------------------------------------------
/*!
 * \brief Where the cut is in the cell from column shift-1 to column shift
 *
 * Returns the fractions of the cell at the eastern and at the western edge of the map, or
 * nothing if the cut cannot be located. The columns of the grid are taken to be meridians at
 * regular intervals, the cut is at the same fraction of the cell on all rows. The meridians
 * are found on the middle row of the grid, since the rows at the poles may be distorted, from
 * the columns next to the cell, since the columns of the cell may be at the very edges of the
 * map, where the inverse projection may fail.
 *
 * A map whose projection jumps between the two columns ends at the meridian of the jump. The
 * cut is then at the same place at both edges, and the parts of the cell at the edges of the
 * map end at the meridian.
 *
 * The projection does not jump between the columns if the coordinates have been moved by the
 * width of the globe to show the other side of the globe, or if the coordinates are already
 * geographic. The map is then cylindrical, and the globe continues beyond its edges: the cell
 * is contoured whole at both edges, and the parts outside the map are clipped away later.
 */
// ----------------------------------------------------------------------

std::optional<std::pair<double, double>> locate_cut(const Trax::Grid& theGrid,
                                                    const Fmi::CoordinateMatrix& theCoordinates,
                                                    const Fmi::SpatialReference& theCRS)
{
  const auto w = static_cast<long>(theGrid.width());
  const auto h = static_cast<long>(theGrid.height());
  const auto b = static_cast<long>(theGrid.shift());
  const auto a = b - 1;

  if (w < 4 || h < 2 || a < 0 || b >= w || theCRS.get() == nullptr ||
      theCoordinates.width() != theGrid.width() || theCoordinates.height() != theGrid.height())
    return {};

  // The columns before and after the cell. The last column of a grid around the globe repeats
  // the first one.

  const auto before = (a > 0 ? a - 1 : w - 2);
  const auto after = (b < w - 1 ? b + 1 : 1);
  const auto j = h / 2;

  double lon1 = theCoordinates.x(before, j);
  double lat1 = theCoordinates.y(before, j);
  double lon2 = theCoordinates.x(after, j);
  double lat2 = theCoordinates.y(after, j);

  const Fmi::CoordinateTransformation inverse(theCRS, "WGS84");
  if (!inverse.transform(lon1, lat1) || !inverse.transform(lon2, lat2))
    return {};

  // The columns are three steps apart, the columns must go eastwards

  auto span = lon2 - lon1;
  span -= 360 * std::floor(span / 360);
  const auto step = span / 3;
  if (!(step > 0 && step < 90))
    return {};

  // Project the meridians from column shift-1 (t=0) to column shift (t=1) into the map

  const auto lon = lon1 + step;
  const Fmi::CoordinateTransformation forward("WGS84", theCRS);

  const auto project = [&forward, lon, lat1, step](double t)
  {
    double x = lon + t * step;
    double y = lat1;
    forward.transform(x, y);
    return std::make_pair(x, y);
  };

  const auto distance = [](const std::pair<double, double>& p, const std::pair<double, double>& q)
  { return std::hypot(p.first - q.first, p.second - q.second); };

  // Points safely on both sides of the cell
  const auto p1 = project(-0.5);
  const auto p2 = project(1.5);
  const auto jump =
      std::hypot(theGrid.x(a, j) - theGrid.x(b, j), theGrid.y(a, j) - theGrid.y(b, j));

  if (!std::isfinite(distance(p1, p2)) || !std::isfinite(jump))
    return {};

  if (distance(p1, p2) < jump / 2)
    return std::make_pair(1.0, 0.0);

  // Bisect the meridian where the projection jumps

  double t1 = 0;
  double t2 = 1;
  for (int iteration = 0; iteration < 60 && t2 - t1 > 1e-12; iteration++)
  {
    const auto t = (t1 + t2) / 2;
    const auto p = project(t);
    if (distance(p, p1) < distance(p, p2))
      t1 = t;
    else
      t2 = t;
  }

  // The cut at a column leaves no cell on one side of it

  auto t = (t1 + t2) / 2;
  if (t < 1e-9)
    t = 0;
  else if (t > 1 - 1e-9)
    t = 1;

  return std::make_pair(t, t);
}

// ----------------------------------------------------------------------
/*!
 * \brief The value at the given fraction of the way from the first value to the second one
 *
 * The values are interpolated the way the contours are interpolated along the edges of the
 * cells.
 */
// ----------------------------------------------------------------------

float interpolate(float z1, float z2, double t, Trax::InterpolationType theInterpolation)
{
  if (t <= 0)
    return z1;
  if (t >= 1)
    return z2;
  if (theInterpolation == Trax::InterpolationType::Logarithmic && z1 > -1 && z2 > -1)
    return static_cast<float>(std::expm1(std::log1p(z1) + t * (std::log1p(z2) - std::log1p(z1))));
  return static_cast<float>(z1 + t * (z2 - z1));
}

// ----------------------------------------------------------------------
/*!
 * \brief Does the cell overlap the clipping box
 *
 * Missing coordinates are taken to overlap, as in the mask of the other cells.
 */
// ----------------------------------------------------------------------

bool overlaps(double vmin, double vmax, double v1, double v2, double v3, double v4)
{
  if (v1 > vmax && v2 > vmax && v3 > vmax && v4 > vmax)
    return false;
  return !(v1 < vmin && v2 < vmin && v3 < vmin && v4 < vmin);
}

// ----------------------------------------------------------------------
/*!
 * \brief The valid cells between two columns of coordinates
 *
 * The cells are tested as the other cells of the grid are: they must be valid, and clockwise
 * as the cells of a grid which has been flipped when needed.
 */
// ----------------------------------------------------------------------

std::vector<bool> valid_cells(const std::vector<double>& x1,
                              const std::vector<double>& y1,
                              const std::vector<double>& x2,
                              const std::vector<double>& y2)
{
  const auto h = x1.size();

  Fmi::CoordinateMatrix coords(2, h);
  for (auto j = 0UL; j < h; j++)
  {
    coords.set(0, j, x1[j], y1[j]);
    coords.set(1, j, x2[j], y2[j]);
  }

  const auto analysis = Fmi::analysis(coords);

  std::vector<bool> cells(h - 1, false);
  for (auto j = 0UL; j < h - 1; j++)
    cells[j] = analysis.valid(0, j) && analysis.clockwise(0, j);

  return cells;
}

// ----------------------------------------------------------------------
/*!
 * \brief The cells between two columns of coordinates which overlap the clipping box
 */
// ----------------------------------------------------------------------

std::vector<bool> overlapping_cells(const std::vector<double>& x1,
                                    const std::vector<double>& y1,
                                    const std::vector<double>& x2,
                                    const std::vector<double>& y2,
                                    const Fmi::Box& theClipBox)
{
  const auto h = x1.size();

  std::vector<bool> cells(h - 1, false);
  for (auto j = 0UL; j < h - 1; j++)
    cells[j] = overlaps(theClipBox.xmin(), theClipBox.xmax(), x1[j], x1[j + 1], x2[j + 1], x2[j]) &&
               overlaps(theClipBox.ymin(), theClipBox.ymax(), y1[j], y1[j + 1], y2[j + 1], y2[j]);

  return cells;
}

}  // namespace

CutGrid::~CutGrid() = default;

std::shared_ptr<const Trax::Grid> CutGrid::create(const std::shared_ptr<const Trax::Grid>& theGrid,
                                                  const Fmi::CoordinateMatrix& theCoordinates,
                                                  const Fmi::SpatialReference& theCRS,
                                                  const Fmi::Box& theClipBox,
                                                  bool all_valid,
                                                  Trax::InterpolationType theInterpolation)
{
  try
  {
    const auto cut = locate_cut(*theGrid, theCoordinates, theCRS);
    if (!cut)
      return theGrid;

    return std::make_shared<CutGrid>(
        theGrid, cut->first, cut->second, theClipBox, all_valid, theInterpolation);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

CutGrid::CutGrid(std::shared_ptr<const Trax::Grid> theGrid,
                 double theEastCut,
                 double theWestCut,
                 const Fmi::Box& theClipBox,
                 bool all_valid,
                 Trax::InterpolationType theInterpolation)
    : itsGrid(std::move(theGrid)),
      itsShift(static_cast<long>(itsGrid->shift())),
      itsWidth(itsGrid->width() + 2),
      itsHeight(itsGrid->height())
{
  try
  {
    const auto w = static_cast<long>(itsGrid->width());
    const auto h = static_cast<long>(itsHeight);

    if (itsShift < 1 || itsShift >= w || h < 2)
      throw Fmi::Exception(BCP, "Cannot cut a grid at its edge");

    // The columns before and after the jump, and their neighbours along the globe. The last
    // column of a grid around the globe repeats the first one.

    const auto a = itsShift - 1;
    const auto b = itsShift;
    const auto before_a = (a > 0 ? a - 1 : w - 2);
    const auto after_b = (b < w - 1 ? b + 1 : 1);

    // The columns of the cell at the jump: the rows of the grid continue beyond the jump to
    // the columns of the whole cell at both edges, and the edges of the map are in between

    std::vector<double> ax(h);
    std::vector<double> ay(h);
    std::vector<double> bx(h);
    std::vector<double> by(h);
    std::vector<double> east_x(h);
    std::vector<double> east_y(h);
    std::vector<double> west_x(h);
    std::vector<double> west_y(h);

    itsEast.x.resize(h);
    itsEast.y.resize(h);
    itsEast.values.resize(h);
    itsWest.x.resize(h);
    itsWest.y.resize(h);
    itsWest.values.resize(h);

    for (long j = 0; j < h; j++)
    {
      ax[j] = itsGrid->x(a, j);
      ay[j] = itsGrid->y(a, j);
      bx[j] = itsGrid->x(b, j);
      by[j] = itsGrid->y(b, j);

      east_x[j] = 2 * ax[j] - itsGrid->x(before_a, j);
      east_y[j] = 2 * ay[j] - itsGrid->y(before_a, j);
      west_x[j] = 2 * bx[j] - itsGrid->x(after_b, j);
      west_y[j] = 2 * by[j] - itsGrid->y(after_b, j);

      itsEast.x[j] = ax[j] + theEastCut * (east_x[j] - ax[j]);
      itsEast.y[j] = ay[j] + theEastCut * (east_y[j] - ay[j]);
      itsWest.x[j] = west_x[j] + theWestCut * (bx[j] - west_x[j]);
      itsWest.y[j] = west_y[j] + theWestCut * (by[j] - west_y[j]);

      const auto za = (*itsGrid)(a, j);
      const auto zb = (*itsGrid)(b, j);
      itsEast.values[j] = interpolate(za, zb, theEastCut, theInterpolation);
      itsWest.values[j] = interpolate(za, zb, theWestCut, theInterpolation);
    }

    // The whole cell must be valid as the other cells of the grid. A cut near a column leaves
    // a thin part of the cell, which would not pass the tests itself, and a cut at a column
    // leaves nothing. The part of the cell must overlap the clipping box.

    itsEast.cells.resize(h - 1, false);
    itsWest.cells.resize(h - 1, false);

    if (theEastCut > 0)
    {
      const auto valid = valid_cells(ax, ay, east_x, east_y);
      const auto overlap = overlapping_cells(ax, ay, itsEast.x, itsEast.y, theClipBox);
      for (long j = 0; j < h - 1; j++)
        itsEast.cells[j] = valid[j] && (all_valid || overlap[j]);
    }

    if (theWestCut < 1)
    {
      const auto valid = valid_cells(west_x, west_y, bx, by);
      const auto overlap = overlapping_cells(itsWest.x, itsWest.y, bx, by, theClipBox);
      for (long j = 0; j < h - 1; j++)
        itsWest.cells[j] = valid[j] && (all_valid || overlap[j]);
    }

    // The cells to be contoured: the cells of the grid in their new columns, and the cells at
    // the edges

    auto imin = std::numeric_limits<long>::max();
    auto jmin = std::numeric_limits<long>::max();
    auto imax = std::numeric_limits<long>::min();
    auto jmax = std::numeric_limits<long>::min();

    const auto include = [&](long i, long j)
    {
      imin = std::min(imin, i);
      imax = std::max(imax, i);
      jmin = std::min(jmin, j);
      jmax = std::max(jmax, j);
    };

    const auto box = itsGrid->bbox();
    if (box[0] <= box[2] && box[1] <= box[3])
    {
      const auto column = [this](long i) { return (i < itsShift ? i : i + 2); };
      include(column(box[0]), box[1]);
      include(column(box[2]), box[3]);
    }

    for (long j = 0; j < h - 1; j++)
    {
      if (itsEast.cells[j])
        include(itsShift - 1, j);
      if (itsWest.cells[j])
        include(itsShift + 1, j);
    }

    if (imin <= imax)
      itsBBox = {imin, jmin, imax, jmax};
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

double CutGrid::x(long i, long j) const
{
  if (i < itsShift)
    return itsGrid->x(i, j);
  if (i == itsShift)
    return itsEast.x[j];
  if (i == itsShift + 1)
    return itsWest.x[j];
  return itsGrid->x(i - 2, j);
}

double CutGrid::y(long i, long j) const
{
  if (i < itsShift)
    return itsGrid->y(i, j);
  if (i == itsShift)
    return itsEast.y[j];
  if (i == itsShift + 1)
    return itsWest.y[j];
  return itsGrid->y(i - 2, j);
}

float CutGrid::operator()(long i, long j) const
{
  if (i < itsShift)
    return (*itsGrid)(i, j);
  if (i == itsShift)
    return itsEast.values[j];
  if (i == itsShift + 1)
    return itsWest.values[j];
  return (*itsGrid)(i - 2, j);
}

void CutGrid::set(long /* i */, long /* j */, float /* z */)
{
  throw Fmi::Exception(BCP, "CutGrid is read only");
}

bool CutGrid::valid(long i, long j) const
{
  if (i < itsShift - 1)
    return itsGrid->valid(i, j);
  if (i == itsShift - 1)
    return itsEast.cells[j];
  if (i == itsShift)
    return false;  // the jump
  if (i == itsShift + 1)
    return itsWest.cells[j];
  return itsGrid->valid(i - 2, j);
}

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet
