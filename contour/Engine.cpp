// ======================================================================
/*!
 * \brief Implementation details for the Contour engine
 */
// ======================================================================

#include "Engine.h"
#include "BaseGrid.h"
#include "Config.h"
#include "CutGrid.h"
#include "Options.h"
#include "PaddedGrid.h"
#include "ShiftedGrid.h"
#include <geos/geom/GeometryFactory.h>
#include <geos/io/WKBWriter.h>
#include <gis/BBox.h>
#include <gis/BoolMatrix.h>
#include <gis/Box.h>
#include <gis/CoordinateMatrix.h>
#include <gis/CoordinateMatrixAnalysis.h>
#include <gis/CoordinateTransformation.h>
#include <gis/EPSGInfo.h>
#include <gis/OGR.h>
#include <macgyver/Cache.h>
#include <macgyver/Cancellation.h>
#include <macgyver/DateTime.h>
#include <macgyver/Exception.h>
#include <macgyver/Hash.h>
#include <macgyver/StringConversion.h>
#include <newbase/NFmiDataMatrix.h>
#include <newbase/NFmiFastQueryInfo.h>
#include <newbase/NFmiGlobals.h>
#include <newbase/NFmiLevel.h>
#include <newbase/NFmiLocation.h>
#include <newbase/NFmiPoint.h>
#include <spine/Parameter.h>
#include <trax/Contour.h>
#include <trax/GeometryCollection.h>
#include <trax/Geos.h>
#include <trax/IsobandLimits.h>
#include <trax/IsolineValues.h>
#include <trax/OGR.h>
#include <trax/SmoothOptions.h>
#include <trax/Smoother.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cpl_error.h>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <ogr_core.h>
#include <ogr_geometry.h>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

namespace Trax
{
class Grid;
enum class InterpolationType : std::uint8_t;
}  // namespace Trax

using GeometryPtr = std::shared_ptr<geos::geom::Geometry>;

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
// Row bounds depend only on the projected grid. Share their lifetime and
// cache key with its winding and validity analysis across all tile masks.
struct GridAnalysis : Fmi::CoordinateAnalysis
{
  std::vector<double> row_ymin;
  std::vector<double> row_ymax;

  explicit GridAnalysis(const Fmi::CoordinateMatrix &theCoordinates)
      : Fmi::CoordinateAnalysis(Fmi::analysis(theCoordinates)),
        row_ymin(theCoordinates.height()),
        row_ymax(theCoordinates.height())
  {
    const auto nx = theCoordinates.width();
    const auto ny = theCoordinates.height();
    // Y-range of each coordinate row
    const auto inf = std::numeric_limits<double>::infinity();
    for (auto j = 0UL; j < ny; j++)
    {
      auto lo = inf;
      auto hi = -inf;
      for (auto i = 0UL; i < nx; i++)
      {
        const auto y = theCoordinates.y(i, j);
        if (std::isnan(y))
        {
          lo = -inf;  // never reject a row with missing coordinates
          hi = inf;
          break;
        }
        lo = std::min(lo, y);
        hi = std::max(hi, y);
      }
      row_ymin[j] = lo;
      row_ymax[j] = hi;
    }
  }
};

// Contourers

class Engine::Impl
{
 public:
  explicit Impl(std::string theFileName);
  Impl() = delete;

  void init();

  // Produce vector of OGR contours for the given spatial reference

  std::vector<OGRGeometryPtr> contour(std::size_t theDataHash,
                                      const Fmi::SpatialReference &theOutputCRS,
                                      const NFmiDataMatrix<float> &theMatrix,
                                      const Fmi::CoordinateMatrix &theCoordinates,
                                      const Options &theOptions) const;

  std::vector<OGRGeometryPtr> contour(std::size_t theDataHash,
                                      const Fmi::SpatialReference &theOutputCRS,
                                      const NFmiDataMatrix<float> &theMatrix,
                                      const Fmi::CoordinateMatrix &theCoordinates,
                                      const Fmi::Box &theClipBox,
                                      const Options &theOptions) const;

  std::vector<OGRGeometryPtr> contour(std::size_t theDataHash,
                                      const Fmi::SpatialReference &theOutputCRS,
                                      const NFmiDataMatrix<float> &theMatrix,
                                      const Fmi::CoordinateMatrix &theCoordinates,
                                      const Fmi::Box &theClipBox,
                                      bool all_valid,
                                      Options theOptions) const;

  // Produce an OGR crossection for the given data
  std::vector<OGRGeometryPtr> crossection(NFmiFastQueryInfo &theQInfo,
                                          const Options &theOptions,
                                          const std::optional<Spine::Parameter> &theZParameter,
                                          double theLon1,
                                          double theLat1,
                                          double theLon2,
                                          double theLat2,
                                          std::size_t theSteps);

  CacheReportingStruct getCacheSizes();
  void clearCache();
  void preloadAnalysis(const Fmi::CoordinateMatrix &coordinates,
                       const Fmi::SpatialReference &crs) const
  {
    const auto hash = coordinates.hashValue();
    if (hash != Fmi::bad_hash)
      get_analysis(hash, coordinates, crs);
  }
  Fmi::Cache::CacheStatistics getCacheStats() const;

 private:
  std::string itsConfigFile;
  std::unique_ptr<Config> itsConfig;  // ptr for delayed initialization

  geos::geom::GeometryFactory::Ptr itsGeomFactory;

  // Cached contours

  using GeometryCache = Fmi::Cache::Cache<std::size_t, OGRGeometryPtr>;
  mutable GeometryCache itsContourCache;

  // Cached grid analyses

  using CoordinateAnalysisPtr = std::shared_ptr<GridAnalysis>;
  struct AnalysisEntry
  {
    std::once_flag ready;
    CoordinateAnalysisPtr result;
  };
  using AnalysisCache = Fmi::Cache::Cache<std::size_t, std::shared_ptr<AnalysisEntry>>;
  mutable std::mutex itsAnalysisMutex;
  mutable AnalysisCache itsAnalysisCache;

  CoordinateAnalysisPtr get_analysis(std::size_t theCoordinatesHash,
                                     const Fmi::CoordinateMatrix &theCoordinates,
                                     const Fmi::SpatialReference &theOutputCRS) const;

  // Cached masks of the cells to be contoured. The capacity of this cache is
  // measured in bytes, since the size of a mask depends on the grid size.

  using ValidCellsPtr = std::shared_ptr<const Fmi::BoolMatrix>;

  struct ValidCellsSizeFunction
  {
    static std::size_t getSize(const ValidCellsPtr &theMask)
    {
      if (!theMask)
        return 1;
      return sizeof(Fmi::BoolMatrix) + 8 * ((theMask->size() + 63) / 64);
    }
  };

  using ValidCellsCache = Fmi::Cache::Cache<std::size_t, ValidCellsPtr, ValidCellsSizeFunction>;
  mutable ValidCellsCache itsValidCellsCache;

  ValidCellsPtr get_valid_cells(std::size_t theCoordinatesHash,
                                const Fmi::SpatialReference &theOutputCRS,
                                const Fmi::CoordinateMatrix &theCoordinates,
                                const GridAnalysis &theAnalysis,
                                const Fmi::Box &theClipBox,
                                bool all_valid) const;

  GeometryPtr internal_isoline(const Trax::Grid &data,
                               double isovalue,
                               Trax::InterpolationType interpolation) const;

  GeometryPtr internal_isoband(const Trax::Grid &data,
                               const std::optional<double> &lolimit,
                               const std::optional<double> &hilimit,
                               Trax::InterpolationType interpolation) const;

  // Effective number of row-bands for a contouring request: the per-request override if set,
  // otherwise the configured default, always clamped to [1, number of cores].
  int effective_threads(const std::optional<int> &theOverride) const;
};

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet

// IMPLEMENTATION DETAILS

namespace
{
// ----------------------------------------------------------------------
/*!
 * \brief Utility class for extrapolation
 */
// ----------------------------------------------------------------------

class Extrapolation
{
 public:
  bool ok() const { return count > 0; }
  float result() const { return sum / count; }
  void operator()(float value)
  {
    if (!std::isnan(value))
    {
      sum += value;
      ++count;
    }
  }

 private:
  float sum = 0;
  int count = 0;
};

// ----------------------------------------------------------------------
/*!
 * \brief Extrapolate data.
 *
 * This is typically used to expand the data a bit when it covers for example
 * only land areas, but visualization would leave gaps between the data and the
 * shoreline.
 */
// ----------------------------------------------------------------------

void extrapolate(const std::unique_ptr<NFmiDataMatrix<float>> &theValues, int theAmount)
{
  if (theAmount <= 0)
    return;

  if (!theValues)
    throw Fmi::Exception(BCP, "Cannot extrapolate an empty matrix");

  auto &values = *theValues;

  const auto nan = std::numeric_limits<float>::quiet_NaN();

  auto tmp = values;
  for (int k = 0; k < theAmount; k++)
  {
    for (unsigned int j = 0; j < values.NY(); j++)
      for (unsigned int i = 0; i < values.NX(); i++)
      {
        if (std::isnan(tmp[i][j]))
        {
          Extrapolation ext;
          ext(values.At(i - 1, j, nan));
          ext(values.At(i + 1, j, nan));
          ext(values.At(i, j - 1, nan));
          ext(values.At(i, j + 1, nan));
          if (!ext.ok())
          {
            ext(values.At(i - 1, j - 1, nan));
            ext(values.At(i - 1, j + 1, nan));
            ext(values.At(i + 1, j - 1, nan));
            ext(values.At(i + 1, j + 1, nan));
          }
          if (ext.ok())
            tmp[i][j] = ext.result();
        }
      }

    std::swap(tmp, values);
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Flip values
 */
// ----------------------------------------------------------------------

void flip(NFmiDataMatrix<float> &values)
{
  const auto nx = values.NX();
  const auto ny = values.NY();

  for (std::size_t j1 = 0; j1 < ny / 2; j1++)
  {
    std::size_t j2 = ny - j1 - 1;

    for (std::size_t i = 0; i < nx; i++)
      std::swap(values[i][j1], values[i][j2]);
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Flip coordinates
 */
// ----------------------------------------------------------------------

void flip(Fmi::CoordinateMatrix &coords)
{
  const auto nx = coords.width();
  const auto ny = coords.height();

  for (std::size_t j1 = 0; j1 < ny / 2; j1++)
  {
    std::size_t j2 = ny - j1 - 1;

    for (std::size_t i = 0; i < nx; i++)
    {
      NFmiPoint pt1 = coords(i, j1);
      NFmiPoint pt2 = coords(i, j2);
      coords.set(i, j1, pt2);
      coords.set(i, j2, pt1);
    }
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Flip a mask of grid cells
 */
// ----------------------------------------------------------------------

void flip(Fmi::BoolMatrix &mask)
{
  const auto nx = mask.width();
  const auto ny = mask.height();

  for (std::size_t j1 = 0; j1 < ny / 2; j1++)
  {
    std::size_t j2 = ny - j1 - 1;

    for (std::size_t i = 0; i < nx; i++)
    {
      bool flag1 = mask(i, j1);
      bool flag2 = mask(i, j2);
      mask.set(i, j1, flag2);
      mask.set(i, j2, flag1);
    }
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Determine if a rectangular bounding box and a grid cell overlap
 *
 * We assume the bounding box to be much larger than grid cells, and hence
 * do not bother with special cases which can only be resolved by calculating
 * intersections. Knowing when an intersection is simply not possible is
 * enough for contouring purposes.
 */
// ----------------------------------------------------------------------

bool overlaps(double vmin, double vmax, double v1, double v2, double v3, double v4)
{
  // Everything to the right or above the bbox?
  if (v1 > vmax && v2 > vmax && v3 > vmax && v4 > vmax)
    return false;

  // Everything to the left or below the bbox?
  if (v1 < vmin && v2 < vmin && v3 < vmin && v4 < vmin)
    return false;

  // If a cell is marked as valid due to NaN coordinates, so be it. Other parts
  // of the code are expected to handle such cases.
  return true;
}

// ----------------------------------------------------------------------
/*!
 * \brief Mark cells which overlap the given bounding box
 *
 * Tiled requests reject the vast majority of the grid, so instead of testing
 * every cell we first calculate the Y-range of each coordinate row and skip
 * whole cell rows which cannot reach the bounding box. The result is identical
 * to testing each cell separately: if all Y-coordinates of both rows bounding
 * the cell row are below ymin (or above ymax), so are the four corners of every
 * cell on that row, and overlaps() would return false for each of them.
 *
 * Rows containing missing Y-coordinates are given an infinite range so that
 * they are never rejected, since a NaN corner marks the cell as overlapping.
 * Missing X-coordinates require no special treatment, since the X- and Y-tests
 * are independent of each other.
 */
// ----------------------------------------------------------------------

Fmi::BoolMatrix mark_overlapping_cells(const Fmi::CoordinateMatrix &theCoordinates,
                                       const SmartMet::Engine::Contour::GridAnalysis &analysis,
                                       const Fmi::Box &theClipBox)
{
  // Assume no overlap for all cells
  const auto ny = theCoordinates.height();
  const auto nx = theCoordinates.width();
  const auto xmin = theClipBox.xmin();
  const auto xmax = theClipBox.xmax();
  const auto ymin = theClipBox.ymin();
  const auto ymax = theClipBox.ymax();

  Fmi::BoolMatrix ret(nx - 1, ny - 1, false);

  const auto &row_ymin = analysis.row_ymin;
  const auto &row_ymax = analysis.row_ymax;

  for (auto j = 0UL; j < ny - 1; j++)
  {
    // Skip the whole cell row if it cannot overlap the bounding box
    if (std::max(row_ymax[j], row_ymax[j + 1]) < ymin ||
        std::min(row_ymin[j], row_ymin[j + 1]) > ymax)
      continue;

    Fmi::check_cancelled();

    for (auto i = 0UL; i < nx - 1; i++)
    {
      if (overlaps(xmin,
                   xmax,
                   theCoordinates.x(i, j),
                   theCoordinates.x(i, j + 1),
                   theCoordinates.x(i + 1, j + 1),
                   theCoordinates.x(i + 1, j)) &&
          overlaps(ymin,
                   ymax,
                   theCoordinates.y(i, j),
                   theCoordinates.y(i, j + 1),
                   theCoordinates.y(i + 1, j + 1),
                   theCoordinates.y(i + 1, j)))
      {
        ret.set(i, j, true);
      }
    }
  }

  return ret;
}

// ----------------------------------------------------------------------
/*!
 * \brief What coordinates to shift and by how much
 */
// ----------------------------------------------------------------------

struct GlobeShift
{
  GlobeShift() = delete;
  GlobeShift(double c, double w, double e) : cut(c), west_shift(w), east_shift(e) {}
  double cut;         // the globe is cut at this x-coordinate
  double west_shift;  // the shift of the coordinates west of the cut
  double east_shift;  // the shift of the other coordinates
  std::size_t hashValue() const
  {
    auto hash = Fmi::hash_value(cut);
    Fmi::hash_combine(hash, Fmi::hash_value(west_shift));
    Fmi::hash_combine(hash, Fmi::hash_value(east_shift));
    return hash;
  }
};

// ----------------------------------------------------------------------
/*!
 * \brief Get data box
 */
// ----------------------------------------------------------------------

Fmi::BBox get_bbox(const Fmi::CoordinateMatrix &theCoordinates)
{
  try
  {
    if (theCoordinates.width() == 0 || theCoordinates.height() == 0)
      throw Fmi::Exception(BCP, "Trying to extract BBOX of an empty grid");

    Fmi::BBox bbox;
    bool first = true;
    for (auto j = 0UL; j < theCoordinates.height(); j++)
      for (auto i = 0UL; i < theCoordinates.width(); i++)
      {
        const auto x = theCoordinates.x(i, j);
        const auto y = theCoordinates.y(i, j);
        if (!std::isnan(x) && !std::isnan(y))
        {
          if (first)
          {
            bbox.west = x;
            bbox.east = x;
            bbox.north = y;
            bbox.south = y;
            first = false;
          }
          else
          {
            bbox.west = std::min(bbox.west, x);
            bbox.east = std::max(bbox.east, x);
            bbox.south = std::min(bbox.south, y);
            bbox.north = std::max(bbox.north, y);
          }
        }
      }
    return bbox;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Is a trip around the globe a shift of the x-coordinate by the width of the CRS?
 *
 * It is in geographic coordinates and in the cylindrical projections such as WebMercator:
 * the x-coordinate depends on the longitude only and the y-coordinate on the latitude only.
 * The area of use of a polar system such as EPSG:3413 covers all the longitudes too, but
 * there shifting the x-coordinate does not turn the globe, it moves a band of the map on top
 * of another part of the map.
 */
// ----------------------------------------------------------------------

bool is_cylindrical(const Fmi::SpatialReference &theCRS, const Fmi::EPSGInfo::EPSG &theInfo)
{
  try
  {
    const auto &bbox = theInfo.bbox;
    const auto &bounds = theInfo.bounds;

    const double width = bounds.east - bounds.west;
    if (!(width > 0))
      return false;

    // Three meridians and three parallels of the area of use. The edge parallels are not used
    // since a pole may be a singular point.

    const double height = bbox.north - bbox.south;
    const std::array<double, 3> lon{bbox.west, (bbox.west + bbox.east) / 2, bbox.east};
    const std::array<double, 3> lat{
        bbox.south + height / 4, bbox.south + height / 2, bbox.north - height / 4};

    std::vector<double> x;
    std::vector<double> y;
    for (auto j = 0UL; j < lat.size(); j++)
      for (auto i = 0UL; i < lon.size(); i++)
      {
        x.push_back(lon[i]);
        y.push_back(lat[j]);
      }

    Fmi::CoordinateTransformation transformation("WGS84", theCRS);
    transformation.transform(x, y);

    // The meridians must be vertical lines where the bounds say they are, and the parallels
    // must be horizontal lines. The conditions are written so that NaN fails them.

    const double tolerance = 1e-6 * width;
    const std::array<double, 3> meridian_x{
        bounds.west, (bounds.west + bounds.east) / 2, bounds.east};

    for (auto j = 0UL; j < lat.size(); j++)
      for (auto i = 0UL; i < lon.size(); i++)
      {
        const auto pos = j * lon.size() + i;
        if (!(std::abs(x[pos] - meridian_x[i]) <= tolerance))
          return false;
        if (!(std::abs(y[pos] - y[j * lon.size()]) <= tolerance))
          return false;
      }

    return true;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Determine if the coordinates should be shifted to get a Pacific view
 */
// ----------------------------------------------------------------------

std::optional<GlobeShift> get_globe_shift(const Fmi::CoordinateMatrix &theCoordinates,
                                          const Fmi::SpatialReference &theOutputCRS,
                                          const std::optional<Fmi::BBox> &theBBox)
{
  // If there is a user requested BBOX, we need to check whether it is within the BBOX of the CRS.
  // If not, we will shift the coordinates by the width of the CRS BBOX to get for example a
  // Pacific view of the data. However, this only really works for global CRSs. Hence we also need
  // to verify the CRS WGS84 BBOX is global (-180...180, latitude does not matter), and that a
  // shift of the x-coordinate is a trip around the globe. We could also limit the shift to
  // WebMercator (3857), but this solution is more general.

  if (!theBBox)
    return {};

  if (!std::isfinite(theBBox->west) || !std::isfinite(theBBox->east))
    return {};

  const auto epsg = theOutputCRS.getEPSG();
  if (!epsg)
    return {};

  auto info = Fmi::EPSGInfo::getInfo(*epsg);
  if (!info)
    return {};

  const auto &bbox = info->bbox;

  bool is_global = (bbox.west == -180 && bbox.east == 180);
  if (!is_global)
    return {};

  // Now we need to check the overlap. We allow for some tolerance due to
  // possible rounding errors in projection calculations due to software
  // differences. 0.05 degrees ~ 5000 meters, no need to be exact here.
  // We do this check first because calculating the bbox of the data takes time.

  const double tolerance = (theOutputCRS.isGeographic() ? 0.05 : 5000.0);

  const auto &bounds = info->bounds;
  const auto bounds_width = bounds.east - bounds.west;
  const auto bounds_center = (bounds.west + bounds.east) / 2;

  if (theBBox->west >= bounds.west - tolerance && theBBox->east <= bounds.east + tolerance)
    return {};

  // The area of use of a polar system also covers all the longitudes

  if (!is_cylindrical(theOutputCRS, *info))
    return {};

  // If the requested bbox fully contains the data, there is no need to shift anything.
  // For example we may have zoomed out so that the 180th meridian is crossed, but the
  // data might cover only Scandinavia and is hence still fully covered.

  const auto data_bbox = get_bbox(theCoordinates);
  if (data_bbox.west >= theBBox->west && data_bbox.east <= theBBox->east)
    return {};

  // Finally we generate the shift. The data is moved into a window of the width of the globe
  // which covers the box: the globe is cut at a meridian, and the part west of the cut is placed
  // east of the other part. The window is centered on the box, which places the cut opposite
  // to the center, outside any box narrower than the globe.
  //
  // The windows which begin at the edge or at the center of the globe are tried first, and then
  // the ones in between at ever shorter intervals, since the analysis of the shifted coordinates
  // is shared by all the maps using the same window. A box almost as wide as the globe fits
  // only into its own window.

  const auto half_width = bounds_width / 2;
  const auto box_center = (theBBox->west + theBBox->east) / 2;

  auto window_west = box_center - half_width;

  for (auto step = half_width; step >= bounds_width / 32; step /= 2)
  {
    const auto west = bounds_center + step * std::round((window_west - bounds_center) / step);
    if (theBBox->west >= west - tolerance && theBBox->east <= west + bounds_width + tolerance)
    {
      window_west = west;
      break;
    }
  }

  // How many globes away the window is, and where the cut is on the globe

  auto globes = std::floor((window_west - bounds.west) / bounds_width);
  auto cut = window_west - globes * bounds_width;

  // A cut at the edge of the globe moves the globe as a whole. Both of its edges must then be
  // moved by the same amount, also the eastern one, which is one width of the globe away from
  // the western one.

  if (bounds.east - cut < tolerance)
  {
    cut = bounds.west;
    ++globes;
  }

  if (cut - bounds.west < tolerance)
  {
    if (globes == 0)
      return {};
    return GlobeShift{bounds.west - tolerance, 0, globes * bounds_width};
  }

  return GlobeShift{cut, (globes + 1) * bounds_width, globes * bounds_width};
}

std::unique_ptr<Fmi::CoordinateMatrix> shift_globe(const Fmi::CoordinateMatrix &coords,
                                                   const GlobeShift &globe_shift)
{
  std::unique_ptr<Fmi::CoordinateMatrix> ret(new Fmi::CoordinateMatrix(coords));

  // A column at the cut is at the same edge of the map as the column next to it, whichever
  // way its coordinate happens to be rounded: the first column of a grid which begins from
  // the cut is at the western edge of the map, and the last column of a grid which ends at
  // the cut at the eastern edge. A global grid from 0 to 360 has both in a map from 0 to 360.

  const auto nx = coords.width();
  const auto at_cut = 1e-9 * std::abs(globe_shift.west_shift - globe_shift.east_shift);

  for (auto j = 0UL; j < coords.height(); j++)
    for (auto i = 0UL; i < nx; i++)
    {
      const auto x = coords.x(i, j);
      auto side = x;
      if (nx > 1 && std::abs(x - globe_shift.cut) < at_cut)
        side = (i > 0 ? coords.x(i - 1, j) : coords.x(i + 1, j));
      const auto shift = (side < globe_shift.cut ? globe_shift.west_shift : globe_shift.east_shift);
      if (shift != 0)
        ret->set(i, j, x + shift, coords.y(i, j));
    }
  return ret;
}

}  // anonymous namespace

namespace SmartMet
{
namespace
{
// ----------------------------------------------------------------------
/*!
 * \brief Get points on an isocircle
 */
// ----------------------------------------------------------------------

std::pair<std::vector<NFmiPoint>, std::vector<double>> get_isocircle_points(
    double lon1, double lat1, double lon2, double lat2, std::size_t steps)
{
  try
  {
    // Sanity checks
    if (lon1 == lon2 && lat1 == lat2)
      throw Fmi::Exception(BCP, "Ill-defined isocircle: start and end points are equal");

    if (std::abs(lon1 - lon2) == 180 && std::abs(lat1 - (90 - lat2)) == 90)
      throw Fmi::Exception(BCP, "Ill-defined isocircle: points at opposing ends of the earth");

    if (steps < 1 || steps > 10000)
      throw Fmi::Exception(
          BCP, "Number of points on isocircle must be 1-10000, not " + Fmi::to_string(steps));

    // Calculate bearing and distance to be travelled

    NFmiLocation startpoint(lon1, lat1);
    NFmiLocation endpoint(lon2, lat2);

    double bearing = startpoint.Direction(endpoint);
    double distance = startpoint.Distance(endpoint);

    std::vector<NFmiPoint> coordinates;
    coordinates.push_back(startpoint.GetLocation());

    std::vector<double> distances;
    distances.push_back(0);

    for (std::size_t i = 1; i < steps; i++)
    {
      // Should this be fixed? Probably not - the coordinates should behave the same
      double dist = i * distance / steps;
      const bool pacific_view = false;
      auto loc = startpoint.GetLocation(bearing, dist, pacific_view);

      coordinates.push_back(loc.GetLocation());
      distances.push_back(dist / 1000.0);
    }
    coordinates.push_back(endpoint.GetLocation());
    distances.push_back(distance / 1000.0);

    return std::make_pair(coordinates, distances);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Reject the options which are meaningless for cross-sections
 */
// ----------------------------------------------------------------------

void check_crossection_options(const Engine::Contour::Options &theOptions)
{
  if (theOptions.level)
    throw Fmi::Exception(BCP, "Using the level option is meaningless for cross-sections");
  if (theOptions.filter_size)
    throw Fmi::Exception(BCP, "Using the filter_size option is meaningless for cross-sections");
  if (theOptions.filter_degree)
    throw Fmi::Exception(BCP, "Using the filter_degree option is meaningless for cross-sections");
  if (theOptions.smoother && theOptions.smoother->active())
    throw Fmi::Exception(BCP, "Using the smoother option is meaningless for cross-sections");
}

// ----------------------------------------------------------------------
/*!
 * \brief Read the cross-section values and their (distance,height) coordinates
 *
 * The level values are used as heights unless a height parameter is given.
 * Returns true if some heights are valid.
 */
// ----------------------------------------------------------------------

bool read_crossection_values(NFmiFastQueryInfo &theQInfo,
                             const Fmi::DateTime &theTime,
                             bool hasZParameter,
                             unsigned long zparam,
                             unsigned long param,
                             const std::vector<NFmiPoint> &coordinates,
                             const std::vector<double> &distances,
                             NFmiDataMatrix<float> &values,
                             Fmi::CoordinateMatrix &coords)
{
  bool has_some_valid_levelvalues = false;

  std::size_t j = 0;
  for (theQInfo.ResetLevel(); theQInfo.NextLevel(); ++j)
  {
    Fmi::check_cancelled();

    float levelvalue = theQInfo.Level()->LevelValue();
    for (std::size_t i = 0; i < coordinates.size(); i++)
    {
      const int max_minutes = 360;

      auto value = theQInfo.InterpolatedValue(coordinates[i], theTime, max_minutes);
      if (value == kFloatMissing)
        value = std::numeric_limits<float>::quiet_NaN();

      values[i][j] = value;

      if (hasZParameter)
      {
        theQInfo.ParamIndex(zparam);
        levelvalue = theQInfo.InterpolatedValue(coordinates[i], theTime, max_minutes);
        theQInfo.ParamIndex(param);
        // TODO: Handle missing values (how??)
      }

      if (levelvalue == kFloatMissing)
        levelvalue = std::numeric_limits<float>::quiet_NaN();

      if (!std::isnan(levelvalue))
        has_some_valid_levelvalues = true;

      coords.set(i, j, distances[i], levelvalue);
    }
  }

  return has_some_valid_levelvalues;
}

// ----------------------------------------------------------------------
/*!
 * \brief Reverse the order of the levels
 */
// ----------------------------------------------------------------------

void flip_levels(NFmiDataMatrix<float> &values,
                 Fmi::CoordinateMatrix &coords,
                 std::size_t nx,
                 std::size_t ny)
{
  for (std::size_t i = 0; i < nx; i++)
  {
    std::size_t j1 = 0;
    std::size_t j2 = ny - 1;
    while (j1 < j2)
    {
      std::swap(values[i][j1], values[i][j2]);
      auto pt1 = coords(i, j1);
      auto pt2 = coords(i, j2);
      coords.set(i, j1, pt2.first, pt2.second);
      coords.set(i, j2, pt1.first, pt1.second);
      ++j1;
      --j2;
    }
  }
}

}  // namespace

namespace Engine
{
namespace Contour
{
// ----------------------------------------------------------------------
/*!
 * \brief Convert a GEOS geometry to OGR form
 */
// ----------------------------------------------------------------------

namespace
{
OGRGeometryPtr geos_to_ogr(const GeometryPtr &theGeom, OGRSpatialReference *theSR)
{
  try
  {
    if (!theGeom)
      return {};

    // Convert to WKB

    std::ostringstream out;
    geos::io::WKBWriter writer;
    writer.write(*theGeom, out);
    const auto &wkb = out.str();

    // Read to OGR using as hideous casts as is required

    auto *cwkb = reinterpret_cast<unsigned char *>(const_cast<char *>(wkb.c_str()));

    OGRGeometry* ogeom = nullptr;
    CPLErrorReset();
    OGRErr err = OGRGeometryFactory::createFromWkb(cwkb, theSR, &ogeom);

    if (err != OGRERR_NONE)
    {
      // we assume createFromWkb does not destroy the spatial reference on failure
      delete theSR;
      throw Fmi::Exception(BCP, "Failed to convert contoured WKB to OGRGeometry")
          .addParameter("GDAL error", CPLGetLastErrorMsg());
    }

    if (theSR != nullptr)
      theSR->Dereference();  // Spatial references are reference counted, we must relinquish the
                             // local
                             // copy here, otherwise this leaks

    // Return the result
    return OGRGeometryPtr(ogeom);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}
}  // namespace

// ----------------------------------------------------------------------
/*!
 * \brief Implementation constructor
 */
// ----------------------------------------------------------------------

Engine::Impl::Impl(std::string theFileName)
    : itsConfigFile(std::move(theFileName)), itsGeomFactory(geos::geom::GeometryFactory::create())
{
}

// ----------------------------------------------------------------------
/*!
 * \brief Initialization is done in a separate thread
 */
// ----------------------------------------------------------------------

void Engine::Impl::init()
{
  try
  {
    itsConfig.reset(new Config(itsConfigFile));
    itsContourCache.resize(itsConfig->getMaxContourCacheSize());

    // Rough estimate: 50 producers times 10 projections = 500
    itsAnalysisCache.resize(1000);

    // Capacity in bytes, since the size of a mask depends on the grid size
    itsValidCellsCache.resize(itsConfig->getMaxValidCellsCacheSize());
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Effective number of row-bands for a contouring request
 *
 * The per-request override (e.g. from a WMS layer) takes precedence over the
 * configured default. The result is always clamped to [1, number of cores] so
 * contouring never uses more threads than there are cores.
 */
// ----------------------------------------------------------------------

int Engine::Impl::effective_threads(const std::optional<int> &theOverride) const
{
  int requested = theOverride.value_or(itsConfig->getThreads());
  if (requested <= 1)
    return 1;
  unsigned int cores = std::max(1U, std::thread::hardware_concurrency());
  return std::min(requested, static_cast<int>(cores));
}

// ----------------------------------------------------------------------
/*!
 * \brief Get cache usage report
 */
// ----------------------------------------------------------------------

CacheReportingStruct Engine::Impl::getCacheSizes()
{
  try
  {
    CacheReportingStruct ret{};

    ret.contour_cache_max_size = itsContourCache.maxSize();
    ret.contour_cache_size = itsContourCache.size();

    return ret;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Empty the cache
 */
// ----------------------------------------------------------------------

void Engine::Impl::clearCache()
{
  itsContourCache.clear();
  itsValidCellsCache.clear();
}

// ----------------------------------------------------------------------
/*!
 * \brief Low level contouring utility for cross sections
 *
 * Note: We intentionally copy the values to be able to filter the data.
 *       We cache the data values, hence modifying the input is not OK.
 */
// ----------------------------------------------------------------------

GeometryPtr Engine::Impl::internal_isoline(const Trax::Grid &data,
                                           double isovalue,
                                           Trax::InterpolationType interpolation) const
{
  Trax::IsolineValues limits;
  limits.add(isovalue);

  Trax::Contour contourer;
  contourer.interpolation(interpolation);
  contourer.strict(false);
  contourer.validate(false);
  contourer.threads(effective_threads(std::nullopt));

  auto result = contourer.isolines(data, limits);
  return Trax::to_geos_geom(result[0], itsGeomFactory);
}

// ----------------------------------------------------------------------
/*!
 * \brief Low level contouring utility for cross sections
 *
 * Note: We intentionally copy the values to be able to filter the data.
 *       We cache the data values, hence modifying the input is not OK.
 */
// ----------------------------------------------------------------------

GeometryPtr Engine::Impl::internal_isoband(const Trax::Grid &data,
                                           const std::optional<double> &lolimit,
                                           const std::optional<double> &hilimit,
                                           Trax::InterpolationType interpolation) const
{
  // Change optional settings to corresponding contours. If either limit is set,
  // the other is +-inf if not set. If neither limit is set, we're contouring
  // missing values which for Trax is NaN...NaN. Thus if the user really wants
  // to contour all valid values, input -Inf...Inf must be given instead of
  // optional values.

  double lo = -std::numeric_limits<double>::infinity();
  double hi = +std::numeric_limits<double>::infinity();

  if (!lolimit && !hilimit)
  {
    lo = std::numeric_limits<double>::quiet_NaN();
    hi = lo;
  }
  else
  {
    if (lolimit)
      lo = *lolimit;
    if (hilimit)
      hi = *hilimit;
  }

  Trax::IsobandLimits limits;
  limits.add(lo, hi);

  Trax::Contour contourer;
  contourer.interpolation(interpolation);
  contourer.closed_range(true);
  contourer.strict(false);
  contourer.validate(false);
  contourer.threads(effective_threads(std::nullopt));
  auto result = contourer.isobands(data, limits);

  return Trax::to_geos_geom(result[0], itsGeomFactory);
}

// ----------------------------------------------------------------------
/*!
 * \brief Return a coordinate analysis of the projected grid coordinates
 */
// ----------------------------------------------------------------------

std::shared_ptr<GridAnalysis> Engine::Impl::get_analysis(
    std::size_t theCoordinatesHash,
    const Fmi::CoordinateMatrix &theCoordinates,
    const Fmi::SpatialReference &theOutputCRS) const
{
  // Combined hash value includes the coordinates and the output projection
  std::size_t hash = theCoordinatesHash;
  Fmi::hash_combine(hash, theOutputCRS.hashValue());

  // A bad hash value cannot tell grids apart, hence the analysis is not cached
  if (hash == Fmi::bad_hash)
    return std::make_shared<GridAnalysis>(theCoordinates);

  // Publish one entry per cold key before starting the expensive work.
  auto cached = itsAnalysisCache.find(hash);
  if (!cached)
  {
    std::lock_guard lock(itsAnalysisMutex);
    cached = itsAnalysisCache.find(hash);
    if (!cached)
    {
      cached = std::make_shared<AnalysisEntry>();
      itsAnalysisCache.insert(hash, *cached);
    }
  }

  // Different grids can initialize concurrently. Keep the entry alive even if
  // evicted, and let another caller retry if construction throws.
  const auto &entry = *cached;
  std::call_once(entry->ready, [&] {
    Fmi::CancellationScope shared(nullptr);
    entry->result = std::make_shared<GridAnalysis>(theCoordinates);
  });
  return entry->result;
}

// ----------------------------------------------------------------------
/*!
 * \brief Return the mask of the cells to be contoured
 *
 * The mask combines the cells which are valid and have the correct winding
 * rule with the cells overlapping the clipping box:
 *
 *    Needs flipping:
 *         F   T
 *       +-------
 * CW  T | T   F      --> xor returns correct combination of CW cells even when flipped
 *     F | F   T
 *
 * The mask depends only on the projected grid coordinates and on the clipping
 * box: not on the data, the time step, the parameter or the contour limits.
 * Since WMS requests are typically generated in a WMTS style tiled fashion,
 * the very same tiles are contoured over and over again for different times,
 * parameters and isoband limits. Caching the mask thus removes a full grid
 * scan from all but the first request for each tile of each grid, which for
 * large grids and small tiles dominates the cost of contouring a tile.
 *
 * Note: Contouring may be tiled in which case the clipping box marks which
 *       cells overlap with the bounding box (expanded by clipping margin).
 *       We combine the results here instead of optimizing the analysis by
 *       skipping cells outside the tile, since the analysis is cached for
 *       the full grid.
 */
// ----------------------------------------------------------------------

Engine::Impl::ValidCellsPtr Engine::Impl::get_valid_cells(
    std::size_t theCoordinatesHash,
    const Fmi::SpatialReference &theOutputCRS,
    const Fmi::CoordinateMatrix &theCoordinates,
    const GridAnalysis &theAnalysis,
    const Fmi::Box &theClipBox,
    bool all_valid) const
{
  try
  {
    // The mask depends on the projected coordinates and on the clipping
    // rectangle only. Note that Fmi::Box::hashValue() is not used, since it also
    // includes the corner ordering of the box, which merely tells the direction
    // of the Y-axis in pixel coordinates and is irrelevant here.

    std::size_t hash = theCoordinatesHash;
    Fmi::hash_combine(hash, theOutputCRS.hashValue());

    if (all_valid)
      Fmi::hash_combine(hash, Fmi::hash_value(std::string("all_valid")));
    else
    {
      Fmi::hash_combine(hash, Fmi::hash_value(theClipBox.xmin()));
      Fmi::hash_combine(hash, Fmi::hash_value(theClipBox.ymin()));
      Fmi::hash_combine(hash, Fmi::hash_value(theClipBox.xmax()));
      Fmi::hash_combine(hash, Fmi::hash_value(theClipBox.ymax()));
    }

    // A bad hash value cannot tell grids apart, hence the mask is not cached

    const bool cacheable = (hash != Fmi::bad_hash);

    if (cacheable)
    {
      auto cached = itsValidCellsCache.find(hash);
      if (cached)
        return *cached;
    }

    auto valid_cells = theAnalysis.valid;
    valid_cells &= (theAnalysis.clockwise ^ theAnalysis.needs_flipping);

    if (!all_valid)
      valid_cells &= mark_overlapping_cells(theCoordinates, theAnalysis, theClipBox);

    // The mask was calculated for the original coordinates, it must follow the flipping
    // of the values and the coordinates

    if (theAnalysis.needs_flipping)
      flip(valid_cells);

    auto ret = std::make_shared<const Fmi::BoolMatrix>(std::move(valid_cells));

    if (cacheable)
      itsValidCellsCache.insert(hash, ret);

    return ret;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Calculate cache keys for the contours to be calculated
 */
// ----------------------------------------------------------------------

namespace
{
std::vector<std::size_t> get_contour_cache_keys(std::size_t theDataHash,
                                                const Fmi::SpatialReference &theOutputCRS,
                                                const Options &theOptions)
{
  // The hash for the result
  auto common_hash = theDataHash;
  Fmi::hash_combine(common_hash, theOptions.filtered_data_hash_value());
  Fmi::hash_combine(common_hash, theOutputCRS.hashValue());

  if (!theOptions.isovalues.empty())
  {
    // isolines mode
    const auto nresults = theOptions.isovalues.size();
    std::vector<std::size_t> hash_values(nresults, 0);

    const auto isoline_hash = Fmi::hash_value(std::string("isoline"));
    Fmi::hash_combine(common_hash, isoline_hash);

    for (auto i = 0UL; i < nresults; i++)
    {
      auto hash = common_hash;
      Fmi::hash_combine(hash, Fmi::hash_value(theOptions.isovalues[i]));
      hash_values[i] = hash;
    }

    return hash_values;
  }

  // isoband mode
  const auto nresults = theOptions.limits.size();
  std::vector<std::size_t> hash_values(nresults, 0);

  const auto isoband_hash = Fmi::hash_value(std::string("isoband"));
  Fmi::hash_combine(common_hash, isoband_hash);

  for (auto i = 0UL; i < nresults; i++)
  {
    auto hash = common_hash;

    // Hash the effective limits exactly as they are contoured: a missing limit is -inf or
    // +inf, and if both are missing the band of missing values NaN...NaN is contoured.
    // Hashing a missing limit as a boolean would collide with the limit 0.
    const auto &limits = theOptions.limits[i];
    double lo = -std::numeric_limits<double>::infinity();
    double hi = +std::numeric_limits<double>::infinity();
    if (!limits.lolimit && !limits.hilimit)
    {
      lo = std::numeric_limits<double>::quiet_NaN();
      hi = lo;
    }
    else
    {
      if (limits.lolimit)
        lo = *limits.lolimit;
      if (limits.hilimit)
        hi = *limits.hilimit;
    }
    Fmi::hash_combine(hash, Fmi::hash_value(lo));
    Fmi::hash_combine(hash, Fmi::hash_value(hi));

    hash_values[i] = hash;
  }

  return hash_values;
}

// ----------------------------------------------------------------------
/*!
 * \brief Test whether the grid goes around the globe
 *
 * The coordinates of a grid which goes around the globe jump from one edge of the map to
 * the other inside the grid, and the last column of the grid continues at its first column:
 * either the grid has the same meridian at both of its edges, or the coordinates have been
 * given one more column for it. The two sides of the jump are then contoured one after the
 * other and joined at the last and the first column.
 *
 * A grid which only crosses the edge of the map has the jump too, but its last and first
 * columns are not neighbours. Joining the contours at them would draw the contours through
 * the whole map from one edge of the grid to the other.
 */
// ----------------------------------------------------------------------

bool goes_around_globe(const Fmi::CoordinateMatrix &theCoordinates)
{
  const auto nx = theCoordinates.width();

  if (nx < 3 || theCoordinates.height() == 0)
    return false;

  // The middle row, as in the analysis of the grid: the rows at the poles may be distorted
  const auto j = theCoordinates.height() / 2;

  const auto distance = [&theCoordinates, j](std::size_t i1, std::size_t i2)
  {
    return std::hypot(theCoordinates.x(i1, j) - theCoordinates.x(i2, j),
                      theCoordinates.y(i1, j) - theCoordinates.y(i2, j));
  };

  // The size of a grid cell. The jump may be in the first or in the last cell.
  const auto cell_size = std::min(distance(0, 1), distance(nx - 2, nx - 1));

  return distance(0, nx - 1) <= 0.01 * cell_size;
}

// ----------------------------------------------------------------------
/*!
 * \brief Do the edges of a grid around the globe meet across the map?
 *
 * The first and the last column of a grid around the globe are the same meridian. In a world
 * map which begins where the grid begins, such as WebMercator from 180W to 180E for a grid
 * from 180W to 180E, the columns are at the western and the eastern edge of the map one width
 * of the globe apart. The width is known for the global systems of the EPSG registry.
 */
// ----------------------------------------------------------------------

bool meets_across_map(const Fmi::CoordinateMatrix& theCoordinates,
                      const Fmi::SpatialReference& theCRS)
{
  const auto nx = theCoordinates.width();

  if (nx < 3 || theCoordinates.height() == 0)
    return false;

  // The middle row, as in goes_around_globe
  const auto j = theCoordinates.height() / 2;

  const auto distance = [&theCoordinates, j](std::size_t i1, std::size_t i2)
  {
    return std::hypot(theCoordinates.x(i1, j) - theCoordinates.x(i2, j),
                      theCoordinates.y(i1, j) - theCoordinates.y(i2, j));
  };

  // The conditions are written so that NaN fails them
  const auto tolerance = 0.01 * std::min(distance(0, 1), distance(nx - 2, nx - 1));
  const auto dx = std::abs(theCoordinates.x(nx - 1, j) - theCoordinates.x(0, j));
  const auto dy = std::abs(theCoordinates.y(nx - 1, j) - theCoordinates.y(0, j));
  if (!(dy <= tolerance))
    return false;

  const auto epsg = theCRS.getEPSG();
  if (!epsg)
    return false;

  const auto info = Fmi::EPSGInfo::getInfo(*epsg);
  if (!info || info->bbox.west != -180 || info->bbox.east != 180)
    return false;

  return std::abs(dx - (info->bounds.east - info->bounds.west)) <= tolerance;
}

// ----------------------------------------------------------------------
/*!
 * \brief Build the helper data structure for contouring
 *
 * The processed copy of the data is used if there is one.
 */
// ----------------------------------------------------------------------

std::shared_ptr<BaseGrid> make_contouring_grid(const NFmiDataMatrix<float> &theMatrix,
                                               NFmiDataMatrix<float> *alt_values,
                                               const Fmi::CoordinateMatrix &theCoordinates,
                                               const Fmi::BoolMatrix &theValidCells,
                                               std::size_t theShift)
{
  // We're not really modifying the data, only alt_values is
  auto &values =
      (alt_values != nullptr ? *alt_values : const_cast<NFmiDataMatrix<float> &>(theMatrix));

  if (theShift == 0)
    return std::make_shared<PaddedGrid>(values, theCoordinates, theValidCells);
  return std::make_shared<ShiftedGrid>(values, theCoordinates, theValidCells, theShift);
}

// ----------------------------------------------------------------------
/*!
 * \brief Smooth the grid if requested
 *
 * Neither path mutates the data: Trax::smooth returns a new grid that shares
 * the geometry of the input grid but holds smoothed values.
 */
// ----------------------------------------------------------------------

// ----------------------------------------------------------------------
/*!
 * \brief A rectangle of the data to be smoothed
 *
 * The values are read from the matrix like PaddedGrid does inside the data. Smoothing does
 * not use the coordinates or the cell validity. The rectangle of a grid around the globe may
 * continue past the edges of the grid around the globe: the columns are then read modulo the
 * number of distinct columns.
 */
// ----------------------------------------------------------------------

class WindowGrid : public Trax::Grid
{
 public:
  WindowGrid(const NFmiDataMatrix<float>& theMatrix,
             long theI0,
             long theJ0,
             long theW,
             long theH,
             long thePeriod)
      : itsMatrix(theMatrix),
        itsNX(thePeriod > 0 ? thePeriod : static_cast<long>(theMatrix.NX())),
        itsI0(theI0),
        itsJ0(theJ0),
        itsWidth(theW),
        itsHeight(theH)
  {
  }

  double x(long /* i */, long /* j */) const override
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  double y(long /* i */, long /* j */) const override
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  float operator()(long i, long j) const override
  {
    if (i < 0 || j < 0 || i >= itsWidth || j >= itsHeight)
      return std::numeric_limits<float>::quiet_NaN();
    return itsMatrix[(((itsI0 + i) % itsNX) + itsNX) % itsNX][itsJ0 + j];
  }
  void set(long /* i */, long /* j */, float /* z */) override
  {
    throw Fmi::Exception(BCP, "WindowGrid is read only");
  }
  bool valid(long /* i */, long /* j */) const override { return true; }
  std::size_t width() const override { return itsWidth; }
  std::size_t height() const override { return itsHeight; }

 private:
  const NFmiDataMatrix<float>& itsMatrix;
  const long itsNX;
  const long itsI0;
  const long itsJ0;
  const long itsWidth;
  const long itsHeight;
};

bool is_smoothed(const Options &theOptions)
{
  return ((theOptions.smoother && theOptions.smoother->active()) || theOptions.filter_size ||
          theOptions.filter_degree);
}

// ----------------------------------------------------------------------
/*!
 * \brief How many cells away the data can change the smoothed value of a cell
 *
 * A boundary of the smoothed area changes the values this close to it. Box and median
 * repeat a window of the radius, morphology runs two or four of them per pass, and
 * Savitzky-Golay is a single window of half-width 1-6. One cell is added for safety.
 */
// ----------------------------------------------------------------------

long smoothing_reach(const Options& theOptions)
{
  if (theOptions.smoother && theOptions.smoother->active())
  {
    const auto& opts = *theOptions.smoother;
    long windows = 1;
    if (opts.method == Trax::SmoothMethod::Morphology)
      windows = (opts.morphology == Trax::MorphologyOp::OpenClose ? 4 : 2);
    return static_cast<long>(opts.radius) * std::max(opts.passes, 1) * windows + 1;
  }
  const std::size_t size = theOptions.filter_size ? *theOptions.filter_size : 1;
  return static_cast<long>(std::clamp<std::size_t>(size, 1, 6)) + 1;
}

// The number of grid cells smoothed so far, for the tests only
std::atomic<std::size_t> smoothed_cells{0};

std::shared_ptr<const Trax::Grid> smooth_grid(const std::shared_ptr<const Trax::Grid>& data,
                                              const Options& theOptions)
{
  if (theOptions.smoother && theOptions.smoother->active())
  {
    smoothed_cells.fetch_add(data->width() * data->height(), std::memory_order_relaxed);
    return Trax::smooth(data, *theOptions.smoother);
  }
  if (theOptions.filter_size || theOptions.filter_degree)
  {
    Trax::SmoothOptions sg;
    sg.method = Trax::SmoothMethod::SavitzkyGolay;
    sg.radius = static_cast<int>(theOptions.filter_size ? *theOptions.filter_size : 1);
    sg.degree = static_cast<int>(theOptions.filter_degree ? *theOptions.filter_degree : 1);
    smoothed_cells.fetch_add(data->width() * data->height(), std::memory_order_relaxed);
    return Trax::smooth(data, sg);
  }
  return data;
}

// ----------------------------------------------------------------------
/*!
 * \brief Collect the isoband limits of the contours to be calculated
 */
// ----------------------------------------------------------------------

Trax::IsobandLimits make_isoband_limits(const std::vector<std::size_t> &theContours,
                                        const std::vector<Range> &theLimits)
{
  Trax::IsobandLimits isobands;
  for (auto i : theContours)
  {
    // Change optional settings to corresponding contours. If either limit is set,
    // the other is +-inf if not set. If neither limit is set, we're contouring
    // missing values which for Trax is NaN...NaN. Thus if the user really wants
    // to contour all valid values, input -Inf...Inf must be given instead of
    // optional values.
    double lo = -std::numeric_limits<double>::infinity();
    double hi = +std::numeric_limits<double>::infinity();
    const auto &limits = theLimits[i];

    if (!limits.lolimit && !limits.hilimit)
    {
      lo = std::numeric_limits<double>::quiet_NaN();
      hi = lo;
    }
    else
    {
      if (limits.lolimit)
        lo = *limits.lolimit;
      if (limits.hilimit)
        hi = *limits.hilimit;
    }

    isobands.add(lo, hi);
  }
  return isobands;
}

// ----------------------------------------------------------------------
/*!
 * rief Find the isoband whose upper limit is included in the isoband
 *
 * With closed_range the highest isoband of the request includes its upper limit.
 * The isobands are cached one by one and only the missing ones are calculated,
 * hence we must know which isoband of the full request is the closed one.
 */
// ----------------------------------------------------------------------

std::optional<std::size_t> find_closed_isoband(const Options &theOptions)
{
  if (!theOptions.closed_range || theOptions.limits.empty())
    return {};

  std::vector<std::size_t> contours(theOptions.limits.size());
  std::iota(contours.begin(), contours.end(), 0UL);

  auto isobands = make_isoband_limits(contours, theOptions.limits);
  isobands.sort(false);
  return isobands.original_position(isobands.size() - 1);
}
}  // namespace

// ----------------------------------------------------------------------
/*!
 * \brief Contour producing vector of OGR geometries
 */
// ----------------------------------------------------------------------

std::vector<OGRGeometryPtr> Engine::Impl::contour(std::size_t theDataHash,
                                                  const Fmi::SpatialReference &theOutputCRS,
                                                  const NFmiDataMatrix<float> &theMatrix,
                                                  const Fmi::CoordinateMatrix &theCoordinates,
                                                  const Options &theOptions) const
{
#if 0  
  // All valid cells are to be contoured
  Fmi::BoolMatrix valid_cells(theCoordinates.width() - 1, theCoordinates.height() - 1, true);

  // Dummy clipbox for generating a rectangle around the valid areas when contouring missing values
  const double large = 1E10;
  Fmi::Box clipbox(-large, -large, large, large, 1, 1);

  return contour(theDataHash, theOutputCRS, theMatrix, theCoordinates, valid_cells, theOptions);
#else
  // Dummy clipbox for generating a rectangle around the valid areas when contouring missing values
  const double large = 1E10;
  Fmi::Box clipbox(-large, -large, large, large, 1, 1);

  // All cells overlap a clipbox this large, so we skip testing them one by one
  return contour(theDataHash, theOutputCRS, theMatrix, theCoordinates, clipbox, true, theOptions);
#endif
}

std::vector<OGRGeometryPtr> Engine::Impl::contour(std::size_t theDataHash,
                                                  const Fmi::SpatialReference &theOutputCRS,
                                                  const NFmiDataMatrix<float> &theMatrix,
                                                  const Fmi::CoordinateMatrix &theCoordinates,
                                                  const Fmi::Box &theClipBox,
                                                  const Options &theOptions) const
{
#if 0
  // Mark cells overlapping the bounding box
  auto valid_cells = mark_overlapping_cells(theCoordinates, theClipBox);
  return contour(theDataHash, theOutputCRS, theMatrix, theCoordinates, valid_cells, theOptions);
#else
  return contour(
      theDataHash, theOutputCRS, theMatrix, theCoordinates, theClipBox, false, theOptions);
#endif
}

std::vector<OGRGeometryPtr> Engine::Impl::contour(std::size_t theDataHash,
                                                  const Fmi::SpatialReference &theOutputCRS,
                                                  const NFmiDataMatrix<float> &theMatrix,
                                                  const Fmi::CoordinateMatrix &theCoordinates,
                                                  const Fmi::Box &theClipBox,
                                                  bool all_valid,
                                                  Options theOptions) const
{
  try
  {
    // Safety check, the result will be completely empty. Returning empty
    // OGRGeometryPtr values is not what for example the WFS plugin expects,
    // it expects empty geometries instead. It can however handle an empty
    // vector as the return value.

    std::size_t nx = theMatrix.NX();
    std::size_t ny = theMatrix.NY();

    if (nx == 0 || ny == 0)
      return {};

    if (!theOptions.isovalues.empty() && !theOptions.limits.empty())
      throw Fmi::Exception(BCP, "Cannot calculate isolines and isobands simultaneously");

    // Change the contour limits with reverse unit conversion if required. This must be done
    // before the contour cache keys are calculated below, or the unit conversion has no
    // effect on the cache key.

    theOptions.transform();

    // Calculate the cache keys for all the contours. This enables us to test
    // if everything is cached already without doing any data processing.

    auto contour_hash = theDataHash;
    Fmi::hash_combine(contour_hash, theClipBox.hashValue());

    // The box of the map decides how global data is turned around the globe

    if (theOptions.bbox)
    {
      Fmi::hash_combine(contour_hash, Fmi::hash_value(theOptions.bbox->west));
      Fmi::hash_combine(contour_hash, Fmi::hash_value(theOptions.bbox->east));
      Fmi::hash_combine(contour_hash, Fmi::hash_value(theOptions.bbox->south));
      Fmi::hash_combine(contour_hash, Fmi::hash_value(theOptions.bbox->north));
    }

    auto contour_cache_keys = get_contour_cache_keys(contour_hash, theOutputCRS, theOptions);

    // An isoband which includes its upper limit differs from the same isoband without it

    const auto closed_isoband = find_closed_isoband(theOptions);
    if (closed_isoband)
      Fmi::hash_combine(contour_cache_keys[*closed_isoband],
                        Fmi::hash_value(std::string("closed")));

    // A bad hash value of the data cannot tell data apart, and Fmi::hash_combine keeps the
    // keys bad then. The keys do not include the coordinates, whose hash value tells whether
    // the hash value of the data may identify the coordinates too: a bad one cannot.

    if (theCoordinates.hashValue() == Fmi::bad_hash)
      std::fill(contour_cache_keys.begin(), contour_cache_keys.end(), Fmi::bad_hash);

    // Initialize empty results

    auto nresults = std::max(theOptions.isovalues.size(), theOptions.limits.size());
    std::vector<OGRGeometryPtr> retval(nresults);

    // Try to extract everything from the cache first without any
    // preprocessing or parallelism

    std::vector<std::size_t> todo_contours;

    Fmi::check_cancelled();

    for (auto i = 0UL; i < nresults; i++)
    {
      const auto hash = contour_cache_keys[i];
      if (hash != Fmi::bad_hash)
      {
        auto opt_geom = itsContourCache.find(hash);
        if (opt_geom)
        {
          retval[i] = *opt_geom;
          continue;
        }
      }
      todo_contours.push_back(i);
    }

    // We're done if there is nothing on the TODO-list

    if (todo_contours.empty())
      return retval;

    // See if the global data needs to be shifted

    const auto *coordinates = &theCoordinates;               // assuming not
    std::unique_ptr<Fmi::CoordinateMatrix> alt_coordinates;  // holder for shifted coordinates
    auto coordinates_hash = theCoordinates.hashValue();      // hash value for coordinates

    auto globe_shift = get_globe_shift(theCoordinates, theOutputCRS, theOptions.bbox);

    if (globe_shift)
    {
      alt_coordinates = shift_globe(theCoordinates, *globe_shift);    // shifted coordinates
      coordinates = alt_coordinates.get();                            // new active coordinates
      Fmi::hash_combine(coordinates_hash, globe_shift->hashValue());  // new active hash
    }
    // From now on we use coordinates* instead of theCoordinates

    // Get the grid analysis of the projected coordinates from
    // the cache, or do the analysis and cache it.

    auto analysis = get_analysis(coordinates_hash, *coordinates, theOutputCRS);

    Fmi::check_cancelled();

    // Finally we determine which grid cells are to be contoured. The mask
    // depends on the coordinates and the clipping box only, hence it is cached
    // for the benefit of tiled requests. The shared pointer must be kept alive
    // for as long as the grids below refer to the mask.

    auto valid_cells_ptr = get_valid_cells(
        coordinates_hash, theOutputCRS, *coordinates, *analysis, theClipBox, all_valid);

    const auto &valid_cells = *valid_cells_ptr;

    // Process the data for contouring. We wish to avoid unnecessary copying of
    // the data, hence we use the existence of an alternative unique_ptr
    // to indicate the data has been processed.

    std::unique_ptr<NFmiDataMatrix<float>> alt_values;

    // Trax smoothing reads the input and returns a separate grid. Only
    // extrapolation and flipping mutate the original values here.
    const bool needs_copying = (theOptions.extrapolation > 0 || analysis->needs_flipping);

    if (needs_copying)
      alt_values.reset(new NFmiDataMatrix<float>(theMatrix));

    // Extrapolate if requested
    extrapolate(alt_values, theOptions.extrapolation);

    // Flip the data and the coordinates if necessary. We avoid an unnecessary
    // copy of the coordinates if no flipping is needed by using a pointer.

    if (analysis->needs_flipping)
    {
      flip(*alt_values);
      alt_coordinates.reset(new Fmi::CoordinateMatrix(*coordinates));
      flip(*alt_coordinates);
      coordinates = alt_coordinates.get();
    }

    // The two sides of a jump in the coordinates are joined at the edges of the grid only if
    // the grid goes around the globe. Otherwise the cell of the jump is just not contoured.
    const bool around_globe = goes_around_globe(*coordinates);
    const auto shift = (analysis->shift != 0 && around_globe ? analysis->shift : 0UL);

    // Helper data structure for contouring
    auto data = make_contouring_grid(theMatrix, alt_values.get(), *coordinates, valid_cells, shift);

    // Smoothing is delayed until this point. Two independent paths are
    // supported; the grid handed to the contourer is the smoothed one. Neither
    // mutates the data: Trax::smooth returns a new grid that shares this grid's
    // geometry but holds smoothed values.
    //
    //  1. The Trax smoother (box / median / morphology), when set and active,
    //     takes precedence.
    //  2. Otherwise the legacy 2D Savitzky-Golay filter, driven by
    //     filter_size/filter_degree. This is now served by Trax's ported
    //     SavitzkyGolay method (filter_size is its window half-width, clamped
    //     to 1..6; filter_degree its polynomial degree, clamped to 1..5).
    //
    // The smoother must see the values around the cells to be contoured too, or
    // the contours change near the edges of a tile. A padded grid shows only the
    // values of the cells to be contoured, hence the cells to be contoured and the
    // data within the reach of the smoother around them are smoothed instead, and
    // the padded grid then takes its values from the result. Inside the cells the
    // result is the same as when smoothing the whole grid. The data around the cells of a grid
    // around the globe continues past its edges, whose columns are next to each other: the
    // last column of the coordinates is the first meridian again, at the same place in the map
    // or at the other edge of a world map.
    //
    // The edges of the map cut the cell at the jump of a shifted grid in two. The grid is
    // smoothed as a whole, and the parts of the cell are then added to the edges of the map.

    std::shared_ptr<const Trax::Grid> contour_input = data;

    if (shift != 0)
      contour_input = CutGrid::create(smooth_grid(data, theOptions),
                                      theCoordinates,
                                      theOutputCRS,
                                      theClipBox,
                                      all_valid,
                                      theOptions.interpolation);
    else if (is_smoothed(theOptions))
    {
      const long reach = smoothing_reach(theOptions);
      const bool periodic = around_globe || meets_across_map(*coordinates, theOutputCRS);
      const long period = (periodic ? static_cast<long>(coordinates->width()) - 1 : 0L);
      const auto box = data->bbox();
      long i1 = box[0] - reach;
      long i2 = box[2] + reach;
      if (period == 0)
      {
        i1 = std::max(0L, i1);
        i2 = std::min(static_cast<long>(data->width()) - 1, i2);
      }
      const long j1 = std::max(0L, box[1] - reach);
      const long j2 = std::min(static_cast<long>(data->height()) - 1, box[3] + reach);
      if (i1 <= i2 && j1 <= j2)
      {
        const auto& matrix = (alt_values ? *alt_values : theMatrix);
        auto window =
            std::make_shared<WindowGrid>(matrix, i1, j1, i2 - i1 + 1, j2 - j1 + 1, period);
        std::static_pointer_cast<PaddedGrid>(data)->values(smooth_grid(window, theOptions), i1, j1);
      }
    }

    Trax::Contour contourer;
    contourer.interpolation(theOptions.interpolation);
    // The highest isoband to be calculated is closed only if it is also the
    // highest isoband of the request, the latter may have been in the cache
    const bool closed_range =
        closed_isoband && std::find(todo_contours.begin(), todo_contours.end(), *closed_isoband) !=
                              todo_contours.end();
    contourer.closed_range(closed_range);
    contourer.strict(theOptions.strict);
    contourer.validate(theOptions.validate);
    contourer.desliver(theOptions.desliver);
    contourer.subdivide(theOptions.subdivide);
    contourer.threads(effective_threads(theOptions.threads));

    Trax::GeometryCollections results;

    Fmi::check_cancelled();

    if (!theOptions.isovalues.empty())
    {
      // Calculate isolines
      Trax::IsolineValues isovalues;
      for (auto i : todo_contours)
        isovalues.add(theOptions.isovalues[i]);

      results = contourer.isolines(*contour_input, isovalues);
    }
    else
    {
      // Calculate isobands
      auto isobands = make_isoband_limits(todo_contours, theOptions.limits);
      results = contourer.isobands(*contour_input, isobands);
    }

    // Update results and cache
    for (auto i = 0UL; i < todo_contours.size(); i++)
    {
      Fmi::check_cancelled();

      OGRGeometryPtr tmp(Trax::to_ogr_geom(results[i]).release());

      if (theOutputCRS.get() != nullptr)
        tmp->assignSpatialReference(theOutputCRS.get());  // increments ref count

      // Despeckle even closed isolines (pressure curves). Despeckling returns a null
      // pointer if nothing remains, but an empty result must still be an empty geometry.
      if (theOptions.minarea)
      {
        OGRGeometryPtr despeckled(Fmi::OGR::despeckle(*tmp, *theOptions.minarea));
        if (despeckled)
          tmp = despeckled;
        else
          tmp->empty();
      }

      retval[todo_contours[i]] = tmp;

      const auto hash = contour_cache_keys[todo_contours[i]];
      if (hash != Fmi::bad_hash)
        itsContourCache.insert(hash, tmp);
    }

    return retval;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Produce a cross section contour
 */
// ----------------------------------------------------------------------

std::vector<OGRGeometryPtr> Engine::Impl::crossection(
    NFmiFastQueryInfo &theQInfo,
    const Options &theInputOptions,
    const std::optional<Spine::Parameter> &theZParameter,
    double theLon1,
    double theLat1,
    double theLon2,
    double theLat2,
    std::size_t theSteps)
{
  try
  {
    // Change the contour limits with reverse unit conversion if required, the data
    // values are contoured as they are

    Options theOptions = theInputOptions;
    theOptions.transform();

    // Trivial option checks

    check_crossection_options(theOptions);

    // Verify height parameter is available

    unsigned long zparam = 0;

    if (theZParameter)
    {
      if (!theQInfo.Param(theZParameter->number()))
      {
        std::cerr << "CSection: ZParameter " << theZParameter->name() << " is not available\n";
        // TODO: Give good error message
        return {};
      }
      zparam = theQInfo.ParamIndex();
    }

    // Select the data

    if (!theQInfo.Param(theOptions.parameter.number()))
    {
      std::cerr << "CSection: Parameter " << theOptions.parameter.name() << " is not available\n";
      // TODO: Give good error message
      return {};
    }

    unsigned long param = theQInfo.ParamIndex();

    // Calculate the isocircle points

    const auto isocircle = get_isocircle_points(theLon1, theLat1, theLon2, theLat2, theSteps);
    const auto &coordinates = isocircle.first;
    const auto &distances = isocircle.second;

    // Get the cross section

    // TODO: Q API MUST BE CLEANED UP!

    if (!theQInfo.IsInside(theOptions.time))
    {
      // TODO: Give good error message
      return {};
    }

    if (theQInfo.SizeLevels() == 1)
    {
      // TODO: Give good error message
      return {};
    }

    std::size_t nx = coordinates.size();
    std::size_t ny = theQInfo.SizeLevels();

    NFmiDataMatrix<float> values(nx, ny, std::numeric_limits<float>::quiet_NaN());
    Fmi::CoordinateMatrix coords(nx, ny);

    bool has_some_valid_levelvalues = read_crossection_values(theQInfo,
                                                              theOptions.time,
                                                              theZParameter.has_value(),
                                                              zparam,
                                                              param,
                                                              coordinates,
                                                              distances,
                                                              values,
                                                              coords);

    if (!has_some_valid_levelvalues)
      throw std::runtime_error("The heights for the cross-section are missing");

    // Make sure the y-coordinate is increasing, it may be decreasing for pressure
    // level or model level data.

    if (coords(0, 1) < coords(0, 0))
      flip_levels(values, coords, nx, ny);

    // Don't bother analyzing the grid for cross sections, the Z coordinates
    // should always be fine.

    Fmi::BoolMatrix grid_is_fine(coords.width() - 1, coords.height() - 1, true);
    PaddedGrid data(values, coords, grid_is_fine);

    // results first include isolines, then isobands
    auto nresults = theOptions.isovalues.size() + theOptions.limits.size();

    // The results
    std::vector<OGRGeometryPtr> retval(nresults);

    for (auto icontour = 0UL; icontour < nresults; icontour++)
    {
      Fmi::check_cancelled();

      // Is it an isovalue request?
      bool isovaluerequest = (icontour < theOptions.isovalues.size());

      // Calculate GEOS geometry result
      GeometryPtr geom;
      if (isovaluerequest)
      {
        geom = internal_isoline(data, theOptions.isovalues[icontour], theOptions.interpolation);
      }
      else
      {
        auto i = icontour - theOptions.isovalues.size();
        geom = internal_isoband(data,
                                theOptions.limits[i].lolimit,
                                theOptions.limits[i].hilimit,
                                theOptions.interpolation);
      }

      OGRSpatialReference *sr = nullptr;
      retval[icontour] = geos_to_ogr(geom, sr);
    }

    return retval;
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

Fmi::Cache::CacheStatistics Engine::Impl::getCacheStats() const
{
  Fmi::Cache::CacheStatistics ret;

  ret.insert(std::make_pair("Contour::contour_cache", itsContourCache.statistics()));
  ret.insert(std::make_pair("Contour::analysis_cache", itsAnalysisCache.statistics()));
  ret.insert(std::make_pair("Contour::valid_cells_cache", itsValidCellsCache.statistics()));

  return ret;
}

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet

// ======================================================================
/*!
 * \brief Implementation of Contour::Engine
 */
// ======================================================================

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
// ----------------------------------------------------------------------
/*!
 * \brief The only permitted constructor requires a configfile
 */
// ----------------------------------------------------------------------

Engine::Engine(const std::string &theFileName) : itsImpl(new Impl(theFileName)) {}
// ----------------------------------------------------------------------
/*!
 * \brief Initialize the engine
 */
// ----------------------------------------------------------------------
void Engine::init()
{
  try
  {
    itsImpl->init();

    // Discard projected points which fall outside the valid area for the spatial reference
    // For example eureffin is not valid in the full area of EC Europe data
    CPLSetConfigOption("OGR_ENABLE_PARTIAL_REPROJECTION", "YES");
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Get cache usage report
 */
// ----------------------------------------------------------------------

CacheReportingStruct Engine::getCacheSizes() const
{
  try
  {
    return itsImpl->getCacheSizes();
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

void Engine::preloadAnalysis(const Fmi::CoordinateMatrix &coordinates,
                             const Fmi::SpatialReference &crs) const
{
  itsImpl->preloadAnalysis(coordinates, crs);
}

// ----------------------------------------------------------------------
/*!
 * \brief Empty the caches. Mostly used while testing.
 */
// ----------------------------------------------------------------------

void Engine::clearCache() const
{
  itsImpl->clearCache();
}

// ----------------------------------------------------------------------
/*!
 * \brief The number of grid cells smoothed so far (for tests)
 */
// ----------------------------------------------------------------------

std::size_t Engine::smoothedCells()
{
  return smoothed_cells.load(std::memory_order_relaxed);
}

// ----------------------------------------------------------------------
/*!
 * \brief Shutdown the engine
 */
// ----------------------------------------------------------------------

void Engine::shutdown()
{
  std::cout << "  -- Shutdown requested (contour)\n";
}

// ----------------------------------------------------------------------
/*!
 * \brief Contour
 */
// ----------------------------------------------------------------------

std::vector<OGRGeometryPtr> Engine::contour(std::size_t theDataHash,
                                            const Fmi::SpatialReference &theOutputCRS,
                                            const NFmiDataMatrix<float> &theMatrix,
                                            const Fmi::CoordinateMatrix &theCoordinates,
                                            const Options &theOptions) const
{
  try
  {
    return itsImpl->contour(theDataHash, theOutputCRS, theMatrix, theCoordinates, theOptions);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Contour given Box only
 */
// ----------------------------------------------------------------------

std::vector<OGRGeometryPtr> Engine::contour(std::size_t theDataHash,
                                            const Fmi::SpatialReference &theOutputCRS,
                                            const NFmiDataMatrix<float> &theMatrix,
                                            const Fmi::CoordinateMatrix &theCoordinates,
                                            const Fmi::Box &theClipBox,
                                            const Options &theOptions) const
{
  try
  {
    return itsImpl->contour(
        theDataHash, theOutputCRS, theMatrix, theCoordinates, theClipBox, theOptions);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Cross section
 */
// ----------------------------------------------------------------------

std::vector<OGRGeometryPtr> Engine::crossection(NFmiFastQueryInfo &theQInfo,
                                                const Options &theOptions,
                                                double theLon1,
                                                double theLat1,
                                                double theLon2,
                                                double theLat2,
                                                std::size_t theSteps) const
{
  try
  {
    std::optional<Spine::Parameter> zparam;
    return itsImpl->crossection(
        theQInfo, theOptions, zparam, theLon1, theLat1, theLon2, theLat2, theSteps);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

// ----------------------------------------------------------------------
/*!
 * \brief Cross section
 */
// ----------------------------------------------------------------------

std::vector<OGRGeometryPtr> Engine::crossection(NFmiFastQueryInfo &theQInfo,
                                                const Spine::Parameter &theZParameter,
                                                const Options &theOptions,
                                                double theLon1,
                                                double theLat1,
                                                double theLon2,
                                                double theLat2,
                                                std::size_t theSteps) const
{
  try
  {
    std::optional<Spine::Parameter> zparam(theZParameter);
    return itsImpl->crossection(
        theQInfo, theOptions, zparam, theLon1, theLat1, theLon2, theLat2, theSteps);
  }
  catch (...)
  {
    throw Fmi::Exception::Trace(BCP, "Operation failed!");
  }
}

Fmi::Cache::CacheStatistics Engine::getCacheStats() const
{
  return itsImpl->getCacheStats();
}

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet

// DYNAMIC MODULE CREATION TOOLS

extern "C" void *engine_class_creator(const char *configfile, void * /* user_data */)
{
  return new SmartMet::Engine::Contour::Engine(configfile);
}

extern "C" const char *engine_name()
{
  return "Contour";
}
// ======================================================================
