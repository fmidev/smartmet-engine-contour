#include "PaddedGrid.h"
#include <fmt/format.h>
#include <trax/GridPoint.h>
#include <gis/BoolMatrix.h>
#include <gis/CoordinateMatrix.h>
#include <macgyver/Exception.h>
#include <algorithm>
#include <cmath>
#include <limits>

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
PaddedGrid::PaddedGrid(NFmiDataMatrix<float>& theMatrix,
                       const Fmi::CoordinateMatrix& theCoords,
                       const Fmi::BoolMatrix& theValidCells)
    : itsCoords(theCoords),
      itsValidCells(theValidCells),
      itsMatrix(theMatrix),
      itsNX(theMatrix.NX()),
      itsWidth(theCoords.width()),
      itsHeight(theCoords.height())
{
  if (theCoords.height() != theMatrix.NY() ||
      (theCoords.width() != theMatrix.NX() && theCoords.width() != theMatrix.NX() + 1))
  {
    throw Fmi::Exception(
        BCP,
        fmt::format("Contoured data {}x{} and coordinate dimensions {}x{} mismatch",
                    theMatrix.NX(),
                    theMatrix.NY(),
                    theCoords.width(),
                    theCoords.height()));
  }

  // Expand bbox by one cell of NaN values in all directions for missing value isobands
  const auto box = itsValidCells.bbox();
  itsBBox[0] = box[0] - 1;
  itsBBox[1] = box[1] - 1;
  itsBBox[2] = box[2] + 1;
  itsBBox[3] = box[3] + 1;
}

// The padding rows and columns are on the edges of a square far outside the data, which
// Trax recognizes from the coordinates at its edges. The isoband of missing values covers
// the padding, and its outer ring goes along the edges of the square. The points are evenly
// spaced along the edges so that the ring goes around the square once: the rows of a grid
// do not go from west to east everywhere, for example in a polar map the rows of global
// latlon data are circles around the pole.

double PaddedGrid::x(long i, long j) const
{
  if (i <= mini())
    return -itsMaxCoord;
  if (i >= maxi() + 1)
    return itsMaxCoord;
  if (j <= minj() || j >= maxj() + 1)
    return itsMaxCoord *
           (2.0 * static_cast<double>(i - mini()) / static_cast<double>(maxi() + 1 - mini()) - 1);
  return itsCoords.x(i, j);
}

double PaddedGrid::y(long i, long j) const
{
  if (j <= minj())
    return -itsMaxCoord;
  if (j >= maxj() + 1)
    return itsMaxCoord;
  if (i <= mini() || i >= maxi() + 1)
    return itsMaxCoord *
           (2.0 * static_cast<double>(j - minj()) / static_cast<double>(maxj() + 1 - minj()) - 1);
  return itsCoords.y(i, j);
}

float PaddedGrid::operator()(long i, long j) const
{
  if (i <= mini() || i >= maxi() + 1 || j <= minj() || j >= maxj() + 1)
    return std::numeric_limits<double>::quiet_NaN();
  if (itsValues)
    return (*itsValues)(i - itsValuesI0, j - itsValuesJ0);
  return itsMatrix[i % itsNX][j];
}

bool PaddedGrid::valid(long i, long j) const
{
  // The padding is full of NaN values, and valid if its cells have coordinates: the edges of
  // the cells to be contoured may have points outside the projection
  if (i <= mini() || i >= maxi() || j <= minj() || j >= maxj())
    return (!std::isnan(x(i, j)) && !std::isnan(x(i + 1, j)) && !std::isnan(x(i, j + 1)) &&
            !std::isnan(x(i + 1, j + 1)) && !std::isnan(y(i, j)) && !std::isnan(y(i + 1, j)) &&
            !std::isnan(y(i, j + 1)) && !std::isnan(y(i + 1, j + 1)));
  return itsValidCells(i, j);
}

// Bulk reads (62c1ed4) on 54 SmartMet fields in EPSG 3035 reduced
// serial isoline time by 11.0% and isoband time by 6.9% vs scalar access.
bool PaddedGrid::read_row(long i, long j, std::size_t count, Trax::GridPoint* out) const
{
  // Let scalar access handle the two padding rows and replacement value grids.
  if (itsValues || j <= minj() || j > maxj() || i < mini() || i > maxi() + 1 ||
      count > static_cast<std::size_t>(maxi() + 2 - i) || itsNX == 0)
    return false;

  // Preserve the scalar padding coordinates at the two shell points.
  if (count && i == mini())
  {
    *out++ = {x(i, j), y(i, j), (*this)(i, j)};
    ++i;
    --count;
  }
  if (count && i + static_cast<long>(count) == maxi() + 2)
  {
    const auto last = maxi() + 1;
    out[--count] = {x(last, j), y(last, j), (*this)(last, j)};
  }

  // Only the optional final coordinate column wraps to the first data column.
  for (std::size_t k = 0; k < count; ++k)
  {
    const auto col = i + k;
    out[k] = {itsCoords.x(col, j), itsCoords.y(col, j), itsMatrix[col == itsNX ? 0 : col][j]};
  }
  return true;
}

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet
