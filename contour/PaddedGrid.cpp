#include "PaddedGrid.h"
#include <fmt/format.h>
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

// Provide wrap-around capability for world data. The padding rows and columns continue the
// first and last rows and columns of the cells to be contoured outwards. The rows and columns
// beyond those may be outside the projection, for example the antipode of the center of a
// polar Lambert azimuthal equal area projection has no coordinates.

double PaddedGrid::x(long i, long j) const
{
  if (i <= mini())
    return -itsMaxCoord;
  if (i >= maxi() + 1)
    return itsMaxCoord;

  auto pos = std::min(std::max(minj() + 1, j), maxj());
  return itsCoords.x(i, pos);
}

double PaddedGrid::y(long i, long j) const
{
  if (j <= minj())
    return -itsMaxCoord;
  if (j >= maxj() + 1)
    return itsMaxCoord;

  auto pos = std::min(std::max(mini() + 1, i), maxi());
  return itsCoords.y(pos, j);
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

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet
