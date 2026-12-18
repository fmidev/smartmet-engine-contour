#pragma once

#include "BaseGrid.h"
#include <newbase/NFmiDataMatrix.h>
#include <array>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace Fmi
{
class BoolMatrix;
class CoordinateMatrix;
}  // namespace Fmi

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
// A Grid which has been surrounded by very large cells containing NaN
// values outside the original grid. This enables us to get missing
// data isobands from areas outside the original grid.

class PaddedGrid : public BaseGrid, public Trax::GridRows
{
 public:
  PaddedGrid() = delete;

  PaddedGrid(const PaddedGrid&) = delete;
  PaddedGrid(PaddedGrid&&) = delete;
  PaddedGrid& operator=(const PaddedGrid&) = delete;
  PaddedGrid& operator=(PaddedGrid&&) = delete;

  PaddedGrid(NFmiDataMatrix<float>& theMatrix,
             const Fmi::CoordinateMatrix& theCoords,
             const Fmi::BoolMatrix& theValidCells);

  void shell(double value) { itsMaxCoord = value; }

  // Read the values of the cells to be contoured from another grid, for example from a
  // smoothed one, instead of the matrix. The other grid may cover only a part of this one
  // starting at column theI0 and row theJ0.
  void values(std::shared_ptr<const Trax::Grid> theValues, long theI0 = 0, long theJ0 = 0)
  {
    itsValues = std::move(theValues);
    itsValuesI0 = theI0;
    itsValuesJ0 = theJ0;
  }
  double shell() const override { return itsMaxCoord; }

  // Provide wrap-around capability for world data

  bool read_row(long i, long j, std::size_t count, Trax::GridPoint* out) const override;

  double x(long i, long j) const override;
  double y(long i, long j) const override;
  float operator()(long i, long j) const override;
  void set(long i, long j, float z) override { itsMatrix[i][j] = z; }

  bool valid(long i, long j) const override;

  std::size_t width() const override { return itsWidth; }
  std::size_t height() const override { return itsHeight; }

  // We expand the grid by one cell in all directions to surround the data with missing values
  std::array<long, 4> bbox() const override { return itsBBox; }

 private:
  long mini() const { return itsBBox[0]; }
  long minj() const { return itsBBox[1]; }
  long maxi() const { return itsBBox[2]; }
  long maxj() const { return itsBBox[3]; }

  const Fmi::CoordinateMatrix& itsCoords;
  const Fmi::BoolMatrix& itsValidCells;
  NFmiDataMatrix<float>& itsMatrix;
  std::shared_ptr<const Trax::Grid> itsValues;  // optional replacement for the matrix values
  long itsValuesI0 = 0;                         // the position of itsValues in this grid
  long itsValuesJ0 = 0;
  const std::size_t itsNX;     // coordinates width
  const std::size_t itsWidth;  // data width
  const std::size_t itsHeight;

  std::array<long, 4> itsBBox{};  // limits for cell iteration

  double itsMaxCoord = 1e10;

};  // class PaddedGrid
}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet
