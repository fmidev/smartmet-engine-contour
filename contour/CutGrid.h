#pragma once

#include <trax/Grid.h>
#include <trax/InterpolationType.h>
#include <array>
#include <cstddef>
#include <memory>
#include <vector>

namespace Fmi
{
class Box;
class CoordinateMatrix;
class SpatialReference;
}  // namespace Fmi

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
// ----------------------------------------------------------------------
/*!
 * \brief A grid around the globe with the cell at the cut of the map at both edges of the map
 *
 * The coordinates of a grid which goes around the globe jump from one edge of the map to the
 * other between the columns shift-1 and shift of the grid. The cell between them cannot be
 * contoured as such, since its corners are at the opposite edges of the map, but the edges of
 * the map cut it in two: the part from column shift-1 to the cut is at the eastern edge of the
 * map, and the part from the cut to column shift at the western edge.
 *
 * This view of the grid has a column for both edges of the map: column shift is the eastern
 * edge and column shift+1 the western edge. Columns 0...shift-1 of the grid are the same in the
 * view, and columns shift... of the grid are columns shift+2... of the view. The jump is thus
 * between the columns shift and shift+1 of the view, and both parts of the cut cell are
 * contoured. The values at the edges are interpolated from the columns next to the cut.
 *
 * The view is not to be smoothed, the grid is smoothed before the view is made of it.
 */
// ----------------------------------------------------------------------

class CutGrid : public Trax::Grid
{
 public:
  ~CutGrid() override;
  CutGrid() = delete;
  CutGrid(const CutGrid&) = delete;
  CutGrid(CutGrid&&) = delete;
  CutGrid& operator=(const CutGrid&) = delete;
  CutGrid& operator=(CutGrid&&) = delete;

  // The view of a shifted grid, or the grid itself if the cut cannot be located. The cut is
  // located with the coordinates of the grid before they were moved around the globe.
  static std::shared_ptr<const Trax::Grid> create(const std::shared_ptr<const Trax::Grid>& theGrid,
                                                  const Fmi::CoordinateMatrix& theCoordinates,
                                                  const Fmi::SpatialReference& theCRS,
                                                  const Fmi::Box& theClipBox,
                                                  bool all_valid,
                                                  Trax::InterpolationType theInterpolation);

  // The cut is at the given fractions of the cell from column shift-1 to column shift
  // at the eastern and at the western edge of the map
  CutGrid(std::shared_ptr<const Trax::Grid> theGrid,
          double theEastCut,
          double theWestCut,
          const Fmi::Box& theClipBox,
          bool all_valid,
          Trax::InterpolationType theInterpolation);

  double x(long i, long j) const override;
  double y(long i, long j) const override;
  float operator()(long i, long j) const override;
  void set(long i, long j, float z) override;
  bool valid(long i, long j) const override;
  std::size_t width() const override { return itsWidth; }
  std::size_t height() const override { return itsHeight; }
  std::size_t shift() const override { return itsShift + 1; }
  std::array<long, 4> bbox() const override { return itsBBox; }

 private:
  std::shared_ptr<const Trax::Grid> itsGrid;
  long itsShift;  // the shift of the grid
  std::size_t itsWidth;
  std::size_t itsHeight;
  std::array<long, 4> itsBBox{0, 0, -1, -1};

  // The coordinates and the values at an edge of the map on each row, and the cells next to
  // the edge to be contoured
  struct Edge
  {
    std::vector<double> x;
    std::vector<double> y;
    std::vector<float> values;
    std::vector<bool> cells;
  };

  Edge itsEast;
  Edge itsWest;
};

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet
