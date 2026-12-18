#include "PaddedGrid.h"
#include "ShiftedGrid.h"
#include <gis/BoolMatrix.h>
#include <gis/CoordinateMatrix.h>
#include <regression/tframe.h>
#include <trax/GridPoint.h>
#include <array>
#include <cmath>
#include <limits>
#include <memory>

namespace Tests
{
using SmartMet::Engine::Contour::PaddedGrid;
using SmartMet::Engine::Contour::ShiftedGrid;

// Compare every subspan, including rows starting or ending on a shell or wrap point.
bool matches(const Trax::Grid& grid, long j)
{
  const auto* rows = dynamic_cast<const Trax::GridRows*>(&grid);
  if (!rows)
    return false;
  const auto box = grid.bbox();
  std::array<Trax::GridPoint, 10> buffer;
  for (long i = box[0]; i <= box[2] + 1; ++i)
    for (long n = 0; n <= box[2] + 2 - i; ++n)
    {
      if (!rows->read_row(i, j, n, buffer.data()))
        return false;
      for (long k = 0; k < n; ++k)
      {
        const auto& p = buffer[k];
        const float z = grid(i + k, j);
        if (p.x != grid.x(i + k, j) || p.y != grid.y(i + k, j) ||
            !(p.z == z || (std::isnan(p.z) && std::isnan(z))))
          return false;
      }
    }
  return !rows->read_row(box[0] - 1, j, 1, buffer.data()) &&
         !rows->read_row(box[2] + 1, j, 2, buffer.data());
}

void bulk_rows()
{
  NFmiDataMatrix<float> values(6, 5, 0.f);
  for (long i = 0; i < 6; ++i)
    for (long j = 0; j < 5; ++j)
      values[i][j] = 10 * i + j;
  values[2][2] = std::numeric_limits<float>::quiet_NaN();
  values[3][2] = std::numeric_limits<float>::infinity();
  for (int width : {6, 7})
  {
    Fmi::CoordinateMatrix coords(width, 5);
    for (int i = 0; i < width; ++i)
      for (int j = 0; j < 5; ++j)
        coords.set(i, j, 300000 + 10 * i + j, 6000000 + 10 * j + i);
    Fmi::BoolMatrix mask(width - 1, 4, true);
    ShiftedGrid shifted(values, coords, mask, 2);
    PaddedGrid padded(values, coords, mask);
    padded.shell(8e7);
    for (long j = 0; j < 5; ++j)
      if (!matches(shifted, j) || !matches(padded, j))
        TEST_FAILED("Incorrect raw values, shell coordinates or wrap column");

    Trax::GridPoint p;
    for (long j : {-1, 5})
      if (padded.read_row(0, j, 1, &p) || shifted.read_row(0, j, 1, &p))
        TEST_FAILED("Boundary row must use scalar access");

    Fmi::BoolMatrix cropped(width - 1, 4, false);
    cropped.set(2, 1, true);
    cropped.set(3, 2, true);
    PaddedGrid window(values, coords, cropped);
    if (!matches(window, 2))
      TEST_FAILED("Incorrect cropped shell");
    window.values(std::make_shared<ShiftedGrid>(values, coords, mask, 2), 2, 1);
    if (window.read_row(2, 2, 1, &p) || window(2, 2) != values[0][1])
      TEST_FAILED("Offset replacement grid must use scalar access");
  }
  TEST_PASSED();
}

class tests : public tframe::tests
{
  void test() override { TEST(bulk_rows); }
};
}  // namespace Tests

int main()
{
  Tests::tests t;
  return t.run();
}
