#include "NormalGrid.h"
#include <gis/CoordinateMatrix.h>
#include <regression/tframe.h>
#include <trax/GridPoint.h>
#include <array>
#include <cmath>
#include <limits>

namespace Tests
{
void bulk_rows()
{
  NFmiDataMatrix<float> values(5, 3, 0.f);
  Fmi::CoordinateMatrix coords(6, 3, 300000, 6100000, 360000, 6200000);
  Fmi::BoolMatrix mask(5, 2, true);
  SmartMet::Engine::Contour::NormalGrid grid(values, coords, mask);
  const Trax::Grid& scalar = grid;
  const auto* rows = dynamic_cast<const Trax::GridRows*>(&scalar);
  if (!rows)
    TEST_FAILED("NormalGrid does not expose bulk row access");

  for (long i = 0; i < 5; ++i)
    grid.set(i, 2, 10.f + i);
  grid.set(3, 2, std::numeric_limits<float>::quiet_NaN());
  grid.set(4, 2, std::numeric_limits<float>::infinity());
  std::array<Trax::GridPoint, 3> buffer;
  if (!rows->read_row(2, 2, buffer.size(), buffer.data()))
    TEST_FAILED("Valid partial row declined");
  for (long k = 0; k < 3; ++k)
  {
    const auto& p = buffer[k];
    const auto z = scalar(k + 2, 2);
    if (p.x != scalar.x(k + 2, 2) || p.y != scalar.y(k + 2, 2) ||
        !(p.z == z || (std::isnan(p.z) && std::isnan(z))))
      TEST_FAILED("Bulk and scalar values differ");
  }
  if (rows->read_row(3, 2, 3, buffer.data()) || rows->read_row(-1, 0, 1, buffer.data()) ||
      rows->read_row(0, -1, 1, buffer.data()) || rows->read_row(0, 3, 1, buffer.data()) ||
      rows->read_row(6, 0, 1, buffer.data()))
    TEST_FAILED("Out-of-range or wrapped row accepted");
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
