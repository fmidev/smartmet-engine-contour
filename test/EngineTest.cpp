#include "../contour/Options.h"
#include "Engine.h"
#include <boost/timer/timer.hpp>
#include <engines/querydata/Engine.h>
#include <engines/querydata/Q.h>
#include <fmt/format.h>
#include <gis/Box.h>
#include <gis/CoordinateMatrix.h>
#include <gis/CoordinateTransformation.h>
#include <gis/OGR.h>
#include <gis/SpatialReference.h>
#include <macgyver/DateTime.h>
#include <macgyver/Hash.h>
#include <macgyver/StringConversion.h>
#include <newbase/NFmiArea.h>
#include <newbase/NFmiMetTime.h>
#include <newbase/NFmiPoint.h>
#include <regression/tframe.h>
#include <spine/Options.h>
#include <spine/Parameter.h>
#include <spine/Reactor.h>
#include <timeseries/ParameterFactory.h>
#include <trax/SmoothOptions.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <future>
#include <iostream>
#include <limits>
#include <memory>
#include <ogr_api.h>
#include <ogr_geometry.h>
#include <optional>
#include <string>
#include <vector>

class NFmiFastQueryInfo;
namespace Fmi
{
class CoordinateMatrix;
}  // namespace Fmi
template <class T>
class NFmiDataMatrix;

using namespace std;

std::shared_ptr<SmartMet::Engine::Querydata::Engine> qengine;
std::shared_ptr<SmartMet::Engine::Contour::Engine> contour;

// Note: pal_skandinavia = stereographic,20,90,60:6,51.3,49,70.2

namespace Tests
{
// ----------------------------------------------------------------------

void lines()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("pal_skandinavia");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  // Full data area
  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 100, 100);

  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  // Temperature for 200808061200 UTC:
  // Min:6.01 Mean:14.84 Max:25.95

  // below the minimum we get nothing
  {
    std::vector<double> isovalues{0};
    Engine::Contour::Options opt(temperature, t, isovalues);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok = "";
    if (result != ok)
      TEST_FAILED("Isovalue: 0\n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  // above the maximum we get nothing
  {
    std::vector<double> isovalues{30};
    Engine::Contour::Options opt(temperature, t, isovalues);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, Box::identity(), 1);
    string ok = "";
    if (result != ok)
      TEST_FAILED("Isovalue: 30\n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  // should get something smallish just below the max
  {
    std::vector<double> isovalues{25};
    Engine::Contour::Options opt(temperature, t, isovalues);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());

    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);

    string ok =
        "M0 96.3 0.6 96.6 0.7 96.7 1.5 97.1 1.8 97.3 2.2 97.7 2.5 98 3 98.5 3.1 98.7 3.5 99.3 3.7 "
        "100M35.2 100 35.8 99.9 36.1 100";

    if (result != ok)
      TEST_FAILED("Isovalue: 25\n\tExpected: " + ok + "\n\tObtained: " + result);

    // test another resolution
    result = Fmi::OGR::exportToSvg(*geom, area, 2);

    ok = "M0 96.31 0.63 96.64 0.75 96.71 1.49 97.12 1.78 97.32 2.24 97.7 2.55 97.99 2.99 98.5 3.12 "
         "98.66 3.5 99.33 3.68 100M35.17 100 35.82 99.93 36.06 100";
    if (result != ok)
      TEST_FAILED("Isovalue: 25\n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  // Smoothen the data a little
  {
    std::vector<double> isovalues{25};
    Engine::Contour::Options opt(temperature, t, isovalues);
    opt.filter_size = 1;
    opt.filter_degree = 1;

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok =
        "M0 96.3 0.7 96.6 0.7 96.7 1.5 97.1 1.7 97.3 2.2 97.7 2.5 98 3 98.5 3.1 98.7 3.6 99.3 3.7 "
        "99.6 3.9 100";
    if (result != ok)
      TEST_FAILED("Isovalue: 25 smoothed\n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

void fills()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("pal_skandinavia");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  // Full data area
  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 100, 100);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  // Temperature for 200808061200 UTC:
  // Min:6.01 Mean:14.84 Max:25.95

  // below the minimum we get nothing
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(0.0, 5.0));
    Engine::Contour::Options opt(temperature, t, limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok = "";
    if (result != ok)
      TEST_FAILED("Isoband: 0-5\n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  // above the maximum we get nothing
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(30.0, 100.0));
    Engine::Contour::Options opt(temperature, t, limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok = "";
    if (result != ok)
      TEST_FAILED("Isoband: 30-100\n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  // should get something smallish just below the max
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(25.5, 30.0));
    Engine::Contour::Options opt(temperature, t, limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok =
        "M0 100 0 99.3 0 98.7 0 98 0 97.4 0.7 97.9 0.9 98 1.5 98.6 1.6 98.7 2.2 99.3 2.2 99.4 2.6 "
        "100 2.2 100 1.5 100 0.7 100Z";

    if (result != ok)
      TEST_FAILED("Isoband (1 decimal): 25.5-30\n\tExpected: " + ok + "\n\tObtained: " + result);

    // test another resolution too
    result = Fmi::OGR::exportToSvg(*geom, area, 2);
    ok = "M0 100 0 99.33 0 98.66 0 97.99 0 97.42 0.75 97.87 0.92 97.99 1.49 98.58 1.56 98.66 2.16 "
         "99.33 2.24 99.42 2.6 100 2.24 100 1.49 100 0.75 100Z";
    if (result != ok)
      TEST_FAILED("Isoband (2 decimals): 25.5-30 \n\tExpected: " + ok + "\n\tObtained: " + result);
  }

  // Smoothen the data a little
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(25.5, 30.0));
    Engine::Contour::Options opt(temperature, t, limits);
    opt.filter_size = 1;
    opt.filter_degree = 1;

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok =
        "M0 100 0 99.3 0 98.7 0 98 0 97.4 0.7 97.9 0.8 98 1.5 98.6 1.6 98.7 2.1 99.3 2.2 99.4 2.6 "
        "100 2.2 100 1.5 100 0.7 100Z";

    if (result != ok)
      TEST_FAILED("Smoothened isoband: 25.5-30\n\tExpected: " + ok + "\n\tObtained: " + result);
  }
  TEST_PASSED();
}

// ----------------------------------------------------------------------

// Exercise the Trax grid smoother path (Options::smoother), independent of the
// legacy Savitzky-Golay filter_size/filter_degree path.

void open_limits()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("pal_skandinavia");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 100, 100);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  // Temperature for 200808061200 UTC:
  // Min:6.01 Mean:14.84 Max:25.95

  // A missing limit is not the limit zero: nothing is below zero, everything is above it.
  // The results must not share a cache entry.

  std::string below;
  std::string above;

  for (int i = 0; i < 2; i++)
  {
    std::vector<Engine::Contour::Range> limits;
    if (i == 0)
      limits.push_back(Engine::Contour::Range(std::optional<double>(), std::optional<double>(0.0)));
    else
      limits.push_back(Engine::Contour::Range(std::optional<double>(0.0), std::optional<double>()));
    Engine::Contour::Options opt(temperature, t, limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());
    const std::string result = (geom ? Fmi::OGR::exportToSvg(*geom, area, 1) : std::string());
    if (i == 0)
      below = result;
    else
      above = result;
  }

  if (!below.empty())
    TEST_FAILED("Isoband below zero should be empty, got " + below);
  if (above.empty())
    TEST_FAILED("Isoband above zero should cover the data, got nothing");

  TEST_PASSED();
}

// ----------------------------------------------------------------------

void trax_smoother()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("pal_skandinavia");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 100, 100);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  auto svg_isoband = [&](const std::optional<Trax::SmoothOptions> &smoother) -> string
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(25.5, 30.0));
    Engine::Contour::Options opt(temperature, t, limits);
    opt.smoother = smoother;

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geom = *(contour->contour(qhash, crs, *matrix, *coords, opt).begin());
    return Fmi::OGR::exportToSvg(*geom, area, 1);
  };

  // A box smoother (radius 1, single pass) must change the contour, and the
  // result is anchored as a regression golden value.
  {
    Trax::SmoothOptions box;
    box.method = Trax::SmoothMethod::Box;
    box.radius = 1;
    box.passes = 1;

    auto plain = svg_isoband(std::nullopt);
    auto smoothed = svg_isoband(box);

    if (smoothed == plain)
      TEST_FAILED("Box smoother did not change the isoband 25.5-30:\n\t" + smoothed);

    string ok =
        "M0 100 0 99.3 0 98.7 0 98 0 97.7 0.7 97.9 0.8 98 1.5 98.6 1.6 98.7 2.1 99.3 2.2 99.6 2.4 "
        "100 2.2 100 1.5 100 0.7 100Z";
    if (smoothed != ok)
      TEST_FAILED("Box-smoothed isoband 25.5-30\n\tExpected: " + ok + "\n\tObtained: " + smoothed);
  }

  // An inactive smoother (radius 0) must be a no-op: identical to no smoother.
  {
    Trax::SmoothOptions inactive;
    inactive.method = Trax::SmoothMethod::Box;
    inactive.radius = 0;
    if (svg_isoband(inactive) != svg_isoband(std::nullopt))
      TEST_FAILED("Inactive box smoother changed the result");
  }

  // The median smoother must also run and produce a non-empty contour.
  {
    Trax::SmoothOptions median;
    median.method = Trax::SmoothMethod::Median;
    median.radius = 1;
    median.passes = 1;
    if (svg_isoband(median).empty())
      TEST_FAILED("Median smoother produced an empty isoband 25.5-30");
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

void crossection()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("hbm");
  Fmi::DateTime t = Fmi::DateTime::from_string("2014-07-28 02:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("TemperatureSea");
  q->param(temperature.number());

  // Full data area

  Box area = Box::identity();

  double lon1 = 24.9;
  double lat1 = 60.2;  // Helsinki
  double lon2 = 24.7;
  double lat2 = 59.4;  // Tallinna
  std::size_t steps = 3;

  // Min:1.80 Mean:10.15 Max:24.60
  // At the bottom of the Finnish Gulf it is about 4-5 degrees,
  // at the surface around 20 degrees at best

  // with a large isoband we get the sea cross section
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(0, 30));
    Engine::Contour::Options opt(temperature, t, limits);

    std::shared_ptr<NFmiFastQueryInfo> qInfo = q->info();

    auto geom = *(contour->crossection(*qInfo, opt, lon1, lat1, lon2, lat2, steps).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok =
        "M29.9 0 29.9 5 29.9 10 29.9 15 29.9 20 29.9 25 59.8 30 59.8 25 89.7 20 89.7 15 89.7 10 "
        "89.7 5 89.7 0 59.8 0Z";

    if (result != ok)
      TEST_FAILED("Expected: " + ok + "\n\tObtained: " + result);
  }

  // just above minimum should be at the bottom of the sea
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(0, 5.0));
    Engine::Contour::Options opt(temperature, t, limits);
    std::shared_ptr<NFmiFastQueryInfo> qInfo = q->info();

    auto geom = *(contour->crossection(*qInfo, opt, lon1, lat1, lon2, lat2, steps).begin());

    auto result = Fmi::OGR::exportToSvg(*geom, area, 1);
    string ok = "M54.5 25 59.8 30 59.8 25 74.7 22.5 59.8 20.3Z";
    if (result != ok)
      TEST_FAILED("Expected: " + ok + "\n\tObtained: " + result);
  }

  // A unit conversion applies to the limits: the band 100...130 of the values plus 100
  // is the band 0...30 of the data
  {
    std::vector<Engine::Contour::Range> limits;
    limits.push_back(Engine::Contour::Range(100, 130));
    Engine::Contour::Options opt(temperature, t, limits);
    opt.transformation(1.0, 100.0);

    std::shared_ptr<NFmiFastQueryInfo> qInfo = q->info();

    auto geom = *(contour->crossection(*qInfo, opt, lon1, lat1, lon2, lat2, steps).begin());

    std::string result = (geom ? Fmi::OGR::exportToSvg(*geom, area, 1) : "");
    string ok =
        "M29.9 0 29.9 5 29.9 10 29.9 15 29.9 20 29.9 25 59.8 30 59.8 25 89.7 20 89.7 15 89.7 10 "
        "89.7 5 89.7 0 59.8 0Z";

    if (result != ok)
      TEST_FAILED("Expected: " + ok + "\n\tObtained: " + result);
  }
  TEST_PASSED();
}

// ----------------------------------------------------------------------

void crossection_pressure_levels()
{
  // Pressure levels decrease upwards, hence the cross section code must flip the vertical
  // coordinates. A band containing all temperatures must span all the pressure levels.

  using namespace SmartMet;

  auto q = qengine->get("ecmwf_skandinavia_painepinta");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-09-09 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  double minlevel = 1e9;
  double maxlevel = -1e9;
  for (q->resetLevel(); q->nextLevel();)
  {
    minlevel = std::min(minlevel, static_cast<double>(q->levelValue()));
    maxlevel = std::max(maxlevel, static_cast<double>(q->levelValue()));
  }

  std::vector<Engine::Contour::Range> limits;
  limits.push_back(Engine::Contour::Range(-100, 100));
  Engine::Contour::Options opt(temperature, t, limits);
  std::shared_ptr<NFmiFastQueryInfo> qInfo = q->info();

  // Helsinki - Oulu
  auto geom = *(contour->crossection(*qInfo, opt, 24.94, 60.17, 25.47, 65.01, 10).begin());
  if (!geom || geom->IsEmpty())
    TEST_FAILED("Cross section is empty");

  OGREnvelope env;
  geom->getEnvelope(&env);
  if (std::abs(env.MinY - minlevel) > 1e-6 || std::abs(env.MaxY - maxlevel) > 1e-6)
    TEST_FAILED("Cross section should span levels " + std::to_string(minlevel) + "..." +
                std::to_string(maxlevel) + ", got " + std::to_string(env.MinY) + "..." +
                std::to_string(env.MaxY));
  TEST_PASSED();
}

// ----------------------------------------------------------------------

void speed()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("ecmwf_maailma_pinta");
  Fmi::DateTime t = Fmi::DateTime::from_string("2015-03-13 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  // Full data area

  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 100, 100);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  {
    std::cout << std::endl;
    boost::timer::auto_cpu_timer totaltimer(2, "\tAll contouring took %t sec CPU, %w sec real\n");

    for (int i = -50; i < 50; i += 2)
    {
      double lolimit = i;
      double hilimit = i + 2;

      std::string report = ("\tIsoband " + Fmi::to_string(lolimit) + "..." +
                            Fmi::to_string(hilimit) + " took %t sec CPU, %w sec real\n");
      boost::timer::auto_cpu_timer timer(2, report);

      std::vector<Engine::Contour::Range> limits;
      limits.push_back(Engine::Contour::Range(lolimit, hilimit));
      Engine::Contour::Options opt(temperature, t, limits);

      auto valueshash = qhash;
      Fmi::hash_combine(valueshash, opt.data_hash_value());
      if (opt.level)
        q->selectLevel(*opt.level);

      auto matrix = qengine->getValues(q, valueshash, opt.time);
      auto geoms = contour->contour(qhash, crs, *matrix, *coords, opt);
    }
  }
  TEST_PASSED();
}

void speed_all_at_once()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("ecmwf_maailma_pinta");
  Fmi::DateTime t = Fmi::DateTime::from_string("2015-03-13 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  // Full data area

  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 100, 100);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  {
    std::cout << std::endl;
    boost::timer::auto_cpu_timer totaltimer(2, "\tAll contouring took %t sec CPU, %w sec real\n");

    std::vector<Engine::Contour::Range> limits;
    for (int i = -50; i < 50; i += 2)
    {
      double lolimit = i;
      double hilimit = i + 2;
      limits.push_back(Engine::Contour::Range(lolimit, hilimit));
    }

    Engine::Contour::Options opt(temperature, t, limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geoms = contour->contour(qhash, crs, *matrix, *coords, opt);
  }
  TEST_PASSED();
}

// ----------------------------------------------------------------------

void pressure()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("ecmwf_pressure");
  Fmi::DateTime t = Fmi::DateTime::from_string("2016-04-25 09:00");
  Spine::Parameter pressure = TimeSeries::ParameterFactory::instance().parse("Pressure");
  q->param(pressure.number());

  // Full data area

  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 360, 180);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  {
    std::cout << std::endl;
    boost::timer::auto_cpu_timer totaltimer(2, "\tAll contouring took %t sec CPU, %w sec real\n");

    for (int i = 950; i <= 1050; i += 5)
    // for (int i = 1000; i <= 1000; i += 5)
    {
      double value = i;

      std::string report =
          ("\tIsoline " + Fmi::to_string(value) + " took %t sec CPU, %w sec real\n");
      boost::timer::auto_cpu_timer timer(2, report);

      std::vector<double> isolines;
      isolines.push_back(value);
      Engine::Contour::Options opt(pressure, t, isolines);

      auto valueshash = qhash;
      Fmi::hash_combine(valueshash, opt.data_hash_value());
      if (opt.level)
        q->selectLevel(*opt.level);

      auto matrix = qengine->getValues(q, valueshash, opt.time);
      auto geoms = contour->contour(qhash, crs, *matrix, *coords, opt);
    }
  }
  TEST_PASSED();
}

void pressure_all_at_once()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("ecmwf_pressure");
  Fmi::DateTime t = Fmi::DateTime::from_string("2016-04-25 09:00");
  Spine::Parameter pressure = TimeSeries::ParameterFactory::instance().parse("Pressure");
  q->param(pressure.number());

  // Full data area

  auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
  auto world2 = q->area().XYToWorldXY(q->area().TopRight());
  Box area(world1.X(), world1.Y(), world2.X(), world2.Y(), 360, 180);
  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  {
    std::cout << std::endl;
    boost::timer::auto_cpu_timer totaltimer(2, "\tAll contouring took %t sec CPU, %w sec real\n");

    std::vector<double> isolines;
    for (int i = 950; i <= 1050; i += 5)
    {
      isolines.push_back(i);
    }

    Engine::Contour::Options opt(pressure, t, isolines);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    if (opt.level)
      q->selectLevel(*opt.level);

    auto matrix = qengine->getValues(q, valueshash, opt.time);
    auto geoms = contour->contour(qhash, crs, *matrix, *coords, opt);
  }
  TEST_PASSED();
}

// ----------------------------------------------------------------------

// An empty contour is an empty geometry also when small polygons are removed with minarea.
// The despeckling returns a null pointer for an empty result, which used to be returned as such.

void empty_contour_with_minarea()
{
  using namespace SmartMet;

  auto q = qengine->get("pal_skandinavia");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  std::size_t qhash = Engine::Querydata::hash_value(q);
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q);

  // Temperature for 200808061200 UTC: Min:6.01 Mean:14.84 Max:25.95

  // Nothing is below the minimum
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(-10.0, 0.0)};
  Engine::Contour::Options opt(temperature, t, limits);

  auto valueshash = qhash;
  Fmi::hash_combine(valueshash, opt.data_hash_value());
  auto matrix = qengine->getValues(q, valueshash, opt.time);

  contour->clearCache();
  auto geom = contour->contour(qhash, crs, *matrix, *coords, opt).at(0);
  if (!geom || !geom->IsEmpty())
    TEST_FAILED("Expected an empty geometry without minarea");

  opt.minarea = 1;
  geom = contour->contour(qhash, crs, *matrix, *coords, opt).at(0);
  if (!geom)
    TEST_FAILED("Expected an empty geometry with minarea, got a null pointer");
  if (!geom->IsEmpty())
    TEST_FAILED("Expected an empty geometry with minarea");

  // And once more from the cache
  geom = contour->contour(qhash, crs, *matrix, *coords, opt).at(0);
  if (!geom)
    TEST_FAILED("Expected an empty geometry with minarea from the cache, got a null pointer");

  // A polygon larger than the limit is not affected
  std::vector<Engine::Contour::Range> all_limits{Engine::Contour::Range(0.0, 30.0)};
  Engine::Contour::Options all_opt(temperature, t, all_limits);
  all_opt.minarea = 1;
  geom = contour->contour(qhash, crs, *matrix, *coords, all_opt).at(0);
  if (!geom || geom->IsEmpty())
    TEST_FAILED("Expected a polygon for all values with minarea");

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// Area of a geometry, zero for an empty or missing one

double geometry_area(const OGRGeometryPtr &theGeom)
{
  if (!theGeom || theGeom->IsEmpty())
    return 0;
  return OGR_G_Area(OGRGeometry::ToHandle(theGeom.get()));
}

// A regular grid with 1 km spacing in EPSG:3067 coordinates

Fmi::CoordinateMatrix regular_grid(std::size_t nx, std::size_t ny)
{
  return {nx, ny, 500000.0, 7000000.0, 500000.0 + 1000.0 * (nx - 1), 7000000.0 + 1000.0 * (ny - 1)};
}

// The same grid filled point by point, as for example the coordinates of stations are. Its
// hash value is bad, since the hash value of a coordinate matrix does not describe the
// coordinates changed with set().

Fmi::CoordinateMatrix grid_set_by_point(std::size_t nx, std::size_t ny, double x0, double y0)
{
  Fmi::CoordinateMatrix coords(nx, ny);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
      coords.set(i, j, x0 + 1000.0 * i, y0 + 1000.0 * j);
  return coords;
}

// ----------------------------------------------------------------------

void preload_analysis()
{
  using namespace SmartMet;
  const auto coords = regular_grid(71, 51);
  const Fmi::SpatialReference crs("EPSG:3067");
  const Spine::SmartMetEngine &engine = *contour;
  auto stats = [&] { return engine.getCacheStats().at("Contour::analysis_cache"); };
  const auto before = stats();
  contour->preloadAnalysis(grid_set_by_point(3, 3, 500000, 7000000), crs);
  if (stats().inserts != before.inserts)
    TEST_FAILED("Uncacheable coordinates were preloaded");
  contour->preloadAnalysis(coords, crs);
  contour->preloadAnalysis(coords, crs);
  const auto ready = stats();
  if (ready.inserts != before.inserts + 1 || ready.hits != before.hits + 1)
    TEST_FAILED("Expected reuse of one preloaded analysis");

  const auto t = Fmi::DateTime::from_string("2008-08-06 12:00");
  const auto parameter = TimeSeries::ParameterFactory::instance().parse("Temperature");
  const Engine::Contour::Options options(
      parameter, t, std::vector<Engine::Contour::Range>{Engine::Contour::Range(0.0, 2.0)});
  NFmiDataMatrix<float> values(71, 51, 1.0F);
  auto result = contour->contour(751200, crs, values, coords, options);
  if (stats().hits != ready.hits + 1 ||
      std::abs(geometry_area(result.at(0)) - 70000.0 * 50000.0) > 1)
    TEST_FAILED("First contour did not reuse the prepared grid correctly");
  contour->preloadAnalysis(coords, Fmi::SpatialReference("EPSG:3857"));
  if (stats().inserts != ready.inserts + 1)
    TEST_FAILED("Another CRS should have its own analysis");
  TEST_PASSED();
}

// Cold requests for different fields on one grid should share the analysis.
// Use different data hashes so the contour cache cannot satisfy any request.
void concurrent_analysis()
{
  using namespace SmartMet;
  const auto coords = regular_grid(127, 93);
  const Fmi::SpatialReference crs("EPSG:3067");
  const auto t = Fmi::DateTime::from_string("2008-08-06 12:00");
  const auto parameter = TimeSeries::ParameterFactory::instance().parse("Temperature");
  const Engine::Contour::Options options(
      parameter, t, std::vector<Engine::Contour::Range>{Engine::Contour::Range(0.0, 2.0)});
  const Spine::SmartMetEngine &engine = *contour;
  auto hits = [&] { return engine.getCacheStats().at("Contour::analysis_cache").hits; };
  const auto before = hits();
  std::promise<void> start;
  auto go = start.get_future().share();
  std::vector<std::future<double>> tasks;
  for (int i = 0; i < 16; ++i)
    tasks.push_back(std::async(std::launch::async, [&, i] {
      NFmiDataMatrix<float> values(127, 93, i % 2 ? 1.0F : 3.0F);
      go.wait();
      return geometry_area(contour->contour(751000 + i, crs, values, coords, options).at(0));
    }));
  start.set_value();
  for (int i = 0; i < 16; ++i)
    if (std::abs(tasks[i].get() - (i % 2 ? 126000.0 * 92000.0 : 0.0)) > 1)
      TEST_FAILED("Incorrect geometry on shared grid");
  if (hits() != before + 15)
    TEST_FAILED("Expected all other requests to reuse the first analysis entry");
  TEST_PASSED();
}

// With closed_range the upper limit belongs to the highest isoband of the request only.
// The isobands are cached one by one, and the result of a request must not depend on
// which of its isobands happened to be in the cache: an isoband calculated as the highest
// one of an earlier request is not the same as when a higher isoband is also requested.

void closed_range_and_cache()
{
  using namespace SmartMet;

  const std::size_t nx = 3;
  const std::size_t ny = 3;

  // All values are exactly at the limit between the two isobands
  auto coords = regular_grid(nx, ny);
  NFmiDataMatrix<float> values(nx, ny, 10.0F);

  Fmi::SpatialReference crs("EPSG:3067");

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");

  const Engine::Contour::Range low(0.0, 10.0);
  const Engine::Contour::Range high(10.0, 20.0);

  Engine::Contour::Options both(temperature, t, std::vector<Engine::Contour::Range>{low, high});
  Engine::Contour::Options low_only(temperature, t, std::vector<Engine::Contour::Range>{low});
  Engine::Contour::Options high_only(temperature, t, std::vector<Engine::Contour::Range>{high});

  const std::size_t hash = 234567;
  const double full_area = 2000.0 * 2000.0;

  auto check = [&](const std::string &theName,
                   const Engine::Contour::Options &theOptions,
                   const std::vector<double> &theExpected) -> std::string
  {
    auto geoms = contour->contour(hash, crs, values, coords, theOptions);
    for (auto i = 0UL; i < theExpected.size(); i++)
    {
      auto area = geometry_area(geoms.at(i));
      if (std::abs(area - theExpected[i]) > 1)
        return theName + ": expected area " + std::to_string(theExpected[i]) + " for isoband " +
               std::to_string(i) + ", got " + std::to_string(area);
    }
    return {};
  };

  std::string msg;

  // Nothing in the cache: the value 10 belongs to the higher isoband only
  contour->clearCache();
  if (!(msg = check("both isobands", both, {0, full_area})).empty())
    TEST_FAILED(msg);

  // The lower isoband alone includes its upper limit
  if (!(msg = check("lower isoband alone after both", low_only, {full_area})).empty())
    TEST_FAILED(msg);

  // The lower isoband is first calculated alone
  contour->clearCache();
  if (!(msg = check("lower isoband alone", low_only, {full_area})).empty())
    TEST_FAILED(msg);
  if (!(msg = check("both isobands after the lower one", both, {0, full_area})).empty())
    TEST_FAILED(msg);

  // The higher isoband is in the cache, the lower one is calculated alone but is not
  // the highest isoband of the request
  contour->clearCache();
  if (!(msg = check("higher isoband alone", high_only, {full_area})).empty())
    TEST_FAILED(msg);
  if (!(msg = check("both isobands after the higher one", both, {0, full_area})).empty())
    TEST_FAILED(msg);

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// A bad hash value cannot tell grids or data apart, hence nothing may be cached by it: neither
// the analysis of a grid, its cells to be contoured nor the contours.

void bad_hashes()
{
  using namespace SmartMet;

  const std::size_t nx = 3;
  const std::size_t ny = 3;
  const double full_area = 2000.0 * 2000.0;

  Fmi::SpatialReference crs("EPSG:3067");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  Engine::Contour::Options opt(
      temperature, t, std::vector<Engine::Contour::Range>{Engine::Contour::Range(0.0, 2.0)});

  NFmiDataMatrix<float> ones(nx, ny, 1.0F);
  NFmiDataMatrix<float> fives(nx, ny, 5.0F);

  // Two grids of the same size 100 km apart

  auto west = grid_set_by_point(nx, ny, 500000, 7000000);
  auto east = grid_set_by_point(nx, ny, 600000, 7000000);
  if (west.hashValue() != Fmi::bad_hash || east.hashValue() != Fmi::bad_hash)
    TEST_FAILED("The hash value of a grid filled point by point should be bad, as in gis 26.12.17");

  contour->clearCache();

  // The western grid has no cells in a tile of the eastern grid, which has all its cells there

  Fmi::Box tile(600000, 7000000, 602000, 7002000, 100, 100);
  auto area = geometry_area(contour->contour(1001, crs, ones, west, tile, opt).at(0));
  if (area != 0)
    TEST_FAILED("The western grid should have nothing in the tile, got area " +
                std::to_string(area));
  area = geometry_area(contour->contour(1002, crs, ones, east, tile, opt).at(0));
  if (std::abs(area - full_area) > 1)
    TEST_FAILED("The eastern grid should fill the tile after the western grid, got area " +
                std::to_string(area));

  // The contours of the same data on a grid with a bad hash value are calculated anew

  auto geom = contour->contour(2001, crs, ones, west, opt).at(0);
  geom = contour->contour(2001, crs, ones, east, opt).at(0);
  OGREnvelope env;
  if (geom && !geom->IsEmpty())
    geom->getEnvelope(&env);
  if (!geom || geom->IsEmpty() || env.MinX < 600000 - 1)
    TEST_FAILED("The isoband of the eastern grid should begin at x=600000, got x=" +
                std::to_string(env.MinX));

  // The contours of data with a bad hash value are calculated anew

  auto coords = regular_grid(nx, ny);
  area = geometry_area(contour->contour(Fmi::bad_hash, crs, ones, coords, opt).at(0));
  if (std::abs(area - full_area) > 1)
    TEST_FAILED("The values 1 should fill the isoband 0...2, got area " + std::to_string(area));
  area = geometry_area(contour->contour(Fmi::bad_hash, crs, fives, coords, opt).at(0));
  if (area != 0)
    TEST_FAILED("The values 5 should have nothing in the isoband 0...2, got area " +
                std::to_string(area));

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// A grid whose rows run from north to south is flipped before contouring. The mask of the
// cells overlapping the clipping box must follow the flip, or the cells on the opposite
// side of the grid are contoured instead of the ones in the box.

void flipped_grid_tile()
{
  using namespace SmartMet;

  const std::size_t nx = 3;
  const std::size_t ny = 5;

  Fmi::CoordinateMatrix coords(
      nx, ny, 500000.0, 7000000.0 + 1000.0 * (ny - 1), 500000.0 + 1000.0 * (nx - 1), 7000000.0);
  NFmiDataMatrix<float> values(nx, ny, 0.0F);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
      values[i][j] = i + j;

  Fmi::SpatialReference crs("EPSG:3067");

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(-100.0, 100.0)};
  Engine::Contour::Options opt(temperature, t, limits);

  // The northernmost row of cells covers y = 7003000...7004000
  Fmi::Box tile(500000, 7003200, 502000, 7004000, 100, 100);

  contour->clearCache();
  auto geom = contour->contour(123456, crs, values, coords, tile, opt).at(0);

  if (!geom || geom->IsEmpty())
    TEST_FAILED("The contour of the tile is empty");

  OGREnvelope env;
  geom->getEnvelope(&env);
  if (env.MaxY < 7003200)
    TEST_FAILED("The contour should cover the tile at y=7003200...7004000, got y=" +
                std::to_string(env.MinY) + "..." + std::to_string(env.MaxY));

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// Smoothing must use the same data for a tile as for the whole grid. The values outside
// the cells of the tile used to be missing for the smoother, and hence the contours
// changed near the edges of the tile.

void smoothed_tile()
{
  using namespace SmartMet;

  const std::size_t nx = 12;
  const std::size_t ny = 12;

  auto coords = regular_grid(nx, ny);
  // Blocks of 3x3 grid points with low and high values in turns
  NFmiDataMatrix<float> values(nx, ny, 0.0F);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
      values[i][j] = ((i / 3 + j / 3) % 2 == 0 ? 0 : 10) + 0.01 * i;

  Fmi::SpatialReference crs("EPSG:3067");

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 5.0)};

  // A tile in the middle of the grid, the edges are not at the grid lines
  const double x1 = 503300;
  const double y1 = 7002600;
  const double x2 = 507700;
  const double y2 = 7006400;
  Fmi::Box tile(x1, y1, x2, y2, 100, 100);

  OGRLinearRing ring;
  ring.addPoint(x1, y1);
  ring.addPoint(x2, y1);
  ring.addPoint(x2, y2);
  ring.addPoint(x1, y2);
  ring.addPoint(x1, y1);
  OGRPolygon rect;
  rect.addRing(&ring);

  auto area_in_tile = [&rect](const OGRGeometryPtr &theGeom) -> double
  {
    if (!theGeom || theGeom->IsEmpty())
      return 0;
    OGRGeometryPtr clipped(theGeom->Intersection(&rect));
    return geometry_area(clipped);
  };

  auto test_smoother = [&](const std::string &theName,
                           const Engine::Contour::Options &theOptions) -> std::string
  {
    const std::size_t hash = 345678;

    contour->clearCache();
    auto untiled = contour->contour(hash, crs, values, coords, theOptions).at(0);
    contour->clearCache();
    auto tiled = contour->contour(hash, crs, values, coords, tile, theOptions).at(0);

    auto expected = area_in_tile(untiled);
    auto obtained = area_in_tile(tiled);

    if (expected < 1000)
      return theName + ": the test is useless, the isoband does not reach the tile";
    if (std::abs(expected - obtained) > 1)
      return theName + ": expected isoband area " + std::to_string(expected) +
             " inside the tile, got " + std::to_string(obtained);
    return {};
  };

  std::string msg;

  // Without smoothing
  {
    Engine::Contour::Options opt(temperature, t, limits);
    if (!(msg = test_smoother("no smoothing", opt)).empty())
      TEST_FAILED(msg);
  }

  // Box smoother
  {
    Engine::Contour::Options opt(temperature, t, limits);
    Trax::SmoothOptions box;
    box.method = Trax::SmoothMethod::Box;
    box.radius = 1;
    box.passes = 1;
    opt.smoother = box;
    if (!(msg = test_smoother("box smoother", opt)).empty())
      TEST_FAILED(msg);
  }

  // Savitzky-Golay filter
  {
    Engine::Contour::Options opt(temperature, t, limits);
    opt.filter_size = 1;
    opt.filter_degree = 1;
    if (!(msg = test_smoother("Savitzky-Golay filter", opt)).empty())
      TEST_FAILED(msg);
  }

  TEST_PASSED();
}

// A tile smooths only the data within the reach of the smoother around it. The isobands
// inside the tile must be the same as when the whole grid is smoothed, for all smoothers,
// boundary rules and for tiles both inside the grid and at its corner.

void smoothed_tile_window()
{
  using namespace SmartMet;

  const std::size_t nx = 60;
  const std::size_t ny = 50;

  auto coords = regular_grid(nx, ny);
  // Waves with small scale noise and a hole of missing values near the tile edge
  NFmiDataMatrix<float> values(nx, ny, 0.0F);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
      values[i][j] = 10 * std::sin(0.3 * i) * std::cos(0.25 * j) + ((7 * i + 13 * j) % 5);
  for (std::size_t j = 18; j < 21; j++)
    for (std::size_t i = 16; i < 19; i++)
      values[i][j] = std::numeric_limits<float>::quiet_NaN();

  Fmi::SpatialReference crs("EPSG:3067");

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 5.0)};

  struct Tile
  {
    const char* name;
    double x1, y1, x2, y2;
  };
  // The grid covers 500000-559000 and 7000000-7049000
  const Tile tiles[] = {{"inside", 517300, 7019600, 531700, 7031400},
                        {"corner", 499000, 6999000, 508500, 7007500}};

  auto test_smoother = [&](const std::string& theName,
                           const Engine::Contour::Options& theOptions) -> std::string
  {
    const std::size_t hash = 456789;

    contour->clearCache();
    auto untiled = contour->contour(hash, crs, values, coords, theOptions).at(0);

    for (const auto& tile : tiles)
    {
      OGRLinearRing ring;
      ring.addPoint(tile.x1, tile.y1);
      ring.addPoint(tile.x2, tile.y1);
      ring.addPoint(tile.x2, tile.y2);
      ring.addPoint(tile.x1, tile.y2);
      ring.addPoint(tile.x1, tile.y1);
      OGRPolygon rect;
      rect.addRing(&ring);

      contour->clearCache();
      Fmi::Box box(tile.x1, tile.y1, tile.x2, tile.y2, 100, 100);
      auto tiled = contour->contour(hash, crs, values, coords, box, theOptions).at(0);

      if (!untiled || untiled->IsEmpty() || !tiled || tiled->IsEmpty())
        return theName + " " + tile.name + ": the test is useless, the isoband is empty";

      OGRGeometryPtr expected(untiled->Intersection(&rect));
      OGRGeometryPtr obtained(tiled->Intersection(&rect));
      const double area = geometry_area(expected);
      if (area < 1000)
        return theName + " " + tile.name + ": the test is useless, the isoband misses the tile";
      OGRGeometryPtr difference(expected->SymDifference(obtained.get()));
      const double diff = geometry_area(difference);
      if (diff > 1e-3 * area)
        return theName + " " + tile.name + ": the isobands inside the tile differ by area " +
               std::to_string(diff) + " out of " + std::to_string(area);
    }
    return {};
  };

  std::vector<std::pair<std::string, Trax::SmoothOptions>> smoothers;
  for (auto boundary : {Trax::SmoothBoundary::Normalized,
                        Trax::SmoothBoundary::Replicate,
                        Trax::SmoothBoundary::Reflect})
  {
    const std::string suffix = " boundary " + std::to_string(static_cast<int>(boundary));
    Trax::SmoothOptions box;
    box.method = Trax::SmoothMethod::Box;
    box.boundary = boundary;
    box.radius = 2;
    box.passes = 3;
    smoothers.emplace_back("box" + suffix, box);

    Trax::SmoothOptions median;
    median.method = Trax::SmoothMethod::Median;
    median.boundary = boundary;
    median.radius = 1;
    median.passes = 2;
    smoothers.emplace_back("median" + suffix, median);

    Trax::SmoothOptions morphology;
    morphology.method = Trax::SmoothMethod::Morphology;
    morphology.boundary = boundary;
    morphology.radius = 1;
    morphology.passes = 1;
    smoothers.emplace_back("morphology" + suffix, morphology);
  }

  std::string msg;
  for (const auto& smoother : smoothers)
  {
    Engine::Contour::Options opt(temperature, t, limits);
    opt.smoother = smoother.second;
    if (!(msg = test_smoother(smoother.first, opt)).empty())
      TEST_FAILED(msg);
  }

  for (std::size_t size : {1, 3, 6})
  {
    Engine::Contour::Options opt(temperature, t, limits);
    opt.filter_size = size;
    opt.filter_degree = 2;
    if (!(msg = test_smoother("Savitzky-Golay " + std::to_string(size), opt)).empty())
      TEST_FAILED(msg);
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// A smoothed tile of a large grid smooths only the tile and the data within the reach of the
// smoother around it, not the whole grid

void smoothed_tile_cells()
{
  using namespace SmartMet;

  const std::size_t nx = 600;
  const std::size_t ny = 600;

  auto coords = regular_grid(nx, ny);
  NFmiDataMatrix<float> values(nx, ny, 0.0F);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
      values[i][j] = 10 * std::sin(0.03 * i) * std::cos(0.025 * j) + ((7 * i + 13 * j) % 5);

  Fmi::SpatialReference crs("EPSG:3067");
  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 5.0)};

  // A tile of 100x100 cells in the middle of the grid (cells 250-350)
  Fmi::Box box(750000, 7250000, 850000, 7350000, 256, 256);

  Trax::SmoothOptions smoother;
  smoother.method = Trax::SmoothMethod::Box;
  smoother.radius = 2;
  smoother.passes = 3;  // reach 2 x 3 + 1 = 7 cells

  Engine::Contour::Options box_opt(temperature, t, limits);
  box_opt.smoother = smoother;

  Engine::Contour::Options sg_opt(temperature, t, limits);
  sg_opt.filter_size = 3;
  sg_opt.filter_degree = 2;

  for (const auto* opt : {&box_opt, &sg_opt})
  {
    contour->clearCache();
    const auto before = Engine::Contour::Engine::smoothedCells();
    auto result = contour->contour(123456, crs, values, coords, box, *opt);
    const auto cells = Engine::Contour::Engine::smoothedCells() - before;

    if (result.empty() || !result[0] || result[0]->IsEmpty())
      TEST_FAILED("the test is useless, the isoband in the tile is empty");

    // About (100 + 2 x 7 + a few)^2 = 13000-15000 cells, the whole grid is 360000
    if (cells == 0 || cells > 30000)
      TEST_FAILED("Smoothing a 100x100 cell tile of a 600x600 grid smoothed " +
                  std::to_string(cells) + " cells, expected at most 30000");
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// Area of a possibly empty or missing geometry

// A tile to be contoured and the hash of the expected SVG representation of the
// result. The expected values have been captured from the implementation which
// tested every cell of the grid for an overlap with the clipping box without
// caching the mask of the contoured cells.

struct TileTest
{
  double x1;
  double y1;
  double x2;
  double y2;
  std::size_t expected;
};

// Contour the given tiles and compare the results with the expected ones. Also
// verify that caching the mask of the contoured cells does not alter the result:
// the mask is cached for each grid and clipping box, and is hence shared by
// requests for different isobands of the same tile.

void compare_tiled_contour(const std::string &theName,
                           std::size_t theHash,
                           const Fmi::SpatialReference &theCRS,
                           const NFmiDataMatrix<float> &theMatrix,
                           const Fmi::CoordinateMatrix &theCoordinates,
                           const SmartMet::Engine::Contour::Options &theOptions,
                           const SmartMet::Engine::Contour::Options &theOtherOptions,
                           const std::vector<TileTest> &theTiles)
{
  using namespace SmartMet;
  using Fmi::Box;

  for (const auto &t : theTiles)
  {
    contour->clearCache();

    Box tile(t.x1, t.y1, t.x2, t.y2, 100, 100);

    auto geom =
        contour->contour(theHash, theCRS, theMatrix, theCoordinates, tile, theOptions).at(0);

    const auto svg = Fmi::OGR::exportToSvg(*geom, tile, 1);
    const auto result = Fmi::hash_value(svg);

    if (result != t.expected)
      TEST_FAILED(theName + ": tile " + std::to_string(t.x1) + "," + std::to_string(t.y1) + "," +
                  std::to_string(t.x2) + "," + std::to_string(t.y2) +
                  "\n\tExpected hash: " + std::to_string(t.expected) +
                  "\n\tObtained hash: " + std::to_string(result) + " for " + svg);

    // The very same tile is contoured again for another isoband, which finds the
    // mask of the contoured cells from the cache. The result must not change.

    auto cold =
        contour->contour(theHash, theCRS, theMatrix, theCoordinates, tile, theOtherOptions).at(0);
    const auto cold_svg = Fmi::OGR::exportToSvg(*cold, tile, 1);

    contour->clearCache();

    auto warm =
        contour->contour(theHash, theCRS, theMatrix, theCoordinates, tile, theOtherOptions).at(0);
    const auto warm_svg = Fmi::OGR::exportToSvg(*warm, tile, 1);

    if (cold_svg != warm_svg)
      TEST_FAILED(theName + ": a cached cell mask changed the result\n\tExpected: " + warm_svg +
                  "\n\tObtained: " + cold_svg);
  }

  // Every cell of the grid overlaps a clipping box this large, and hence the
  // result must be identical to contouring without a clipping box at all.

  const double large = 1E10;
  Box everything(-large, -large, large, large, 100, 100);

  contour->clearCache();
  auto untiled = contour->contour(theHash, theCRS, theMatrix, theCoordinates, theOptions).at(0);
  const auto untiled_svg = Fmi::OGR::exportToSvg(*untiled, everything, 5);

  contour->clearCache();
  auto clipped =
      contour->contour(theHash, theCRS, theMatrix, theCoordinates, everything, theOptions).at(0);
  const auto clipped_svg = Fmi::OGR::exportToSvg(*clipped, everything, 5);

  if (untiled_svg != clipped_svg)
    TEST_FAILED(theName +
                ": contouring with a clipping box covering everything differs from contouring "
                "without a clipping box\n\tExpected: " +
                untiled_svg + "\n\tObtained: " + clipped_svg);
}

// Tiles covering the quadrants of the given box, plus a tile completely outside
// of it so that no cell of the grid overlaps the clipping box.

std::vector<TileTest> quadrant_tiles(
    double x1, double y1, double x2, double y2, const std::vector<std::size_t> &theExpected)
{
  std::vector<TileTest> ret;

  const auto xm = 0.5 * (x1 + x2);
  const auto ym = 0.5 * (y1 + y2);
  const auto w = x2 - x1;

  ret.push_back({x1, y1, xm, ym, 0});
  ret.push_back({xm, y1, x2, ym, 0});
  ret.push_back({x1, ym, xm, y2, 0});
  ret.push_back({xm, ym, x2, y2, 0});
  ret.push_back({x1 + 10 * w, y1, x1 + 11 * w, ym, 0});  // outside the data

  for (auto i = 0UL; i < ret.size() && i < theExpected.size(); i++)
    ret[i].expected = theExpected[i];

  return ret;
}

void tiles()
{
  using namespace SmartMet;

  // 1. A regular grid contoured in its native projection

  {
    auto q = qengine->get("pal_skandinavia");
    Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
    Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
    q->param(temperature.number());

    std::size_t qhash = Engine::Querydata::hash_value(q);
    auto crs = q->SpatialReference();
    CoordinatesPtr coords = qengine->getWorldCoordinates(q);

    std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(10.0, 15.0)};
    Engine::Contour::Options opt(temperature, t, limits);

    std::vector<Engine::Contour::Range> other_limits{Engine::Contour::Range(15.0, 20.0)};
    Engine::Contour::Options other_opt(temperature, t, other_limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    auto matrix = qengine->getValues(q, valueshash, opt.time);

    auto world1 = q->area().XYToWorldXY(q->area().BottomLeft());
    auto world2 = q->area().XYToWorldXY(q->area().TopRight());

    const std::vector<std::size_t> expected{1926903029129084511UL,
                                            1987795063613586975UL,
                                            17777160359691528594UL,
                                            1260149825643717534UL,
                                            6142509188972423790UL};  // empty result

    auto tiles = quadrant_tiles(world1.X(), world1.Y(), world2.X(), world2.Y(), expected);

    compare_tiled_contour("pal_skandinavia", qhash, crs, *matrix, *coords, opt, other_opt, tiles);
  }

  // 2. Global data reprojected to a stereographic projection. Coordinates
  //    outside the projection are missing, and the cells of the grid are both
  //    huge and invalid near the projection boundaries.

  {
    auto q = qengine->get("gfs");
    q->firstTime();
    Fmi::DateTime t = q->validTime();
    Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
    q->param(temperature.number());

    std::size_t qhash = Engine::Querydata::hash_value(q);

    auto pal = qengine->get("pal_skandinavia");
    auto crs = pal->SpatialReference();
    CoordinatesPtr coords = qengine->getWorldCoordinates(q, crs);

    std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 5.0)};
    Engine::Contour::Options opt(temperature, t, limits);

    std::vector<Engine::Contour::Range> other_limits{Engine::Contour::Range(5.0, 10.0)};
    Engine::Contour::Options other_opt(temperature, t, other_limits);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    auto matrix = qengine->getValues(q, valueshash, opt.time);

    auto world1 = pal->area().XYToWorldXY(pal->area().BottomLeft());
    auto world2 = pal->area().XYToWorldXY(pal->area().TopRight());

    const std::vector<std::size_t> expected{15090222048163346963UL,
                                            9836952456016350948UL,
                                            15821242027694908769UL,
                                            5165353953160476314UL,
                                            6142509188972423790UL};  // empty result

    auto tiles = quadrant_tiles(world1.X(), world1.Y(), world2.X(), world2.Y(), expected);

    compare_tiled_contour(
        "gfs in stereographic", qhash, crs, *matrix, *coords, opt, other_opt, tiles);
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// Contouring many isobands of a single tile of a reprojected global grid. Each
// isoband misses the contour cache, but all of them share the mask of the cells
// to be contoured, which is calculated only once for the tile.

void tile_speed()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("gfs");
  q->firstTime();
  Fmi::DateTime t = q->validTime();
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  std::size_t qhash = Engine::Querydata::hash_value(q);
  auto pal = qengine->get("pal_skandinavia");
  auto crs = pal->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q, crs);

  auto world1 = pal->area().XYToWorldXY(pal->area().BottomLeft());
  auto world2 = pal->area().XYToWorldXY(pal->area().TopRight());

  // A small tile in the middle of the requested area
  const auto xm = 0.5 * (world1.X() + world2.X());
  const auto ym = 0.5 * (world1.Y() + world2.Y());
  const auto dx = 0.1 * (world2.X() - world1.X());
  const auto dy = 0.1 * (world2.Y() - world1.Y());
  Box tile(xm - dx, ym - dy, xm + dx, ym + dy, 256, 256);

  std::vector<Engine::Contour::Range> dummy{Engine::Contour::Range(0.0, 1.0)};
  Engine::Contour::Options dummy_opt(temperature, t, dummy);
  auto valueshash = qhash;
  Fmi::hash_combine(valueshash, dummy_opt.data_hash_value());
  auto matrix = qengine->getValues(q, valueshash, dummy_opt.time);

  std::cout << std::endl;
  {
    boost::timer::auto_cpu_timer timer(3, "\t50 isobands of one tile: %t sec CPU, %w sec real\n");

    for (int i = 0; i < 50; i++)
    {
      // Distinct limits so that the contour cache always misses
      std::vector<Engine::Contour::Range> limits{
          Engine::Contour::Range(-50.0 + 2 * i, -49.0 + 2 * i)};
      Engine::Contour::Options opt(temperature, t, limits);
      contour->contour(qhash, crs, *matrix, *coords, tile, opt);
    }
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

void worldwrap()
{
  using namespace SmartMet;
  using Fmi::Box;

  auto q = qengine->get("gfs");
  q->firstTime();
  Fmi::DateTime t = q->validTime();
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  // Full data area

  std::size_t qhash = Engine::Querydata::hash_value(q);

  // Use native coordinates
  auto crs = q->SpatialReference();
  CoordinatesPtr coords = qengine->getWorldCoordinates(q, "WGS84");

  // This contour spans the world horizontally
  double lolimit = 0;
  double hilimit = 2;

  std::vector<Engine::Contour::Range> limits;
  limits.push_back(Engine::Contour::Range(lolimit, hilimit));
  Engine::Contour::Options opt(temperature, t, limits);

  auto valueshash = qhash;
  Fmi::hash_combine(valueshash, opt.data_hash_value());
  if (opt.level)
    q->selectLevel(*opt.level);

  auto matrix = qengine->getValues(q, valueshash, opt.time);

  auto geoms = contour->contour(qhash, crs, *matrix, *coords, opt);

  if (geoms.empty())
    TEST_FAILED("Failed to contour GFS data interval 0-2");

  // GFS data is from 0 to 359.75, but getWorldCoordinates should return an extended matrix to 360.

  OGREnvelope envelope;
  geoms[0]->getEnvelope(&envelope);
  if (std::abs(envelope.MaxX - 180) > 0.01)
    TEST_FAILED("Contour 0-2 maximum x value should be 180, not " + std::to_string(envelope.MaxX));
  // if (std::abs(envelope.MinX - (-180)) > 0.01)
  if (std::abs(envelope.MinX - (-179.75)) > 0.01)
    TEST_FAILED("Contour 0-2 minimum x value should be -180, not " + std::to_string(envelope.MinX));

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// When the requested box continues beyond the bounds of a global coordinate system, the
// coordinates of half of the globe are shifted by the width of the system to get for example
// a Pacific view in WebMercator. The area of use of a polar system covers all the longitudes
// too, but there the shift does not turn the globe: it moves half of the system elsewhere on
// the map. With the bounds spanned by two corners of the area of use of EPSG:3413 a band of
// 1175 km west of the pole was moved 2350 km to the west, and with the bounds of the whole
// area everything east of the pole would be moved.

void polar_bbox()
{
  using namespace SmartMet;

  auto q = qengine->get("gfs");
  q->firstTime();
  Fmi::DateTime t = q->validTime();
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  std::size_t qhash = Engine::Querydata::hash_value(q);

  Fmi::SpatialReference crs("EPSG:3413");
  CoordinatesPtr coords = qengine->getWorldCoordinates(q, crs);

  // An isoband for all the values
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(-200.0, 200.0)};
  Engine::Contour::Options opt(temperature, t, limits);

  // A map wider than the area of use of the system, which is the cap north of 60N: a disc
  // of the radius of 3323 km around the pole
  const double r = 4500000;
  opt.bbox = Fmi::BBox(-r, r, -r, r);

  auto valueshash = qhash;
  Fmi::hash_combine(valueshash, opt.data_hash_value());
  if (opt.level)
    q->selectLevel(*opt.level);

  auto matrix = qengine->getValues(q, valueshash, opt.time);

  contour->clearCache();
  auto geom = contour->contour(qhash, crs, *matrix, *coords, opt).at(0);

  if (!geom || geom->IsEmpty())
    TEST_FAILED("Failed to contour GFS data in EPSG:3413");

  // The data covers the globe: the isoband must cover any box of the map exactly once

  auto covered = [&geom](double x1, double y1, double x2, double y2) -> double
  {
    OGRGeometryPtr clipped(Fmi::OGR::polyclip(*geom, Fmi::Box(x1, y1, x2, y2, 100, 100)));
    return geometry_area(clipped) / ((x2 - x1) * (y2 - y1));
  };

  // West of the pole, in the band which was moved with the bounds spanned by two corners
  auto part = covered(-900000, -300000, -300000, 300000);
  if (std::abs(part - 1) > 1e-6)
    TEST_FAILED("The isoband should cover the box x=-900...-300 km west of the pole, covers " +
                std::to_string(100 * part) + " %");

  // Where the band was moved to
  part = covered(-3200000, -300000, -2600000, 300000);
  if (std::abs(part - 1) > 1e-6)
    TEST_FAILED("The isoband should cover the box x=-3200...-2600 km once, covers " +
                std::to_string(100 * part) + " %");

  // East of the pole, which would be moved with the bounds of the whole area of use
  part = covered(300000, -300000, 900000, 300000);
  if (std::abs(part - 1) > 1e-6)
    TEST_FAILED("The isoband should cover the box x=300...900 km east of the pole, covers " +
                std::to_string(100 * part) + " %");

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// The row of global latlon data at a pole is a point in a polar map, and the cells next to
// it are triangles. They were not contoured, which left a hole of the size of a grid cell
// at the pole. The values of the row may differ, as those of the components of the wind
// do, and then the isobands meet at the pole.

void pole()
{
  using namespace SmartMet;

  auto q = qengine->get("gfs");
  q->firstTime();
  Fmi::DateTime t = q->validTime();
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  // Values which depend on the longitude at the pole on the grid of the data
  auto lonlat = qengine->getWorldCoordinates(q, Fmi::SpatialReference("WGS84"));
  const auto nx = lonlat->width();
  const auto ny = lonlat->height();
  NFmiDataMatrix<float> values(nx, ny, 0.0F);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
      values[i][j] = static_cast<float>(10 * std::sin(lonlat->x(i, j) * M_PI / 180) +
                                        0.1 * (90 - lonlat->y(i, j)));

  std::size_t hash = Engine::Querydata::hash_value(q);
  Fmi::hash_combine(hash, Fmi::hash_value(std::string("pole")));

  // Isobands of 2 units for all the values, and the isoband of missing values, which pads
  // the grid beyond the pole too
  std::vector<Engine::Contour::Range> limits;
  for (double lo = -12; lo < 30; lo += 2)
    limits.emplace_back(lo, lo + 2);
  limits.emplace_back(std::nullopt, std::nullopt);
  Engine::Contour::Options opt(temperature, t, limits);

  for (const auto* name : {"EPSG:3413", "EPSG:3575"})
  {
    Fmi::SpatialReference crs(name);
    CoordinatesPtr coords = qengine->getWorldCoordinates(q, crs);

    const double r = 500000;
    opt.bbox = Fmi::BBox(-r, r, -r, r);

    contour->clearCache();
    auto geoms = contour->contour(hash, crs, values, *coords, opt);

    // The isobands must cover the box around the pole exactly once
    const double d = 100000;
    double area = 0;
    for (std::size_t k = 0; k < geoms.size(); k++)
    {
      const auto& geom = geoms[k];
      if (!geom || geom->IsEmpty())
        continue;
      OGRGeometryPtr clipped(Fmi::OGR::polyclip(*geom, Fmi::Box(-d, -d, d, d, 100, 100)));

      // The isoband of missing values covers the cells padding the grid far outside the map,
      // whose rows are circles around the pole
      const auto& limit = limits[k];
      if (!geom->IsValid())
        TEST_FAILED(fmt::format("{}: the isoband {} is not valid",
                                name,
                                limit.lolimit
                                    ? fmt::format("{}...{}", *limit.lolimit, *limit.hilimit)
                                    : std::string("of missing values")));
      area += geometry_area(clipped);
    }

    const auto part = area / (4 * d * d);
    if (std::abs(part - 1) > 1e-6)
      TEST_FAILED(fmt::format(
          "{}: the isobands should cover the box of 200x200 km around the pole, cover {:.4f} %",
          name,
          100 * part));
  }

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// The shift itself: a map of WebMercator across the antimeridian gets the data of the
// western hemisphere east of the eastern one

void pacific_bbox()
{
  using namespace SmartMet;

  auto q = qengine->get("gfs");
  q->firstTime();
  Fmi::DateTime t = q->validTime();
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  q->param(temperature.number());

  std::size_t qhash = Engine::Querydata::hash_value(q);

  Fmi::SpatialReference crs("EPSG:3857");
  CoordinatesPtr coords = qengine->getWorldCoordinates(q, crs);

  // An isoband for all the values
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(-200.0, 200.0)};
  Engine::Contour::Options opt(temperature, t, limits);

  // The antimeridian is at x = 20037508 m
  opt.bbox = Fmi::BBox(10000000, 30000000, -5000000, 5000000);

  auto valueshash = qhash;
  Fmi::hash_combine(valueshash, opt.data_hash_value());
  if (opt.level)
    q->selectLevel(*opt.level);

  auto matrix = qengine->getValues(q, valueshash, opt.time);

  contour->clearCache();
  auto geom = contour->contour(qhash, crs, *matrix, *coords, opt).at(0);

  if (!geom || geom->IsEmpty())
    TEST_FAILED("Failed to contour GFS data in EPSG:3857");

  auto covered = [&geom](double x1, double y1, double x2, double y2) -> double
  {
    OGRGeometryPtr clipped(Fmi::OGR::polyclip(*geom, Fmi::Box(x1, y1, x2, y2, 100, 100)));
    return geometry_area(clipped) / ((x2 - x1) * (y2 - y1));
  };

  auto part = covered(12000000, -1000000, 13000000, 1000000);
  if (std::abs(part - 1) > 1e-6)
    TEST_FAILED("The isoband should cover the box x=12000...13000 km west of the antimeridian, "
                "covers " + std::to_string(100 * part) + " %");

  part = covered(25000000, -1000000, 26000000, 1000000);
  if (std::abs(part - 1) > 1e-6)
    TEST_FAILED("The isoband should cover the box x=25000...26000 km east of the antimeridian, "
                "covers " + std::to_string(100 * part) + " %");

  TEST_PASSED();
}

// ----------------------------------------------------------------------

// A latlon grid around the globe in the given coordinate system. The meridians -180 and 180
// are both in the grid, as in global querydata.

Fmi::CoordinateMatrix globe_grid(const std::string &crs, std::size_t nx, std::size_t ny)
{
  Fmi::CoordinateTransformation transformation("WGS84", crs);
  Fmi::CoordinateMatrix coords(nx, ny);
  for (std::size_t j = 0; j < ny; j++)
    for (std::size_t i = 0; i < nx; i++)
    {
      double x = -180.0 + 360.0 * i / (nx - 1);
      double y = -80.0 + 160.0 * j / (ny - 1);
      transformation.transform(x, y);
      coords.set(i, j, x, y);
    }
  return coords;
}

// A map of a coordinate system which goes around the globe may begin and end anywhere: the
// data must cover all of a map which is not wider than the globe, wherever the antimeridian
// and the prime meridian are in it.

void globe_views()
{
  using namespace SmartMet;

  // A grid of 5 degrees
  const std::size_t nx = 73;
  const std::size_t ny = 33;
  NFmiDataMatrix<float> values(nx, ny, 10.0F);

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 20.0)};

  // A map from the given west edge to the given east edge in degrees of longitude, and the
  // meridians between which the data is looked for. The eastern coordinates continue beyond
  // 180 and the western ones below -180.

  struct View
  {
    const char *name;
    double west;
    double east;
    double lon1;
    double lon2;
  };

  const std::vector<View> views = {
      // The globe as it is
      {"the globe, at the prime meridian", -180, 180, -10, 10},
      // East of the antimeridian
      {"a map from 90E to 90W, at the antimeridian", 90, 270, 175, 185},
      {"a map from 90E to 90W, east of the antimeridian", 90, 270, 225, 235},
      // West of the antimeridian
      {"a map from 90E to 90W as western longitudes, at the antimeridian", -270, -90, -185, -175},
      {"a map from 90E to 90W as western longitudes, west of it", -270, -90, -235, -225},
      // The whole globe from 162E eastwards: the antimeridian and the prime meridian are both
      // in the map
      {"the globe from 162E, at the prime meridian", -198, 162, -10, 10},
      {"the globe from 162E, east of the prime meridian", -198, 162, 90, 100},
      {"the globe from 162E, at the antimeridian", -198, 162, -185, -175},
      // The whole globe from 162W eastwards
      {"the globe from 162W, at the prime meridian", -162, 198, -10, 10},
      {"the globe from 162W, west of the prime meridian", -162, 198, -100, -90},
      {"the globe from 162W, at the antimeridian", -162, 198, 175, 185},
      // From the Atlantic over Asia to just beyond the antimeridian
      {"a map from 30W to 170W, at the prime meridian", -30, 190, -10, 10},
      {"a map from 30W to 170W, at the antimeridian", -30, 190, 175, 185},
      // More than the width of the globe away
      {"a map of the next globe, at its prime meridian", 270, 450, 350, 370},
      {"a map of the second globe east, at its antimeridian", 450, 630, 535, 545},
      {"a map of the second globe west, at its antimeridian", -630, -450, -545, -535}};

  std::string msg;

  for (const std::string name : {"EPSG:3857", "EPSG:4326"})
  {
    Fmi::SpatialReference crs(name);
    auto coords = globe_grid(name, nx, ny);

    // The coordinates of the parallels 45S, 10S, 10N and 45N, and the length of a degree of
    // longitude
    const auto y1 = coords.y(0, 7);
    const auto y2 = coords.y(0, 14);
    const auto y3 = coords.y(0, 18);
    const auto y4 = coords.y(0, 25);
    const auto degree = (coords.x(nx - 1, 0) - coords.x(0, 0)) / 360;

    // The cache is not cleared between the maps: the same data is turned differently for
    // each of them, and a map must not get the contours of another one from the cache.

    contour->clearCache();

    for (const auto &view : views)
    {
      Engine::Contour::Options opt(temperature, t, limits);
      opt.bbox = Fmi::BBox(view.west * degree, view.east * degree, y1, y4);
      auto geom = contour->contour(345678, crs, values, coords, opt).at(0);

      // The part of the box covered by the isoband of all the values
      double part = 0;
      if (geom && !geom->IsEmpty())
      {
        const auto x1 = view.lon1 * degree;
        const auto x2 = view.lon2 * degree;
        OGRGeometryPtr clipped(Fmi::OGR::polyclip(*geom, Fmi::Box(x1, y2, x2, y3, 100, 100)));
        part = geometry_area(clipped) / ((x2 - x1) * (y3 - y2));
      }

      if (std::abs(part - 1) > 1e-6)
        msg += "\n\t" + name + ", " + view.name + ": the data covers " +
               std::to_string(100 * part) + " % of the longitudes " + std::to_string(view.lon1) +
               "..." + std::to_string(view.lon2) + " of the map " + std::to_string(view.west) +
               "..." + std::to_string(view.east);
    }
  }

  if (!msg.empty())
    TEST_FAILED("The data should cover the maps:" + msg);

  TEST_PASSED();
}

// A grid over the antimeridian does not go around the globe. Its coordinates jump from one
// edge of a world map to the other, but its own western and eastern edges are not neighbours,
// and the contours of the two parts of the map must not be joined at them.

void antimeridian_grid()
{
  using namespace SmartMet;

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");

  // One isoband for all the values
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 20.0)};

  Fmi::SpatialReference crs("EPSG:3857");
  Fmi::CoordinateTransformation transformation("WGS84", crs);

  std::string msg;

  // Grids of one degree, 20 degrees eastwards from the given meridian between 10S and 10N
  for (const double west : {150.0, 170.0, 175.0})
  {
    const std::size_t nx = 21;
    const std::size_t ny = 21;
    Fmi::CoordinateMatrix coords(nx, ny, west, -10, west + 20, 10);
    coords.transform(transformation);
    NFmiDataMatrix<float> values(nx, ny, 10.0F);

    const auto degree = coords.x(1, 0) - coords.x(0, 0);
    const auto height = coords.y(0, ny - 1) - coords.y(0, 0);

    Engine::Contour::Options opt(temperature, t, limits);
    contour->clearCache();
    auto geom = contour->contour(456789 + west, crs, values, coords, opt).at(0);

    // The isoband covers the grid, except for the cell at the antimeridian whose coordinates
    // are at the opposite edges of the map
    const double expected = (west + 20 > 180 ? 19 : 20);
    const double width = (geom && !geom->IsEmpty() ? geometry_area(geom) / (degree * height) : 0);

    if (std::abs(width - expected) > 1e-6)
      msg += "\n\tThe isoband of the grid from " + std::to_string(west) + "E covers " +
             std::to_string(width) + " degrees of longitude instead of " + std::to_string(expected);
  }

  if (!msg.empty())
    TEST_FAILED("A grid over the antimeridian is contoured wrong:" + msg);

  TEST_PASSED();
}

// A global grid from 0 to 360 has a column at both edges of a map from 0 to 360: its first
// column, and the column which repeats the first one after the last column of the data. The
// coordinate of the latter is zero too after the projection, give or take the rounding, and
// the map must not depend on the rounding.

void pacific_seam()
{
  using namespace SmartMet;

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 20.0)};

  Fmi::SpatialReference crs("EPSG:3857");
  Fmi::CoordinateTransformation transformation("WGS84", crs);

  // The length of a degree of longitude
  double degree = 1;
  double zero = 0;
  transformation.transform(degree, zero);

  std::string msg;

  // The grids are built by hand and they have the same size, which must not mix up their
  // analyses in the engine
  const std::vector<double> seams = {-1e-9, 0.0, 1e-9};
  std::size_t data_hash = 567890;

  for (const auto seam : seams)
  {
    // A grid of 5 degrees from 0 to 355 between 65S and 65N, and the repeated first column
    const std::size_t nx = 72;
    const std::size_t ny = 29;
    Fmi::CoordinateMatrix coords(nx + 1, ny);
    NFmiDataMatrix<float> values(nx, ny, 10.0F);
    for (std::size_t j = 0; j < ny; j++)
      for (std::size_t i = 0; i <= nx; i++)
      {
        double x = (i <= nx / 2 ? 5.0 * i : 5.0 * i - 360.0);
        double y = -65.0 + 130.0 * j / (ny - 1);
        transformation.transform(x, y);
        if (i == nx)
          x = seam;
        coords.set(i, j, x, y);
      }

    const auto y1 = coords.y(0, 0);
    const auto y2 = coords.y(0, ny / 2 - 2);
    const auto y3 = coords.y(0, ny / 2 + 2);
    const auto y4 = coords.y(0, ny - 1);

    Engine::Contour::Options opt(temperature, t, limits);
    opt.bbox = Fmi::BBox(0, 360 * degree, y1, y4);
    contour->clearCache();
    auto geom = contour->contour(++data_hash, crs, values, coords, opt).at(0);

    // The data must cover both ends of the map
    for (const double lon : {0.0, 350.0})
    {
      double part = 0;
      if (geom && !geom->IsEmpty())
      {
        const auto x1 = lon * degree;
        const auto x2 = (lon + 10) * degree;
        OGRGeometryPtr clipped(Fmi::OGR::polyclip(*geom, Fmi::Box(x1, y2, x2, y3, 100, 100)));
        part = geometry_area(clipped) / ((x2 - x1) * (y3 - y2));
      }
      if (std::abs(part - 1) > 1e-6)
        msg += "\n\tWith the repeated column at x=" + std::to_string(seam * 1e9) +
               " nm the data covers " + std::to_string(100 * part) + " % of the longitudes " +
               std::to_string(lon) + "..." + std::to_string(lon + 10);
    }
  }

  if (!msg.empty())
    TEST_FAILED("A map from 0 to 360 of a global grid from 0 to 360 should be full:" + msg);

  TEST_PASSED();
}

// The part of the box covered by the geometry

double box_coverage(const OGRGeometryPtr& theGeom, double x1, double y1, double x2, double y2)
{
  if (!theGeom || theGeom->IsEmpty())
    return 0;
  OGRGeometryPtr clipped(Fmi::OGR::polyclip(*theGeom, Fmi::Box(x1, y1, x2, y2, 100, 100)));
  return geometry_area(clipped) / ((x2 - x1) * (y2 - y1));
}

// A grid of the given step in degrees around the globe from the given meridian eastwards
// between 65S and 65N, with the first column repeated after the last one as in global querydata

Fmi::CoordinateMatrix grid_around_globe(const Fmi::CoordinateTransformation& theTransformation,
                                        double theFirstMeridian,
                                        double theStep)
{
  const auto nx = static_cast<std::size_t>(std::lround(360 / theStep)) + 1;
  const auto ny = static_cast<std::size_t>(std::lround(130 / theStep)) + 1;
  Fmi::CoordinateMatrix coords(nx, ny, theFirstMeridian, -65, theFirstMeridian + 360, 65);
  coords.transform(theTransformation);
  return coords;
}

// The columns at the edges of a grid around the globe are next to each other, and smoothing
// must not see an edge there, nor at the edges of a world map cutting the grid. Turning a field
// around the pole or along the equator of Mercator does not change its area, and a band of high
// values must have the same smoothed isoband wherever it is.

void periodic_smoothing()
{
  using namespace SmartMet;

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(10.0, 30.0)};
  std::size_t hash = 9876543;

  // The isoband of a band of high values 25 degrees wide on a grid of one degree from 50N to
  // 80N. A polar map has no jump in the coordinates to turn the grid at, and the edges of the
  // grid meet along a meridian inside the map. A world map is cut at the antimeridian.

  auto isoband_area = [&](const char* theCRS,
                          double theFirstMeridian,
                          double theBand,
                          Engine::Contour::Options theOptions)
  {
    Fmi::SpatialReference crs(theCRS);
    Fmi::CoordinateTransformation transformation("WGS84", crs);
    Fmi::CoordinateMatrix coords(361, 31, theFirstMeridian, 50, theFirstMeridian + 360, 80);
    coords.transform(transformation);

    NFmiDataMatrix<float> values(360, 31, 0.0F);
    for (std::size_t i = 0; i < 360; i++)
      if (std::fmod(theFirstMeridian + static_cast<double>(i) - theBand + 720, 360) < 25)
        for (std::size_t j = 0; j < 31; j++)
          values[i][j] = 20;

    if (!crs.isGeographic() && std::string(theCRS) == "EPSG:3857")
    {
      double x1 = -180;
      double y1 = 50;
      double x2 = 180;
      double y2 = 80;
      transformation.transform(x1, y1);
      transformation.transform(x2, y2);
      theOptions.bbox = Fmi::BBox(-x2, x2, y1, y2);
    }

    contour->clearCache();
    return geometry_area(contour->contour(++hash, crs, values, coords, theOptions).at(0));
  };

  Engine::Contour::Options box(temperature, t, limits);
  box.smoother = Trax::SmoothOptions();
  box.smoother->method = Trax::SmoothMethod::Box;
  box.smoother->radius = 2;

  Engine::Contour::Options savitzky_golay(temperature, t, limits);
  savitzky_golay.filter_size = 2;
  savitzky_golay.filter_degree = 1;

  const std::vector<std::pair<const char*, Engine::Contour::Options>> smoothers = {
      {"box", box}, {"Savitzky-Golay", savitzky_golay}};

  std::string msg;
  for (const char* map : {"EPSG:3413", "EPSG:3857"})
    for (const double first : {-180.0, 0.0})
      for (const auto& smoother : smoothers)
      {
        // The band from 90E is far from the edges of the grids and of the maps, the others
        // begin at the edges
        const auto expected = isoband_area(map, first, 90, smoother.second);
        if (expected <= 0)
        {
          msg += fmt::format("\n\t{}: the {} smoothed isoband is empty", map, smoother.first);
          continue;
        }
        for (const double band : {0.0, 180.0})
        {
          const auto obtained = isoband_area(map, first, band, smoother.second);
          if (std::abs(obtained / expected - 1) > 1e-5)
            msg += fmt::format(
                "\n\t{}, the grid from {}: the {} smoothed band from {} is {:.4f} % of the band "
                "from 90E",
                map,
                first,
                smoother.first,
                band,
                100 * obtained / expected);
        }
      }

  if (!msg.empty())
    TEST_FAILED("Smoothing must go around the globe:" + msg);
  TEST_PASSED();
}

// The coordinates of a grid around the globe jump from one edge of the map to the other inside
// the grid, unless the map happens to begin where the grid begins. The edges of the map cut the
// cell at the jump in two: one part of it is at the eastern edge of the map and the other part
// at the western edge. The data must reach both edges, whether the cut is at a column of the
// grid or between two columns.

void cut_cell()
{
  using namespace SmartMet;

  Fmi::DateTime t = Fmi::DateTime::from_string("2008-08-06 12:00");
  Spine::Parameter temperature = TimeSeries::ParameterFactory::instance().parse("Temperature");

  // One isoband for all the values
  std::vector<Engine::Contour::Range> limits{Engine::Contour::Range(0.0, 20.0)};
  NFmiDataMatrix<float> values(360, 131, 10.0F);
  std::string msg;
  std::size_t hash = 678901;

  // Maps of cylindrical systems from the western edge to the eastern edge, and the meridian
  // the grid begins from. The cut is at a column of the grid or in the middle of a cell. The
  // coordinates of EPSG:4326 do not jump at the antimeridian unless the data is projected to
  // it, the data in EPSG:4326 is tested below. The jump of a coarse grid must be found too.

  struct Map
  {
    const char* crs;
    double first;
    double west;
    double east;
    double step;
  };

  const std::vector<Map> maps = {{"EPSG:3857", 0, -180, 180, 1},
                                 {"EPSG:3857", 0.5, -180, 180, 1},
                                 // The globe from the prime meridian and from 162E
                                 {"EPSG:3857", -180, 0, 360, 1},
                                 {"EPSG:3857", -179.5, 0, 360, 1},
                                 {"EPSG:3857", -180, -198, 162, 1},
                                 // Grids of 5 degrees
                                 {"EPSG:3857", 0, -180, 180, 5},
                                 {"EPSG:3857", 2.5, -180, 180, 5},
                                 {"EPSG:3857", -180, -198, 162, 5}};

  for (const auto& map : maps)
  {
    Fmi::SpatialReference crs(map.crs);
    Fmi::CoordinateTransformation transformation("WGS84", crs);
    auto coords = grid_around_globe(transformation, map.first, map.step);
    NFmiDataMatrix<float> grid_values(coords.width() - 1, coords.height(), 10.0F);

    // The length of a degree of longitude, and the parallels 10S and 10N
    double degree = 1;
    double y1 = -10;
    transformation.transform(degree, y1);
    double x = 0;
    double y2 = 10;
    transformation.transform(x, y2);

    Engine::Contour::Options opt(temperature, t, limits);
    opt.bbox = Fmi::BBox(
        map.west * degree, map.east * degree, coords.y(0, 0), coords.y(0, coords.height() - 1));
    contour->clearCache();
    auto geom = contour->contour(++hash, crs, grid_values, coords, opt).at(0);

    for (const double lon : {map.west, map.east - 10})
    {
      const auto part = box_coverage(geom, lon * degree, y1, (lon + 10) * degree, y2);
      if (std::abs(part - 1) > 1e-6)
        msg += fmt::format(
            "\n\t{}, the grid of {} degrees from {} in the map {}...{}: the data covers {:.9f} "
            "% of the longitudes {}...{}",
            map.crs,
            map.step,
            map.first,
            map.west,
            map.east,
            100 * part,
            lon,
            lon + 10);
    }
  }

  // The global GFS data from 0 to 360 in a map from 180W to 180E, as projected by the
  // querydata engine. The cut is at a column of the grid.

  auto q = qengine->get("gfs");
  q->firstTime();
  const auto time = q->validTime();
  q->param(temperature.number());
  const auto qhash = Engine::Querydata::hash_value(q);

  for (const char* name : {"EPSG:3857", "EPSG:4326"})
  {
    Fmi::SpatialReference crs(name);
    Fmi::CoordinateTransformation transformation("WGS84", crs);
    auto coords = qengine->getWorldCoordinates(q, crs);

    double degree = 1;
    double y1 = -10;
    transformation.transform(degree, y1);
    double x = 0;
    double y2 = 10;
    transformation.transform(x, y2);
    double south = -80;
    transformation.transform(x, south);
    double north = 80;
    transformation.transform(x, north);

    // An isoband for all the values
    std::vector<Engine::Contour::Range> all{Engine::Contour::Range(-200.0, 200.0)};
    Engine::Contour::Options opt(temperature, time, all);
    opt.bbox = Fmi::BBox(-180 * degree, 180 * degree, south, north);

    auto valueshash = qhash;
    Fmi::hash_combine(valueshash, opt.data_hash_value());
    auto matrix = qengine->getValues(q, valueshash, opt.time);

    contour->clearCache();
    auto geom = contour->contour(qhash, crs, *matrix, *coords, opt).at(0);

    for (const double lon : {-180.0, 179.0})
    {
      const auto part = box_coverage(geom, lon * degree, y1, (lon + 1) * degree, y2);
      if (std::abs(part - 1) > 1e-6)
        msg += fmt::format(
            "\n\t{}, GFS in the map -180...180: the data covers {:.9f} % of the longitudes "
            "{}...{}",
            name,
            100 * part,
            lon,
            lon + 1);
    }
  }

  // World maps of pseudocylindrical projections end at the meridian opposite to the central
  // meridian. The data must cover the map between the meridians at its edges, without going
  // over them.

  struct World
  {
    const char* crs;
    double lon0;
    double first;
  };

  const std::vector<World> worlds = {
      {"+proj=moll +lon_0=0 +datum=WGS84 +units=m +no_defs +type=crs", 0, 0},
      {"+proj=moll +lon_0=0 +datum=WGS84 +units=m +no_defs +type=crs", 0, 0.5},
      {"+proj=natearth +lon_0=90 +datum=WGS84 +units=m +no_defs +type=crs", 90, 0},
      {"+proj=natearth +lon_0=90 +datum=WGS84 +units=m +no_defs +type=crs", 90, 0.5},
      {"+proj=robin +lon_0=-150 +datum=WGS84 +units=m +no_defs +type=crs", -150, 0},
      {"+proj=robin +lon_0=-150 +datum=WGS84 +units=m +no_defs +type=crs", -150, 0.5}};

  for (const auto& world : worlds)
  {
    Fmi::SpatialReference crs(world.crs);
    Fmi::CoordinateTransformation transformation("WGS84", crs);
    auto coords = grid_around_globe(transformation, world.first, 1);

    // The area between the meridians at the edges of the map: up along the western edge and
    // down along the eastern edge
    std::vector<double> xs;
    std::vector<double> ys;
    for (int j = 0; j <= 130; j++)
    {
      xs.push_back(world.lon0 - 180 + 1e-9);
      ys.push_back(-65.0 + j);
    }
    for (int j = 130; j >= 0; j--)
    {
      xs.push_back(world.lon0 + 180 - 1e-9);
      ys.push_back(-65.0 + j);
    }
    transformation.transform(xs, ys);

    double expected = 0;
    for (std::size_t k = 0; k < xs.size(); k++)
    {
      const auto next = (k + 1) % xs.size();
      expected += xs[k] * ys[next] - xs[next] * ys[k];
    }
    expected = std::abs(expected) / 2;

    Engine::Contour::Options opt(temperature, t, limits);
    contour->clearCache();
    auto geom = contour->contour(++hash, crs, values, coords, opt).at(0);

    const auto part = geometry_area(geom) / expected;
    if (std::abs(part - 1) > 1e-6)
      msg += fmt::format("\n\t{}, the grid from {}: the data covers {:.4f} % of the map",
                         world.crs,
                         world.first,
                         100 * part);
  }

  if (!msg.empty())
    TEST_FAILED("The data should reach both edges of the map:" + msg);

  TEST_PASSED();
}

// Test driver
class tests : public tframe::tests
{
  // Overridden message separator
  virtual const char *error_message_prefix() const { return "\n\t"; }
  // Main test suite
  void test()
  {
    TEST(lines);
    contour->clearCache();
    TEST(fills);
    TEST(open_limits);
    contour->clearCache();
    TEST(trax_smoother);
    contour->clearCache();
    TEST(crossection);
    contour->clearCache();
    TEST(crossection_pressure_levels);
    contour->clearCache();
    TEST(worldwrap);
    contour->clearCache();
    TEST(polar_bbox);
    TEST(pole);
    contour->clearCache();
    TEST(pacific_bbox);
    contour->clearCache();
    TEST(globe_views);
    TEST(antimeridian_grid);
    TEST(pacific_seam);
    TEST(cut_cell);
    TEST(periodic_smoothing);
    contour->clearCache();
    TEST(tiles);
    TEST(empty_contour_with_minarea);
    TEST(flipped_grid_tile);
    TEST(preload_analysis);
    TEST(concurrent_analysis);
    TEST(closed_range_and_cache);
    TEST(bad_hashes);
    TEST(smoothed_tile);
    TEST(smoothed_tile_window);
    contour->clearCache();
    TEST(smoothed_tile_cells);
    contour->clearCache();
    TEST(tile_speed);
    contour->clearCache();
    TEST(pressure);
    contour->clearCache();
    TEST(pressure_all_at_once);
    contour->clearCache();
    TEST(speed);
    contour->clearCache();
    TEST(speed_all_at_once);
    contour->clearCache();
  }

};  // class tests

}  // namespace Tests

int main(void)
{
  SmartMet::Spine::Options opts;
  opts.configfile = "cnf/reactor.conf";
  opts.parseConfig();

  SmartMet::Spine::Reactor reactor(opts);
  reactor.init();
  qengine = reactor.getEngine<SmartMet::Engine::Querydata::Engine>("Querydata", nullptr);
  contour = reactor.getEngine<SmartMet::Engine::Contour::Engine>("Contour", nullptr);

  cout << endl << "Engine tester" << endl << "=============" << endl;
  Tests::tests t;
  auto result = t.run();
  qengine.reset();
  contour.reset();
  reactor.shutdown();
  return result;
}
