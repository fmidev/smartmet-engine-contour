// ======================================================================
/*!
 * \brief Interface of class Contour
 */
// ======================================================================

#pragma once

#include <gis/SpatialReference.h>
#include <gis/Types.h>
#include <macgyver/CacheStats.h>
#include <spine/SmartMetEngine.h>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

class NFmiFastQueryInfo;
namespace Fmi
{
class Box;
class CoordinateMatrix;
}  // namespace Fmi
namespace SmartMet::Engine::Contour
{
struct Options;
}  // namespace SmartMet::Engine::Contour
namespace SmartMet::Spine
{
class Parameter;
}  // namespace SmartMet::Spine
template <class T>
class NFmiDataMatrix;

namespace SmartMet
{
namespace Engine
{
namespace Contour
{
struct CacheReportingStruct
{
  int contour_cache_max_size;
  int contour_cache_size;
};

class Engine : public Spine::SmartMetEngine
{
 public:
  // constructor is available only with a libconfig configuration file

  Engine() = delete;
  explicit Engine(const std::string& theFileName);

  // Produce vector of OGR geometries in output spatial reference

  std::vector<OGRGeometryPtr> contour(std::size_t theDataHash,
                                      const Fmi::SpatialReference& theOutputCRS,
                                      const NFmiDataMatrix<float>& theMatrix,
                                      const Fmi::CoordinateMatrix& theCoordinates,
                                      const Options& theOptions) const;

  std::vector<OGRGeometryPtr> contour(std::size_t theDataHash,
                                      const Fmi::SpatialReference& theOutputCRS,
                                      const NFmiDataMatrix<float>& theMatrix,
                                      const Fmi::CoordinateMatrix& theCoordinates,
                                      const Fmi::Box& theClipBox,
                                      const Options& theOptions) const;

  // Produce a cross section contour
  std::vector<OGRGeometryPtr> crossection(NFmiFastQueryInfo& theQInfo,
                                          const Options& theOptions,
                                          double theLon1,
                                          double theLat1,
                                          double theLon2,
                                          double theLat2,
                                          std::size_t theSteps) const;

  // Produce a cross section contour with given parameter for Z-values
  std::vector<OGRGeometryPtr> crossection(NFmiFastQueryInfo& theQInfo,
                                          const Spine::Parameter& theZParameter,
                                          const Options& theOptions,
                                          double theLon1,
                                          double theLat1,
                                          double theLon2,
                                          double theLat2,
                                          std::size_t theSteps) const;

  CacheReportingStruct getCacheSizes() const;
  void clearCache() const;

  // Prepare the unshifted grid only. View-dependent shifts have separate keys.
  void preloadAnalysis(const Fmi::CoordinateMatrix &coordinates,
                       const Fmi::SpatialReference &crs) const;

  // The number of grid cells smoothed so far by all engines, for tests
  static std::size_t smoothedCells();

 protected:
  void init() override;
  void shutdown() override;

 private:
  // Hide caches etc behind an implementation
  class Impl;

  std::shared_ptr<Impl> itsImpl;

  Fmi::Cache::CacheStatistics getCacheStats() const override;

};  // class Engine

}  // namespace Contour
}  // namespace Engine
}  // namespace SmartMet

// ======================================================================
