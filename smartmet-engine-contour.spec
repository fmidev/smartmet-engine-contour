%define DIRNAME contour
%define LIBNAME smartmet-%{DIRNAME}
%define SPECNAME smartmet-engine-%{DIRNAME}
Summary: SmartMet contour engine
Name: %{SPECNAME}
Version: 26.12.26
Release: 1%{?dist}.fmi
License: MIT
Group: SmartMet/Engines
URL: https://github.com/fmidev/smartmet-engine-contour
Source0: %{name}.tar.gz
BuildRoot: %{_tmppath}/%{name}-%{version}-%{release}-root-%(%{__id_u} -n)

# https://fedoraproject.org/wiki/Changes/Broken_RPATH_will_fail_rpmbuild
%global __brp_check_rpaths %{nil}

%if 0%{?rhel} && 0%{rhel} < 9
%define smartmet_boost boost169
%else
%define smartmet_boost boost
%endif

BuildRequires: %{smartmet_boost}-devel
BuildRequires: bzip2-devel
BuildRequires: gcc-c++
BuildRequires: gdal312-devel
BuildRequires: geos313-devel
BuildRequires: make
BuildRequires: rpm-build
BuildRequires: libconfig17-devel
BuildRequires: smartmet-library-gis-devel >= 26.12.18
BuildRequires: smartmet-library-macgyver-devel >= 26.12.3
BuildRequires: smartmet-library-trax-devel >= 26.12.18-2
BuildRequires: smartmet-library-spine-devel >= 26.12.3
BuildRequires: smartmet-library-timeseries-devel >= 26.12.3
BuildRequires: sparsehash-devel
BuildRequires: zlib-devel
Requires: %{smartmet_boost}-iostreams
Requires: %{smartmet_boost}-system
Requires: %{smartmet_boost}-thread
Requires: gdal312-libs
Requires: geos313
Requires: smartmet-library-gis >= 26.12.18
Requires: smartmet-library-trax >= 26.12.18-2
Requires: smartmet-library-macgyver >= 26.12.3
Requires: smartmet-library-newbase >= 26.12.3
Requires: smartmet-library-spine >= 26.12.3
Requires: smartmet-library-timeseries >= 26.12.3
Requires: libconfig17

Provides: %{SPECNAME}
Obsoletes: smartmet-brainstorm-contour < 16.11.1
Obsoletes: smartmet-brainstorm-contour-debuginfo < 16.11.1
%if 0%{?rhel} && 0%{rhel} < 9
#TestRequires: boost169-devel
%else
#TestRequires: boost-devel
%endif
#TestRequires: bzip2-devel
#TestRequires: gcc-c++
#TestRequires: gdal312-devel
#TestRequires: geos313-devel
#TestRequires: libjpeg-turbo-devel
#TestRequires: libpng-devel
#TestRequires: smartmet-engine-querydata >= 26.12.3
#TestRequires: smartmet-engine-querydata-devel >= 26.12.3
#TestRequires: smartmet-library-regression
#TestRequires: smartmet-library-spine-devel >= 26.12.3
#TestRequires: smartmet-library-spine-devel >= 26.12.3
#TestRequires: smartmet-library-macgyver >= 26.12.3
#TestRequires: smartmet-library-timeseries-devel >= 26.12.3
#TestRequires: smartmet-library-gis >= 26.12.18
#TestRequires: smartmet-library-trax >= 26.12.18-2
#TestRequires: smartmet-library-trax-devel >= 26.12.18-2
#TestRequires: smartmet-test-data >= 26.8.26
#TestRequires: zlib-devel


%description
SmartMet contour engine

%package -n %{SPECNAME}-devel
Summary: SmartMet %{SPECNAME} development headers
Group: SmartMet/Development
Provides: %{SPECNAME}-devel
Requires: %{SPECNAME} = %{version}-%{release}
Requires: smartmet-library-trax-devel >= 26.12.18-2
Requires: smartmet-library-gis-devel
Requires: smartmet-library-newbase-devel
Requires: smartmet-library-spine-devel
Requires: smartmet-library-macgyver-devel
Requires: libconfig17-devel
Obsoletes: smartmet-brainstorm-contour-devel < 16.11.1
%description -n %{SPECNAME}-devel
SmartMet %{SPECNAME} development headers.

%prep
rm -rf $RPM_BUILD_ROOT

%setup -q -n %{SPECNAME}

%build -q -n %{SPECNAME}
make %{_smp_mflags}

%install
%makeinstall
mkdir -p $RPM_BUILD_ROOT%{_sysconfdir}/smartmet/engines

%clean
rm -rf $RPM_BUILD_ROOT

%files -n %{SPECNAME}
%defattr(0775,root,root,0775)
%{_datadir}/smartmet/engines/%{DIRNAME}.so
%defattr(0644,root,root,0755)
%dir %{_datadir}/smartmet/config-schema
%{_datadir}/smartmet/config-schema/engines.contour.json

%files -n %{SPECNAME}-devel
%defattr(0664,root,root,0775)
%{_includedir}/smartmet/engines/%{DIRNAME}

%changelog
* Sat Dec 26 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.26-1.fmi
- Added preloadAnalysis for preparing the coordinate analysis of a grid at startup
- Simultaneous requests for the same grid share one coordinate analysis
- The y-ranges of the grid rows are calculated once per grid instead of once per tile
- The data is no longer copied for smoothing

* Fri Dec 18 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.18-2.fmi
- Read NormalGrid, PaddedGrid and ShiftedGrid rows in bulk for Trax

* Fri Dec 18 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.18-1.fmi
- Fixed world maps of global data whose edges cut the data, such as a map from 180W to 180E of data from 0 to 360, or a Mollweide map of data from 0 to 360 centered elsewhere than on the antimeridian: the grid cell cut by the edges was not drawn, leaving a strip without data at one or both edges of the map. With gis 26.12.18 also for data of less than about 100 columns, such as data of 5 degrees
- Smoothing of global data goes around the globe: the columns at the edges of the grid were smoothed as edges of the data, and the contours did not meet where the edges meet, such as along a meridian of a polar map or at the edges of a world map beginning where the data begins. The Savitzky-Golay smoothing (filter_size, filter_degree) of global data turned for the map needs trax 26.12.18
- Fixed the isoband of missing values to be a valid polygon in maps where the rows or columns of the grid do not go from west to east or from south to north, such as polar maps of global data: the cells padding the grid were placed outside the data by the coordinates of the rows and columns, and the outer ring of the isoband went back and forth far outside the map
- Fixed polar maps of global latlon data: the grid cells next to the pole were not contoured, leaving a hole at the pole with notches along the axes of the map. Requires gis 26.12.18, which accepts the cells, and trax 26.12.18, which keeps the isobands meeting at the pole valid
- Fixed the isoband of missing values where the data extends outside the projection next to the contoured cells, such as beyond the horizon of an orthographic map or at the antipode of the center of a polar Lambert azimuthal equal area map: the cells padding the data had no coordinates, and the isoband could cover the whole map
- Nothing is cached any more by a bad hash value (Fmi::bad_hash) of the data or of the coordinates: all such data or grids shared the same cache entries. gis 26.12.18 gives a bad hash value to coordinate matrices changed with set(), such as grids filled point by point, whose hash value used to depend on the size of the grid only

* Thu Dec 17 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.17-1.fmi
- Fixed maps in polar coordinate systems such as EPSG:3413: a band of the map was moved elsewhere as if the globe were turned for a Pacific view
- Fixed WebMercator and latlon maps which reach beyond the antimeridian: a map which also crosses the prime meridian lost the data on one side of it, a map west of the antimeridian had a gap at it, and a map more than half a globe away was empty
- The contour cache key includes the box of the map, which decides how global data is turned around the globe
- Fixed world maps of a grid which crosses the antimeridian without going around the globe: the isobands were drawn through the whole map from one edge of the grid to the other
- Fixed the last grid cell of global data from 0 to 360 to be drawn in a map from 0 to 360 whichever way its coordinates are rounded

* Fri Dec 11 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.11-1.fmi
- Removed redundant destructor declarations

* Tue Dec  8 2026 Andris Pavēnis <andris.pavenis@fmi.fi> 26.12.8-1.fmi
- Repackage

* Fri Dec 04 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.4-1.fmi
- Added a schema of the configuration settings, installed as /usr/share/smartmet/config-schema/engines.contour.json

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-4.fmi
- Apply the unit conversion to the limits of a cross section
- Flip the mask of the cells to be contoured with the grid
- Smooth a tile with the data around it, only within the reach of the smoother

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-3.fmi
- Include closed_range, validate, strict and desliver in the contour cache key
- Do not let the contour cache decide which isoband includes its upper limit

* Thu Dec 3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-2.fmi
- Repackaged due to the ABI change of the date library in macgyver

* Thu Dec  3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.3-1.fmi
- Fixed the contour cache to distinguish a missing isoband limit from the limit 0

* Wed Dec  2 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.12.2-1.fmi
- An empty contour with minarea returns an empty geometry instead of a null pointer

* Mon Nov 30 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.30-1.fmi
- GDAL error messages are now included in the exceptions thrown when a GDAL call fails

* Fri Nov 27 2026 Andris Pavēnis <andris.pavenis@fmi.fi> 26.11.27-1.fmi
- Add cancelation check in possibly long operations

* Sat Nov 21 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.21-1.fmi
- Fixed the contour limits of a unit conversion with both a multiplier and an offset (for
  example Celsius to Fahrenheit): the limits were converted with limit/a-b instead of
  (limit-b)/a, which moved the isolines and isobands. Products tuned around the old
  behaviour need their limits corrected
- A negative multiplier now swaps the limits of an isoband

* Fri Nov 13 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.11.13-1.fmi
- Include cleanup: headers include what they use and prefer forward declarations,
  unnecessary includes removed. No functional changes, but code using these headers may
  need to add includes it used to get indirectly

* Mon Oct 19 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.17-2.fmi
- Repackaged: simultaneous CI runs corrupted the 26.10.17-1 RPMs
* Sat Oct 17 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.17-1.fmi
- Split functions with a cognitive complexity above 25 into smaller helpers, no functional changes

* Fri Oct 16 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.16-1.fmi
- Rebuilt due to ABI changes in macgyver, spine, newbase and other libraries

* Thu Oct 15 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.15-1.fmi
- Fixed mechanical clang-tidy findings (internal linkage, unused parameters, initialization, redundant code), no functional changes
- Requires 26.10.15 versions of newbase, spine due to their ABI changes
- Fixed clang-tidy correctness findings (member initialization, rule of five, printf formats, dead stores)

* Sun Oct 11 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.11-1.fmi
- Use range-based for loops where clang-tidy suggests it, no functional changes

* Sat Oct  3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.3-1.fmi
- Fixed cross sections of data with decreasing level values such as pressure levels, the vertical
  coordinates were corrupted when the levels were reversed

* Fri Oct 02 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.10.2-1.fmi
- Rebuilt against macgyver 26.10.2 where Fmi::Cache::Cache uses CLOCK eviction instead of LRU.
  CLOCK is faster than LRU since a cache hit only takes a shared lock (ABI change)

* Wed Sep 23 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.9.23-1.fmi
- Repackaged due to base library ABI changes

* Wed Sep 16 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.9.16-1.fmi
- Repackaged due to Fmi::Cache::Cache locking changes

* Mon Aug  3 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.8.3-1.fmi
- Cache the mask of the contoured cells for tiled requests to speed up WMS contouring

* Wed Jun 24 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.6.24-1.fmi
- Added contour.threads configuration and a per-request thread override for band-parallel contouring

* Tue May  5 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.5.5-2.fmi
- Fixed RPM dependencies

* Tue Apr 28 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.4.28-2.fmi
- Link explicitly against smartmet-library-timeseries (was relying on transitive linking)

* Wed Apr 22 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.4.22-1.fmi
- Add subdivide option for contouoring to smoothen contours by bilinear interpolation

* Mon Apr 13 2026 Mika Heiskanen <mika.heiskanen@fmi.fi> - 26.4.13-1.fmi
- Repackaged due to API changes

* Wed Feb  4 2026 Andris Pavēnis <andris.pavenis@fmi.fi> 26.2.4-1.fmi
- Update to proj-9.7, gdal-3.12, fmt-12

* Tue Feb 18 2025 Andris Pavēnis <andris.pavenis@fmi.fi> 25.2.18-1.fmi
- Update to gdal-3.10, geos-3.13 and proj-9.5

* Fri Nov  8 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.11.8-1.fmi
- Repackage due to smartmet-library-spine ABI changes

* Wed Oct 30 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> - 24.10.30-1.fmi
- Fixed tiled contouring to use minimal data

* Wed Aug  7 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.8.7-1.fmi
- Update to gdal-3.8, geos-3.12, proj-94 and fmt-11

* Wed Jul 31 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> - 24.7.31-1.fmi
- Fixed index overflow in grid BBOX calculations

* Fri Jul 12 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.7.12-1.fmi
- Replace many boost library types with C++ standard library ones

* Wed May 29 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> - 24.5.29-1.fmi
- Repackaged due to Fmi::DateTime hash_value changes

* Thu May 16 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.5.16-1.fmi
- Clean up boost date-time uses

* Tue May  7 2024 Andris Pavēnis <andris.pavenis@fmi.fi> 24.5.7-1.fmi
- Use Date library (https://github.com/HowardHinnant/date) instead of boost date_time

* Wed Apr 17 2024 Mika Heiskanen <mheiskan@rhel8.dev.fmi.fi> - 24.4.17-1.fmi
- Avoid unnecessary OGRSpatialReference::Clone which can crash with PROJ 9.0

* Fri Feb 23 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> 24.2.23-2.fmi
- Full repackaging

* Fri Feb 23 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> 24.2.23-1.fmi
- Full repackaging

* Tue Jan 30 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> 24.1.30-1.fmi
- Repackaged due to newbase ABI changes

* Fri Jan  5 2024 Mika Heiskanen <mika.heiskanen@fmi.fi> - 24.1.5-1.fmi
- Faster unit conversions by transforming the limits instead of the data

* Tue Oct  3 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.10.3-1.fmi
- Improved shifting of data when 180th parallel crossings are detected (BRAINSTORM-2734)
- Silenced compiler warnings

* Mon Aug 28 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.8.28-1.fmi
- Added detection for WebMercator BBOX requests requiring a shift to a Pacific view (generic solution used)

* Thu Aug 17 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.8.17-1.fmi
- Moved Savitzky-Golay filtering from Trax library
- Smoothen only the required area for each WMS tile

* Fri Jul 28 2023 Andris Pavēnis <andris.pavenis@fmi.fi> 23.7.28-1.fmi
- Repackage due to bulk ABI changes in macgyver/newbase/spine

* Tue Jul 25 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.25-2.fmi
- Fixed coordinate analysis caching to be grid based instead of data based
- Calculate coordinate analysis asynchronously to block the same analysis request from many tiles

* Tue Jul 25 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.25-1.fmi
- Changed sliver removal to be off by default for backward compatibility

* Mon Jul 24 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.24-1.fmi
- Use floating point precision for data to avoid rounding issues
- Added sliver removal options

* Fri Jul 14 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.14-1.fmi
- Enabled modifying closed_range/validate/strict settings for contouring

* Wed Jul 12 2023 Andris Pavēnis <andris.pavenis@fmi.fi> 23.7.12-1.fmi
- Use postgresql 15, gdal 3.5, geos 3.11 and proj-9.0

* Mon Jul 10 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.7.10-1.fmi
- Silenced compiler warnings

* Tue Jun 13 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.6.13-1.fmi
- Support internal and environment variables in configuration files

* Thu Mar  9 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.3.9-1.fmi
- Fixed destructors not to throw
- Fixed extrapolation not to dereference an empty unique_ptr

* Thu Jan 26 2023 Mika Heiskanen <mika.heiskanen@fmi.fi> - 23.1.26-1.fmi
- Silenced CodeChecker warnings

* Mon Dec 19 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.12.19-1.fmi
- Added a Grid::shell method to fix midpoint interpolation problems in extrapolating too far outside the grid

* Wed Oct  5 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.10.5-1.fmi
- Do not use boost::noncopyable

* Thu Sep 29 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.9.29-1.fmi
- Fixed grid adapter bugs

* Fri Sep  9 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.9.9-1.fmi
- Repackaged since TimeSeries library ABI changed

* Wed Jul 27 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.7.27-1.fmi
- Repackaged since macgyver CacheStats ABI changed

* Fri Jun 17 2022 Andris Pavēnis <andris.pavenis@fmi.fi> 22.6.17-1.fmi
- Add support for RHEL9. Update libpqxx to 7.7.0 (rhel8+) and fmt to 8.1.1

* Thu Jun  2 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.6.2-1.fmi
- Fixed implementation of contouring shifted grids

* Tue May 24 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.24-1.fmi
- Repackaged due to NFmiArea ABI changes

* Fri May 20 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.20-1.fmi
- Repackaged due to ABI changes to newbase LatLon methods

* Wed May 18 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.18-1.fmi
- Removed obsolete #ifdef WGS84

* Thu May 12 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.12-1.fmi
- Fixed cross section contouring limits to be one less than the size of the coordinate matrix

* Thu May  5 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.5-1.fmi
- Repackaged since Trax ABI switched from using doubles to floats

* Wed May  4 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.5.4-2.fmi
- Use Trax for contouring
- Use tiled contouring by default
- Fixed data smoothing

* Fri Mar 11 2022 Mika Heiskanen <mika.heiskanen@fmi.fi> - 22.3.11-1.fmi
- Repackaged due to refactored library dependencies

* Fri Jan 21 2022 Andris Pavēnis <andris.pavenis@fmi.fi> 22.1.21-1.fmi
- Repackage due to upgrade of packages from PGDG repo: gdal-3.4, geos-3.10, proj-8.2

* Tue Dec  7 2021 Andris Pavēnis <andris.pavenis@fmi.fi> 21.12.7-1.fmi
- Update to postgresql 13 and gdal 3.3

* Tue Sep 28 2021 Andris Pavēnis <andris.pavenis@fmi.fi> 21.9.28-1.fmi
- Repackage due to dependency change: moving libconfig files to differentr directory

* Mon Sep 13 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.9.13-1.fmi
- Repackaged due to Fmi::Cache statistics fixes

* Tue Sep  7 2021 Andris Pavēnis <andris.pavenis@fmi.fi> 21.9.7-1.fmi
- Rebuild due to dependency changes

* Mon Aug 30 2021 Anssi Reponen <anssi.reponen@fmi.fi> - 21.8.30-1.fmi
- Cache counters added (BRAINSTORM-1005)

* Tue Aug 17 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.8.17-1.fmi
- Repackaged due to shutdown ABI changes

* Wed Jul 28 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.7.28-1.fmi
- Silenced compiler warnings

* Mon Jun 28 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.6.28-1.fmi
- Detect newbase version from external WGS84 define

* Thu May 20 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.5.20-2.fmi
- Repackaged with improved hashing functions

* Thu May 20 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.5.20-1.fmi
- Use Fmi hash functions, boost::hash_combine produces too many collisions

* Thu May  6 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.5.6-1.fmi
- Repackaged due to ABI changes in NFmiAzimuthalArea

* Tue Apr 13 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.4.13-1.fmi
- Repackaged with the latest Tron library: match isolines with isoband boundaries

* Fri Apr  9 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.4.9-3.fmi
- Avoid unnecessary copy of coordinates if no flipping is needed

* Fri Apr  9 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.4.9-2.fmi
- More Tron optimizations

* Thu Apr  8 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.4.8-1.fmi
- Rebuilt with optimized Tron library

* Tue Mar 23 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.3.23-1.fmi
- Repackaged due to geos39 updates

* Thu Feb 18 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.2.18-1.fmi
- Use new NFmiPoint API

* Thu Feb 11 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.2.11-1.fmi
- Use GIS-library definition of OGRGeometryPtr for consistency

* Wed Feb 10 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.2.10-1.fmi
- Use CoordinateMatrix APIs

* Thu Jan 14 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.1.14-1.fmi
- Repackaged smartmet to resolve debuginfo issues

* Tue Jan  5 2021 Mika Heiskanen <mika.heiskanen@fmi.fi> - 21.1.5-1.fmi
- Upgrade to GEOS 3.9

* Mon Dec 28 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.12.28-1.fmi
- Upgraded tron library

* Tue Dec 15 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.12.15-1.fmi
- Upgrade to pgdg12

* Fri Nov  6 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.11.6-1.fmi
- Modified includes to enable gdal 3.0 support

* Tue Oct  6 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.10.6-1.fmi
- Enable sensible relative libconfig include paths

* Wed Sep 23 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.8.23-1.fmi
- Use Fmi::Exception instead of Spine::Exception

* Thu Aug 27 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.8.27-1.fmi
- NFmiGrid API changed

* Wed Aug 26 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.8.26-1.fmi
- Numerous newbase API changes

* Fri Aug 21 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.8.21-1.fmi
- Upgraded to fmt 6.2

* Thu Jul  2 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.7.2-1.fmi
- SpatialReference API changed

* Wed May 13 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.5.13-1.fmi
- Repackaged since Spine Parameter class ABI changed

* Thu Apr 23 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.4.22-1.fmi
- Rewrote global grid wrapping code

* Wed Apr 22 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.4.20-1.fmi
- Improved gdal30/geos38 detection

* Sat Apr 18 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.4.18-1.fmi
- Upgraded to Boost 1.69

* Thu Apr  9 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.4.9-1.fmi
- Repackaged since code inlines from Tron changed

* Thu Apr  2 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.4.2-1.fmi
- Use NFmiCoordinateMatrix instead of NFmiDataMatrix<NFmiPoint>

* Mon Mar 30 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.3.30-1.fmi
- Full repackaging of the server

* Thu Feb 13 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.2.13-1.fmi
- Use GDAL forward declarations in Engine API to avoid dependency escalation

* Wed Feb 12 2020 Mika Heiskanen <mika.heiskanen@fmi.fi> - 20.2.12-1.fmi
- Repackaged due to API changes

* Fri Dec 13 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.12.13-1.fmi
- Repackaged due to NFmiArea API changes

* Wed Dec 11 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.12.11-1.fmi
- Upgrade to GDAL 3.0 and GEOS 3.8

* Wed Nov 20 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.11.20-1.fmi
- Repackaged due to newbase API changes

* Thu Oct 31 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.10.31-2.fmi
- Rebuild due to Tron API changes (shared_ptr)

* Thu Oct 31 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.10.31-1.fmi
- Rebuilt due to newbase API/ABI changes

* Thu Sep 26 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.9.26-1.fmi
- Added support for GEOS 3

* Fri Feb 22 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.2.22-1.fmi
- Fixed contour cache hash value to include the minarea setting

* Thu Feb 21 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.2.21-1.fmi
- Added optional minarea setting for closed contours

* Tue Feb 12 2019 Mika Heiskanen <mika.heiskanen@fmi.fi> - 19.2.12-1.fmi
- Added extrapolation support

* Wed Jul 25 2018 Mika Heiskanen <mika.heiskanen@fmi.fi> - 18.7.25-1.fmi
- Prefer nullptr over NULL

* Fri Jun 29 2018 Mika Heiskanen <mika.heiskanen@fmi.fi> - 18.6.29-1.fmi
- Use less threads for contouring to avoid high CPU load peaks

* Wed May  9 2018 Mika Heiskanen <mika.heiskanen@fmi.fi> - 18.4.9-1.fmi
- Optimized missing value handling for speed

* Sat Apr  7 2018 Mika Heiskanen <mika.heiskanen@fmi.fi> - 18.4.7-1.fmi
- Upgrade to boost 1.66

* Tue Mar 20 2018 Mika Heiskanen <mika.heiskanen@fmi.fi> - 18.3.20-1.fmi
- Full repackaging of the server

* Fri Feb  9 2018 Mika Heiskanen <mika.heiskanen@fmi.fi> - 18.2.9-1.fmi
- Repackaged since base class SmartMetEngine size changed

* Wed Nov  1 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.11.1-1.fmi
- Rebuilt due to GIS-library API change

* Wed Sep 20 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.9.20-1.fmi
- Conturing now uses -Inf and Inf to represent open intervals
- Disabled -Ofast

* Tue Sep 12 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.9.12-1.fmi
- Added automatic detection of inverted grids to enforce geometry winding rules

* Sun Aug 27 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.8.28-1.fmi
- Upgrade to boost 1.65
- Detect when missing level values when calculating cross-sections

* Tue May 30 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.5.30-1.fmi
- Do not use maximal concurrency for conturing until better load balancing is implemented

* Tue Apr 25 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.4.25-2.fmi
- Bug fix: return empty vector if the input data is zero size, not a vector of empty shared pointers

* Tue Apr 25 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.4.25-1.fmi
- Prevent exceptions during contouring cause termination via thread exit

* Wed Apr 19 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.4.19-1.fmi
- Contouring is now done in parallel
- Added Engine::clearCache to facilitate speed comparisons

* Mon Apr 10 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.4.10-1.fmi
- Added boolean to the API which indicates whether the data needs to be wrapped around to cover the globe

* Wed Mar 15 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.3.15-1.fmi
- Recompiled since Spine::Exception changed

* Sat Feb 11 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.2.11-1.fmi
- Recpackaged due to newbase API change in function CreateNewArea

* Tue Feb  7 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.2.7-1.fmi
- Tron fixes to isoline building algorithm

* Tue Jan 31 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.1.31-1.fmi
- Recompiled with latest Tron without Google dense_hash for much better speed

* Mon Jan 30 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.1.30-1.fmi
- Tron now handles self-touching isolines correctly

* Thu Jan 19 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.1.19-1.fmi
- Recompiled with more robost isoline calculations

* Wed Jan 18 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.1.18-1.fmi
- Bug fix to Tron in handling self touching isolines

* Wed Jan  4 2017 Mika Heiskanen <mika.heiskanen@fmi.fi> - 17.1.4-1.fmi
- Changed to use renamed SmartMet base libraries

* Wed Nov 30 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.11.30-1.fmi
- New releace with refactored configuration files

* Fri Nov 18 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.11.18-1.fmi
- Rebuild with extra safety checks during contouring

* Tue Nov  1 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.11.1-1.fmi
- Namespace changed. Pimple class renamed to Impl.

* Tue Sep 20 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.9.20-1.fmi
- Geometries inserted into cache one by one, not as a vector

* Tue Sep 13 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.9.13-1.fmi
- Contour-engine API change: vector of isolines/isobands queried at once
- Hints-cache removed

* Tue Sep  6 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.9.6-1.fmi
- New exception handler

* Mon Aug 15 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.8.15-1.fmi
- Full recompile

* Tue Jun 14 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.6.14-1.fmi
- Full recompile

* Thu Jun  2 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.6.2-1.fmi
- Full recompile

* Wed Jun  1 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.6.1-1.fmi
- Added graceful shutdown

* Wed May 11 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.5.11-1.fmi
- Reduced cache size for data hints from 5000 to 1000 to reduce memory use
- Added cache size reporting

* Mon Apr 25 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.4.25-1.fmi
- Improved isoline contouring

* Wed Apr 20 2016 Tuomo Lauri <tuomo.lauri@fmi.fi> - 16.4.20-1.fmi
- Removed QEngine dependencies

* Fri Apr  1 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.4.1-1.fmi
- Using -Ofast for maximum speed
- Recompiled with Tron-library with a faster hole assignment algorithm

* Tue Mar 29 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.3.29-1.fmi
- Recompiled with a faster Tron-contouring library

* Mon Mar  7 2016 Tuomo Lauri <tuomo.lauri@fmi.fi> - 16.3.4-1.fmi
- Compiled against new QEngine

* Mon Jan 18 2016 Mika Heiskanen <mika.heiskanen@fmi.fi> - 16.1.18-1.fmi
- newbase API changed, full recompile

* Mon Oct 26 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.10.26-1.fmi
- Added proper debuginfo packaging

* Thu Oct 15 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.10.15-1.fmi
- Recompile with the latest Tron-library with polygon builder fixes.

* Fri Sep 18 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.9.18-1.fmi
- Handle pole and 180th meridian problems when reprojecting data

* Thu Sep 17 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.9.17-1.fmi
- Flip cross-section grids if necessary to force a right handed coordinate system

* Wed Sep 16 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.9.16-2.fmi
- Fixes to Tron rounding errors

* Wed Sep 16 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.9.16-1.fmi
- Fixes to Tron saddle point handling

* Tue Sep 15 2015 Tuomo Lauri <tuomo.lauri@fmi.fi> - 15.9.15-1.fmi
- Contouring method now throws error if parameter is unavailable

* Mon Sep 14 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.9.14-1.fmi
- Switch to using the faster FmiBuilder, GEOS builds polygons too slowly

* Tue Aug 18 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.8.18-1.fmi
- Recompile forced by HTTP API changes

* Mon Aug 17 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.8.17-1.fmi
- Use -fno-omit-frame-pointer to improve perf use

* Thu Apr  9 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.4.9-1.fmi
- newbase API changed

* Wed Apr  8 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.4.8-1.fmi
- Dynamic linking of smartmet libraries into use
- Added caching of querydata projections
- Added caching of querydata values
- Added caching of querydata value quadtrees

* Tue Feb 24 2015 Mika Heiskanen <mika.heiskanen@fmi.fi> - 15.2.24-1.fmi
- Recompiled with the latest newbase with symbol changes

* Wed Dec 17 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.12.17-1.fmi
- Recompiled due to spine API changes

* Thu Nov 13 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.11.13-1.fmi
- Recompiled due to newbase API changes

* Fri Oct 24 2014 Tuomo Lauri <tuomo.lauri@fmi.fi> - 14.10.24-1.fmi
- Decreased cache size to limit memory consumption

* Tue Sep  2 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.9.2-1.fmi
- Fixed zparameter to work when it is the first parameter in the data (index 0)

* Fri Aug 29 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.8.29-1.fmi
- Added caching of calclated contours

* Tue Aug 26 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.8.26-1.fmi
- Added possibility take cross section with any parameter as a height value

* Thu Aug 21 2014 Tuomo Lauri <tuomo.lauri@fmi.fi> - 14.8.21-2.fmi
- Fixed spatialref reference-counting related memory leak

* Thu Aug 21 2014 Tuomo Lauri <tuomo.lauri@fmi.fi> - 14.8.21-1.fmi
- Compiled with the fixed Tron

* Thu Aug  7 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.8.7-1.fmi
- Fixed a dereference of a null shared pointer

* Wed Aug  6 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.8.6-2.fmi
- Fixed the contourer to use geographic coordinates for latlon and rotated latlon data

* Wed Jul 30 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.7.30-1.fmi
- Added support for contouring cross sections

* Fri Jul 25 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.7.25-1.fmi
- Rebuilt with the latest GDAL

* Wed Jul  2 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.7.2-1.fmi
- Isobands can now be requested with boost::optional lolimit and hilimit

* Thu Jun 26 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.6.16-1.fmi
- Added support for unit conversions
- Added support for selecting the level

* Wed Jun 11 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.6.11-1.fmi
- Recompiled with latest libgis API

* Wed Jun  4 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.6.4-1.fmi
- Refactored to use libgis

* Thu Feb 20 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.2.20-1.fmi
- First alpha version doing actual contouring

* Wed Feb 12 2014 Mika Heiskanen <mika.heiskanen@fmi.fi> - 14.2.12-1.fmi
- First alpha version
