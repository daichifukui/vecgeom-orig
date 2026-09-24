#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASEPOLYHEDRON_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASEPOLYHEDRON_HH

#include "VecGeom/volumes/Polyhedron.h"
#include "VecGeomTest/TestCaseCommon.h"

namespace vecgeom {
namespace test {

inline std::unique_ptr<vecgeom::VPlacedVolume> MakePolyhedronPhiSectionTestSolid()
{
  constexpr int nplanes               = 5;
  vecgeom::Precision zplanes[nplanes] = {-4., -1., 0., 1., 4.};
  vecgeom::Precision rinner[nplanes]  = {1., 0.75, 0.5, 0.75, 1.};
  vecgeom::Precision router[nplanes]  = {1.5, 1.5, 1.5, 1.5, 1.5};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimplePolyhedron("test-polyhedron-phi-section", 15. * vecgeom::kDegToRad, 340. * vecgeom::kDegToRad,
                                    5, nplanes, zplanes, rinner, router));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakePolyhedronNarrowSectorTestSolid()
{
  constexpr int nplanes               = 4;
  vecgeom::Precision zplanes[nplanes] = {-20., 0., 0., 20.};
  vecgeom::Precision rinner[nplanes]  = {5., 5., 5., 5.};
  vecgeom::Precision router[nplanes]  = {20., 20., 30., 30.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimplePolyhedron("test-polyhedron-narrow-sector", 0.2, 1.2, 4, nplanes, zplanes, rinner, router));
}

// Full phi (no cutout): exercises PolyhedronImplementation's RZ-outline
// safety fast path, not reached by either sectioned case above.
inline std::unique_ptr<vecgeom::VPlacedVolume> MakePolyhedronFullPhiTestSolid()
{
  constexpr int nplanes               = 3;
  vecgeom::Precision zplanes[nplanes] = {-8., 0., 8.};
  vecgeom::Precision rinner[nplanes]  = {1., 1., 1.};
  vecgeom::Precision router[nplanes]  = {5., 6., 5.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(new vecgeom::SimplePolyhedron(
      "test-polyhedron-full-phi", 0., 360. * vecgeom::kDegToRad, 6, nplanes, zplanes, rinner, router));
}

// A full solid prism exercises the local-face normal path.
inline std::unique_ptr<vecgeom::VPlacedVolume> MakePolyhedronPrismTestSolid()
{
  vecgeom::Precision zplanes[2] = {-80., 80.};
  vecgeom::Precision rinner[2]  = {0., 0.};
  vecgeom::Precision router[2]  = {60., 60.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimplePolyhedron("test-polyhedron-prism", 0., vecgeom::kTwoPi, 8, 2, zplanes, rinner, router));
}

} // namespace test
} // namespace vecgeom

#endif
