#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASEEXTRUDED_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASEEXTRUDED_HH

#include "VecGeom/volumes/Extruded.h"
#include "VecGeomTest/TestCaseCommon.h"

namespace vecgeom {
namespace test {

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedSimpleTestSolid(bool convex)
{
  constexpr size_t nvert               = 8;
  vecgeom::XtruVertex2 vertices[nvert] = {{-3., -3.}, {-3., 3.},  {3., 3.},    {3., -3.},
                                          {1.5, -3.}, {1.5, 1.5}, {-1.5, 1.5}, {-1.5, -3.}};
  if (convex) {
    vertices[4] = {1.5, -3.5};
    vertices[5] = {0.5, -3.6};
    vertices[6] = {-0.5, -3.6};
    vertices[7] = {-1.5, -3.5};
  }

  vecgeom::XtruSection sections[2];
  sections[0].fOrigin.Set(0., 0., -4.);
  sections[0].fScale = 1.;
  sections[1].fOrigin.Set(0., 0., 4.);
  sections[1].fScale = 1.;

  return MakeStandalonePlacedTestSolid(convex ? "test-extruded-simple-convex" : "test-extruded-simple-concave",
                                       new vecgeom::UnplacedExtruded(nvert, vertices, 2, sections));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedSimpleConvexTestSolid()
{
  return MakeExtrudedSimpleTestSolid(true);
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedSimpleConcaveTestSolid()
{
  return MakeExtrudedSimpleTestSolid(false);
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedShiftedConcaveTestSolid()
{
  vecgeom::XtruVertex2 vertices[] = {{-50., -50.}, {-50., 50.}, {0., 50.}, {0., 0.}, {50., 0.}, {50., -50.}};
  vecgeom::XtruSection sections[] = {{{0., 0., -80.}, 1.}, {{10., 5., 80.}, .7}};
  return MakeStandalonePlacedTestSolid("test-extruded-shifted-concave",
                                       new vecgeom::UnplacedExtruded(6, vertices, 2, sections));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedConcaveStarTestSolid()
{
  vecgeom::XtruVertex2 vertices[32];
  for (int i = 0; i < 32; ++i) {
    const auto phi    = -vecgeom::kTwoPi * i / 32.;
    const auto radius = i % 2 ? 35. : 60.;
    vertices[i]       = {radius * std::cos(phi), radius * std::sin(phi)};
  }
  vecgeom::XtruSection sections[] = {{{0., 0., -80.}, 1.}, {{10., 5., 80.}, .7}};
  return MakeStandalonePlacedTestSolid("test-extruded-concave-star",
                                       new vecgeom::UnplacedExtruded(32, vertices, 2, sections));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedMultiLayerTestSolid()
{
  constexpr size_t nvert = 8;
  constexpr size_t nsect = 4;
  vecgeom::XtruVertex2 vertices[nvert];
  vecgeom::XtruSection sections[nsect];

  vertices[0].x = -3.;
  vertices[0].y = -3.;
  vertices[1].x = -3.;
  vertices[1].y = 3.;
  vertices[2].x = 3.;
  vertices[2].y = 3.;
  vertices[3].x = 3.;
  vertices[3].y = -3.;
  vertices[4].x = 1.5;
  vertices[4].y = -3.;
  vertices[5].x = 1.5;
  vertices[5].y = 1.5;
  vertices[6].x = -1.5;
  vertices[6].y = 1.5;
  vertices[7].x = -1.5;
  vertices[7].y = -3.;

  sections[0].fOrigin.Set(-2., 1., -4.0);
  sections[0].fScale = 1.5;
  sections[1].fOrigin.Set(0., 0., 1.0);
  sections[1].fScale = 0.5;
  sections[2].fOrigin.Set(0., 0., 1.5);
  sections[2].fScale = 0.7;
  sections[3].fOrigin.Set(2., 2., 4.0);
  sections[3].fScale = 0.9;

  return MakeStandalonePlacedTestSolid("test-extruded-multilayer",
                                       new vecgeom::UnplacedExtruded(nvert, vertices, nsect, sections));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeExtrudedConvexMultiLayerTestSolid()
{
  constexpr size_t nvert = 8;
  constexpr size_t nsect = 4;
  vecgeom::XtruVertex2 vertices[nvert];
  vecgeom::XtruSection sections[nsect];

  vertices[0].x = -3.;
  vertices[0].y = -3.;
  vertices[1].x = -3.;
  vertices[1].y = 3.;
  vertices[2].x = 3.;
  vertices[2].y = 3.;
  vertices[3].x = 3.;
  vertices[3].y = -3.;
  vertices[4].x = 1.5;
  vertices[4].y = -3.5;
  vertices[5].x = 0.5;
  vertices[5].y = -3.6;
  vertices[6].x = -0.5;
  vertices[6].y = -3.6;
  vertices[7].x = -1.5;
  vertices[7].y = -3.5;

  sections[0].fOrigin.Set(-2., 1., -4.0);
  sections[0].fScale = 1.5;
  sections[1].fOrigin.Set(0., 0., 1.0);
  sections[1].fScale = 0.5;
  sections[2].fOrigin.Set(0., 0., 1.5);
  sections[2].fScale = 0.7;
  sections[3].fOrigin.Set(2., 2., 4.0);
  sections[3].fScale = 0.9;

  return MakeStandalonePlacedTestSolid("test-extruded-convex-multilayer",
                                       new vecgeom::UnplacedExtruded(nvert, vertices, nsect, sections));
}

} // namespace test
} // namespace vecgeom

#endif
