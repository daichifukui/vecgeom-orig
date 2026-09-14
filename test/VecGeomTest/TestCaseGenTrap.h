#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASEGENTRAP_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASEGENTRAP_HH

#include "VecGeom/volumes/GenTrap.h"
#include "VecGeomTest/TestCaseCommon.h"

namespace vecgeom {
namespace test {

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeGenTrapPlanarTestSolid()
{
  vecgeom::Precision verticesx[8] = {-3., -3., 3., 3., -2., -2., 2., 2.};
  vecgeom::Precision verticesy[8] = {-3., 3., 3., -3., -2., 2., 2., -2.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleGenTrap("test-gentrap-planar", verticesx, verticesy, 5.));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeGenTrapTwistedTestSolid()
{
  vecgeom::Precision verticesx[8] = {-3., -2.5, 3., 2.5, -2., -2., 2., 2.};
  vecgeom::Precision verticesy[8] = {-2.5, 3., 2.5, -3., -2., 2., 2., -2.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleGenTrap("test-gentrap-twisted", verticesx, verticesy, 5.));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeGenTrapEMECTestSolid()
{
  vecgeom::Precision verticesx[8] = {0.896627857949204, -0.948748880854048, -1.63491584809173, 1.46457499100965,
                                     -5.65714565287452, -7.50463942638245,  -23.6312418315791, -20.5248321431158};
  vecgeom::Precision verticesy[8] = {613.710713143274, 613.710713143274, 2000.80727630046, 2000.80727630046,
                                     616.052231799555, 616.052231799555, 2008.45977950464, 2008.45977950464};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleGenTrap("test-gentrap-emec", verticesx, verticesy, 7.08333333333333));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeGenTrapRotatedTopTestSolid()
{
  vecgeom::Precision x[8] = {-3., -3., 3., 3.}, y[8] = {-5., 5., 5., -5.};
  const auto cosine = std::cos(0.9), sine = std::sin(0.9);
  for (int i = 0; i < 4; ++i) {
    x[i + 4] = cosine * x[i] - sine * y[i];
    y[i + 4] = sine * x[i] + cosine * y[i];
  }
  return std::unique_ptr<vecgeom::VPlacedVolume>(new vecgeom::SimpleGenTrap("test-gentrap-rotated-top", x, y, 7.));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeGenTrapPartialHeavyTwistTestSolid()
{
  vecgeom::Precision verticesx[8] = {-3., -3., 3., 3., -2., -2., -1.8, 3.};
  vecgeom::Precision verticesy[8] = {-3., 3., 3., -3., -2., 0., 5., -3.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleGenTrap("test-gentrap-partial-heavy-twist", verticesx, verticesy, 5.));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeGenTrapMixedPlanarTwistedTestSolid()
{
  // Two planar and two twisted laterals: no all-planar tessellated shortcut.
  vecgeom::Precision verticesx[8] = {-3., -3., 3., 3., -3., -3., 3., 2.};
  vecgeom::Precision verticesy[8] = {-3., 3., 3., -3., -3., 3., 3., -2.};
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleGenTrap("test-gentrap-mixed-planar-twisted", verticesx, verticesy, 5.));
}

} // namespace test
} // namespace vecgeom

#endif
