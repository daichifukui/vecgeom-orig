#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASETORUS2_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASETORUS2_HH

#include "VecGeom/volumes/Torus2.h"
#include "VecGeomTest/TestCaseCommon.h"

namespace vecgeom {
namespace test {

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTorus2GeneralTestSolid()
{
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleTorus2("test-torus2-general", 5., 10., 30., 0.25 * vecgeom::kPi, 0.75 * vecgeom::kPi));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTorus2WideSectorTestSolid()
{
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleTorus2("test-torus2-wide-sector", 5., 10., 30., 0.2, 4.7));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTorus2SimpleTestSolid()
{
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleTorus2("test-torus2-simple", 0., 10., 30., 0., vecgeom::kTwoPi));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTorus2HGTDCoolingFluidTestSolid()
{
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleTorus2("test-torus2-hgtd-cooling-fluid", 0., 1.5, 840., 0., vecgeom::kTwoPi));
}

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTorus2RingWireTestSolid()
{
  return std::unique_ptr<vecgeom::VPlacedVolume>(
      new vecgeom::SimpleTorus2("test-torus2-ring-wire", 1., 5., 100., 0., vecgeom::kTwoPi));
}

} // namespace test
} // namespace vecgeom

#endif
