/**
 * @file TestCaseScaledShape.h
 * @brief Non-uniform ScaledShape cases used by the shape-contract checker.
 */

#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASESCALEDSHAPE_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASESCALEDSHAPE_HH

#include <memory>

#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/Orb.h"
#include "VecGeom/volumes/ScaledShape.h"
#include "VecGeomTest/TestCaseCommon.h"

namespace vecgeom {
namespace test {

/// @brief Build the nonuniformly scaled box used for topology checks.
/// @return Standalone scaled box with half-lengths (10, 3.5, 13.5).
inline std::unique_ptr<vecgeom::VPlacedVolume> MakeScaledBoxTestSolid()
{
  auto *box = MakeLeakedStandalonePlacedVolume("test-scaled-box-source", new vecgeom::UnplacedBox(5., 7., 9.));
  return MakeStandalonePlacedTestSolid("test-scaled-box", new vecgeom::UnplacedScaledShape(box, 2., 0.5, 1.5));
}

/// @brief Build the nonuniformly scaled orb used for normal-transform checks.
/// @return Standalone scaled orb with semiaxes (10, 2.5, 7.5).
inline std::unique_ptr<vecgeom::VPlacedVolume> MakeScaledOrbTestSolid()
{
  auto *orb = MakeLeakedStandalonePlacedVolume("test-scaled-orb-source", new vecgeom::UnplacedOrb(5.));
  return MakeStandalonePlacedTestSolid("test-scaled-orb", new vecgeom::UnplacedScaledShape(orb, 2., 0.5, 1.5));
}

} // namespace test
} // namespace vecgeom

#endif // VECGEOM_TEST_VECGEOMTEST_TESTCASESCALEDSHAPE_HH
