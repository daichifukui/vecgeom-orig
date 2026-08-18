#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/navigation/BVHNavigator.h"
#include "VecGeom/navigation/LoopNavigator.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"

#include <cstdlib>
#include <iostream>

using namespace vecgeom;

namespace {

template <typename Navigator>
void CheckTranslatedTouchingDescendant(VPlacedVolume const *world, VPlacedVolume const *inner)
{
  const Vector3D<Precision> point{0., 0., 0.};
  const Vector3D<Precision> direction{1., 0., 0.};

  NavigationState input;
  input.Push(world);

  NavigationState expected;
  const Precision nextStep = Navigator::ComputeStepAndNextVolume(point, direction, kInfLength, input, expected);
  Navigator::RelocateToNextVolume(point + nextStep * direction, direction, expected);

  NavigationState propagated;
  const Precision propagatedStep =
      Navigator::ComputeStepAndPropagatedState(point, direction, kInfLength, input, propagated);

  VECGEOM_ASSERT(Abs(nextStep - Precision(3.)) < Precision(1.e-12));
  VECGEOM_ASSERT(Abs(propagatedStep - nextStep) < Precision(1.e-12));
  VECGEOM_ASSERT(expected.Top() && expected.Top()->id() == inner->id());
  VECGEOM_ASSERT(propagated.HasSamePathAsOther(expected));
}

} // namespace

int main()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox{20., 20., 20.};
  UnplacedBox outerBox{2., 2., 2.};
  UnplacedBox innerBox{1., 1., 1.};
  LogicalVolume worldLogical{"world", &worldBox};
  LogicalVolume outerLogical{"outer", &outerBox};
  LogicalVolume innerLogical{"inner", &innerBox};
  Transformation3D outerTransform{5., 0., 0.};
  Transformation3D innerTransform{-1., 0., 0.};

  auto const *inner = outerLogical.PlaceDaughter("inner", &innerLogical, &innerTransform);
  worldLogical.PlaceDaughter("outer", &outerLogical, &outerTransform);
  GeoManager::Instance().SetWorld(worldLogical.Place());
  GeoManager::Instance().CloseGeometry();
  BVHManager::Init();

  auto const *world = GeoManager::Instance().GetWorld();
  CheckTranslatedTouchingDescendant<BVHNavigator>(world, inner);
  CheckTranslatedTouchingDescendant<LoopNavigator>(world, inner);

  std::cout << "Propagated-state navigation tests passed\n";
  GeoManager::Instance().Clear();
  return EXIT_SUCCESS;
}
