//
// File:    test/core/TestLastExitedReentry.cpp
// Purpose: A ray that leaves a non-convex daughter re-enters it further on
//

//-- ensure asserts are compiled in
#undef NDEBUG

#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/HybridManager2.h"
#include "VecGeom/navigation/GlobalLocator.h"
#include "VecGeom/navigation/HybridNavigator2.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/navigation/NewSimpleNavigator.h"
#include "VecGeom/navigation/SimpleABBoxNavigator.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/UnplacedTube.h"

#include <cmath>
#include <iostream>

using namespace vecgeom;

namespace {

// A tube shell (rmin 2, rmax 3) along z in a box. A ray along x through the axis crosses the
// shell wall at x in [-3,-2], the hole, and the opposite wall at x in [2,3].
LogicalVolume *gMother      = nullptr;
VPlacedVolume const *gWorld = nullptr;
VPlacedVolume const *gShell = nullptr;

void BuildGeometry()
{
  auto world = new LogicalVolume("world", new UnplacedBox(20., 20., 20.));
  gMother    = new LogicalVolume("mother", new UnplacedBox(10., 10., 10.));
  auto shell = new LogicalVolume("shell", GeoManager::MakeInstance<UnplacedTube>(2., 3., 5., 0., 2. * M_PI));
  gMother->PlaceDaughter("shell", shell, &Transformation3D::kIdentity);
  world->PlaceDaughter("mother", gMother, &Transformation3D::kIdentity);

  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  gWorld = gm.GetWorld();
  gShell = (*gWorld->GetDaughters()[0]->GetLogicalVolume()->GetDaughtersp())[0];
}

// Steps the ray with the navigator of each volume and checks where every step ends.
void CheckReentry(VNavigator const *nav)
{
  gMother->SetNavigator(nav);
  const Vector3D<Precision> dir(1., 0., 0.);
  Vector3D<Precision> p(-8., 0., 0.);
  NavigationState cur, next;
  GlobalLocator::LocateGlobalPoint(gWorld, p, cur, true);

  // Expected: enter the shell at -3, leave it at -2, re-enter it at 2, leave it at 3.
  const double ends[]           = {-3., -2., 2., 3.};
  const bool inShellAfterStep[] = {true, false, true, false};
  for (int i = 0; i < 4; ++i) {
    auto const *lnav = cur.Top()->GetLogicalVolume()->GetNavigator();
    const auto step  = lnav->ComputeStepAndPropagatedState(p, dir, kInfLength, cur, next);
    p += step * dir;
    std::cout << nav->GetName() << ": step " << i << " ends at x = " << p.x() << " in " << next.Top()->GetLabel()
              << "\n";
    VECGEOM_ASSERT(std::abs(p.x() - ends[i]) < 1e-9);
    VECGEOM_ASSERT((next.Top() == gShell) == inShellAfterStep[i]);
    cur = next;
  }
}

} // namespace

int main()
{
  BuildGeometry();
  ABBoxManager<Precision>::Instance().InitABBoxesForCompleteGeometry();
  HybridManager2::Instance().InitStructure(gMother);
  CheckReentry(NewSimpleNavigator<>::Instance());
  CheckReentry(SimpleABBoxNavigator<>::Instance());
  CheckReentry(HybridNavigator<>::Instance());
  std::cout << "TestLastExitedReentry passed\n";
  return 0;
}
