//
// File:    test/core/TestRelocationExclusion.cpp
// Purpose: Relocation with an excluded volume applies the exclusion at the first level only
//

//-- ensure asserts are compiled in
#undef NDEBUG

#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/navigation/GlobalLocator.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/navigation/SimpleABBoxLevelLocator.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedAssembly.h"
#include "VecGeom/volumes/UnplacedBox.h"

#include <iostream>

using namespace vecgeom;

namespace {

// World with two copies of a mother that holds one daughter, so both copies share the
// daughter's VPlacedVolume, and an assembly of two touching boxes.
LogicalVolume *gLvols[4];
VPlacedVolume const *gWorldPlaced = nullptr;
VPlacedVolume const *gMother      = nullptr;
VPlacedVolume const *gDaughter    = nullptr;
VPlacedVolume const *gAssembly    = nullptr;
VPlacedVolume const *gBox1        = nullptr;
VPlacedVolume const *gBox2        = nullptr;

VPlacedVolume const *BuildGeometry()
{
  auto world    = new LogicalVolume("world", new UnplacedBox(20., 20., 20.));
  auto mother   = new LogicalVolume("mother", new UnplacedBox(4., 4., 4.));
  auto daughter = new LogicalVolume("daughter", new UnplacedBox(1., 1., 1.));
  mother->PlaceDaughter("d", daughter, &Transformation3D::kIdentity);
  world->PlaceDaughter("m1", mother, new Transformation3D(-5., 0., 0.));
  world->PlaceDaughter("m2", mother, new Transformation3D(5., 0., 0.));
  auto assembly = new UnplacedAssembly();
  auto alvol    = new LogicalVolume("assembly", assembly);
  auto box      = new LogicalVolume("box", new UnplacedBox(1., 1., 1.));
  assembly->AddVolume(box->Place("b1", new Transformation3D(-1., 0., 0.)));
  assembly->AddVolume(box->Place("b2", new Transformation3D(1., 0., 0.)));
  world->PlaceDaughter("a", alvol, new Transformation3D(0., 10., 0.));
  gLvols[0] = world;
  gLvols[1] = mother;
  gLvols[2] = daughter;
  gLvols[3] = box;

  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  gWorldPlaced = gm.GetWorld();
  gMother      = gWorldPlaced->GetDaughters()[0];
  gDaughter    = (*gMother->GetLogicalVolume()->GetDaughtersp())[0];
  gAssembly    = gWorldPlaced->GetDaughters()[2];
  gBox1        = gAssembly->GetDaughters()[0];
  gBox2        = gAssembly->GetDaughters()[1];
  return gWorldPlaced;
}

// Leaving the daughter of copy m1 and arriving in copy m2 must end in the daughter of m2.
void CheckEntersSiblingCopy(char const *what)
{
  NavigationState state;
  auto located = GlobalLocator::LocateGlobalPointExclVolume(gWorldPlaced, gDaughter, Vector3D<Precision>(5., 0.5, 0.),
                                                            state, true);
  std::cout << what << ": sibling copy located " << (located ? located->GetLabel().c_str() : "nothing") << " at depth "
            << int(state.GetLevel()) << "\n";
  VECGEOM_ASSERT(located == gDaughter);
  VECGEOM_ASSERT(state.GetLevel() == 2);
}

// The excluded volume is not a daughter of the start volume, so it is not applied below the first level.
void CheckNotAppliedBelowFirstLevel(char const *what)
{
  NavigationState state;
  auto located = GlobalLocator::LocateGlobalPointExclVolume(gWorldPlaced, gDaughter, Vector3D<Precision>(-5., 0.5, 0.),
                                                            state, true);
  std::cout << what << ": below first level located " << (located ? located->GetLabel().c_str() : "nothing")
            << " at depth " << int(state.GetLevel()) << "\n";
  VECGEOM_ASSERT(located == gDaughter);
  VECGEOM_ASSERT(state.GetLevel() == 2);
}

// The excluded volume is a daughter of the start volume, so a point inside it stays in the mother.
void CheckExcludedAtFirstLevel(char const *what)
{
  NavigationState state;
  state.Push(gWorldPlaced);
  auto located =
      GlobalLocator::LocateGlobalPointExclVolume(gMother, gDaughter, Vector3D<Precision>(0.5, 0., 0.), state, false);
  std::cout << what << ": first level located " << (located ? located->GetLabel().c_str() : "nothing") << " at depth "
            << int(state.GetLevel()) << "\n";
  VECGEOM_ASSERT(located == gMother);
  VECGEOM_ASSERT(state.GetLevel() == 1);
  VECGEOM_ASSERT(state.Top() == gMother);

  // Without an exclusion the same point is in the daughter.
  NavigationState free;
  free.Push(gWorldPlaced);
  located = GlobalLocator::LocateGlobalPointExclVolume(gMother, nullptr, Vector3D<Precision>(0.5, 0., 0.), free, false);
  VECGEOM_ASSERT(located == gDaughter);
  VECGEOM_ASSERT(free.GetLevel() == 2);
  VECGEOM_ASSERT(free.Top() == gDaughter);
}

// Leaving a box of an assembly through the face it shares with its sibling must end in the sibling.
void CheckAssemblySibling(char const *what)
{
  NavigationState state;
  state.Push(gWorldPlaced);
  state.Push(gAssembly);
  state.Push(gBox1);
  GlobalLocator::RelocatePointFromPathForceDifferent(Vector3D<Precision>(1., 0.3, 0.2), state);
  std::cout << what << ": assembly sibling located " << (state.Top() ? state.Top()->GetLabel().c_str() : "nothing")
            << " at depth " << int(state.GetLevel()) << "\n";
  VECGEOM_ASSERT(state.Top() == gBox2);
  VECGEOM_ASSERT(state.GetLevel() == 2);
}

void CheckAll(char const *what)
{
  CheckEntersSiblingCopy(what);
  CheckNotAppliedBelowFirstLevel(what);
  CheckExcludedAtFirstLevel(what);
  CheckAssemblySibling(what);
}

} // namespace

int main()
{
  BuildGeometry();

  CheckAll("default level locator");

  for (auto lvol : gLvols)
    lvol->SetLevelLocator(SimpleABBoxLevelLocator::GetInstance());
  CheckAll("SimpleABBoxLevelLocator");

  for (auto lvol : gLvols)
    lvol->SetLevelLocator(nullptr);
  CheckAll("fallback");

  std::cout << "TestRelocationExclusion passed\n";
  return 0;
}
