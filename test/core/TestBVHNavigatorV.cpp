//
// File:    test/core/TestBVHNavigatorV.cpp
// Purpose: BVHNavigatorV and BVHLevelLocator against the brute-force and bounding-box navigators and locators
//

//-- ensure asserts are compiled in
#undef NDEBUG

#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/navigation/BVHLevelLocator.h"
#include "VecGeom/navigation/BVHSafetyEstimator.h"
#include "VecGeom/navigation/BVHNavigatorV.h"
#include "VecGeom/navigation/GlobalLocator.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/navigation/NewSimpleNavigator.h"
#include "VecGeom/navigation/SimpleABBoxNavigator.h"
#include "VecGeom/navigation/SimpleLevelLocator.h"
#include "VecGeom/navigation/SimpleSafetyEstimator.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/UnplacedTube.h"

#include <cmath>
#include <iostream>
#include <random>
#include <vector>

using namespace vecgeom;

namespace {

// Two copies of a layer holding a grid of cells, each cell holding a rotated pad.
// No two faces touch, so both navigators must agree exactly.
std::vector<LogicalVolume *> gLvols;

VPlacedVolume const *BuildGeometry()
{
  auto world = new LogicalVolume("world", new UnplacedBox(50., 50., 50.));
  auto layer = new LogicalVolume("layer", new UnplacedBox(20., 20., 2.));
  auto cell  = new LogicalVolume("cell", new UnplacedBox(3., 3., 1.));
  auto pad   = new LogicalVolume("pad", new UnplacedBox(1., 1., 0.5));
  cell->PlaceDaughter("pad", pad, new Transformation3D(0.5, 0., 0., 0., 0., 30.));
  for (int ix = -1; ix <= 1; ++ix)
    for (int iy = -1; iy <= 1; ++iy)
      layer->PlaceDaughter("cell", cell, new Transformation3D(7. * ix, 7. * iy, 0.));
  world->PlaceDaughter("layer", layer, new Transformation3D(0., 0., -10.));
  world->PlaceDaughter("layer", layer, new Transformation3D(0., 0., 10., 0., 0., 45.));
  gLvols = {world, layer, cell, pad};

  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  BVHManager::Init();
  return gm.GetWorld();
}

void UseNavigators(VNavigator const *nav, VLevelLocator const *loc, VSafetyEstimator const *safety)
{
  for (auto lvol : gLvols) {
    lvol->SetNavigator(nav);
    lvol->SetLevelLocator(loc);
    lvol->SetSafetyEstimator(safety);
  }
}

struct Answer {
  int located;
  Precision step;
  int next;
};

// Locates each point and steps along its direction from there.
std::vector<Answer> Walk(VPlacedVolume const *world, std::vector<Vector3D<Precision>> const &points,
                         std::vector<Vector3D<Precision>> const &dirs)
{
  std::vector<Answer> answers;
  for (size_t i = 0; i < points.size(); ++i) {
    NavigationState in, out;
    GlobalLocator::LocateGlobalPoint(world, points[i], in, true);
    auto nav  = in.Top()->GetLogicalVolume()->GetNavigator();
    auto step = nav->ComputeStepAndPropagatedState(points[i], dirs[i], kInfLength, in, out);
    answers.push_back({int(in.Top()->id()), step, out.Top() ? int(out.Top()->id()) : -1});
  }
  return answers;
}

// The Geant4-facing overload keeps a blocked daughter the ray reaches at a positive distance.
void CheckBlockedOverload(VNavigator const *nav)
{
  auto cellvol = gLvols[2];
  auto pad     = (*cellvol->GetDaughtersp())[0];
  Vector3D<Precision> localpoint(-2.5, 0., 0.), localdir(1., 0., 0.);
  for (VPlacedVolume const *blocked : {(VPlacedVolume const *)nullptr, pad}) {
    Precision step                    = kInfLength;
    VPlacedVolume const *hitcandidate = nullptr;
    nav->CheckDaughterIntersections(cellvol, localpoint, localdir, blocked, step, hitcandidate);
    VECGEOM_ASSERT(hitcandidate == pad);
    VECGEOM_ASSERT(step > 0. && step < 3.);
  }
}

// Mother with daughters A and B sharing the face x = 2, a rotated C and a distant D, all copies of one box.
VPlacedVolume const *gMother = nullptr;
std::vector<VPlacedVolume const *> gDaughters;

void BuildTouchingGeometry()
{
  auto world  = new LogicalVolume("world", new UnplacedBox(50., 50., 50.));
  auto mother = new LogicalVolume("mother", new UnplacedBox(20., 20., 20.));
  auto box    = new LogicalVolume("box", new UnplacedBox(2., 2., 2.));
  mother->PlaceDaughter("A", box, new Transformation3D(0., 0., 0.));
  mother->PlaceDaughter("B", box, new Transformation3D(4., 0., 0.));
  mother->PlaceDaughter("C", box, new Transformation3D(0., 6., 0., 0., 0., 20.));
  mother->PlaceDaughter("D", box, new Transformation3D(-8., -8., 5.));
  world->PlaceDaughter("m", mother, new Transformation3D(1.23, -0.7, 0.31));
  gLvols = {world, mother, box};

  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  BVHManager::Init();
  gMother = gm.GetWorld()->GetDaughters()[0];
  gDaughters.clear();
  for (auto d : *gMother->GetLogicalVolume()->GetDaughtersp())
    gDaughters.push_back(d);
}

struct Hit {
  VPlacedVolume const *volume = nullptr;
  Precision step              = kInfLength;
};

Hit Query(VNavigator const *nav, Vector3D<Precision> const &point, Vector3D<Precision> const &dir,
          VPlacedVolume const *blocked)
{
  Hit hit;
  nav->CheckDaughterIntersections(gMother->GetLogicalVolume(), point, dir, blocked, hit.step, hit.volume);
  return hit;
}

// At a non-positive distance the ray must not enter the blocked daughter, nor one it is leaving.
void CheckNonPositiveDistance(VNavigator const *nav)
{
  auto A = gDaughters[0], B = gDaughters[1];
  const Vector3D<Precision> onSharedFace(2., 0., 0.), onOuterFace(-2., 0., 0.), plusX(1., 0., 0.), minusX(-1., 0., 0.);

  // on the shared face going +x: leaving A, entering B
  auto hit = Query(nav, onSharedFace, plusX, nullptr);
  VECGEOM_ASSERT(hit.volume == B && hit.step == 0.);
  hit = Query(nav, onSharedFace, plusX, A);
  VECGEOM_ASSERT(hit.volume == B && hit.step == 0.);
  hit = Query(nav, onSharedFace, plusX, B);
  VECGEOM_ASSERT(hit.volume == nullptr);

  // on the shared face going -x: leaving B, entering A
  hit = Query(nav, onSharedFace, minusX, nullptr);
  VECGEOM_ASSERT(hit.volume == A && hit.step == 0.);
  hit = Query(nav, onSharedFace, minusX, A);
  VECGEOM_ASSERT(hit.volume == nullptr);

  // on the outer face of A going out: leaving A, even though nothing is blocked
  hit = Query(nav, onOuterFace, minusX, nullptr);
  VECGEOM_ASSERT(hit.volume == nullptr);
  // and going in: entering A
  hit = Query(nav, onOuterFace, plusX, nullptr);
  VECGEOM_ASSERT(hit.volume == A && hit.step == 0.);
  // with A blocked the ray goes through A and reaches B
  hit = Query(nav, onOuterFace, plusX, A);
  VECGEOM_ASSERT(hit.volume == B && std::abs(hit.step - 4.) < 1e-12);

  // just inside A, DistanceToIn is negative: a ray going out of A must not hit A, a ray going in does
  hit = Query(nav, Vector3D<Precision>(2. - 1e-6, 0., 0.), plusX, nullptr);
  VECGEOM_ASSERT(hit.volume == B && hit.step < 1e-5);
  hit = Query(nav, Vector3D<Precision>(-2. + 1e-6, 0., 0.), minusX, nullptr);
  VECGEOM_ASSERT(hit.volume == nullptr);
  hit = Query(nav, Vector3D<Precision>(-2. + 1e-6, 0., 0.), plusX, nullptr);
  VECGEOM_ASSERT(hit.volume == A && hit.step == 0.);

  // a blocked daughter reached at a positive distance is still hit
  hit = Query(nav, Vector3D<Precision>(-5., 0., 0.), plusX, A);
  VECGEOM_ASSERT(hit.volume == A && std::abs(hit.step - 3.) < 1e-12);
}

// Points on and within 1e-12 of the faces of the daughters, with random directions.
void CheckSurfacePoints()
{
  auto reference = SimpleABBoxNavigator<>::Instance();
  auto bvh       = BVHNavigatorV<>::Instance();
  auto simple    = SimpleLevelLocator::GetInstance();
  auto bvhLoc    = BVHLevelLocator::GetInstance();
  auto mother    = gMother->GetLogicalVolume();

  std::mt19937_64 rng(11);
  std::uniform_real_distribution<Precision> u(-1., 1.), phi(0., 2. * M_PI);
  long nNavigator = 0, nLocator = 0;
  for (int i = 0; i < 100000; ++i) {
    auto daughter             = gDaughters[rng() % gDaughters.size()];
    const int axis            = rng() % 3;
    const Precision side      = (rng() & 1) ? 1. : -1.;
    const Precision offsets[] = {0., 1e-12, -1e-12, -1e-6};
    Vector3D<Precision> local(1.9 * u(rng), 1.9 * u(rng), 1.9 * u(rng));
    local[axis]  = side * (2. + offsets[i % 4]);
    auto point   = daughter->GetTransformation()->InverseTransform(local);
    Precision cz = u(rng), sz = std::sqrt(1. - cz * cz), ph = phi(rng);
    Vector3D<Precision> dir(sz * std::cos(ph), sz * std::sin(ph), cz);

    // The navigators must agree on the daughter and the step, for every blocked volume.
    {
      for (int b = -1; b < int(gDaughters.size()); ++b) {
        auto blocked  = b < 0 ? nullptr : gDaughters[b];
        auto expected = Query(reference, point, dir, blocked);
        auto actual   = Query(bvh, point, dir, blocked);
        VECGEOM_ASSERT(actual.volume == expected.volume);
        VECGEOM_ASSERT(std::abs(actual.step - std::max(expected.step, Precision(0.))) <= 1e-9 ||
                       (IsInf(actual.step) && IsInf(expected.step)));
        ++nNavigator;
      }
    }

    // The locators must agree on whether a daughter is found. Which one is found may differ on the shared
    // face, where two daughters qualify.
    const bool onSharedFace =
        std::abs(point[0] - 2.) < 1e-9 && std::abs(point[1]) < 2. + 1e-9 && std::abs(point[2]) < 2. + 1e-9;
    for (int e = -1; e < int(gDaughters.size()); ++e) {
      auto excluded           = e < 0 ? nullptr : gDaughters[e];
      VPlacedVolume const *p1 = nullptr, *p2 = nullptr;
      Vector3D<Precision> l1, l2;
      const bool f1 = simple->LevelLocateExclVol(mother, excluded, point, p1, l1);
      const bool f2 = bvhLoc->LevelLocateExclVol(mother, excluded, point, p2, l2);
      VECGEOM_ASSERT(f1 == f2);
      VECGEOM_ASSERT(!f2 || p2 != excluded);
      if (!onSharedFace) VECGEOM_ASSERT(p1 == p2);

      const bool g1 = simple->LevelLocateExclVol(mother, excluded, point, dir, p1, l1);
      const bool g2 = bvhLoc->LevelLocateExclVol(mother, excluded, point, dir, p2, l2);
      VECGEOM_ASSERT(g1 == g2);
      VECGEOM_ASSERT(!g2 || p2 != excluded);
      if (!onSharedFace) VECGEOM_ASSERT(p1 == p2);
      ++nLocator;
    }
  }
  std::cout << nNavigator << " surface-point queries and " << nLocator << " relocations agree\n";
}

} // namespace

// A tube shell crossed by a ray through its axis: after leaving the first wall, the ray must
// re-enter the shell at the second wall, although the shell is the volume last exited.
void CheckReentry()
{
  GeoManager::Instance().Clear();
  auto world  = new LogicalVolume("world", new UnplacedBox(20., 20., 20.));
  auto mother = new LogicalVolume("mother", new UnplacedBox(10., 10., 10.));
  auto shell  = new LogicalVolume("shell", GeoManager::MakeInstance<UnplacedTube>(2., 3., 5., 0., 2. * M_PI));
  mother->PlaceDaughter("shell", shell, &Transformation3D::kIdentity);
  world->PlaceDaughter("mother", mother, &Transformation3D::kIdentity);
  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  BVHManager::Init();
  mother->SetNavigator(BVHNavigatorV<>::Instance());

  const Vector3D<Precision> dir(1., 0., 0.);
  Vector3D<Precision> p(-8., 0., 0.);
  NavigationState cur, next;
  GlobalLocator::LocateGlobalPoint(gm.GetWorld(), p, cur, true);
  const double ends[]  = {-3., -2., 2., 3.};
  const bool inShell[] = {true, false, true, false};
  for (int i = 0; i < 4; ++i) {
    const auto step =
        cur.Top()->GetLogicalVolume()->GetNavigator()->ComputeStepAndPropagatedState(p, dir, kInfLength, cur, next);
    p += step * dir;
    VECGEOM_ASSERT(std::abs(p.x() - ends[i]) < 1e-9);
    VECGEOM_ASSERT((next.Top()->GetLogicalVolume() == shell) == inShell[i]);
    cur = next;
  }
  std::cout << "the shell is re-entered after it was exited\n";
}

// A slender rotated box whose bounding box is split: a blocked daughter refused at the start must not be
// accepted again through a later box.
void CheckSplitBoxes()
{
  GeoManager::Instance().Clear();
  auto world = new LogicalVolume("world", new UnplacedBox(300., 300., 300.));
  auto rod   = new LogicalVolume("rod", new UnplacedBox(120., 0.25, 0.25));
  world->PlaceDaughter("rod", rod, new Transformation3D(0., 0., 0., 0., 0., 45.));
  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kNavigation);
  BVHManager::Init();
  auto wl = gm.GetWorld()->GetLogicalVolume();
  VECGEOM_ASSERT(BVHManager::GetBVH(wl->id())->HasDaughterMap());

  auto nav      = BVHNavigatorV<>::Instance();
  auto daughter = (*wl->GetDaughtersp())[0];
  auto tf       = daughter->GetTransformation();
  auto query    = [&](Precision x, VPlacedVolume const *blocked) {
    Hit hit;
    nav->CheckDaughterIntersections(wl, tf->InverseTransform(Vector3D<Precision>(x, 0., 0.)),
                                    tf->InverseTransformDirection(Vector3D<Precision>(1., 0., 0.)), blocked, hit.step,
                                    hit.volume);
    return hit;
  };
  VECGEOM_ASSERT(query(-120., daughter).volume == nullptr);
  VECGEOM_ASSERT(query(-120. + 1e-6, daughter).volume == nullptr);
  auto hit = query(-121., daughter);
  VECGEOM_ASSERT(hit.volume == daughter && std::abs(hit.step - 1.) < 1e-9);
  hit = query(-120., nullptr);
  VECGEOM_ASSERT(hit.volume == daughter && hit.step == 0.);
  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  std::cout << "a blocked daughter is not re-entered through a split box\n";
}

// A tilted tube shell whose bounding box is split: a later box can start in the hole, where the far wall
// is at a positive distance. The blocked query must still agree with SimpleABBoxNavigator.
void CheckHollowSplitBoxes()
{
  GeoManager::Instance().Clear();
  auto world = new LogicalVolume("world", new UnplacedBox(300., 300., 300.));
  auto shell = new LogicalVolume("shell", GeoManager::MakeInstance<UnplacedTube>(2., 3., 120., 0., 2. * M_PI));
  world->PlaceDaughter("shell", shell, new Transformation3D(0., 0., 0., 0., 45., 0.));
  auto &gm = GeoManager::Instance();
  gm.SetWorld(world->Place());
  gm.CloseGeometry();
  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kNavigation);
  BVHManager::Init();
  auto wl = gm.GetWorld()->GetLogicalVolume();
  VECGEOM_ASSERT(BVHManager::GetBVH(wl->id())->HasDaughterMap());

  auto daughter = (*wl->GetDaughtersp())[0];
  auto tf       = daughter->GetTransformation();
  auto dir      = tf->InverseTransformDirection(Vector3D<Precision>(0.03, 0., 1.).Unit());
  auto query    = [&](VNavigator const *nav, Precision x, VPlacedVolume const *blocked) {
    Hit hit;
    nav->CheckDaughterIntersections(wl, tf->InverseTransform(Vector3D<Precision>(x, 0., -100.)), dir, blocked, hit.step,
                                    hit.volume);
    return hit;
  };
  // From the outer surface and just inside the wall, and a genuine re-entry from the inner surface across the hole.
  for (Precision x : {-3., -3. + 1e-6, -2.}) {
    auto ref = query(SimpleABBoxNavigator<>::Instance(), x, daughter);
    auto hit = query(BVHNavigatorV<>::Instance(), x, daughter);
    VECGEOM_ASSERT(hit.volume == ref.volume && std::abs(hit.step - ref.step) < 1e-9);
  }
  VECGEOM_ASSERT(query(BVHNavigatorV<>::Instance(), -3., daughter).volume == nullptr);
  VECGEOM_ASSERT(query(BVHNavigatorV<>::Instance(), -2., daughter).volume == daughter);
  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  std::cout << "a blocked tube shell is not re-entered through a split box starting in its hole\n";
}

int main()
{
  auto world = BuildGeometry();

  std::mt19937_64 rng(42);
  std::uniform_real_distribution<Precision> pos(-25., 25.), cosz(-1., 1.), phi(0., 2. * M_PI);
  std::vector<Vector3D<Precision>> points, dirs;
  for (int i = 0; i < 20000; ++i) {
    // Half of the points inside a layer, so that most walks start deep in the hierarchy.
    Precision z = (i % 2) ? pos(rng) : ((i % 4) ? -10. : 10.) + 0.08 * pos(rng);
    points.emplace_back(pos(rng), pos(rng), z);
    Precision cz = cosz(rng), sz = std::sqrt(1. - cz * cz), ph = phi(rng);
    dirs.emplace_back(sz * std::cos(ph), sz * std::sin(ph), cz);
  }

  UseNavigators(NewSimpleNavigator<>::Instance(), SimpleLevelLocator::GetInstance(), SimpleSafetyEstimator::Instance());
  auto reference = Walk(world, points, dirs);

  UseNavigators(BVHNavigatorV<>::Instance(), BVHLevelLocator::GetInstance(), BVHSafetyEstimator::Instance());
  auto bvh = Walk(world, points, dirs);

  int nDeep = 0;
  for (size_t i = 0; i < points.size(); ++i) {
    VECGEOM_ASSERT(bvh[i].located == reference[i].located);
    VECGEOM_ASSERT(std::abs(bvh[i].step - reference[i].step) <= 1e-9 * (1. + reference[i].step));
    VECGEOM_ASSERT(bvh[i].next == reference[i].next);
    if (reference[i].located != int(world->id())) ++nDeep;
  }
  std::cout << points.size() << " walks agree, " << nDeep << " of them starting below the world\n";

  CheckBlockedOverload(BVHNavigatorV<>::Instance());

  GeoManager::Instance().Clear();
  BuildTouchingGeometry();
  UseNavigators(BVHNavigatorV<>::Instance(), BVHLevelLocator::GetInstance(), BVHSafetyEstimator::Instance());
  CheckNonPositiveDistance(BVHNavigatorV<>::Instance());
  CheckSurfacePoints();
  CheckReentry();
  CheckSplitBoxes();
  CheckHollowSplitBoxes();

  std::cout << "TestBVHNavigatorV passed\n";
  return 0;
}
