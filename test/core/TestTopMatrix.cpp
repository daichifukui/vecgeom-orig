//
// File:    test/core/TestTopMatrix.cpp
// Purpose: NavigationState::TopMatrix against a manual chain of placements, with and without cached transforms
//

//-- ensure asserts are compiled in
#undef NDEBUG

#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/base/Transformation3DMP.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/navigation/GlobalLocator.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

using namespace vecgeom;

namespace {

// A chain of five nested boxes whose placements have a translation and a rotation, a translation only,
// a rotation only, and an identity.
void BuildGeometry(int cacheDepth)
{
  auto w = new LogicalVolume("w", new UnplacedBox(100., 100., 100.));
  auto a = new LogicalVolume("a", new UnplacedBox(40., 40., 40.));
  auto b = new LogicalVolume("b", new UnplacedBox(18., 18., 18.));
  auto c = new LogicalVolume("c", new UnplacedBox(8., 8., 8.));
  auto d = new LogicalVolume("d", new UnplacedBox(3., 3., 3.));
  auto e = new LogicalVolume("e", new UnplacedBox(1., 1., 1.));
  d->PlaceDaughter("e", e, new Transformation3D(0.5, 0., 0., 10., 0., 0.));
  c->PlaceDaughter("d", d, new Transformation3D(0., 0., 0., 0., 20., 0.));
  b->PlaceDaughter("c", c, new Transformation3D(3., 1., -2.));
  a->PlaceDaughter("b", b, new Transformation3D(-10., 5., 0., 30., 0., 15.));
  w->PlaceDaughter("a", a, &Transformation3D::kIdentity);
  auto &gm = GeoManager::Instance();
  gm.SetWorld(w->Place());
  gm.SetTransformationCacheDepth(cacheDepth);
  gm.CloseGeometry();
}

// Returns the number of states found at the deepest level.
int Check(int cacheDepth)
{
  // Composed and sequential transforms round differently at the configured precision.
  constexpr Precision pointTolerance     = std::max(Precision(1e-9), 64 * std::numeric_limits<Precision>::epsilon());
  constexpr Precision directionTolerance = std::max(Precision(1e-12), 8 * std::numeric_limits<Precision>::epsilon());
  BuildGeometry(cacheDepth);
  auto &gm = GeoManager::Instance();

  std::mt19937_64 rng(7);
  std::uniform_real_distribution<double> u(-9., 9.), cosz(-1., 1.), phi(0., 2. * M_PI);
  // The placed volumes of the chain, world first.
  std::vector<VPlacedVolume const *> chain{gm.GetWorld()};
  while (chain.back()->GetDaughters().size() > 0)
    chain.push_back(chain.back()->GetDaughters()[0]);

  int nDeep = 0;
  for (int i = 0; i < 20000; ++i) {
    Vector3D<Precision> p(u(rng), u(rng), u(rng));
    if (i % 2) {
      // a point inside the deepest volume, brought up to the world frame
      p = Vector3D<Precision>(0.9 * cosz(rng), 0.9 * cosz(rng), 0.9 * cosz(rng));
      for (size_t level = chain.size() - 1; level >= 1; --level)
        p = chain[level]->GetTransformation()->InverseTransform(p);
    }
    NavigationState state;
    GlobalLocator::LocateGlobalPoint(gm.GetWorld(), p, state, true);
    if (state.GetLevel() == 5) ++nDeep;

    // The chain of placements, applied from the world down.
    double cz = cosz(rng), sz = std::sqrt(1. - cz * cz), ph = phi(rng);
    Vector3D<Precision> dir(sz * std::cos(ph), sz * std::sin(ph), cz);
    Vector3D<Precision> expectedPoint = p, expectedDir = dir;
    VECGEOM_ASSERT(state.Top() == chain[state.GetLevel()]);
    for (int level = 1; level <= state.GetLevel(); ++level) {
      auto t        = chain[level]->GetTransformation();
      expectedPoint = t->Transform(expectedPoint);
      expectedDir   = t->TransformDirection(expectedDir);
    }

    Transformation3D m;
    state.TopMatrix(m);
    VECGEOM_ASSERT((m.Transform(p) - expectedPoint).Mag() < pointTolerance);
    VECGEOM_ASSERT((m.TransformDirection(dir) - expectedDir).Mag() < directionTolerance);

    Transformation3DMP<float> mf;
    state.TopMatrix(mf);
    VECGEOM_ASSERT((Vector3D<double>(mf.Transform(Vector3D<float>(p))) - expectedPoint).Mag() < 1e-3);
  }
  std::cout << "cache depth " << cacheDepth << ": " << nDeep << " states at the deepest level\n";
  VECGEOM_ASSERT(nDeep > 0);
  return nDeep;
}

} // namespace

int main()
{
  // 0 caches every level, 1 to 4 leave the deeper levels to be composed from their parents.
  for (int depth : {0, 1, 2, 4}) {
    Check(depth);
    GeoManager::Instance().Clear();
  }
  std::cout << "TestTopMatrix passed\n";
  return 0;
}
