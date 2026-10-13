#ifndef VECGEOM_TEST_ELLIPTICALSURFACEBANDTEST_H_
#define VECGEOM_TEST_ELLIPTICALSURFACEBANDTEST_H_

#include "VecGeom/base/Assert.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include <cmath>
#include <iostream>

namespace vecgeom {
namespace test {

// Physical normal offsets, away from cut edges. The shallow rays still cross
// these convex surfaces; exact tangents from exterior offsets need not do so.
template <class Solid>
void CheckEllipticalSurfaceBand(Solid const &solid, Vector3D<Precision> const &surface, Vector3D<Precision> const &n)
{
  using Vec   = Vector3D<Precision>;
  Vec tangent = n.Cross(Vec(0., 0., 1.));
  if (tangent.Mag2() < .01) tangent = n.Cross(Vec(1., 0., 0.));
  tangent.Normalize();
  for (Precision offset : {-1.25, -.9, -.75, -.25, 0., .25, .75, .9, 1.25}) {
    const Vec p         = surface + offset * kTolerance * n;
    const bool inBand   = std::abs(offset) < 1.;
    const auto expected = inBand ? kSurface : (offset < 0. ? kInside : kOutside);
    if (solid.Inside(p) != expected)
      std::cerr << "Band classification at " << p << " normal " << n << " offset/kTol " << offset << '\n';
    VECGEOM_ASSERT(solid.Inside(p) == expected);
    VECGEOM_ASSERT(solid.Contains(p) == (expected != kOutside));
    if (!inBand) {
      VECGEOM_ASSERT(offset > 0. ? solid.SafetyToIn(p) > 0. : solid.SafetyToOut(p) > 0.);
      continue;
    }
    Vec normal;
    VECGEOM_ASSERT(solid.Normal(p, normal));
    VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-6 && normal.Dot(n) > 1. - 1.e-6);
    VECGEOM_ASSERT(std::abs(solid.SafetyToIn(p)) < kTolerance);
    VECGEOM_ASSERT(std::abs(solid.SafetyToOut(p)) < kTolerance);
    for (Precision tilt : {1., .1, .01}) {
      for (Precision sign : {-1., 1.}) {
        const Vec outward     = (tilt * n + sign * std::sqrt(1. - tilt * tilt) * tangent).Unit();
        const Precision entry = solid.DistanceToIn(p, -outward);
        VECGEOM_ASSERT(std::isfinite(entry) && std::abs(entry * tilt) < kTolerance);
        VECGEOM_ASSERT(solid.DistanceToIn(p, outward) > kTolerance);
        const Precision inwardExit = solid.DistanceToOut(p, -outward);
        VECGEOM_ASSERT(inwardExit > kTolerance && inwardExit < kInfLength);
        const Precision exit = solid.DistanceToOut(p, outward);
        VECGEOM_ASSERT(exit >= 0. && exit * tilt < kTolerance);
        normal = Vec(0.);
        SurfaceHitView<Precision> hit{&normal};
        VECGEOM_ASSERT(solid.DistanceToOut(p, outward, kInfLength, &hit) == exit);
        VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-6 && normal.Dot(outward) >= 0.);
      }
    }
  }
}

} // namespace test
} // namespace vecgeom
#endif
