#ifndef VECGEOM_TEST_SURFACEBANDTEST_H_
#define VECGEOM_TEST_SURFACEBANDTEST_H_

#include "VecGeom/base/Assert.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include <cmath>
#include <iostream>

namespace vecgeom {
namespace test {

// Sweep a finite face away from edges. Compare shallow crossings by their
// perpendicular displacement; the tolerance does not bound the ray parameter.
template <class Solid>
void CheckSurfaceBand(Solid const &solid, Vector3D<Precision> const &face, Vector3D<Precision> const &n)
{
  using Vec   = Vector3D<Precision>;
  Vec tangent = n.Cross(Vec(0., 0., 1.));
  if (tangent.Mag2() < .01) tangent = n.Cross(Vec(1., 0., 0.));
  tangent.Normalize();
  for (Precision offset : {-1.25, -.9, -.75, -.25, 0., .25, .75, .9, 1.25}) {
    const Vec p         = face + offset * kTolerance * n;
    const bool inBand   = std::abs(offset) < 1.;
    const auto expected = inBand ? kSurface : (offset < 0. ? kInside : kOutside);
    if (solid.Inside(p) != expected)
      std::cerr << "Band classification at " << p << " normal " << n << " offset/kTol " << offset << '\n';
    VECGEOM_ASSERT(solid.Inside(p) == expected);
    if (!inBand) continue;
    Vec normal;
    VECGEOM_ASSERT(solid.Normal(p, normal));
    VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-6 && normal.Dot(n) > 1. - 1.e-6);
    VECGEOM_ASSERT(std::abs(solid.SafetyToIn(p)) < kTolerance);
    VECGEOM_ASSERT(std::abs(solid.SafetyToOut(p)) < kTolerance);
    for (Precision tilt : {1., .1, 1.e-4}) {
      for (Precision sign : {-1., 1.}) {
        const Vec outward     = (tilt * n + sign * std::sqrt(1. - tilt * tilt) * tangent).Unit();
        const Precision entry = solid.DistanceToIn(p, -outward);
        if (!(std::isfinite(entry) && std::abs(entry * tilt) < kTolerance))
          std::cerr << "Band entry at " << p << " normal " << n << " offset/kTol " << offset << " tilt " << tilt
                    << " distance " << entry << '\n';
        VECGEOM_ASSERT(std::isfinite(entry) && std::abs(entry * tilt) < kTolerance);
        // Concave solids can re-enter later through another face.
        VECGEOM_ASSERT(solid.DistanceToIn(p, outward) > kTolerance);
        const Precision inwardExit = solid.DistanceToOut(p, -outward);
        VECGEOM_ASSERT(inwardExit > kTolerance && inwardExit < kInfLength);
        const Precision exit = solid.DistanceToOut(p, outward);
        if (!(exit >= 0. && exit * tilt < kTolerance))
          std::cerr << "Band exit at " << p << " direction " << outward << " distance " << exit << '\n';
        VECGEOM_ASSERT(exit >= 0. && exit * tilt < kTolerance);
        normal = Vec(0., 0., 0.);
        SurfaceHitView<Precision> hit{&normal};
        // The hit-recording instantiation may round differently (FMA contraction).
        VECGEOM_ASSERT(std::abs(solid.DistanceToOut(p, outward, kInfLength, &hit) - exit) * tilt < 0.01 * kTolerance);
        VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-6 && normal.Dot(n) > 1. - 1.e-6);
      }
    }
  }
}

} // namespace test
} // namespace vecgeom
#endif
