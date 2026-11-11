// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// Unit test for Paralleliped.
/// @file test/unit_tests/TestParaboloid.cpp
/// @author Raman Sehgal

#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/Paraboloid.h"
#include "ApproxEqual.h"

#include <cmath>
#include <iomanip>

#define PI 3.14159265358979323846

// Normal offsets have a known physical distance independent of the kernel band.
template <class Paraboloid_t>
void TestParaboloidToleranceBand()
{
  using Precision = vecgeom::Precision;
  using vecgeom::kInfLength;
  using V             = vecgeom::Vector3D<Precision>;
  namespace EInside   = vecgeom::EInside;
  const Precision tol = vecgeom::kTolerance;
  for (Precision scale : {.1, 1., 100.}) {
    for (int shape = 0; shape < 4; ++shape) {
      Paraboloid_t solid("band",
                         (shape == 0   ? 6.
                          : shape == 1 ? .5
                          : shape == 2 ? 8.
                                       : 0.) *
                             scale,
                         (shape == 1   ? 20.
                          : shape == 2 ? 9.
                                       : 10.) *
                             scale,
                         (shape == 1   ? 12.
                          : shape == 2 ? 30.
                                       : 10.) *
                             scale);
      const auto &data = solid.GetUnplacedVolume()->GetStruct();
      auto wall        = [&](V const &p) {
        const long double r2 = (long double)p.x() * p.x() + (long double)p.y() * p.y();
        return (r2 - (long double)data.fK1 * p.z() - data.fK2) / std::sqrt(4.L * r2 + (long double)data.fK1 * data.fK1);
      };
      // A cap-rim entry must survive rounding of both candidate surfaces.
      {
        for (Precision angle : {0., .7, 1.9}) {
          const V q(data.fRlo * std::cos(angle), data.fRlo * std::sin(angle), -data.fDz);
          for (Precision tilt : {.2, 1.}) {
            const V v = V(-std::sin(angle), std::cos(angle), tilt).Unit();
            for (Precision approach : {10., 1000., 10000.}) {
              const V p                = q - approach * scale * v;
              const Precision distance = solid.DistanceToIn(p, v);
              VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
              VECGEOM_ASSERT(solid.Inside(p + distance * v) == EInside::kSurface);
            }
          }
        }
      }
      for (int face = 0; face < 4; ++face) {
        if (face == 1) continue;
        for (Precision fraction : {-.9, -.2, .2, .9}) {
          V q, n;
          if (face < 2) {
            const Precision z = fraction * data.fDz;
            q                 = V(std::sqrt(data.fK1 * z + data.fK2), 0., z);
            n                 = V(q.x(), 0., -.5 * data.fK1).Unit();
          } else {
            q = V((face == 2 ? data.fRlo : data.fRhi) * .5, 0., face == 2 ? -data.fDz : data.fDz);
            n = V(0., 0., face == 2 ? -1. : 1.);
          }
          for (Precision far : {1000., 10000.}) {
            const V v = (V(0., 1., 0.) - n).Unit();
            const V p = q - far * scale * v;
            if (solid.Inside(p) == EInside::kInside) continue;
            const Precision distance = solid.DistanceToIn(p, v);
            VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
            const V hit = p + distance * v;
            VECGEOM_ASSERT(solid.Inside(hit) == EInside::kSurface);
          }
          for (Precision offset : {-32., -2., -1.25, -.75, -.25, 0., .25, .75, 1.25, 2., 32.}) {
            const V p                       = q + offset * tol * n;
            const long double startResidual = std::max(std::abs((long double)p.z()) - data.fDz, wall(p));
            const auto expected             = startResidual > tol    ? EInside::kOutside
                                              : startResidual < -tol ? EInside::kInside
                                                                     : EInside::kSurface;
            VECGEOM_ASSERT(solid.Inside(p) == expected);
            for (V tangent : {V(0., 1., 0.), n.Cross(V(0., 1., 0.))}) {
              for (Precision tilt : {-1., -1.e-8, 0., 1.e-8, 1.}) {
                const V v = (tangent + tilt * n).Unit();
                for (bool out : {false, true}) {
                  if ((out && expected == EInside::kOutside) || (!out && expected == EInside::kInside)) continue;
                  const Precision distance = out ? solid.DistanceToOut(p, v) : solid.DistanceToIn(p, v);
                  if (out) VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
                  if (distance < 0. || distance >= kInfLength) continue;
                  const V hit = p + distance * v;
                  VECGEOM_ASSERT(solid.Inside(hit) == EInside::kSurface);
                  long double residual = std::max(std::abs((long double)hit.z()) - data.fDz, wall(hit));
                  VECGEOM_ASSERT(std::abs(residual) < 1.001L * tol);
                }
              }
            }
          }
        }
      }
    }
  }
}

template <class Paraboloid_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestParaboloidParallelCap()
{
  using Precision = vecgeom::Precision;
  for (Precision scale : {Precision(.1), Precision(1.), Precision(100.)}) {
    for (Precision lowerRadius : {Precision(0.), Precision(6.)}) {
      Paraboloid_t solid("parallel-cap", lowerRadius * scale, 10. * scale, 10. * scale);
      const auto &data = solid.GetUnplacedVolume()->GetStruct();
      for (Precision sign : {Precision(-1.), Precision(1.)}) {
        for (Precision offset : {-2. * vecgeom::kTolerance, -vecgeom::kTolerance / 4., Precision(0.),
                                 vecgeom::kTolerance / 4., 2. * vecgeom::kTolerance}) {
          const Vec_t point(0., 0., sign * (data.fDz + offset));
          for (Precision zero : {Precision(0.), Precision(-0.)}) {
            const Vec_t direction(1., 0., zero);
            Vec_t normal(123., 456., 789.);
            vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
            hit.fLeftBehind = flag.fLeftBehind = true;
            const Precision distance           = solid.DistanceToOut(point, direction);
            VECGEOM_ASSERT(solid.DistanceToOut(point, direction, vecgeom::kInfLength, &hit) == distance);
            VECGEOM_ASSERT(solid.DistanceToOut(point, direction, vecgeom::kInfLength, &flag) == distance);
            if (solid.Inside(point) == vecgeom::EInside::kOutside) {
              VECGEOM_ASSERT(distance == -1. && !hit.fLeftBehind && !flag.fLeftBehind);
              VECGEOM_ASSERT(normal == Vec_t(123., 456., 789.));
              continue;
            }
            // At fixed z, the side is a circle; the axis-to-side exit is its radius.
            const Precision radius2 = data.fK1 * point.z() + data.fK2;
            VECGEOM_ASSERT(std::isfinite(distance) && distance >= 0. && distance < vecgeom::kInfLength);
            // Compare physical normal distance, including tolerated starts below the apex.
            VECGEOM_ASSERT(std::abs(distance * distance - radius2) <=
                           vecgeom::kTolerance * std::sqrt(4. * distance * distance + data.fK1 * data.fK1));
            VECGEOM_ASSERT(hit.fLeftBehind && flag.fLeftBehind);
            VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
            VECGEOM_ASSERT(normal.Dot(direction) >= 0.);
          }
        }
      }
      const Vec_t point(0., 0., data.fDz + vecgeom::kTolerance / 4.);
      // A nonzero axial direction must still distinguish immediate cap exit
      // from inward continuation, however small the component is.
      VECGEOM_ASSERT(solid.DistanceToOut(point, Vec_t(1., 0., 1.e-20)) == 0.);
      VECGEOM_ASSERT(solid.DistanceToOut(point, Vec_t(1., 0., -1.e-20)) > 0.);
    }
  }
  return true;
}

template <class Paraboloid_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestParaboloidOuterTolerance()
{
  using Precision = vecgeom::Precision;
  // DistanceToOut/SafetyToIn/SafetyToOut used kHalfTolerance for their
  // "point is definitely outside the parabolic surface, bail with -1"
  // check, while Contains/Inside/DistanceToIn use the (twice as generous)
  // full kTolerance for the same predicate on the same squared-radius
  // residual. A genuine surface point can land in that gap -- classified
  // as not-outside by Inside(), but rejected as the wrong side by
  // DistanceToOut -- because the residual's magnitude near the surface
  // grows with radius (it is a squared quantity), so points with a large
  // enough side radius easily exceed kHalfTolerance from ordinary
  // roundoff alone. Found via the Geant4 USolids A/B validation harness
  // ("paraboloid" fixture): a real corpus ray from a surface point going
  // into the solid got DistanceToOut = -1 -> (via the G4 wrapper's -1 ->
  // 0 convention) an immediate exit, instead of the correct 106.38 mm.
  Paraboloid_t solid("outer-tolerance", 20., 70., 80.);
  const Vec_t point(16.154625679469749, 52.453462771559991, 12.883117780290185);
  const Vec_t direction(-0.17557567492807752, -0.97746928743512562, -0.11716217177322141);
  VECGEOM_ASSERT(solid.Inside(point) == vecgeom::EInside::kSurface || solid.Inside(point) == vecgeom::EInside::kInside);
  const Precision distance = solid.DistanceToOut(point, direction, vecgeom::kInfLength);
  VECGEOM_ASSERT(ApproxEqual<Precision>(distance, Precision(106.38112122809504)));
  return true;
}

template <class Paraboloid_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestParaboloidApexNormal()
{
  using Precision = vecgeom::Precision;
  for (Precision scale : {Precision(.01), Precision(1.), Precision(1000.)}) {
    Paraboloid_t solid("apex-normal", 0., 5. * scale, 7. * scale);
    // Cover the apex and both sides of the axis-normal shortcut, including
    // points in the cap/side tolerance band. Both contributions point down.
    for (Precision radius : {0., .5 * vecgeom::kTolerance, 2. * vecgeom::kTolerance}) {
      for (Precision offset : {-.25 * vecgeom::kTolerance, 0., .25 * vecgeom::kTolerance}) {
        const Vec_t point(radius, 0., -7. * scale + offset);
        Vec_t normal;
        VECGEOM_ASSERT(solid.Normal(point, normal));
        VECGEOM_ASSERT(std::isfinite(normal.x()) && std::isfinite(normal.y()) && std::isfinite(normal.z()));
        VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
        VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., -1.)));
      }
    }
    Vec_t normal;
    vecgeom::SurfaceHitView<Precision> hit{&normal};
    VECGEOM_ASSERT(ApproxEqual<Precision>(solid.DistanceToOut(Vec_t(0.), Vec_t(0., 0., -1.), vecgeom::kInfLength, &hit),
                                          7. * scale));
    VECGEOM_ASSERT(hit.fLeftBehind && ApproxEqual(normal, Vec_t(0., 0., -1.)));
  }
  return true;
}

template <class Paraboloid_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestParaboloidSignedZero()
{
  using Precision = vecgeom::Precision;
  for (Precision rlo : {Precision(0.), Precision(2.)}) {
    for (Precision rhi : {Precision(5.), Precision(2.0001)}) {
      Paraboloid_t solid("signed-zero", rlo, rhi, 7.);
      const Precision slope = (rhi * rhi - rlo * rlo) / 14.;
      for (Precision z : {Precision(-3.), Precision(0.), Precision(3.)}) {
        const Precision radius = std::sqrt(0.5 * (rhi * rhi + rlo * rlo) + slope * z);
        for (Precision fraction : {Precision(-1.), Precision(0.), Precision(0.5)}) {
          const Vec_t point(fraction * radius, 0., z);
          const Precision expected = (1. - fraction) * radius;
          // Both zero signs and small nonzero axial components must retain
          // the forward lateral root, with and without exit information.
          for (Precision vz : {Precision(0.), Precision(-0.), Precision(1.e-20), Precision(-1.e-20)}) {
            const Vec_t direction(1., 0., vz);
            const Precision ordinary = solid.DistanceToOut(point, direction);
            VECGEOM_ASSERT(ApproxEqual(ordinary, expected));
            vecgeom::SurfaceHitView<Precision> flag;
            const Precision flagDistance = solid.DistanceToOut(point, direction, vecgeom::kInfLength, &flag);
            VECGEOM_ASSERT(ApproxEqual(flagDistance, expected) && flag.fLeftBehind);
            Vec_t normal(0.);
            vecgeom::SurfaceHitView<Precision> hit{&normal};
            const Precision distance = solid.DistanceToOut(point, direction, vecgeom::kInfLength, &hit);
            VECGEOM_ASSERT(ApproxEqual(distance, expected) && hit.fLeftBehind);
            VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(radius, 0., -0.5 * slope).Unit()));
          }
        }
      }
    }
  }
  return true;
}

template <class Paraboloid_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestParaboloid()
{
  Paraboloid_t p1("testPara", 6., 9., 10.);
  // std::cout<< p1.GetK1() << std::endl;
  // VECGEOM_ASSERT(false);

  std::cout << std::setprecision(15);
  Vec_t norm(0., 0., 0.);
  double Dist = 0;

  Vec_t pzero(0., 0., 0.), pbigx(100, 0., 0.), pbigmx(-100., 0., 0.), pbigy(0., 100., 0.), pbigmy(0., -100., 0.),
      pbigz(0., 0., 100.), pbigmz(0., 0., -100);
  Vec_t dirx(1., 0., 0.), dirmx(-1., 0., 0.), diry(0., 1., 0.), dirmy(0., -1., 0.), dirz(0., 0., 1), dirmz(0., 0., -1.);

  Vec_t zSurfPt(0., 0., 10.), mzSurfPt(0., 0., -10.);

  // Inside
  VECGEOM_ASSERT(p1.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(p1.Inside(pbigx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(p1.Inside(pbigmx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(p1.Inside(pbigy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(p1.Inside(pbigmy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(p1.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(p1.Inside(pbigmz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(p1.Inside(zSurfPt) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(p1.Inside(mzSurfPt) == vecgeom::EInside::kSurface);

  Vec_t pInsideZ(0., 0., 10. - 2 * vecgeom::kTolerance);
  VECGEOM_ASSERT(p1.Inside(pInsideZ) == vecgeom::EInside::kInside);
  Vec_t pOutsideZ(0., 0., 10. + 2 * vecgeom::kTolerance);
  VECGEOM_ASSERT(p1.Inside(pOutsideZ) == vecgeom::EInside::kOutside);
  Vec_t pWithinZTolerance(0., 0., 10. + 0.25 * vecgeom::kTolerance);
  VECGEOM_ASSERT(p1.Inside(pWithinZTolerance) == vecgeom::EInside::kSurface);

  Dist = p1.DistanceToOut(pzero, dirz);
  VECGEOM_ASSERT(Dist == 10.);
  Dist = p1.DistanceToOut(pzero, dirmz);
  VECGEOM_ASSERT(Dist == 10.);
  Dist = p1.DistanceToOut(zSurfPt, dirz);
  VECGEOM_ASSERT(Dist == 0.);
  Dist = p1.DistanceToOut(mzSurfPt, dirmz);
  VECGEOM_ASSERT(Dist == 0.);
  Dist = p1.DistanceToIn(pbigz, dirmz);
  VECGEOM_ASSERT(Dist == 90.);
  Dist = p1.DistanceToIn(pbigmz, dirz);
  VECGEOM_ASSERT(Dist == 90.);
  Dist = p1.DistanceToIn(zSurfPt, dirmz);
  VECGEOM_ASSERT(Dist == 0.);
  Dist = p1.DistanceToIn(mzSurfPt, dirz);
  VECGEOM_ASSERT(Dist == 0.);

  Paraboloid_t p2("testPara", 0., 8., 10.);
  Dist = p2.DistanceToOut(Vec_t(0., 0., -10), dirmz);
  VECGEOM_ASSERT(Dist == 0.);
  Dist = p2.DistanceToOut(Vec_t(0., 0., -10), dirz);
  VECGEOM_ASSERT(Dist == 20.);
  Dist = p2.DistanceToIn(Vec_t(0., 0., -10), dirz);
  VECGEOM_ASSERT(Dist == 0.);

  Vec_t tmpDir = Vec_t(1., 2., 2.).Unit();
  Dist         = p2.DistanceToOut(pzero, tmpDir);
  Vec_t tmpPt  = pzero + Dist * tmpDir;
  Dist         = p2.DistanceToOut(tmpPt, tmpDir);
  VECGEOM_ASSERT(Dist == 0.);
  Dist = p2.DistanceToIn(tmpPt, -tmpDir);
  VECGEOM_ASSERT(Dist == 0.);

  Vec_t normal(0., 0., 0.);
  Vec_t pTopZ(0., 0., 10), pBottomZ(0., 0., -10.);
  bool valid = p1.Normal(pTopZ, normal);
  VECGEOM_ASSERT(valid && ApproxEqual(normal, Vec_t(0, 0, 1.)));
  valid = p1.Normal(pBottomZ, normal);
  VECGEOM_ASSERT(valid && ApproxEqual(normal, Vec_t(0, 0, -1.)));
  pTopZ.Set(3., 4, 10.);
  valid = p1.Normal(pTopZ, normal);
  VECGEOM_ASSERT(valid && ApproxEqual(normal, Vec_t(0, 0, 1.)));
  pBottomZ.Set(3., 4, -10.);
  valid = p1.Normal(pBottomZ, normal);
  VECGEOM_ASSERT(valid && ApproxEqual(normal, Vec_t(0, 0, -1.)));
  pTopZ.Set(9., 0., 10.);
  valid = p1.Normal(pTopZ, normal);
  VECGEOM_ASSERT(valid);

  // Testing normal for outside point,
  // Logic to calculate normal for this case is not yet written.
  // This test is just to check the "valid", which should be false
  pTopZ.Set(9., 0., 5.);
  valid = p1.Normal(pTopZ, normal);
  VECGEOM_ASSERT(!valid);

  Vec_t pOutZ(0., 0., 11.);
  valid = p1.Normal(pOutZ, normal);
  VECGEOM_ASSERT(!valid && ApproxEqual(normal, Vec_t(0, 0, 1.)));

  pOutZ.Set(0., 0., -11.);
  valid = p1.Normal(pOutZ, normal);
  VECGEOM_ASSERT(!valid && ApproxEqual(normal, Vec_t(0, 0, -1.)));

  // Check Extent and cached BBox
  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  p1.Extent(minExtent, maxExtent);
  p1.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  return true;
}

template <class Paraboloid_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
void TestParaboloidBandOwnership()
{
  using namespace vecgeom;
  Paraboloid_t solid("band-ownership", 6., 10., 10.);
  // Smooth-side grazing start: the inward projection turns within the band,
  // and the nominal paraboloid quadratic has no real roots.
  const Vec_t point(-5.4537221699175724, -5.8275575267563609, -1.3426524280515555);
  const Vec_t direction(3.3498532998479495e-10, -.26475980975451541, .96431439019582876);
  VECGEOM_ASSERT(solid.Inside(point) == EInside::kSurface);
  VECGEOM_ASSERT(solid.DistanceToOut(point, direction) == 0.);
  VECGEOM_ASSERT(solid.DistanceToIn(point, direction) == kInfLength);
  // At either rim, entering the cap cannot override leaving the side.
  for (Precision sign : {-1., 1.}) {
    const Vec_t rim(sign < 0. ? 6. : 10., 0., sign * 10.);
    const Vec_t outward = Vec_t(1., 0., -sign).Unit();
    VECGEOM_ASSERT(solid.DistanceToOut(rim, outward) == 0.);
    VECGEOM_ASSERT(solid.DistanceToIn(rim, outward) == kInfLength);
    const Vec_t inward = Vec_t(-1., 0., -sign).Unit();
    VECGEOM_ASSERT(solid.DistanceToIn(rim, inward) == 0.);
    VECGEOM_ASSERT(solid.DistanceToOut(rim, inward) > kTolerance);
  }
}

int main(int argc, char *argv[])
{
  TestParaboloidBandOwnership<vecgeom::SimpleParaboloid>();
  TestParaboloidToleranceBand<vecgeom::SimpleParaboloid>();
  VECGEOM_ASSERT(TestParaboloidOuterTolerance<vecgeom::SimpleParaboloid>());
  VECGEOM_ASSERT(TestParaboloidApexNormal<vecgeom::SimpleParaboloid>());
  VECGEOM_ASSERT(TestParaboloidSignedZero<vecgeom::SimpleParaboloid>());
  VECGEOM_ASSERT(TestParaboloidParallelCap<vecgeom::SimpleParaboloid>());
  VECGEOM_ASSERT(TestParaboloid<vecgeom::SimpleParaboloid>());
  std::cout << "VecGeomParaboloid passed\n";

  return 0;
}
