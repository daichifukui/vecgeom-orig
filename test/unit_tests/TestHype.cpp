//
// TestHype
//

//.. Ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/Hype.h"
#include "ApproxEqual.h"
#include "VecGeomTest/Benchmarker.h"
#include <iomanip>
#include "VecGeom/base/Assert.h"
#include <cmath>
#include <limits>
#include <string>

using vecgeom::kInfLength;
using vecgeom::kPi;
using vecgeom::Precision;

// Normal offsets have a known physical distance independent of the kernel band.
template <class Hype_t>
void TestHypeToleranceBand()
{
  using V             = vecgeom::Vector3D<Precision>;
  namespace EInside   = vecgeom::EInside;
  const Precision tol = vecgeom::kTolerance;
  for (Precision scale : {.01, .1, 1., 100.}) {
    for (int shape = 0; shape < 4; ++shape) {
      Hype_t solid("band", shape == 1 || shape == 3 ? 0. : 5. * scale, 20. * scale,
                   shape == 1 || shape == 2 ? 0. : kPi / 6., shape == 2 ? 0. : kPi / 3., 50. * scale);
      const auto &data = solid.GetUnplacedVolume()->GetStruct();
      auto wall        = [&](V const &p, bool inner) {
        const long double r2 = (long double)p.x() * p.x() + (long double)p.y() * p.y();
        const long double z = p.z(), t2 = inner ? data.fTIn2 : data.fTOut2;
        const long double r02 = inner ? data.fRmin2 : data.fRmax2;
        if (r02 == 0.) return (std::sqrt(r2) - std::sqrt(t2) * std::abs(z)) / std::sqrt(1.L + t2);
        return (r2 - r02 - t2 * z * z) / (2.L * std::sqrt(r2 + t2 * t2 * z * z));
      };
      if (data.fTOut2 > 0.) {
        // A shallow waist contact can lose its discriminant through rounding.
        const V q(data.fRmax * std::cos(.7), data.fRmax * std::sin(.7), 0.);
        const V v                = (V(0., 0., 1.) + 1.e-8 * q.Unit()).Unit();
        const Precision distance = solid.DistanceToIn(q, v);
        VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
        VECGEOM_ASSERT(solid.Inside(q + distance * v) == EInside::kSurface);
      }
      if (data.fRmin > 0.) {
        // Shallow motion toward the hole can stay entirely within the wall band.
        const V q(data.fRmin * std::cos(.7), data.fRmin * std::sin(.7), 0.);
        const V v                = (V(-std::sin(.7), std::cos(.7), 0.) - 1.e-8 * q.Unit()).Unit();
        const Precision distance = solid.DistanceToIn(q, v);
        VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
        VECGEOM_ASSERT(solid.Inside(q + distance * v) == EInside::kSurface);
      }
      // A cap-rim entry must survive rounding of both candidate surfaces.
      if (data.InnerSurfaceExists()) {
        for (Precision angle : {0., .7, 1.9}) {
          const V q(data.fEndInnerRadius * std::cos(angle), data.fEndInnerRadius * std::sin(angle), -data.fDz);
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
        if (face == 1 && !data.InnerSurfaceExists()) continue;
        for (Precision fraction : {-.9, -.2, .2, .9}) {
          V q, n;
          if (face < 2) {
            const Precision t2  = face == 0 ? data.fTOut2 : data.fTIn2;
            const Precision r02 = face == 0 ? data.fRmax2 : data.fRmin2;
            const Precision z   = fraction * data.fDz;
            q                   = V(std::sqrt(r02 + t2 * z * z), 0., z);
            n                   = V(q.x(), 0., -t2 * z).Unit();
            if (face == 1) n = -n;
          } else {
            q = V((data.fEndInnerRadius + data.fEndOuterRadius) * .5, 0., face == 2 ? -data.fDz : data.fDz);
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
            const V p           = q + offset * tol * n;
            const auto expected = offset > 1. ? EInside::kOutside : offset < -1. ? EInside::kInside : EInside::kSurface;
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
                  long double residual = std::max(std::abs((long double)hit.z()) - data.fDz, wall(hit, false));
                  if (data.InnerSurfaceExists()) residual = std::max(residual, -wall(hit, true));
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

template <class Hype_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestHype()
{

  std::cout << std::setprecision(15);
  // int verbose=0;
  double fRmin = 10, fRmax = 20, stIn = kPi / 4, stOut = kPi / 3, halfZ = 50;
  vecgeom::Precision fR = 9.;
  Vec_t pzero(0, 0, 0);
  Vec_t pbigx(100, 0, 0), pbigy(0, 100, 0), pbigz(0, 0, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);
  Vec_t ponx(fR, 0., 0.);   // point on surface on X axis
  Vec_t ponmx(-fR, 0., 0.); // point on surface on minus X axis
  Vec_t pony(0., fR, 0.);   // point on surface on Y axis
  Vec_t ponmy(0., -fR, 0.); // point on surface on minus Y axis
  Vec_t ponz(0., 0., fR);   // point on surface on Z axis
  Vec_t ponmz(0., 0., -fR); // point on surface on minus Z axis

  Vec_t ponxsideO(fRmax, 0, 0), ponysideO(0, fRmax, 0); //, ponzsideO(fRmax,0,halfZ);
  Vec_t ponxsideI(fRmin, 0, 0), ponysideI(0, fRmin, 0); //, ponzsideI(fRmin,0,halfZ);;

  Vec_t ponmxside(-fR, 0, 0), ponmyside(0, -fR, 0), ponmzside(0, 0, -fR);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1);
  Vec_t vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1);
  Vec_t vxy(1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxy(-1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxmy(-1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmy(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmz(1 / std::sqrt(2.0), 0, -1 / std::sqrt(2.0));

  Hype_t b1("Solid VecGeomHype #1", fRmin, fRmax, kPi / 4, kPi / 3, 50);
  Hype_t b2("Solid VecGeomHype #2", 10, 20, kPi / 4, kPi / 4, 50);
  Hype_t b3("VECGEOM-657", 10, 20, 0., 2 * kPi, 10);
  VECGEOM_ASSERT(b3.GetTIn2() == 0.);

  // Saved grazing rays stay in the surface band throughout the nominal chord.
  // Check geometry, not ill-conditioned agreement of ray distances.
  for (int shape = 0; shape < 2; ++shape) {
    Hype_t grazing("grazing-entry", shape == 0 ? 0. : 5., 20., 0., shape == 0 ? kPi / 3. : 0., 50.);
    const Vec_t point     = shape == 0 ? Vec_t(40.161764680535242, -6.4603443286503826, 3.6205774722294137)
                                       : Vec_t(-41.717079452926015, -25.912344365665216, -153.80560056588206);
    const Vec_t direction = shape == 0 ? Vec_t(-0.91171516001814534, -0.36306817812725595, -0.19224194397800615)
                                       : Vec_t(0.35539520216007753, 0.048771420964191965, 0.93344287387002489);
    const Precision entry = grazing.DistanceToIn(point, direction);
    VECGEOM_ASSERT(entry > 0. && entry < kInfLength);
    VECGEOM_ASSERT(grazing.Inside(point + entry * direction) == vecgeom::EInside::kSurface);
    const Precision t2 = grazing.GetTOut2();
    const Precision a  = direction.Perp2() - t2 * direction.z() * direction.z();
    const Precision b  = point.x() * direction.x() + point.y() * direction.y() - t2 * point.z() * direction.z();
    VECGEOM_ASSERT(grazing.Inside(point - (b / a) * direction) == vecgeom::EInside::kSurface);
    // Recorded results without and with FMA contraction (CPU and GPU) differ along the ray by more than kTolerance
    // but satisfy the boundary tolerance. The live entry may equal either.
    const Precision plainEntry = shape == 0 ? 37.765138254659071 : 125.03325222493623;
    const Precision fmaEntry   = shape == 0 ? 37.765138251475342 : 125.03325194053173;
    VECGEOM_ASSERT(std::abs(plainEntry - fmaEntry) > vecgeom::kTolerance);
    VECGEOM_ASSERT(vecgeom::BenchmarkDistancesAgree(*grazing.GetUnplacedVolume(), point, direction, plainEntry,
                                                    fmaEntry, vecgeom::kTolerance));
    auto agrees = [&](Precision other) {
      return vecgeom::BenchmarkDistancesAgree(*grazing.GetUnplacedVolume(), point, direction, entry, other,
                                              vecgeom::kTolerance);
    };
    VECGEOM_ASSERT(agrees(plainEntry) && agrees(fmaEntry));
    VECGEOM_ASSERT(!agrees(entry - 1.));          // An off-boundary hit still fails.
    VECGEOM_ASSERT(!agrees(-2. * b / a - entry)); // The opposite crossing is not equivalent.
    VECGEOM_ASSERT(!agrees(kInfLength));
    VECGEOM_ASSERT(!agrees(-1.));
    VECGEOM_ASSERT(!agrees(std::numeric_limits<Precision>::quiet_NaN()));
    VECGEOM_ASSERT(!agrees(std::numeric_limits<Precision>::infinity()));
  }

  // Surface classification alone must not excuse a resolved normal displacement.
  Hype_t comparisonCylinder("distance-comparison", 5., 20., 0., 0., 50.);
  auto compare = [&](Precision first, Precision second) {
    return vecgeom::BenchmarkDistancesAgree(*comparisonCylinder.GetUnplacedVolume(), Vec_t(10., 0., 60.), vmz, first,
                                            second, vecgeom::kTolerance);
  };
  const Precision capOffset = 2. * vecgeom::kTolerance;
  VECGEOM_ASSERT(capOffset > vecgeom::kTolerance);
  VECGEOM_ASSERT(comparisonCylinder.Inside(Vec_t(10., 0., 50. - capOffset)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(!compare(10., 10. + capOffset));
  VECGEOM_ASSERT(compare(10., 10. + vecgeom::kTolerance / 2.));
  VECGEOM_ASSERT(compare(kInfLength, kInfLength));
  VECGEOM_ASSERT(compare(-1., -1.));
  VECGEOM_ASSERT(!compare(-1., -1. + vecgeom::kTolerance / 2.));

  // The outer quadratic is linear for this recorded inner-cone normal ray.
  // Its unavailable outer exit must not divide by zero or hide the inner exit.
  Hype_t innerApex("linear-outer-quadratic", 0., 20., kPi / 6., kPi / 3., 50.);
  const Vec_t linearPoint(-9.4804495294971005, 18.411568966947595, -35.869128579198524);
  const Vec_t linearDirection(0.3964599881834534, -0.76994771106197613, -0.50000000000000022);
  const Precision linearExit = innerApex.DistanceToOut(linearPoint, linearDirection);
  VECGEOM_ASSERT(linearExit > 0. && linearExit < 64. * vecgeom::kTolerance);
  Vec_t linearNormal;
  vecgeom::SurfaceHitView<Precision> linearHit{&linearNormal}, linearFlag;
  auto const *linearSolid = innerApex.GetUnplacedVolume();
  // The hit-recording instantiations may round differently (FMA contraction).
  auto sameExit = [&](vecgeom::SurfaceHitView<Precision> *hit) {
    return std::abs(linearSolid->DistanceToOut(linearPoint, linearDirection, kInfLength, hit) - linearExit) <
           0.01 * vecgeom::kTolerance;
  };
  VECGEOM_ASSERT(sameExit(&linearHit) && sameExit(&linearFlag));
  VECGEOM_ASSERT(ApproxEqual(linearNormal, linearDirection));
  VECGEOM_ASSERT(!linearHit.fLeftBehind && !linearFlag.fLeftBehind);

  // Cap starts inside the common band retain zero outward exits and inward
  // continuation. Clearly outside starts remain wrong-side queries.
  for (int shape = 0; shape < 2; ++shape) {
    Hype_t capSolid("exterior-cap", shape == 0 ? 5. : 0., 20., 0., shape == 0 ? 0. : kPi / 3., 50.);
    auto const *solid  = capSolid.GetUnplacedVolume();
    const Vec_t sample = shape == 0 ? Vec_t(9.7796986694606005, 7.0565170342803718, -50.)
                                    : Vec_t(-54.220186397406408, -59.471604343452256, 50.);
    for (Precision side : {-1., 1.}) {
      const Vec_t outward(0., 0., side);
      for (Precision offset : {.25 * vecgeom::kTolerance, .75 * vecgeom::kTolerance}) {
        const Vec_t point(sample.x(), sample.y(), side * (50. + offset));
        VECGEOM_ASSERT(solid->Inside(point) == vecgeom::EInside::kSurface);
        for (Vec_t direction : {outward, Vec_t(1., 0., side * 1.e-8).Unit()}) {
          Vec_t normal(2., 3., 4.);
          vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
          VECGEOM_ASSERT(solid->DistanceToOut(point, direction) == 0.);
          VECGEOM_ASSERT(solid->DistanceToOut(point, direction, kInfLength, &hit) == 0.);
          VECGEOM_ASSERT(solid->DistanceToOut(point, direction, kInfLength, &flag) == 0.);
          VECGEOM_ASSERT(ApproxEqual(normal, outward));
          VECGEOM_ASSERT(hit.fLeftBehind && flag.fLeftBehind);
          VECGEOM_ASSERT(solid->DistanceToOut(point, direction, 1.) == 0.);
        }
        const Vec_t insidePoint = point - (offset + 64. * vecgeom::kTolerance) * outward;
        VECGEOM_ASSERT(solid->Inside(insidePoint) == vecgeom::EInside::kInside);
        const Precision exit = solid->DistanceToOut(insidePoint, -outward) + offset + 64. * vecgeom::kTolerance;
        VECGEOM_ASSERT(exit > 1. && exit < kInfLength);
        VECGEOM_ASSERT(ApproxEqual(solid->DistanceToOut(point, -outward), exit));
      }
      const Vec_t insidePoint(sample.x(), sample.y(), side * (50. - 64. * vecgeom::kTolerance));
      const Precision expected = 50. - std::abs(insidePoint.z());
      VECGEOM_ASSERT(ApproxEqual(solid->DistanceToOut(insidePoint, outward), expected));
      const Vec_t outsidePoint(sample.x(), sample.y(), side * (50. + 64. * vecgeom::kTolerance));
      VECGEOM_ASSERT(solid->Inside(outsidePoint) == vecgeom::EInside::kOutside);
      Vec_t untouched(2., 3., 4.);
      vecgeom::SurfaceHitView<Precision> invalid{&untouched};
      VECGEOM_ASSERT(solid->DistanceToOut(outsidePoint, outward, kInfLength, &invalid) == -1.);
      VECGEOM_ASSERT(untouched == Vec_t(2., 3., 4.) && !invalid.fLeftBehind);
    }
  }

  // Zero-stereo walls must select the cylindrical area/safety formulas before
  // evaluating expressions with the stereo tangent in a denominator.
  for (Precision rmin : {0., 5.}) {
    for (Precision outerStereo : {0., kPi / 3.}) {
      Hype_t zeroStereo("zero-stereo", rmin, 20., 0., outerStereo, 50.);
      for (int i = 0; i < 1000; ++i) {
        Vec_t sample = zeroStereo.GetUnplacedVolume()->SamplePointOnSurface();
        VECGEOM_ASSERT(std::isfinite(sample.Mag2()));
        VECGEOM_ASSERT(zeroStereo.Inside(sample) == vecgeom::EInside::kSurface);
      }
      if (outerStereo == 0.) {
        VECGEOM_ASSERT(ApproxEqual<Precision>(zeroStereo.SafetyToIn(Vec_t(25., 0., 1.)), 5.));
        VECGEOM_ASSERT(ApproxEqual<Precision>(zeroStereo.SafetyToIn(Vec_t(0., -25., 35.)), 5.));
      }
    }
  }

  // A zero exit on the infinite cylindrical extension is not a hit on the
  // finite solid. Keep ordinary distances but invalidate optional hit output.
  for (Precision scale : {0.01, 1., 100.}) {
    Hype_t cylinder("finite-cylinder-hit", 5. * scale, 20. * scale, 0., 0., 50. * scale);
    auto const *solid = cylinder.GetUnplacedVolume();
    for (Precision sign : {-1., 1.}) {
      for (Precision offset : {-0.1 * vecgeom::kTolerance, 0., 0.1 * vecgeom::kTolerance, 1.e-5 * scale, 10. * scale}) {
        Vec_t point(20. * scale, 0., sign * (50. * scale + offset));
        Vec_t normal(123., 456., 789.);
        vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
        hit.fLeftBehind = flag.fLeftBehind = true;
        Precision distance                 = solid->DistanceToOut(point, vx);
        VECGEOM_ASSERT(solid->DistanceToOut(point, vx, kInfLength, &hit) == distance);
        VECGEOM_ASSERT(solid->DistanceToOut(point, vx, kInfLength, &flag) == distance);
        VECGEOM_ASSERT(hit.fLeftBehind == flag.fLeftBehind);
        if (offset > vecgeom::kTolerance) {
          VECGEOM_ASSERT(solid->Inside(point) == vecgeom::EInside::kOutside);
          VECGEOM_ASSERT(!hit.fLeftBehind);
          VECGEOM_ASSERT(normal == Vec_t(123., 456., 789.));
        } else {
          VECGEOM_ASSERT(hit.fLeftBehind);
          VECGEOM_ASSERT(ApproxEqual(normal, vx));
        }
      }
    }
  }

  // At a zero-radius inner apex the gradient vanishes in every direction.
  // Check both hollow-cone exits and rays that continue through material.
  for (Precision scale : {0.01, 1., 100.}) {
    Hype_t apex("inner-apex", 0., 20. * scale, kPi / 6., kPi / 3., 50. * scale);
    VECGEOM_ASSERT(std::isfinite(apex.SurfaceArea()));
    auto data = apex.GetUnplacedVolume()->GetStruct();
    VECGEOM_ASSERT(ApproxEqual<Precision>(data.Area(false), 2. * kPi * data.fDz2 * data.fTIn / std::cos(data.fStIn)));
    VECGEOM_ASSERT(apex.Inside(pzero) == vecgeom::EInside::kSurface);
    for (Precision sign : {-1., 1.}) {
      for (Vec_t direction : {Vec_t(0., 0., sign), Vec_t(.25, 0., sign).Unit(), Vec_t(0., -.25, sign).Unit()}) {
        VECGEOM_ASSERT(apex.Inside(5. * scale * direction) == vecgeom::EInside::kOutside);
        VECGEOM_ASSERT(apex.DistanceToOut(pzero, direction) == 0.);
        VECGEOM_ASSERT(apex.DistanceToIn(pzero, direction) == kInfLength);
        Vec_t normal(123., 456., 789.);
        vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
        hit.fLeftBehind = flag.fLeftBehind = true;
        VECGEOM_ASSERT(apex.GetUnplacedVolume()->DistanceToOut(pzero, direction, kInfLength, &hit) == 0.);
        VECGEOM_ASSERT(apex.GetUnplacedVolume()->DistanceToOut(pzero, direction, kInfLength, &flag) == 0.);
        VECGEOM_ASSERT(!hit.fLeftBehind && !flag.fLeftBehind);
        // The exit at the apex still reports a unit normal along the leaving ray.
        VECGEOM_ASSERT(ApproxEqual<Precision>(normal.Mag2(), 1.) && normal.Dot(direction) >= 0.);
      }
      Vec_t intoMaterial = Vec_t(.9, 0., sign).Unit();
      VECGEOM_ASSERT(apex.Inside(5. * scale * intoMaterial) == vecgeom::EInside::kInside);
      VECGEOM_ASSERT(
          ApproxEqual<Precision>(apex.DistanceToOut(pzero, intoMaterial), 50. * scale / std::abs(intoMaterial.z())));
      VECGEOM_ASSERT(apex.DistanceToIn(pzero, intoMaterial) == 0.);
    }
    VECGEOM_ASSERT(ApproxEqual<Precision>(apex.DistanceToOut(pzero, vx), 20. * scale));
    VECGEOM_ASSERT(ApproxEqual<Precision>(apex.DistanceToOut(pzero, vmy), 20. * scale));
    Vec_t aboveHole(0., 15. * scale, 50.2 * scale);
    Vec_t towardInnerWall(0., std::cos(kPi / 6.), -std::sin(kPi / 6.));
    VECGEOM_ASSERT(ApproxEqual(apex.SafetyToIn(aboveHole), apex.DistanceToIn(aboveHole, towardInnerWall)));
    // Exercise both sides of the endcap-rim normal cone, including its limit.
    const Precision gap = data.fEndInnerRadius - 15. * scale;
    for (Precision factor : {.5, .999, 1., 1.001, 2.}) {
      const Precision offset = factor * gap * data.fTIn;
      const Precision expected =
          factor >= 1. ? std::sqrt(gap * gap + offset * offset) : (gap + offset * data.fTIn) * std::cos(data.fStIn);
      for (Precision sign : {-1., 1.})
        VECGEOM_ASSERT(ApproxEqual(apex.SafetyToIn(Vec_t(0., 15. * scale, sign * (data.fDz + offset))), expected));
    }
    for (int i = 0; i < 1000; ++i) {
      Vec_t sample = apex.GetUnplacedVolume()->SamplePointOnSurface();
      VECGEOM_ASSERT(std::isfinite(sample.Mag2()));
      VECGEOM_ASSERT(apex.Inside(sample) == vecgeom::EInside::kSurface);
    }
  }

  Vec_t aboveHole(0., 15., 50.2), towardInnerWall(0., std::cos(kPi / 6.), -std::sin(kPi / 6.));
  VECGEOM_ASSERT(b1.SafetyToIn(aboveHole) <= b1.DistanceToIn(aboveHole, towardInnerWall));
  Hype_t cylinder("inner-cylinder", 5., 20., 0., 0., 50.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(cylinder.SafetyToIn(Vec_t(0., 2., 50.2)), std::sqrt(3. * 3. + .2 * .2)));

  // Check name
  std::cout << "Name : " << b1.GetName() << std::endl;
  // VECGEOM_ASSERT(b1.GetName()=="Solid VecGeomHype #1");
  VECGEOM_ASSERT(!strcmp(b1.GetName(), "Solid VecGeomHype #1"));
  VECGEOM_ASSERT(!strcmp(b2.GetName(), "Solid VecGeomHype #2"));

  // Check Extent and cached BBox
  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  b1.Extent(minExtent, maxExtent);
  b1.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  double tSTout = std::tan(stOut);
  double tSTin  = std::tan(stIn);

  double xy = std::sqrt(fRmax * fRmax + tSTout * tSTout * halfZ * halfZ);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-xy, -xy, -halfZ)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(xy, xy, halfZ)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  // Check Surface Normal
  Vec_t normal;
  bool valid;

  double Dist;

  // COMMENTING NORMAL FOR THE TIME BEING
  // These Normal tests Needs a relook ---

  valid = b1.Normal(pbigx, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));

  valid = b1.Normal(pbigy, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));

  valid = b1.Normal(pbigz, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));

  valid = b1.Normal(pbigmx, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));

  valid = b1.Normal(pbigmy, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));

  valid = b1.Normal(pbigmz, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, -1)));

  // valid = b1.Normal(pony,normal);
  // VECGEOM_ASSERT(ApproxEqual(normal,Vec_t(0,1,0)));

  valid = b1.Normal(ponz, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));

  valid = b1.Normal(ponmx, normal);
  // VECGEOM_ASSERT(ApproxEqual(normal,Vec_t(-1,0,0)));

  // valid = b1.Normal(ponmy,normal);
  // VECGEOM_ASSERT(ApproxEqual(normal,Vec_t(0,-1,0)));

  valid = b1.Normal(ponmz, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, -1)));

  // DistanceToOut(P,V) with asserts for norm and convex

  Vec_t pmidx(fRmin + ((fRmax - fRmin) / 2), 0, 0);
  Vec_t pmidy(0, fRmin + ((fRmax - fRmin) / 2), 0);

  Dist  = b1.DistanceToOut(pmidx, vx);
  valid = b1.Normal(pmidx + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, ((fRmax - fRmin) / 2)) && ApproxEqual(normal, vx));

  Dist  = b1.DistanceToOut(-pmidx, vmx);
  valid = b1.Normal(-pmidx + Dist * vmx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, ((fRmax - fRmin) / 2)) && ApproxEqual(normal, vmx));

  Dist  = b1.DistanceToOut(pmidy, vy);
  valid = b1.Normal(pmidy + Dist * vy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, ((fRmax - fRmin) / 2)) && ApproxEqual(normal, vy));

  Dist  = b1.DistanceToOut(-pmidy, vmy);
  valid = b1.Normal(-pmidy + Dist * vmy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, ((fRmax - fRmin) / 2)) && ApproxEqual(normal, vmy));

  double distZ = std::sqrt((pmidx.Mag2() - (fRmin * fRmin)) / (tSTin * tSTin));

  Dist  = b1.DistanceToOut(pmidx, vz);
  valid = b1.Normal(pmidx + Dist * vz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vz));

  Dist = b1.DistanceToOut(pmidx, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vmz));

  Dist = b1.DistanceToOut(-pmidx, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vz));

  Dist = b1.DistanceToOut(-pmidx, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vmz));

  Dist = b1.DistanceToOut(pmidy, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vz));

  Dist = b1.DistanceToOut(pmidy, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vmz));

  Dist = b1.DistanceToOut(-pmidy, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vz));

  Dist = b1.DistanceToOut(-pmidy, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, distZ)); //&& ApproxEqual(normal,vmz));

  // Point is already outside and checking DistanceToOut. In this case distance is should be set to -1.

  Dist = b1.DistanceToOut(pbigx, vx);
  std::cout << "Dist : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  Dist = b1.DistanceToOut(pbigy, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  Dist = b1.DistanceToOut(pbigz, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  Dist = b1.DistanceToOut(pbigx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  Dist = b1.DistanceToOut(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  Dist = b1.DistanceToOut(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  // Check Inside
  VECGEOM_ASSERT(b1.Inside(pzero) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(b1.Inside(pbigx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(b1.Inside(pbigy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(b1.Inside(pbigz) == vecgeom::EInside::kOutside);

  VECGEOM_ASSERT(b1.Inside(pmidx) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(b1.Inside(-pmidx) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(b1.Inside(pmidy) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(b1.Inside(-pmidy) == vecgeom::EInside::kInside);

  VECGEOM_ASSERT(b1.Inside(ponxsideO) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(b1.Inside(ponysideO) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(b1.Inside(ponxsideI) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(b1.Inside(ponysideI) == vecgeom::EInside::kSurface);

  Dist = b1.DistanceToIn(pbigx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100 - fRmax));
  Dist = b1.DistanceToIn(pbigmx, vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100 - fRmax));
  Dist = b1.DistanceToIn(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100 - fRmax));
  Dist = b1.DistanceToIn(pbigmy, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100 - fRmax));

  Dist = b1.DistanceToIn(pbigz, vmz);
  if (Dist >= kInfLength) Dist = kInfLength;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));
  Dist = b1.DistanceToIn(pbigmz, vz);
  if (Dist >= kInfLength) Dist = kInfLength;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = b1.DistanceToIn(pbigx, vxy);
  if (Dist >= kInfLength) Dist = kInfLength;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = b1.DistanceToIn(pbigmx, vxy);
  if (Dist >= kInfLength) Dist = kInfLength;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  std::cout << "------------------------------------------------" << std::endl;
  Vec_t pointOTol(20 + (.75 * vecgeom::kTolerance), 0., 0.);
  Dist = b1.DistanceToIn(pointOTol, vx);
  std::cout << "DistToIn : " << Dist << std::endl;
  if (Dist >= kInfLength) Dist = kInfLength;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = b1.DistanceToOut(pointOTol, vx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  // Point inside outer tolerance of outer hyperboloid  and directing in
  Dist = b1.DistanceToIn(pointOTol, vmx);
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  Dist = b1.DistanceToOut(pointOTol, vmx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10.));

  // Point outside inner tolerance of outer hyperboloid and directing out
  std::cout << "------------------------------------------------" << std::endl;
  Vec_t pointOTolI(20 - (.75 * vecgeom::kTolerance), 0., 0.);
  Dist = b1.DistanceToIn(pointOTolI, vx);
  std::cout << "DistToIn : " << Dist << std::endl;
  if (Dist >= kInfLength) Dist = kInfLength;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = b1.DistanceToOut(pointOTolI, vx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  // Point Outside inner tolerance of outer hyperboloid and directing in

  Dist = b1.DistanceToIn(pointOTolI, vmx);
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  Dist = b1.DistanceToOut(pointOTolI, vmx);
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10.));

  std::cout << "------------------------------------------------" << std::endl;
  Vec_t pointOTol_IH(10 + (.75 * vecgeom::kTolerance), 0., 0.);
  Dist = b1.DistanceToIn(pointOTol_IH, vx);
  std::cout << "DistToIn : " << Dist << std::endl;

  Dist = b1.DistanceToOut(pointOTol_IH, vx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10.));

  Dist = b1.DistanceToIn(pointOTol_IH, vmx); // May fail
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20.));

  Dist = b1.DistanceToOut(pointOTol_IH, vmx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  std::cout << "------------------------------------------------" << std::endl;
  Vec_t pointOTol_IHm(10 - (.75 * vecgeom::kTolerance), 0., 0.);
  Dist = b1.DistanceToIn(pointOTol_IHm, vx);
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  Dist = b1.DistanceToOut(pointOTol_IHm, vx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10.));
  Dist = b1.DistanceToIn(pointOTol_IHm, vmx); // May fail
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20.));

  Dist = b1.DistanceToOut(pointOTol_IH, vmx); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  std::cout << "------------------------------------------------" << std::endl;
  Vec_t pointOTol_Z(60, 0., 50. + (.75 * vecgeom::kTolerance));

  Dist = b1.DistanceToIn(pointOTol_Z, vz);
  if (Dist >= kInfLength) Dist = kInfLength;
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = b1.DistanceToOut(pointOTol_Z, vz); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  Dist = b1.DistanceToIn(pointOTol_Z, vmz);
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  double Dist3 = b1.DistanceToOut(pointOTol_Z, vmz); // This case fails
  std::cout << "DistToOut : " << Dist3 << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  std::cout << "------------------------------------------------" << std::endl;

  Vec_t pointOTol_ZNeg(60, 0., -50. - (.75 * vecgeom::kTolerance));

  Dist = b1.DistanceToIn(pointOTol_ZNeg, vmz);
  if (Dist >= kInfLength) Dist = kInfLength;
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = b1.DistanceToOut(pointOTol_ZNeg, vmz); // This case fails
  std::cout << "DistToOut : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  Dist = b1.DistanceToIn(pointOTol_ZNeg, vz);
  std::cout << "DistToIn : " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  double Dist4 = b1.DistanceToOut(pointOTol_ZNeg, vz); // This case fails
  std::cout << "DistToOut : " << Dist4 << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist3, Dist4));

  // UNIT TESTS FOR WRONG SIDE POINTS

  // Testing DistanceToOut for outside points
  Dist = b1.DistanceToOut(pbigx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToOut(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToOut(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToOut(pbigmx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToOut(pbigmy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToOut(pbigmz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  // Testing SafetFromInside for outside points
  Dist = b1.SafetyToOut(pbigx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1));
  Dist = b1.SafetyToOut(pbigy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1));
  Dist = b1.SafetyToOut(pbigz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1));
  Dist = b1.SafetyToOut(pbigmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1));
  Dist = b1.SafetyToOut(pbigmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1));
  Dist = b1.SafetyToOut(pbigmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1));

  // Testing DistanceToIn for inside points
  Dist = b1.DistanceToIn(Vec_t(15., 0., 0.), vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToIn(Vec_t(0., 15., 0.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToIn(Vec_t(-15., 0., 0.), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.DistanceToIn(Vec_t(0., -15., 0.), vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));

  // Testing SafetyFromOut for inside points
  Dist = b1.SafetyToIn(Vec_t(15., 0., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.SafetyToIn(Vec_t(0., 15., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.SafetyToIn(Vec_t(-15., 0., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  Dist = b1.SafetyToIn(Vec_t(0., -15., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  std::cout << valid << std::endl;
  return true;
}

// A band start exits or enters by the band edge its ray reaches first, so exit and entry are never both zero.
void TestHypeBandSide()
{
  using namespace vecgeom;
  using Vec_t = Vector3D<Precision>;
  SimpleHype hype("hype", 5., 20., kPi / 6., kPi / 3., 50.);
  // Outer start curving back into material within the band, then out: exit now.
  const Vec_t p(-81.517346265884399, 25.831711018341412, -48.001232749333994),
      v = Vec_t(0., 0.9842891566553944, -0.17656402830308507).Unit();
  VECGEOM_ASSERT(hype.DistanceToOut(p, v) == 0. && hype.DistanceToIn(p, v) > 0.);
  // Outer start leaving with a 4.5e-13 tilt: exit now, not at the cap 82 mm away.
  const Vec_t q(25.644083013051095, 21.460358839998108, -15.472190053143102),
      w = Vec_t(-4.4826668739025405e-13, 0.90768145819955393, -0.41965982705130561).Unit();
  VECGEOM_ASSERT(hype.DistanceToOut(q, w) == 0.);
  // Inner tangent curving into material: entry now, exit far away.
  const Vec_t r(25.728623198837305, -4.5828733256842007, -44.428530685090116),
      u = Vec_t(0., 0.95530452292309642, 0.29562352491416405).Unit();
  VECGEOM_ASSERT(hype.DistanceToIn(r, u) == 0. && hype.DistanceToOut(r, u) > 50.);
  // At a rim, cap and wall share the decision: no zero entry through the wall below the cap, nor through the cap
  // where the wall leads out first.
  SimpleHype cylinder("cylinder", 5., 20., 0., 0., 50.);
  const Vec_t rim(20. + 0.25 * kTolerance, 0., -50.);
  VECGEOM_ASSERT(!(cylinder.DistanceToIn(rim, Vec_t(-1e-6, 0., -1.).Unit()) == 0.));
  VECGEOM_ASSERT(cylinder.DistanceToIn(rim, Vec_t(-1e-6, 0., 1.).Unit()) == 0.);
  const Vec_t inner(29.297326385696017, 0., -50.000000000500002),
      in = Vec_t(-0.49446817643338836, 0., 0.8691957331318646).Unit();
  VECGEOM_ASSERT(hype.DistanceToOut(inner, in) == 0. && !(hype.DistanceToIn(inner, in) < kTolerance));
  // A ray along an outer ruling stays in the band up to the cap: the caps decide.
  const Vec_t ruling(88.881944173155858, 0., -50.),
      along = Vec_t(-0.84381592569502795, 0.19487094073848871, 0.49999999999913991).Unit();
  VECGEOM_ASSERT(hype.DistanceToOut(ruling, along) > 100.);
  // Near a ruling but concave: the residual peaks outside the band before the cap, so the wall exit stays.
  const Vec_t waist(20., 0., 0.),
      concave = Vec_t(9.9999996971806873e-9, 0.86602540320708832, 0.50000000099999997).Unit();
  VECGEOM_ASSERT(hype.DistanceToOut(waist, concave) == 0.);
  // Near a generator of a zero-radius inner cone: the later root, not the touching one, and no zero pair after it.
  SimpleHype apex("apex", 0., 20., kPi / 6., kPi / 3., 50.);
  const Vec_t start(-1.0835282525605152, 11.673746200371411, -20.306431283569953),
      dir              = Vec_t(8.003830688634128e-10, 0.50160926004894346, -0.86509430135283605).Unit();
  const Precision exit = apex.DistanceToOut(start, dir);
  VECGEOM_ASSERT(exit > 1.);
  VECGEOM_ASSERT(
      !(apex.DistanceToIn(start + exit * dir, dir) == 0. && apex.DistanceToOut(start + exit * dir, dir) == 0.));
}

int main(int argc, char *argv[])
{
  TestHypeBandSide();
  TestHypeToleranceBand<vecgeom::SimpleHype>();
  VECGEOM_ASSERT(TestHype<vecgeom::SimpleHype>());
  std::cout << "VecGeomHype passed\n";

  return 0;
}
