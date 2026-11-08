/// @file TestGenericPolycone.cpp
/// @author Raman Sehgal (raman.sehgal@cern.ch)

// ensure asserts are compiled in
#undef NDEBUG

#include <iomanip>
#include <algorithm>
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
// #include "VecGeom/volumes/EllipticUtilities.h"
#include "VecGeom/volumes/CoaxialCones.h"
#include "VecGeom/volumes/GenericPolycone.h"
#include "ApproxEqual.h"
#include "VecGeom/base/Vector.h"
#include "VecGeom/volumes/GenericPolyconeStruct.h"
#include "VecGeom/base/FpeEnable.h"
bool testvecgeom = false;

using vecgeom::kInfLength;
using vecgeom::kTolerance;
using vecgeom::Precision;

// Nonzero z motion selects the forward side of a shared plane even at grazing incidence.
void TestGrazingStepExit()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.}) {
    for (bool mirrored : {false, true}) {
      Precision r[] = {0., 264., 239., 239., 234., 234., 0.};
      Precision z[] = {0., 0., 177.884243059605211, 740., 740., 790., 790.};
      for (int i = 0; i < 7; ++i) {
        r[i] *= scale;
        z[i] *= mirrored ? -scale : scale;
      }
      for (Precision span : {kTwoPi, 1.9 * kPi}) {
        UnplacedGenericPolycone solid(0., span, 7, r, z);
        for (Precision phi : {.25, kPi / 2., 2.5}) {
          const Vec radial(std::cos(phi), std::sin(phi), 0.), tangent(-radial.y(), radial.x(), 0.);
          const Vec point = 234. * scale * radial + Vec(0., 0., (mirrored ? -740. : 740.) * scale);
          for (Precision dz : {6.123233995736766e-17, 1.e-12, 1.e-9, 1.e-3}) {
            const Vec direction =
                (-radial + (span < kTwoPi ? .1 : 0.) * tangent + Vec(0., 0., mirrored ? -dz : dz)).Unit();
            const Precision expected =
                -2. * (point.x() * direction.x() + point.y() * direction.y()) / direction.Perp2();
            Vec normal;
            SurfaceHitView<Precision> hit{&normal}, flag;
            const Precision distance = solid.DistanceToOut(point, direction);
            VECGEOM_ASSERT(std::abs(distance - expected) < 1.e-8 * scale);
            VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &hit) == distance);
            VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &flag) == distance);
            VECGEOM_ASSERT(hit.fLeftBehind == flag.fLeftBehind);
            VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-12 && normal.Dot(direction) > 0.);
            VECGEOM_ASSERT(solid.Inside(point + distance * direction) == EInside::kSurface);
            for (Precision offset : {-.75, -.5, -.25, 0., .25, .5, .75}) {
              const Vec bandPoint          = point + Vec(0., 0., offset * kTolerance);
              const Precision bandDistance = solid.DistanceToOut(bandPoint, direction);
              VECGEOM_ASSERT(std::abs(bandDistance - expected) < 1.e-8 * scale);
              VECGEOM_ASSERT(solid.Inside(bandPoint + bandDistance * direction) == EInside::kSurface);
            }
          }
          // An exactly horizontal ray along the step face never leaves the band: it exits here.
          VECGEOM_ASSERT(std::abs(solid.DistanceToOut(point, radial)) < kTolerance);
          const Vec stepPoint = 236. * scale * radial + Vec(0., 0., point.z());
          const Vec outward(0., 0., mirrored ? -1. : 1.);
          VECGEOM_ASSERT(std::abs(solid.DistanceToOut(stepPoint, outward)) < kTolerance);
          VECGEOM_ASSERT(std::abs(solid.DistanceToIn(stepPoint + scale * outward, -outward) - scale) < 1.e-8 * scale);
        }
      }
    }
  }
}

// A positive cap candidate must still be compared with the radial exit.
void TestStepFaceExit()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (bool mirrored : {false, true})
      for (bool innerStep : {false, true})
        for (Precision span : {kTwoPi, 1.9 * kPi}) {
          Precision r[] = {0., 264., 239., 239., 234., 234., 0.};
          Precision z[] = {0., 0., 177.884243059605211, 740., 740., 790., 790.};
          if (innerStep) {
            const Precision innerR[] = {100., 264., 264., 239., 239., 234., 200.};
            const Precision innerZ[] = {0., 0., 790., 790., 740., 740., 177.884243059605211};
            std::copy(innerR, innerR + 7, r);
            std::copy(innerZ, innerZ + 7, z);
          }
          for (int i = 0; i < 7; ++i) {
            r[i] *= scale;
            z[i] *= mirrored ? -scale : scale;
          }
          UnplacedGenericPolycone solid(0., span, 7, r, z);
          for (Precision phi : {.25, kPi / 2., 2.5}) {
            const Vec radial(std::cos(phi), std::sin(phi), 0.), tangent(-radial.y(), radial.x(), 0.);
            for (Precision offset : {-.75, -.25, 0., .25, .75})
              for (Precision dz :
                   {-1.e-3, -1.e-9, -1.e-12, -6.123233995736766e-17, 0., 6.123233995736766e-17, 1.e-12, 1.e-9, 1.e-3}) {
                const Precision sign = mirrored ? -1. : 1.;
                const Vec point      = 236. * scale * radial + Vec(0., 0., sign * (740. * scale + offset * kTolerance));
                const Vec direction =
                    ((innerStep ? 1. : -1.) * radial + (span < kTwoPi ? .1 : 0.) * tangent + Vec(0., 0., sign * dz))
                        .Unit();
                const Precision radius = (innerStep ? 264. : 239.) * scale;
                const Precision a = direction.Perp2(), b = point.x() * direction.x() + point.y() * direction.y();
                const Precision radialExit = (-b + std::sqrt(b * b - a * (point.Perp2() - radius * radius))) / a;
                Vec normal;
                SurfaceHitView<Precision> hit{&normal}, flag;
                const Precision distance = solid.DistanceToOut(point, direction);
                VECGEOM_ASSERT(distance >= 0. && distance <= radialExit + 1.e-8 * scale);
                VECGEOM_ASSERT(solid.Inside(point + distance * direction) == EInside::kSurface);
                VECGEOM_ASSERT(std::abs(solid.DistanceToOut(point, direction, kInfLength, &hit) - distance) <
                               kTolerance);
                VECGEOM_ASSERT(std::abs(solid.DistanceToOut(point, direction, kInfLength, &flag) - distance) <
                               kTolerance);
                VECGEOM_ASSERT(hit.fLeftBehind == flag.fLeftBehind);
                VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-12 && normal.Dot(direction) > 0.);
                if (std::abs(distance - radialExit) < 1.e-8 * scale) {
                  const Precision travel = 1.e-4 * scale;
                  const Vec outside      = point + (distance + travel) * direction;
                  VECGEOM_ASSERT(solid.Inside(outside) == EInside::kOutside);
                  const Precision entry = solid.DistanceToIn(outside, -direction);
                  VECGEOM_ASSERT(entry >= 0. && entry < kInfLength);
                  VECGEOM_ASSERT(solid.Inside(outside - entry * direction) == EInside::kSurface);
                }
              }
            const Vec point = 236. * scale * radial + Vec(0., 0., (mirrored ? -740. : 740.) * scale);
            const Vec outward(0., 0., mirrored ? -1. : 1.);
            VECGEOM_ASSERT(solid.DistanceToOut(point, outward) < kTolerance);
            VECGEOM_ASSERT(std::abs(solid.DistanceToIn(point + scale * outward, -outward) - scale) < 1.e-8 * scale);
          }
        }
}

template <class GenericPolycone_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestGenericPolycone()
{
  {
    const Precision r[] = {5., 20., 20., 30., 30., 5.};
    const Precision z[] = {-20., -20., 0., 0., 20., 20.};
    for (Precision span : {Precision(2.), Precision(3.5)}) {
      vecgeom::UnplacedGenericPolycone sector(.2, span, 6, r, z);
      {
        const Vec_t radial(std::cos(1.2), std::sin(1.2), 0.);
        const Vec_t direction(radial.x(), radial.y(), -1.);
        // A tolerance-sized exit at the recessed step can land just beyond
        // both strict faces. It still needs an outward unit normal.
        const Vec_t hitPoint = (20. + .5 * kTolerance) * radial + Vec_t(0., 0., -.5 * kTolerance);
        Vec_t normal;
        vecgeom::SurfaceHitView<Precision> hit{&normal};
        vecgeom::GenericPolyconeImplementation::SetSupportingExitHit(sector.GetStruct(), 0, 0, hitPoint, direction,
                                                                     &hit);
        VECGEOM_ASSERT(!hit.fLeftBehind);
        VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
        VECGEOM_ASSERT(normal.Dot(direction) > 0.);
      }
      const Vec_t point = span == 2. ? Vec_t(15.811726781019484, 12.477303067238521, -2.e-9)
                                     : Vec_t(-20.167174844764599, .31311455587948905, -2.e-9);
      const Vec_t direction(span == 2. ? -1. : 1., 0., 1.e-8);
      // The cylindrical side is reached before the adjacent section plane.
      const Precision expected = std::abs(point.x()) - std::sqrt(400. - point.y() * point.y());
      const Precision entry    = sector.DistanceToIn(point, direction);
      VECGEOM_ASSERT(std::abs(entry - expected) < kTolerance);
      const Vec_t innerPoint(2.0595399579978668, 4.5561283346072674, -.096739497465009094);
      const Vec_t innerDirection(-4.1190790722023871e-6, -9.1122548025691419e-6, .99999999995);
      const Precision innerExit = (innerPoint.Perp() - 5.) / innerDirection.Perp();
      // The inner cylinder continues through the sector's internal z seam.
      VECGEOM_ASSERT(std::abs(sector.DistanceToOut(innerPoint, innerDirection) - innerExit) < kTolerance);
    }
  }
  {
    const Precision r[] = {10., 20., 40., 15., 45., 18., 50., 10.};
    const Precision z[] = {-140., -120., -60., -20., 10., 40., 80., 140.};
    vecgeom::UnplacedGenericPolycone zigzag(0., vecgeom::kTwoPi, 8, r, z);
    const Vec_t point(9.9439693223555405, -1.057106482835054, -140.000000032);
    const Precision entry = zigzag.DistanceToIn(point, Vec_t(0., 0., 1.));
    // A primitive surface band cannot admit a start below the full solid's cap.
    VECGEOM_ASSERT(entry > kTolerance && entry < vecgeom::kConeTolerance);
    VECGEOM_ASSERT(zigzag.DistanceToIn(point, Vec_t(0., 0., -1.)) == kInfLength);
    VECGEOM_ASSERT(zigzag.DistanceToIn(point, Vec_t(1., 0., 0.)) == kInfLength);
    VECGEOM_ASSERT(std::abs(zigzag.DistanceToIn(Vec_t(11., 0., point.z()), Vec_t(0., 0., 1.)) -
                            (2. - 140. - point.z())) < kTolerance);
    const Vec_t nearSide(10. + .5 * vecgeom::kConeTolerance, 0., point.z());
    VECGEOM_ASSERT(std::abs(zigzag.DistanceToIn(nearSide, Vec_t(0., 0., 1.)) -
                            (2. * (nearSide.x() - 10.) - 140. - point.z())) < kTolerance);
  }
  // A steep section's normal-distance band cannot extend past its finite radial rim.
  for (bool inner : {false, true})
    for (Precision span : {vecgeom::kTwoPi, 1.9 * vecgeom::kPi}) {
      const Precision r[] = {inner ? 344. : 0., inner ? 600. : 344., inner ? 600. : 458.1, inner ? 458.1 : 0.};
      const Precision z[] = {0., 0., .01, .01};
      vecgeom::UnplacedGenericPolycone solid(0., span, 4, r, z);
      for (Precision offset : {-.75, -.25, 0., .25, .75}) {
        const Vec_t point =
            inner ? Vec_t(344. - 1.e-6, 0., -offset * kTolerance) : Vec_t(458.1 + 1.e-6, 0., .01 + offset * kTolerance);
        VECGEOM_ASSERT(solid.Inside(point) == vecgeom::EInside::kOutside);
        VECGEOM_ASSERT(!solid.Contains(point));
        VECGEOM_ASSERT(solid.SafetyToIn(point) > .99e-6);
        VECGEOM_ASSERT(solid.SafetyToOut(point) < 0.);
        const Vec_t direction(inner ? 1. : -1., 0., 0.);
        VECGEOM_ASSERT(solid.DistanceToOut(point, direction) < 0.);
        const Precision entry = solid.DistanceToIn(point, direction);
        VECGEOM_ASSERT(entry > kTolerance);
        if (entry < kInfLength) VECGEOM_ASSERT(solid.Inside(point + entry * direction) == vecgeom::EInside::kSurface);
      }
    }
  {
    const Precision r[] = {1., 5., 3., 4., 9., 9., 3., 3., 2., 1.};
    const Precision z[] = {0., 1., 2., 3., 0., 5., 4., 3., 2., 1.};
    vecgeom::UnplacedGenericPolycone irregular(0., vecgeom::kTwoPi, 10, r, z);
    // At closing vertices the ray can enter the cap half-space while leaving a conical face.
    const Vec_t vertexPoints[]     = {Vec_t(-3.2871271089708474, 8.3782334277262152, 5.),
                                      Vec_t(.99198040946173316, -.12639172142245761, 0.)};
    const Vec_t vertexDirections[] = {Vec_t(.68433725202027473, -.72865564171402974, -.027266853424159469),
                                      Vec_t(.56971204799961994, .81581687897318267, .099352918158120765)};
    for (int i = 0; i < 2; ++i) {
      const Vec_t direction      = vertexDirections[i].Unit();
      const Vec_t radial         = Vec_t(vertexPoints[i].x(), vertexPoints[i].y(), 0.).Unit();
      const Vec_t expectedNormal = (i == 0 ? -radial + Vec_t(0., 0., 6.) : radial - Vec_t(0., 0., 4.)).Unit();
      Vec_t normal;
      vecgeom::SurfaceHitView<Precision> normalHit{&normal}, flagHit;
      const Precision plainDistance = irregular.DistanceToOut(vertexPoints[i], direction);
      VECGEOM_ASSERT(plainDistance == 0.);
      VECGEOM_ASSERT(irregular.DistanceToOut(vertexPoints[i], direction, kInfLength, &normalHit) == plainDistance);
      VECGEOM_ASSERT(irregular.DistanceToOut(vertexPoints[i], direction, kInfLength, &flagHit) == plainDistance);
      VECGEOM_ASSERT(ApproxEqual(normal, expectedNormal));
      VECGEOM_ASSERT(normal.Dot(direction) > 0.);
      VECGEOM_ASSERT(!normalHit.fLeftBehind && !flagHit.fLeftBehind);
      VECGEOM_ASSERT(irregular.Inside(vertexPoints[i] + 1.e-5 * direction) == vecgeom::EInside::kOutside);
    }
    const Vec_t point(-8.0895032044053305, 3.944606377563789, 1.904241196339);
    const Vec_t direction(-8.9883379160074004e-6, 4.3828964735279533e-6, .99999999995);
    // The radial exit remains ahead after crossing the artificial z=2 seam.
    const Precision expected = (9. - point.Perp()) / direction.Perp();
    Vec_t normal;
    vecgeom::SurfaceHitView<Precision> hit;
    hit.fNormal          = &normal;
    const Precision exit = irregular.DistanceToOut(point, direction, kInfLength, &hit);
    VECGEOM_ASSERT(std::abs(exit - expected) < kTolerance);
    VECGEOM_ASSERT(exit == irregular.DistanceToOut(point, direction));
    VECGEOM_ASSERT(hit.fLeftBehind && ApproxEqual(normal, Vec_t(point.x(), point.y(), 0.).Unit()));
    VECGEOM_ASSERT(irregular.Inside(point + (exit - .02) * direction) == vecgeom::EInside::kInside);
    VECGEOM_ASSERT(irregular.Inside(point + (exit + .02) * direction) == vecgeom::EInside::kOutside);
    const Vec_t innerPoint(.98170714403259818, .19040255081381707, .90264147070774081);
    const Vec_t innerDirection(-9.8170613871642704e-6, -1.9040235583228464e-6, .99999999995000011);
    const Precision capTravel     = (1. - innerPoint.z()) / innerDirection.z();
    const Precision innerExpected = (innerPoint.Perp() - innerPoint.z()) / (innerDirection.z() + innerDirection.Perp());
    VECGEOM_ASSERT(innerExpected > capTravel);
    VECGEOM_ASSERT(std::abs(irregular.DistanceToOut(innerPoint, innerDirection) - innerExpected) < kTolerance);
    // Moving closer to a thin closing ring must retain the remaining side entry.
    const Vec_t translated(.9301022439850658, .36729971567302838, 5.3460043134609269e-9);
    const Precision remaining = std::sqrt(1. - translated.x() * translated.x()) - translated.y();
    VECGEOM_ASSERT(std::abs(irregular.DistanceToIn(translated, Vec_t(0., 1., 1.e-8)) - remaining) < kTolerance);
    const Vec_t taperPoint(3.1579874079376729, -.010228317239946657, .53950204851498818);
    const Vec_t taperDirection(.97014281817564485, .00019638334149792684, .2425342734044017);
    const Precision toSeam = (1. - taperPoint.z()) / taperDirection.z();
    const Vec_t seam       = taperPoint + toSeam * taperDirection;
    const Precision a      = taperDirection.Perp2() - 4. * taperDirection.z() * taperDirection.z();
    const Precision b      = seam.x() * taperDirection.x() + seam.y() * taperDirection.y() + 10. * taperDirection.z();
    const Precision c      = seam.Perp2() - 25.;
    const Precision taperExpected = toSeam + c / (-b - std::sqrt(b * b - a * c));
    // A taper change can leave a short real exit beyond the internal seam.
    VECGEOM_ASSERT(taperExpected > toSeam + kTolerance);
    VECGEOM_ASSERT(std::abs(irregular.DistanceToOut(taperPoint, taperDirection) - taperExpected) < kTolerance);
  }
  /*
   * Add the required unit test
   *
   */

  {
    // This RZ vertex splits one smooth inner cone into two sections. Their
    // artificial z caps must not contribute to the full solid's normal.
    Precision seamR[] = {1., 5., 3., 4., 9., 9., 3., 3., 2., 1.};
    Precision seamZ[] = {0., 1., 2., 3., 0., 5., 4., 3., 2., 1.};
    for (int winding = 0; winding < 2; ++winding) {
      for (Precision span : {vecgeom::kTwoPi, Precision(2.), Precision(3.5)}) {
        const Precision start = 0.2;
        GenericPolycone_t seam("SmoothSeam", start, span, 10, seamR, seamZ);
        for (Precision phi : {start, start + Precision(0.5) * span, start + span}) {
          const Vec_t radial(std::cos(phi), std::sin(phi), 0.);
          Vec_t expected = (-radial + Vec_t(0., 0., 1.)).Unit();
          if (span < vecgeom::kTwoPi) {
            if (phi == start) expected += Vec_t(std::sin(phi), -std::cos(phi), 0.);
            if (phi == start + span) expected += Vec_t(-std::sin(phi), std::cos(phi), 0.);
          }
          // Also approach the artificial seam from both sections while staying
          // on the smooth cone. Its split must not double-weight a phi edge.
          for (Precision offset : {-0.25 * kTolerance, 0., 0.25 * kTolerance}) {
            Vec_t normal;
            VECGEOM_ASSERT(
                seam.GetUnplacedVolume()->Normal((2. + offset) * radial + Vec_t(0., 0., 2. + offset), normal));
            VECGEOM_ASSERT(ApproxEqual(normal, expected.Unit()));
          }
        }
      }
      for (Precision scale : {Precision(1.e-3), Precision(1.e6)}) {
        Precision scaledR[10], scaledZ[10];
        const Precision shift = 10. * scale;
        for (int i = 0; i < 10; ++i) {
          scaledR[i] = scale * seamR[i];
          scaledZ[i] = scale * seamZ[i] + shift;
        }
        GenericPolycone_t scaled("ScaledSeam", 0., vecgeom::kTwoPi, 10, scaledR, scaledZ);
        Vec_t normal;
        VECGEOM_ASSERT(scaled.GetUnplacedVolume()->Normal(Vec_t(2. * scale, 0., 2. * scale + shift), normal));
        VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1., 0., 1.).Unit()));
      }
      std::reverse(seamR, seamR + 10);
      std::reverse(seamZ, seamZ + 10);
    }
  }

  {
    // The rotation axis is interior for full phi, but belongs to both phi
    // faces for a sector. It is never an additional revolved lateral face.
    Precision axisR[] = {0., 4., 4., 4., 0., 0.};
    Precision axisZ[] = {-1., -1., 0., 1., 1., 0.};
    GenericPolycone_t full("AxisSeam", 0., vecgeom::kTwoPi, 6, axisR, axisZ);
    GenericPolycone_t sector("AxisSeamSector", 0., vecgeom::kHalfPi, 6, axisR, axisZ);
    Vec_t normal;
    VECGEOM_ASSERT(!full.GetUnplacedVolume()->Normal(Vec_t(0., 0., 0.), normal));
    VECGEOM_ASSERT(sector.GetUnplacedVolume()->Normal(Vec_t(0., 0., 0.), normal));
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1., -1., 0.).Unit()));
  }

  /* Creating a test Simple GenericPolycone by rotating the following contour
   *       ------------------------
   *       |                      |
   *       | /------------------\ |
   *       |/                    \|
   */

  bool verbose       = true;
  Precision startPhi = 0., deltaPhi = 2. * M_PI; /// 3.;
  constexpr int numRz = 6;
  Precision r[numRz]  = {1., 2., 4., 5., 5., 1.};
  Precision z[numRz]  = {1., 2., 2., 1., 3., 3.};
  GenericPolycone_t Simple("GenericPolycone", startPhi, deltaPhi, numRz, r, z);
  {
    Vec_t normal;
    auto const *solid = Simple.GetUnplacedVolume();
    VECGEOM_ASSERT(solid->Normal(Vec_t(1., 0., 2.), normal));
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1., 0., 0.)));
    VECGEOM_ASSERT(solid->Normal(Vec_t(3., 0., 2.), normal));
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., -1.)));
    VECGEOM_ASSERT(solid->Normal(Vec_t(2., 0., 2.), normal));
    VECGEOM_ASSERT(ApproxEqual(normal, (Vec_t(1., 0., -1.).Unit() + Vec_t(0., 0., -1.)).Unit()));
    // A shared section cap in material is not a surface of the union.
    VECGEOM_ASSERT(!solid->Normal(Vec_t(1.5, 0., 2.), normal));
    VECGEOM_ASSERT(!solid->Normal(Vec_t(6., 0., 2.), normal));
    GenericPolycone_t partial("SeamPhi", 0., 2., numRz, r, z);
    VECGEOM_ASSERT(partial.GetUnplacedVolume()->Normal(Vec_t(1.5, 0., 2.), normal));
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., -1., 0.)));
    VECGEOM_ASSERT(partial.GetUnplacedVolume()->Normal(Vec_t(2., 0., 2.), normal));
    VECGEOM_ASSERT(ApproxEqual(normal, (Vec_t(1., 0., -1.).Unit() + Vec_t(0., 0., -1.) + Vec_t(0., -1., 0.)).Unit()));
    VECGEOM_ASSERT(!partial.GetUnplacedVolume()->Normal(Vec_t(0., -1.5, 2.), normal));
  }
  Vec_t aMin, aMax;
  Simple.GetUnplacedVolume()->Extent(aMin, aMax);
  std::cout << "Extent : " << aMin << " : " << aMax << std::endl;

  std::cout << "Capacity : " << Simple.GetUnplacedVolume()->Capacity() << std::endl;
  std::cout << "SurfaceArea : " << Simple.GetUnplacedVolume()->SurfaceArea() << std::endl;

  VECGEOM_ASSERT(Simple.Inside(Vec_t(2., 0., 2.5)) == vecgeom::EInside::kInside);
  // std::cout << "Location of Inside point (2.,0.,2.5) using Contains : " << Simple.Contains(Vec_t(2., 0., 2.5))
  //        << std::endl;
  VECGEOM_ASSERT(Simple.Contains(Vec_t(2., 0., 2.5)));

  VECGEOM_ASSERT(Simple.Inside(Vec_t(1.5, 0., 1.9999)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(4.5, 0., 1.9999)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(2.1, 0., 1.9999)) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(5.1, 0., 1.9999)) == vecgeom::EInside::kOutside);

  // std::cout << "Location using Contains : " << Simple.Contains(Vec_t(5.1, 0., 1.9999)) << std::endl;
  VECGEOM_ASSERT(!Simple.Contains(Vec_t(5.1, 0., 1.9999)));
  VECGEOM_ASSERT(Simple.Inside(Vec_t(2., 0., 3.)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(5., 0., 2.1)) == vecgeom::EInside::kSurface);

  std::cout << "Surface Point (1.,0.,2.) : Location of point which is on edge of both Cones Sections : "
            << Simple.Inside(Vec_t(1., 0., 2.)) << std::endl;
  VECGEOM_ASSERT(Simple.Inside(Vec_t(1., 0., 2.)) == vecgeom::EInside::kSurface);
  std::cout << "Surface Point (5.,0.,2.) : Location of point which is on edge of both Cones Sections : "
            << Simple.Inside(Vec_t(5., 0., 2.)) << std::endl;
  VECGEOM_ASSERT(Simple.Inside(Vec_t(5., 0., 2.)) == vecgeom::EInside::kSurface);

  // Corner Point
  VECGEOM_ASSERT(Simple.Inside(Vec_t(1., 0., 1.)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(5., 0., 1.)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(1., 0., 3.)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(Vec_t(5., 0., 3.)) == vecgeom::EInside::kSurface);

  {
    GenericPolycone_t partialPhi("GenericPolyconePartialPhi", startPhi, vecgeom::kPi / 2., numRz, r, z);
    const Vec_t phiOutsideSharedZ(-3., -3., 2.);
    VECGEOM_ASSERT(partialPhi.Inside(phiOutsideSharedZ) == vecgeom::EInside::kOutside);
    VECGEOM_ASSERT(partialPhi.DistanceToIn(phiOutsideSharedZ, Vec_t(-1., 0., 0.)) == kInfLength);
  }

  for (int i = 0; i < 1000; ++i) {
    // Direct sampling must not expose section-local z caps hidden by adjacent
    // sections as full generic-polycone surface points.
    const auto sample = Simple.GetUnplacedVolume()->SamplePointOnSurface();
    VECGEOM_ASSERT(Simple.GetUnplacedVolume()->Inside(sample) == vecgeom::EInside::kSurface);
  }

  // DistanceToIn tests
  VECGEOM_ASSERT(Simple.DistanceToIn(Vec_t(3., 0., 1.5), Vec_t(0., 0., 1.)) == 0.5);

  Vec_t outPt1(8., 0., 1.5);
  Vec_t dir(-1., 0., 0.);
  Precision Dist = Simple.DistanceToIn(outPt1, dir);
  // std::cout << std::setprecision(20) << "DistanceToIn of (8.,0.,1.5) : " << Dist << std::endl;
  VECGEOM_ASSERT(Dist == 3);
  VECGEOM_ASSERT(Simple.Inside(outPt1 + dir * Dist) == vecgeom::EInside::kSurface);

  Vec_t outPt2(3., 0., 0.);
  VECGEOM_ASSERT(Simple.Inside(outPt2) == vecgeom::EInside::kOutside);
  Vec_t dir2(Vec_t(4., 0., 2) - outPt2);
  // dir /= dir.Mag();//.Normalize();
  dir2.Normalize();
  Dist = Simple.DistanceToIn(outPt2, dir2);
  if (verbose) {
    std::cout << "Distance : " << Dist << std::endl;
    std::cout << "Moved Point : " << (outPt2 + dir2 * Dist) << std::endl;
    std::cout << "Location of Moved point which is actually a corner point and again having a common edge of both "
                 "Cones Sections  : "
              << Simple.Inside(outPt2 + dir2 * Dist) << std::endl;
  }
  VECGEOM_ASSERT(Simple.Inside(outPt2 + dir2 * Dist) == vecgeom::EInside::kSurface);

  // DistanceToIn test for Inside points
  Dist = Simple.DistanceToIn(Vec_t(2., 0., 2.5), dir2);
  if (verbose) {
    std::cout << "DistanceToIn of inside Point (2.,0.,2.5) : (SHOULD BE NEGATIVE) : " << Dist << std::endl;
  }
  VECGEOM_ASSERT(Dist < 0.);

  Dist = Simple.DistanceToIn(Vec_t(1.5, 0., 1.99999), dir2);
  if (verbose) {
    std::cout << "DistanceToIn of inside Point (1.5,0.,1.99999) : (SHOULD BE NEGATIVE) : " << Dist << std::endl;
  }
  VECGEOM_ASSERT(Dist < 0.);

  Vec_t outPt3(6., 0., 5.);
  Vec_t dir3(Vec_t(5., 0., 3.) - outPt3);
  dir3.Normalize();
  Dist = Simple.DistanceToIn(outPt3, dir3);
  VECGEOM_ASSERT(Simple.Inside(outPt3 + dir3 * Dist) == vecgeom::EInside::kSurface);

  // DistanceToOut tests
  {
    const Precision r[] = {0., 10., 5., 0.}, z[] = {-10., -10., 0., 10.};
    vecgeom::UnplacedGenericPolycone tip(0., vecgeom::kTwoPi, 4, r, z);
    const Vec_t point(0., 0., 10.), direction(1., 0., 0.), sentinel(17., 19., 23.);
    VECGEOM_ASSERT(tip.Inside(point) == vecgeom::EInside::kSurface);
    Vec_t normal = sentinel;
    vecgeom::SurfaceHitView<Precision> hit;
    hit.fNormal = &normal;
    hit.SetLeftBehind(true);
    const Precision distance = tip.DistanceToOut(point, direction, kInfLength, &hit);
    VECGEOM_ASSERT(distance == tip.DistanceToOut(point, direction));
    // Do not qualify the section solver's missed tangent apex exit as a hit.
    if (distance == kInfLength) {
      VECGEOM_ASSERT(!hit.fLeftBehind);
      VECGEOM_ASSERT(normal == sentinel);
    } else {
      VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-12 && normal.z() > 0. && hit.fLeftBehind);
    }
  }
  {
    const Vec_t sentinel(17., 19., 23.);
    for (Precision radius : {0., 2., 8.}) {
      const Vec_t capPoint(radius, 0., 3.);
      Vec_t normal = sentinel;
      vecgeom::SurfaceHitView<Precision> hit;
      hit.fNormal = &normal;
      hit.SetLeftBehind(true);
      Simple.DistanceToOut(capPoint, Vec_t(0., 0., 1.), kInfLength, &hit);
      const bool onCap = Simple.Inside(capPoint) == vecgeom::EInside::kSurface;
      VECGEOM_ASSERT(hit.fLeftBehind == onCap);
      VECGEOM_ASSERT(normal == (onCap ? Vec_t(0., 0., 1.) : sentinel));
    }
    for (Precision radius : {0., 1., 5., 8.}) {
      const Vec_t capPoint(radius, 0., 1.);
      Vec_t normal = sentinel;
      vecgeom::SurfaceHitView<Precision> hit;
      hit.fNormal = &normal;
      hit.SetLeftBehind(true);
      Simple.DistanceToOut(capPoint, Vec_t(0., 0., -1.), kInfLength, &hit);
      const bool onCap = Simple.Inside(capPoint) == vecgeom::EInside::kSurface;
      VECGEOM_ASSERT(hit.fLeftBehind == onCap);
      VECGEOM_ASSERT(normal == (onCap ? Vec_t(0., 0., -1.) : sentinel));
    }
  }
  VECGEOM_ASSERT(Simple.DistanceToOut(Vec_t(3., 0., 2.5), Vec_t(0., 0., 1.)) == 0.5);
  VECGEOM_ASSERT(Simple.DistanceToOut(Vec_t(3., 0., 2.5), Vec_t(0., 0., -1.)) == 0.5);
  VECGEOM_ASSERT(Simple.DistanceToOut(Vec_t(5., 0., 2.5), Vec_t(1., 0., 0.)) == 0.);
  VECGEOM_ASSERT(Simple.DistanceToOut(Vec_t(5., 0., 2.5), Vec_t(-1., 0., 0.)) == 4.);
  VECGEOM_ASSERT(Simple.DistanceToOut(Vec_t(4.5, 0., 2.), Vec_t(0., 0., 1.)) == 1.);
  VECGEOM_ASSERT(Simple.DistanceToOut(Vec_t(4.5, 0., 1.9), Vec_t(0., 0., 1.)) == 1.1);
  {
    const Vec_t sharedZInside(4.5, 0., 2.);
    VECGEOM_ASSERT(Simple.Inside(sharedZInside) == vecgeom::EInside::kInside);
    VECGEOM_ASSERT(ApproxEqual(Simple.DistanceToOut(sharedZInside, Vec_t(1., 0., 0.)), Precision(0.5)));
    VECGEOM_ASSERT(ApproxEqual(Simple.DistanceToOut(sharedZInside, Vec_t(0., 0., 1.)), Precision(1.)));
    VECGEOM_ASSERT(ApproxEqual(Simple.SafetyToOut(sharedZInside), Precision(0.35355339059327379)));
    VECGEOM_ASSERT(Simple.DistanceToIn(sharedZInside, Vec_t(1., 0., 0.)) < 0.);
  }
  VECGEOM_ASSERT(Simple.DistanceToOut(outPt1, Vec_t(0., 0., 1.)) < 0.);
  VECGEOM_ASSERT(Simple.DistanceToOut(outPt2, Vec_t(0., 0., 1.)) < 0.);
  VECGEOM_ASSERT(Simple.DistanceToOut(outPt3, Vec_t(0., 0., 1.)) < 0.);
#if (0)
  {
    /* This block contains some test points which shows some mismatches and detected by
     * Benchmarker BEFORE application of THE FIXES IN THE CONE
     *
     * Now all their results are expected and matches with G4
     *
     * GenericPolycone as specified in jira issue 425
     */

    Precision sphi         = 0.;
    Precision dphi         = vecgeom::kTwoPi;
    const int numRZ1       = 10;
    Precision polycone_r[] = {1, 5, 3, 4, 9, 9, 3, 3, 2, 1};
    Precision polycone_z[] = {0, 1, 2, 3, 0, 5, 4, 3, 2, 1};
    auto poly2             = new GenericPolycone_t("GenericPoly", sphi, dphi, numRZ1, polycone_r, polycone_z);

    // Some mismatched point detected by Benchmarker before fixes of Cones
    Vec_t ptIn(1.342000296513003121390284, 7.419050450955836595312576, 0.8763312698342673456863849);
    Vec_t dir(0.2092127200968610933884406, 0.7654562532663932161725029, 0.6085283576671245420186551);
    Dist          = poly2->DistanceToOut(ptIn, dir);
    Vec_t MovedPt = (ptIn + Dist * dir);
    if (verbose) {
      std::cout << "Location : " << poly2->Inside(ptIn) << std::endl;
      std::cout << "Calculated DistToOut : " << Dist << std::endl;
      std::cout << "Geant4     DistToOut : " << Dist << std::endl;
      std::cout << "Moved POInt : " << MovedPt << std::endl;
      std::cout << "Radius of Moved Point : " << MovedPt.Perp() << std::endl;
      std::cout << "Location of Moved Point : " << poly2->Inside(MovedPt) << std::endl;
    }

    Vec_t safetyPt(2.53568647643333200392135, 7.381743158896469481078384, 0.9386758016241848467942077);
    std::cout << "location of SafetyPoint : " << poly2->Inside(safetyPt) << std::endl;
    std::cout << "SafetyToOut : " << poly2->SafetyToOut(safetyPt) << std::endl;

    // Safety Distance mismatch (for Surface points) detected by shapetester
    Vec_t safetyPt2(-8.992832946941797800377572, -0.3591054026977471558268462, 0.5);
    Vec_t dirSafetyPt2(0.0760655128324308066334325, -0.2131854768574358571786576, 0.9740461951132538542807993);
    std::cout << "location of SafetyPoint2 : " << poly2->Inside(safetyPt2) << std::endl;
    std::cout << "SafetyToIn Dist : " << poly2->SafetyToIn(safetyPt2) << std::endl;
    std::cout << "DistanceToIn Dist : " << poly2->DistanceToIn(safetyPt2, dirSafetyPt2) << std::endl;

    Vec_t safetyPt3(-6.28455157823346866052816, -6.442391799981537658936759, 0.1422521521363713237207094);
    Vec_t dirSafetyPt3(-0.04592037192788539501364653, 0.3504705316940292525451639, 0.9354473399695512059182079);
    std::cout << "location of SafetyPoint3 : " << poly2->Inside(safetyPt3) << std::endl;
    std::cout << "DistanceToOut Dist : " << poly2->DistanceToOut(safetyPt3, dirSafetyPt3) << std::endl;

    std::cout << "=========================================================" << std::endl;
    ptIn.Set(-42.046543375136415932047384558246, 2.876852248775723985829699813621, 41.956705401227381457829324062914);
    dir.Set(0.712814657374801763367599960475, -0.207692873805265298958744324409, -0.669894718894061602654232956411);

    Dist = poly2->DistanceToOut(ptIn, dir);
    std::cout << "Location of Actual point : " << poly2->Inside(ptIn) << std::endl;
    std::cout << "DistancetoOut : 		" << Dist << std::endl;
    std::cout << "Location of Moved point : " << poly2->Inside(ptIn + Dist * dir) << std::endl;
    std::cout << "Moved Point : 		" << (ptIn + Dist * dir) << std::endl;
    Dist = poly2->DistanceToIn(ptIn, dir);
    std::cout << "DistancetoIn : 		" << Dist << std::endl;
    std::cout << "Moved Point : 		" << (ptIn + Dist * dir) << std::endl;
    std::cout << "Radius of Moved Point : " << (ptIn + Dist * dir).Perp() << std::endl;
    std::cout << "Location of Moved point : " << poly2->Inside(ptIn + Dist * dir) << std::endl;

    std::cout << "===========================================================" << std::endl;

    ptIn.Set(10., 0., 4.895);
    Vec_t tempPt(0., 0., 0.);
    Vec_t dirtemp = tempPt - ptIn;
    dir           = dirtemp.Unit();

    std::cout << "Location of Actual point : " << poly2->Inside(ptIn) << std::endl;
    Dist = poly2->DistanceToIn(ptIn, dir);
    std::cout << "DistancetoIn : 		" << Dist << std::endl;
    std::cout << "Moved Point : 		" << (ptIn + Dist * dir) << std::endl;
    std::cout << "Radius of Moved Point : " << (ptIn + Dist * dir).Perp() << std::endl;
    std::cout << "Location of Moved point : " << poly2->Inside(ptIn + Dist * dir) << std::endl;

    std::cout << "===========================================================" << std::endl;
    Vec_t ptToIn(-29.402024989716856850918702548370, -28.599908958628695643255923641846,
                 -35.130380012379767151742271380499);
    Vec_t dirPtToIn(0.605765083102027368511244276306, 0.371690655275148829073117440203,
                    0.703487541379038683331259562692);
    Dist = poly2->DistanceToIn(ptToIn, dirPtToIn);
    std::cout << "DistancetoIn : 		" << Dist << std::endl;
    std::cout << "Moved Point : 		" << (ptToIn + Dist * dirPtToIn) << std::endl;
    std::cout << "Radius of Moved Point : " << (ptToIn + Dist * dirPtToIn).Perp() << std::endl;
    std::cout << "Location of Moved point : " << poly2->Inside(ptToIn + Dist * dirPtToIn) << std::endl;

    {
      std::cout << "\n======== Dissecting safetytoout ==================" << std::endl;
      Vec_t pt(-0.5731061999726463351834127, -8.981734202455164961520495, 0.3047303633861303540086851);
      Vec_t dir(-0.6122635507109631669564465, 0.3466338756867177739451336, -0.7106182524374172748693468);
      std::cout << pt << std::endl;
      std::cout << "Location : " << poly2->Inside(pt) << std::endl;
      Dist = poly2->DistanceToOut(pt, dir);
      std::cout << "DistanceToOut : " << Dist << std::endl;
      Dist = poly2->SafetyToOut(pt);
      std::cout << "SafetyToOut : " << Dist << std::endl;
    }
  }
#endif

  return true;
}

// Assert first crossings at both joins, including rays that traverse the inner hole.
void TestJoinFirstCrossing()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (bool mirrored : {false, true})
      for (bool hollow : {false, true})
        for (Precision span : {kTwoPi, 1.9 * kPi}) {
          Precision r[] = {0., 264., 239., 239., 234., 234., 0.};
          Precision z[] = {0., 0., 177.884243059605211, 740., 740., 790., 790.};
          r[0] = r[6] = hollow ? 100. : 0.;
          for (int i = 0; i < 7; ++i) {
            r[i] *= scale;
            z[i] *= mirrored ? -scale : scale;
          }
          UnplacedGenericPolycone solid(0., span, 7, r, z);
          for (Precision plane : {177.884243059605211, 740.})
            for (Precision phi : {.25, kPi / 2., 2.5}) {
              const Vec radial(std::cos(phi), std::sin(phi), 0.);
              for (Precision offset : {-1.25, -.75, -.25, 0., .25, .75, 1.25})
                for (Precision vz :
                     {-1.e-12, -1.e-16, -6.123233995736766e-17, 0., 6.123233995736766e-17, 1.e-16, 1.e-12}) {
                  const Precision sign = mirrored ? -1. : 1.;
                  const Vec direction  = (-radial + Vec(0., 0., sign * vz)).Unit();
                  const Vec zPoint(0., 0., sign * (plane * scale + offset * kTolerance));
                  const Vec outside     = 300. * scale * radial + zPoint;
                  const Precision entry = solid.DistanceToIn(outside, direction);
                  const Precision first = 61. * scale, last = (plane == 740. ? 66. : 61.) * scale;
                  VECGEOM_ASSERT(entry >= first - 8. * kTolerance && entry <= last + 8. * kTolerance);
                  VECGEOM_ASSERT(solid.Inside(outside + entry * direction) == EInside::kSurface);
                  for (Precision fraction : {.25, .5, .75})
                    VECGEOM_ASSERT(solid.Inside(outside + fraction * entry * direction) != EInside::kInside);
                  if (!hollow) continue;
                  const Vec point          = 186. * scale * radial + zPoint;
                  const Precision distance = solid.DistanceToOut(point, direction);
                  VECGEOM_ASSERT(std::abs(distance - 86. * scale) < 8. * kTolerance);
                  VECGEOM_ASSERT(solid.Inside(point + distance * direction) == EInside::kSurface);
                  for (Precision fraction : {.25, .5, .75})
                    VECGEOM_ASSERT(solid.Inside(point + fraction * distance * direction) != EInside::kOutside);
                  const Vec hole = point + (distance + scale) * direction;
                  VECGEOM_ASSERT(solid.Inside(hole) == EInside::kOutside);
                  const Precision reverse = solid.DistanceToIn(hole, -direction);
                  VECGEOM_ASSERT(std::abs(reverse - scale) < 8. * kTolerance);
                  VECGEOM_ASSERT(solid.Inside(hole - reverse * direction) == EInside::kSurface);
                }
            }
        }
}

// Grazing rays from the step-face band must enter at the upper section's wall, not at the plane crossing.
void TestStepFaceBandEntry()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (Precision sign : {-1., 1.}) {
      Precision r[] = {0., 264., 239., 239., 234., 234., 0.};
      Precision z[] = {0., 0., 177.884243059605211, 740., 740., 790., 790.};
      for (int i = 0; i < 7; ++i) {
        r[i] *= scale;
        z[i] *= sign * scale;
      }
      UnplacedGenericPolycone solid(0., kTwoPi, 7, r, z);
      const Vec radial(std::cos(.25), std::sin(.25), 0.);
      for (Precision offset : {-.95, -.5, 0., .5, .95})
        for (Precision vz : {0., 6.123233995736766e-17, 1.e-12, 1.e-10, 1.e-9}) {
          const Vec point       = 234.5 * scale * radial + Vec(0., 0., sign * (740. * scale + offset * kTolerance));
          const Vec direction   = (-radial + Vec(0., 0., sign * vz)).Unit();
          const Precision entry = solid.DistanceToIn(point, direction);
          VECGEOM_ASSERT(std::abs(entry - .5 * scale) < 8. * kTolerance);
          VECGEOM_ASSERT(solid.Inside(point + entry * direction) == EInside::kSurface);
        }
    }
}

// A shared plane is internal only away from walls and phi faces.
void TestSharedPlaneSurfaces()
{
  using Vec            = vecgeom::Vector3D<Precision>;
  const Precision r1[] = {1., 5., 3., 4., 9., 9., 3., 3., 2., 1.}, z1[] = {0., 1., 2., 3., 0., 5., 4., 3., 2., 1.};
  const Precision r2[] = {5., 20., 20., 30., 30., 5.}, z2[] = {-20., -20., 0., 0., 20., 20.};
  const auto expectExit0 = [](vecgeom::UnplacedGenericPolycone const &solid, Vec const &p, Vec const &v) {
    VECGEOM_ASSERT(solid.Inside(p) == vecgeom::EInside::kSurface);
    VECGEOM_ASSERT(std::abs(solid.DistanceToOut(p, v)) < vecgeom::kTolerance);
    VECGEOM_ASSERT(solid.DistanceToIn(p, v) >= 0.);
  };
  vecgeom::UnplacedGenericPolycone irregular(0., vecgeom::kTwoPi, 10, r1, z1);
  vecgeom::UnplacedGenericPolycone narrow(.2, 2., 6, r2, z2);
  vecgeom::UnplacedGenericPolycone wide(.2, 3.5, 6, r2, z2);
  expectExit0(irregular, Vec(-1.5448935074917411, 2.5716345136561136, 4.),
              Vec(-5.1496450188737328e-09, 8.5721150353684009e-09, 1.));
  expectExit0(narrow, Vec(18.150594307478588, 3.6793076165724941, 0.), Vec(0., -1., 0.));
  expectExit0(wide, Vec(-12.847732098470816, -8.0264031832442377, -8.8817841970012523e-16),
              Vec(3.2443106701808625e-17, -5.1931149459545998e-17, -1.));
}

// Preserve initial material and reject cap contacts with no physical continuation.
void TestBandEntries()
{
  using namespace vecgeom;
  using Vec           = Vector3D<Precision>;
  using K             = GenericPolyconeImplementation;
  const Precision r[] = {5., 20., 20., 30., 30., 5.}, z[] = {-20., -20., 0., 0., 20., 20.};
  UnplacedGenericPolycone wide(.2, 3.5, 6, r, z);
  const Vec p(-4.2817750100711134, 13.228275322797662, -20.000000031999999), v(0., -1., 2.e-9);
  Precision entry, exit;
  for (const auto &point : {p, p + 7.9999997737445475 * v}) {
    K::DistanceToIn(wide.GetStruct(), point, v, kInfLength, entry);
    VECGEOM_ASSERT(entry == kInfLength);
  }
  const Vec step(-4.4534395161681353, 25.818286752276094, .25 * kTolerance), flat(0., -1., 0.);
  K::DistanceToIn(wide.GetStruct(), step, flat, kInfLength, entry);
  K::DistanceToOut(wide.GetStruct(), step, flat, kInfLength, exit);
  const Precision firstWall = step.y() - Sqrt(20. * 20. - step.x() * step.x());
  VECGEOM_ASSERT((entry == 0. || Abs(entry - firstWall) < kTolerance) && exit > 23. && exit < 24.);

  const Precision missR[] = {2., 3., 3., 1., 2.}, missZ[] = {-1., -1., 1., 1., 0.};
  UnplacedGenericPolycone miss(0., kTwoPi, 5, missR, missZ);
  for (Precision pz : {-.25 * kTolerance, .5}) {
    K::DistanceToIn(miss.GetStruct(), Vec(1. - .25 * kTolerance, 0., pz), Vec(0., 0., 1.), kInfLength, entry);
    VECGEOM_ASSERT(entry == kInfLength);
  }
  const Precision zr[] = {10., 20., 40., 15., 45., 18., 50., 10.};
  const Precision zz[] = {-140., -120., -60., -20., 10., 40., 80., 140.};
  UnplacedGenericPolycone zigzag(0., kTwoPi, 8, zr, zz);
  for (Precision sign : {-1., 1.}) {
    const Vec point(2.136169601757282, -9.769174961711359, sign * (140. - 1.25 * kTolerance));
    K::DistanceToIn(zigzag.GetStruct(), point, flat, kInfLength, entry);
    K::DistanceToOut(zigzag.GetStruct(), point, flat, kInfLength, exit);
    VECGEOM_ASSERT(exit >= 0. && exit < kInfLength && (entry > kTolerance || exit > kTolerance));
  }
  const Vec seam(9.9465945975393417, -1.0321123544465374, 80.);
  const Vec boreDirection(-9.9465945975393422e-17, 1.0321123544465374e-17, -1.);
  K::DistanceToIn(zigzag.GetStruct(), seam, boreDirection, kInfLength, entry);
  VECGEOM_ASSERT(entry == kInfLength);
}

int main(int argc, char *argv[])
{
  TestBandEntries();
  TestSharedPlaneSurfaces();
  TestGrazingStepExit();
  TestJoinFirstCrossing();
  TestStepFaceBandEntry();
  TestStepFaceExit();
  VECGEOM_ASSERT(TestGenericPolycone<vecgeom::SimpleGenericPolycone>());
  std::cout << "VecGeomGenericPolycone passed\n";

  return 0;
}
