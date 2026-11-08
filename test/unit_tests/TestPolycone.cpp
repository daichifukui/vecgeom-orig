//
// File:    TestPolycone.cpp
// Purpose: Unit tests for the polycone
//

//.. ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/GenericPolycone.h"
#include "VecGeom/volumes/Polycone.h"
#include "VecGeom/volumes/Cone.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "ApproxEqual.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include "VecGeom/management/GeoManager.h"

using namespace vecgeom;

// Nonzero z motion selects the forward side of a shared plane even at grazing incidence.
void TestGrazingStepExit()
{
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.}) {
    for (bool mirrored : {false, true}) {
      const Precision z[]     = {scale * (mirrored ? -790. : 0.), scale * (mirrored ? -740. : 177.884243059605211),
                                 scale * (mirrored ? -740. : 740.), scale * (mirrored ? -177.884243059605211 : 740.),
                                 scale * (mirrored ? 0. : 790.)};
      const Precision inner[] = {0., 0., 0., 0., 0.};
      const Precision outer[] = {scale * (mirrored ? 234. : 264.), scale * (mirrored ? 234. : 239.), 239. * scale,
                                 scale * (mirrored ? 239. : 234.), scale * (mirrored ? 264. : 234.)};
      for (Precision span : {kTwoPi, 1.9 * kPi}) {
        GenericUnplacedPolycone solid(0., span, 5, z, inner, outer);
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
          Precision z[]     = {0., 177.884243059605211, 740., 740., 790.};
          Precision inner[] = {100., 200., 234., 239., 239.};
          Precision outer[] = {264., 239., 239., 234., 234.};
          for (int i = 0; i < 5; ++i) {
            z[i] *= mirrored ? -scale : scale;
            inner[i] = innerStep ? inner[i] * scale : 0.;
            outer[i] = (innerStep ? 264. : outer[i]) * scale;
          }
          if (mirrored) {
            std::reverse(z, z + 5);
            std::reverse(inner, inner + 5);
            std::reverse(outer, outer + 5);
          }
          GenericUnplacedPolycone solid(0., span, 5, z, inner, outer);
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

template <class Polycone_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestPolycone()
{
  {
    // Starts inside the full kTolerance band of a cap, moving inward, enter at zero distance.
    const Precision z[] = {-20., 30.}, inner[] = {0., 0.}, outer[] = {10., 20.};
    Polycone_t capped("cap-band", 0., kTwoPi, 2, z, inner, outer);
    for (Precision depth : {Precision(.2), Precision(.6), Precision(.9)}) {
      const Vec_t bottom(0., 8., -20. + depth * kTolerance), top(0., 8., 30. - depth * kTolerance);
      VECGEOM_ASSERT(capped.Inside(bottom) == EInside::kSurface && capped.Inside(top) == EInside::kSurface);
      for (Precision dz : {Precision(1.), Precision(.3), Precision(.01)}) {
        VECGEOM_ASSERT(capped.DistanceToIn(bottom, Vec_t(0., std::sqrt(1. - dz * dz), dz)) == 0.);
        VECGEOM_ASSERT(capped.DistanceToIn(top, Vec_t(0., -std::sqrt(1. - dz * dz), -dz)) == 0.);
      }
    }
  }
  // A steep section's normal-distance band cannot extend past its finite radial rim.
  for (bool inner : {false, true})
    for (Precision span : {vecgeom::kTwoPi, 1.9 * vecgeom::kPi}) {
      const Precision z[] = {0., .01}, increasing[] = {344., 458.1}, constant[] = {600., 600.}, zero[] = {0., 0.};
      GenericUnplacedPolycone solid(0., span, 2, z, inner ? increasing : zero, inner ? constant : increasing);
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
    // A distant axial start must enter the thin sloped section before the next cap.
    const Precision z[]     = {-100., -5., -4.999, 40., 40.001, 100.};
    const Precision inner[] = {0., 0., 0., 0., 0., 0.};
    const Precision outer[] = {30., 30., 50., 50., 20., 20.};
    GenericUnplacedPolycone thinSections(0., kTwoPi, 6, z, inner, outer);
    const Vec_t point(-3.4545206363147112, -29.800443522583123, -94.143285842008922);
    const Vec_t axial(0., 0., 1.);
    const Precision expected = -5. - point.z() + (point.Perp() - 30.) * .001 / 20.;
    VECGEOM_ASSERT(thinSections.Inside(point) == EInside::kOutside);
    const Precision entry = thinSections.DistanceToIn(point, axial);
    VECGEOM_ASSERT(std::abs(entry - expected) < kTolerance);
    VECGEOM_ASSERT(thinSections.Inside(point + (entry - 1.e-5) * axial) == EInside::kOutside);
    VECGEOM_ASSERT(thinSections.Inside(point + (entry + 1.e-5) * axial) == EInside::kInside);
    // Retain a resolved crossing away from the radial tolerance band.
    const Vec_t resolved(31., 0., point.z());
    VECGEOM_ASSERT(std::abs(thinSections.DistanceToIn(resolved, axial) - (-5. - point.z() + .00005)) < kTolerance);
    const Precision mirroredZ[]     = {-100., -40.001, -40., 4.999, 5., 100.};
    const Precision mirroredOuter[] = {20., 20., 50., 50., 30., 30.};
    GenericUnplacedPolycone mirrored(0., kTwoPi, 6, mirroredZ, inner, mirroredOuter);
    VECGEOM_ASSERT(std::abs(mirrored.DistanceToIn(Vec_t(point.x(), point.y(), -point.z()), -axial) - expected) <
                   kTolerance);
    VECGEOM_ASSERT(thinSections.DistanceToIn(point, -axial) == kInfLength);
    VECGEOM_ASSERT(thinSections.DistanceToIn(Vec_t(51., 0., point.z()), axial) == kInfLength);
    // A tolerated section start beyond its real entry plane must still advance to that plane.
    const Vec_t beforeCap(11.991535135636544, -27.499727937960131, -5.0000000053739271);
    const Vec_t capDirection(-1.9985537110173506e-5, 4.5832066287366402e-5, .99999999875000012);
    VECGEOM_ASSERT(thinSections.Inside(beforeCap) == EInside::kOutside);
    VECGEOM_ASSERT(thinSections.DistanceToIn(beforeCap, capDirection) > kTolerance);
  }
  {
    const Precision z[] = {-10., 0., 10.}, inner[] = {0., 0., 0.}, outer[] = {10., 5., 0.};
    GenericUnplacedPolycone tip(0., kTwoPi, 3, z, inner, outer);
    const Vec_t point(0., 0., 10.), direction(1., 0., 0.), sentinel(17., 19., 23.);
    VECGEOM_ASSERT(tip.Inside(point) == EInside::kSurface);
    Vec_t normal = sentinel;
    SurfaceHitView<Precision> hit;
    hit.fNormal = &normal;
    hit.SetLeftBehind(true);
    const Precision distance = tip.DistanceToOut(point, direction, kInfLength, &hit);
    VECGEOM_ASSERT(distance == tip.DistanceToOut(point, direction));
    // The current section solver misses this exact tangent apex exit.
    // Until that raw-query defect is fixed, its sentinel must not qualify a hit.
    if (distance == kInfLength) {
      VECGEOM_ASSERT(!hit.fLeftBehind);
      VECGEOM_ASSERT(normal == sentinel);
    }
  }
  Precision RMINVec[8]  = {30, 30, 0, 0, 0, 0, 40, 40};
  Precision RMAXVec[8]  = {70, 70, 70, 40, 40, 80, 80, 60};
  Precision Z_Values[8] = {-20, -10, -10, 0, 10, 20, 30, 40};
  Precision Phi_Values[2];
  Phi_Values[0]       = -10. * kPi / 180.;
  Phi_Values[1]       = 10. * kPi / 180.;
  Polycone_t *MyPCone = new Polycone_t("MyPCone", Phi_Values[0], Phi_Values[1], 8, Z_Values, RMINVec, RMAXVec);

  Precision RMIN[3]   = {0, 0, 0};
  Precision RMAX[3]   = {70, 70, 80};
  Precision Z_Val2[3] = {-10, 0, 10};
  Polycone_t Simple("SimpleTube+Cone", 0, 360. * kPi / 180., 3, Z_Val2, RMIN, RMAX);

  Precision z1[8]    = {-2935., -1899., -1899., -1899., 1899., 1899., 1899., 2935.};
  Precision rmin1[8] = {74., 34., 31., 31., 31., 31., 34., 74.};
  Precision rmax1[8] = {1233., 1233., 1233., 1233., 1233., 1233., 1233., 1233.};
  Polycone_t cms_TRAK("oldcms_TRAK", 0, 360. * kPi / 180., 8, z1, rmin1, rmax1);

  int numRZ          = 9;
  Precision rmin2[9] = {0., 10., 10., 5., 5., 10., 10., 2., 2.};
  Precision z2[9]    = {5., 7., 9., 11., 25., 27., 29., 31., 35.};
  // Test construction of RZ polycone
  GeoManager::MakeInstance<UnplacedPolycone>(0., kPi / 4, numRZ, rmin2, z2);

  int Nz = 4;
  // a few cones
  Precision rmin[] = {0.1, 0.0, 0.0, 0.4};
  Precision rmax[] = {1., 2., 2., 1.5};
  Precision z[]    = {-1, -0.5, 0.5, 2};

  //  UnplacedPolycone poly1(0.,                /* initial phi starting angle */
  //                         360. * kPi / 180., // kTwoPi,    /* total phi angle */
  //                         Nz,                /* number corners in r,z space */
  //                         z,                 /* z coordinates */
  //                         rmin,              /* r coordinate of these corners */
  //                         rmax);

  auto poly1 = GeoManager::MakeInstance<UnplacedPolycone>(0.,                /* initial phi starting angle */
                                                          360. * kPi / 180., // kTwoPi,    /* total phi angle */
                                                          Nz,                /* number corners in r,z space */
                                                          z,                 /* z coordinates */
                                                          rmin,              /* r coordinate of these corners */
                                                          rmax);

  // poly1->Print();

  // let's make external separate cones representing the sections
  SUnplacedCone<ConeTypes::UniversalCone> section0(rmin[0], rmax[0], rmin[1], rmax[1], (z[1] - z[0]) / 2., 0, kTwoPi);
  SUnplacedCone<ConeTypes::UniversalCone> section1(rmin[1], rmax[1], rmin[2], rmax[2], (z[2] - z[1]) / 2., 0, kTwoPi);
  SUnplacedCone<ConeTypes::UniversalCone> section2(rmin[2], rmax[2], rmin[3], rmax[3], (z[3] - z[2]) / 2., 0, kTwoPi);

  VECGEOM_ASSERT(poly1->GetNz() == 4);
  VECGEOM_ASSERT(poly1->GetNSections() == 3);
  VECGEOM_ASSERT(poly1->GetSectionIndex(-0.8) == 0);
  VECGEOM_ASSERT(poly1->GetSectionIndex(0.51) == 2);
  VECGEOM_ASSERT(poly1->GetSectionIndex(0.) == 1);
  VECGEOM_ASSERT(poly1->GetSectionIndex(-2.) == -1);
  VECGEOM_ASSERT(poly1->GetSectionIndex(3.) == -2);
  VECGEOM_ASSERT(poly1->GetStartPhi() == 0.);
  VECGEOM_ASSERT((std::fabs(poly1->GetDeltaPhi() - kTwoPi)) < 1e-10);

  VECGEOM_ASSERT(poly1->GetStruct().fZs[0] == z[0]);
  VECGEOM_ASSERT(poly1->GetStruct().fZs[poly1->GetNSections()] == z[Nz - 1]);
  VECGEOM_ASSERT(poly1->Capacity() > 0);
  VECGEOM_ASSERT(std::fabs(poly1->Capacity() - (section0.Capacity() + section1.Capacity() + section2.Capacity())) <
                 1e-6);

  // create a placed version
  VPlacedVolume const *placedpoly1 = (new LogicalVolume("poly1", poly1))->Place(new Transformation3D());

  // test contains/inside
  VECGEOM_ASSERT(placedpoly1->Contains(Vec_t(0., 0., 0.)) == true);
  VECGEOM_ASSERT(placedpoly1->Contains(Vec_t(0., 0., -2.)) == false);
  VECGEOM_ASSERT(placedpoly1->Contains(Vec_t(0., 0., -0.8)) == false);
  VECGEOM_ASSERT(placedpoly1->Contains(Vec_t(0., 0., -1.8)) == false);
  VECGEOM_ASSERT(placedpoly1->Contains(Vec_t(0., 0., 10)) == false);
  VECGEOM_ASSERT(placedpoly1->Contains(Vec_t(0., 0., 1.8)) == false);

  // test DistanceToIn
  VECGEOM_ASSERT(placedpoly1->DistanceToIn(Vec_t(0., 0., -3.), Vec_t(0., 0., 1.)) == 2.5);
  VECGEOM_ASSERT(placedpoly1->DistanceToIn(Vec_t(0., 0., -2.), Vec_t(0., 0., -1.)) == kInfLength);
  VECGEOM_ASSERT(placedpoly1->DistanceToIn(Vec_t(0., 0., 3), Vec_t(0., 0., -1.)) == 2.5);
  VECGEOM_ASSERT(placedpoly1->DistanceToIn(Vec_t(0., 0., 3), Vec_t(0., 0., 1.)) == kInfLength);
  VECGEOM_ASSERT(placedpoly1->DistanceToIn(Vec_t(3., 0., 0), Vec_t(-1., 0., 0.)) == 1);
  VECGEOM_ASSERT(std::fabs(placedpoly1->DistanceToIn(Vec_t(0., 0., 1.9999999), Vec_t(1., 0., 0.)) - 0.4) <
                 1000. * kTolerance);
  VECGEOM_ASSERT(Simple.DistanceToIn(Vec_t(25., 0., -10.), Vec_t(1., 0., 0.)) == kInfLength);
  VECGEOM_ASSERT(Simple.DistanceToIn(Vec_t(25., 0., 10.), Vec_t(1., 0., 0.)) == kInfLength);

  Precision zShared[3]    = {-1., 0., 1.};
  Precision rminShared[3] = {0., 0., 0.};
  Precision rmaxShared[3] = {1., 2., 1.};
  Polycone_t sharedPlaneRadialHit("SharedPlaneRadialHit", 0., kTwoPi, 3, zShared, rminShared, rmaxShared);
  Vec_t radialEntryDirection(-1., 0., 0.1);
  radialEntryDirection.Normalize();
  // The ray hits the outer conical surface exactly at the shared z plane. This is a radial hit, not a z-annulus
  // hand-off, so DistanceToIn must not reject it as an internal section transition.
  Precision radialEntry = sharedPlaneRadialHit.DistanceToIn(Vec_t(3., 0., -0.1), radialEntryDirection);
  VECGEOM_ASSERT(std::fabs(radialEntry - std::sqrt(1.01)) < 1000. * kTolerance);

  Precision supportZ[]    = {3038., 3043., 3043., 3059., 3059., 3064., 3064., 3140., 3180.5, 3180.5, 3185.5};
  Precision supportRmin[] = {315.,   315.,   346.,  364.285714285714, 364.285714285714, 370., 1200., 1276.5,
                             1276.5, 1276.5, 1276.5};
  Precision supportRmax[] = {
      346., 351.714285714286, 351.714285714286, 370., 1200., 1205.03086419753, 1205.03086419753, 1281.5, 1281.5, 1335.,
      1335.};
  Polycone_t supportPlate("SupportPlate", 0., kTwoPi, 11, supportZ, supportRmin, supportRmax);
  const Vec_t supportPoint(-955.3579980481757, 611.9304525641849, 3059.000000000927);
  const Vec_t supportDirection(0.1028534169643036, 0.5232364458214542, -0.8459579164372775);
  VECGEOM_ASSERT(supportPlate.Inside(supportPoint) == vecgeom::EInside::kSurface);
  const Precision supportExit         = supportPlate.DistanceToOut(supportPoint, supportDirection);
  const Precision expectedSupportExit = (supportPoint.z() - 3059.) / -supportDirection.z();
  VECGEOM_ASSERT(supportExit > 0.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(supportExit, expectedSupportExit));

  Precision rmaxSharedFlat[3] = {1., 2., 2.};
  Polycone_t sharedPlaneEdgeMiss("SharedPlaneEdgeMiss", 0., kTwoPi, 3, zShared, rminShared, rmaxSharedFlat);
  Vec_t edgeMissDirection(0.5, 0., 1.);
  edgeMissDirection.Normalize();
  // The ray touches the next section endpoint at its outer radius, but keeps
  // moving outside the following cylindrical section. This is a pure grazing
  // edge miss, not a valid DistanceToIn entry.
  VECGEOM_ASSERT(sharedPlaneEdgeMiss.DistanceToIn(Vec_t(1.5, 0., -1.), edgeMissDirection) == kInfLength);

  SUnplacedCone<ConeTypes::UniversalCone> simpleLowerSection(0., 70., 0., 70., 5., 0., kTwoPi);
  SUnplacedCone<ConeTypes::UniversalCone> simpleUpperSection(0., 70., 0., 80., 5., 0., kTwoPi);
  VECGEOM_ASSERT(simpleLowerSection.DistanceToIn(Vec_t(25., 0., -5.), Vec_t(1., 0., 0.)) == kInfLength);
  VECGEOM_ASSERT(std::fabs(simpleLowerSection.DistanceToOut(Vec_t(25., 0., -5.), Vec_t(1., 0., 0.)) - 45.) <
                 1000. * kTolerance);
  VECGEOM_ASSERT(simpleUpperSection.DistanceToIn(Vec_t(25., 0., 5.), Vec_t(1., 0., 0.)) == kInfLength);
  VECGEOM_ASSERT(std::fabs(simpleUpperSection.DistanceToOut(Vec_t(25., 0., 5.), Vec_t(1., 0., 0.)) - 55.) <
                 1000. * kTolerance);

  Precision zSharp[4]    = {-120., -20., -20., 120.};
  Precision rminSharp[4] = {0., 0., 0., 0.};
  Precision rmaxSharp[4] = {15., 15., 70., 70.};
  Polycone_t sharpJump("SharpJump", 0., kTwoPi, 4, zSharp, rminSharp, rmaxSharp);
  VECGEOM_ASSERT(std::fabs(sharpJump.DistanceToIn(Vec_t(80., 0., -20.), Vec_t(-1., 0., 0.)) - 65.) <
                 1000. * kTolerance);
  Vec_t grazingUpEntry(-1., 0., 1.e-10);
  grazingUpEntry.Normalize();
  VECGEOM_ASSERT(std::fabs(sharpJump.DistanceToIn(Vec_t(80., 0., -20.), grazingUpEntry) - 10.) < 1000. * kTolerance);

  Precision zSector[3]    = {-1., 0., 1.};
  Precision rminSector[3] = {1., 1., 1.};
  Precision rmaxSector[3] = {2., 2., 2.};
  Polycone_t hollowHalfSector("HollowHalfSector", 0., kPi, 3, zSector, rminSector, rmaxSector);
  Vec_t leaveInnerEnterPhi(-1., 1., 0.);
  leaveInnerEnterPhi.Normalize();
  const Precision hollowSectorEntry = hollowHalfSector.DistanceToIn(Vec_t(1., 0., -0.5), leaveInnerEnterPhi);
  VECGEOM_ASSERT(std::fabs(hollowSectorEntry - std::sqrt(2.)) < 1000. * kTolerance);

  Polycone_t hollowQuarterSector("HollowQuarterSector", 0., kPi / 2., 3, zSector, rminSector, rmaxSector);
  Vec_t sectorNormal;
  VECGEOM_ASSERT(!hollowQuarterSector.Normal(Vec_t(-2., 0., -0.5), sectorNormal));

  Precision rminSectorSeam[3] = {0., 0., 0.};
  Polycone_t continuousSectorSeam("ContinuousSectorSeam", 0., kPi / 2., 3, zSector, rminSectorSeam, rmaxSector);
  VECGEOM_ASSERT(continuousSectorSeam.Normal(Vec_t(1., 0., 0.), sectorNormal));
  VECGEOM_ASSERT(ApproxEqual<Precision>(sectorNormal, Vec_t(0., -1., 0.)));
  VECGEOM_ASSERT(!continuousSectorSeam.Normal(Vec_t(2., 0., 1.), sectorNormal));
  VECGEOM_ASSERT(ApproxEqual<Precision>(sectorNormal, Vec_t(1., -1., 1.).Unit()));
  VECGEOM_ASSERT(continuousSectorSeam.Normal(Vec_t(0., 0., -0.5), sectorNormal));
  VECGEOM_ASSERT(ApproxEqual<Precision>(sectorNormal, Vec_t(-1., -1., 0.).Unit()));

  Precision zSteppedSector[4]    = {-1., 0., 0., 1.};
  Precision rminSteppedSector[4] = {0., 0., 0., 0.};
  Precision rmaxSteppedSector[4] = {0.5, 0.5, 2., 2.};
  Polycone_t steppedSectorSeam("SteppedSectorSeam", 0., kPi / 2., 4, zSteppedSector, rminSteppedSector,
                               rmaxSteppedSector);
  VECGEOM_ASSERT(steppedSectorSeam.Normal(Vec_t(1., 0., 0.), sectorNormal));
  VECGEOM_ASSERT(ApproxEqual<Precision>(sectorNormal, Vec_t(0., -1., -1.).Unit()));

  // test SafetyToIn
  VECGEOM_ASSERT(placedpoly1->SafetyToIn(Vec_t(0., 0., -3.)) == 2.);
  VECGEOM_ASSERT(placedpoly1->SafetyToIn(Vec_t(0.5, 0., -1.)) == 0.);
  VECGEOM_ASSERT(placedpoly1->SafetyToIn(Vec_t(0., 0., 3)) == 1);
  VECGEOM_ASSERT(placedpoly1->SafetyToIn(Vec_t(2., 0., 0.1)) == 0);

  // test SafetyToOut
  VECGEOM_ASSERT(placedpoly1->SafetyToOut(Vec_t(0., 0., 0.)) == 0.5);
  VECGEOM_ASSERT(placedpoly1->SafetyToOut(Vec_t(0., 0., 0.5)) == 0.);
  VECGEOM_ASSERT(std::fabs(placedpoly1->SafetyToOut(Vec_t(1.9, 0., 0.0)) - 0.1) < 1000. * kTolerance);
  VECGEOM_ASSERT(placedpoly1->SafetyToOut(Vec_t(0.2, 0., -1)) == 0.);
  VECGEOM_ASSERT(placedpoly1->SafetyToOut(Vec_t(1.4, 0., 2)) == 0.);

  // test DistanceToOut
  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.)) == 0.5);
  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(0., 0., 0.), Vec_t(0., 0., -1.)) == 0.5);
  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)) == 0.);
  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(2., 0., 0.), Vec_t(-1., 0., 0.)) == 4.);

  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(1., 0., 2), Vec_t(0., 0., 1.)) == 0.);
  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(0.5, 0., -1), Vec_t(0., 0., -1.)) == 0.);
  VECGEOM_ASSERT(placedpoly1->DistanceToOut(Vec_t(0.5, 0., -1), Vec_t(0., 0., 1.)) == 3.);

  // Check Cubic volume
  Precision vol, volCheck;
  vol      = Simple.Capacity();
  volCheck = kPi * (70 * 70 * 10 + 10 * (70 * 70 + 80 * 80 + 70 * 80) / 3.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  // Check Surface area
  vol      = Simple.SurfaceArea();
  volCheck = kPi * (70 * 70 + 80 * 80 + (70 + 80) * std::sqrt(10 * 10 + 10 * 10) + 10 * 2 * 70);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  // Check Inside
  Vec_t pzero(0, 0, 0);
  Vec_t ponxside(70, 0, -5), ponyside(0, 70, -5), ponzside(70, 0, 10);
  Vec_t ponmxside(-70, 0, -5), ponmyside(0, -70, -5), ponmzside(0, 0, -10);
  Vec_t ponzsidey(0, 25, 0), ponmzsidey(4, 25, 0);

  Vec_t pbigx(100, 0, 0), pbigy(0, 100, 0), pbigz(0, 0, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1);
  Vec_t vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1);
  Vec_t vxy(1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxy(-1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxmy(-1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmy(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);

  Precision Dist;
  Vec_t normal;
  bool valid;
  VECGEOM_ASSERT(Simple.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(Simple.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(Simple.Inside(pbigx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(Simple.Inside(pbigy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(Simple.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(ponzside) == vecgeom::EInside::kSurface);

  VECGEOM_ASSERT(Simple.Inside(ponmxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(ponmyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(ponmzside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(Simple.Inside(ponzsidey) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(Simple.Inside(ponmzsidey) == vecgeom::EInside::kInside);

  VECGEOM_ASSERT(std::fabs(Simple.DistanceToOut(Vec_t(25., 0., -10.), Vec_t(1., 0., 0.)) - 45.) < 1000. * kTolerance);
  VECGEOM_ASSERT(std::fabs(Simple.DistanceToOut(Vec_t(25., 0., 10.), Vec_t(1., 0., 0.)) - 55.) < 1000. * kTolerance);

  // check that Normal() returns valid=false and a non-zero normal for points away from the surface

  Vec_t point(70, 70, -5);
  if ((valid = Simple.Normal(point, normal)) || !ApproxEqual<Precision>(normal.Mag2(), 1))
    std::cout << "Simple.Normal() normal not checked: Line " << __LINE__ << ", p=" << point << ", normal=" << normal
              << ", valid=" << valid << "\n";
  point.z() = -10;
  if ((valid = Simple.Normal(point, normal)) || !ApproxEqual<Precision>(normal.Mag2(), 1))
    std::cout << "Simple.Normal() normal not checked: Line " << __LINE__ << ", p=" << point << ", normal=" << normal
              << ", valid=" << valid << "\n";
  if ((valid = Simple.Normal(pbigz, normal)) || !ApproxEqual<Precision>(normal.Mag2(), 1))
    std::cout << "Simple.Normal() normal not checked: Line " << __LINE__ << ", p=" << pbigz << ", normal=" << normal
              << ", valid=" << valid << "\n";
  if ((valid = Simple.Normal(pbigmz, normal)) || !ApproxEqual<Precision>(normal.Mag2(), 1))
    std::cout << "Simple.Normal() normal not checked: Line " << __LINE__ << ", p=" << pbigmz << ", normal=" << normal
              << ", valid=" << valid << "\n";

  // Check Surface Normal

  valid = Simple.Normal(ponxside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(1, 0, 0)) && valid);
  valid = Simple.Normal(ponmxside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1, 0, 0)));
  valid = Simple.Normal(ponyside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 1, 0)));
  valid = Simple.Normal(Vec_t(0, 0, 10), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));
  valid = Simple.Normal(Vec_t(0, 0, -10), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, -1)));

  // Normals on Edges

  Vec_t edgeXZ(80.0, 0.0, 10.0);
  Vec_t edgeYZ(0., 80.0, 10.0);
  Vec_t edgeXmZ(70.0, 0.0, -10.0);
  Vec_t edgeYmZ(0.0, 70.0, -10.0);
  Vec_t edgemXZ(-80.0, 0.0, 10.0);
  Vec_t edgemYZ(0., -80.0, 10.0);
  Vec_t edgemXmZ(-70.0, 0.0, -10.0);
  Vec_t edgemYmZ(0.0, -70.0, -10.0);
  // Precision invSqrt2 = 1.0 / std::sqrt(2.0);
  // Precision invSqrt3 = 1.0 / std::sqrt( 3.0);

  valid = Simple.Normal(edgeXmZ, normal);
  // VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(invSqrt2, 0.0, -invSqrt2)));
  valid = Simple.Normal(edgemXmZ, normal);
  // VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-invSqrt2, 0.0, -invSqrt2)));
  valid = Simple.Normal(edgeYmZ, normal);
  // VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0.0, invSqrt2, -invSqrt2)));
  valid = Simple.Normal(edgemYmZ, normal);
  // VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0.0, -invSqrt2, -invSqrt2)));

  const Precision xyn = 0.92388, zn = 0.382683;
  valid = Simple.Normal(edgeXZ, normal);
  std::cout << "Simple.Normal(): p=" << edgeXZ << ", normal=" << normal << ", valid=" << valid << std::endl;
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(xyn, 0, zn)));
  valid = Simple.Normal(edgemXZ, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-xyn, 0, zn)));
  valid = Simple.Normal(edgeYZ, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, xyn, zn)));
  valid = Simple.Normal(edgemYZ, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, -xyn, zn)));

  // SafetyToOut(P)
  Dist = Simple.SafetyToOut(Vec_t(5, 5, -5));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 5));
  Dist = Simple.SafetyToOut(Vec_t(5, 5, 7));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 3));
  Dist = Simple.SafetyToOut(Vec_t(69, 0, -5));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 1));
  Dist = Simple.SafetyToOut(Vec_t(-3, -3, 8));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 2));

  // DistanceToOut(P,V)

  Dist  = Simple.DistanceToOut(pzero, vx);
  valid = Simple.Normal(pzero + Dist * vx, normal);
  std::cout << "D2O normal not checked: Line " << __LINE__ << ", p=" << pzero << ", dir=" << vx << ", norm=" << normal
            << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70)); // && ApproxEqual(normal,vx));
  Dist  = Simple.DistanceToOut(pzero, vmx);
  valid = Simple.Normal(pzero + Dist * vmx, normal);
  std::cout << "D2O normal not checked: Line " << __LINE__ << ", p=" << pzero << ", dir=" << vmx << ", norm=" << normal
            << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70)); // && ApproxEqual(normal,vmx));
  Dist  = Simple.DistanceToOut(pzero, vy);
  valid = Simple.Normal(pzero + Dist * vy, normal);
  std::cout << "D2O normal not checked: Line " << __LINE__ << ", p=" << pzero << ", dir=" << vy << ", norm=" << normal
            << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70)); // &&ApproxEqual(normal,vy));
  Dist  = Simple.DistanceToOut(pzero, vmy);
  valid = Simple.Normal(pzero + Dist * vmy, normal);
  std::cout << "D2O normal not checked: Line " << __LINE__ << ", p=" << pzero << ", dir=" << vmy << ", norm=" << normal
            << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70)); // &&ApproxEqual(normal,vmy));
  Dist  = Simple.DistanceToOut(pzero, vz);
  valid = Simple.Normal(pzero + Dist * vz, normal);
  // std::cout<<Dist<< " " <<norm<<"\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10) && ApproxEqual(normal, vz));
  Dist  = Simple.DistanceToOut(Vec_t(70, 0, -10), vx);
  valid = Simple.Normal(Vec_t(70, 0, -10) + Dist * vx, normal);
  std::cout << "D2O normal not checked: Line " << __LINE__ << ", p=" << pzero << ", dir=" << vx << ", dist=" << Dist
            << ", norm=" << normal << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,0)&&ApproxEqual(normal,(vx-vz)/(vx-vz).Mag()));
  Dist = Simple.DistanceToOut(Vec_t(-70, 0, -1), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0)); // && ApproxEqual(normal, vmx));
  Dist = Simple.DistanceToOut(Vec_t(0, 70, -10), vy);
  std::cout << "D2O normal not checked: Line " << __LINE__ << ", p=" << Vec_t(0, 70, -10) << ", dir=" << vy
            << ", dist=" << Dist << ", norm=" << normal << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0)); //&&ApproxEqual(normal,vy));
  Dist = Simple.DistanceToOut(Vec_t(0, -70, -1), vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0)); //&& ApproxEqual(normal, vmy));

  // SafetyToIn(P)

  Dist = Simple.SafetyToIn(pbigx);
  std::cout << "S2O unverified: Line " << __LINE__ << ", p=" << pbigx << ", safety=" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,20));
  Dist = Simple.SafetyToIn(pbigmx);
  std::cout << "S2O unverified: Line " << __LINE__ << ", p=" << pbigmx << ", safety=" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,20));
  Dist = Simple.SafetyToIn(pbigy);
  std::cout << "S2O unverified: Line " << __LINE__ << ", p=" << pbigmx << ", safety=" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,20));
  Dist = Simple.SafetyToIn(pbigmy);
  std::cout << "S2O unverified: Line " << __LINE__ << ", p=" << pbigmx << ", safety=" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,20));
  Dist = Simple.SafetyToIn(pbigz);
  std::cout << "S2O unverified: Line " << __LINE__ << ", p=" << pbigmx << ", safety=" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,80));
  Dist = Simple.SafetyToIn(pbigmz);
  std::cout << "S2O unverified: Line " << __LINE__ << ", p=" << pbigmx << ", safety=" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,80));

  // DistanceToIn(P,V)

  Dist = Simple.DistanceToIn(Vec_t(100, 0, -1), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30));
  Dist = Simple.DistanceToIn(Vec_t(-100, 0, -1), vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30));
  Dist = Simple.DistanceToIn(Vec_t(0, 100, -5), vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30));
  Dist = Simple.DistanceToIn(Vec_t(0, -100, -5), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30));
  Dist = Simple.DistanceToIn(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 90));
  Dist = Simple.DistanceToIn(pbigmz, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 90));
  Dist = Simple.DistanceToIn(pbigx, vxy);
  // std::cout <<"D2I unverified: Line "<< __LINE__ <<", p="<< pbigx <<", dir="<< vxy <<", dist="<<Dist<<"\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));
  Dist = Simple.DistanceToIn(pbigmx, vmxy);
  // std::cout <<"D2I unverified: Line "<< __LINE__ <<", p="<< pbigx <<", dir="<< vxy <<", dist="<<Dist<<"\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  // Check Extent and cached BBox
  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  Simple.Extent(minExtent, maxExtent);
  Simple.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  // std::cout<<" min="<<minExtent<<" max="<<maxExtent<<std::endl;
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-80, -80, -10)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(80, 80, 10)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));
  MyPCone->Extent(minExtent, maxExtent);
  MyPCone->GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  // std::cout<<" min="<<minExtent<<" max="<<maxExtent<<std::endl;
  // VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-80, -80, -20)));
  // VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(80, 80, 40)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

#ifdef SCAN_SOLID

  std::cout << "\n=======     Polycone SCAN test      ========";
  std::cout << "\n\nPCone created ! " << std::endl;
  // -> Check methods :
  //  - Inside
  //  - DistanceToIn
  //  - DistanceToOut

  vecgeom::EnumInside in;

  std::cout << "\n\n==================================================";
  Vec_t pt(0, -100, 24);
  int y;
  for (y = -100; y <= 100; y += 10) {
    // pt.setY(y);
    pt.Set(0, y, 24);
    in = MyPCone->Inside(pt);

    std::cout << "\nx=" << pt.x() << "  y=" << pt.y() << "  z=" << pt.z();

    if (in == vecgeom::EInside::kInside)
      std::cout << " is inside";
    else if (in == vecgeom::EInside::kOutside)
      std::cout << " is outside";
    else
      std::cout << " is on the surface";
  }

  std::cout << "\n\n==================================================";
  Vec_t start(0, 0, -30);
  Vec_t dir(1. / std::sqrt(2.), 1. / std::sqrt(2.), 0), normal;
  Precision d;
  int z;

  std::cout << "\nPdep is (0, 0, z)";
  std::cout << "\nDir is (1, 1, 0)\n";

  for (z = -30; z <= 50; z += 5) {
    // start.setZ(z);
    start.Set(0, 0, z);

    in = MyPCone->Inside(start);
    std::cout << "x=" << start.x() << "  y=" << start.y() << "  z=" << start.z();

    if (in == vecgeom::EInside::kInside) {
      std::cout << " is inside";

      d = MyPCone->DistanceToOut(start, dir);
      std::cout << "  distance to out=" << d;
      d = MyPCone->SafetyToOut(start);
      std::cout << "  closest distance to out=" << d << std::endl;
    } else if (in == vecgeom::EInside::kOutside) {
      std::cout << " is outside";

      d = MyPCone->DistanceToIn(start, dir);
      std::cout << "  distance to in=" << d;
      d = MyPCone->SafetyToIn(start);
      std::cout << "  closest distance to in=" << d << std::endl;
    } else
      std::cout << " is on the surface" << std::endl;
  }

  std::cout << "\n\n==================================================";
  Vec_t start2(0, -100, -30);
  Vec_t dir2(0, 1, 0);
  Precision d2;

  std::cout << "\nPdep is (0, -100, z)";
  std::cout << "\nDir is (0, 1, 0)\n";

  for (z = -30; z <= 50; z += 5) {
    std::cout << "  z=" << z;
    // start2.setZ(z);
    start2.Set(0, -100, z);
    d2 = MyPCone->DistanceToIn(start2, dir2);
    std::cout << "  distance to in=" << d2;
    d2 = MyPCone->SafetyToIn(start2);
    std::cout << "  distance to in=" << d2 << std::endl;
  }

  std::cout << "\n\n==================================================";
  Vec_t start3(0, 0, -50);
  Vec_t dir3(0, 0, 1);
  Precision d3;

  std::cout << "\nPdep is (0, y, -50)";
  std::cout << "\nDir is (0, 0, 1)\n";

  for (y = -0; y <= 90; y += 5) {
    std::cout << "  y=" << y;
    // start3.setY(y);
    start3.Set(0, y, -50);
    d3 = MyPCone->DistanceToIn(start3, dir3);
    std::cout << "  distance to in=" << d3 << std::endl;
  }
  //
  // Add checks in Phi direction
  // Point move in Phi direction for different Z
  //
  std::cout << "\n\n==================================================";
  Vec_t start4;
  for (z = -10; z <= 50; z += 5) {
    std::cout << "\n\n===================Z=" << z << "==============================";
    // Vec_t start4( 0, 0, z-0.00001);
    // Vec_t start4( 0, 0, z);
    start4.Set(0, 0, z);
    // G4double phi=pi/180.*rad;
    //  G4double phi=0.0000000001*pi/180.*rad;
    Precision phi = -kPi / 180. * kPi / 180.;
    Vec_t dir4(std::cos(phi), std::sin(phi), 0);
    Precision d4;

    std::cout << "\nPdep is (0<<R<<50, phi, z)";
    std::cout << "\nDir is (std::cos(phi), std::sin(phi), 0)\n";
    std::cout << "Ndirection is=" << dir4 << std::endl;

    for (y = -0; y <= 50; y += 5) {

      // start4.setX(y*std::cos(phi));
      // start4.setY(y*std::sin(phi));
      start4.Set(y * std::cos(phi), y * std::sin(phi), z);
      std::cout << "  R=" << y << " with Start" << start4;
      in = MyPCone->Inside(start4);
      if (in == vecgeom::EInside::kInside) {
        std::cout << " is inside";
        d4 = MyPCone->DistanceToOut(start4, dir4);
        std::cout << "  distance to out=" << d4;
        d4 = MyPCone->SafetyToOut(start4);
        std::cout << " closest distance to out=" << d4 << std::endl;
      } else if (in == vecgeom::EInside::kOutside) {
        std::cout << " is outside";
        d4 = MyPCone->DistanceToIn(start4, dir4);
        std::cout << "  distance to in=" << d4;
        d4 = MyPCone->SafetyToIn(start4);
        std::cout << " closest distance to in=" << d4 << std::endl;
      } else {
        std::cout << " is on the surface";
        d4 = MyPCone->DistanceToIn(start4, dir4);
        std::cout << "  distance to in=" << d4;
        d4 = MyPCone->SafetyToIn(start4);
        std::cout << " closest distance to in=" << d4 << std::endl;
      }
    }
  }
  //
  // Add checks in Phi direction
  // Point move in X direction for different Z
  // and 'schoot' on rhi edge
  std::cout << "\n\n==================================================";
  Vec_t start5;
  for (z = -10; z <= 50; z += 5) {
    std::cout << "\n\n===================Z=" << z << "==============================";
    // Vec_t start5( 0., 0.000000000001, z);
    // Vec_t start5( 0., 1, z);
    start5.Set(0, 1, z);
    Vec_t dir5(0, -1, 0);
    Precision d5;

    std::cout << "\nPdep is (0<<X<<50, 1, z)";
    std::cout << "\nDir is (0, -1, 0)\n";
    std::cout << "Ndirection is=" << dir5 << std::endl;

    for (y = -0; y <= 50; y += 5) {

      // start5.setX(y);
      start5.Set(0, y, z);
      std::cout << " Start" << start5;
      in = MyPCone->Inside(start5);
      if (in == vecgeom::EInside::kInside) {
        std::cout << " is inside";
        d5 = MyPCone->DistanceToOut(start5, dir5);
        std::cout << "  distance to out=" << d5;
        d5 = MyPCone->SafetyToOut(start5);
        std::cout << " closest distance to out=" << d5 << std::endl;
      } else if (in == vecgeom::EInside::kOutside) {
        std::cout << " is outside";
        d5 = MyPCone->DistanceToIn(start5, dir5);
        std::cout << "  distance to in=" << d5;
        d5 = MyPCone->SafetyToIn(start5);
        std::cout << " closest distance to in=" << d5 << std::endl;
      } else {
        std::cout << " is on the surface";
        d5 = MyPCone->DistanceToIn(start5, dir5);
        std::cout << "  distance to in=" << d5;
        d5 = MyPCone->SafetyToIn(start5);
        std::cout << " closest distance to in=" << d5 << std::endl;
      }
    }
  }

#endif

  // Jira-175 test - old CMS volume SBSC
  const int Nz3        = 6;
  Precision rmin3[Nz3] = {53, 53, 53, 53, 114, 114};
  Precision rmax3[Nz3] = {54, 54, 115, 115, 115, 115};
  Precision z3[Nz3]    = {71, 121.5, 121.5, 122.5, 122.5, 282};
  Polycone_t pcon175("PCone175", 0, 360. * kPi / 180., Nz3, z3, rmin3, rmax3);

  Vec_t point175a{-18.1079855387881, -54.3917837284389, 121.5};

  VECGEOM_ASSERT(pcon175.Inside(point175a) == vecgeom::EInside::kSurface);

  Vec_t norm175;
  bool valid175 = pcon175.Normal(point175a, norm175);
  VECGEOM_ASSERT(ApproxEqual(norm175, Vec_t(0, 0, -1)) && valid175);

  {
    // Test cases corresponding to issue-618
    // Point is exactly on the joining disc between 2 sections of a polycone
    Precision rmin[]     = {0.1, 0.0, 0.0, 0.4};
    Precision rmax[]     = {1., 2., 2., 1.5};
    Precision z[]        = {-1, -0.5, 0.5, 2};
    int nZ               = 4;
    Polycone_t *newPCone = new Polycone_t("NewPCone", 0, 2 * kPi, nZ, z, rmin, rmax);
    Vec_t pin(0.4, 0., -0.5);
    VECGEOM_ASSERT(newPCone->SafetyToOut(pin) != 0.);
  }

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
          Precision z[]     = {0., 177.884243059605211, 740., 740., 790.};
          Precision inner[] = {0., 0., 0., 0., 0.}, outer[] = {264., 239., 239., 234., 234.};
          for (int i = 0; i < 5; ++i) {
            z[i] *= mirrored ? -scale : scale;
            inner[i] = hollow ? 100. * scale : 0.;
            outer[i] *= scale;
          }
          if (mirrored) {
            std::reverse(z, z + 5);
            std::reverse(inner, inner + 5);
            std::reverse(outer, outer + 5);
          }
          GenericUnplacedPolycone solid(0., span, 5, z, inner, outer);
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

// Grazing rays from the phi gap must enter through the phi plane on joins as between them.
void TestJoinPhiGapEntry()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (Precision sign : {-1., 1.}) {
      Precision z[]     = {0., 177.884243059605211, 740., 740., 790.};
      Precision inner[] = {0., 0., 0., 0., 0.}, outer[] = {264., 239., 239., 234., 234.};
      for (int i = 0; i < 5; ++i) {
        z[i] *= sign * scale;
        outer[i] *= scale;
      }
      if (sign < 0.) {
        std::reverse(z, z + 5);
        std::reverse(outer, outer + 5);
      }
      GenericUnplacedPolycone solid(30. * kDegToRad, 270. * kDegToRad, 5, z, inner, outer);
      const Vec start          = 200. * scale * Vec(std::cos(315. * kDegToRad), std::sin(315. * kDegToRad), 0.);
      const Vec target         = 200. * scale * Vec(std::cos(120. * kDegToRad), std::sin(120. * kDegToRad), 0.);
      const Vec radial         = (target - start).Unit();
      const Precision expected = solid.DistanceToIn(start + Vec(0., 0., sign * 400. * scale), radial);
      for (Precision plane : {177.884243059605211, 740.})
        for (Precision offset : {-.75, 0., .75})
          for (Precision vz : {-1.e-12, -1.e-16, 0., 1.e-16, 1.e-12}) {
            const Vec point       = start + Vec(0., 0., sign * (plane * scale + offset * kTolerance));
            const Vec direction   = (radial + Vec(0., 0., vz)).Unit();
            const Precision entry = solid.DistanceToIn(point, direction);
            VECGEOM_ASSERT(std::abs(entry - expected) < 8. * kTolerance);
            VECGEOM_ASSERT(solid.Inside(point + entry * direction) == EInside::kSurface);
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
      Precision z[]     = {0., 177.884243059605211, 740., 740., 790.};
      Precision inner[] = {0., 0., 0., 0., 0.}, outer[] = {264., 239., 239., 234., 234.};
      for (int i = 0; i < 5; ++i) {
        z[i] *= sign * scale;
        outer[i] *= scale;
      }
      if (sign < 0.) {
        std::reverse(z, z + 5);
        std::reverse(outer, outer + 5);
      }
      GenericUnplacedPolycone solid(0., kTwoPi, 5, z, inner, outer);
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

// A band start that follows material must not take a shared section plane for its entry.
void TestBandStartSharedPlane()
{
  using Vec = vecgeom::Vector3D<vecgeom::Precision>;
  using vecgeom::kTolerance;
  {
    // The line misses the bore of the start section.
    const vecgeom::Precision z[]   = {-1520.,  -804., -804., -515.345, -515.345, -177.,  -177., 149.561,
                                      149.561, 575.,  575.,  982.812,  982.812,  1166.7, 1524.};
    const vecgeom::Precision in[]  = {1238., 1238., 1238., 1238., 1238., 1238., 1238.,  1238.,
                                      1238., 1238., 1238., 1238., 1238., 1238., 1455.22};
    const vecgeom::Precision out[] = {1555.01, 1555.01, 1538.05, 1538.05, 1523.26, 1523.26, 1506.24, 1506.24,
                                      1488.52, 1488.52, 1471.28, 1471.28, 1455.22, 1455.22, 1455.22};
    vecgeom::GenericUnplacedPolycone solid(0., vecgeom::kTwoPi, 15, z, in, out);
    const Vec v(0., -0.71059817905238387, -0.70359805850175305);
    for (const Vec p : {Vec(-1009.8206845726297, 761.24111278055477, 1210.4619568044536),
                        Vec(-1009.8206845724592, 761.24111278042619, 1210.4619568045835)})
      VECGEOM_ASSERT(solid.DistanceToIn(p, v) == 0. && solid.DistanceToOut(p, v) > 60.);
  }
  {
    // The line touches the bore: only the shared plane shows that the ray stays in material.
    const vecgeom::Precision z[]   = {0., 15., 23., 108., 110., 150.};
    const vecgeom::Precision in[]  = {50., 50., 50., 121.32183908045977, 123., 123.};
    const vecgeom::Precision out[] = {50.6, 50.6, 57.309677419354843, 128.6, 128.6, 128.6};
    vecgeom::GenericUnplacedPolycone solid(vecgeom::kPi, vecgeom::kPi, 6, z, in, out);
    const Vec p(70.219982351024697, -99.732328543735818, 108.77589721570874);
    const Vec v(0.89749866197124617, 0.30778854046215598, 0.31585181037948573);
    VECGEOM_ASSERT(solid.DistanceToIn(p, v) == 0. && solid.DistanceToOut(p, v) > kTolerance);
  }
  {
    // A start in the phi band that leaves through the phi face is a real exit.
    const vecgeom::Precision z[]  = {-20., 0., 0., 20.};
    const vecgeom::Precision in[] = {5., 5., 5., 5.}, out[] = {20., 20., 30., 30.};
    vecgeom::GenericUnplacedPolycone solid(.2, 2., 4, z, in, out);
    const Vec p(-9.4599745978601941, 12.99633121941225, 11.575453021069659);
    const Vec v(-8.0849640381959027e-13, -5.8850111725534593e-13, -1.);
    VECGEOM_ASSERT(solid.DistanceToOut(p, v) > kTolerance || solid.DistanceToIn(p, v) > kTolerance);
  }
  {
    // Along a step plane only the corner exits at once; material or the rest of the face keep their real exit.
    const vecgeom::Precision z[]  = {0., 177.884243059605211, 740., 740., 790.};
    const vecgeom::Precision in[] = {0., 0., 0., 0., 0.}, out[] = {264., 239., 239., 234., 234.};
    const vecgeom::Precision rz[] = {0., 264., 239., 239., 234., 234., 0.};
    const vecgeom::Precision zz[] = {0., 0., 177.884243059605211, 740., 740., 790., 790.};
    vecgeom::GenericUnplacedPolycone solid(0., vecgeom::kTwoPi, 5, z, in, out);
    vecgeom::UnplacedGenericPolycone generic(0., vecgeom::kTwoPi, 7, rz, zz);
    const Vec x(1., 0., 0.);
    for (const vecgeom::VUnplacedVolume *shape : std::vector<const vecgeom::VUnplacedVolume *>{&solid, &generic}) {
      VECGEOM_ASSERT(shape->DistanceToOut(Vec(230., 0., 740.), x) > 3.);
      VECGEOM_ASSERT(shape->DistanceToOut(Vec(236., 0., 740.), x) > 2.);
      VECGEOM_ASSERT(shape->DistanceToOut(Vec(236., 0., 740.), -x) > 400.);
      VECGEOM_ASSERT(std::abs(shape->DistanceToOut(Vec(234., 0., 740.), x)) < kTolerance);
    }
    Vec normal(0., 0., 1.);
    vecgeom::SurfaceHitView<vecgeom::Precision> hit{&normal};
    VECGEOM_ASSERT(std::abs(solid.DistanceToOut(Vec(234., 0., 740.), x, vecgeom::kInfLength, &hit)) < kTolerance);
    VECGEOM_ASSERT(normal.x() == 1. && !hit.fLeftBehind);
  }
  {
    // Beyond the bore band at a small radius the cap is not entered: the ray reaches the floor instead.
    const vecgeom::Precision z[]  = {0., .5, .5, 1.7};
    const vecgeom::Precision in[] = {0., 0., .4, .4}, out[] = {1.1, 1.1, 1.1, 1.1};
    vecgeom::GenericUnplacedPolycone solid(0., vecgeom::kTwoPi, 4, z, in, out);
    const Vec p(-0.39441077333165853, -0.066634383070525535, 1.7000000000000002);
    const Vec v(-4.9301346800916506e-10, -8.3292979065321249e-11, -1.);
    VECGEOM_ASSERT(std::abs(solid.DistanceToIn(p, v) - 1.2) < 1.e-9);
  }
  {
    // A start beyond the band has not reached material, whatever the walk meets later.
    const vecgeom::Precision z[]  = {13352., 13442., 13442., 18478.};
    const vecgeom::Precision in[] = {0., 0., 0., 0.}, out[] = {105.1, 105.1, 76., 76.};
    vecgeom::GenericUnplacedPolycone solid(0., vecgeom::kTwoPi, 4, z, in, out);
    const Vec p(43.227488029870933, 62.509073571901268, 17131.903928146327);
    const Vec v(-5.6878273722578881e-13, -8.224878101430678e-13, -1.);
    const Precision entry = solid.DistanceToIn(p, v);
    VECGEOM_ASSERT(entry > 1. && entry < kInfLength && solid.Inside(p + entry * v) == EInside::kSurface);
  }
  {
    // This wall contact is above the cap; the ray leaves the outer wall before reaching the slab.
    const Precision z[] = {1990., 1730.}, inner[] = {1305., 1050.}, outer[] = {1315., 1060.};
    GenericUnplacedPolycone solid(-7. * kDegToRad, 194. * kDegToRad, 2, z, inner, outer);
    const Vec v(1., 0., -1.e-12);
    for (Vec p : {Vec(-171.37903034604608, 1302.6179660867313, 1990.0000000012501),
                  Vec(78.812651498738632, 1302.6179660867313, 1990.000000001)})
      VECGEOM_ASSERT(solid.DistanceToIn(p, v) == kInfLength);
  }
  {
    // Shallow phi motion leaves the band before the distant cap.
    const Precision z[] = {-90., -30.}, inner[] = {6., 2.}, outer[] = {65., 65.};
    GenericUnplacedPolycone solid(.2, 3.5, 2, z, inner, outer);
    const Vec p(-36.890452500658341, -23.046685838329303, -59.271917129142999);
    const Vec v(5.2983614090849342e-13, -8.4810003171040801e-13, 1.);
    VECGEOM_ASSERT(solid.DistanceToOut(p, v) == 0. && solid.DistanceToIn(p, v) > kTolerance);
  }
  {
    // A steep conical band ends at the finite circle, before its extrapolated cap or side root.
    const Precision z[]     = {-100., -5., -4.999, 40., 40.001, 100.};
    const Precision inner[] = {0., 0., 0., 0., 0., 0.}, outer[] = {30., 30., 50., 50., 20., 20.};
    GenericUnplacedPolycone solid(0., kTwoPi, 6, z, inner, outer);
    const Vec p(-9.1968942932699864, -49.115892522787675, 40.000001016471856);
    const Vec v(6.135001731969583e-14, -.99999999946293583, -3.2773895733873494e-5);
    const Precision exit = solid.DistanceToOut(p, v);
    VECGEOM_ASSERT(exit > 0. && exit < kInfLength && solid.Inside(p + exit * v) == EInside::kSurface);
    const Precision capZ[] = {92.7, 93.1}, capInner[] = {57., 51.5}, capOuter[] = {57.2, 51.7};
    GenericUnplacedPolycone cap(0., kTwoPi, 2, capZ, capInner, capOuter);
    const Vec capPoint(37.563674562402895, 35.501719548511367, 93.100000000249992);
    const Vec capDirection(0., -1., 0.);
    const Precision capExit = cap.DistanceToOut(capPoint, capDirection);
    VECGEOM_ASSERT(capExit > 0. && capExit < kInfLength &&
                   cap.Inside(capPoint + capExit * capDirection) == EInside::kSurface);
  }
}

int main(int argc, char *argv[])
{
  TestBandStartSharedPlane();
  TestGrazingStepExit();
  TestStepFaceBandEntry();
  TestJoinFirstCrossing();
  TestJoinPhiGapEntry();
  TestStepFaceExit();
  TestPolycone<vecgeom::SimplePolycone>();
  std::cout << "VecGeomPolycone passed\n";
  return 0;
}
