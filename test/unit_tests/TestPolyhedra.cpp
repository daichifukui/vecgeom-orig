//
// File:    TestPolyhedra
// Purpose: Polyhedra unit tests
//

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Polyhedron.h"
#include "ApproxEqual.h"

#include <cmath>

//-- ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"
#include "VecGeom/base/Assert.h"

using vecgeom::kPi;
using vecgeom::Precision;

// A repeated-z inner step can touch a ray without crossing out of material.
void TestReentrantStepExit()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {0.001, 1., 1000.}) {
    const Precision z[] = {0., 10. * scale, 10. * scale, 20. * scale};
    for (bool mirrored : {false, true}) {
      const Precision inner[] = {scale * (mirrored ? 2. : 4.), scale * (mirrored ? 1. : 5.),
                                 scale * (mirrored ? 5. : 1.), scale * (mirrored ? 4. : 2.)};
      const Precision outer[] = {10. * scale, 10. * scale, 10. * scale, 10. * scale};
      for (Precision span : {kPi, kTwoPi}) {
        const int sides       = span < kTwoPi ? 9 : 18;
        const Precision start = 10. * kDegToRad, step = span / sides;
        SimplePolyhedron solid("reentrant-step", start, span, sides, 4, z, inner, outer);
        // Alternate facet centres and vertices, excluding the phi-cut edges.
        for (int i = 1; i < 2 * sides; ++i) {
          const Precision phi = start + .5 * i * step;
          const Vec radial(std::cos(phi), std::sin(phi), 0.);
          const Precision radius = 5. * scale / (i % 2 ? 1. : std::cos(.5 * step));
          const Vec corner       = radius * radial + Vec(0., 0., 10. * scale);
          for (Precision vz : {-1., 1.}) {
            for (Precision slope : {-1.e-6, 0., 1.e-6}) {
              const Vec direction = (slope * radial + Vec(0., 0., vz)).Unit();
              for (Precision offset : {-1.e-5, 0., 1.e-5}) {
                // Keep displaced starts outside the incident wall's tolerance band.
                const Vec point          = corner + Max(scale, Precision(.1)) * offset * direction;
                const Precision expected = (vz > 0. ? 20. * scale - point.z() : -point.z()) / direction.z();
                Vec normal;
                SurfaceHitView<Precision> hit{&normal}, flag;
                const Precision plain      = solid.DistanceToOut(point, direction);
                const Precision withNormal = solid.DistanceToOut(point, direction, kInfLength, &hit);
                const Precision withFlag   = solid.DistanceToOut(point, direction, kInfLength, &flag);
                assert(std::abs(plain - expected) < 1.e-9 * (scale + expected));
                assert(plain == withNormal && plain == withFlag);
                assert(normal == Vec(0., 0., vz));
                assert(hit.fLeftBehind && flag.fLeftBehind);
                assert(solid.Inside(point + plain * direction) == EInside::kSurface);
              }
            }
          }
          // Entering the hole through both incident faces retains the corner hit.
          const Vec intoHole = (-radial + Vec(0., 0., mirrored ? 1. : -1.)).Unit();
          assert(std::abs(solid.DistanceToOut(corner - 1.e-5 * scale * intoHole, intoHole) - 1.e-5 * scale) <
                 1.e-9 * scale);
          // Crossing the interior of the step really leaves material.
          const Vec outward(0., 0., mirrored ? 1. : -1.);
          const Vec face = 3. * scale * radial + Vec(0., 0., 10. * scale);
          assert(solid.DistanceToOut(face, outward) < kTolerance);
          assert(std::abs(solid.DistanceToOut(face - 1.e-5 * scale * outward, outward) - 1.e-5 * scale) <
                 1.e-9 * scale);
        }
      }
    }
  }
}

// Touching an outer waist or step must continue through the next material section.
void TestOuterReentrantStepExit()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.001, 1., 1000.}) {
    for (int shape = 0; shape < 4; ++shape) {
      const bool repeated     = shape != 0;
      const Precision z[]     = {0., 10. * scale, (repeated ? 10. : 20.) * scale, 20. * scale};
      const Precision hole    = shape == 3 ? scale : 0.;
      const Precision inner[] = {hole, hole, hole, hole};
      const Precision outer[] = {(shape == 2 ? 10. : 9.) * scale, (shape == 2 ? 10. : 8.) * scale,
                                 (shape == 1 ? 10.
                                  : repeated ? 8.
                                             : 9.) *
                                     scale,
                                 (shape == 1 ? 10. : 9.) * scale};
      for (Precision span : {kPi, kTwoPi}) {
        const int sides       = span < kTwoPi ? 9 : 18;
        const Precision start = 10. * kDegToRad, step = span / sides;
        SimplePolyhedron solid("outer-reentrant", start, span, sides, repeated ? 4 : 3, z, inner, outer);
        for (int i = 1; i < 2 * sides; ++i) {
          const Precision phi = start + .5 * i * step;
          const Vec radial(std::cos(phi), std::sin(phi), 0.);
          const Precision radius = 8. * scale / (i % 2 ? 1. : std::cos(.5 * step));
          const Vec corner       = radius * radial + Vec(0., 0., 10. * scale);
          const Vec seamInterior = 7.5 * scale * radial + Vec(0., 0., 10. * scale);
          assert(solid.Contains(seamInterior) && solid.Inside(seamInterior) == EInside::kInside);
          for (Precision vz : {-1., 1.}) {
            for (Precision slope : {-1.e-6, 0., 1.e-6}) {
              const Vec direction = (slope * radial + Vec(0., 0., vz)).Unit();
              for (Precision offset :
                   {-5. * scale, -1.e-5 * Max(scale, Precision(.1)), 0., 1.e-5 * Max(scale, Precision(.1)), 5. * scale,
                    -.5 * kTolerance, .5 * kTolerance}) {
                const Vec point          = corner + offset * direction;
                const Precision expected = (vz > 0. ? 20. * scale - point.z() : -point.z()) / direction.z();
                Vec normal;
                SurfaceHitView<Precision> hit{&normal}, flag;
                const Precision distance = solid.DistanceToOut(point, direction);
                assert(std::abs(distance - expected) < 1.e-9 * (scale + expected));
                assert(solid.DistanceToOut(point, direction, kInfLength, &hit) == distance);
                assert(solid.DistanceToOut(point, direction, kInfLength, &flag) == distance);
                assert(normal == Vec(0., 0., vz) && hit.fLeftBehind && flag.fLeftBehind);
                const Vec landing = point + distance * direction;
                assert(solid.Inside(landing) == EInside::kSurface);
                assert(std::abs(solid.DistanceToIn(landing + scale * direction, -direction) - scale) < 1.e-8 * scale);
              }
              const Vec outside     = corner - 11. * scale / std::abs(direction.z()) * direction;
              const Precision entry = solid.DistanceToIn(outside, direction);
              assert(std::abs(entry - scale / std::abs(direction.z())) < 1.e-8 * scale);
              const Vec inside = outside + (entry + .01 * scale) * direction;
              assert(std::abs(solid.DistanceToOut(inside, direction) -
                              (20. * scale / std::abs(direction.z()) - .01 * scale)) < 1.e-8 * scale);
            }
          }
          // A radial crossing leaves both incident outer faces and remains a real exit.
          for (Precision vz : {-1., 1.}) {
            if ((shape == 1 && vz > 0.) || (shape == 2 && vz < 0.)) continue;
            const Vec direction    = (radial + Vec(0., 0., vz)).Unit();
            const Precision travel = 1.e-5 * scale;
            assert(std::abs(solid.DistanceToOut(corner - travel * direction, direction) - travel) < 1.e-8 * scale);
          }
          if (shape == 1 || shape == 2) {
            const Vec direction(0., 0., shape == 1 ? -1. : 1.);
            const Vec face = 9. * scale / (i % 2 ? 1. : std::cos(.5 * step)) * radial + Vec(0., 0., 10. * scale);
            assert(std::abs(solid.DistanceToOut(face - scale * direction, direction) - scale) < 1.e-8 * scale);
          }
          // At a vertex, one inward next-section plane must not mask another outward plane.
          if (shape == 0 && i % 2 == 0) {
            const Precision mixedOuter[] = {9. * scale, 8. * scale, 20. * scale};
            SimplePolyhedron mixed("mixed-vertex", start, span, sides, 3, z, inner, mixedOuter);
            const Vec tangent(-radial.y(), radial.x(), 0.);
            for (Precision sense : {-1., 1.}) {
              const Vec direction = (sense * tangent + Vec(0., 0., -1.)).Unit();
              const Vec point     = corner - 2. * scale * direction;
              assert(mixed.Inside(point) == EInside::kInside);
              assert(std::abs(mixed.DistanceToOut(point, direction) - 2. * scale) < 1.e-8 * scale);
              const Precision outsideTravel = 1.e-3 * Max(scale, Precision(.1));
              const Vec outside             = corner + outsideTravel * direction;
              assert(mixed.Inside(outside) == EInside::kOutside);
              assert(std::abs(mixed.DistanceToIn(outside, -direction) - outsideTravel) < 1.e-8 * scale);
            }
          }
        }
      }
    }
  }
}

void TestInnerEdgeExit()
{
  using namespace vecgeom;
  using Vec     = Vector3D<Precision>;
  Precision z[] = {-7., 7.}, inner[] = {1., 2.}, outer[] = {4., 6.};
  SimplePolyhedron solid("inner-edge", .2, kTwoPi, 3, 2, z, inner, outer);
  const Vec point(-2.6483439053679909, 2.9977115536522541, 7.);
  const Vec direction(-0.0049696404292296492, 0.97042087377345454, -0.24136824650058905);
  // The ray leaves one inner facet's finite edge, but does not enter the hole.
  // Its first material exit is the outer shell, not the starting inner vertex.
  assert(std::abs(solid.DistanceToOut(point, direction) - 4.1974732313405552) < 1.e-12);

  // Both directions around each inner edge, including its endcap vertices.
  // The expected exit is obtained from the analytical outer half-spaces.
  for (int sides : {3, 8, 32}) {
    for (Precision phi : {Precision(1.2), Precision(4.2), kTwoPi}) {
      const Precision half = phi / (2 * sides);
      // At an axial tip more than two inner planes meet. A sideward ray
      // enters material, whereas an axial ray goes straight into the hole.
      Precision tipZ[] = {0., 7.}, tipInner[] = {0., 2.}, tipOuter[] = {4., 6.};
      SimplePolyhedron tip("inner-tip", .2, phi, sides, 2, tipZ, tipInner, tipOuter);
      Vec tipDirection(std::cos(.2 + phi / 2), std::sin(.2 + phi / 2), .05);
      tipDirection.Normalize();
      Precision tipExit = 7. / tipDirection.z();
      for (int face = 0; face < sides; ++face) {
        Precision a          = .2 + (2 * face + 1) * half;
        Precision projection = Vec(std::cos(a), std::sin(a), -2. / 7.).Dot(tipDirection);
        if (projection > 0.) tipExit = Min(tipExit, Precision(4.) / projection);
      }
      assert(std::abs(tip.DistanceToOut(Vec(0.), tipDirection) - tipExit) < 1.e-10);
      assert(std::abs(tip.DistanceToOut(Vec(0.), Vec(0., 0., 1.))) < kTolerance);
      for (Precision scale : {0.001, 1., 1000.}) {
        Precision zs[] = {-7 * scale, 7 * scale};
        Precision ri[] = {scale, 2 * scale}, ro[] = {4 * scale, 6 * scale};
        SimplePolyhedron shape("inner-edge-family", .2, phi, sides, 2, zs, ri, ro);
        for (int edge = 1; edge < sides; ++edge) {
          Precision angle = .2 + 2 * half * edge;
          Vec radial(std::cos(angle), std::sin(angle), 0.);
          Vec tangent(-radial.y(), radial.x(), 0.);
          for (Precision height : {-7., 0., 7.}) {
            Vec p = scale * (1.5 + height / 14.) / std::cos(half) * radial;
            p.z() = height * scale;
            for (Precision sense : {-1., 1.}) {
              Vec d              = (sense * tangent + Vec(0., 0., -.05 * height / 7.)).Unit();
              Precision expected = kInfLength;
              for (int face = 0; face < sides; ++face) {
                Precision a = .2 + (2 * face + 1) * half;
                Vec plane(std::cos(a), std::sin(a), -1. / 7.);
                Precision projection = plane.Dot(d);
                if (projection > 0.) expected = Min(expected, (5 * scale - plane.Dot(p)) / projection);
              }
              if (d.z() != 0.) expected = Min(expected, (std::copysign(7 * scale, d.z()) - p.z()) / d.z());
              // Partial-phi shapes can exit through a cut before the outer shell.
              if (phi < kTwoPi) {
                for (Precision cut : {.2, .2 + phi}) {
                  Vec n(-std::sin(cut), std::cos(cut), 0.);
                  Precision proj = n.Dot(d);
                  if (proj == 0.) continue;
                  Precision t = -n.Dot(p) / proj;
                  Vec q       = p + t * d;
                  if (t > kTolerance && q.x() * std::cos(cut) + q.y() * std::sin(cut) > 0.) expected = Min(expected, t);
                }
              }
              assert(expected > 100 * kTolerance);
              for (Precision shift : {0., 1.e-7 * scale}) {
                Vec start = p + shift * d;
                assert(std::abs(shape.DistanceToOut(start, d) - (expected - shift)) < 1.e-8 * scale);
                Vec normal(11., 22., 33.);
                SurfaceHitView<Precision> hit{&normal}, flag;
                assert(std::abs(shape.DistanceToOut(start, d, kInfLength, &hit) - (expected - shift)) < 1.e-8 * scale);
                assert(std::abs(shape.DistanceToOut(start, d, kInfLength, &flag) - (expected - shift)) < 1.e-8 * scale);
                assert(hit.fLeftBehind == flag.fLeftBehind);
                // Every exit reports a unit outward normal, supporting or not.
                assert(std::abs(normal.Mag2() - 1.) < 1.e-12);
                assert(normal.Dot(d) > 0.);
              }
              // A radial inward direction really enters the hole at this edge.
              Vec intoHole = (-radial + Vec(0., 0., -.05 * height / 7.)).Unit();
              assert(std::abs(shape.DistanceToOut(p, intoHole)) < kTolerance);
            }
          }
        }
      }
    }
  }
}

// Shallow rays from starts inside a face's tolerance band, near a z step
// (ALICE TGeoPgon, 8 sides) and near a phi-face seam between z segments
// (CMS HCAL endcap cable, 1 side). As Geant4: the first reaches the wider
// section before its plane hit and runs on to the far cap.
void TestSurfaceBandExits()
{
  using namespace vecgeom;
  using Vec              = Vector3D<Precision>;
  const Precision inBand = 5.e-10;
  Precision z1[] = {6050., 6200., 6200., 7060.}, rmin1[] = {6000., 6000., 6000., 6000.},
            rmax1[] = {7035., 7035., 7855., 7855.};
  SimplePolyhedron step("z-step", 22.5 * kDegToRad, kTwoPi, 8, 4, z1, rmin1, rmax1);
  const Vec stepNormal(0.70710678118654791, 0.70710678118654713, 0.);
  const Vec stepStart = Vec(4709.5717319808446, 5239.4206793138801, 6199.9994486550495) - inBand * stepNormal;
  const Vec stepDir = (Vec(-0.32645954540593075, 0.3264595454059312, 0.88704471726441492) + 2.e-9 * stepNormal).Unit();
  assert(step.Inside(stepStart) == EInside::kSurface);
  assert(ApproxEqual(step.DistanceToOut(stepStart, stepDir), 969.512060223));

  Precision z2[]    = {3242., 3347.8, 3347.8, 3436.4, 3436.4, 3770.42, 3816.02, 4462.99, 4493.47, 5541.};
  Precision rmin2[] = {1775., 1775., 1775., 1775., 1838.8, 1838.8, 1838.8, 2770.7, 2813.42, 2813.42};
  Precision rmax2[] = {1866.5, 1866.5, 1927.4, 1927.4, 1927.4, 1927.4, 1987.89, 2876.5, 2876.5, 2876.5};
  SimplePolyhedron seam("phi-seam", 350. * kDegToRad, 20. * kDegToRad, 1, 10, z2, rmin2, rmax2);
  const Vec seamNormal(-0.17364817766692903, 0.98480775301220824, 0.);
  const Vec seamStart = Vec(2795.4895942876624, 492.92023976267456, 4463.0174916511351) - inBand * seamNormal;
  assert(seam.Inside(seamStart) == EInside::kSurface);
  const Vec seamDir(-0.70873787839808078, -0.12496960818080255, -0.69431492620778668);
  assert(seam.Inside(seamStart + seam.DistanceToOut(seamStart, seamDir) * seamDir) == EInside::kSurface);
}

// A ray sliding in a band on the material side reaches material past a kink without crossing any face.
void TestBandPastKink()
{
  using namespace vecgeom;
  using Vec     = Vector3D<Precision>;
  Precision z[] = {-4., -1., 0., 1., 4.}, rmin[] = {1., .75, .5, .75, 1.}, rmax[] = {1.5, 1.5, 1.5, 1.5, 1.5};
  SimplePolyhedron wall("hole-wall", 15. * kDegToRad, 340. * kDegToRad, 5, 5, z, rmin, rmax);
  const Vec wallStart(0.27569889348202747, -0.7828846999412028, -0.82777434761580637);
  const Vec wallDir(0.65694061301379214, 0.70067939805821244, -0.27834764613670504);
  assert(wall.Inside(wallStart) == EInside::kSurface);
  assert(wall.DistanceToIn(wallStart, wallDir) == 0.);

  Precision z2[] = {6050., 6200., 6200., 7060.}, rmin2[] = {6000., 6000., 6000., 6000.},
            rmax2[] = {7035., 7035., 7855., 7855.};
  SimplePolyhedron ring("step-ring", 0., kTwoPi, 8, 4, z2, rmin2, rmax2);
  const Vec radial(std::cos(22.5 * kDegToRad), std::sin(22.5 * kDegToRad), 0.);
  const Vec ringStart = 7500. * radial + Vec(0., 0., 6200. + .75 * kTolerance);
  assert(ring.Inside(ringStart) == EInside::kSurface);
  assert(ring.DistanceToIn(ringStart, (Vec(0., 0., 1.e-12) - radial).Unit()) == 0.);

  // Past a corner, moving away: on Vc the same as in the scalar face loop.
  Precision z3[] = {-80., 80.}, rmin3[] = {3., 3.}, rmax3[] = {10., 10.};
  SimplePolyhedron square("corner", -kPi / 4, kTwoPi, 4, 2, z3, rmin3, rmax3);
  const Vec cornerStart(10. - .75 * kTolerance, 10. + .5 * kTolerance, 0.);
  const Vec away = Vec(-1.e-12, 1., 0.).Unit();
  assert(square.Inside(cornerStart) == EInside::kSurface);
  assert(square.DistanceToIn(cornerStart, away) >= kInfLength);
  assert(square.DistanceToOut(cornerStart, away) == 0.);
}

// A shallow ray can reach an endcap next to the hole before crossing a lateral.
void TestEndcapNextToHole()
{
  using namespace vecgeom;
  using Vec     = Vector3D<Precision>;
  Precision z[] = {-8., 0., 8.}, inner[] = {1., 1., 1.}, outer[] = {5., 6., 5.};
  SimplePolyhedron solid("cap-hole", 0., kTwoPi, 6, 3, z, inner, outer);
  const Vec point(.35866473472750393, -1.0000000320000002, 4.8975540247300353);
  const Vec direction(0., 1.e-8, 1.);
  const Precision expected = (8. - point.z()) / direction.z();
  Vec normal(11., 22., 33.);
  SurfaceHitView<Precision> hit{&normal}, flag;
  assert(solid.Inside(point) == EInside::kInside);
  assert(std::abs(solid.DistanceToOut(point, direction) - expected) < 1.e-12);
  assert(std::abs(solid.DistanceToOut(point, direction, kInfLength, &hit) - expected) < 1.e-12);
  assert(std::abs(solid.DistanceToOut(point, direction, kInfLength, &flag) - expected) < 1.e-12);
  assert(normal == Vec(0., 0., 1.) && hit.fLeftBehind && flag.fLeftBehind);
  for (Precision sign : {Precision(-1.), Precision(1.)}) {
    for (Precision gap : {Precision(.25), Precision(.75), Precision(2.)}) {
      const Vec start(.2, -1. - 32. * kTolerance, sign * (8. - (32. - gap) * kTolerance / 1.e-8));
      const Vec ray(0., 1.e-8, sign);
      const Precision capDistance = (sign * 8. - start.z()) / ray.z();
      assert(std::abs(solid.DistanceToOut(start, ray) - capDistance) < 1.e-12);
    }
    // Crossing the hole before the cap must still select the physical lateral.
    const Vec start(.2, -1. - 32. * kTolerance, sign * 4.);
    assert(std::abs(solid.DistanceToOut(start, Vec(0., 1.e-8, sign)) - 32. * kTolerance / 1.e-8) < 1.e-7);
    // A cap projection clearly in the hole cannot become an entry.
    assert(solid.DistanceToIn(Vec(.2, -1. + 32. * kTolerance, sign * 9.), Vec(0., 0., -sign)) == kInfLength);
  }
}

// Face planes must pass through their own corners, also for a 0.01 mm tall
// segment 2.4 m from the axis (CMS HGCAL absorber).
void TestThinSegmentPlanes()
{
  using namespace vecgeom;
  Precision z[]    = {-30.3500000000004, 30.3399999999992, 30.3399999999992, 30.3500000000004};
  Precision rmin[] = {418.6, 418.6, 483.4, 483.4};
  Precision rmax[] = {2302.25130044812, 2378.81578467479, 2378.81578467479, 2378.82840034199};
  SimplePolyhedron solid("thin-segment", 0., kTwoPi, 36, 4, z, rmin, rmax);
  auto const *polyhedron = static_cast<UnplacedPolyhedron const *>(solid.GetUnplacedVolume());
  for (int segment = 0; segment < polyhedron->GetZSegmentCount(); ++segment) {
    auto const &faces = polyhedron->GetZSegment(segment).outer;
    for (int i = 0; i < faces.size(); ++i)
      for (int c = 0; c < 4; ++c)
        assert(std::abs(faces.GetCorners()[c][i].Dot(faces.GetNormal(i)) + faces.GetDistance(i)) < 1.e-11);
  }
}

template <class Polyhedra_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestPolyhedra()
{
  Precision tolerance = vecgeom::kTolerance;
  Precision RMINVec[8];
  RMINVec[0] = 30;
  RMINVec[1] = 30;
  RMINVec[2] = 0;
  RMINVec[3] = 0;
  RMINVec[4] = 0;
  RMINVec[5] = 0;
  RMINVec[6] = 40;
  RMINVec[7] = 40;

  Precision RMAXVec[8];
  RMAXVec[0] = 70;
  RMAXVec[1] = 70;
  RMAXVec[2] = 70;
  RMAXVec[3] = 40;
  RMAXVec[4] = 40;
  RMAXVec[5] = 80;
  RMAXVec[6] = 80;
  RMAXVec[7] = 60;

  Precision Z_Values[8];
  Z_Values[0] = -30;
  Z_Values[1] = -20;
  Z_Values[2] = -10;
  Z_Values[3] = 0;
  Z_Values[4] = 10;
  Z_Values[5] = 20;
  Z_Values[6] = 30;
  Z_Values[7] = 40;

  Precision sphi      = 0.0;
  Precision dphi      = kPi / 4.;
  Precision halfdphi  = 0.5 * dphi / 5.;
  Polyhedra_t *MyPGon = new Polyhedra_t("MyPGon", sphi, dphi, 5, 8, Z_Values, RMINVec, RMAXVec);

  Precision RMINVec0[2];
  RMINVec0[0] = 1;
  RMINVec0[1] = 1;

  Precision RMAXVec0[2];
  RMAXVec0[0] = 2;
  RMAXVec0[1] = 2;

  Precision Z_Values0[2];
  Z_Values0[0] = -1;
  Z_Values0[1] = 1;

  Precision sphi0 = 0.0;
  Precision dphi0 = kPi;

  Polyhedra_t *MyPGon0 = new Polyhedra_t("MyPGon0", sphi0, dphi0, 2, 2, Z_Values0, RMINVec0, RMAXVec0);

  Precision RMINVec1[3];
  RMINVec1[0] = 0;
  RMINVec1[1] = 0;
  RMINVec1[2] = 0;

  Precision RMAXVec1[3];
  RMAXVec1[0] = 2;
  RMAXVec1[1] = 1;
  RMAXVec1[2] = 2;

  Precision Z_Values1[3];
  Z_Values1[0] = -1;
  Z_Values1[1] = 0;
  Z_Values1[2] = 1;

  Precision sphi1 = 0.;
  Precision dphi1 = 2 * kPi;

  Polyhedra_t *MyPGon1 = new Polyhedra_t("MyPGon1", sphi1, dphi1, 4, 3, Z_Values1, RMINVec1, RMAXVec1);

  // Shallow entry through a phi face from a start within tolerance of the plane,
  // near the face's inner edge (CMS HB layer): the face must not be missed by
  // testing its bounds at a root projected along the ray off the face.
  {
    const Precision zHB[]    = {0., 3215.42718534803, 3319.77038336093};
    const Precision rminHB[] = {1851.5, 1851.5, 1911.5};
    const Precision rmaxHB[] = {1911.5, 1911.5, 1911.5};
    Polyhedra_t hbLayer("HB layer", (kPi / 180.) * 350.044306935597, (kPi / 180.) * 19.9113861288053, 1, 3, zHB, rminHB,
                        rmaxHB);
    // The 2e-9 tilt maps a 1e-12 plane offset to ~1e-3 along the ray.
    VECGEOM_ASSERT(hbLayer.DistanceToIn(Vec_t(1851.5001521305533, 324.99334857257787, 2977.6398210827065),
                                        Vec_t(0.34029524263876465, 0.05973193495102571, 0.93841954571738917)) < 1.e-2);
  }

  Polyhedra_t *pgonBigDPhi  = new Polyhedra_t("VECGEOM-574 big dphi", 1., 360., 4, 3, Z_Values1, RMINVec1, RMAXVec1);
  auto const &pgonBigStruct = pgonBigDPhi->GetUnplacedVolume()->GetStruct();
  VECGEOM_ASSERT(!pgonBigStruct.fHasPhiCutout);
  VECGEOM_ASSERT(ApproxEqual<Precision>(pgonBigStruct.fPhiStart, 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(pgonBigStruct.fPhiDelta, vecgeom::kTwoPi));

  Polyhedra_t *pgonNegativeDPhi =
      new Polyhedra_t("VECGEOM-574 negative dphi", 1., -1., 4, 3, Z_Values1, RMINVec1, RMAXVec1);
  auto const &pgonNegativeStruct = pgonNegativeDPhi->GetUnplacedVolume()->GetStruct();
  VECGEOM_ASSERT(!pgonNegativeStruct.fHasPhiCutout);
  VECGEOM_ASSERT(ApproxEqual<Precision>(pgonNegativeStruct.fPhiStart, 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(pgonNegativeStruct.fPhiDelta, vecgeom::kTwoPi));

  constexpr int Nrz = 4, Nside = 6;
  Precision zz[Nrz] = {10, -10, -10, 10};
  Precision rr[Nrz] = {15, 15, 0, 0};

  vecgeom::SimplePolyhedron *MyPGon2 =
      new vecgeom::SimplePolyhedron("Hexagonal prism", sphi1, dphi1, Nside, Nrz, rr, zz);

  // std::cout << "=== Polyhedron: \n";
  // std::cout << *MyPGon2 << std::endl;

  Precision RMINVec3[4]  = {1., 0.5, 0., 0.};
  Precision RMAXVec3[4]  = {2., 1., 2., 2.};
  Precision Z_Values3[4] = {-1., 0., 0., 1.};

  Precision sphi3 = -kPi / 4;
  Precision dphi3 = 2 * kPi;

  Polyhedra_t *MyPGon3 = new Polyhedra_t("MyPGon3", sphi3, dphi3, 4, 4, Z_Values3, RMINVec3, RMAXVec3);
  std::cout << "=== Polyhedron3: \n";
  std::cout << *MyPGon3 << std::endl;
  VECGEOM_ASSERT(MyPGon3->GetUnplacedVolume()->GetStruct().fSameZ[1]);

  Precision RMINVec4[12]  = {0., 0., 0., 0., 0., 1., 1., 0., 0., 0., 0., 0.};
  Precision RMAXVec4[12]  = {5., 5., 2., 4., 4., 2., 2., 2., 5., 5., 2., 0.};
  Precision Z_Values4[12] = {-10., -9., -9., -8., -7., -7., 0., 1., 1., 2., 2., 10.};

  Precision sphi4 = -kPi / 4;
  Precision dphi4 = 2 * kPi;

  Polyhedra_t *MyPGon4 = new Polyhedra_t("MyPGon4", sphi4, dphi4, 4, 12, Z_Values4, RMINVec4, RMAXVec4);

  std::cout << "=== Polyhedron4: \n";
  std::cout << *MyPGon4 << std::endl;
  auto const &pgon_struct = MyPGon4->GetUnplacedVolume()->GetStruct();
  VECGEOM_ASSERT(pgon_struct.fSameZ[1] && pgon_struct.fSameZ[4] && pgon_struct.fSameZ[7] && pgon_struct.fSameZ[9]);

  // VECGEOM-656: discard terminal repeated-z sections, which have no material.
  constexpr int steppedNz          = 8;
  Precision steppedZ[steppedNz]    = {-500., -500., -500. / 3., -500. / 3., 500. / 3., 500. / 3., 500., 500.};
  Precision steppedRmin[steppedNz] = {0., 0., 0., 0., 0., 0., 0., 0.};
  Precision steppedRmax[steppedNz] = {160., 190., 240., 270., 240., 270., 160., 190.};
  Polyhedra_t steppedTerminal("VECGEOM-656 terminal step", 25. * vecgeom::kDegToRad, 270. * vecgeom::kDegToRad, 12,
                              steppedNz, steppedZ, steppedRmin, steppedRmax);
  auto const &steppedStruct = steppedTerminal.GetUnplacedVolume()->GetStruct();
  Precision expectedZ[]     = {-500., -500. / 3., -500. / 3., 500. / 3., 500. / 3., 500.};
  Precision expectedRmax[]  = {190., 240., 270., 240., 270., 160.};
  VECGEOM_ASSERT(steppedStruct.fZPlanes.size() == 6);
  VECGEOM_ASSERT(steppedStruct.fZSegments.size() == 5);
  for (int i = 0; i < steppedStruct.fZPlanes.size(); ++i) {
    VECGEOM_ASSERT(ApproxEqual<Precision>(steppedStruct.fZPlanes[i], expectedZ[i]));
    VECGEOM_ASSERT(ApproxEqual<Precision>(steppedStruct.fRMin[i], 0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(steppedStruct.fRMax[i], expectedRmax[i]));
  }
  VECGEOM_ASSERT(steppedStruct.fZPlanes[0] < steppedStruct.fZPlanes[1]);
  VECGEOM_ASSERT(steppedStruct.fZPlanes[4] < steppedStruct.fZPlanes[5]);
  VECGEOM_ASSERT(steppedStruct.fSameZ[1] && steppedStruct.fSameZ[3]);
  // The RZ-outline fast path is conservative (not exact) near a facet's
  // own angular edge: the projection formula treats the facet as if it
  // were angularly unbounded, so it can underestimate close to a corner.
  // This point is 2.5 deg from its facet's boundary; the true value
  // (confirmed against the exact per-facet 3D algorithm) is
  // 310.20870241940463 -- this asserts the fast path's own, still safely
  // conservative, value.
  VECGEOM_ASSERT(
      ApproxEqual<Precision>(steppedTerminal.SafetyToIn(Vec_t(-400., 0., 700.)), Precision(308.84799290263288)));

  auto bufferSize = vecgeom::AlignedAllocator::aligned_sizeof<vecgeom::PolyhedronStruct<Precision>>(
      1, vecgeom::kAlignmentBoundary, 25. * vecgeom::kDegToRad, 270. * vecgeom::kDegToRad, 12, steppedNz, steppedZ,
      steppedRmin, steppedRmax);
  vecgeom::UnplacedPolyhedron alignedPolyhedron(25. * vecgeom::kDegToRad, 270. * vecgeom::kDegToRad, 12, steppedNz,
                                                steppedZ, steppedRmin, steppedRmax, bufferSize, nullptr);
  VECGEOM_ASSERT(alignedPolyhedron.GetZPlanes().size() == 6);
  VECGEOM_ASSERT(alignedPolyhedron.GetZSegmentCount() == 5);

  // Check Cubic volume
  // Precision vol;
  // vol = MyPGon->Capacity();
  std::cout.precision(20);
  std::cout << "Complex Polyhedron Capacity =" << MyPGon->Capacity() << std::endl;
  // VECGEOM_ASSERT(ApproxEqual(vol,155138.6874225));

  // Check Surface area
  // vol=MyPGon->SurfaceArea();
  // VECGEOM_ASSERT(ApproxEqual(vol,1284298.5697));
  std::cout << "Complex Polyhedron SurfaceArea =" << MyPGon->SurfaceArea() << std::endl;

  // Check Cubic volume

  // vol = MyPGon0->Capacity();
  std::cout.precision(20);
  std::cout << "Simple Polyhedron(HalfBox) Capacity =" << MyPGon0->Capacity() << " has to be 12" << std::endl;
  std::cout << "Less Simple Polyhedron(2 cut pyramids) Capacity =" << MyPGon1->Capacity() << " has to be 18, ..."
            << std::endl;
  // VECGEOM_ASSERT(ApproxEqual(vol,155138.6874225));

  // Check Surface area
  // vol=MyPGon0->SurfaceArea();
  // VECGEOM_ASSERT(ApproxEqual(vol,1284298.5697));
  std::cout << "Simple Polyhedron(Half) SurfaceArea =" << MyPGon0->SurfaceArea() << " has to be 41.6585425"
            << std::endl;
  std::cout << "Less Simple Polyhedron(2 cut pyramids) SurfaceArea =" << MyPGon1->SurfaceArea()
            << " has to be 65.941..." << std::endl;
  // Asserts
  Vec_t p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12, p13, p14, dirx, diry, dirz;
  p1  = Vec_t(0, 0, -5);
  p2  = Vec_t(50, 0, 40);
  p3  = Vec_t(5, 1, 20);
  p4  = Vec_t(45, 5, 30);
  p5  = Vec_t(0, 0, 30);
  p6  = Vec_t(41, 0, 10);
  p7  = Vec_t(0, 0, 0);
  p8  = Vec_t(15, 0, 0);
  p9  = Vec_t(0, 0.1, 1);
  p10 = Vec_t(0, 0.1, -0.9 * vecgeom::kTolerance);
  p11 = Vec_t(0, 1.1, -1 - 0.9 * vecgeom::kTolerance);
  p12 = Vec_t(0, 0.6, 0);
  p13 = Vec_t(0, 0.6, 1 + 1.1 * vecgeom::kTolerance);
  p14 = Vec_t(0, 0.1, 1 - 0.5 * vecgeom::kTolerance);

  dirx = Vec_t(1, 0, 0);
  diry = Vec_t(0, 1, 0);
  dirz = Vec_t(0, 0, 1);

  // Check Extent and cached BBox
  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  MyPGon->Extent(minExtent, maxExtent);
  MyPGon->GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  std::cout << "polyhedra Extent():  min=" << minExtent << " max=" << maxExtent << std::endl;
  // In VecGeom the extent is minimal
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(0, 0, -30)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(80. / cos(halfdphi), 40. * sqrt(2.) / cos(halfdphi), 40)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  // Check Inside
  const char *sInside[4] = {"none", "inside", "surface", "outside"};
  std::cout << " EInside values:  kInside=" << vecgeom::EInside::kInside << ", kSurface=" << vecgeom::EInside::kSurface
            << ", kOutside=" << vecgeom::EInside::kOutside << "\n";
  std::cout << " MyPGon->Inside(" << p1 << ") = " << sInside[MyPGon->Inside(p1)] << "\n";
  std::cout << " MyPGon->Inside(" << p2 << ") = " << sInside[MyPGon->Inside(p2)] << "\n";
  std::cout << " MyPGon->Inside(" << p3 << ") = " << sInside[MyPGon->Inside(p3)] << "\n";
  std::cout << " MyPGon->Inside(" << p4 << ") = " << sInside[MyPGon->Inside(p4)] << "\n";
  std::cout << " MyPGon->Inside(" << p5 << ") = " << sInside[MyPGon->Inside(p5)] << "\n";
  std::cout << " MyPGon->Inside(" << p6 << ") = " << sInside[MyPGon->Inside(p6)] << "\n";
  std::cout << " MyPGon2->Inside(" << p7 << ") = " << sInside[MyPGon2->Inside(p7)] << "\n";
  std::cout << " MyPGon2->Inside(" << p8 << ") = " << sInside[MyPGon2->Inside(p8)] << "\n";
  std::cout << " MyPGon3->Inside(" << p9 << ") = " << sInside[MyPGon3->Inside(p9)] << "\n";
  std::cout << " MyPGon3->Inside(" << p10 << ") = " << sInside[MyPGon3->Inside(p10)] << "\n";
  std::cout << " MyPGon3->Inside(" << p11 << ") = " << sInside[MyPGon3->Inside(p11)] << "\n";
  std::cout << " MyPGon3->Inside(" << p12 << ") = " << sInside[MyPGon3->Inside(p12)] << "\n";
  std::cout << " MyPGon3->Inside(" << p13 << ") = " << sInside[MyPGon3->Inside(p13)] << "\n";
  std::cout << " MyPGon3->Contains(" << p14 << ") = " << MyPGon3->Contains(p14) << "\n";

  VECGEOM_ASSERT(MyPGon->Inside(p1) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(MyPGon->Inside(p2) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(MyPGon->Inside(p3) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(MyPGon->Inside(p4) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(MyPGon->Inside(p5) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(MyPGon->Inside(p6) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(MyPGon2->Inside(p7) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(MyPGon2->Inside(p8) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(MyPGon3->Inside(p9) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(MyPGon3->Inside(p10) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(MyPGon3->Inside(p11) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(MyPGon3->Inside(p12) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(MyPGon3->Inside(p13) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(MyPGon3->Contains(p14));

  // Check that Inside and Contains agree for points around phi tolerance.
  {
    // Note: the point below is at 2 * kTolerance / sqrt(2) distance from boundary, so inside
    Vec_t pPhiInside(20 + 2 * tolerance, 20, 5);
    std::cout << " MyPGon->Contains(" << pPhiInside << ") = " << MyPGon->Contains(pPhiInside) << "\n";
    std::cout << " MyPGon->Inside(" << pPhiInside << ") = " << MyPGon->Inside(pPhiInside) << "\n";

    VECGEOM_ASSERT(MyPGon->Contains(pPhiInside));
    VECGEOM_ASSERT(MyPGon->Inside(pPhiInside) == vecgeom::EInside::kInside);
  }

  {
    Vec_t pPhiSurface(20, 20, 5);
    std::cout << " MyPGon->Contains(" << pPhiSurface << ") = " << MyPGon->Contains(pPhiSurface) << "\n";
    std::cout << " MyPGon->Inside(" << pPhiSurface << ") = " << MyPGon->Inside(pPhiSurface) << "\n";

    VECGEOM_ASSERT(MyPGon->Inside(pPhiSurface) == vecgeom::EInside::kSurface);
  }

  {
    // Note: the point below is at 2 * kTolerance / sqrt(2) distance from boundary, so outside
    Vec_t pPhiOutside(20 - 2 * tolerance, 20, 5);
    std::cout << " MyPGon->Contains(" << pPhiOutside << ") = " << MyPGon->Contains(pPhiOutside) << "\n";
    std::cout << " MyPGon->Inside(" << pPhiOutside << ") = " << MyPGon->Inside(pPhiOutside) << "\n";

    VECGEOM_ASSERT(!MyPGon->Contains(pPhiOutside));
    VECGEOM_ASSERT(MyPGon->Inside(pPhiOutside) == vecgeom::EInside::kOutside);
  }

  // Check DistanceToIn
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToIn(p1, dirx))) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToIn(p1, -diry))) < tolerance);
  // Point on top endcap moving horizontally: either enter at 0 or not enter at all
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToIn(p2, diry))) < tolerance ||
                 std::fabs((MyPGon->DistanceToIn(p2, diry))) > 1.E10);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToIn(p5, dirx) - 40.12368793931)) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToIn(p6, -dirx) - 0.87631206069)) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToIn(p6, dirz) - 0.218402670765)) < tolerance);

  // Check DistanceToOut
  Vec_t normal;
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToOut(p1, -dirx))) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToOut(p3, -diry) - 1.)) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToOut(p3, dirz) - 1.27382374146)) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToOut(p4, dirz) - 10.)) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToOut(p4, dirx) - 34.8538673445)) < tolerance);
  VECGEOM_ASSERT(std::fabs((MyPGon->DistanceToOut(p4, diry) - 40.)) < tolerance);
  VECGEOM_ASSERT(MyPGon2->DistanceToOut(p7, dirx) > 0);
  VECGEOM_ASSERT(MyPGon2->DistanceToOut(p7, diry) > 0);
  VECGEOM_ASSERT(MyPGon2->DistanceToOut(p7, dirz) > 0);
  std::cout << "MyPGon2->DistanceToOut(p7, dirx) = " << MyPGon2->DistanceToOut(p7, dirx) << std::endl;
  std::cout << "MyPGon2->DistanceToOut(p7, diry) = " << MyPGon2->DistanceToOut(p7, diry) << std::endl;
  std::cout << "MyPGon2->DistanceToOut(p7, dirz) = " << MyPGon2->DistanceToOut(p7, dirz) << std::endl;

#ifdef SCAN_SOLID
  std::cout << "\n=======     Polyhedra SCAN test      ========";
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
    in = MyPGon->Inside(pt);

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
  Vec_t dir(1. / std::sqrt(2.), 1. / std::sqrt(2.), 0);
  Precision d;
  int z;

  std::cout << "\nPdep is (0, 0, z)";
  std::cout << "\nDir is (1, 1, 0)\n";

  for (z = -30; z <= 50; z += 5) {
    // start.setZ(z);
    start.Set(0, 0, z);

    in = MyPGon->Inside(start);
    std::cout << "x=" << start.x() << "  y=" << start.y() << "  z=" << start.z();

    if (in == vecgeom::EInside::kInside) {
      std::cout << " is inside";

      d = MyPGon->DistanceToOut(start, dir);
      std::cout << "  distance to out=" << d;
      d = MyPGon->SafetyToOut(start);
      std::cout << "  closest distance to out=" << d << std::endl;
    } else if (in == vecgeom::EInside::kOutside) {
      std::cout << " is outside";

      d = MyPGon->DistanceToIn(start, dir);
      std::cout << "  distance to in=" << d;
      d = MyPGon->SafetyToIn(start);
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
    d2 = MyPGon->DistanceToIn(start2, dir2);
    std::cout << "  distance to in=" << d2;
    d2 = MyPGon->SafetyToIn(start2);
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
    d3 = MyPGon->DistanceToIn(start3, dir3);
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
    // G4Precision phi=pi/180.*rad;
    //  G4Precision phi=0.0000000001*pi/180.*rad;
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
      in = MyPGon->Inside(start4);
      if (in == vecgeom::EInside::kInside) {
        std::cout << " is inside";
        d4 = MyPGon->DistanceToOut(start4, dir4);
        std::cout << "  distance to out=" << d4;
        d4 = MyPGon->SafetyToOut(start4);
        std::cout << " closest distance to out=" << d4 << std::endl;
      } else if (in == vecgeom::EInside::kOutside) {
        std::cout << " is outside";
        d4 = MyPGon->DistanceToIn(start4, dir4);
        std::cout << "  distance to in=" << d4;
        d4 = MyPGon->SafetyToIn(start4);
        std::cout << " closest distance to in=" << d4 << std::endl;
      } else {
        std::cout << " is on the surface";
        d4 = MyPGon->DistanceToIn(start4, dir4);
        std::cout << "  distance to in=" << d4;
        d4 = MyPGon->SafetyToIn(start4);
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
      in = MyPGon->Inside(start5);
      if (in == vecgeom::EInside::kInside) {
        std::cout << " is inside";
        d5 = MyPGon->DistanceToOut(start5, dir5);
        std::cout << "  distance to out=" << d5;
        d5 = MyPGon->SafetyToOut(start5);
        std::cout << " closest distance to out=" << d5 << std::endl;
      } else if (in == vecgeom::EInside::kOutside) {
        std::cout << " is outside";
        d5 = MyPGon->DistanceToIn(start5, dir5);
        std::cout << "  distance to in=" << d5;
        d5 = MyPGon->SafetyToIn(start5);
        std::cout << " closest distance to in=" << d5 << std::endl;
      } else {
        std::cout << " is on the surface";
        d5 = MyPGon->DistanceToIn(start5, dir5);
        std::cout << "  distance to in=" << d5;
        d5 = MyPGon->SafetyToIn(start5);
        std::cout << " closest distance to in=" << d5 << std::endl;
      }
    }
  }
#endif

  // Knife edge (rmin = rmax at the top plane, CMS HB layer): rays leaving the
  // 30 deg material wedge through either face must not enter at zero.
  {
    const Precision zKnife[]    = {0., 3215.42718534803, 3319.77038336093};
    const Precision rminKnife[] = {1851.5, 1851.5, 1911.5};
    const Precision rmaxKnife[] = {1911.5, 1911.5, 1911.5};
    Polyhedra_t knife("HB layer", 350.044306935597 * kPi / 180., 19.9113861288053 * kPi / 180., 1, 3, zKnife, rminKnife,
                      rmaxKnife);
    VECGEOM_ASSERT(knife.DistanceToIn(Vec_t(1911.4999999999991, -102.56395882887082, 3319.7703833609298),
                                      Vec_t(0.85745092816668977, -0.13069516231984638, -0.49769135046961754)) ==
                   vecgeom::kInfLength);
    VECGEOM_ASSERT(knife.DistanceToIn(Vec_t(1911.4999999999984, -222.62146519796948, 3319.7703833609298),
                                      Vec_t(-0.47577005405214667, -0.43635061749770804, -0.76370216333108965)) ==
                   vecgeom::kInfLength);
  }

  delete MyPGon;
  delete MyPGon0;
  delete MyPGon1;
  delete MyPGon2;
  delete MyPGon3;

  return true;
}

// Regression coverage for SafetyToIn/SafetyToOut's phi-closed fast path
// (SafetyToRZOutlineSquared), which replaces the old per-facet 3D
// quadrilateral sweep (SafetyToZSegmentSquared, preceded by a full
// InsideSegPhi classification) with a single sweep over the solid's
// closed 2D (r, z) cross-section outline, matching native G4Polyhedra's
// DistanceToRZSections/ProjectToRZRadius approach for the distance
// itself. Unlike native (confirmed empirically: G4Polyhedra::DistanceToOut
// on a genuinely-outside point returns a plausible-looking finite value,
// not a detectable sentinel), this keeps a nonpositive wrong-side result:
// the same edge loop also runs a standard ray-casting point-in-polygon
// parity test against the same closed outline (cheap -- comparisons and,
// for edges that straddle the point's z, one division -- and needs no
// early-exit, unlike the distance sweep, so it costs little extra), and
// SafetyToIn/SafetyToOut reject the query when that parity test proves
// the point is genuinely on the wrong side, not the near-arbitrary
// finite value the unified distance formula alone would produce. Zero on
// a genuine surface point still falls out of the same formula with no
// special case. Conservativeness on the *correct* side (new safety <=
// the old exact algorithm's answer, i.e. never an overestimate) was
// verified separately across 2,000,000 points spanning 5 varied
// polyhedron configurations, with zero violations; the median point
// matches the old exact value exactly, and even the worst near-corner
// case retains a useful bound. Facets spanning more than pi/2 now use
// finite-face distances to keep the entry ratio at least 1/sqrt(2).
void TestBandEntryAtStepsAndCaps()
{
  using namespace vecgeom;
  using Vec_t            = Vector3D<Precision>;
  const Precision z[]    = {-20., 0., 0., 30.};
  const Precision rMin[] = {0., 5., 3., 3.};
  const Precision rMax[] = {10., 15., 12., 20.};
  const Precision deg    = kPi / 180.;
  SimplePolyhedron solid("steps-and-caps", 20. * deg, 270. * deg, 6, 4, z, rMin, rMax);
  // Starts in the band of a same-z step face enter it: the outer step faces +z, the inner step -z. Their rings are
  // coplanar, which must not make one ring veto entries through the other.
  for (Precision dz : {Precision(6.e-10), Precision(2.e-10), Precision(0.), Precision(-2.e-10), Precision(-6.e-10)}) {
    const Precision outerStep =
        solid.DistanceToIn(Vec_t(1.5188204760146284, 13.974627718000374, dz), Vec_t(0., 0., -1.));
    assert(outerStep == Max(dz, Precision(0.)));
    const Precision innerStep = solid.DistanceToIn(Vec_t(1., 4.5, dz), Vec_t(0., 0., 1.));
    assert(innerStep == Max(-dz, Precision(0.)));
  }
  // A grazing start inside the band of the bottom cap enters at zero distance.
  const Vec_t capPoint(-5.7966736903459566, 4.2892475848975895, -20. + 2.e-10);
  assert(solid.DistanceToIn(capPoint, Vec_t(-0.15050788833953763, -0.98855823073179316, 0.01)) == 0.);
}

void TestSafetyRZOutline()
{
  using namespace vecgeom;
  using Vec_t             = Vector3D<Precision>;
  const Precision z[3]    = {-80., 0., 80.};
  const Precision rMin[3] = {10., 10., 10.};
  const Precision rMax[3] = {50., 60., 50.};
  SimplePolyhedron solid("safety-rz-outline", 0., 360., 6, 3, z, rMin, rMax);

  // Far outside, away from any facet corner: matches the exact answer.
  // Wrong-side SafetyToOut must not provide a usable positive radius.
  assert(ApproxEqual<Precision>(solid.SafetyToIn(Vec_t(200., 100., 0.)), 163.20508075688775));
  assert(solid.SafetyToOut(Vec_t(200., 100., 0.)) <= Precision(0.));
  // Far outside in z, on-axis (facet choice cannot matter at rho=0).
  assert(ApproxEqual<Precision>(solid.SafetyToIn(Vec_t(0., 0., 500.)), 420.11903075200007));
  assert(solid.SafetyToOut(Vec_t(0., 0., 500.)) <= Precision(0.));
  // Radius 66.5mm at phi=0 (a corner direction) is within the corner-
  // inclusive radius (~69.3mm) and genuinely contained, even though it
  // exceeds the flat side's 60mm apothem -- a wrong-side SafetyToIn call,
  // allowing zero or negative; SafetyToOut on the correct side is real.
  assert(solid.SafetyToIn(Vec_t(66.5, 0., 0.)) <= Precision(0.));
  assert(ApproxEqual<Precision>(solid.SafetyToOut(Vec_t(66.5, 0., 0.)), 2.390705654473309));
  // On the slanted lateral facet found by the USolids A/B campaign: both
  // safety directions must read (numerically) zero from the same formula.
  const Vec_t onFacet(-62.613087528378458, -6.7837098230650339, 19.068965436104989);
  assert(std::fabs(solid.SafetyToIn(onFacet)) < 1.e-6);
  assert(std::fabs(solid.SafetyToOut(onFacet)) < 1.e-6);

  // Projection must not lose an arbitrarily large factor as a facet span
  // approaches pi. Its worst ratio is cos(halfSideAngle) on a corner ray.
  const Precision caps[] = {-20., 20.}, zero[] = {0., 0.}, outer[] = {10., 10.};
  for (int sides : {1, 2, 3, 4}) {
    const Precision span = sides < 3 ? sides * (kPi - 1.e-4) : kTwoPi;
    SimplePolyhedron coarse("safety-wide-facet", 0., span, sides, 2, caps, zero, outer);
    const Precision radius = 10. / Cos(span / (2. * sides));
    const Precision safety = coarse.SafetyToIn(Vec_t(2. * radius, 0., 0.));
    // The nearest point is the outer vertex at (radius, 0, 0).
    assert(safety >= radius / Sqrt(Precision(2.)) - 1.e-9 * radius);
    assert(safety <= radius + 1.e-9 * radius);
  }

  // Inside a triangular shell, the nearest inner edge changes slope at z=0.
  // The projected outline underestimates its 3D distance by more than sqrt(2).
  const Precision exitZ[]     = {-4., -1., 0., 1., 4.};
  const Precision exitInner[] = {1., .75, .5, .75, 1.}, exitOuter[] = {1.5, 1.5, 1.5, 1.5, 1.5};
  SimplePolyhedron hollow("safety-wide-facet-exit", 0., kTwoPi, 3, 5, exitZ, exitInner, exitOuter);
  const Vec_t interior(1.25, 0., 0.);
  const Precision exact = .25 / Sqrt(Precision(1.25));
  assert(hollow.SafetyToIn(interior) <= Precision(0.));
  assert(hollow.SafetyToOut(interior) >= exact / Sqrt(Precision(2.)) - 10. * kTolerance);
  assert(hollow.SafetyToOut(interior) <= exact + 10. * kTolerance);
}

// The RZ outline closes along the axis, which is not a physical surface.
void TestSafetyWithoutInnerSurface()
{
  using namespace vecgeom;
  const Precision z[] = {-8., 0., 8.}, rMin[] = {0., 0., 0.}, rMax[] = {5., 6., 5.};
  SimplePolyhedron solid("safety-axis", 0., kTwoPi, 6, 3, z, rMin, rMax);
  for (Precision x : {Precision(0.), Precision(-1.e-12), Precision(1.e-12), Precision(1.)}) {
    const Vector3D<Precision> p(x, 0., 0.);
    assert(solid.SafetyToIn(p) <= Precision(0.));
    const Precision expected = (6. - x * Cos(kPi / 6.)) / Sqrt(1. + 1. / 64.);
    assert(ApproxEqual<Precision>(solid.SafetyToOut(p), expected));
  }
  // Coincident outline corners at an apex must survive compaction.
  const Precision za[] = {0., 4., 8.}, ra[] = {0., 2., 4.};
  SimplePolyhedron apex("safety-apex", 0., kTwoPi, 6, 3, za, rMin, ra);
  assert(apex.SafetyToIn(Vector3D<Precision>(0., 0., 4.)) <= Precision(0.));
  assert(ApproxEqual<Precision>(apex.SafetyToOut(Vector3D<Precision>(0., 0., 4.)), 2. / Sqrt(1.25)));
  assert(Abs(apex.SafetyToOut(Vector3D<Precision>(0., 0., 0.))) < kTolerance);
  // Redundant vertices on a straight wall must not alter its distance.
  const Precision ri[] = {1., 1., 1.}, ro[] = {5., 5., 5.};
  SimplePolyhedron hollow("safety-straight-wall", 0., kTwoPi, 6, 3, z, ri, ro);
  assert(ApproxEqual<Precision>(hollow.SafetyToOut(Vector3D<Precision>(3., 0., 0.)), 3. * Cos(kPi / 6.) - 1.));
}

// A point outside the phi wedge must return a nonpositive exit safety.
// The angular rejection must precede any lookup requiring a valid facet.
void TestSafetyOutsidePhiWedge()
{
  using namespace vecgeom;
  using Vec_t             = Vector3D<Precision>;
  const Precision z[2]    = {-5., 5.};
  const Precision rMin[2] = {1., 1.};
  const Precision rMax[2] = {4., 4.};
  SimplePolyhedron solid("safety-outside-phi-wedge", 0., kPi / 2., 3, 2, z, rMin, rMax);
  assert(solid.SafetyToOut(Vec_t(-2., -2., 0.)) <= Precision(0.));

  const Precision caps[] = {-20., 20.}, zero[] = {0., 0.}, outer[] = {10., 10.};
  SimplePolyhedron quarter("safety-finite-cutout", 0., kHalfPi, 6, 2, caps, zero, outer);
  // Opposite a shrinking cutout, the nearest angular boundary is the axis,
  // not either cut plane's backward extension. Its exact distance is one.
  for (Precision gap : {Precision(1.e-3), Precision(1.e-6)}) {
    const Precision start = .37, span = kTwoPi - gap, phi = start + span / 2.;
    SimplePolyhedron nearlyFull("safety-reflex-wedge", start, span, 6, 2, caps, zero, outer);
    const Precision safety = nearlyFull.SafetyToOut(Vec_t(Cos(phi), Sin(phi), 0.));
    assert(safety >= 1. / Sqrt(Precision(2.)) - 10. * kTolerance);
    assert(safety <= 1. + 10. * kTolerance);
  }
  const Precision cornerRadius = 10. / Cos(kPi / 24.);
  auto checkSafety             = [](SimplePolyhedron const &shape, Vec_t const &point, Precision exact) {
    const Precision safety = shape.SafetyToIn(point);
    assert(safety >= exact / Sqrt(Precision(2.)) - 10. * kTolerance);
    assert(safety <= exact + 10. * kTolerance);
  };
  for (Precision sign : {Precision(-1.), Precision(1.)}) {
    // Safety must grow with the axial gap, even arbitrarily close to the axis.
    for (Precision height : {Precision(25.), Precision(100.), Precision(10000.)}) {
      const Precision gap = height - 20.;
      const Vec_t point(-0.035, 0.035, sign * height);
      checkSafety(quarter, point, Sqrt(gap * gap + 0.035 * 0.035));
    }
    // Keeping only the axial gap still collapses just beyond a cap when
    // the closest point is the outer corner of either finite phi face.
    for (Precision epsilon : {Precision(1.e-3), Precision(1.e-6)}) {
      const Precision radialGap = 20. - cornerRadius;
      const Precision expected  = Sqrt(radialGap * radialGap + 2. * epsilon * epsilon);
      checkSafety(quarter, Vec_t(-epsilon, 20., sign * (20. + epsilon)), expected);
      checkSafety(quarter, Vec_t(20., -epsilon, sign * (20. + epsilon)), expected);
    }
  }

  // The circular inner envelope includes empty space beside a faceted hole.
  // Here the closest point lies inside an inner facet, not on the phi face.
  const Precision inner[] = {9., 9.};
  SimplePolyhedron hollow("safety-cutout-hole", 0., 1.5 * kPi, 3, 2, caps, inner, outer);
  for (Precision height : {Precision(-20.000001), Precision(0.), Precision(20.000001)}) {
    const Precision axialGap = Max(Precision(0.), Abs(height) - Precision(20.));
    for (Precision epsilon : {Precision(1.e-3), Precision(1.e-6)}) {
      const Precision normalGap = 9. - (9.1 - epsilon) / Sqrt(Precision(2.));
      const Precision expected  = Sqrt(normalGap * normalGap + axialGap * axialGap);
      checkSafety(hollow, Vec_t(9.1, -epsilon, height), expected);
      checkSafety(hollow, Vec_t(epsilon, -9.1, height), expected);
    }
  }
}

// One-sided, narrow-phi plate (CMS HB spacer): its shell planes extend beyond the phi span. A point on the inner or
// outer plane but outside the phi wedge is outside, not on the surface; points on the faces themselves stay surface.
void TestShellPlaneOutsidePhiWedge()
{
  using Vec        = vecgeom::Vector3D<vecgeom::Precision>;
  const double deg = M_PI / 180.;
  const double z[] = {0, 3103.25824748416, 3113.69256728545}, rmin[] = {1787, 1787, 1793}, rmax[] = {1793, 1793, 1793};
  vecgeom::SimplePolyhedron plate("plate", 355.839197931387 * deg, 8.32160413722561 * deg, 1, 3, z, rmin, rmax);
  const double t = std::tan(4.16080206861281 * deg); // half span; the sector is centred on +x
  for (double r : {1787., 1793.}) {
    for (double out : {2.63637e-5, 1.e-4, 1.e-2}) {
      // beyond the lower and the upper phi face, on the shell plane x = r
      assert(plate.Inside(Vec(r, -r * t - out, 157.5)) == vecgeom::EInside::kOutside);
      assert(plate.Inside(Vec(r, r * t + out, 1666.7)) == vecgeom::EInside::kOutside);
    }
    assert(plate.Inside(Vec(r, 0., 157.5)) == vecgeom::EInside::kSurface);     // on the shell face
    assert(plate.Inside(Vec(r, -r * t, 157.5)) == vecgeom::EInside::kSurface); // on the shell/phi edge
  }
  assert(plate.Inside(Vec(1790., -1790. * t, 157.5)) == vecgeom::EInside::kSurface); // on the phi face
  assert(plate.Inside(Vec(1790., 0., 157.5)) == vecgeom::EInside::kInside);

  // A bounding angle cannot hold the linear phi band near the axis.
  const double caps[] = {-1., 1.}, noHole[] = {0., 0.}, outer[] = {10., 10.};
  vecgeom::SimplePolyhedron axis("phi-band-axis", 0., vecgeom::kPi / 2, 1, 2, caps, noHole, outer);
  for (double offset : {-0.99, -0.75, 0., 0.75})
    assert(axis.Inside(Vec(1.e-6, offset * vecgeom::kTolerance, 0.)) == vecgeom::EInside::kSurface);
  assert(axis.Inside(Vec(1.e-6, -2. * vecgeom::kTolerance, 0.)) == vecgeom::EInside::kOutside);

  const double stepZ[] = {-20., 0., 0., 20.}, stepInner[] = {5., 5., 5., 5.}, stepOuter[] = {20., 20., 30., 30.};
  vecgeom::SimplePolyhedron step("step-outside-phi", .2, 1.2, 4, 4, stepZ, stepInner, stepOuter);
  for (double offset : {-0.75, 0., 0.75})
    assert(step.Inside(Vec(15., 0., offset * vecgeom::kTolerance)) == vecgeom::EInside::kOutside);
}

// A ray just past a cap that passes over the hole before coming back down was never in material: no exit beyond it.
void TestCapBandOverHole()
{
  using namespace vecgeom;
  using Vec     = Vector3D<Precision>;
  Precision z[] = {4017., 4332.}, inner[] = {2281.19004836548, 2699.20916717591}, outer[] = {2754.5, 2754.5};
  SimplePolyhedron solid("cap-band-hole", 350. * kDegToRad, kTwoPi, 18, 2, z, inner, outer);
  const Vec point(-473.8373099777624, 2702.7743198467915, 4332.0000000009904), direction(1., 0., -1.e-12);
  // The ray is over the hole from about 258 to 690.
  assert(solid.DistanceToOut(point, direction) < 258.);
  // At the cap rim the outer face owns the start: it does not exit at zero when it enters at zero.
  Precision zr[] = {-1., 1.}, innerr[] = {5., 5.}, outerr[] = {10., 10.};
  SimplePolyhedron rim("cap-outer-rim", -kPi / 4., kTwoPi, 4, 2, zr, innerr, outerr);
  const Vec rimPoint(10. - .5 * kTolerance, 0., 1. + .5 * kTolerance);
  const Vec rimDirection = Vec(-1., 0., -kTolerance / 36.).Unit();
  assert(rim.DistanceToIn(rimPoint, rimDirection) > kTolerance ||
         rim.DistanceToOut(rimPoint, rimDirection) > kTolerance);
  // Nor at the cap rim of a sloping outer face, whose band is measured along its normal.
  Precision outers[] = {6., 10.};
  SimplePolyhedron slope("sloping-cap-outer-rim", -kPi / 4., kTwoPi, 4, 2, zr, innerr, outers);
  const Vec slopePoint(10. - 1.5 * kTolerance, 0., 1. + .1 * kTolerance);
  const Vec slopeDirection = Vec(-1., 0., -kTolerance / 180.).Unit();
  assert(slope.DistanceToIn(slopePoint, slopeDirection) > kTolerance ||
         slope.DistanceToOut(slopePoint, slopeDirection) > kTolerance);
  // Nor at a cap rim on a phi face.
  SimplePolyhedron cut("cap-phi-rim", 0., 1.5 * kPi, 3, 2, zr, innerr, outerr);
  const Vec phiPoint(10., .5 * kTolerance, 1. + .5 * kTolerance);
  const Vec phiDirection = Vec(-1., .1, -kTolerance / 36.).Unit();
  assert(cut.DistanceToIn(phiPoint, phiDirection) > kTolerance ||
         cut.DistanceToOut(phiPoint, phiDirection) > kTolerance);
  // Nor when the owning face belongs to the segment below a thin final segment.
  Precision zt[] = {-1., 1. - .5 * kTolerance, 1.}, innert[] = {5., 5., 4.9}, outert[] = {10., 12., 12.};
  SimplePolyhedron thin("thin-last-segment", -kPi / 4., kTwoPi, 4, 3, zt, innert, outert);
  const Vec thinPoint(12. - .1 * kTolerance, 0., 1. + .8 * kTolerance);
  const Vec thinDirection = Vec(-1., 0., -kTolerance / 22.5).Unit();
  assert(thin.DistanceToIn(thinPoint, thinDirection) > kTolerance ||
         thin.DistanceToOut(thinPoint, thinDirection) > kTolerance);
}

// A knife-edge top (rmin = rmax): a start leaving through the sloping inner face or the outer face at once is
// not entered there, and a start entering the wedge is not exited by the cap: never exit 0 with entry 0.
void TestKnifeEdgeTipOwner()
{
  using namespace vecgeom;
  using Vec     = Vector3D<Precision>;
  Precision z[] = {0., 3215.42718534803, 3319.77038336093}, inner[] = {1851.5, 1851.5, 1911.5},
            outer[] = {1911.5, 1911.5, 1911.5};
  SimplePolyhedron tip("knife-edge tip", 350.044306935597 * kDegToRad, 19.9113861288053 * kDegToRad, 1, 3, z, inner,
                       outer);
  const Precision rays[][6] = {
      {1911.4999999997826, -85.631797148227491, 3319.7703833610544, -0.49848773975382432, 0., -0.8668967489356062},
      {1911.4999999997849, 302.14668171384596, 3319.7703833610544, -0.49848773975382438, 0., -0.86689674893560642},
      {1911.4999999993493, -85.631797148227491, 3319.7703833613036, -0.49848773932037599, 0., -0.86689674918485005},
      {1911.5000000002506, 113.63799287464724, 3319.7703833609298, -6.123233995736766e-17, 0., -1.}};
  for (auto const &r : rays) {
    const Vec p(r[0], r[1], r[2]), v(r[3], r[4], r[5]);
    assert(tip.DistanceToIn(p, v) > kTolerance || tip.DistanceToOut(p, v) > kTolerance);
  }
  // A ray entering a knife-edge top leaves where the material ends, with that face's normal.
  Precision zk[] = {0., 10., 20.}, innerk[] = {4., 4., 8.}, outerk[] = {8., 8., 8.};
  SimplePolyhedron knife("knife-edge exit", -.23, .347519, 6, 3, zk, innerk, outerk);
  const Vec start(7.9182061365064751, -1.1410572151375482, 19.999999999180385);
  const Vec ray(-.35480917184550176, .13310277344482013, -.92541563811922156);
  Vec normal(11., 22., 33.);
  SurfaceHitView<Precision> hit{&normal};
  assert(std::abs(knife.DistanceToOut(start, ray, kInfLength, &hit) - 11.0823768717205) < 1.e-9);
  assert((normal - Vec(-.99608120654800403, -.088443371497656881, 0.)).Mag() < 1.e-6 && !hit.fLeftBehind);
  // Leaving through an internal z step does not leave the solid behind its plane.
  Precision zs[] = {0., 10., 10., 20.}, inners[] = {4., 6., 2., 8.}, outers[] = {8., 8., 8., 8.};
  SimplePolyhedron step("knife-edge step exit", -.23, .347519, 18, 4, zs, inners, outers);
  const Vec stepStart(7.8682549753684494, -1.4458781538801926, 19.999999999654349);
  const Vec stepRay(-.50551888143307055, .095719478902797375, -.85748961618974384);
  normal = Vec(11., 22., 33.);
  SurfaceHitView<Precision> stepHit{&normal};
  assert(std::abs(step.DistanceToOut(stepStart, stepRay, kInfLength, &stepHit) - 11.661948798971306) < 1.e-9);
  assert((normal - Vec(0., 0., -1.)).Mag() < 1.e-9 && !stepHit.fLeftBehind);
  // A zero blade exit beyond every finite face still reports a unit normal.
  SimplePolyhedron side("knife-edge band exit", -.23, kHalfPi, 1, 3, zk, innerk, outerk);
  const Vec bandStart(11.015777769274271, -2.5792712468159213, 19.999999998358511);
  const Vec bandRay(.018265218556192654, .078008696777725456, .99678534550731412);
  normal = Vec(11., 22., 33.);
  SurfaceHitView<Precision> bandHit{&normal};
  assert(side.DistanceToOut(bandStart, bandRay, kInfLength, &bandHit) == 0.);
  assert(std::abs(normal.Mag() - 1.) < 1.e-12);
}

int main(int argc, char *argv[])
{
  TestReentrantStepExit();
  TestBandPastKink();
  TestOuterReentrantStepExit();
  TestInnerEdgeExit();
  TestSurfaceBandExits();
  TestEndcapNextToHole();
  TestCapBandOverHole();
  TestKnifeEdgeTipOwner();
  TestBandEntryAtStepsAndCaps();
  TestThinSegmentPlanes();
  TestSafetyRZOutline();
  TestSafetyWithoutInnerSurface();
  TestSafetyOutsidePhiWedge();
  TestShellPlaneOutsidePhiWedge();
  // A direction cosine is not a length: any tilt reaches a cap or a wall.
  {
    using namespace vecgeom;
    using V          = Vector3D<Precision>;
    Precision zHex[] = {-8., 0., 8.}, inHex[] = {1., 1., 1.}, outHex[] = {5., 6., 5.};
    SimplePolyhedron hex("cap_skim", 0., kTwoPi, 6, 3, zHex, inHex, outHex);
    const V nearCap(-0.072174096495336459, -1.5100742737801474, -8. + 1.25e-9);
    VECGEOM_ASSERT(hex.Inside(nearCap) == kInside);
    VECGEOM_ASSERT(ApproxEqual<Precision>(hex.DistanceToOut(nearCap, V(0., -1., -1.e-9)), 1.25));

    Precision zPrism[] = {-80., 80.}, inPrism[] = {0., 0.}, outPrism[] = {10., 10.};
    SimplePolyhedron prism("wall_skim", -kPi / 4, kTwoPi, 4, 2, zPrism, inPrism, outPrism);
    VECGEOM_ASSERT(ApproxEqual<Precision>(prism.DistanceToIn(V(10. + 5.e-9, 0., 70.), V(-1.e-9, 0., -1.)), 5.));

    // Noise along a face is no crossing: the band start keeps its real exit.
    VECGEOM_ASSERT(prism.DistanceToOut(V(0., 10. - 0.5 * kTolerance, 0.), V(1., 1.e-16, 0.)) > 9.);

    // A landing at a section plane is on the neighboring face.
    const Precision zKink = 5.7735025882720947;
    Precision zRing[]     = {-10., -zKink, zKink, 10.};
    Precision inRing[]    = {6837.0001220703125, 6827.0001220703125, 6827.0001220703125, 6837.0001220703125};
    Precision outRing[]   = {6837.1001220703124, 6847.0001220703125, 6847.0001220703125, 6837.1001220703124};
    SimplePolyhedron ring("kink_landing", 22.5 * kDegToRad, kTwoPi, 8, 4, zRing, inRing, outRing);
    const V start(6847.0001220690619, -72.90358152386807, 5.6515550139013717), down(0., 0., -1.);
    VECGEOM_ASSERT(ring.Inside(start + ring.DistanceToOut(start, down) * down) == kSurface);

    // A band start past a face or a cap, with no way back through it, is out.
    Precision zSide[] = {-10., 10.}, inSide[] = {3., 3.}, outSide[] = {5., 5.};
    SimplePolyhedron side("past_plane", -kPi / 4, kTwoPi, 4, 2, zSide, inSide, outSide);
    VECGEOM_ASSERT(side.DistanceToOut(V(5. + 0.5 * kTolerance, 0., 0.), V(0., 1., 8.e-13).Unit()) == 0.);
    VECGEOM_ASSERT(side.DistanceToOut(V(4., 0., 10. + 0.75 * kTolerance), V(0., 1., 0.)) == 0.);

    // Beside a same-z step the walk starts on the point's own side.
    Precision zStep[] = {6050., 6200., 6200., 7060.}, inStep[] = {6000., 6000., 6000., 6000.};
    Precision outStep[] = {7035., 7035., 7855., 7855.};
    SimplePolyhedron stepped("step_side", 22.5 * kDegToRad, kTwoPi, 8, 4, zStep, inStep, outStep);
    const V aboveStep(2757.08613668929, 7820.8744403196979, 6200. + 2.5e-10);
    VECGEOM_ASSERT(ApproxEqual<Precision>(stepped.DistanceToOut(aboveStep, V(0., 1., -6.1e-17)), 34.12555968));
    const V belowStep(-6764.7707874048292, -3370.4818416381427, 6200. - 2.5e-10);
    VECGEOM_ASSERT(stepped.DistanceToIn(belowStep, V(0., 1., 0.)) < 200.);
    // A hole of the same radius goes on through the connector.
    const Precision toBore = stepped.DistanceToOut(aboveStep, V(0., -1., -6.1e-17));
    VECGEOM_ASSERT(toBore > 1700. && toBore < 2200.);
  }

  VECGEOM_ASSERT(TestPolyhedra<vecgeom::SimplePolyhedron>());
  std::cout << "VecGeom Polyhedron passed\n";

  return 0;
}
