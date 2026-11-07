//
// File: TestCons.cpp
// Purpose: Unit tests for cones and cone sections

//  Ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Vector3D.h"
#include "ApproxEqual.h"
#include "VecGeom/volumes/Cone.h"
#include "VecGeom/volumes/ConeStruct.h"
#include "VecGeom/base/Global.h"
#include <cmath>
#include "VecGeom/volumes/UnplacedTube.h"
#include "VecGeom/management/GeoManager.h"

#ifndef VECCORE_CUDA
#include "VecGeom/volumes/UnplacedImplAs.h"
#endif

#define DELTA 0.0001

using namespace vecgeom;
bool testingvecgeom = true;

// Exercise FMA even when the library's x86 baseline does not enable it. These
// exact CMS rays returned zero on a Mac build but passed unfused x86 builds.
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDACC__)
__attribute__((target("fma"), noinline))
#endif
void CheckPhiPlaneTangent(ConeStruct<Precision> const &cone, Vector3D<Precision> const &point,
                          Vector3D<Precision> const &direction, bool entering)
{
  using Kernel = ConeImplementation<ConeTypes::UniversalCone>;
  Precision distance;
  Inside_t state;
  Kernel::Inside(cone, point, state);
  if (entering) {
    VECGEOM_ASSERT(state == EnumInside::kOutside);
    Kernel::DistanceToIn(cone, point, direction, kInfLength, distance);
    VECGEOM_ASSERT(distance == kInfLength);
  } else {
    VECGEOM_ASSERT(state == EnumInside::kInside);
    Kernel::DistanceToOut(cone, point, direction, kInfLength, distance);
    VECGEOM_ASSERT(distance > kConeTolerance && distance < kInfLength);
  }
}

void TestPhiPlaneProjectionConsistency()
{
  if (sizeof(Precision) != sizeof(double)) return;
  // Keep the recorded inputs at runtime: constant folding would bypass FMA.
  volatile Precision startPhi = 75. * kDegToRad;
  const ConeStruct<Precision> startSector(924.3, 2630., 890., 2630., 245., Precision(startPhi), 30. * kDegToRad);
  volatile double startRay[] = {628.16965874895334,  2344.3610821006587,  -147.79689117362858,
                                -.25881904510252074, -.96592582628906831, 0.};
  const Vector3D<Precision> outsideStart(startRay[0], startRay[1], startRay[2]);
  const Vector3D<Precision> inwardStart(startRay[3], startRay[4], startRay[5]);
  CheckPhiPlaneTangent(startSector, outsideStart, inwardStart, true);

  volatile Precision endStartPhi = -1.25 * kDegToRad;
  const ConeStruct<Precision> endSector(218.681086364664, 222.318913635336, 1144.00413737624, 1144.70509222259, 224.75,
                                        Precision(endStartPhi), 2.5 * kDegToRad);
  volatile double endRay[] = {816.81635534473389, 17.822996244655357,  65.384595996739492,
                              .99976202707990913, .021814885034560701, 0.};
  const Vector3D<Precision> insideEnd(endRay[0], endRay[1], endRay[2]);
  const Vector3D<Precision> outwardEnd(endRay[3], endRay[4], endRay[5]);
  CheckPhiPlaneTangent(endSector, insideEnd, outwardEnd, false);
}

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDACC__)
__attribute__((target("fma"), noinline))
#endif
void TestFmaBandStarts()
{
  using Kernel = ConeImplementation<ConeTypes::UniversalCone>;
  const ConeStruct<Precision> cone(.5, 4., 3., 7., 10., kPi / 9., 1.3 * kPi);
  volatile Precision ray[] = {-1.015733501398979, -3.5422836829649031, 3.4223115344584123, .27563735581699977,
                              .96126169593831889};
  const Vector3D<Precision> point(ray[0], ray[1], ray[2]);
  for (Precision z : {Precision(0.), Precision(-0.)}) {
    const Vector3D<Precision> direction(ray[3], ray[4], z);
    Precision entry, exit;
    Kernel::DistanceToIn(cone, point, direction, kInfLength, entry);
    Kernel::DistanceToOut(cone, point, direction, kInfLength, exit);
    // The ray follows the phi band through the bore; neither crossing is immediate.
    VECGEOM_ASSERT(Abs(entry - 5.8628246589291342) < kTolerance);
    VECGEOM_ASSERT(Abs(exit - 1.5072467753145322) < kTolerance);
  }
  // FMA can round the bore discriminant to zero while its linear coefficient remains positive.
  const ConeStruct<Precision> shell(49.9, 50., 79.9, 80., 200., 0., kTwoPi);
  volatile Precision shellRay[] = {-.71886867869721838, -60.023515903757911, -64.962393372685128, .074795281806773362,
                                   -.99719890985672732};
  Precision entry;
  Kernel::DistanceToIn(shell, Vector3D<Precision>(shellRay[0], shellRay[1], shellRay[2]),
                       Vector3D<Precision>(0., shellRay[3], shellRay[4]), kInfLength, entry);
  VECGEOM_ASSERT(entry == 0.);
  const ConeStruct<Precision> narrow(124.95, 1450., 1020., 1450., 224.75, -10. * kDegToRad, 20. * kDegToRad);
  volatile Precision narrowRay[] = {888.98612710373425,  8.8960198177154268,   158.97632399053873,
                                    -.89364833068209093, .0022551620259816897, -.44876227037636396};
  Kernel::DistanceToIn(narrow, Vector3D<Precision>(narrowRay[0], narrowRay[1], narrowRay[2]),
                       Vector3D<Precision>(narrowRay[3], narrowRay[4], narrowRay[5]), kInfLength, entry);
  VECGEOM_ASSERT(entry == 0.);
  const ConeStruct<Precision> taper(394.54, 425.513, 340.367, 371.34, 32.2805, 0., kTwoPi);
  volatile Precision taperRay[] = {375.64104057578186,  -8.0336896570338734, -9.8599190734493511,
                                   -.64299548876434953, -.01950941131426023, .76562143667668203};
  Kernel::DistanceToIn(taper, Vector3D<Precision>(taperRay[0], taperRay[1], taperRay[2]),
                       Vector3D<Precision>(taperRay[3], taperRay[4], taperRay[5]), kInfLength, entry);
  VECGEOM_ASSERT(entry == 0.);
  const ConeStruct<Precision> full(1., 6., 4., 9., 12., 0., kTwoPi);
  // A rounded tangent derivative can be slightly negative without resolving a material chord.
  volatile Precision tangentRay[] = {-3.3989726697255231, 5.7753878249329338, -6.389183337434833, 0.,
                                     -.14353921553091836, -.98964462995803137};
  const Vector3D<Precision> tangentPoint(tangentRay[0], tangentRay[1], tangentRay[2]);
  const Vector3D<Precision> tangentDirection(tangentRay[3], tangentRay[4], tangentRay[5]);
  Precision tangentExit;
  Kernel::DistanceToIn(full, tangentPoint, tangentDirection, kInfLength, entry);
  Kernel::DistanceToOut(full, tangentPoint, tangentDirection, kInfLength, tangentExit);
  VECGEOM_ASSERT(entry == kInfLength && tangentExit >= 0. && tangentExit < kTolerance);
  const Vector3D<Precision> bandPoint(.45441534784397747, -2.38366606063332, -.5872500503878797);
  const Vector3D<Precision> bandDirection(-1.8581861824835767e-10, .12623320507779701, -.99200059371745697);
  Precision exit;
  Kernel::DistanceToIn(full, bandPoint, bandDirection, kInfLength, entry);
  Kernel::DistanceToOut(full, bandPoint, bandDirection, kInfLength, exit);
  VECGEOM_ASSERT(entry == 0. && exit > kTolerance);
  // A small bore still resolves a shallow outward crossing; the normal is not unit length.
  const ConeStruct<Precision> smallBore(.4, 1.1, .4, 1.1, .6, 0., kTwoPi);
  const Vector3D<Precision> borePoint(.4 - .99 * kTolerance, 0., 0.);
  const Vector3D<Precision> boreDirection(-1.e-9, 0., 1.);
  Kernel::DistanceToOut(smallBore, borePoint, boreDirection, kInfLength, exit);
  Kernel::DistanceToIn(smallBore, borePoint, boreDirection, kInfLength, entry);
  VECGEOM_ASSERT(exit == 0. && entry > kTolerance);

  // A strictly outside ray must retain its real entry even with a tiny inward projection.
  const ConeStruct<Precision> cylinder(0., 76., 0., 76., 2518., 0., kTwoPi);
  const Vector3D<Precision> outsidePoint(76. + 1.25 * kTolerance, 0., 1171.9);
  const Vector3D<Precision> shallowDirection(-1.e-12, 0., -1.);
  Kernel::DistanceToIn(cylinder, outsidePoint, shallowDirection, kInfLength, entry);
  VECGEOM_ASSERT(entry > 1000. && entry < 1500.);
  Inside_t state;
  Kernel::Inside(cylinder, outsidePoint + entry * shallowDirection, state);
  VECGEOM_ASSERT(state == EInside::kSurface);
  // This near ruling reaches cap material while still inside the inner-wall band.
  const ConeStruct<Precision> steep(57., 57.2, 51.5, 51.7, .2, 0., kTwoPi);
  const Vector3D<Precision> rulingPoint(-.28715912971981528, -51.585545789344934, .19372036160396533);
  const Vector3D<Precision> rulingDirection(4.0377520944104379e-12, .9973658989866282, .072534567887284906);
  Kernel::DistanceToOut(steep, rulingPoint, rulingDirection, kInfLength, exit);
  VECGEOM_ASSERT(exit > .08 && exit < .1);
  Kernel::Inside(steep, rulingPoint + exit * rulingDirection, state);
  VECGEOM_ASSERT(state == EInside::kSurface);
  // Both directions at this rounded outer ruling must retain a positive band exit under FMA.
  const ConeStruct<Precision> rounded(57., 57.200000000000003, 51.5, 51.700000000000003, .19999999999999929, 0.,
                                      kTwoPi);
  volatile Precision roundedRay[] = {35.024418135261733,      -41.761543078726639, -.0039608514583164833,
                                     -9.3222479741968258e-11, .99845102801166996,  .055637619129864105,
                                     -9.3222479741968258e-11, -.99845102778936135, -.055637623119327378};
  const Vector3D<Precision> roundedPoint(roundedRay[0], roundedRay[1], roundedRay[2]);
  for (int i : {3, 6}) {
    const Vector3D<Precision> direction(roundedRay[i], roundedRay[i + 1], roundedRay[i + 2]);
    Kernel::DistanceToIn(rounded, roundedPoint, direction, kInfLength, entry);
    Kernel::DistanceToOut(rounded, roundedPoint, direction, kInfLength, exit);
    VECGEOM_ASSERT(entry > kTolerance || exit > kTolerance);
  }
  const ConeStruct<Precision> closing(10., 10., 10., 20., 10., 0., kTwoPi);
  const Vector3D<Precision> closingPoint(2.136169601757282, -9.769174961711359, -10. + 1.25 * kTolerance);
  const Vector3D<Precision> closingDirection(0., -1., 0.);
  Kernel::DistanceToIn(closing, closingPoint, closingDirection, kInfLength, entry);
  Kernel::DistanceToOut(closing, closingPoint, closingDirection, kInfLength, exit);
  VECGEOM_ASSERT(exit >= 0. && exit < kInfLength && (entry > kTolerance || exit > kTolerance));
  {
    // Entering the cap while leaving through the bore reaches no material.
    const ConeStruct<Precision> capBore(.4, 2., .4, 2., 10., 0., kTwoPi);
    Kernel::DistanceToIn(capBore, Vector3D<Precision>(.4, 0., 10.), Vector3D<Precision>(-1.e-16, 0., -1.), kInfLength,
                         entry);
    VECGEOM_ASSERT(entry == kInfLength);
  }
}

// Starts inside the full kTolerance band of a z cap, moving inward, enter at zero distance; outside starts keep
// their plane distance.
void TestCapBandEntry()
{
  using Vec_t = Vector3D<Precision>;
  SimpleCone cone("cap-band", 0., 10., 0., 10., 30., 0., kTwoPi);
  SimpleCone hollow("cap-band-hollow", 5., 10., 7., 15., 30., 20. * kDegToRad, 270. * kDegToRad);
  for (SimpleCone *solid : {&cone, &hollow}) {
    for (Precision sign : {Precision(-1.), Precision(1.)}) {
      for (Precision depth : {Precision(.2), Precision(.6), Precision(.9)}) {
        const Vec_t point(0., 8., sign * (30. - depth * kTolerance));
        VECGEOM_ASSERT(solid->Inside(point) == EInside::kSurface);
        for (Vec_t dir : {Vec_t(0., 0., -1.), Vec_t(0., .6, -.8), Vec_t(0., -.99, -.01)})
          VECGEOM_ASSERT(solid->DistanceToIn(point, Vec_t(dir.x(), dir.y(), sign * dir.z()).Unit()) == 0.);
        const Vec_t outside(0., 8., sign * (30. + depth * kTolerance));
        VECGEOM_ASSERT(solid->DistanceToIn(outside, Vec_t(0., 0., -sign)) == std::abs(outside.z()) - 30.);
      }
    }
  }
}

// Returns false if actual is within wanted+/- DELTA
//         true if error
bool OutRange(Precision actual, Precision wanted)
{
  bool rng = false;
  if (actual < wanted - DELTA || actual > wanted + DELTA) {
    rng = true;
  }
  return rng;
}

bool OutRange(Vector3D<Precision> actual, Vector3D<Precision> wanted)
{
  bool rng = false;
  if (OutRange(actual.x(), wanted.x()) || OutRange(actual.y(), wanted.y()) || OutRange(actual.z(), wanted.z())) {
    rng = true;
  }
  return rng;
}

template <class Cone_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestCons()
{
  {
    // The outer surface band overlaps the inner hole near this closing cap.
    // A real inner-wall entry must survive the early outer-wall rejection.
    Cone_t thinCap("thin closing cap", 1., 1., 1., 5., .5, 0., kTwoPi);
    const Vec_t point(.9301022439850658, .36729971567302838, -.49999999465399569);
    const Precision expected = std::sqrt(1. - point.x() * point.x()) - point.y();
    VECGEOM_ASSERT(std::abs(thinCap.DistanceToIn(point, Vec_t(0., 1., 1.e-8)) - expected) < kTolerance);
    const Precision opposite = std::sqrt(1. - point.x() * point.x()) + point.y();
    VECGEOM_ASSERT(std::abs(thinCap.DistanceToIn(point, Vec_t(0., -1., 1.e-8)) - opposite) < kTolerance);
    Cone_t upperCap("upper thin closing cap", 1., 5., 1., 1., .5, 0., kTwoPi);
    const Vec_t mirrored(point.x(), point.y(), -point.z());
    VECGEOM_ASSERT(std::abs(upperCap.DistanceToIn(mirrored, Vec_t(0., 1., -1.e-8)) - expected) < kTolerance);
  }
  Vec_t pzero(0, 0, 0);

  Vec_t pplx(120, 0, 0), pply(0, 120, 0), pplz(0, 0, 120);

  Vec_t pmix(-120, 0, 0), pmiy(0, -120, 0), pmiz(0, 0, -120);

  Vec_t ponmiz(0, 75, -50), ponplz(0, 75, 50);

  Vec_t ponr1(std::sqrt(50 * 50 / 2.0), std::sqrt(50 * 50 / 2.0), 0);

  Vec_t ponr2(std::sqrt(100 * 100 / 2.0), std::sqrt(100 * 100 / 2.0), 0);

  Vec_t ponphi1(60 * std::cos(VECGEOM_NAMESPACE::kPi / 6), -60 * std::sin(VECGEOM_NAMESPACE::kPi / 6), 0);

  Vec_t ponphi2(60 * std::cos(VECGEOM_NAMESPACE::kPi / 6), 60 * std::sin(VECGEOM_NAMESPACE::kPi / 6), 0);

  Vec_t ponr2b(150, 0, 0);

  Vec_t pnearplz(45, 45, 45), pnearmiz(45, 45, -45);
  Vec_t pydx(60, 150, 0), pbigx(500, 0, 0);

  Vec_t proot1(0, 125, -1000), proot2(0, 75, -1000);

  Vec_t pparr1(0, 25, -150); // Test case parallel to both rs of c8
  Vec_t pparr2(0, 75, -50), pparr3(0, 125, 50);
  Vec_t vparr(0, 1. / std::sqrt(5.), 2. / std::sqrt(5.));

  Vec_t vnphi1(-std::sin(VECGEOM_NAMESPACE::kPi / 6), -std::cos(VECGEOM_NAMESPACE::kPi / 6), 0),
      vnphi2(-std::sin(VECGEOM_NAMESPACE::kPi / 6), std::cos(VECGEOM_NAMESPACE::kPi / 6), 0);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1), vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1),
      vxy(1. / std::sqrt(2.), 1. / std::sqrt(2.), 0), vxmy(1. / std::sqrt(2.), -1. / std::sqrt(2.), 0),
      vmxmy(-1. / std::sqrt(2.), -1. / std::sqrt(2.), 0), vmxy(-1. / std::sqrt(2.), 1. / std::sqrt(2.), 0),
      vx2mz(1.0 / std::sqrt(5.0), 0, -2.0 / std::sqrt(5.0)), vxmz(1. / std::sqrt(2.), 0, -1. / std::sqrt(2.));

  Cone_t c1("c1 Hollow Full Tube", 50, 100, 50, 100, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      cn1("cn1", 45., 50., 45., 50., 50, 0.5 * VECGEOM_NAMESPACE::kPi, 0.5 * VECGEOM_NAMESPACE::kPi),
      cn2("cn2", 45., 50., 45., 50., 50, 0.5 * VECGEOM_NAMESPACE::kPi, 1.5 * VECGEOM_NAMESPACE::kPi),
      c2("c2 Hollow Full Cone", 50, 100, 50, 200, 50, -1, 2 * VECGEOM_NAMESPACE::kPi),
      c3("c3 Hollow Cut Tube", 50, 100, 50, 100, 50, -VECGEOM_NAMESPACE::kPi / 6, VECGEOM_NAMESPACE::kPi / 3),
      c4("c4 Hollow Cut Cone", 50, 100, 50, 200, 50, -VECGEOM_NAMESPACE::kPi / 6, VECGEOM_NAMESPACE::kPi / 3),
      c5("c5 Hollow Cut Cone", 25, 50, 75, 150, 50, 0, 1.5 * VECGEOM_NAMESPACE::kPi),
      c6("c6 Solid Full Tube", 0, 150, 0, 150, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      c7("c7 Thin Tube", 95, 100, 95, 100, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      c8a("c8a Solid Full Cone2", 0, 100, 0, 150, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      c8b("c8b Hollow Full Cone2", 50, 100, 100, 150, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      c8c("c8c Hollow Full Cone2inv", 100, 150, 50, 100, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      c9("c9 Exotic Cone", 50, 60,
         0, // 1.0e-7,   500*kRadTolerance,
         10, 50, 0, 2 * VECGEOM_NAMESPACE::kPi),
      cms("cms cone", 0.0, 70.0, 0.0, 157.8, 2949.0, 0.0, 6.283185307179586);

  Cone_t cms2("RearAirCone", 401.0, 1450.0, 1020.0, 1450.0, 175.0, 0.0, 6.283185307179586);
  Cone_t ctest10("ctest10 cone", 20., 60., 80., 140., 100., 10 * VECGEOM_NAMESPACE::kPi / 180.,
                 300 * VECGEOM_NAMESPACE::kPi / 180.);

  Vec_t pct10(60, 0, 0);
  Vec_t pct10mx(-50, 0, 0);
  Vec_t pct10phi1(60 * std::cos(10. * VECGEOM_NAMESPACE::kPi / 180.), 60 * std::sin(10 * VECGEOM_NAMESPACE::kPi / 180.),
                  0);
  Vec_t pct10phi2(60 * std::cos(50. * VECGEOM_NAMESPACE::kPi / 180.),
                  -60 * std::sin(50 * VECGEOM_NAMESPACE::kPi / 180.), 0);

  Vec_t pct10e1(-691 - 500, 174, 404);

  Vec_t pct10e2(400 - 500, 20.9, 5.89);

  Vec_t pct10e3(456 - 500, 13, -14.7);

  Vec_t pct10e4(537 - 500, 1.67, -44.1);
  // point P is outside
  Vec_t pct10e5(537, 1.67, -44.1);

  Vec_t pct10e6(1e+03, -63.5, -213);
  Precision tolerance = vecgeom::kTolerance * 1000;

  Precision a1, a2, a3, am;

  a1 = pct10e2.x() - pct10e1.x();
  a2 = pct10e2.y() - pct10e1.y();
  a3 = pct10e2.z() - pct10e1.z();
  am = std::sqrt(a1 * a1 + a2 * a2 + a3 * a3);
  Vec_t d1(a1 / am, a2 / am, a3 / am);
  // std::cout<<d1.x()<<"\t"<<d1.y()<<"\t"<<d1.z()<<std::endl;

  a1 = pct10e3.x() - pct10e2.x();
  a2 = pct10e3.y() - pct10e2.y();
  a3 = pct10e3.z() - pct10e2.z();
  am = std::sqrt(a1 * a1 + a2 * a2 + a3 * a3);
  Vec_t d2(a1 / am, a2 / am, a3 / am);
  // std::cout<<d2.x()<<"\t"<<d2.y()<<"\t"<<d2.z()<<std::endl;

  a1 = pct10e4.x() - pct10e3.x();
  a2 = pct10e4.y() - pct10e3.y();
  a3 = pct10e4.z() - pct10e3.z();
  am = std::sqrt(a1 * a1 + a2 * a2 + a3 * a3);
  Vec_t d3(a1 / am, a2 / am, a3 / am);
  // std::cout<<d3.x()<<"\t"<<d3.y()<<"\t"<<d3.z()<<std::endl;

  // 19.01.04 modified test10 info:

  Vec_t pt10s1(6.454731216775542, -90.42080754048007, 100.);

  Vec_t pt10s2(22.65282328600368, -69.34877585931267, 76.51600623610082);

  Vec_t pt10s3(51.28206938732319, -32.10510677306267, 35.00932544708616);

  Vec_t vt10d(0.4567090876640433, 0.5941309830320264, -0.6621368319663807);

  Vec_t norm;

  // Check name
  // VECGEOM_ASSERT(c1.GetName()=="c1 Hollow Full Tube");

  // Check Cubic volume
  Precision vol, volCheck;
  vol      = c1.Capacity();
  volCheck = 2 * VECGEOM_NAMESPACE::kPi * 50 * (100 * 100 - 50 * 50);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  Cone_t coneBigDPhi("VECGEOM-574 big dphi", 50, 100, 50, 100, 50, 1., 360.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(coneBigDPhi.GetUnplacedVolume()->GetSPhi(), 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(coneBigDPhi.GetUnplacedVolume()->GetDPhi(), VECGEOM_NAMESPACE::kTwoPi));
  VECGEOM_ASSERT(ApproxEqual<Precision>(coneBigDPhi.Capacity(), volCheck));

  Cone_t coneNegativeDPhi("VECGEOM-574 negative dphi", 50, 100, 50, 100, 50, 1., -1.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(coneNegativeDPhi.GetUnplacedVolume()->GetSPhi(), 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(coneNegativeDPhi.GetUnplacedVolume()->GetDPhi(), VECGEOM_NAMESPACE::kTwoPi));
  VECGEOM_ASSERT(ApproxEqual<Precision>(coneNegativeDPhi.Capacity(), volCheck));

  vol      = c6.Capacity();
  volCheck = 2 * VECGEOM_NAMESPACE::kPi * 50 * (150 * 150);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  // Check Surface area
  vol      = c1.SurfaceArea();
  volCheck = 2 * VECGEOM_NAMESPACE::kPi * (50 * 2 * 50 + 100 * 2 * 50 + 100 * 100 - 50 * 50);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  // Check Inside
  vecgeom::EnumInside in;
  std::cout.precision(16);
  // std::cout << "Testing Cone_t::Inside...\n";

  in = ctest10.Inside(pct10e1);
  // std::cout << "ctest10.Inside(pct10e1) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);

  in = ctest10.Inside(pct10e2);
  // std::cout << "ctest10.Inside(pct10e2) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kInside);

  in = ctest10.Inside(pct10e3);
  // std::cout << "ctest10.Inside(pct10e3) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kInside);

  in = ctest10.Inside(pct10e4);
  // std::cout << "ctest10.Inside(pct10e4) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);

  in = ctest10.Inside(pct10e5);
  // std::cout << "ctest10.Inside(pct10e5) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);

  in = ctest10.Inside(pct10e6);
  // std::cout << "ctest10.Inside(pct10e6) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);

  in = ctest10.Inside(pct10mx);
  // std::cout << "ctest10.Inside(pct10mx) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kSurface);

  in = ctest10.Inside(pt10s1);
  // std::cout << "ctest10.Inside(pt10s1) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kSurface);

  in = ctest10.Inside(pt10s2);
  // std::cout << "ctest10.Inside(pt10s2) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kSurface);

  in = ctest10.Inside(pt10s3);
  // std::cout << "ctest10.Inside(pt10s3) = " <<in<< std::endl;
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);

  vecgeom::Inside_t aux;
  if ((aux = c1.Inside(pzero)) != vecgeom::EInside::kOutside)
    std::cout << "c1.Inside() mismatch: Line " << __LINE__ << ", p=" << pzero << ", enumInside=" << c1.Inside(pzero)
              << "\n";
  if ((aux = c6.Inside(pzero)) != vecgeom::EInside::kInside)
    std::cout << "c6.Inside() mismatch: Line " << __LINE__ << ", p=" << pzero << ", enumInside=" << aux << "\n";
  if ((aux = c1.Inside(pplx)) != vecgeom::EInside::kOutside)
    std::cout << "c1.Inside() mismatch: Line " << __LINE__ << ", p=" << pplx << ", enumInside=" << aux << "\n";
  if ((aux = c2.Inside(pplx)) != vecgeom::EInside::kInside)
    std::cout << "c2.Inside() mismatch: Line " << __LINE__ << ", p=" << pplx << ", enumInside=" << aux << "\n";
  if ((aux = c3.Inside(pplx)) != vecgeom::EInside::kOutside)
    std::cout << "c3.Inside() mismatch: Line " << __LINE__ << ", p=" << pplx << ", enumInside=" << aux << "\n";
  if ((aux = c4.Inside(pplx)) != vecgeom::EInside::kInside)
    std::cout << "c4.Inside() mismatch: Line " << __LINE__ << ", p=" << pplx << ", enumInside=" << aux << "\n";
  if ((aux = c1.Inside(ponmiz)) != vecgeom::EInside::kSurface)
    std::cout << "c1.Inside() mismatch: Line " << __LINE__ << ", p=" << ponmiz << ", enumInside=" << aux << "\n";
  if ((aux = c1.Inside(ponplz)) != vecgeom::EInside::kSurface)
    std::cout << "c1.Inside() mismatch: Line " << __LINE__ << ", p=" << ponplz << ", enumInside=" << aux << "\n";
  if ((aux = c1.Inside(ponr1)) != vecgeom::EInside::kSurface)
    std::cout << "c1.Inside() mismatch: Line " << __LINE__ << ", p=" << ponr1 << ", enumInside=" << aux << "\n";
  if ((aux = c1.Inside(ponr2)) != vecgeom::EInside::kSurface)
    std::cout << "c1.Inside() mismatch: Line " << __LINE__ << ", p=" << ponr2 << ", enumInside=" << aux << "\n";
  if ((aux = c3.Inside(ponphi1)) != vecgeom::EInside::kSurface)
    std::cout << "c3.Inside() mismatch: Line " << __LINE__ << ", p=" << ponphi1 << ", enumInside=" << aux << "\n";
  if ((aux = c3.Inside(ponphi2)) != vecgeom::EInside::kSurface)
    std::cout << "c3.Inside() mismatch: Line " << __LINE__ << ", p=" << ponphi2 << ", enumInside=" << aux << "\n";

  {
    // Exercise the exit-normal contract on representative cone surfaces.
    vecgeom::SurfaceHitView<Precision> hit_info;
    Vec_t normal;
    hit_info.fNormal = &normal;

    Precision dist = c1.DistanceToOut(Vec_t(75, 0, 0), vx, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 25.));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(!OutRange(normal.Normalized(), Vec_t(1, 0, 0)));

    // A non-supporting inner-surface exit still reports its outward normal.
    normal = Vec_t(1., 2., 3.);
    dist   = c1.DistanceToOut(Vec_t(60, 0, 0), vmx, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 10.));
    VECGEOM_ASSERT(!hit_info.fLeftBehind);
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1., 0., 0.)));

    dist = c1.DistanceToOut(Vec_t(75, 0, 0), vz, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 50.));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(!OutRange(normal.Normalized(), Vec_t(0, 0, 1)));

    dist = c3.DistanceToOut(Vec_t(60, 0, 0), vmy, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 60. / std::sqrt(3.)));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(normal.Dot(vmy) > 0.);

    // Wide-sector phi exit: non-supporting, but the phi-plane normal is reported.
    normal = Vec_t(1., 2., 3.);
    dist   = c5.DistanceToOut(Vec_t(70, 0, 0), vmy, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 0.));
    VECGEOM_ASSERT(!hit_info.fLeftBehind);
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., -1., 0.)));

    const Precision edgeLen = std::sqrt(25. * 25. + 50. * 50.);
    Vec_t edgeExitDir(25. / edgeLen, 0., 50. / edgeLen);
    dist = c1.DistanceToOut(Vec_t(75., 0., 0.), edgeExitDir, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, edgeLen));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(ApproxEqual<Precision>(normal.Mag2(), 1.));

    Cone_t closingRingCone("closing ring cone", 50., 50., 0., 100., 50., 0., 2 * VECGEOM_NAMESPACE::kPi);
    dist = closingRingCone.DistanceToOut(Vec_t(50., 0., -50.), vmz, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 0.));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(!OutRange(normal.Normalized(), Vec_t(0, 0, -1)));

    const Vec_t inwardCapPoint(75., 0., 50. - 0.75 * kTolerance);
    const Vec_t capExitDirection(0., 0.6, 0.8);
    VECGEOM_ASSERT(c1.Inside(inwardCapPoint) == vecgeom::EInside::kSurface);
    dist = c1.DistanceToOut(inwardCapPoint, capExitDirection, kInfLength, &hit_info);
    VECGEOM_ASSERT(dist > 0.);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 0.75 * kTolerance / capExitDirection.z()));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(!OutRange(normal, Vec_t(0., 0., 1.)));

    const Vec_t surfaceBandPoint(75., 0., 50. + kTolerance);
    VECGEOM_ASSERT(c1.Inside(surfaceBandPoint) == vecgeom::EInside::kSurface);
    normal = Vec_t(1., 2., 3.);
    dist   = c1.DistanceToOut(surfaceBandPoint, vz, kInfLength, &hit_info);
    VECGEOM_ASSERT(Abs(dist) <= kConeTolerance);
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(!OutRange(normal, Vec_t(0., 0., 1.)));

    const Vec_t outsidePoint(75., 0., 50. + 2. * kConeTolerance);
    VECGEOM_ASSERT(c1.Inside(outsidePoint) == vecgeom::EInside::kOutside);
    normal = Vec_t(1., 2., 3.);
    dist   = c1.DistanceToOut(outsidePoint, vz, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, -1.));
    VECGEOM_ASSERT(!hit_info.fLeftBehind);
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(1., 2., 3.)));

    hit_info.fNormal = nullptr;
    dist             = c1.DistanceToOut(Vec_t(75, 0, 0), vz, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 50.));
    VECGEOM_ASSERT(hit_info.fLeftBehind);

    hit_info.fNormal = &normal;
    dist             = c1.PlacedDistanceToOut(Vec_t(75, 0, 0), vx, kInfLength, &hit_info);
    VECGEOM_ASSERT(ApproxEqual<Precision>(dist, 25.));
    VECGEOM_ASSERT(hit_info.fLeftBehind);
    VECGEOM_ASSERT(!OutRange(normal, Vec_t(1, 0, 0)));
  }

  // Verify cached normal factors for increasing, decreasing and cylindrical
  // outer walls, including exact surface starts at several azimuths and scales.
  for (Precision scale : {Precision(.001), Precision(1.), Precision(1000.)}) {
    for (Precision upperRadius : {Precision(1.), Precision(5.), Precision(20.)}) {
      Cone_t normalCone("normal factors", 0., 5. * scale, 0., upperRadius * scale, 2. * scale, 0., kTwoPi);
      const Precision slope  = (upperRadius - 5.) / 4.;
      const Precision invSec = 1. / std::sqrt(1. + slope * slope);
      for (Precision z : {Precision(-1.), Precision(0.), Precision(1.)}) {
        const Precision radius = (.5 * (5. + upperRadius) + slope * z) * scale;
        for (Precision phi : {Precision(0.), Precision(.7), Precision(2.3)}) {
          const Vec_t direction(std::cos(phi), std::sin(phi), 0.);
          const Vec_t expected(direction.x() * invSec, direction.y() * invSec, -slope * invSec);
          const Vec_t surface(radius * direction.x(), radius * direction.y(), z * scale);
          for (Precision offset : {Precision(.25) * radius, Precision(0.)}) {
            const Vec_t start = surface - offset * direction;
            Vec_t normal;
            vecgeom::SurfaceHitView<Precision> hit;
            hit.fNormal              = &normal;
            const Precision distance = normalCone.DistanceToOut(start, direction, kInfLength, &hit);
            VECGEOM_ASSERT(Abs(distance - offset) < 1.e-10 * scale);
            VECGEOM_ASSERT(hit.fLeftBehind);
            VECGEOM_ASSERT(Abs(normal.Mag2() - 1.) < 1.e-12);
            VECGEOM_ASSERT((normal - expected).Mag() < 1.e-12);
          }
        }
      }
    }
  }

  if ((aux = c5.Inside(Vec_t(70, 1, 0))) != vecgeom::EInside::kInside)
    std::cout << "c5.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(10, 1, 0) << ", enumInside=" << aux
              << "\n";
  if ((aux = c5.Inside(Vec_t(50, -50, 0))) != vecgeom::EInside::kOutside)
    std::cout << "c5.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(50, -50, 0) << ", enumInside=" << aux
              << "\n";
  if ((aux = c5.Inside(Vec_t(70, 0, 0))) != vecgeom::EInside::kSurface)
    std::cout << "c5.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(70, 0, 0) << ", enumInside=" << aux
              << "\n";
  // on tolerant r, inside z, within phi
  if ((aux = c5.Inside(Vec_t(100, 0, 0))) != vecgeom::EInside::kSurface)
    std::cout << "c5.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(100, 0, 0) << ", enumInside=" << aux
              << "\n";
  if ((aux = c3.Inside(Vec_t(100, 0, 0))) != vecgeom::EInside::kSurface)
    std::cout << "c3.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(100, 0, 0) << ", enumInside=" << aux
              << "\n";
  // on tolerant r, tolerant z, within phi
  if ((aux = c5.Inside(Vec_t(100, 0, 50))) != vecgeom::EInside::kSurface)
    std::cout << "c5.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(100, 0, 50) << ", enumInside=" << aux
              << "\n";
  if ((aux = c3.Inside(Vec_t(100, 0, 50))) != vecgeom::EInside::kSurface)
    std::cout << "c3.Inside() mismatch: Line " << __LINE__ << ", p=" << Vec_t(100, 0, 50) << ", enumInside=" << aux
              << "\n";

  Precision p2 = 1. / std::sqrt(2.), p3 = 1. / std::sqrt(3.);
  bool valid;

  valid = cn1.Normal(Vec_t(0., 50., 0.), norm);
  if (OutRange(norm, Vec_t(p2, p2, 0)))
    std::cout << "cn1.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0, 50, 0) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(p2, p2, 0.)) && valid);
  valid = cn1.Normal(Vec_t(0., 45., 0.), norm);
  if (OutRange(norm, Vec_t(p2, -p2, 0)))
    std::cout << "cn1.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0, 45, 0) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(p2, -p2, 0.)));
  valid = cn1.Normal(Vec_t(0., 45., 50.), norm);
  if (OutRange(norm, Vec_t(p3, -p3, p3)))
    std::cout << "cn1.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0, 45, 50) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(p3, -p3, p3)));
  valid = cn1.Normal(Vec_t(0., 45., -50.), norm);
  if (OutRange(norm, Vec_t(p3, -p3, -p3)))
    std::cout << "cn1.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0, 45, -50) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(p3, -p3, -p3)));
  valid = cn1.Normal(Vec_t(-50., 0., -50.), norm);
  if (OutRange(norm, Vec_t(-p3, -p3, -p3)))
    std::cout << "cn1.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(-50, 0, -50) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(-p3, -p3, -p3)));
  valid = cn1.Normal(Vec_t(-50., 0., 0.), norm);
  if (OutRange(norm, Vec_t(-p2, -p2, 0)))
    std::cout << "cn1.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(-50, 0, 0) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(-p2, -p2, 0.)));
  valid = cn2.Normal(Vec_t(50., 0., 0.), norm);
  if (OutRange(norm, Vec_t(p2, p2, 0)))
    std::cout << "cn2.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(50, 0, 0) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(p2, p2, 0.)));
  valid = c6.Normal(Vec_t(0., 0., 50.), norm);
  if (OutRange(norm, Vec_t(0, 0, 1)))
    std::cout << "c6.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0, 0, 50) << ", valid=" << valid
              << ", normal=" << norm << "\n";
  VECGEOM_ASSERT(ApproxEqual(norm, Vec_t(0., 0., 1.)));

  valid = c1.Normal(ponplz, norm);
  if (OutRange(norm, Vec_t(0, 0, 1)))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << ponplz << ", normal=" << norm << "\n";
  valid = c1.Normal(ponmiz, norm);
  if (OutRange(norm, Vec_t(0, 0, -1)))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << ponmiz << ", normal=" << norm << "\n";
  valid = c1.Normal(ponr1, norm);
  // if (OutRange(norm,Vec_t(-1.0/std::sqrt(2.0),-1.0/std::sqrt(2.0),0)))
  if (OutRange(norm, Vec_t(-p2, -p2, 0)))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << ponr1 << ", normal=" << norm << "\n";
  valid = c1.Normal(ponr2, norm);
  if (OutRange(norm, Vec_t(p2, p2, 0)))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << ponr2 << ", normal=" << norm << "\n";
  valid = c3.Normal(ponphi1, norm);
  if (OutRange(norm, vnphi1))
    std::cout << "c3.Normal() mismatch: Line " << __LINE__ << ", p=" << ponphi1 << ", normal=" << norm << "\n";
  valid = c3.Normal(ponphi2, norm);
  if (OutRange(norm, vnphi2))
    std::cout << "c3.Normal() mismatch: Line " << __LINE__ << ", p=" << ponphi2 << ", normal=" << norm << "\n";
  valid = c4.Normal(ponr2b, norm);
  if (OutRange(norm, vxmz))
    std::cout << "c4.Normal() mismatch: Line " << __LINE__ << ", p=" << ponr2b << ", normal=" << norm << "\n";

  valid = c5.Normal(Vec_t(0.5, 0, -50), norm);
  if (OutRange(norm, Vec_t(0., 0., 0.)))
    std::cout << "c5.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0.5, 0, -50) << ", normal=" << norm
              << ", valid=" << valid << "\n";

  valid = c5.Normal(Vec_t(500, 0, -50), norm);
  if (OutRange(norm, Vec_t(0., 0., 0.)))
    std::cout << "c5.Normal() mismatch: Line " << __LINE__ << ", p=" << Vec_t(500, 0, -50) << ", normal=" << norm
              << ", valid=" << valid << "\n";

  // check that Normal() returns (0,0,0) for points away from the surface

  if ((valid = c1.Normal(pplz, norm)) || OutRange(norm, pzero))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << pplz << ", normal=" << norm
              << ", valid=" << valid << "\n";
  if ((valid = c1.Normal(pmiz, norm)) || OutRange(norm, pzero))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << pmiz << ", normal=" << norm
              << ", valid=" << valid << "\n";
  if ((valid = c1.Normal(pbigx, norm)) || OutRange(norm, pzero))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << pbigx << ", normal=" << norm
              << ", valid=" << valid << "\n";
  if ((valid = c1.Normal(pzero, norm)) || OutRange(norm, pzero))
    std::cout << "c1.Normal() mismatch: Line " << __LINE__ << ", p=" << pzero << ", normal=" << norm
              << ", valid=" << valid << "\n";

  // safety

  Precision dist;
  // Radial tolerance-band points are navigation boundaries.
  Vec_t const outerToleranceOutside(100. + 0.5 * vecgeom::kTolerance, 0., 0.);
  Vec_t const outerToleranceInside(100. - 0.5 * vecgeom::kTolerance, 0., 0.);
  VECGEOM_ASSERT(c1.Inside(outerToleranceOutside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(c1.Contains(outerToleranceOutside));
  VECGEOM_ASSERT(c1.DistanceToIn(outerToleranceOutside, vmx) == 0.);
  VECGEOM_ASSERT(c1.SafetyToIn(outerToleranceOutside) == 0.);
  VECGEOM_ASSERT(c1.Inside(outerToleranceInside) == vecgeom::EInside::kSurface);
  Precision const outerBandExit = c1.DistanceToOut(outerToleranceInside, vx);
  VECGEOM_ASSERT(outerBandExit >= 0. && outerBandExit <= 100. - outerToleranceInside.x() + 8. * kEpsilon * 100.);
  VECGEOM_ASSERT(c1.Inside(outerToleranceInside + outerBandExit * vx) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(c1.SafetyToOut(outerToleranceInside) == 0.);
  Precision const toleranceRadius = 10000. * vecgeom::kTolerance;
  Cone_t toleranceCone("Tolerance endpoint tube", 0., toleranceRadius, 0., toleranceRadius, 1., 0., vecgeom::kTwoPi);
  Precision const lowerOuterRadius = toleranceRadius - vecgeom::kTolerance;
  Vec_t const lowerOuterEndpoint(lowerOuterRadius, 0., 0.);
  VECGEOM_ASSERT(toleranceCone.Inside(lowerOuterEndpoint) == vecgeom::EInside::kSurface);
  Precision const endpointExit = toleranceCone.DistanceToOut(lowerOuterEndpoint, vx);
  VECGEOM_ASSERT(endpointExit >= 0. &&
                 endpointExit <= toleranceRadius - lowerOuterRadius + 8. * kEpsilon * toleranceRadius);
  VECGEOM_ASSERT(toleranceCone.Inside(lowerOuterEndpoint + endpointExit * vx) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(toleranceCone.SafetyToOut(lowerOuterEndpoint) == 0.);

  if constexpr (vecgeom::kConeTolerance > vecgeom::kTolerance) {
    Vec_t const zToleranceOutside(75., 0., 50. + 0.5 * vecgeom::kConeTolerance);
    Vec_t const zToleranceInside(75., 0., 50. - 0.5 * vecgeom::kConeTolerance);
    VECGEOM_ASSERT(c1.Inside(zToleranceOutside) == vecgeom::EInside::kOutside);
    VECGEOM_ASSERT(c1.SafetyToIn(zToleranceOutside) > 0.);
    VECGEOM_ASSERT(c1.Inside(zToleranceInside) == vecgeom::EInside::kInside);
    VECGEOM_ASSERT(c1.SafetyToOut(zToleranceInside) > 0.);
  }

  dist = c4.SafetyToOut(ponphi1);
  if (OutRange(dist, 0))
    std::cout << "c4.S2O() mismatch: Line " << __LINE__ << ", p=" << ponphi1 << ", dist=" << dist << "\n";

  dist = c1.SafetyToOut(ponphi1);
  if (OutRange(dist, 10))
    std::cout << "c1.S2O() mismatch: Line " << __LINE__ << ", p=" << ponphi1 << ", dist=" << dist << "\n";

  dist = c1.SafetyToOut(pnearplz);
  if (OutRange(dist, 5))
    std::cout << "c1.S2O() mismatch: Line " << __LINE__ << ", p=" << pnearplz << ", dist=" << dist << "\n";

  dist = c1.SafetyToOut(pnearmiz);
  if (OutRange(dist, 5))
    std::cout << "c1.S2O() mismatch: Line " << __LINE__ << ", p=" << pnearmiz << ", dist=" << dist << "\n";

  dist = c1.SafetyToOut(ponr1);
  if (OutRange(dist, 0))
    std::cout << "c1.S2O() mismatch: Line " << __LINE__ << ", p=" << ponr1 << ", dist=" << dist << "\n";
  dist = c1.SafetyToOut(ponr2);
  if (OutRange(dist, 0))
    std::cout << "c1.S2O() mismatch: Line " << __LINE__ << ", p=" << ponr2 << ", dist=" << dist << "\n";

  dist = c6.SafetyToOut(pzero);
  if (OutRange(dist, 50))
    std::cout << "c6.S2O() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=" << dist << "\n";

  dist = c5.SafetyToOut(Vec_t(0, -70, 0));
  if (OutRange(dist, 0))
    std::cout << "c5.S2O() mismatch: Line " << __LINE__ << ", p=" << Vec_t(0, -70, 0) << ", dist=" << dist << "\n";

  // distToOut

  dist = c4.DistanceToOut(pplx, vx);
  if (OutRange(dist, 30) || OutRange(norm, vxmz))
    std::cout << "c4.D2O() mismatch: Line " << __LINE__ << ", p=" << pplx << ", dir=" << vx << ", dist=" << dist << " "
              << norm << "\n";

  dist = c2.DistanceToOut(pplx, vx);
  if (OutRange(dist, 30) || OutRange(norm, vxmz))
    std::cout << "c2.D2O() mismatch: Line " << __LINE__ << ", p=" << pplx << ", dir=" << vx << ", dist=" << dist << " "
              << norm << "\n";

  dist = c4.DistanceToOut(pplx, vmx);
  if (OutRange(dist, 70))
    std::cout << "c4.D2O() mismatch: Line " << __LINE__ << ", p=" << pplx << ", dir=" << vmx << ", dist=" << dist << " "
              << norm << "\n";

  dist = c2.DistanceToOut(pplx, vmx);
  if (OutRange(dist, 70))
    std::cout << "c2.D2O() mismatch: Line " << __LINE__ << ", p=" << pplx << ", dir=" << vmx << ", dist=" << dist << " "
              << norm << "\n";

  dist = c3.DistanceToOut(ponphi1, vmy);
  if (OutRange(dist, 0) || OutRange(norm, vnphi1))
    std::cout << "c3.D2O() mismatch: Line " << __LINE__ << ", PhiS1 p=" << ponphi1 << ", dir=" << vmy
              << ", dist=" << dist << " normal=" << norm << "\n";
  dist = c3.DistanceToOut(ponphi1, vy);
  // norm=pNorm->unit();
  if (OutRange(dist, 2 * 60 * std::sin(VECGEOM_NAMESPACE::kPi / 6)) || OutRange(norm, vnphi2))
    std::cout << "c3.D2O() mismatch: Line " << __LINE__ << ", PhiS2 p=" << ponphi1 << ", dir=" << vy
              << ", dist=" << dist << " " << norm << "\n";

  dist = c3.DistanceToOut(ponphi2, vy);
  if (OutRange(dist, 0) || OutRange(norm, vnphi2))
    std::cout << "c3.D2O() mismatch: Line " << __LINE__ << ", PhiE1 p=" << ponphi2 << ", dir=" << vy
              << ", dist=" << dist << " " << norm << "\n";

  dist = c3.DistanceToOut(ponphi2, vmy);
  if (OutRange(dist, 2 * 60 * std::sin(VECGEOM_NAMESPACE::kPi / 6)) || OutRange(norm, vnphi1))
    std::cout << "c3.D2O() mismatch: Line " << __LINE__ << ", PhiE3 p=" << ponphi2 << ", dir=" << vmy
              << ", dist=" << dist << " " << norm << "\n";

  dist = c6.DistanceToOut(ponplz, vmz);
  if (OutRange(dist, 100) || OutRange(norm, vmz))
    std::cout << "c6.D2O() mismatch: Line " << __LINE__ << ", Top Z1 p=" << ponplz << ", dir=" << vmz
              << ", dist=" << dist << " " << norm << "\n";
  dist = c6.DistanceToOut(ponplz, vz);
  if (OutRange(dist, 0) || OutRange(norm, vz))
    std::cout << "c6.D2O() mismatch: Line " << __LINE__ << ", Top Z2 p=" << ponplz << ", dir=" << vz
              << ", dist=" << dist << " " << norm << "\n";

  dist = c6.DistanceToOut(ponmiz, vz);
  if (OutRange(dist, 100) || OutRange(norm, vz))
    std::cout << "c6.D2O() mismatch: Line " << __LINE__ << ", Lower Z1 p=" << ponmiz << ", dir=" << vz
              << ", dist=" << dist << " " << norm << "\n";

  dist = c6.DistanceToOut(ponmiz, vmz);
  if (OutRange(dist, 0) || OutRange(norm, vmz))
    std::cout << "c6.D2O() mismatch: Line " << __LINE__ << ", Lower z2 p=" << ponmiz << ", dir=" << vmz
              << ", dist=" << dist << " " << norm << "\n";

  // Test case for rmax root bug
  dist           = c7.DistanceToOut(ponr2, vmx);
  Precision aux1 = 100. / std::sqrt(2.) - std::sqrt(95. * 95. - 100. * 100. / 2.);
  if (OutRange(dist, aux1))
    std::cout << "c7.D2O() mismatch: Line " << __LINE__ << ", rmax root bug p=" << ponr2 << ", dir=" << vmx
              << ", dist=" << dist << " " << norm << "\n";

  // Parallel radii test cases
  dist = c8a.DistanceToOut(pparr2, vparr);
  if (OutRange(dist, 100. * std::sqrt(5.) / 2.) || OutRange(norm, vz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr2a p=" << pparr2 << ", dir=" << vparr
              << ", dist=" << dist << " " << norm << "\n";

  dist = c8a.DistanceToOut(pparr2, -vparr);
  if (OutRange(dist, 0) || OutRange(norm, vmz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr2b p=" << pparr2 << ", dir=" << -vparr
              << ", dist=" << dist << " " << norm << "\n";

  dist = c8a.DistanceToOut(pparr2, vz);
  if (OutRange(dist, 100) || OutRange(norm, vz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr2c p=" << pparr2 << ", dir=" << vz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8a.DistanceToOut(pparr2, vmz);
  if (OutRange(dist, 0) || OutRange(norm, vmz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr2d p=" << pparr2 << ", dir=" << vmz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8a.DistanceToOut(pparr3, vparr);
  if (OutRange(dist, 0) || OutRange(norm, vz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr3a p=" << pparr3 << ", dir=" << vparr
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8a.DistanceToOut(pparr3, -vparr);
  if (OutRange(dist, 100 * std::sqrt(5.) / 2.) || OutRange(norm, vmz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr3b p=" << pparr3 << ", dir=" << -vparr
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8a.DistanceToOut(pparr3, vz);
  if (OutRange(dist, 0) || OutRange(norm, vz))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", solid parr3c p=" << pparr3 << ", dir=" << vz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8a.DistanceToOut(pparr3, vmz);
  if (OutRange(dist, 50) || OutRange(norm, Vec_t(0, 2. / std::sqrt(5.0), -1. / std::sqrt(5.0))))
    std::cout << "c8a.D2O() mismatch: Line " << __LINE__ << ", p=" << pparr3 << ", dir=" << vmz << ", dist=" << dist
              << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr2, vparr);
  if (OutRange(dist, 100 * std::sqrt(5.) / 2.) || OutRange(norm, vz))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr2a p=" << pparr2 << ", dir=" << vparr
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr2, -vparr);
  if (OutRange(dist, 0) || OutRange(norm, vmz))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr2b p=" << pparr2 << ", dir=" << -vparr
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr2, vz);
  if (OutRange(dist, 50))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr2c p=" << pparr2 << ", dir=" << vz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr2, vmz);
  if (OutRange(dist, 0) || OutRange(norm, vmz))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr2d p=" << pparr2 << ", dir=" << vmz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr3, vparr);
  if (OutRange(dist, 0) || OutRange(norm, vz))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr3 p=" << pparr3 << ", dir=" << vparr
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr3, -vparr);
  if (OutRange(dist, 100. * std::sqrt(5.) / 2.) || OutRange(norm, vmz))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr3b p=" << pparr3 << ", dir=" << -vparr
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr3, vz);
  if (OutRange(dist, 0) || OutRange(norm, vz))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr3c p=" << pparr3 << ", dir=" << vz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c8b.DistanceToOut(pparr3, vmz);
  if (OutRange(dist, 50) || OutRange(norm, Vec_t(0, 2. / std::sqrt(5.), -1.0 / std::sqrt(5.))))
    std::cout << "c8b.D2O() mismatch: Line " << __LINE__ << ", hollow parr3d p=" << pparr3 << ", dir=" << vmz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c9.DistanceToOut(Vec_t(1e3 * tolerance, 0, 50), vx2mz);
  if (testingvecgeom) {
    if (OutRange(dist, 111.8033988))
      std::cout << "c9.D2Out() mismatch: Line " << __LINE__ << ", p=(1e3*tolerance,0,50), dir=" << vx2mz
                << ", dist=" << dist << " normal=" << norm << "\n";
  } else {
    if (OutRange(dist, 111.8033988) || OutRange(norm, Vec_t(0, 0, -1.0)))
      std::cout << "c9.D2Out() mismatch: Line " << __LINE__ << ", p=(1e3*tolerance,0,50), dir=" << vx2mz
                << ", dist=" << dist << " normal=" << norm << "\n";
  }
  dist = c9.DistanceToOut(Vec_t(5, 0, 50), vx2mz);
  if (OutRange(dist, 111.8033988) || OutRange(norm, Vec_t(0, 0, -1.0)))
    std::cout << "c9.D2O() mismatch: Line " << __LINE__ << ", p=" << Vec_t(5, 0, 50) << ", dir=" << vx2mz
              << ", dist=" << dist << " normal=" << norm << "\n";

  dist = c9.DistanceToOut(Vec_t(10, 0, 50), vx2mz);
  if (testingvecgeom) {
    if (OutRange(dist, 111.8033988))
      std::cout << "c9.D2O() mismatch: Line " << __LINE__ << ", p=(10,0,50), dir=" << vx2mz << ", dist=" << dist
                << " normal=" << norm << "\n";
  } else {
    if (OutRange(dist, 111.8033988) || OutRange(norm, Vec_t(0, 0, -1.0)))
      std::cout << "c9.D2O() mismatch: Line " << __LINE__ << ", p=(10,0,50), dir=" << vx2mz << ", dist=" << dist
                << " normal=" << norm << "\n";
  }

  Vec_t point = {0.28628920024909, -0.43438111004815, -2949.0};
  Vec_t dir   = {6.0886686196674e-05, -9.2382200635766e-05, 0.99999999387917};
  dist        = cms.DistanceToOut(point, dir);
  if (OutRange(dist, 5898.0))
    std::cout << "cms.D2O() mismatch: Line " << __LINE__ << ", p=" << point << ", dir=" << dir << ", dist=" << dist
              << " normal=" << norm << "\n";

  point = Vec_t(0.28628920024909, -0.43438111004815, -2949.0 + tolerance * 0.25);
  dir   = Vec_t(6.0886686196674e-05, -9.2382200635766e-05, 0.99999999387917);
  dist  = cms.DistanceToOut(point, dir);
  if (OutRange(dist, 5898.0))
    std::cout << "cms.D2O() mismatch: Line " << __LINE__ << ", p=" << point << ", dir=" << dir << ", dist=" << dist
              << " normal=" << norm << "\n";

  point = Vec_t(0.28628920024909, -0.43438111004815, -2949.0 - tolerance * 0.25);
  dir   = Vec_t(6.0886686196674e-05, -9.2382200635766e-05, 0.99999999387917);
  dist  = cms.DistanceToOut(point, dir);
  if (OutRange(dist, 5898.0))
    std::cout << "cms.D2O() mismatch: Line " << __LINE__ << ", p=" << point << ", dir=" << dir << ", dist=" << dist
              << " " << norm << "\n";

  point = Vec_t(-344.13684353113, 258.98049377272, -158.20772167926);
  dir   = Vec_t(-0.30372024336672, -0.5581146924652, 0.77218003329776);
  dist  = cms2.DistanceToOut(point, dir);
  if (OutRange(dist, 0.))
    std::cout << "cms.D2O() mismatch: Line " << __LINE__ << ", p=" << point << ", dir=" << dir << ", dist=" << dist
              << " " << norm << "\n";

  dist = ctest10.DistanceToOut(pct10e2, d1);
  // if (OutRange(dist,111.8033988)||
  //     convex) //||
  //        OutRange(norm,Vec_t(0,0,-1.0))) this is false!
  // instead of checking an arbitrary value, check that point+step*direction is on the surface
  if (ctest10.Inside(pct10e2 + dist * d1) != vecgeom::EInside::kSurface)
    std::cout << "ctest10.Inside() mismatch: Line " << __LINE__ << ", p=" << pct10e2 + dist * d1 << ", p is on "
              << ctest10.Inside(pct10e2) << " pct10e2=" << pct10e2 << " norm=" << norm << "\n";

  dist = ctest10.DistanceToOut(pct10e3, d1);
  // norm=pNorm->unit();
  // if (OutRange(dist,111.8033988)||
  //     convex||
  //     OutRange(norm,Vec_t(0,0,-1.0)))
  if (ctest10.Inside(pct10e3 + dist * d1) != vecgeom::EInside::kSurface)
    std::cout << "ctest10.Inside() mismatch: Line " << __LINE__ << ", ctest10.DistanceToOut(pct10e3,d1,...) = " << dist
              << "\n";

  /////////////////////////////////////////////
  //

  // std::cout <<"Mismatch: Line "<< __LINE__ <<", Testing Cone_t::DistanceToIn(p) ...\n";

  dist = c1.SafetyToIn(pzero);
  if (OutRange(dist, 50))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=A " << dist << "\n";

  dist = c1.SafetyToIn(pplx);
  if (OutRange(dist, 20))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=B " << dist << "\n";

  dist = c1.SafetyToIn(pply);
  if (OutRange(dist, 20))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=C " << dist << "\n";

  dist = c4.SafetyToIn(pply);
  if (OutRange(dist, 120 * std::sin(VECGEOM_NAMESPACE::kPi / 3)))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=D " << dist << "\n";

  dist = c4.SafetyToIn(pmiy);
  if (OutRange(dist, 120 * std::sin(VECGEOM_NAMESPACE::kPi / 3)))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=D " << dist << "\n";

  dist = c1.SafetyToIn(pplz);
  if (OutRange(dist, 70))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=E " << dist << "\n";
  // Check with both rmins=0
  dist = c5.SafetyToIn(pplx);
  if (OutRange(dist, 20. / std::sqrt(2.)))
    std::cout << "S2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=F " << dist << "\n";

  /////////////////////////////////////////////////////
  //

  // std::cout <<"Mismatch: Line "<< __LINE__ <<", Testing Cone_t::DistanceToIn(p,v,...) ...\n";

  dist = c1.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=A " << dist << "\n";

  dist = c2.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c2.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c3.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c3.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c4.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c4.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c5.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c5.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c6.DistanceToIn(pplz, vmz);
  if (OutRange(dist, 70.0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c6.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c7.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c7.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c8a.DistanceToIn(pplz, vmz);
  if (OutRange(dist, 70.0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c8a.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c8b.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c8b.DistanceToIn(pplz,vmz) = " << dist << "\n";

  dist = c8c.DistanceToIn(pplz, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c8c.DistanceToIn(pplz,vmz) = " << dist << "\n";

  // Cone is with Rmin=Rmax=0 at +dz
  dist = c9.DistanceToIn(pplz, vmz);
  if (OutRange(dist, 70.0)) {
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c9.DistanceToIn(pplz,vmz) = " << dist << "\n";
  }
  dist = c9.DistanceToIn(Vec_t(0, 0, 50), vmz);
  if (OutRange(dist, 0.0)) {
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c9.DistanceToIn((0,0,50),vmz) = " << dist << "\n";
  }
  ///////////////

  dist = c1.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=A " << dist << "\n";

  dist = c2.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c2.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c3.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c3.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c4.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c4.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c5.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c5.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c6.DistanceToIn(pmiz, vz);
  if (OutRange(dist, 70.0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c6.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c7.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c7.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c8a.DistanceToIn(pmiz, vz);
  if (OutRange(dist, 70.0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c8a.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c8b.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c8b.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c8c.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c8c.DistanceToIn(pmiz,vz) = " << dist << "\n";

  dist = c9.DistanceToIn(pmiz, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", Error:c9.DistanceToIn(pmiz,vz) = " << dist << "\n";

  //////////////

  dist = c1.DistanceToIn(pplx, vmx);
  if (OutRange(dist, 20))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=B " << dist << "\n";
  dist = c1.DistanceToIn(pplz, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=C " << dist << "\n";
  dist = c4.DistanceToIn(pply, vmy);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=D " << dist << "\n";

  dist = c1.DistanceToIn(pydx, vmy);
  if (OutRange(dist, 70))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=E " << dist << "\n";
  dist = c3.DistanceToIn(pydx, vmy);
  if (OutRange(dist, 150 - 60 * std::tan(VECGEOM_NAMESPACE::kPi / 6)))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=F " << dist << "\n";

  dist = c1.DistanceToIn(pplx, vmx);
  if (OutRange(dist, 20))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=G " << dist << "\n";
  dist = c1.DistanceToIn(pplx, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=G2 " << dist << "\n";

  dist = c4.DistanceToIn(pbigx, vmx);
  if (OutRange(dist, 350))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=G3 " << dist << "\n";

  dist = c4.DistanceToIn(pzero, vx);
  if (OutRange(dist, 50))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=H " << dist << "\n";

  dist = c1.DistanceToIn(ponr2, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=I" << dist << "\n";
  dist = c1.DistanceToIn(ponr2, vmx);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=I2" << dist << "\n";

  dist = c1.DistanceToIn(ponr1, vx);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=J" << dist << "\n";
  dist = c1.DistanceToIn(ponr1, vmx);
  if (OutRange(dist, 2.0 * std::sqrt(50 * 50 / 2.)))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=J2" << dist << "\n";

  dist = c1.DistanceToIn(ponr2, vmxmy);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=K" << dist << "\n";

  // Parallel test case -> parallel to both radii
  dist = c8b.DistanceToIn(pparr1, vparr);
  if (OutRange(dist, 100 * std::sqrt(5.) / 2.))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=parr1 " << dist << "\n";
  dist = c8b.DistanceToIn(pparr2, -vparr);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=parr2 " << dist << "\n";
  dist = c8b.DistanceToIn(pparr3, vparr);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=parr3a " << dist << "\n";
  dist = c8b.DistanceToIn(pparr3, -vparr);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=parr3b " << dist << "\n";

  // Check we don't Hit `shadow cone' at `-ve radius' on rmax or rmin
  dist = c8a.DistanceToIn(proot1, vz);
  if (OutRange(dist, 1000))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=shadow rmax root problem " << dist
              << "\n";

  dist = c8c.DistanceToIn(proot2, vz);
  if (OutRange(dist, 1000))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", p=" << pzero << ", dist=shadow rmin root problem " << dist
              << "\n";

  dist = cms2.DistanceToIn(Vec_t(-344.13684353113, 258.98049377272, -158.20772167926),
                           Vec_t(-0.30372022869765, -0.55811472925794, 0.77218001247454));
  if (OutRange(dist, kInfLength)) std::cout << "cms2.DistanceToIn(Vec_t(-344.1 ... = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10,vx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10, vmx);
  if (OutRange(dist, 110))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10,vmx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10, vy);
  if (OutRange(dist, 10.57961))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10,vy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10, vmy);
  if (OutRange(dist, 71.5052))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10,vmy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10,vz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi1, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1,vx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi1, vmx);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1,vmx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi1, vy);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1,vy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi1, vmy);
  if (OutRange(dist, 80.83778))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1,vmy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi1, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1,vz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi1, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1,vmz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2,vx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2, vmx);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2,vmx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2, vy);
  if (OutRange(dist, 77.78352))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2,vy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2, vmy);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2,vmy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2,vz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2, vmz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2,vmz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10mx, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10mx,vx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10mx, vmx);
  if (OutRange(dist, 0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10mx,vmx) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10mx, vy);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10mx,vy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10mx, vmy);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10mx,vmy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10mx, vz);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10mx,vz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10mx, vmz);
  if (OutRange(dist, 0.0))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10mx,vmz) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10e1, d1);
  if (OutRange(dist, 1171.1712))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10e1,d1) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10e4, d1);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10e4,d1) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pt10s2, vt10d);
  if (OutRange(dist, 142.8017))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pt10s2,vt10d) = " << dist << "\n";

  Precision arad = 90.;

  Vec_t pct10phi1r(arad * std::cos(10. * VECGEOM_NAMESPACE::kPi / 180.),
                   arad * std::sin(10 * VECGEOM_NAMESPACE::kPi / 180.), 0);
  Vec_t pct10phi2r(arad * std::cos(50. * VECGEOM_NAMESPACE::kPi / 180.),
                   -arad * std::sin(50 * VECGEOM_NAMESPACE::kPi / 180.), 0);

  dist = ctest10.DistanceToIn(pct10phi1r, vmy);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi1r,vmy) = " << dist << "\n";

  dist = ctest10.DistanceToIn(pct10phi2r, vx);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(pct10phi2r,vx) = " << dist << "\n";

  Vec_t alex1P(49.840299921054168, -59.39735648688918, -20.893051766050633);
  Vec_t alex1V(0.6068108874999103, 0.35615926907657169, 0.71058505603651234);

  in = ctest10.Inside(alex1P);
  // std::cout <<"Inside() mismatch: Line "<< __LINE__ <<", ctest10.Inside(alex1P) = " <<in<<"\n";
  // VECGEOM_ASSERT(in == vecgeom::EInside::kSurface);

  dist = ctest10.DistanceToIn(alex1P, alex1V);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(alex1P,alex1V) = " << dist << "\n";

  dist = ctest10.DistanceToOut(alex1P, alex1V);
  if (OutRange(dist, 0))
    std::cout << "ctest10.D2O() mismatch: Line " << __LINE__ << ", p=" << alex1P << ", dir=" << alex1V
              << ", dist=" << dist << " " << norm << "\n";

  Vec_t alex2P(127.0075852717127, -514.1050841937065, 69.47104834263656);
  Vec_t alex2V(0.1277616879490939, 0.4093610465777845, 0.9033828007202369);

  in = ctest10.Inside(alex2P);
  // std::cout <<"Inside() mismatch: Line "<< __LINE__ <<", ctest10.Inside(alex2P) = " <<in<<"\n";
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);

  dist = ctest10.DistanceToIn(alex2P, alex2V);
  if (OutRange(dist, kInfLength))
    std::cout << "D2I() mismatch: Line " << __LINE__ << ", ctest10.DistanceToIn(alex2P,alex2V) = " << dist << "\n";

  // Add Error of CMS, point on the Inner Surface going // to imaginary cone
  Cone_t testc("cCone", 261.9, 270.4, 1066.5, 1068.7, 274.75, 0., 2 * VECGEOM_NAMESPACE::kPi);
  dir = Vec_t(0.653315775, 0.5050862758, 0.5639737158);
  Precision x, y, z;
  x          = -296.7662086;
  y          = -809.1328836;
  z          = 13210.2270 - (12800.5 + 274.75);
  point      = Vec_t(x, y, z);
  dist       = testc.DistanceToOut(point, dir);
  Vec_t newp = point + dist * dir;
  // std::cout<<"CMS problem: DistOut has to be small="<<testc.DistanceToOut(point,dir,norm,convex)<<"\n";
  // std::cout<<"CMS problem: DistInNew has to be kInfLength="<<testc.DistanceToIn(newp,dir)<<"\n";
  VECGEOM_ASSERT(dist < 0.05);
  dist = testc.DistanceToIn(newp, dir);
  //  VECGEOM_ASSERT(ApproxEqual<Precision>(dist,kInfLength));

  // Second test for Cons derived from testG4Cons1.cc
  pbigx = Vec_t(100, 0, 0);
  Vec_t pbigy(0, 100, 0), pbigz(0, 0, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);

  Vec_t ponxside(50, 0, 0);

  Precision Dist;

  Cone_t t1("Solid TubeLike #1", 0, 50, 0, 50, 50, 0, 2. * VECGEOM_NAMESPACE::kPi);
  Cone_t test10("test10", 20.0, 80.0, 60.0, 140.0, 100.0, 0.17453292519943, 5.235987755983);

  Cone_t test10a("aCone", 20, 60, 80, 140, 100, 10. * VECGEOM_NAMESPACE::kPi / 180.,
                 300. * VECGEOM_NAMESPACE::kPi / 180.);

  // Check Inside
  VECGEOM_ASSERT(t1.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(t1.Inside(pbigx) == vecgeom::EInside::kOutside);

  // Check Surface Normal

  valid = t1.Normal(ponxside, norm);
  VECGEOM_ASSERT(ApproxEqual(norm, vx));

  // SafetyToOut(P)
  Dist = t1.SafetyToOut(pzero);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));

  // DistanceToOut(P,V)
  Dist  = t1.DistanceToOut(pzero, vx);
  valid = t1.Normal(pzero + Dist * vx, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vx));
  Dist  = t1.DistanceToOut(pzero, vmx);
  valid = t1.Normal(pzero + Dist * vmx, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vmx));
  Dist  = t1.DistanceToOut(pzero, vy);
  valid = t1.Normal(pzero + Dist * vy, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vy));
  Dist  = t1.DistanceToOut(pzero, vmy);
  valid = t1.Normal(pzero + Dist * vmy, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vmy));
  Dist  = t1.DistanceToOut(pzero, vz);
  valid = t1.Normal(pzero + Dist * vz, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vz));
  Dist  = t1.DistanceToOut(pzero, vmz);
  valid = t1.Normal(pzero + Dist * vmz, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vmz));
  Dist  = t1.DistanceToOut(pzero, vxy);
  valid = t1.Normal(pzero + Dist * vxy, norm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50) && ApproxEqual(norm, vxy));

  // SafetyToIn(P)
  Dist = t1.SafetyToIn(pbigx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.SafetyToIn(pbigmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.SafetyToIn(pbigy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.SafetyToIn(pbigmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.SafetyToIn(pbigz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.SafetyToIn(pbigmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));

  // DistanceToIn(P,V)
  Dist = t1.DistanceToIn(pbigx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigmx, vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigmy, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigmz, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigx, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  // point is on (Rmin,z=-100) but travels away from the volume and will never get inside it
  Dist = test10.DistanceToIn(Vec_t(19.218716967888, 5.5354239324172, -100.0),
                             Vec_t(-0.25644483536346, -0.073799216676426, 0.96373737191901));
  std::cout << "D2I() mismatch: Line " << __LINE__ << ", test10::DistToIn =" << Dist << "\n";
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = test10.DistanceToOut(Vec_t(19.218716967888, 5.5354239324172, -100.0),
                              Vec_t(-0.25644483536346, -0.073799216676426, 0.96373737191901));
  // std::cout<<"D2O() mismatch: Line "<< __LINE__ <<", test10::DistToOut ="<<Dist<<"\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));

  // Shallow entry through a phi face 3 m from the axis: a start within
  // tolerance of the face enters now, although its ray root is ~-1e-5.
  Cone_t narrowPhi("narrow phi", 2791.24, 3200., 2791.25, 2811.25, 415., 21. * VECGEOM_NAMESPACE::kPi / 180.,
                   0.39999999999999858 * VECGEOM_NAMESPACE::kPi / 180.);
  Dist = narrowPhi.DistanceToIn(Vec_t(2758.4254846121339, 1081.0151266042083, 73.215413852991276),
                                Vec_t(-0.19143957353110475, -0.075024563291389929, 0.97863282419361208));
  VECGEOM_ASSERT(Dist <= VECGEOM_NAMESPACE::kConeTolerance);

  // From the rim of the top cap, a ray entering through the (nearly flat) cone
  // side but rising above the cap leaves at once: no material lies above it.
  Cone_t flatTop("flat top section", 57.0, 57.2, 51.5, 51.7, 0.2, 0., 2 * VECGEOM_NAMESPACE::kPi);
  Dist = flatTop.DistanceToOut(Vec_t(37.153319245146008, -35.951623771836772, 0.19999999999998863),
                               Vec_t(-0.90352623332055448, -0.42834268178458929, 0.012762941007350497));
  VECGEOM_ASSERT(Dist <= VECGEOM_NAMESPACE::kConeTolerance);

  // CalculateExtent
  // A tolerated outer-wall start with no quadratic chord leaves at zero;
  // a genuine inward chord and concave inner-wall continuation must remain positive.
  Cone_t shallowCylinder("shallow cylinder", 1., 3., 1., 3., 10., 0., kTwoPi);
  Vec_t bandPoint(3. + .25 * kTolerance, 0., 0.);
  Vec_t shallowDirection(-1.e-5, std::sqrt(1. - 1.e-10), 0.);
  Vec_t bandNormal(2., 3., 4.);
  SurfaceHitView<Precision> bandHit;
  bandHit.fNormal = &bandNormal;
  VECGEOM_ASSERT(shallowCylinder.Inside(bandPoint) == EInside::kSurface);
  Dist = shallowCylinder.DistanceToOut(bandPoint, shallowDirection, kInfLength, &bandHit);
  VECGEOM_ASSERT(Dist == 0.);
  VECGEOM_ASSERT(bandHit.fLeftBehind && ApproxEqual(bandNormal, Vec_t(1., 0., 0.)));
  VECGEOM_ASSERT(shallowCylinder.DistanceToIn(bandPoint, shallowDirection) == kInfLength);
  VECGEOM_ASSERT(shallowCylinder.DistanceToOut(bandPoint, Vec_t(-1.e-4, std::sqrt(1. - 1.e-8), 0.)) > 1.e-4);
  VECGEOM_ASSERT(ApproxEqual<Precision>(shallowCylinder.DistanceToOut(Vec_t(1., 0., 0.), vy), std::sqrt(8.)));
  VECGEOM_ASSERT(shallowCylinder.DistanceToOut(Vec_t(3. + 32. * kConeTolerance, 0., 0.), shallowDirection) == -1.);

  Cone_t largeClosingRing("large closing ring", 1238., 1455.22, 1455.22, 1455.22, 178.65, 0., kTwoPi);
  const Vec_t closingBandPoint(814.71418331248685, -1205.780265185243, -116.77035412570592);
  Dist = largeClosingRing.DistanceToOut(closingBandPoint, Vec_t(-.82858967945202633, -.55985635935085021, 0.),
                                        kInfLength, &bandHit);
  VECGEOM_ASSERT(Dist == 0.);
  VECGEOM_ASSERT(bandHit.fLeftBehind &&
                 ApproxEqual(bandNormal, Vec_t(closingBandPoint.x(), closingBandPoint.y(), 0.).Unit()));

  // At a large transformed wall, squared-radius roundoff must not make both grazing queries zero.
  Cone_t largeTaper("large taper", 0., 145.632294429708, 0., 68565.2785145889, 2501256.4, 0., kTwoPi);
  const Vec_t largeBandPoint(24130.454898400119, -22536.721032403253, -97794.538479498588);
  const Vec_t largeGrazingDirection(-.66450435703808253, -.70662427897355229, -.24313800164209595);
  VECGEOM_ASSERT(largeTaper.DistanceToIn(largeBandPoint, largeGrazingDirection) > kTolerance ||
                 largeTaper.DistanceToOut(largeBandPoint, largeGrazingDirection) > kTolerance);

  // A nearly horizontal wall must use the same radial equation for surface entry and exit.
  Cone_t steepTaper("steep taper", 0., 30., 0., 50., .000500000000000167, 0., kTwoPi);
  const Vec_t steepPoints[]     = {{-16.571796475710578, 28.426793814718877, -.00035477429738595134},
                                   {-2.6823411947357716, -38.619206560811776, -.000064387648784247631}};
  const Vec_t steepDirections[] = {{-.029521155067716621, -.99956415482091554, -.000042433669609619758},
                                   {.74246816413907879, -.66988135090384404, .000030841316579828153}};
  for (int i = 0; i < 2; ++i) {
    VECGEOM_ASSERT(steepTaper.DistanceToIn(steepPoints[i], steepDirections[i]) > kTolerance ||
                   steepTaper.DistanceToOut(steepPoints[i], steepDirections[i]) > kTolerance);
  }

  Vec_t minExtent, maxExtent;
  t1.Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-50, -50, -50)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(50, 50, 50)));
  ctest10.Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-140, -140, -100)));

#ifndef VECGEOM_NO_SPECIALIZATION
  // Tests for Specialized Cones
  Precision sRmin1 = 0., sRmax1 = 5., sRmin2 = 0., sRmax2 = 5., sDz = 5., sSphi = 0., sDphi = vecgeom::kTwoPi;
  auto nonHollowTubeLikeCone =
      vecgeom::GeoManager::MakeInstance<vecgeom::cxx::UnplacedCone>(sRmin1, sRmax1, sRmin2, sRmax2, sDz, sSphi, sDphi);
  sRmin1 = 2.;
  sRmin2 = 2.;
  auto hollowTubeLikeCone =
      vecgeom::GeoManager::MakeInstance<vecgeom::cxx::UnplacedCone>(sRmin1, sRmax1, sRmin2, sRmax2, sDz, sSphi, sDphi);
  sDphi = vecgeom::kPi;
  auto hollowTubeLikeConeWithPiSector =
      vecgeom::GeoManager::MakeInstance<vecgeom::cxx::UnplacedCone>(sRmin1, sRmax1, sRmin2, sRmax2, sDz, sSphi, sDphi);
  sDphi = vecgeom::kPi / 3.;
  auto hollowTubeLikeConeWithSmallerThanPiSector =
      vecgeom::GeoManager::MakeInstance<vecgeom::cxx::UnplacedCone>(sRmin1, sRmax1, sRmin2, sRmax2, sDz, sSphi, sDphi);
  sDphi = 4 * vecgeom::kPi / 3.;
  auto hollowTubeLikeConeWithBiggerThanPiSector =
      vecgeom::GeoManager::MakeInstance<vecgeom::cxx::UnplacedCone>(sRmin1, sRmax1, sRmin2, sRmax2, sDz, sSphi, sDphi);

  using NonHollowTubeLikeCone =
      vecgeom::SUnplacedImplAs<vecgeom::cxx::SUnplacedCone<vecgeom::cxx::ConeTypes::NonHollowCone>,
                               vecgeom::cxx::SUnplacedTube<vecgeom::cxx::TubeTypes::NonHollowTube>>;
  using HollowTubeLikeCone = vecgeom::SUnplacedImplAs<vecgeom::cxx::SUnplacedCone<vecgeom::cxx::ConeTypes::HollowCone>,
                                                      vecgeom::cxx::SUnplacedTube<vecgeom::cxx::TubeTypes::HollowTube>>;
  using HollowTubeLikeConeWithPiSector =
      vecgeom::SUnplacedImplAs<vecgeom::cxx::SUnplacedCone<vecgeom::cxx::ConeTypes::HollowConeWithPiSector>,
                               vecgeom::cxx::SUnplacedTube<vecgeom::cxx::TubeTypes::HollowTubeWithPiSector>>;
  using HollowTubeLikeConeWithSmallerThanPiSector =
      vecgeom::SUnplacedImplAs<vecgeom::cxx::SUnplacedCone<vecgeom::cxx::ConeTypes::HollowConeWithSmallerThanPiSector>,
                               vecgeom::cxx::SUnplacedTube<vecgeom::cxx::TubeTypes::HollowTubeWithSmallerThanPiSector>>;
  using HollowTubeLikeConeWithBiggerThanPiSector =
      vecgeom::SUnplacedImplAs<vecgeom::cxx::SUnplacedCone<vecgeom::cxx::ConeTypes::HollowConeWithBiggerThanPiSector>,
                               vecgeom::cxx::SUnplacedTube<vecgeom::cxx::TubeTypes::HollowTubeWithBiggerThanPiSector>>;

  // Checking type of TubeLikeCone, it should return true with pointer of TubeLikeCone
  VECGEOM_ASSERT(dynamic_cast<NonHollowTubeLikeCone *>(nonHollowTubeLikeCone));
  VECGEOM_ASSERT(dynamic_cast<HollowTubeLikeCone *>(hollowTubeLikeCone));
  VECGEOM_ASSERT(dynamic_cast<HollowTubeLikeConeWithPiSector *>(hollowTubeLikeConeWithPiSector));
  VECGEOM_ASSERT(dynamic_cast<HollowTubeLikeConeWithSmallerThanPiSector *>(hollowTubeLikeConeWithSmallerThanPiSector));
  VECGEOM_ASSERT(dynamic_cast<HollowTubeLikeConeWithBiggerThanPiSector *>(hollowTubeLikeConeWithBiggerThanPiSector));

#endif

  return true;
}

// A conical tolerance band ends at the finite cap rim, even for a very steep side.
void TestFiniteConeExtent()
{
  using K = ConeImplementation<ConeTypes::UniversalCone>;
  using V = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (bool inner : {false, true})
      for (bool mirrored : {false, true})
        for (Precision span : {kTwoPi, 1.9 * kPi}) {
          Precision lo = 344. * scale, hi = 458.1 * scale, dz = .005 * scale;
          const ConeStruct<Precision> cone(
              inner ? (mirrored ? hi : lo) : 0., inner ? 600. * scale : (mirrored ? hi : lo),
              inner ? (mirrored ? lo : hi) : 0., inner ? 600. * scale : (mirrored ? lo : hi), dz, 0., span);
          const Precision endSign = (inner != mirrored) ? -1. : 1.;
          const V radial(std::cos(.25), std::sin(.25), 0.);
          for (Precision radialGap : {1.e-6 * scale, 1.e-4 * scale})
            for (Precision offset : {-.75, -.25, 0., .25, .75, 10., 1000.}) {
              const V point =
                  (inner ? lo - radialGap : hi + radialGap) * radial + V(0., 0., endSign * (dz + offset * kTolerance));
              Inside_t state;
              K::Inside(cone, point, state);
              VECGEOM_ASSERT(state == EInside::kOutside);
              bool contains;
              K::Contains(cone, point, contains);
              VECGEOM_ASSERT(!contains);
              Precision safety, exit;
              K::SafetyToIn(cone, point, safety);
              VECGEOM_ASSERT(safety + 8. * kEpsilon * hi >= std::hypot(radialGap, offset * kTolerance) / std::sqrt(2.));
              VECGEOM_ASSERT(safety <= std::hypot(radialGap, offset * kTolerance) + 8. * kEpsilon * hi);
              K::SafetyToOut(cone, point, safety);
              VECGEOM_ASSERT(safety < 0.);
              const V direction = (inner ? 1. : -1.) * radial;
              K::DistanceToOut(cone, point, direction, kInfLength, exit);
              VECGEOM_ASSERT(exit < 0.);
              Precision entry;
              K::DistanceToIn(cone, point, direction, kInfLength, entry);
              VECGEOM_ASSERT(entry > kTolerance);
              if (entry < kInfLength) {
                K::Inside(cone, point + entry * direction, state);
                VECGEOM_ASSERT(state == EInside::kSurface);
              }
            }
          // Preserve the normal-distance band on the finite side and the cap rim.
          const V side   = .5 * (lo + hi) * radial;
          const V normal = (inner ? -1. : 1.) * (radial + V(0., 0., mirrored ? 11410. : -11410.)).Unit();
          for (Precision offset : {-.75, -.25, 0., .25, .75}) {
            Inside_t state;
            K::Inside(cone, side + offset * kTolerance * normal, state);
            VECGEOM_ASSERT(state == EInside::kSurface);
            const V rim = (inner ? lo : hi) * radial + V(0., 0., endSign * dz);
            K::Inside(cone, rim + (inner ? -1. : 1.) * offset * kTolerance * radial, state);
            VECGEOM_ASSERT(state == EInside::kSurface);
          }
        }
}

// A tolerated cap start can reach a radial boundary before its positive cap candidate.
void TestCapRadialExitMinimum()
{
  using K   = ConeImplementation<ConeTypes::UniversalCone>;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (bool inner : {false, true})
      for (Precision sign : {-1., 1.}) {
        const Precision dz = .5 * (740. - 177.884243059605211) * scale;
        const ConeStruct<Precision> cone(inner ? 100. * scale : 0., 239. * scale, inner ? 100. * scale : 0.,
                                         239. * scale, dz, 0., kTwoPi);
        for (Precision z : {std::nextafter(dz, Precision(0.)), dz - .25 * kTolerance, dz - .75 * kTolerance})
          for (Precision vz : {6.123233995736766e-17, 1.e-12, 1.e-9, 1.e-3, 1.}) {
            const Vec point(236. * scale, 0., sign * z), direction = Vec(-1., 0., sign * vz).Unit();
            const Precision radialExit = (inner ? 136. : 475.) * scale / -direction.x();
            const Precision capExit    = (dz - z) / std::abs(direction.z());
            Vec normal;
            SurfaceHitView<Precision> hit{&normal}, flag;
            Precision distance, withNormal, withFlag;
            K::DistanceToOut(cone, point, direction, kInfLength, distance);
            VECGEOM_ASSERT(distance >= 0. && distance <= radialExit + kTolerance);
            // A cap-coordinate ULP is amplified along a grazing ray; check its z displacement.
            VECGEOM_ASSERT(std::abs((distance - Min(radialExit, capExit)) * direction.z()) < kTolerance);
            K::DistanceToOut(cone, point, direction, kInfLength, withNormal, &hit);
            K::DistanceToOut(cone, point, direction, kInfLength, withFlag, &flag);
            VECGEOM_ASSERT(std::abs(distance - withNormal) < kTolerance && std::abs(distance - withFlag) < kTolerance &&
                           hit.fLeftBehind == flag.fLeftBehind);
            VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < 1.e-12 && normal.Dot(direction) > 0.);
            Inside_t state;
            const Vec landing = point + distance * direction;
            K::Inside(cone, landing, state);
            VECGEOM_ASSERT(state == EInside::kSurface);
            if (radialExit < capExit) {
              const Precision travel = 1.e-5 * scale;
              Precision entry;
              K::DistanceToIn(cone, landing + travel * direction, -direction, kInfLength, entry);
              VECGEOM_ASSERT(std::abs(entry - travel) < kTolerance);
            }
          }
      }
  // An origin outside a side can enter before reaching a nearby outward cap.
  for (Precision scale : {.01, 1., 100.})
    for (Precision sign : {-1., 1.})
      for (bool inner : {false, true}) {
        const ConeStruct<Precision> cone(100. * scale, 239. * scale, 100. * scale, 239. * scale, 10. * scale, 0.,
                                         kTwoPi);
        const Precision travel = 1.e-4 * scale;
        const Vec point(inner ? 100. * scale - travel : 239. * scale + travel, 0.,
                        sign * (10. * scale - .75 * kTolerance));
        const Vec direction = Vec(inner ? 1. : -1., 0., sign * 1.e-12).Unit();
        Precision distance;
        K::DistanceToIn(cone, point, direction, kInfLength, distance);
        VECGEOM_ASSERT(std::abs(distance - travel) < kTolerance);
      }
  for (Precision sign : {-1., 1.}) {
    const ConeStruct<Precision> cone(0., 239., 0., 239., 10., 0., kPi / 2.);
    const Vec point(100., -1.e-5, sign * (10. - .75 * kTolerance));
    const Vec direction = Vec(0., 1., sign * 1.e-12).Unit();
    Precision distance;
    K::DistanceToIn(cone, point, direction, kInfLength, distance);
    VECGEOM_ASSERT(std::abs(distance - 1.e-5) < kTolerance);
  }
  // The short-cap rejection must keep a real side entry reached first.
  for (Precision sign : {-1., 1.})
    for (bool phiSide : {false, true}) {
      const ConeStruct<Precision> cone(0., 239., 0., 239., 10., 0., phiSide ? kPi / 2. : kTwoPi);
      for (Precision vz : {.2, .5}) {
        const Vec direction = Vec(phiSide ? 0. : -1., phiSide ? 1. : 0., sign * vz).Unit();
        // Keep the entering phi root inside the existing inner cap limit.
        const Precision depth = vz == .2 ? .9 : .25;
        const Vec point(phiSide ? 100. : 239. + 1.5 * kTolerance, phiSide ? -1.5 * kTolerance : 0.,
                        sign * (10. - depth * kTolerance));
        Precision distance;
        K::DistanceToIn(cone, point, direction, kInfLength, distance);
        if (vz == .5) {
          VECGEOM_ASSERT(distance == kInfLength);
        } else {
          VECGEOM_ASSERT(std::abs(distance - 1.5 * kTolerance * std::sqrt(1. + vz * vz)) < kTolerance);
          Inside_t state;
          K::Inside(cone, point + distance * direction, state);
          VECGEOM_ASSERT(state == EInside::kSurface);
        }
      }
    }
  // A tolerance-sized cap shortcut must not step beyond an incident phi band.
  for (Precision sign : {-1., 1.}) {
    const ConeStruct<Precision> cone(0., 239., 0., 239., 10., 0., kPi / 2.);
    const Vec point(100., -.75 * kTolerance, sign * (10. - .25 * kTolerance));
    const Vec direction(0., -std::sqrt(.75), sign * .5);
    Precision distance;
    K::DistanceToOut(cone, point, direction, kInfLength, distance);
    VECGEOM_ASSERT(distance == 0.);
    Inside_t state;
    K::Inside(cone, point + distance * direction, state);
    VECGEOM_ASSERT(state == EInside::kSurface);
  }
}

// Cap-band rays must stop at the first inner-wall crossing, not the far outer wall.
void TestCapBandInnerCrossing()
{
  using K   = ConeImplementation<ConeTypes::UniversalCone>;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (Precision sign : {-1., 1.})
      for (Precision span : {kTwoPi, 1.9 * kPi}) {
        const ConeStruct<Precision> cone(100. * scale, 239. * scale, 100. * scale, 239. * scale, 10. * scale, 0., span);
        for (Precision offset : {-.75, -.25, 0., .25, .75})
          for (Precision vz : {0., 6.123233995736766e-17, 1.e-16, 1.e-12, 1.e-3}) {
            const Vec point(186. * scale, 0., sign * (10. * scale - offset * kTolerance));
            const Vec direction      = Vec(-1., 0., -sign * vz).Unit();
            const Precision expected = 86. * scale / -direction.x();
            Precision distance, withNormal;
            Vec normal;
            SurfaceHitView<Precision> hit{&normal};
            K::DistanceToOut(cone, point, direction, kInfLength, distance);
            K::DistanceToOut(cone, point, direction, kInfLength, withNormal, &hit);
            VECGEOM_ASSERT(std::abs(distance - expected) < 8. * kTolerance);
            VECGEOM_ASSERT(std::abs(distance - withNormal) < kTolerance);
            VECGEOM_ASSERT(normal.x() < -.999 && normal.Dot(direction) > 0. && !hit.fLeftBehind);
            Inside_t state;
            K::Inside(cone, point + distance * direction, state);
            VECGEOM_ASSERT(state == EInside::kSurface);
            for (Precision fraction : {.25, .5, .75}) {
              K::Inside(cone, point + fraction * distance * direction, state);
              VECGEOM_ASSERT(state != EInside::kOutside);
            }
            K::Inside(cone, point + (distance + scale) * direction, state);
            VECGEOM_ASSERT(state == EInside::kOutside);
          }
      }
}

// A cap-band start outside rmax must enter at the side, not at the grazing cap crossing.
void TestCapBandSideEntry()
{
  using K   = ConeImplementation<ConeTypes::UniversalCone>;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.})
    for (Precision sign : {-1., 1.})
      for (Precision span : {kTwoPi, 1.9 * kPi}) {
        const ConeStruct<Precision> cone(0., 234. * scale, 0., 234. * scale, 25. * scale, 0., span);
        for (Precision offset : {.25, .5, .95})
          for (Precision vz : {1.e-12, 5.e-12, 1.e-10, 1.e-9}) {
            const Vec point(234.5 * scale, 0., sign * (25. * scale + offset * kTolerance));
            const Vec direction      = Vec(-1., 0., -sign * vz).Unit();
            const Precision expected = .5 * scale / -direction.x();
            Precision distance;
            K::DistanceToIn(cone, point, direction, kInfLength, distance);
            const Precision cap     = (Abs(point.z()) - cone.fDz) / Abs(direction.z());
            const Precision farSide = (point.x() + cone.fRmax2) / -direction.x();
            // No material exists if the whole radial chord precedes the finite slab.
            if (cap >= farSide) {
              VECGEOM_ASSERT(distance == kInfLength);
              continue;
            }
            VECGEOM_ASSERT(std::abs(distance - expected) < 8. * kTolerance);
            Inside_t state;
            K::Inside(cone, point + distance * direction, state);
            VECGEOM_ASSERT(state == EInside::kSurface);
          }
      }
}

void TestBandExitContinuation()
{
  using K   = ConeImplementation<ConeTypes::UniversalCone>;
  using Vec = Vector3D<Precision>;
  // A rounded inner tangent that misses the bore enters before a later phi crossing.
  for (Precision span : {kTwoPi, kTwoPi - 1.e-4}) {
    const ConeStruct<Precision> cone(1., 6., 4., 9., 12., .2, span);
    const Vec point(.80844246920372187, .78912104703081587, -10.962155113951656);
    const Vec direction(.70412059296277818, -.69897642022131135, .12508458953982537);
    Precision entry, exit;
    K::DistanceToIn(cone, point, direction, kInfLength, entry);
    K::DistanceToOut(cone, point, direction, kInfLength, exit);
    VECGEOM_ASSERT(entry == 0. && exit > .1 && exit < kInfLength);
    Inside_t state;
    K::Inside(cone, point + .1 * direction, state);
    VECGEOM_ASSERT(state == EInside::kInside);
  }
  // Leaving the phi face at the inner rim must not gain a zero entry.
  {
    const ConeStruct<Precision> cone(1., 6., 4., 9., 12., .2, kTwoPi - 1.e-4);
    const Precision cosine = Cos(.2), sine = Sin(.2);
    const Vec point((2.5 + .75 * kTolerance) * cosine, (2.5 + .75 * kTolerance) * sine, 0.);
    const Vec direction = Vec(sine - 1.e-12 * cosine, -cosine - 1.e-12 * sine, 0.).Unit();
    Precision entry, exit;
    K::DistanceToIn(cone, point, direction, kInfLength, entry);
    K::DistanceToOut(cone, point, direction, kInfLength, exit);
    VECGEOM_ASSERT(exit == 0. && entry > kTolerance && entry < kInfLength);
    const ConeStruct<Precision> full(1., 6., 4., 9., 12., 0., kTwoPi);
    const evolution::Wedge wedge(kTwoPi - 1.e-4, .2);
    K::DistanceToIn(full, point, direction, kInfLength, entry, &wedge);
    VECGEOM_ASSERT(entry > kTolerance && entry < kInfLength);
  }
  for (Precision span : {kTwoPi, .05}) {
    const ConeStruct<Precision> cone(2., 5., 3., 7., 5., 0., span);
    for (Precision offset : {.25, .75, .99}) {
      // The line misses the bore despite its inward radial velocity.
      const Vec point(2.5 + offset * kTolerance, 0., 0.), direction = Vec(-1.e-9, 1., 0.).Unit();
      Precision distance, withNormal, entry;
      Vec normal;
      SurfaceHitView<Precision> hit{&normal};
      K::DistanceToOut(cone, point, direction, kInfLength, distance);
      K::DistanceToOut(cone, point, direction, kInfLength, withNormal, &hit);
      K::DistanceToIn(cone, point, direction, kInfLength, entry);
      VECGEOM_ASSERT(distance >= 0. && distance < kInfLength && distance == withNormal);
      VECGEOM_ASSERT(distance > kTolerance);
      Inside_t state;
      K::Inside(cone, point + .01 * direction, state);
      VECGEOM_ASSERT(state == EInside::kInside);
      K::Inside(cone, point + distance * direction, state);
      VECGEOM_ASSERT(state == EInside::kSurface && normal.Dot(direction) > 0.);

      // An inward ray in the outer band still has material ahead.
      const Vec outerPoint(6. - offset * kTolerance, 0., 0.);
      const Vec outerDirection = Vec(-1.e-12, 1., 0.).Unit();
      K::DistanceToOut(cone, outerPoint, outerDirection, kInfLength, distance);
      VECGEOM_ASSERT(distance > 1.e-6 && distance < .001);
      K::Inside(cone, outerPoint + distance * outerDirection, state);
      VECGEOM_ASSERT(state == EInside::kSurface);
    }
    Precision distance;
    K::DistanceToOut(cone, Vec(2.5, 0., 0.), Vec(-1.e-3, 1., 0.).Unit(), kInfLength, distance);
    VECGEOM_ASSERT(distance == 0.);
  }
  // A rounded tangent may have a tiny chord, but must recover with finite progress.
  const ConeStruct<Precision> hollow(2., 5., 3., 7., 5., 0., kTwoPi);
  const Vec tangentPoint(2.8235925482293074, .06873902463395376, 3.2442913381159215);
  const Vec tangentDirection(.078630120227879893, -.80311609834819531, .5906114092759478);
  Precision tangentExit, tangentEntry;
  K::DistanceToOut(hollow, tangentPoint, tangentDirection, kInfLength, tangentExit);
  K::DistanceToIn(hollow, tangentPoint, tangentDirection, kInfLength, tangentEntry);
  if (tangentExit <= kTolerance) {
    VECGEOM_ASSERT(tangentEntry > kTolerance && tangentEntry < kInfLength);
    for (Precision fraction : {.25, .5, .75, 1.}) {
      Inside_t state;
      K::Inside(hollow, tangentPoint + fraction * tangentEntry * tangentDirection, state);
      VECGEOM_ASSERT(state == EInside::kSurface);
    }
  }
  // A rounded normal must not turn this immediate entry into a 16 mm landing in material.
  const ConeStruct<Precision> apexCone(0., 5., 45., 50., 12.5, 0., kTwoPi);
  const Vec entryPoint(-2.7643834731733112, -15.713155324656656, -3.6364063692836659);
  const Vec entryDirection(0., .87726855838159157, -.47999987132819527);
  Precision entry;
  K::DistanceToIn(apexCone, entryPoint, entryDirection, kInfLength, entry);
  VECGEOM_ASSERT(entry == 0.);
  // A rejected negative entry root must not replace the nearby outer exit with a distant cap.
  const ConeStruct<Precision> cone(0., 145.632294429708, 0., 68565.2785145889, 2501256.4, 0., kTwoPi);
  const Vec point(64890.682149610024, 21324.510942117962, 2482205.9578887816);
  const Vec direction(-.014395144160175512, -1.9114747933743406e-17, -.99989638454422258);
  Precision distance;
  K::DistanceToOut(cone, point, direction, kInfLength, distance);
  VECGEOM_ASSERT(distance >= 0. && distance < 10.);
  Inside_t state;
  K::Inside(cone, point + distance * direction, state);
  VECGEOM_ASSERT(state == EInside::kSurface);
  // Resolve the material side of this large-radius band before roundoff changes its classification.
  const Vec materialPoint(-19414.281716383244, -63945.633012072125, 2374222.2895763381);
  const Vec materialDirection(-2.9048477742556828e-13, -.014292055622758032, .99989786335709119);
  K::DistanceToOut(cone, materialPoint, materialDirection, kInfLength, distance);
  K::DistanceToIn(cone, materialPoint, materialDirection, kInfLength, entry);
  VECGEOM_ASSERT(distance > kTolerance || entry <= kTolerance);

  // A wall thinner than the band has no material here: the exit stands and no zero entry may pair with it.
  const Vec ringPoint(78.737742496040639, -1453.0883029966369, 178.64999999879635);
  const Vec ringDirection(0., .96303610547401142, .26937234370560226);
  const ConeStruct<Precision> ring(1238., 1455.22, 1455.22, 1455.22, 178.65, 0., kTwoPi);
  K::DistanceToOut(ring, ringPoint, ringDirection, kInfLength, distance);
  K::DistanceToIn(ring, ringPoint, ringDirection, kInfLength, entry);
  VECGEOM_ASSERT(distance == 0. && entry > kTolerance);

  const ConeStruct<Precision> tip(0., 5., 0., 0., 5., 0., kTwoPi);
  const Vec sentinel(17., 19., 23.);
  Vec normal = sentinel;
  SurfaceHitView<Precision> hit{&normal};
  K::DistanceToOut(tip, Vec(0., 0., 5.), Vec(1., 0., 0.), kInfLength, distance, &hit);
  if (distance < kInfLength) {
    VECGEOM_ASSERT(Abs(normal.Mag2() - 1.) < 1.e-12 && normal.z() > 0. && hit.fLeftBehind);
  } else {
    VECGEOM_ASSERT(normal == sentinel && !hit.fLeftBehind);
  }
}

int main(int argc, char *argv[])
{
  {
    // Finite rim correction belongs to standalone cones as well as composite sections.
    using K = ConeImplementation<ConeTypes::UniversalCone>;
    using V = Vector3D<Precision>;
    const ConeStruct<Precision> steep(0., 50., 0., 20., .0005, 0., kTwoPi);
    const V point = V(-9.1968942932699864, -49.115892522787675, 40.000001016471856) - V(0., 0., 40.0005);
    const V direction(6.135001731969583e-14, -.99999999946293583, -3.2773895733873494e-5);
    Precision distance;
    K::DistanceToOut(steep, point, direction, kInfLength, distance);
    VECGEOM_ASSERT(Abs(distance - .031000922882466191) < kTolerance);
    Inside_t state;
    K::Inside(steep, point + distance * direction, state);
    VECGEOM_ASSERT(state == EInside::kSurface);
    const ConeStruct<Precision> bore(57., 57.2, 51.5, 51.7, .2, 0., kTwoPi);
    const V horizontalPoint = V(37.563674562402895, 35.501719548511367, 93.100000000249992) - V(0., 0., 92.9);
    const V horizontal(0., -1., 0.);
    K::DistanceToOut(bore, horizontalPoint, horizontal, kInfLength, distance);
    K::Inside(bore, horizontalPoint + distance * horizontal, state);
    VECGEOM_ASSERT(state == EInside::kSurface);
  }
  TestFiniteConeExtent();
  TestCapRadialExitMinimum();
  TestCapBandInnerCrossing();
  TestBandExitContinuation();
  TestCapBandSideEntry();
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDACC__)
  if (__builtin_cpu_supports("fma")) {
    TestPhiPlaneProjectionConsistency();
    TestFmaBandStarts();
  } else
    std::cout << "FMA phi-plane regression skipped: CPU has no FMA\n";
#else
  TestPhiPlaneProjectionConsistency();
  TestFmaBandStarts();
#endif
  TestCapBandEntry();
  TestCons<vecgeom::SimpleCone>();
  std::cout << "VecGeom Cone passed\n";
  return 0;
}
