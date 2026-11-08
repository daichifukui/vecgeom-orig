//
// File:    TestTube.cpp
// Purpose: unit test for tube

//.. ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/CutTube.h"
#include "VecGeom/volumes/Tube.h"
#include "ApproxEqual.h"
#include "VecGeom/base/Global.h"

#include <cmath>

using namespace vecgeom;

bool testvecgeom = true;

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDACC__)
__attribute__((target("fma"), noinline))
#endif
void CheckTubePhiTangent(TubeStruct<Precision> const &tube, Vector3D<Precision> const &point,
                         Vector3D<Precision> const &tangent)
{
  const auto normal = tube.fPhiWedge.GetNormal1();
  for (Precision sign : {-1., 1.}) {
    Precision distance;
    bool valid;
    TubeUtilities::PhiPlaneTrajectoryIntersection<Precision, TubeStruct<Precision>, TubeTypes::UniversalTube, false,
                                                  false>(tube.fAlongPhi1x, tube.fAlongPhi1y, normal.x(), normal.y(),
                                                         tube, point, sign * tangent, distance, valid);
    VECGEOM_ASSERT(!valid);
  }
}

const char *OutputInside(vecgeom::Inside_t side)
{
  using vecgeom::EnumInside;
  const char *insideChar;
  insideChar = (side == EnumInside::kInside ? "inside" : (side == EnumInside::kOutside ? "outside" : "surface"));
  return insideChar;
}

template <class Tube_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestTubs()
{
  std::cout.precision(16);
  vecgeom::EnumInside side;
  Vec_t pzero(0, 0, 0);
  Vec_t ptS(0, 0, 0);

  Precision kCarTolerance = vecgeom::kTolerance;
  Vec_t pbigx(100, 0, 0), pbigy(0, 100, 0), pbigz(0, 0, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);

  Vec_t ponxside(50, 0, 0);
  Vec_t ponyside(0, 50, 0);
  Vec_t ponzside(0, 0, 50);
  Vec_t ponlowcircle(50, 0, -50);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1);
  Vec_t vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1);
  Vec_t vxy(1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxy(-1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxmy(-1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmy(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);

  Precision Dist, vol, volCheck;
  Tube_t t1("Solid Tube #1", 0, 50, 50, 0, 2 * kPi);
  Tube_t t1a("Solid Tube #1", 0, 50, 50, 0, 0.5 * kPi);
  Tube_t t2("Hole Tube #2", 45, 50, 50, 0, 2 * kPi);
  Tube_t t2a("Hole Tube #2a", 5, 50, 50, 0, 2 * kPi);
  Tube_t t2b("Hole Tube #2b", 15, 50, 50, 0, 2 * kPi);
  Tube_t t2c("Hole Tube #2c", 25, 50, 50, 0, 2 * kPi);
  Tube_t t2d("Hole Tube #2d", 35, 50, 50, 0, 2 * kPi);
  Tube_t t3("Solid Sector #3", 0, 50, 50, 0.5 * kPi, 0.5 * kPi);
  Tube_t t4("Hole Sector #4", 45, 50, 50, 0.5 * kPi, 0.5 * kPi);
  Tube_t t5("Hole Sector #5", 50, 100, 50, 0.0, 1.5 * kPi);
  Tube_t t6("Solid Sector #3", 0, 50, 50, 0.5 * kPi, 1.5 * kPi);
  Tube_t tube6("tube6", 750, 760, 350, 0.31415926535897931, 5.6548667764616276);
  Tube_t tube7("tube7", 2200, 3200, 2500, -0.68977164349384879, 3.831364227270472);
  Tube_t tube8("tube8", 2550, 2580, 2000, 0, 2 * kPi);
  Tube_t tube9("tube9", 1150, 1180, 2000, 0, 2 * kPi);
  Tube_t tube10("tube10", 400, 405, 400, 0, 2 * kPi);
  Tube_t *clad = new Tube_t("clad", 90., 110., 105, 0., kPi); // external
  Tube_t *core = new Tube_t("core", 95., 105., 100, 0., kPi); // internal

  std::cout.precision(20);

  // Check name
  // VECGEOM_ASSERT(t1.GetName()=="Solid Tube #1");

  // Check cubic volume
  vol      = t1.Capacity();
  volCheck = 50 * 2 * kPi * 50 * 50;
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  Tube_t tubeBigDPhi("VECGEOM-574 big dphi", 0, 50, 50, 1., 360.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tubeBigDPhi.GetUnplacedVolume()->sphi(), 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tubeBigDPhi.GetUnplacedVolume()->dphi(), kTwoPi));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tubeBigDPhi.Capacity(), volCheck));

  Tube_t tubeNegativeDPhi("VECGEOM-574 negative dphi", 0, 50, 50, 1., -1.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tubeNegativeDPhi.GetUnplacedVolume()->sphi(), 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tubeNegativeDPhi.GetUnplacedVolume()->dphi(), kTwoPi));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tubeNegativeDPhi.Capacity(), volCheck));

  {
    // add a test for a previously fixed bug -- point near phi-surface of a wedged tube
    using vecgeom::cxx::kDegToRad;

    Tube_t jira174Tube("jira174Tube", 57.555599999999998, 205.55599999999998, 348, -5.5747247 * kDegToRad,
                       5.5747247 * kDegToRad);
    Vec_t pos174(92.4733, 5.32907e-15, 19.943);
    Vec_t dir174(0.303163, -0.492481, 0.815815);

    dir174 /= dir174.Mag();
    Precision din = jira174Tube.DistanceToIn(pos174, dir174);
    VECGEOM_ASSERT(ApproxEqual<Precision>(din, 0));
    Precision distanceOut = jira174Tube.DistanceToOut(pos174, dir174); //, norm174, conv174);
    VECGEOM_ASSERT(ApproxEqual<Precision>(distanceOut, 19.499));

    Vec_t dir206 = -dir174;
    pos174.y()   = -pos174.y();
    din          = jira174Tube.DistanceToIn(pos174, dir206);
    // std::cout<<"L"<<__LINE__<<": Dist=jira174tube: pos="<<pos174<<", dir="<< dir206 <<", DistToIn="<< din
    // <<std::endl;
    VECGEOM_ASSERT(ApproxEqual<Precision>(din, kInfLength));
    distanceOut = jira174Tube.DistanceToOut(pos174, dir206); //, norm174, conv174);
    // std::cout<<"L"<<__LINE__<<": Dist=jira174tube: pos="<<pos174<<", dir="<< dir206 <<", DistToOut="<< distanceOut
    // <<std::endl;
    VECGEOM_ASSERT(ApproxEqual<Precision>(distanceOut, 0));
  }

  // Check Surface area
  vol      = t2.SurfaceArea();
  volCheck = 2. * kPi * (45 + 50) * (50 - 45 + 2 * 50);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  Tube_t myClad("myClad", 90.0, 110.0, 105.0, 0.0, kPi); // TEST MINE

  {
    // adding a test case found in VECGEOM-206: point on the Rmax surface, and going away - distanceToOut must be <=
    // zero
    Vec_t pos221(44.991, 21.816, 4.677);
    Vec_t dir221(0.16636, 0.64765, -0.74356);
    Dist = t1.DistanceToOut(pos221, dir221.Unit());
    VECGEOM_ASSERT(Dist < 0);
  }

  {
    // adding a test case found in VECGEOM-222: point on the outside, and going away - distanceToOut must be <= zero
    Vec_t pos222(60, -60, 10);
    Vec_t dir222(-1, 1, 0.001);
    Dist = t5.DistanceToIn(pos222, dir222.Unit());
    // std::cout<<" T5.DistToIn( "<< pos222 <<", "<< dir222 <<") = "<< Dist <<"\n";
    VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 134.8528474556));
  }

  // Check Inside
  VECGEOM_ASSERT(t1.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(t1.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t1.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t1.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t1.Inside(ponzside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t1a.Inside(pzero) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t1a.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t1a.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t1a.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t1a.Inside(ponzside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2.Inside(pzero) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2.Inside(ponzside) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2a.Inside(pzero) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2a.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2a.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2a.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2a.Inside(ponzside) == vecgeom::EInside::kOutside);

  // Check Surface Normal
  Vec_t normal;
  bool valid;
  Vec_t norm;
  Precision p2 = 1. / std::sqrt(2.), p3 = 1. / std::sqrt(3.);
  valid = t1.Normal(ponxside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, vx));

  valid = t4.Normal(Vec_t(0., 50., 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, p2, 0.)) && valid);
  valid = t4.Normal(Vec_t(0., 45., 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, -p2, 0.)));
  valid = t4.Normal(Vec_t(0., 45., 50.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p3, -p3, p3)));
  valid = t4.Normal(Vec_t(0., 45., -50.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p3, -p3, -p3)));
  valid = t4.Normal(Vec_t(-50., 0., -50.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-p3, -p3, -p3)));
  valid = t4.Normal(Vec_t(-50., 0., 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-p2, -p2, 0.)));
  valid = t6.Normal(Vec_t(0., 0., 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, p2, 0.)));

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

  Dist = t1.DistanceToOut(ponlowcircle + Vec_t(3.e-10, 0, 0), vmx + Vec_t(0, 0, -1.e-13));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100));

  Dist = t1.DistanceToOut(ponlowcircle, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100));

  // A tolerated outward cap start exits at zero with its supporting normal.
  // A rejected outside start does not have an exit normal.
  vecgeom::SurfaceHitView<Precision> hitInfo;
  Vec_t surfaceBandPoint(0., 0., 50. + 0.25 * kCarTolerance);
  VECGEOM_ASSERT(t1.Inside(surfaceBandPoint) == vecgeom::EInside::kSurface);
  normal          = Vec_t(2., 3., 4.);
  hitInfo.fNormal = &normal;
  Dist            = t1.DistanceToOut(surfaceBandPoint, vz, kInfLength, &hitInfo);
  VECGEOM_ASSERT(Dist == 0.);
  VECGEOM_ASSERT(hitInfo.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(normal, vz));

  Vec_t outsideBandPoint(0., 0., 50. + 1.5 * kCarTolerance);
  VECGEOM_ASSERT(t1.Inside(outsideBandPoint) == vecgeom::EInside::kOutside);
  normal          = Vec_t(2., 3., 4.);
  hitInfo.fNormal = &normal;
  Dist            = t1.DistanceToOut(outsideBandPoint, vz, kInfLength, &hitInfo);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, -1.));
  VECGEOM_ASSERT(!hitInfo.fLeftBehind);
  VECGEOM_ASSERT(normal == Vec_t(2., 3., 4.));

  // Shallow outward rays must not amplify a tolerated cap excess by 1 / dir.z().
  for (Precision sign : {-1., 1.}) {
    const Vec_t point(0., 0., sign * (50. + 0.25 * kCarTolerance));
    const Vec_t direction(1., 0., sign * 1.e-8);
    normal = Vec_t(2., 3., 4.);
    VECGEOM_ASSERT(t1.Inside(point) == vecgeom::EInside::kSurface);
    VECGEOM_ASSERT(t1.DistanceToOut(point, direction) == 0.);
    VECGEOM_ASSERT(t1.DistanceToOut(point, direction, kInfLength, &hitInfo) == 0.);
    VECGEOM_ASSERT(hitInfo.fLeftBehind && ApproxEqual(normal, Vec_t(0., 0., sign)));
  }

  Tube_t shallowTube("near-axial tube rays", 0., 10., 20., 0., kTwoPi);
  const Vec_t shallowInside(10. - 2. * kCarTolerance, 0., 0.);
  const Vec_t shallowOutside(10. + 32. * kCarTolerance, 0., 0.);
  VECGEOM_ASSERT(shallowTube.Inside(shallowInside) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(shallowTube.Inside(shallowOutside) == vecgeom::EInside::kOutside);
  for (Precision sign : {-1., 1.}) {
    const Vec_t exiting(1.e-8, 0., sign);
    const Vec_t entering(-1.e-8, 0., sign);
    const Precision expectedExit  = (10. - shallowInside.x()) / exiting.x();
    const Precision expectedEntry = (10. - shallowOutside.x()) / entering.x();
    VECGEOM_ASSERT(Abs(shallowTube.DistanceToOut(shallowInside, exiting) - expectedExit) < 1.e-6);
    VECGEOM_ASSERT(Abs(shallowTube.DistanceToIn(shallowOutside, entering) - expectedEntry) < 1.e-6);
    VECGEOM_ASSERT(shallowTube.DistanceToIn(shallowOutside, exiting) == kInfLength);
    VECGEOM_ASSERT(ApproxEqual(shallowTube.DistanceToOut(shallowInside, Vec_t(0., 0., sign)), 20.));
  }

  // An inward-tilted ray from the outer surface band can still miss the cylinder entirely.
  const Vec_t noChordPoint(10. + 0.25 * kCarTolerance, 0., 0.);
  const Vec_t noChordDirection(-1.e-8, 1., 0.);
  VECGEOM_ASSERT(shallowTube.Inside(noChordPoint) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(shallowTube.DistanceToIn(noChordPoint, noChordDirection) == kInfLength);
  VECGEOM_ASSERT(shallowTube.DistanceToOut(noChordPoint, noChordDirection) == 0.);
  VECGEOM_ASSERT(shallowTube.DistanceToOut(noChordPoint, noChordDirection, kInfLength, &hitInfo) == 0.);
  VECGEOM_ASSERT(hitInfo.fLeftBehind && ApproxEqual(normal, vx));
  VECGEOM_ASSERT(ApproxEqual(shallowTube.DistanceToOut(noChordPoint, vmx), 20. + 0.25 * kCarTolerance));

  // A transformed boundary point has a squared-radius excess of only two ulps.
  // Its shallow inward chord must survive, including when the tube is a Boolean cutter.
  Tube_t roundoffTube("transformed cutter boundary", 0., 3., 10., 0., kTwoPi);
  const Vec_t roundoffPoint(-2.8671768097572188, -0.88277808173426076, 9.1031005085626475);
  const Vec_t roundoffDirection(0.16581682079986371, -0.53855679825108416, 0.82611219395271418);
  VECGEOM_ASSERT(roundoffTube.Inside(roundoffPoint) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(roundoffTube.DistanceToIn(roundoffPoint, roundoffDirection) == 0.);
  const Precision roundoffExit = roundoffTube.DistanceToOut(roundoffPoint, roundoffDirection);
  VECGEOM_ASSERT(roundoffExit > kCarTolerance && roundoffExit < 1.e-6);

  // CMS D110 F12: a half-tube phi crossing at the axis precedes the opposite radial wall.
  Tube_t halfTube("CMS D110 axis crossing", 0., 725., 415., -kPi / 2., kPi);
  const Vec_t axisPoint(211.05034313338285, -693.60129228569167, 358.75421171830322);
  const Vec_t axisDirection(-0.29110392156408976, 0.95669143763807585, 0.);
  for (Precision shift : {-1.e-7, 0., 1.e-7}) {
    // Move perturbed starts inward so they remain valid DistanceToOut inputs.
    const Vec_t point = shift == 0. ? axisPoint : axisPoint + 1.e-5 * axisDirection + Vec_t(shift, 0., 0.);
    VECGEOM_ASSERT(halfTube.Inside(point) == vecgeom::EInside::kInside);
    const Precision expected = -point.x() / axisDirection.x();
    VECGEOM_ASSERT(Abs(halfTube.DistanceToOut(point, axisDirection) - expected) < 1.e-6);
    VECGEOM_ASSERT(Abs(halfTube.DistanceToOut(point, axisDirection, kInfLength, &hitInfo) - expected) < 1.e-6);
    VECGEOM_ASSERT(hitInfo.fLeftBehind && ApproxEqual(normal, vmx));
  }

  // The same axis cancellation can reject both phi exits of a narrow sector.
  Tube_t narrowTube("ALICE radial axis crossing", 0., 72.300000190734863, 19.900000095367432, 0., kPi / 4.);
  const Vec_t narrowPoint(71.648998533466084, 9.6804458628947074, -3.2473197607127311);
  const Vec_t narrowDirection(-0.99099582816266263, -0.13389275023016958, 0.);
  const Precision narrowExit = -narrowPoint.y() / narrowDirection.y();
  VECGEOM_ASSERT(narrowTube.Inside(narrowPoint) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(Abs(narrowTube.DistanceToOut(narrowPoint, narrowDirection) - narrowExit) < 1.e-6);
  VECGEOM_ASSERT(Abs(narrowTube.DistanceToOut(narrowPoint, narrowDirection, kInfLength, &hitInfo) - narrowExit) <
                 1.e-6);
  VECGEOM_ASSERT(hitInfo.fLeftBehind && normal.Dot(narrowDirection) > 0.);

  // Points in the cap surface band must retain a usable inward exit distance.
  for (Precision sign : {-1., 1.}) {
    const Vec_t capSurfacePoint(0., 0., sign * (50. + 0.75 * kCarTolerance));
    const Vec_t inward(0., 0., -sign);
    VECGEOM_ASSERT(t1.Inside(capSurfacePoint) == vecgeom::EInside::kSurface);
    const Precision expected = 100. + 0.75 * kCarTolerance;
    VECGEOM_ASSERT(ApproxEqual<Precision>(t1.DistanceToOut(capSurfacePoint, inward), expected));
  }

  Tube_t patchPanel("CMS2026 patch panel", 1125., 1195., 10.5, 12.2 * kDegToRad, 155.6 * kDegToRad);
  const Vec_t patchPoint(-955.3579980481757, 611.9304525641849, 10.50000000092723);
  const Vec_t patchDirection(0.1028534169643036, 0.5232364458214542, -0.8459579164372775);
  VECGEOM_ASSERT(patchPanel.Inside(patchPoint) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(ApproxEqual<Precision>(patchPanel.DistanceToOut(patchPoint, patchDirection), 24.823929882195564));

  Dist = t2.DistanceToOut(pzero, vxy);
  //  std::cout<<"Dist=t2.DistanceToOut(pzero,vxy) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(ponxside, vmx);
  //  std::cout<<"Dist=t2.DistanceToOut(ponxside,vmx) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(ponxside, vmxmy);
  //  std::cout<<"Dist=t2.DistanceToOut(ponxside,vmxmy) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(ponxside, vz);
  //  std::cout<<"Dist=t2.DistanceToOut(ponxside,vz) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(pbigx, vx);
  //   std::cout<<"Dist=t2.DistanceToOut(pbigx,vx) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(pbigx, vxy);
  //   std::cout<<"Dist=t2.DistanceToOut(pbigx,vxy) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(pbigx, vz);
  //   std::cout<<"Dist=t2.DistanceToOut(pbigx,vz) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(Vec_t(45.5, 0, 0), vx);
  //  std::cout<<"Dist=t2.DistanceToOut((45.5,0,0),vx) = "<<Dist<<std::endl;

  Dist = t2.DistanceToOut(Vec_t(49.5, 0, 0), vx);
  //  std::cout<<"Dist=t2.DistanceToOut((49.5,0,0),vx) = "<<Dist<<std::endl;

  Dist = t3.DistanceToOut(Vec_t(0, 10, 0), vx);
  // std::cout<<"Dist=t3.DistanceToOut((0,10,0),vx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));

  Dist = t3.DistanceToOut(Vec_t(0.5, 10, 0), vx); // checking an outside point
  VECGEOM_ASSERT(t3.Inside(Vec_t(0.5, 10, 0)) == vecgeom::EInside::kOutside);
  // std::cout<<"Dist=t3.DistanceToOut((0.5,10,0),vx) = "<<Dist<<std::endl;
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 48.489795)); // distance  can't be positive, buggy test case
  VECGEOM_ASSERT(Dist < 0.);

  Dist = t3.DistanceToOut(Vec_t(-0.5, 9, 0), vx);
  // std::cout<<"Dist=t3.DistanceToOut((-0.5,9,0),vx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.5));

  Dist = t3.DistanceToOut(Vec_t(-5, 9.5, 0), vx);
  // std::cout<<"Dist=t3.DistanceToOut((-5,9.5,0),vx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 5));

  Dist = t3.DistanceToOut(Vec_t(-5, 9.5, 0), vmy);
  // std::cout<<"Dist=t3.DistanceToOut((-5,9.5,0),vmy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 9.5));

  Dist = t3.DistanceToOut(Vec_t(-5, 9, 0), vxmy);
  // std::cout<<"Dist=t3.DistanceToOut((-5,9,0),vxmy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 7.0710678));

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

  Dist = t1a.DistanceToIn(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));

  Dist = t2.DistanceToIn(Vec_t(45.5, 0, 0), vx);
  //  std::cout<<"Dist=t2.DistanceToIn((45.5,0,0),vx) = "<<Dist<<std::endl;

  Dist = t2.DistanceToIn(Vec_t(45.5, 0, 0), vmx);
  //  std::cout<<"Dist=t2.DistanceToIn((45.5,0,0),vmx) = "<<Dist<<std::endl;

  Dist = t2.DistanceToIn(Vec_t(49.5, 0, 0), vmx);
  //  std::cout<<"Dist=t2.DistanceToIn((49.5,0,0),vmx) = "<<Dist<<std::endl;

  Dist = t2.DistanceToIn(Vec_t(49.5, 0, 0), vx);
  //   std::cout<<"Dist=t2.DistanceToIn((49.5,0,0),vx) = "<<Dist<<std::endl;

  Dist = t3.DistanceToIn(Vec_t(49.5, 0, 0), vmx);
  //  std::cout<<"Dist=t2.DistanceToIn((49.5,0,0),vmx) = "<<Dist<<std::endl;

  Dist = t3.DistanceToIn(Vec_t(49.5, 5, 0), vmx);
  //  std::cout<<"Dist=t2.DistanceToIn((49.5,5,0),vmx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 49.5));

  Dist = t3.DistanceToIn(Vec_t(49.5, -0.5, 0), vmx);
  //  std::cout<<"Dist=t2.DistanceToIn((49.5,-0.5,0),vmx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = t5.DistanceToIn(Vec_t(30.0, -20.0, 0), vxy);
  // std::cout<<"Dist=t5.DistanceToIn((30.0,-20.0,0),vxy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 28.284271));

  // This ray is passing through an edge, may or may not hit depending on rounding
  Dist = t5.DistanceToIn(Vec_t(30.0, -70.0, 0), vxy);
  // std::cout<<"Dist=t5.DistanceToIn((30.0,-70.0,0),vxy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength) || ApproxEqual<Precision>(Dist, 70. * std::sqrt(2.)));

  Dist = t5.DistanceToIn(Vec_t(30.0, -20.0, 0), vmxmy);
  //  std::cout<<"Dist=t5.DistanceToIn((30.0,-20.0,0),vmxmy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 42.426407));

  // This ray is passing through an edge, may or may not hit depending on rounding
  Dist = t5.DistanceToIn(Vec_t(30.0, -70.0, 0), vmxmy);
  // std::cout<<"Dist=t5.DistanceToIn((30.0,-70.0,0),vmxmy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength) || ApproxEqual<Precision>(Dist, 30. * std::sqrt(2.)));

  Dist = t5.DistanceToIn(Vec_t(50.0, -20.0, 0), vy);
  // std::cout<<"Dist=t5.DistanceToIn((50.0,-20.0,0),vy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20));

  // This ray is passing through an edge, may or may not hit depending on rounding
  Dist = t5.DistanceToIn(Vec_t(100.0, -20.0, 0), vy);
  // std::cout<<"Dist=t5.DistanceToIn((100.0,-20.0,0),vy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength) || ApproxEqual<Precision>(Dist, 20.));

  Dist = t5.DistanceToIn(Vec_t(30.0, -50.0, 0), vmx);
  //  std::cout<<"Dist=t5.DistanceToIn((30.0,-50.0,0),vmx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30));

  // This ray is passing through an edge, may or may not hit depending on rounding
  Dist = t5.DistanceToIn(Vec_t(30.0, -100.0, 0), vmx);
  //  std::cout<<"Dist=t5.DistanceToIn((30.0,-100.0,0),vmx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength) || ApproxEqual<Precision>(Dist, 30.));

  // ********************************

  // Tubs from Problem reports

  // Make a tub

  Tube_t *arc = new Tube_t("outer", 1000, 1100, 10, -kPi / 12., kPi / 6.);

  // First issue:
  //   A point on the start phi surface just beyond the
  //   start angle but still well within tolerance
  //   is found to be "outside" by Tube_t::Inside
  //
  //   pt1 = exactly on phi surface (within precision)
  //   pt2 = t1 but slightly higher, and still on tolerant surface
  //   pt3 = t1 but slightly lower, and still on tolerant surface
  //

  Vec_t pt1(1050 * std::cos(-kPi / 12.), 1050 * std::sin(-kPi / 12.), 0);

  Vec_t pt2 = pt1 + Vec_t(0, 0.001 * kCarTolerance, 0);
  Vec_t pt3 = pt1 - Vec_t(0, 0.001 * kCarTolerance, 0);

  vecgeom::EnumInside a1 = arc->Inside(pt1);
  vecgeom::EnumInside a2 = arc->Inside(pt2);
  vecgeom::EnumInside a3 = arc->Inside(pt3);

  // std::cout << "Point pt1 is " << OutputInside(a1) << std::endl;
  VECGEOM_ASSERT(a1 == vecgeom::EInside::kSurface);
  // std::cout << "Point pt2 is " << OutputInside(a2) << std::endl;
  VECGEOM_ASSERT(a2 == vecgeom::EInside::kSurface);
  // std::cout << "Point pt3 is " << OutputInside(a3) << std::endl;
  VECGEOM_ASSERT(a3 == vecgeom::EInside::kSurface);

  VECGEOM_ASSERT(t1.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(t1.Inside(pbigx) == vecgeom::EInside::kOutside);

  vecgeom::EnumInside in = t5.Inside(Vec_t(60, -0.001 * kCarTolerance, 0));
  VECGEOM_ASSERT(in == vecgeom::EInside::kSurface);
  //    std::cout<<"t5.Inside(Vec_t(60,-0.001*kCarTolerance,0)) = "
  //     <<OutputInside(in)<<std::endl;
  in = tube10.Inside(Vec_t(-114.8213313833317, 382.7843220719649, -32.20788536438663));
  VECGEOM_ASSERT(in == vecgeom::EInside::kOutside);
  // std::cout<<"tube10.Inside(Vec_t(-114.821...)) = "<<OutputInside(in)<<std::endl;

  // bug #76
  Dist = tube6.DistanceToOut(Vec_t(-388.20504321896431, -641.71398957741451, 332.85995254027955),
                             Vec_t(-0.47312863350457468, -0.782046391443315, 0.40565100491504164));
  // std::cout<<"Dist=tube6.DistanceToOut(p,v) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10.940583));

  // bug #91
  Dist = tube7.DistanceToOut(Vec_t(-2460, 1030, -2500),
                             Vec_t(-0.086580540180167642, 0.070084247882560638, 0.9937766390194761));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 4950.348576972614));

  Dist = tube8.DistanceToOut(Vec_t(6.71645645882942, 2579.415860329989, -1.519530725281157),
                             Vec_t(-0.6305220496340839, -0.07780451841562354, 0.7722618738739774));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 1022.64931421));

  Dist = tube9.DistanceToOut(Vec_t(2.267347771505638, 1170.164934028592, 4.820317321984064),
                             Vec_t(-0.1443054266272111, -0.01508874701037938, 0.9894181489944458));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 2016.51817758));

  Dist = t1a.DistanceToOut(Vec_t(0., 0., 50.), vx);
  // std::cout<<"Dist=t1a.DistanceToOut((0,0,50),vx) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));

  Dist = t1a.DistanceToOut(Vec_t(0., 5., 50.), vmy);
  // std::cout<<"Mismatch: L"<<__LINE__<<": Dist=t1a.DistanceToOut((0,5,50),vmy) = "<<Dist<<std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 5));

  // std::cout<<std::endl ;

  // Bug 810

  Vec_t pTmp(0., 0., 0.);

  Dist = clad->DistanceToIn(pTmp, vy);
  pTmp += Dist * vy;
  // std::cout<<"Dist="<< Dist <<" --> pTmp = "<< pTmp << std::endl;
  side = core->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kOutside);
  // std::cout<<"core->Inside(pTmp) = "<<OutputInside(side)<<std::endl;
  side = clad->Inside(pTmp);
  // std::cout<<"clad->Inside(pTmp) = "<< OutputInside(side) <<std::endl;
  VECGEOM_ASSERT(side == vecgeom::EInside::kSurface);

  Dist = core->DistanceToIn(pTmp, vy);
  pTmp += Dist * vy;
  // std::cout<<"Dist="<< Dist <<" --> pTmp = "<< pTmp <<"\n";
  side = core->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kSurface);
  // std::cout<<"core->Inside(pTmp) = "<<OutputInside(side)<<std::endl;
  side = clad->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kInside);
  // std::cout<<"clad->Inside(pTmp) = "<<OutputInside(side)<<std::endl;
  Dist = core->DistanceToOut(pTmp, vy);
  pTmp += Dist * vy;
  // std::cout<<"pTmpX = "<<pTmp.x<<";  pTmpY = "<<pTmp.y<<";  pTmpZ = "<<pTmp.z<<std::endl;
  side = core->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kSurface);
  // std::cout<<"core->Inside(pTmp) = "<<OutputInside(side)<<std::endl;
  side = clad->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kInside);
  // std::cout<<"clad->Inside(pTmp) = "<<OutputInside(side)<<std::endl;

  Dist = clad->DistanceToOut(pTmp, vy);
  pTmp += Dist * vy;
  // std::cout<<"pTmpX = "<<pTmp.x<<";  pTmpY = "<<pTmp.y<<";  pTmpZ = "<<pTmp.z<<std::endl;
  side = core->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kOutside);
  // std::cout<<"core->Inside(pTmp) = "<<OutputInside(side)<<std::endl;
  side = clad->Inside(pTmp);
  VECGEOM_ASSERT(side == vecgeom::EInside::kSurface);
  // std::cout<<"clad->Inside(pTmp) = "<<OutputInside(side)<<std::endl;

  Vec_t pSN1 = Vec_t(33.315052227388207, 37.284142675357259, 33.366096020078537);
  Tube_t t4SN("Hole Sector #4", 45, 50, 50, kPi / 4., kPi / 8.);

  in = t4SN.Inside(pSN1);
  VECGEOM_ASSERT(in == vecgeom::EInside::kSurface);
  valid = t4SN.Normal(pSN1, normal);

  // Check Extent and cached BBox
  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  t1.Extent(minExtent, maxExtent);
  t1.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  // std::cout<<" min="<<minExtent<<" max="<<maxExtent<<std::endl;
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-50, -50, -50)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(50, 50, 50)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));
  t2.Extent(minExtent, maxExtent);
  t2.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  // std::cout<<" min="<<minExtent<<" max="<<maxExtent<<std::endl;
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-50, -50, -50)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(50, 50, 50)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  /* ********************************
  ************************************ */

  // point on boundary of BeamTube1 in CMS
  // track exiting and DO has to be 0
  Tube_t BT1("Solid Tube #1", 0.0, 2.25, 72.475, 0.0, 2.0 * kPi);
  //    Dist = BT1.DistanceToOut(Vec_t (1.90682136437479,
  //                                    1.1943752694877201,
  //                                    -41.601888140951587),
  //                             (Vec_t (0.060059263937965943,
  //                                    0.037619307655839145,
  //                                    0.97241220828092478)).Normalized()
  //
  //                                    ,
  //
  //                                    ,
  //
  //    );
  //   VECGEOM_VALIDATE( ApproxEqual<Precision>(Dist,0.), << " DO not larger than 0 ");

  Tube_t testTube("testTube", 0., 5., 5., 0., 2 * kPi);
  Vec_t pOutZ(2., 0., 6.);
  normal.Set(0., 0., 0.);
  valid = testTube.Normal(pOutZ, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., 1.)));
  // std::cout<<"Normal for Point Outside +Z : "<< normal << std::endl;
  normal.Set(0., 0., 0.);
  Vec_t pOutX(6., 0., 0.);
  valid = testTube.Normal(pOutX, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(1., 0., 0.)));
  // std::cout<<"Normal for Point Outside +X : "<< normal << std::endl;

  Tube_t testTube2("testTube", 3., 5., 5., 0., 2 * kPi);
  normal.Set(0., 0., 0.);
  valid = testTube2.Normal(pOutZ, normal);
  // std::cout<<"Normal for Point Outside +Z : "<< normal << std::endl;
  Vec_t pOutXUp(6., 0., 4.);
  normal.Set(0., 0., 0.);
  valid = testTube2.Normal(pOutXUp, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(1., 0., 0.)));
  // std::cout<<"Normal for Point Outside +XUp : "<< normal << std::endl;
  Vec_t pOutXin(2., 0., 4.);
  normal.Set(0., 0., 0.);
  valid = testTube2.Normal(pOutXin, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1., 0., 0.)));
  // std::cout<<"Normal for Point Outside +OutXin : "<< normal << std::endl;
  normal.Set(0., 0., 0.);
  Vec_t pOutXOutZ(6., 0., 6.);
  valid = testTube2.Normal(pOutXOutZ, normal);
  // std::cout<<"Normal for Point Outside pOutXOutZ : "<< normal << std::endl;
  Vec_t pOutXOutYOutZ(6., 6., 6.);
  normal.Set(0., 0., 0.);
  valid = testTube2.Normal(pOutXOutYOutZ, normal);
  // std::cout<<"Normal for Point Outside pOutXOutYOutZ : "<< normal << std::endl;

  Vec_t pOutXOutYInZ(2., 2., 4.);
  normal.Set(0., 0., 0.);
  valid = testTube2.Normal(pOutXOutYInZ, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1 / std::sqrt(2.), -1. / std::sqrt(2.), 0.)));
  // std::cout<<"Normal for Point Outside pOutXOutYInZ : "<< normal << std::endl;

  // Added Normal tests pointed by Evgueni Tcherniaev in jira-issue-443
  normal.Set(0., 0., 0.);
  Tube_t tubeN("SolidTube", 0., 200., 200., 0., vecgeom::kTwoPi);
  Vec_t ptN1(199.99999999, 0, 190);
  valid = tubeN.Normal(ptN1, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(1., 0., 0.)));

  normal.Set(0., 0., 0.);
  Vec_t ptN2(100, 0, 199.99999999);
  valid = tubeN.Normal(ptN2, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., 1.)));

  //.. Added Some more Normal test for the points on the circular edges of tube
  //   These corresponds to the test cases pointed by Evgueni Tcherniaev in JIRA issue VECGEOM-439
  Precision rmin = 100., rmax = 200., dz = 200.;
  Tube_t hollowTube("testHolloTube", rmin, rmax, dz, 0, 2 * kPi);
  Precision rad = 0.;
  for (int j = 0; j < 2; j++) {
    if (j == 0) // inspecting point on inner radius
      rad = rmin;
    else // inspecting point on outer radius
      rad = rmax;

    // For Top Z
    for (int i = 0; i <= 360; i++) {

      Vec_t pt(rad * std::cos(i * vecgeom::kDegToRad), rad * std::sin(i * vecgeom::kDegToRad), dz);
      Vec_t normal(0., 0., 0.);
      hollowTube.Normal(pt, normal);
      VECGEOM_ASSERT(normal.z() != 0. && normal.z() > 0.);
    }
    // For Bottom Z
    for (int i = 0; i <= 360; i++) {

      Vec_t pt(rad * std::cos(i * vecgeom::kDegToRad), rad * std::sin(i * vecgeom::kDegToRad), -dz);
      Vec_t normal(0., 0., 0.);
      hollowTube.Normal(pt, normal);
      VECGEOM_ASSERT(normal.z() != 0. && normal.z() < 0.);
    }
  }
  return true;
}

int main(int argc, char *argv[])
{
  // A departing phi band must not cycle through an unproductive cap entry.
  {
    SimpleTube tube("cap_phi_progress", .2, 2., 1., .2, 3.5);
    const Vector3D<Precision> point(1.1119702358555614, .2254075259948678, .99999999955137919);
    const Vector3D<Precision> direction(.98819809276870085, -.15318136129536777, -3.6901170170689758e-17);
    const Precision entry = tube.DistanceToIn(point, direction);
    const Precision exit  = tube.DistanceToOut(point, direction);
    const auto next       = point + exit * direction;
    VECGEOM_ASSERT(tube.Inside(point) == EInside::kSurface);
    VECGEOM_ASSERT(exit >= 0.);
    VECGEOM_ASSERT(entry != 0. || next.x() != point.x() || next.y() != point.y() || next.z() != point.z());
  }
  // Preserve the nominal phi-plane decision when the radius amplifies roundoff.
  {
    const TubeStruct<Precision> tube(2.e7, 2.e8, 1., .092959235745869853, 3.5);
    const Vector3D<Precision> point(99568240.077080488, 9282541.0288812127, .99999999974999998);
    const Vector3D<Precision> direction(.092825410288812124, -.99568240077080483, -1.e-17);
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, point, direction, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, point, direction, kInfLength, exit);
    const auto next = point + exit * direction;
    VECGEOM_ASSERT(entry != 0. || next.x() != point.x() || next.y() != point.y() || next.z() != point.z());
  }
  // A bore departure beyond the far cap cannot erase this positive cap entry.
  {
    const TubeStruct<Precision> tube(.2, 3., 1., 0., kTwoPi);
    const Vector3D<Precision> p(.2 + .25 * kTolerance, 0., 1. + .25 * kTolerance);
    const auto v = Vector3D<Precision>(-1.e-12, 0., -1.).Unit();
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, p, v, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, p, v, kInfLength, exit);
    VECGEOM_ASSERT(entry >= 0. && entry < kTolerance && exit > 1.);
  }
  // The departing bore owns a phi/cap seam at its accepted band edge.
  {
    const TubeStruct<Precision> tube(.2, 2., 1., 0., 3.5);
    const Vector3D<Precision> p(.2 + kTolerance, 0., 1. + .25 * kTolerance), v(-.8, .6, -5.e-10);
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, p, v, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, p, v, kInfLength, exit);
    VECGEOM_ASSERT(entry > kTolerance && exit == 0.);
  }
  // Behind the axis, an outgoing phi band still owns a shallow cap start.
  {
    const TubeStruct<Precision> tube(0., 3., 1., 0., kPi / 2.);
    const Vector3D<Precision> p(-.25 * kTolerance, 0., 1. - .25 * kTolerance);
    const auto v = Vector3D<Precision>(1., -1., -1.e-12).Unit();
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, p, v, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, p, v, kInfLength, exit);
    VECGEOM_ASSERT(entry > kTolerance && exit == 0.);
  }
  // A cylindrical root can round to zero at large radius; ownership must use that decision too.
  {
    const TubeStruct<Precision> tube(1.e7, 3.e7, 1., 0., kTwoPi);
    const Vector3D<Precision> point(29763441.039434332, 3759997.0069291275, 1.);
    const Vector3D<Precision> direction(.99211470131447788, .12533323356430426, -1.e-12);
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, point, direction, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, point, direction, kInfLength, exit);
    VECGEOM_ASSERT(entry != 0. || exit != 0.);
  }
  // Incoming phi motion cannot re-enter through an outgoing cap band.
  {
    const TubeStruct<Precision> tube(0., 3., 1., 0., kPi / 2.);
    const Vector3D<Precision> point(1., 0., 1. + .25 * kTolerance), direction(0., 1., 3.e-10);
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, point, direction, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, point, direction, kInfLength, exit);
    VECGEOM_ASSERT(entry > kTolerance && exit == 0.);
  }
  // An incoming cap/phi band must preserve the departing bore's finite gap.
  {
    const TubeStruct<Precision> tube(.2, 2., 1., 0., 3.5);
    const Vector3D<Precision> point(.2 - .25 * kTolerance, 0., 1. + .25 * kTolerance);
    const Vector3D<Precision> direction(-.8, .6, -5.e-10);
    Precision entry, exit;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(tube, point, direction, kInfLength, entry);
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(tube, point, direction, kInfLength, exit);
    VECGEOM_ASSERT(entry > kTolerance && entry < kInfLength && exit == 0.);
  }
  // A fused dot product must not invent a crossing along an ATLAS disk's phi face.
  volatile Precision startPhi = 357.13546875 * kDegToRad, span = 1.71460495517244 * kDegToRad;
  const TubeStruct<Precision> phiDisk(832.271, 859.029, .26, Precision(startPhi), Precision(span));
  const auto phiNormal = phiDisk.fPhiWedge.GetNormal1();
  const Vector3D<Precision> phiPoint(850. * phiDisk.fAlongPhi1x, 850. * phiDisk.fAlongPhi1y, 0.);
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && !defined(__CUDACC__)
  if (__builtin_cpu_supports("fma"))
#endif
    CheckTubePhiTangent(phiDisk, phiPoint, Vector3D<Precision>(-phiNormal.y(), phiNormal.x(), 0.));

  // A side entry within the cap band precedes the nominal cap and remains a real union boundary.
  SimpleTube capRim("cap_rim", 0., 70., 110., 0., kTwoPi);
  const Vector3D<Precision> capPoint(19.642578105416892, 67.590507680869571, 110.00000000025);
  const Vector3D<Precision> capDirection(0., -1., -5.e-10);
  const Precision sideEntry = capPoint.y() - Sqrt(70. * 70. - capPoint.x() * capPoint.x());
  const Precision capEntry  = capRim.DistanceToIn(capPoint, capDirection);
  VECGEOM_ASSERT(Abs(capEntry - sideEntry) < kTolerance);
  VECGEOM_ASSERT(capRim.Inside(capPoint + capEntry * capDirection) == EInside::kSurface);
  TubeStruct<Precision> capData(0., 70., 110., 0., kTwoPi);
  for (Precision offset : {.25, .75, .99}) {
    auto point = capPoint;
    point.z()  = 110. + offset * kTolerance;
    Precision entry;
    TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(capData, point, capDirection, kInfLength, entry);
    VECGEOM_ASSERT(Abs(entry - sideEntry) < kTolerance);
  }

  // A shallow incoming cap-band start enters before the far bore crossing, even in a thin disk.
  SimpleTube disk("shallow_cap_entry", 2., 20., .001, 0., kTwoPi);
  const Vector3D<Precision> diskPoint(19.91731868531086, .18295866481874648, .00099999974999999994);
  const Vector3D<Precision> diskDirection(-1., 0., -1.e-8);
  VECGEOM_ASSERT(disk.Inside(diskPoint) == EInside::kSurface);
  VECGEOM_ASSERT(disk.DistanceToIn(diskPoint, diskDirection) == 0.);
  VECGEOM_ASSERT(disk.Inside(diskPoint + diskDirection) == EInside::kInside);
  VECGEOM_ASSERT(disk.DistanceToOut(diskPoint, diskDirection) > 17.);
  TubeStruct<Precision> diskData(2., 20., .001, 0., kTwoPi);
  Precision diskEntry;
  TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(diskData, diskPoint, diskDirection, kInfLength, diskEntry);
  VECGEOM_ASSERT(diskEntry == 0.);
  // An arbitrarily shallow outgoing cap projection still leaves its band before the cylinder.
  SimpleTube shortCylinder("shallow_cap_exit", 0., 1.5, 15., 0., kTwoPi);
  const Vector3D<Precision> capExcess(-.59516081238000662, .17030565022667107, 15.000000000989999);
  VECGEOM_ASSERT(shortCylinder.Inside(capExcess) == EInside::kSurface);
  VECGEOM_ASSERT(shortCylinder.DistanceToOut(capExcess, Vector3D<Precision>(1., 0., 5.e-10)) == 0.);
  VECGEOM_ASSERT(shortCylinder.DistanceToIn(capExcess, Vector3D<Precision>(1., 0., 5.e-10)) >= kInfLength);
  TubeStruct<Precision> shortData(0., 1.5, 15., 0., kTwoPi);
  Precision capExit;
  TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(shortData, capExcess, Vector3D<Precision>(1., 0., 5.e-10),
                                                              kInfLength, capExit);
  VECGEOM_ASSERT(capExit == 0.);
  // Push-free cap landings leaving a phi face or the bore must not re-enter through the cap.
  TubeStruct<Precision> seamSector(.5, 4., 10., kPi / 9., 1.3 * kPi);
  const Vector3D<Precision> phiSeam(1.9012489316300847, .69199801904376879, 9.9999999999972076);
  Precision seamEntry;
  TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(seamSector, phiSeam, Vector3D<Precision>(0., -1., -1.e-12),
                                                             kInfLength, seamEntry);
  Precision seamExit;
  TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(
      seamSector, phiSeam, Vector3D<Precision>(0., -1., -1.e-12), kInfLength, seamExit);
  // A rounded positive root on a departing phi plane cannot admit zero entry.
  VECGEOM_ASSERT(seamEntry >= kInfLength);
  const Vector3D<Precision> boreSeam(1.2596955397664846, 1.5534372041033482, .00099999999999903768);
  TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(diskData, boreSeam, Vector3D<Precision>(-1., 0., -1.e-16),
                                                             kInfLength, seamEntry);
  VECGEOM_ASSERT(Abs(seamEntry - 2.5193910795329684) < kTolerance);

  // Tube entry decisions use the band of Inside: no entry going out, none through a phi face.
  SimpleTube entryBand("entry_band", 3., 5., 10., 0., kTwoPi);
  VECGEOM_ASSERT(entryBand.DistanceToIn(Vector3D<Precision>(5. - 0.75 * kTolerance, 0., 0.),
                                        Vector3D<Precision>(1., 0., 0.)) >= kInfLength);
  // A line that misses the bore stays in material.
  const Precision missTilt = 1.e-5;
  VECGEOM_ASSERT(entryBand.DistanceToIn(Vector3D<Precision>(3. + 0.25 * kTolerance, 0., 0.),
                                        Vector3D<Precision>(-missTilt, Sqrt(1. - missTilt * missTilt), 0.)) == 0.);
  SimpleTube phiCorner("bore_phi_corner", 900., 902.05, 219.5, 0., kPi / 2);
  for (Precision offset : {-0.99, -0.75, -0.25, 0.25, 0.75, 0.99}) {
    const Vector3D<Precision> corner(0., 900. + offset * kTolerance, 10.);
    VECGEOM_ASSERT(phiCorner.DistanceToOut(corner, Vector3D<Precision>(-1., 0., 0.)) <= kTolerance);
    VECGEOM_ASSERT(phiCorner.DistanceToIn(corner, Vector3D<Precision>(-1., 0., 0.)) >= kInfLength);
    VECGEOM_ASSERT(phiCorner.DistanceToIn(corner, Vector3D<Precision>(1., 0., 0.)) == 0.);
  }

  // The cut planes bound the band rule; a band start leaving the tube has no entry.
  SimpleCutTube cutBand("cut_band", 3., 5., 10., 0., kTwoPi, Vector3D<Precision>(0., 0., -1.),
                        Vector3D<Precision>(0., 0., 1.));
  const Vector3D<Precision> nearWall(3. + 0.5 * kTolerance, 0., 5.), alongWall(-1.e-12, 0., -1.);
  VECGEOM_ASSERT(ApproxEqual(cutBand.DistanceToOut(nearWall, alongWall), 15.));
  VECGEOM_ASSERT(cutBand.DistanceToIn(Vector3D<Precision>(5. - 0.75 * kTolerance, 0., 0.),
                                      Vector3D<Precision>(1., 0., 0.)) >= kInfLength);
  VECGEOM_ASSERT(ApproxEqual(
      cutBand.DistanceToIn(Vector3D<Precision>(3. + 0.75 * kTolerance, 0., 0.), Vector3D<Precision>(-1., 0., 0.)), 6.));

  // A near-tangent bore chord must cross the full band before it counts as an exit.
  SimpleTube bandTube("bore_band_continuation", 3., 5., 10., 0., kTwoPi);
  for (Precision offset : {-0.75 * kTolerance, 0., 0.75 * kTolerance}) {
    const Vector3D<Precision> point(3. + offset, 0., 0.);
    VECGEOM_ASSERT(bandTube.Inside(point) == kSurface);
    for (Precision tilt : {0., 1.e-9, 1.5e-5, 2.e-5, 4.e-5}) {
      const Vector3D<Precision> direction(-tilt, Sqrt(1. - tilt * tilt), 0.);
      const Precision minRadius2 = point.x() * point.x() * (1. - tilt * tilt);
      const Precision distance   = bandTube.DistanceToOut(point, direction);
      if (minRadius2 < 3. * (3. - 2. * kTolerance)) {
        VECGEOM_ASSERT(distance == 0.);
      } else {
        VECGEOM_ASSERT(distance > 3.9 && distance < 4.1);
        VECGEOM_ASSERT(bandTube.Inside(point + distance * direction) == kSurface);
        VECGEOM_ASSERT(bandTube.Inside(point + 0.5 * distance * direction) == kInside);
      }
    }
  }
  // A shallow bore chord is ignored even when starting in resolved material.
  const Vector3D<Precision> nearBore(3. + 2. * kTolerance, 0., 0.);
  const Vector3D<Precision> shallowBore(-4.e-5, Sqrt(1. - 16.e-10), 0.);
  VECGEOM_ASSERT(bandTube.Inside(nearBore) == kInside);
  VECGEOM_ASSERT(bandTube.DistanceToOut(nearBore, shallowBore) > 3.9);
  const Vector3D<Precision> axialBore(3. - 0.75 * kTolerance, 0., 0.);
  VECGEOM_ASSERT(bandTube.DistanceToOut(axialBore, Vector3D<Precision>(-1.e-16, 0., 1.)) == 10.);

  // Radial band starts still need radial checks for directions almost parallel to Z.
  SimpleTube solidTube("near_axial_band_exit", 0., 5., 10., 0., kTwoPi);
  const Vector3D<Precision> radialBand(5. + 0.99 * kTolerance, 0., 0.);
  VECGEOM_ASSERT(solidTube.Inside(radialBand) == kSurface);
  VECGEOM_ASSERT(solidTube.DistanceToOut(radialBand, Vector3D<Precision>(1.e-12, 0., -1.)) == 0.);
  VECGEOM_ASSERT(solidTube.DistanceToOut(radialBand, Vector3D<Precision>(0., 0., -1.)) == 10.);
  const Vector3D<Precision> inwardBand(5. - 0.25 * kTolerance, 0., 0.);
  VECGEOM_ASSERT(solidTube.DistanceToOut(inwardBand, Vector3D<Precision>(1.e-16, 0., 1.)) == 10.);

  // Boolean traversal pushes beyond the radial boundary while still in the
  // accepted exit band. An outward ray must stop here, not at the distant cap.
  SimpleTube surfaceTube("boolean_surface_exit", 0., 3., 6., 0., kTwoPi);
  const Vector3D<Precision> pushedPoint(-0.9226052597272556, -2.8546102253260965, 4.75991096700628);
  const Vector3D<Precision> outward(-0.99730354595056381, -0.011580761734424858, 0.072467393992624085);
  VECGEOM_ASSERT(surfaceTube.Inside(pushedPoint) == kSurface);
  VECGEOM_ASSERT(surfaceTube.DistanceToOut(pushedPoint, outward) == 0.);
  VECGEOM_ASSERT(surfaceTube.DistanceToOut(pushedPoint, -outward) > kTolerance);

  // The navigator's boundary push leaves an exiting start inside the bore,
  // still in the accepted band (ATLAS EMB fold). It must exit here, not cross the bore.
  SimpleTube foldTube("bore_surface_exit", 1.678315, 3.881685, 1500., 46.2025302213573 * kDegToRad,
                      88.7400471261374 * kDegToRad);
  const Vector3D<Precision> borePoint(-1.0128455336655999, 1.338239575522467, -992.68618438747103);
  const Vector3D<Precision> intoBore(-0.33875554443313532, -0.35591957215325798, 0.87095691011326848);
  VECGEOM_ASSERT(foldTube.Inside(borePoint) == kSurface);
  VECGEOM_ASSERT(foldTube.DistanceToOut(borePoint, intoBore) == 0.);
  VECGEOM_ASSERT(foldTube.DistanceToOut(borePoint, -intoBore) > kTolerance);

  // A shallow departure from a wide wedge stays in its phi band through the axis.
  for (Precision start : {0., .2, 1.7, 5.9}) {
    for (Precision span : {3.5, 4.5, 6.2}) {
      for (int face : {0, 1}) {
        const Precision phi = start + (face ? span : 0.);
        const Vector3D<Precision> along(Cos(phi), Sin(phi), 0.);
        const Vector3D<Precision> inward =
            face ? Vector3D<Precision>(along.y(), -along.x(), 0.) : Vector3D<Precision>(-along.y(), along.x(), 0.);
        Vector3D<Precision> point     = along + 5.e-11 * inward;
        point.z()                     = 1. - .25 * kTolerance;
        Vector3D<Precision> direction = -along - 1.e-10 * inward;
        direction.z()                 = -1.e-8;
        direction                     = direction.Unit();
        SimpleTube wide("phi_band_axis_continuation", 0., 3., 1., start, span);
        VECGEOM_ASSERT(wide.Inside(point) == kSurface);
        VECGEOM_ASSERT(wide.Inside(point + 1.1 * direction) == kInside);
        VECGEOM_ASSERT(wide.DistanceToIn(point, direction) == 0.);
        VECGEOM_ASSERT(Abs(wide.DistanceToOut(point, direction) - 4.) < kTolerance);
        TubeStruct<Precision> data(0., 3., 1., start, span);
        Precision entry, exit, hitExit;
        TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn(data, point, direction, kInfLength, entry);
        TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(data, point, direction, kInfLength, exit);
        SurfaceHitView<Precision> hit;
        TubeImplementation<TubeTypes::UniversalTube>::DistanceToOut(data, point, direction, kInfLength, hitExit, &hit);
        VECGEOM_ASSERT(entry == 0. && Abs(exit - 4.) < kTolerance && hitExit == exit);
      }
    }
  }
  // A unit direction in the wedge's spatial band can still leave the phi band along a long chord.
  SimpleTube axisDirectionTube("axis_direction_phi_exit", 0., 10., 1., 0., 3.5);
  const Vector3D<Precision> axisOrigin(0., 0., 0.), axisOutward(1., -8.e-10, 0.);
  VECGEOM_ASSERT(axisDirectionTube.Inside(axisOrigin) == kSurface);
  VECGEOM_ASSERT(axisDirectionTube.Inside(axisOrigin + 5. * axisOutward) == kOutside);
  VECGEOM_ASSERT(axisDirectionTube.SafetyToIn(axisOrigin + 5. * axisOutward) > 2. * kTolerance);
  VECGEOM_ASSERT(axisDirectionTube.DistanceToOut(axisOrigin, axisOutward) == 0.);
  SurfaceHitView<Precision> axisHit;
  VECGEOM_ASSERT(axisDirectionTube.DistanceToOut(axisOrigin, axisOutward, kInfLength, &axisHit) == 0.);
  VECGEOM_ASSERT(axisDirectionTube.DistanceToIn(axisOrigin, axisOutward) == kInfLength);
  VECGEOM_ASSERT(axisDirectionTube.DistanceToOut(axisOrigin, Vector3D<Precision>(1., 8.e-10, 0.)) == 10.);
  VECGEOM_ASSERT(axisDirectionTube.DistanceToOut(axisOrigin, Vector3D<Precision>(.6, -8.e-12, .8)) == 1.25);

  SimpleTube noBore("phi_entry_without_bore", 0., 3., 1., 0., 3.5);
  const Vector3D<Precision> nearAxis(.25, -2.5e-11, 0.), pastAxis(-1., -1.e-10, -1.e-8);
  // The later incoming phi intersection lies within kTolerance of the axis; rmin=0 has no bore.
  VECGEOM_ASSERT(Abs(noBore.DistanceToIn(nearAxis, pastAxis) - .25) < kTolerance);
  const Vector3D<Precision> axisBand(.9 * kTolerance, .05 * kTolerance, 0.);
  VECGEOM_ASSERT(noBore.DistanceToOut(axisBand, Vector3D<Precision>(-1., -.1, 0.).Unit()) > 2.9);
  VECGEOM_ASSERT(noBore.DistanceToOut(axisBand, Vector3D<Precision>(0., -1., 0.)) == 0.);
  const Vector3D<Precision> wideAxisPoint(-kTolerance, -.25 * kTolerance, 0.);
  const Vector3D<Precision> wideAxisDirection(.99518472667219693, -.098017140329560506, 0.);
  const Precision wideAxisExit = noBore.DistanceToOut(wideAxisPoint, wideAxisDirection);
  VECGEOM_ASSERT(wideAxisExit > 0. && wideAxisExit < 2. * kTolerance);
  VECGEOM_ASSERT(noBore.Inside(wideAxisPoint + wideAxisExit * wideAxisDirection) == kSurface);
  SimpleTube capBeforePhi("cap_before_phi_band_end", 0., 3., 1., 0., 1.);
  VECGEOM_ASSERT(capBeforePhi.DistanceToOut(Vector3D<Precision>(1., .25 * kTolerance, 0.),
                                            Vector3D<Precision>(0., -1.e-10, 1.)) == 1.);
  // Narrow and half-plane wedges leave through the axis band when the direction's phi is outside.
  SimpleTube narrowAxis("narrow_axis_exit", 0., 3., 1., 0., kPi / 4.);
  VECGEOM_ASSERT(Abs(narrowAxis.DistanceToOut(Vector3D<Precision>(.622, .25 * kTolerance, 0.),
                                              Vector3D<Precision>(-1., -1.e-9, 0.)) -
                     .622) < kTolerance);
  SimpleTube halfPlaneAxis("half_plane_axis_exit", 0., 3., 1., 0., kPi);
  VECGEOM_ASSERT(Abs(halfPlaneAxis.DistanceToOut(Vector3D<Precision>(-.699, .25 * kTolerance, 0.),
                                                 Vector3D<Precision>(1., -1.e-9, 0.)) -
                     .699) < kTolerance);
  SimpleTube shallowAxis("shallow_half_plane_axis_exit", 0., 175., 4., 0., kPi);
  const Vector3D<Precision> shallowAxisPoint(134., -.25 * kTolerance, 0.);
  VECGEOM_ASSERT(Abs(shallowAxis.DistanceToOut(shallowAxisPoint, Vector3D<Precision>(-1., -1.e-12, 0.)) - 134.) <
                 kTolerance);
  VECGEOM_ASSERT(Abs(shallowAxis.DistanceToOut(shallowAxisPoint, Vector3D<Precision>(-1., -1.e-14, 0.)) - 309.) <
                 kTolerance);

  TestTubs<vecgeom::SimpleTube>();
  std::cout << "VecGeom tube passed\n";

  return 0;
}
