//
//
// TestTorus

//.. ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "ApproxEqual.h"
#include "VecGeom/volumes/Torus2.h"

#include <cmath>
using vecgeom::kPi;
using vecgeom::Precision;

template <class Torus_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool testTorus()
{
  int i;
  Precision Rtor = 100;
  Precision Rmax = Rtor * 0.9;
  Precision Rmin = Rtor * 0.1;
  Precision x;
  Precision z;

  Precision Dist, dist, vol, volCheck;
  Vec_t normal;
  bool valid;

  Precision tolerance = 1e-9;

  Vec_t pzero(0, 0, 0);

  Vec_t pbigx(240, 0, 0), pbigy(0, 240, 0), pbigz(0, 0, 240);
  Vec_t pbigmx(-240, 0, 0), pbigmy(0, -240, 0), pbigmz(0, 0, -240);

  Vec_t ponrmax(190, 0, 0);
  Vec_t ponrmin(0, 110, 0);
  Vec_t ponrtor(0, 100, 0);
  Vec_t ponphi1(100 / std::sqrt(2.), 100 / std::sqrt(2.), 0);
  Vec_t ponphi2(-100 / std::sqrt(2.), 100 / std::sqrt(2.), 0);
  Vec_t ponphi12(190 / std::sqrt(2.), 190 / std::sqrt(2.), 0);
  Vec_t ponphi22(-120 / std::sqrt(2.), 120 / std::sqrt(2.), 0);
  Vec_t ponphi23(-120 / std::sqrt(2.) + 0.5, 120 / std::sqrt(2.), 0);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1);
  Vec_t vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1);
  Vec_t vxy(1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxy(-1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxmy(-1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmy(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);

  Vec_t pstart((Rtor + Rmax) / std::sqrt(2.0), (Rtor + Rmax) / std::sqrt(2.0), 0);
  Vec_t vdirect(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);

  Vec_t pother(90, 0, 0);
  vdirect = vdirect.Unit();
  Vec_t p1;
  Vec_t v1(1, 0, 0);
  v1 = v1.Unit();

  std::cout << "Starting Torus unit test..." << std::endl;
  // Check torus roots

  Torus_t t1("Solid Torus #1", 0, Rmax, Rtor, 0, vecgeom::kTwoPi);
  Torus_t t2("Hole cut Torus #2", Rmin, Rmax, Rtor, 0, kPi / 2.); // kPi/4., kPi/2.);
  Torus_t tn2("tn2", Rmin, Rmax, Rtor, vecgeom::kPi / 2., vecgeom::kPi / 2.);
  Torus_t tn3("tn3", Rmin, Rmax, Rtor, vecgeom::kPi / 2., 3 * vecgeom::kPi / 2.);
  Torus_t t3("Hole cut Torus #3", 4 * Rmin, Rmax, Rtor, vecgeom::kPi / 2. - vecgeom::kPi / 24, vecgeom::kPi / 12);
  Torus_t t4("Solid Torus #4", 0, Rtor - 2.e3 * tolerance, Rtor, 0, vecgeom::kTwoPi);
  Torus_t t5("Solid cut Torus #5", 0, Rtor - 2.e3 * tolerance, Rtor, vecgeom::kPi / 4, vecgeom::kPi / 2);
  Torus_t *aTub = new Torus_t("Ring1", 0, 100, 1000, 0, vecgeom::kTwoPi);
  Torus_t t6("t6", 100, 150, 200, 0, vecgeom::kPi / 3);
  Torus_t *clad = new Torus_t("clad", 0., 10., 100., 0., vecgeom::kPi); // external
  Torus_t *core = new Torus_t("core", 0., 5, 100, 0., vecgeom::kPi);    // internal
  Torus_t hollowTangent("Hollow tangent Torus", 5., 10., 30., 0., vecgeom::kTwoPi);
  Torus_t hollowSectorTangent("Hollow sector tangent Torus", 5., 10., 30., 0.25 * vecgeom::kPi, 0.75 * vecgeom::kPi);

  Torus_t *cmsEECool3 = new Torus_t("cmsEECool3", 0, 6, 1640, 0.09599, 1.4312);
  Vec_t temp1         = Vec_t(-0.646752, -0.762700, -0.000012);
  temp1               = temp1 / (temp1.Mag());

  // std::cout << "DoutValue=" << cmsEECool3->DistanceToOut(Vec_t(1230.993171, 1078.075896, -2.947036), temp1)
  //          << std::endl; //: inf / inf / inf / 1.57856
  // std::cout<<"In="<<cmsEECool3->Inside(Vec_t(1230.993171, 1078.075896, -2.947036))<<"
  // Rtor="<<std::sqrt(1230.99*1230.99+1078.07*1078.07)<<std::endl;
  VECGEOM_ASSERT(cmsEECool3->Inside(Vec_t(1230.993171, 1078.075896, -2.947036)) == vecgeom::EInside::kInside);

  Torus_t hgtdCoolingFluid("HGTD coolant torus regression", 0., 1.5, 840., 0., vecgeom::kTwoPi);
  Vec_t hgtdPoint(-206.033436179085726, 814.772780111559882, 1.44022770625633711);
  Vec_t hgtdDirection(0.784141950420071621, -0.620581325680648943, 0.000468836703701973085);
  hgtdDirection = hgtdDirection.Unit();
  VECGEOM_ASSERT(hgtdCoolingFluid.Inside(hgtdPoint) == vecgeom::EInside::kInside);
  Dist = hgtdCoolingFluid.SafetyToOut(hgtdPoint);
  VECGEOM_ASSERT(Dist > 0. && Dist < 1.e-6);
  Dist = hgtdCoolingFluid.DistanceToOut(hgtdPoint, hgtdDirection);
  VECGEOM_ASSERT(Dist > 1. && Dist < 1.1);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 1.0542877299938214));

  Vec_t p1t6(60.73813233071262, -27.28494547459707, 37.47827539879173);

  Vec_t vt6(0.3059312222729116, 0.8329513862588347, -0.461083588265824);

  Vec_t p2t6(70.75950555416668, -3.552713678800501e-15, 22.37458414788935);

  // Check cubic volume

  vol      = t1.Capacity();
  volCheck = vecgeom::kTwoPi * vecgeom::kPi * Rtor * (Rmax * Rmax);
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  Torus_t torusBigDPhi("VECGEOM-574 big dphi", 0, Rmax, Rtor, 1., 360.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(torusBigDPhi.GetUnplacedVolume()->sphi(), 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(torusBigDPhi.GetUnplacedVolume()->dphi(), vecgeom::kTwoPi));
  VECGEOM_ASSERT(ApproxEqual<Precision>(torusBigDPhi.Capacity(), volCheck));

  Torus_t torusNegativeDPhi("VECGEOM-574 negative dphi", 0, Rmax, Rtor, 1., -1.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(torusNegativeDPhi.GetUnplacedVolume()->sphi(), 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(torusNegativeDPhi.GetUnplacedVolume()->dphi(), vecgeom::kTwoPi));
  VECGEOM_ASSERT(ApproxEqual<Precision>(torusNegativeDPhi.Capacity(), volCheck));

  vol      = t2.Capacity();
  volCheck = vecgeom::kPi / 2. * vecgeom::kPi * Rtor * (Rmax * Rmax - Rmin * Rmin);

  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  // Check Inside
  // std::cout<<t1.Inside(pzero)<<std::endl;
  VECGEOM_ASSERT(t1.Inside(pzero) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t1.Inside(pbigx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t1.Inside(ponrmax) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2.Inside(ponrmin) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2.Inside(pbigx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2.Inside(pbigy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2.Inside(ponphi1) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2.Inside(ponphi2) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(t2.Inside(Vec_t(20, 0, 0)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(t2.Inside(Vec_t(0, 20, 0)) == vecgeom::EInside::kSurface);

  vecgeom::EnumInside side;
  side = t6.Inside(p1t6);
  // std::cout << "t6.Inside(p1t6) = " << side << std::endl;
  side = t6.Inside(p2t6);
  // std::cout << "t6.Inside(p2t6) = " << side << std::endl;
  VECGEOM_ASSERT(t6.Inside(p2t6) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(side == vecgeom::EInside::kSurface);
  // Check Surface Normal

  Precision p2 = 1. / std::sqrt(2.); // ,p3=1./std::sqrt(3.);

  valid = t1.Normal(ponrmax, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, vx) && valid);
  valid = t1.Normal(Vec_t(0., 190., 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, vy));
  valid = tn2.Normal(Vec_t(0., Rtor + Rmax, 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, p2, 0.)));
  valid = tn2.Normal(Vec_t(0., Rtor + Rmin, 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, -p2, 0.)));
  valid = tn2.Normal(Vec_t(0., Rtor - Rmin, 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, p2, 0.)));
  valid = tn2.Normal(Vec_t(0., Rtor - Rmax, 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, -p2, 0.)));
  valid = tn3.Normal(Vec_t(Rtor, 0., Rmax), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., p2, p2)));
  valid = tn3.Normal(Vec_t(0., Rtor, Rmax), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(p2, 0., p2)));

  valid = t2.Normal(ponrmin, normal);
  // std::cout<<" normal="<<normal<<std::endl;
  VECGEOM_ASSERT(ApproxEqual(normal, vmxmy));
  valid = t2.Normal(Vec_t(20., 0., 0.), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, vmy));
  valid = t2.Normal(Vec_t(0, 20, 0), normal);
  VECGEOM_ASSERT(ApproxEqual(normal, vmx));

  // SafetyToOut(P)
  Dist = t1.SafetyToOut(ponrmin);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 80));
  Dist = t1.SafetyToOut(ponrmax);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));
  // later: why it was introduced, while they are outside (see above)
  Dist = t2.SafetyToOut(Vec_t(20, 0, 0));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));
  Dist = t2.SafetyToOut(Vec_t(0, 20, 0));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));

  // Radial tolerance-band points are navigation boundaries and must have zero safety.
  const Precision radialToleranceOffset = .75 * vecgeom::kTolerance;
  const Vec_t outerToleranceOutside(40. + radialToleranceOffset, 0., 0.);
  const Vec_t outerToleranceInside(40. - radialToleranceOffset, 0., 0.);
  const Vec_t innerToleranceInside(35. + radialToleranceOffset, 0., 0.);
  const Vec_t innerToleranceOutside(35. - radialToleranceOffset, 0., 0.);
  VECGEOM_ASSERT(hollowTangent.Inside(outerToleranceOutside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(hollowTangent.SafetyToIn(outerToleranceOutside) == 0.);
  VECGEOM_ASSERT(hollowTangent.Inside(outerToleranceInside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(hollowTangent.DistanceToOut(outerToleranceInside, vx) == 0.);
  VECGEOM_ASSERT(hollowTangent.SafetyToOut(outerToleranceInside) == 0.);
  VECGEOM_ASSERT(hollowTangent.Inside(innerToleranceInside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(hollowTangent.DistanceToOut(innerToleranceInside, vmx) == 0.);
  VECGEOM_ASSERT(hollowTangent.SafetyToOut(innerToleranceInside) == 0.);
  VECGEOM_ASSERT(hollowTangent.Inside(innerToleranceOutside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(hollowTangent.DistanceToIn(innerToleranceOutside, vx) == 0.);
  VECGEOM_ASSERT(hollowTangent.SafetyToIn(innerToleranceOutside) == 0.);

  // A small tube still uses a physical band, away from its diffuse endpoints.
  const Precision endpointRmin = 1.e-3;
  const Precision endpointRmax = 2. * endpointRmin;
  const Precision endpointRtor = 4. * endpointRmin;
  Torus_t endpointTorus("Tolerance endpoint torus", endpointRmin, endpointRmax, endpointRtor, 0., vecgeom::kTwoPi);
  const Precision innerUpperRadius = endpointRmin + .75 * vecgeom::kTolerance;
  const Vec_t innerUpperEndpoint(endpointRtor, 0., innerUpperRadius);
  VECGEOM_ASSERT(endpointTorus.Inside(innerUpperEndpoint) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(endpointTorus.SafetyToOut(innerUpperEndpoint) == 0.);

  // DistanceToOut(P,V)
  Dist = t1.DistanceToOut(ponrmax, vx);
  // std::cout << "t1.DistanceToOut(p,vx...) = " << Dist << " norm=" << normal << std::endl;
  valid = t1.Normal(ponrmax + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vx));

  Vec_t ptest = Vec_t(130, 0, 0);
  Dist        = t1.DistanceToOut(ptest, vx);
  // Dist=t1.DistanceToOut(Vec_t(130,0.00001,0.00001),Vec_t(1,0.001,0.001).Unit(),normal,convex);
  // std::cout << "t1.DistanceToOut(ponphi1,vz,...) = " << Dist << " n=" << normal << std::endl;
  valid = t1.Normal(ptest + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 60) && ApproxEqual(normal, vx));

  Dist  = t1.DistanceToOut(ponrmin, vy);
  valid = t1.Normal(ponrmin + Dist * vy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 80) && ApproxEqual(normal, vy));
  Dist  = t1.DistanceToOut(ponrmin, vmy);
  valid = t1.Normal(ponrmin + Dist * vmy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 100));

  // std::cout << "(vz + Vec_t(0.00001, 0.000001, 0): " << (vz + Vec_t(0.00001, 0.000001, 0)) << '\n';
  // std::cout << "Vec_t(0.00001, 0.000001, 0)).Unit() = " << (vz + Vec_t(0.00001, 0.000001, 0)).Unit() << '\n';
  Dist = t1.DistanceToOut(Vec_t(100, 0, 0), (vz + Vec_t(0.00001, 0.000001, 0)).Unit());
  // std::cout << "t1.DistanceToOut(100,0,0,vz,...) = " << Dist << " n=" << norm << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 90));
  // std::cout << "Dist=t2.DistanceToOut(ponphi12,vy) = " << Dist << ", n=" << norm << ", -vy = " << -vy << std::endl;
  // std::cout << "norm: " << norm << '\n';
  Dist = t2.DistanceToOut(Vec_t(7.07106781186547524400844362, 7.07106781186547524400844362, 0), vmx);
  // std::cout << "Dist = t2.DistanceToOut(Vec_t(7.07106781186547524400844362, 7.07106781186547524400844362, 0), vmx,
  // normal, convex) = " << Dist << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));

  Vec_t test(0., 0., 1);
  for (int i = 1; i < 5; i++) {
    Dist = t1.DistanceToOut(Vec_t(90, 0, 0), test);
    // std::cout << " i=" << i << " Dist=t2.DistanceToOut(90,test) = " << Dist << " n=" << norm << std::endl;
    test = test + Vec_t(0.00001, 0.00001, 0);
    test = test.Unit();
  }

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
  //    std::cout<<"Dist=t1.SafetyToIn (pbigz) = "<<Dist<<std::endl;
  //    VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,50));
  Dist = t1.SafetyToIn(pbigmz);
  //    std::cout<<"Dist=t1.SafetyToIn (pbigmz) = "<<Dist<<std::endl;
  //    VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,50));

  // DistanceToIn(P,V)
  // std::cout << "LOGT pbigx: " << pbigx << '\n';
  // std::cout << "LOGT vmx: " << vmx << '\n';
  Dist = t1.DistanceToIn(pbigx, vmx);
  // std::cout << "LOGT Dist = t1.DistanceToIn(pbigx, vmx): " << Dist << '\n';
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigmx, vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigmy, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 50));
  Dist = t1.DistanceToIn(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));
  Dist = t1.DistanceToIn(pbigmz, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));
  Dist = t1.DistanceToIn(pbigx, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));
  Dist = t1.DistanceToIn(ponrmax, vx);
  // std::cout << "Dist=t1.DIN (p,v) = " << Dist << std::endl;
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,vecgeom::kInfLength));
  Dist = t1.DistanceToIn(ponrmax, vmx);
  // std::cout << "Dist=t1.DIN (p,v) = " << Dist << std::endl;
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,0));

  // Vec_t vnew(1,0,0) ;
  // vnew.rotateZ(pi/4-5*1e-9) ;    // old test: check pzero with vxy
  // Dist=t2.DistanceToIn(pzero,vnew);
  // VECGEOM_ASSERT(ApproxEqual<Precision>(Dist,vecgeom::kInfLength));
  // std::cout << "Dist=t2.DIN (p,v) = " << Dist << std::endl;
  Dist = t2.DistanceToIn(pzero, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 10));
  Dist = t2.DistanceToIn(ponphi12, vy);
  // std::cout << "Dist = t2.DistanceToIn(ponphi12, vy) = " << Dist << ", ponphi12 = " << ponphi12 << ", vy = " << vy <<
  // std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));
  Dist = t2.DistanceToIn(ponphi12, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0));
  Dist = t2.DistanceToIn(ponphi1, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 13.550819613108856743)); // Not sure about this
  // +y stays on the phi face: it may retain the band, but must not loop.
  // -y reaches the opposite inner radial boundary after the cavity.
  Dist = t2.DistanceToIn(ponrmin, vy);
  VECGEOM_ASSERT(Dist > vecgeom::kTolerance || t2.DistanceToOut(ponrmin, vy) > vecgeom::kTolerance);
  if (Dist < vecgeom::kInfLength) VECGEOM_ASSERT(t2.Inside(ponrmin + Dist * vy) == vecgeom::kSurface);
  Dist = t2.DistanceToIn(ponrmin, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20));
  Dist = t2.DistanceToIn(ponrmax, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));
  Dist = hollowTangent.DistanceToIn(Vec_t(35., 0., 0.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = hollowTangent.DistanceToOut(Vec_t(35., 0., 0.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, std::sqrt(40. * 40. - 35. * 35.)));
  const Vec_t nearSideNeutral(27.5, 0., std::sqrt(75.) / 2.);
  const Vec_t nearSideHollowDir(-0.25, std::sqrt(11. / 12.), -1. / std::sqrt(48.));
  Dist = hollowTangent.DistanceToIn(nearSideNeutral, nearSideHollowDir);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30.));
  Dist = hollowTangent.DistanceToOut(nearSideNeutral, nearSideHollowDir);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  const Precision apexExit = std::sqrt((30. + std::sqrt(75.)) * (30. + std::sqrt(75.)) - 30. * 30.);
  Dist                     = hollowTangent.DistanceToIn(Vec_t(30., 0., 5.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = hollowTangent.DistanceToOut(Vec_t(30., 0., 5.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, apexExit));
  Dist = hollowTangent.DistanceToIn(Vec_t(30., 0., -5.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = hollowTangent.DistanceToOut(Vec_t(30., 0., -5.), vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, apexExit));
  Dist = hollowSectorTangent.DistanceToIn(Vec_t(0., 35., 0.), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = hollowSectorTangent.DistanceToOut(Vec_t(0., 35., 0.), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, std::sqrt(40. * 40. - 35. * 35.)));
  Dist = hollowSectorTangent.DistanceToIn(Vec_t(0., 20., 0.), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = hollowSectorTangent.DistanceToOut(Vec_t(0., 20., 0.), vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 15.));

  Dist = t3.DistanceToIn(ponrtor, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40));
  Dist = t3.DistanceToIn(ponrtor, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40));
  Dist = t3.DistanceToIn(ponrtor, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40));
  Dist = t3.DistanceToIn(ponrtor, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40));
  Dist = t3.DistanceToIn(ponrtor, vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));
  Dist = t3.DistanceToIn(ponrtor, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, vecgeom::kInfLength));

  Dist = t6.DistanceToIn(p1t6, vt6);
  // std::cout<<"t6.DistanceToIn(p1t6,vt6) = "<<Dist<<std::endl;

  // VECGEOM-658: infinite phi planes must not create entries on the
  // backward extensions of the bounded start- and end-phi faces.
  Vec_t endPhiExtensionDirection(0.606406, -0.367790, 0.704984);
  endPhiExtensionDirection = endPhiExtensionDirection.Unit();
  Vec_t startPhiExtensionDirection(-0.0153124832578788, 0.709058001007306, 0.704984);
  startPhiExtensionDirection = startPhiExtensionDirection.Unit();
  Dist = t6.DistanceToIn(Vec_t(-197.611659710618, -346.210594786802, -483.409), startPhiExtensionDirection);
  VECGEOM_ASSERT(Dist == vecgeom::kInfLength);

  Dist = t6.DistanceToIn(Vec_t(-398.633, 1.96858, -483.409), endPhiExtensionDirection);
  VECGEOM_ASSERT(Dist == vecgeom::kInfLength);

  // Bug 810

  Vec_t pTmp(0., 0., 0.);

  dist = clad->DistanceToIn(pTmp, vy);
  pTmp += dist * vy;
  // std::cout << "pTmpX = " << pTmp.x() << ";  pTmpY = " << pTmp.y() << ";  pTmpZ = " << pTmp.z() << std::endl;
  side = core->Inside(pTmp);
  // std::cout << "core->Inside(pTmp) = " << side << std::endl;
  side = clad->Inside(pTmp);
  // std::cout << "clad->Inside(pTmp) = " << side << std::endl;

  dist = core->DistanceToIn(pTmp, vy);
  pTmp += dist * vy;
  // std::cout << "pTmpX = " << pTmp.x() << ";  pTmpY = " << pTmp.y() << ";  pTmpZ = " << pTmp.z() << std::endl;
  side = core->Inside(pTmp);
  // std::cout << "core->Inside(pTmp) = " << side << std::endl;
  side = clad->Inside(pTmp);
  // std::cout << "clad->Inside(pTmp) = " << side << std::endl;

  dist = core->DistanceToOut(pTmp, vy);
  pTmp += dist * vy;
  // std::cout << "pTmpX = " << pTmp.x() << ";  pTmpY = " << pTmp.y() << ";  pTmpZ = " << pTmp.z() << std::endl;
  side = core->Inside(pTmp);
  // std::cout << "core->Inside(pTmp) = " << side << std::endl;
  side = clad->Inside(pTmp);
  // std::cout << "clad->Inside(pTmp) = " << side << std::endl;

  // These nominal chords never resolve material beyond the band. Retain the
  // near endpoint/no-loop checks without requiring a particular band owner.
  auto checkBandGraze = [&](Torus_t const &torus, Vec_t const &point, Vec_t const &direction) {
    Precision exit = torus.DistanceToOut(point, direction);
    VECGEOM_ASSERT(torus.Inside(point + 1.e-3 * direction) == vecgeom::kOutside);
    VECGEOM_ASSERT(exit >= 0. && exit < 1.e-3);
    VECGEOM_ASSERT(torus.DistanceToIn(point, direction) > vecgeom::kTolerance || exit > vecgeom::kTolerance);
    VECGEOM_ASSERT(torus.Inside(point + exit * direction) == vecgeom::kSurface);
  };
  Torus_t thinRing("Thin ring", 0., 1.5, 450., 0., vecgeom::kTwoPi);
  checkBandGraze(thinRing, Vec_t(447.14655179673144, -52.628147620498083, 1.4817920499376744),
                 Vec_t(0.69257162623852853, -0.71108926752373236, -0.12122951844283537));
  Torus_t thinRing2("Thin ring 2", 0., 2., 642., 0., vecgeom::kTwoPi);
  checkBandGraze(thinRing2, Vec_t(-641.62306266633482, 51.850245220845579, 1.0294839792911776),
                 Vec_t(0.091183502401780137, -0.95577494402257535, 0.27960655440884724));

  dist = clad->DistanceToOut(pTmp, vy);
  pTmp += dist * vy;
  // std::cout << "pTmpX = " << pTmp.x() << ";  pTmpY = " << pTmp.y() << ";  pTmpZ = " << pTmp.z() << std::endl;
  side = core->Inside(pTmp);
  // std::cout << "core->Inside(pTmp) = " << side << std::endl;
  side = clad->Inside(pTmp);
  // std::cout << "clad->Inside(pTmp) = " << side << std::endl;

  // Check for Distance to In ( start from an external point )

  for (i = 0; i < 12; i++) {
    x  = -1200;
    z  = Precision(i) / 10;
    p1 = Vec_t(x, 0, z);
    //     std::cout << p1 << " - " << v1 << std::endl;

    Dist = aTub->DistanceToIn(p1, v1);
    //     std::cout << "Distance to in dir: " << Dist ;

    Dist = aTub->DistanceToOut(p1, v1);
    //     std::cout << "   Distance to out dir: " << Dist << std::endl ;

    // std::cout << "Distance to in : " << aTub->DistanceToIn (p1);
    //  std::cout << "   Distance to out : " << aTub->DistanceToOut (p1)
    //    << std::endl;
    //     std::cout << "   Inside : " << aTub->Inside (p1);
    //     std::cout << std::endl;
  }

  // CalculateExtent
  std::cout << "Test passed." << std::endl;

  return true;
}

// A real entry whose quartic resolvent has a tiny root (ALICE hollow ring, phi
// section): the entry must not depend on how far the ray starts.
void TestSmallResolventRootEntry()
{
  using Vec_t = vecgeom::Vector3D<Precision>;
  vecgeom::SimpleTorus2 ring("ring", 1.25, 2.0000000298023224, 4.0000000596046448, 0., vecgeom::kHalfPi);
  const Vec_t start(12.078490972549618, -20.333307319325105, -1.591391400491029);
  const Vec_t dir(-0.28295447731609014, 0.95664851528841577, 0.068995521327458953);
  const Precision entry = 21.509977;
  VECGEOM_ASSERT(std::abs(ring.DistanceToIn(start, dir) - entry) < 1.e-5);
  for (Precision before : {1., 0.1, 0.01})
    VECGEOM_ASSERT(std::abs(ring.DistanceToIn(start + (entry - before) * dir, dir) - before) < 1.e-5);
}

// The exit path must accept the same radial surface band as Inside, including
// its extrema beyond the nominal bounding cylinder.
void TestToleranceBandExit()
{
  using Vec_t = vecgeom::Vector3D<Precision>;
  using Impl  = vecgeom::TorusImplementation2;
  vecgeom::TorusStruct2<Precision> torus(0., 10., 30., 0., vecgeom::kTwoPi);
  for (Precision offset : {.25 * vecgeom::kTolerance, .9 * vecgeom::kTolerance}) {
    const Vec_t points[]  = {Vec_t(40. + offset, 0., 0.), Vec_t(20. - offset, 0., 0.), Vec_t(30., 0., 10. + offset),
                             Vec_t(30., 0., -10. - offset)};
    const Vec_t outward[] = {Vec_t(1., 0., 0.), Vec_t(-1., 0., 0.), Vec_t(0., 0., 1.), Vec_t(0., 0., -1.)};
    for (int i = 0; i < 4; ++i) {
      vecgeom::Inside_t inside;
      Impl::Inside(torus, points[i], inside);
      VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);
      for (const Vec_t &dir : {outward[i], -outward[i], Vec_t(0., 1., 0.)}) {
        Precision ordinary, flagged, withNormal;
        Vec_t normal;
        vecgeom::SurfaceHitView<Precision> flag, hit{&normal};
        Impl::DistanceToOut(torus, points[i], dir, vecgeom::kInfLength, ordinary);
        Impl::DistanceToOut(torus, points[i], dir, vecgeom::kInfLength, flagged, &flag);
        Impl::DistanceToOut(torus, points[i], dir, vecgeom::kInfLength, withNormal, &hit);
        VECGEOM_ASSERT(ordinary >= 0. && ordinary < vecgeom::kInfLength);
        VECGEOM_ASSERT(ordinary == flagged && ordinary == withNormal && flag.fLeftBehind == hit.fLeftBehind);
        if (dir == outward[i]) {
          VECGEOM_ASSERT(ordinary == 0.);
          VECGEOM_ASSERT(ApproxEqual(normal, outward[i]));
        }
      }
    }
  }
  Precision distance;
  Impl::DistanceToOut(torus, Vec_t(41., 0., 0.), Vec_t(-1., 0., 0.), vecgeom::kInfLength, distance);
  VECGEOM_ASSERT(distance == -1.);

  // A radial surface behind the phi sector remains outside the complete solid.
  vecgeom::TorusStruct2<Precision> sector(0., 10., 30., 0., vecgeom::kHalfPi);
  for (Precision offset : {0., 32. * vecgeom::kTolerance}) {
    const Vec_t point(-40. - offset, 0., 0.), dir(1., 0., 0.);
    Vec_t normal(123., 456., 789.);
    vecgeom::SurfaceHitView<Precision> hit{&normal};
    vecgeom::Inside_t inside;
    Impl::Inside(sector, point, inside);
    VECGEOM_ASSERT(inside == vecgeom::EInside::kOutside);
    Impl::DistanceToOut(sector, point, dir, vecgeom::kInfLength, distance, &hit);
    VECGEOM_ASSERT(distance == -1. && !hit.fLeftBehind && normal == Vec_t(123., 456., 789.));
    Impl::DistanceToIn(sector, point, dir, vecgeom::kInfLength, distance);
    VECGEOM_ASSERT(std::abs(distance - 60. - offset) < vecgeom::kTolerance);
  }
}

// A small resolvent root does not justify dropping the linear coefficient:
// biased candidate roots can be rejected before their Newton refinement.
void TestCloseQuarticExit()
{
  using Vec_t = vecgeom::Vector3D<Precision>;
  using Impl  = vecgeom::TorusImplementation2;
  struct Case {
    Precision rmin, rmax, rtor, dphi;
    Vec_t point, dir;
  };
  const Case cases[] = {
      {0., 12.5, 50., vecgeom::kTwoPi, Vec_t(-4.8198606410846283, 62.313872524918402, -0.0014952663019617463),
       Vec_t(7.7117772015023049e-7, 0.00011000839888957493, 0.9999999939487787)},
      {1., 5., 100., vecgeom::kTwoPi, Vec_t(5.1099049062289819, -104.87558460709211, -0.00023384325701938401),
       Vec_t(0., -4.6824160218303432e-5, 0.99999999890374902)},
      {0., 2., 642., vecgeom::kTwoPi, Vec_t(-570.61871763406816, 289.81770546588035, -3.9887685551675825e-5),
       Vec_t(8.9159172070508041e-6, 3.951368334814774e-5, -0.99999999917958771)},
      {0., 1.25, 40., vecgeom::kHalfPi, Vec_t(0.010513150775747533, 41.153088984043777, 0.48257656178415387),
       Vec_t(-0.99999997223240722, 0.00021738910812833722, 9.0978901951311431e-5)},
      {1.25, 2.0000000298023224, 4.0000000596046448, vecgeom::kHalfPi,
       Vec_t(2.0000002066829375e-9, 3.3753885191906718, 1.8511352476599552),
       Vec_t(9.9999999995000007e-6, -6.1232339954306044e-22, 0.99999999995)}};
  for (const auto &c : cases) {
    vecgeom::TorusStruct2<Precision> torus(c.rmin, c.rmax, c.rtor, 0., c.dphi);
    vecgeom::Inside_t inside;
    Impl::Inside(torus, c.point, inside);
    VECGEOM_ASSERT(inside == vecgeom::EInside::kInside);
    Precision ordinary, flagged, withNormal;
    Vec_t normal;
    vecgeom::SurfaceHitView<Precision> flag, hit{&normal};
    Impl::DistanceToOut(torus, c.point, c.dir, vecgeom::kInfLength, ordinary);
    Impl::DistanceToOut(torus, c.point, c.dir, vecgeom::kInfLength, flagged, &flag);
    Impl::DistanceToOut(torus, c.point, c.dir, vecgeom::kInfLength, withNormal, &hit);
    VECGEOM_ASSERT(ordinary > 0. && ordinary < vecgeom::kInfLength);
    VECGEOM_ASSERT(ordinary == flagged && ordinary == withNormal && flag.fLeftBehind == hit.fLeftBehind);
    const Vec_t point      = c.point + ordinary * c.dir;
    const Precision radius = std::hypot(std::hypot(point.x(), point.y()) - c.rtor, point.z());
    VECGEOM_ASSERT(std::abs(radius - c.rmax) < vecgeom::kTolerance);
    VECGEOM_ASSERT(std::abs(normal.Mag2() - 1.) < vecgeom::kTolerance && normal.Dot(c.dir) > 0.);
    VECGEOM_ASSERT(point.x() >= 0. || c.dphi == vecgeom::kTwoPi);
  }
}

// A thin-ring inside offset must retain the nearby positive quartic root.
void TestNarrowBandRays()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  SimpleTorus2 thin("thin ring close exit", 0., 1.5, 840., 0., kTwoPi);
  Vec p(-838.32275977421295, -18.254071375744104, .25289898324395527);
  Vec v(.16863816005675222, 2.1457719209211949e-10, -.9856780260169512);
  VECGEOM_ASSERT(thin.Inside(p) == kInside);
  Precision distance = thin.DistanceToOut(p, v);
  VECGEOM_ASSERT(distance > kTolerance && distance < 1.e-3);
  Vec hit = p + distance * v;
  VECGEOM_ASSERT(std::abs(std::hypot(hit.Perp() - 840., hit.z()) - 1.5) < kTolerance);
  VECGEOM_ASSERT(thin.Inside(p + 2. * distance * v) == kOutside);

  // The depressed quartic constant is small but nonzero: dropping it loses this exit.
  p = Vec(-841.47117788921969, 1.0305049845767861e-13, .29263547678130208);
  v = Vec(9.8078526862286607e-9, -1., -1.9509031967286811e-9);
  VECGEOM_ASSERT(thin.Inside(p) == kInside);
  distance = thin.DistanceToOut(p, v);
  VECGEOM_ASSERT(distance > kTolerance && distance < .01);
  hit = p + distance * v;
  VECGEOM_ASSERT(std::abs(std::hypot(hit.Perp() - 840., hit.z()) - 1.5) < kTolerance);
  VECGEOM_ASSERT(thin.Inside(hit) == kSurface);

  // A small nonzero z direction cannot use the constant-z circle reduction.
  SimpleTorus2 simple("shallow close exit", 0., 10., 30., 0., kTwoPi);
  p = Vec(.103925283487682, 39.960448382872421, -.88700386682428611);
  v = Vec(.99999661884034008, -.0025901936848014184, .00023066114338897382);
  VECGEOM_ASSERT(simple.Inside(p) == kInside);
  distance = simple.DistanceToOut(p, v);
  VECGEOM_ASSERT(distance > kTolerance && distance < .01);
  hit = p + distance * v;
  VECGEOM_ASSERT(std::abs(std::hypot(hit.Perp() - 30., hit.z()) - 10.) < kTolerance);
  VECGEOM_ASSERT(simple.Inside(p + 2. * distance * v) == kOutside);

  // A shallow surface ray still has a significant linear quartic term for
  // thin tubes. Dropping it displaced the distant exit by hundreds of kTolerance.
  p        = Vec(-37.88983308088001, -837.66093501692467, -.22800904035199004);
  v        = Vec(-.99900217300158944, .04414156752008995, -.0067956129209788916);
  distance = thin.DistanceToOut(p, v);
  VECGEOM_ASSERT(distance > kTolerance && distance < kInfLength);
  hit = p + distance * v;
  VECGEOM_ASSERT(std::abs(std::hypot(hit.Perp() - 840., hit.z()) - 1.5) < kTolerance);
  VECGEOM_ASSERT(thin.Inside(hit) == kSurface);

  SimpleTorus2 ring("hollow shallow surface exit", 1., 5., 100., 0., kTwoPi);
  p        = Vec(-43.116304139933895, -89.121911636403766, .085838359508245157);
  v        = Vec(-.90096364147166652, .43192084497559202, .041338848819060199);
  distance = ring.DistanceToOut(p, v);
  // The initial material segment stays in the band before this resolved cavity point.
  VECGEOM_ASSERT(ring.Inside(p + 1.e-3 * v) == kOutside);
  VECGEOM_ASSERT(distance >= 0. && distance < 1.e-3);
  VECGEOM_ASSERT(ring.DistanceToIn(p, v) > kTolerance || distance > kTolerance);
  hit              = p + distance * v;
  Precision radius = std::hypot(hit.Perp() - 100., hit.z());
  VECGEOM_ASSERT(std::min(std::abs(radius - 1.), std::abs(radius - 5.)) < kTolerance);
  VECGEOM_ASSERT(ring.Inside(hit) == kSurface);

  // This convex graze never resolves material: the band need not enter, but must not loop.
  p             = Vec(102.90552867039773, 16.889953081398922, 2.5809058550406068);
  v             = Vec(.45425728582276387, -.69533921855173142, -.55691443635517601);
  Precision rho = p.Perp(), radialDot = p.x() * v.x() + p.y() * v.y();
  Precision motion = (rho - 100.) * radialDot / rho + p.z() * v.z();
  // rho increases along this ray, so q'' >= 2*(1-100/rho).
  Precision lowerQ = (rho - 100.) * (rho - 100.) + p.z() * p.z() - motion * motion / (1. - 100. / rho);
  VECGEOM_ASSERT(radialDot > 0. && lowerQ > (5. - kTolerance) * (5. - kTolerance));
  Precision entry = ring.DistanceToIn(p, v);
  distance        = ring.DistanceToOut(p, v);
  VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
  VECGEOM_ASSERT(entry > kTolerance || distance > kTolerance);
  VECGEOM_ASSERT(ring.Inside(p + distance * v) == kSurface);

  SimpleTorus2 small("small torus no reentry", 0., .1, .3, 0., kTwoPi);
  VECGEOM_ASSERT(small.DistanceToIn(Vec(.4, 0., 0.), Vec(1., 0., 0.)) == kInfLength);

  // A shallow inner graze curves into resolved material: either owner must retain it.
  SimpleTorus2 hollow("small tube shallow exit", .5, .525, 40., 0., 29. * kPi / 180.);
  p = Vec(39.962150125825517, 6.4937007691748043, .11618537395811966);
  v = Vec(-.18133437056638135, .97912327377058828, .091844764750419416);
  VECGEOM_ASSERT(hollow.Inside(p) == kSurface);
  entry    = hollow.DistanceToIn(p, v);
  distance = hollow.DistanceToOut(p, v);
  VECGEOM_ASSERT(hollow.Inside(p + 1.e-3 * v) == kInside);
  VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
  VECGEOM_ASSERT(entry > kTolerance || distance > kTolerance);
  VECGEOM_ASSERT(distance > kTolerance || entry < 1.e-3);
  VECGEOM_ASSERT(hollow.Inside(p + distance * v) == kSurface);
}

// Check smooth radial and phi surfaces away from their intersections.
void CheckTorusBand(vecgeom::SimpleTorus2 const &torus, vecgeom::Vector3D<Precision> const &surface,
                    vecgeom::Vector3D<Precision> const &normal)
{
  using namespace vecgeom;
  using Vec   = Vector3D<Precision>;
  Vec tangent = normal.Cross(Vec(0., 0., 1.));
  if (tangent.Mag2() < .01) tangent = normal.Cross(Vec(1., 0., 0.));
  tangent.Normalize();
  for (Precision offset : {-1.25, -.9, -.75, -.25, 0., .25, .75, .9, 1.25}) {
    Vec p               = surface + offset * kTolerance * normal;
    const bool band     = std::abs(offset) < 1.;
    const auto expected = band ? kSurface : (offset < 0. ? kInside : kOutside);
    if (torus.Inside(p) != expected)
      std::cerr << "Torus band point " << p << " normal " << normal << " offset/kTol " << offset << '\n';
    VECGEOM_ASSERT(torus.Inside(p) == expected);
    VECGEOM_ASSERT(torus.Contains(p) == (expected != kOutside));
    Vec n;
    VECGEOM_ASSERT(torus.Normal(p, n) == band);
    if (!band) {
      VECGEOM_ASSERT(offset > 0. ? torus.SafetyToIn(p) > 0. : torus.SafetyToOut(p) > 0.);
      continue;
    }
    VECGEOM_ASSERT(std::abs(n.Mag2() - 1.) < 1.e-6 && n.Dot(normal) > 1. - 1.e-6);
    VECGEOM_ASSERT(std::abs(torus.SafetyToIn(p)) < kTolerance);
    VECGEOM_ASSERT(std::abs(torus.SafetyToOut(p)) < kTolerance);
    for (Precision tilt : {1., .1, .01}) {
      for (Precision sign : {-1., 1.}) {
        Vec outward     = (tilt * normal + sign * std::sqrt(1. - tilt * tilt) * tangent).Unit();
        Precision entry = torus.DistanceToIn(p, -outward);
        VECGEOM_ASSERT(std::isfinite(entry) && std::abs(entry * tilt) < kTolerance);
        Precision reentry = torus.DistanceToIn(p, outward);
        VECGEOM_ASSERT(reentry > kTolerance);
        if (reentry < kInfLength) VECGEOM_ASSERT(torus.Inside(p + reentry * outward) == kSurface);
        Precision inwardExit = torus.DistanceToOut(p, -outward);
        VECGEOM_ASSERT(inwardExit > kTolerance && inwardExit < kInfLength);
        VECGEOM_ASSERT(torus.Inside(p - inwardExit * outward) == kSurface);
        VECGEOM_ASSERT(torus.Inside(p - entry * outward) == kSurface);
        Precision exit = torus.DistanceToOut(p, outward);
        VECGEOM_ASSERT(exit >= 0. && exit * tilt < kTolerance);
        SurfaceHitView<Precision> hit{&n};
        VECGEOM_ASSERT(torus.DistanceToOut(p, outward, kInfLength, &hit) == exit);
        VECGEOM_ASSERT(std::abs(n.Mag2() - 1.) < 1.e-6 && n.Dot(outward) >= 0.);
      }
    }
  }
}

// Propagated endpoints, including shallow rays from either side of the band.
void TestPropagationBand()
{
  using namespace vecgeom;
  using Vec                       = Vector3D<Precision>;
  const Precision parameters[][5] = {{0., 10., 30., 0., kTwoPi},
                                     {5., 10., 30., .25 * kPi, .75 * kPi},
                                     {5., 10., 30., .2, 4.7},
                                     {0., 1.5, 840., 0., kTwoPi},
                                     {1., 5., 100., 0., kTwoPi}};
  for (auto const &shape : parameters) {
    SimpleTorus2 torus("propagation band", shape[0], shape[1], shape[2], shape[3], shape[4]);
    auto check = [&](Vec const &p, Vec const &v) {
      auto side          = torus.Inside(p);
      Precision distance = side == kOutside ? torus.DistanceToIn(p, v) : torus.DistanceToOut(p, v);
      if (side != kOutside) VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
      if (distance >= 0. && distance < kInfLength) VECGEOM_ASSERT(torus.Inside(p + distance * v) == kSurface);
    };
    const int nphi = shape[4] == kTwoPi ? 64 : 32;
    for (int iphi = 0; iphi < nphi; ++iphi) {
      // Include symmetry planes as well as half-grid angles for full tori.
      Precision phi = shape[3] + (iphi + (nphi == 64 ? 0. : .5)) * shape[4] / nphi;
      for (int itheta = 0; itheta < 16; ++itheta) {
        Precision theta = (itheta + .5) * kTwoPi / 16.;
        for (Precision r : {shape[0], shape[1]}) {
          if (r == 0.) continue;
          Vec p((shape[2] + r * std::cos(theta)) * std::cos(phi), (shape[2] + r * std::cos(theta)) * std::sin(phi),
                r * std::sin(theta));
          Vec n(std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), std::sin(theta));
          if (r == shape[0]) n = -n;
          Vec axis = std::abs(n.x()) < .9 ? Vec(1., 0., 0.) : Vec(0., 1., 0.);
          Vec t = n.Cross(axis).Unit(), u = n.Cross(t).Unit();
          for (Precision offset : {-.9, -.25, .25, .9, -2., 2., -32., 32., -1024., 1024.}) {
            Vec start = p + offset * kTolerance * n;
            check(start, n);
            check(start, -n);
            for (Vec tangent : {t, -t, u, -u})
              for (Precision tilt : {0., -5.e-10, 5.e-10, -1.e-9, 1.e-9, -2.e-9, 2.e-9, -1.e-8, 1.e-8, -1.e-5, 1.e-5})
                check(start, (tangent + tilt * n).Unit());
          }
        }
      }
    }
  }
}

void TestSurfaceBand()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.1, 1., 100.}) {
    for (Precision ratio : {3., 100., 560.}) {
      Precision rmax = scale, rtor = ratio * scale;
      for (Precision rmin : {0., .5 * scale}) {
        for (Precision span : {kHalfPi, 4.7, kTwoPi}) {
          SimpleTorus2 torus("band", rmin, rmax, rtor, .2, span);
          for (int iphi = 0; iphi < 8; ++iphi) {
            Precision phi = torus.GetUnplacedVolume()->sphi() + (iphi + .5) / 8. * span;
            for (int itheta = 0; itheta < 8; ++itheta) {
              Precision theta = itheta * kTwoPi / 8.;
              Vec n(std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), std::sin(theta));
              for (Precision r : {rmin, rmax}) {
                if (r == 0.) continue;
                Vec p((rtor + r * std::cos(theta)) * std::cos(phi), (rtor + r * std::cos(theta)) * std::sin(phi),
                      r * std::sin(theta));
                CheckTorusBand(torus, p, r == rmax ? n : -n);
              }
            }
          }
          if (span < kTwoPi) {
            for (bool start : {false, true}) {
              Precision phi = torus.GetUnplacedVolume()->sphi() + (start ? 0. : span);
              Precision r   = .5 * (rmin + rmax);
              Vec n         = (start ? 1. : -1.) * Vec(std::sin(phi), -std::cos(phi), 0.);
              CheckTorusBand(torus, Vec((rtor + r) * std::cos(phi), (rtor + r) * std::sin(phi), 0.), n);
            }
          }
          if (rmin == 0.) {
            Precision phi = torus.GetUnplacedVolume()->sphi() + .5 * span;
            VECGEOM_ASSERT(torus.Inside(Vec(rtor * std::cos(phi), rtor * std::sin(phi), 0.)) == kInside);
          }
        }
      }
    }
  }
}

// A band start moving into material: the exit before a thin exterior gap must not be skipped.
void TestBandStartKeepsNearExit()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  // rmax R px vx vy vz, then the far side of the first exit (middle of the exterior gap).
  const Precision rays[][7] = {
      {9., 10., 19.0000000009, -0.9986139979563624, 0.05263157878698061, 0., 18.97366596206964},
      {9., 10., 19.0000000009, -0.9986139979757799, 0.05263157841855956, 0., 18.97366596243857},
      {9.9, 10., 19.900000000899997, -0.9999873740017557, 0.005025120602787791, 0., 19.89974874353493},
      {9.9, 10., 19.900000000899997, -0.9999873740017556, 0.00502512060278779, 1e-08, 19.89974874353493},
      {9.99, 10., 19.9900000009, -0.9999998748999221, 0.0005002001000274941, 0., 19.989997500149443}};
  for (auto const &r : rays) {
    SimpleTorus2 torus("band start near exit", 0., r[0], r[1], 0., kTwoPi);
    VECGEOM_ASSERT(torus.DistanceToOut(Vec(r[2], 0., 0.), Vec(r[3], r[4], r[5])) < r[6]);
  } // A thin tube: the exit across the cross-section circle is not lost to a cubic seed.
  SimpleTorus2 thin("band start thin tube", 0., 1e-5, 10., 0., kTwoPi);
  VECGEOM_ASSERT(thin.DistanceToOut(Vec(10., 0., 1e-5), Vec(0.86602598113393803, 0., -0.49999900000000003)) > 9.9e-6);
}

int main()
{
  TestSurfaceBand();
  TestPropagationBand();
  TestNarrowBandRays();
#ifdef NDEBUG
  G4Exception("FAIL: *** Assertions must be compiled in! ***");
#endif
  TestSmallResolventRootEntry();
  TestToleranceBandExit();
  TestCloseQuarticExit();
  TestBandStartKeepsNearExit();
  VECGEOM_ASSERT(testTorus<vecgeom::SimpleTorus2>());
  return 0;
}
