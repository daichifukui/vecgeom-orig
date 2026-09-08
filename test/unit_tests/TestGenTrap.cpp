//
// File:    TestGenTrap.cpp
// Purpose: Unit tests for the generic trapezoid
//

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Box.h"
#include "ApproxEqual.h"

#include "VecGeom/volumes/GenTrap.h"

//.. ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"
#include "VecGeom/base/Assert.h"

bool testvecgeom = false;

bool TestGenTrap()
{
  using Vec_t = vecgeom::Vector3D<vecgeom::Precision>;
  using namespace vecgeom;

  // The twisted-face solver must preserve backward roots even when only the
  // forward root is counted, and leave initialized output alone for no roots.
  Precision roots[2] = {-kInfLength, -kInfLength};
  VECGEOM_ASSERT(QuadraticSolver(Precision(1.), Precision(1.), Precision(-2.), roots) == 1);
  VECGEOM_ASSERT(roots[0] == Precision(-2.) && roots[1] == Precision(1.));
  VECGEOM_ASSERT(QuadraticSolver(Precision(1.), Precision(3.), Precision(2.), roots) == 0);
  VECGEOM_ASSERT(roots[0] == Precision(-2.) && roots[1] == Precision(-1.));
  roots[0] = roots[1] = -kInfLength;
  VECGEOM_ASSERT(QuadraticSolver(Precision(1.), Precision(0.), Precision(1.), roots) == 0);
  VECGEOM_ASSERT(roots[0] == -kInfLength && roots[1] == -kInfLength);

  // Planar
  Precision verticesx1[8] = {-3, -3, 3, 3, -2, -2, 2, 2};
  Precision verticesy1[8] = {-3, 3, 3, -3, -2, 2, 2, -2};
  // Twisted
  Precision verticesx2[8] = {-3, -3, 3, 3, -2, -2, 2, 2};
  Precision verticesy2[8] = {-3, 3, 3, -3, -1.9, 2, 2, -2};

  SimpleGenTrap trap1("planar_trap", verticesx1, verticesy1, 5);
  SimpleGenTrap trap2("twisted_trap", verticesx2, verticesy2, 5);

  // Some particular points
  Vec_t pzero(0, 0, 0);
  Vec_t ponxm(-2.5, 0, 0), ponxp(2.5, 0, 0), ponym(0, -2.5, 0), ponyp(0, 2.5, 0), ponzm(0, 0, -5), ponzp(0, 0, 5);
  Vec_t pbigx(100, 0, 0), pbigy(0, 100, 0), pbigz(0, 0, 100), pbig(100, 100, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);

  Precision vol, volCheck1, volCheck2;
  Precision surf, surfCheck;

  // Check cubic volume
  vol = trap1.Capacity();
  // (a*a+a*b+b*b)*h/3
  volCheck1 = (1. / 3) * (6 * 6 + 4 * 6 + 4 * 4) * 10;
  // std::cout << "volume1= " << vol << "   volCheck= " << volCheck1 << std::endl;
  VECGEOM_VALIDATE(ApproxEqual<Precision>(vol, volCheck1), << "vol != volCheck1");

  vol       = trap2.Capacity();
  volCheck2 = (1. / 3) * (6 * 6 + 3.9 * 6 + 3.9 * 3.9) * 10;
  // std::cout << "volume2= " << vol << "   should be in range: ( " << volCheck1 << ", " << volCheck2 << ")" <<
  // std::endl;
  VECGEOM_VALIDATE(vol < volCheck1 && vol > volCheck2, << "vol not between (volCheck2, volCheck1)");

  // Check surface area

  surf      = trap1.SurfaceArea();
  surfCheck = 6 * 6 + 4 * 4 + 4 * 0.5 * (6 + 4) * std::sqrt(10 * 10 + 1 * 1);
  // std::cout << "surface1= " << surf << "   surfCheck= " << surfCheck << std::endl;
  VECGEOM_VALIDATE(ApproxEqual<Precision>(surf, surfCheck), << "surf != surfcheck");

  surf = trap2.SurfaceArea();
  // std::cout << "surface2= " << surf << std::endl;
  VECGEOM_ASSERT(surf < surfCheck);

  // Check Inside

  VECGEOM_ASSERT(trap1.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(trap1.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(trap1.Inside(ponxm) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(trap1.Inside(ponym) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(trap1.Inside(ponzm) == vecgeom::EInside::kSurface);

  // Check Surface Normal
  bool valid;
  Vec_t normal;
  Precision phi = std::atan2(1., 10.);

  valid = trap1.Normal(ponxm, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-std::cos(phi), 0., std::sin(phi))));
  valid = trap1.Normal(ponxp, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(std::cos(phi), 0., std::sin(phi))));
  valid = trap1.Normal(ponym, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, -std::cos(phi), std::sin(phi))));
  valid = trap1.Normal(ponyp, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., std::cos(phi), std::sin(phi))));
  valid = trap1.Normal(ponzp, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., 1.)));
  valid = trap1.Normal(ponzm, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., -1.)));
  //    valid=trap1.Normal(pzero,normal);
  VECGEOM_ASSERT(valid == true);

  // SafetyToOut(P)
  Precision Dist, Distref;
  Dist = trap2.SafetyToOut(pzero);
  VECGEOM_ASSERT(Dist <= 2.5);
  Dist = trap2.SafetyToOut(Vec_t(0., 0., -3));
  VECGEOM_ASSERT(Dist <= 2);
  Dist = trap1.SafetyToOut(ponxm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = trap1.SafetyToOut(ponzp);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));

  // DistanceToOut(P,V)
  Vec_t direction;
  Dist = trap1.DistanceToOut(pzero, Vec_t(-1., 0., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 2.5));
  Dist = trap1.DistanceToOut(pzero, Vec_t(0., 0., 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 5.));
  Dist = trap1.DistanceToOut(ponxm, Vec_t(1., 0., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 5.));
  Dist = trap1.DistanceToOut(ponyp, Vec_t(0., -1., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 5.));
  Dist = trap1.DistanceToOut(pbig, Vec_t(0., -1., 0.));
  VECGEOM_ASSERT(Dist < 0.);

  // A numerically tangent ray on a planar lateral must reach the cap,
  // rather than selecting a crossing behind the start point.
  const Vec_t planarSurface(2.1040804228580199, -2.5202331318722297, -0.20233131872229571);
  const Vec_t planarTangent(-0.55579022073045681, 0.082719688327710497, 0.82719688327710506);
  const Precision planarCapDistance = (5. - planarSurface.z()) / planarTangent.z();
  Dist                              = trap1.DistanceToOut(planarSurface, planarTangent);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, planarCapDistance));

  // An inside entry query tangent to a lateral must retain the wrong-side result.
  const Vec_t planarInside(-0.42567816636429079, -0.96656729380353257, -0.14641340116614998);
  const Vec_t planarEntryTangent(-0.086151990442447549, -0.50036116322966739, 0.8615199016124111);
  VECGEOM_ASSERT(trap1.DistanceToIn(planarInside, planarEntryTangent) < 0.);

  // Keep planar faces on the per-face path by twisting the other two laterals.
  // A nearly parallel inward direction must not turn a backward plane root
  // into a zero exit, either from the interior or from the planar surface.
  Precision mixedX[8] = {-3., -3., 3., 3., -3., -3., 3., 2.};
  Precision mixedY[8] = {-3., 3., 3., -3., -3., 3., 3., -2.};
  SimpleGenTrap mixedTrap("mixed_trap", mixedX, mixedY, 5.);
  VECGEOM_ASSERT(mixedTrap.Inside(pzero) == kInside);
  for (Precision dy : {-2.e-9, -7.e-10, -3.e-10, -1.e-13, 0., 1.e-13, 3.e-10, 7.e-10, 2.e-9}) {
    const Vec_t nearTangent = Vec_t(-1., dy, 0.).Unit();
    const Precision toXMin  = -3. / nearTangent.x();
    VECGEOM_ASSERT(ApproxEqual<Precision>(mixedTrap.DistanceToOut(pzero, nearTangent), toXMin));
    VECGEOM_ASSERT(ApproxEqual<Precision>(mixedTrap.DistanceToOut(Vec_t(0., 2.9, 0.), nearTangent), toXMin));
    // Even an arbitrarily shallow outward tilt exits immediately from y = 3.
    const Precision fromSurface = dy > 0. ? 0. : toXMin;
    VECGEOM_ASSERT(ApproxEqual<Precision>(mixedTrap.DistanceToOut(Vec_t(0., 3., 0.), nearTangent), fromSurface));
  }

  // The crossing sense must also hold for non-axis-aligned planes, sheared
  // generators, different sizes, and coordinates far from the local origin.
  for (Precision scale : {0.01, 1., 1000.}) {
    for (Precision angle : {0.17, 0.73, 1.4}) {
      const Precision c = std::cos(angle), s = std::sin(angle);
      Precision x[8], y[8];
      for (int i = 0; i < 8; ++i) {
        const Precision z = i < 4 ? -5. : 5.;
        x[i]              = scale * (c * mixedX[i] - s * mixedY[i] + 0.3 * z) + 1000.;
        y[i]              = scale * (s * mixedX[i] + c * mixedY[i] - 0.21 * z) - 1000.;
      }
      SimpleGenTrap transformedTrap("transformed_mixed_trap", x, y, 5. * scale);
      const Vec_t start(1000., -1000., 0.);
      VECGEOM_ASSERT(transformedTrap.Inside(start) == kInside);
      for (Precision dz : {-0.1, 0., 0.1}) {
        for (Precision dy : {-7.e-10, -1.e-13, 1.e-13, 7.e-10}) {
          const Vec_t ray(-c - s * dy + 0.3 * dz, -s + c * dy - 0.21 * dz, dz);
          const Precision expected = 3. * scale * ray.Mag();
          VECGEOM_ASSERT(ApproxEqual<Precision>(transformedTrap.DistanceToOut(start, ray.Unit()), expected));
        }
      }
    }
  }

  // Large-coordinate partial twists expose cancellation in the implicit
  // surface equation. Preserve the planar/twisted surface bands on shallow rays.
  Precision verticesx4[8] = {0.896627857949204, -0.948748880854048, -1.63491584809173, 1.46457499100965,
                             -5.65714565287452, -7.50463942638245,  -23.6312418315791, -20.5248321431158};
  Precision verticesy4[8] = {613.710713143274, 613.710713143274, 2000.80727630046, 2000.80727630046,
                             616.052231799555, 616.052231799555, 2008.45977950464, 2008.45977950464};
  SimpleGenTrap emecTrap("emec_trap", verticesx4, verticesy4, 7.08333333333333);
  const Vec_t planarFacePoint(-13.619223253651096, 2005.1383006754106, 0.93445862415556036);
  const Vec_t shallowPlanarOut(-0.316539091264368744, 0.450832436250688529, 0.834597578552560004);
  VECGEOM_ASSERT(emecTrap.DistanceToOut(planarFacePoint, shallowPlanarOut) == 0.);
  const Vec_t twistedFacePoint(-8.1360738215997266, 861.42041252059084, 6.8670846834876471);
  const Vec_t shallowTwistedIn(0.48660233305330353, 0.44262430134928438, -0.75319446182386396);
  VECGEOM_ASSERT(Abs(emecTrap.DistanceToIn(twistedFacePoint, shallowTwistedIn)) < kToleranceArb4<Precision>);
  const Vec_t otherTwistedFacePoint(-17.365461266498642, 1628.1641876132583, 5.5948444766663776);
  const Vec_t shallowTwistedOut(0.66242373024926748, 0.52547883807656715, -0.53391646569135387);
  VECGEOM_ASSERT(Abs(emecTrap.DistanceToOut(otherTwistedFacePoint, shallowTwistedOut)) < kToleranceArb4<Precision>);

  for (int i = 0; i < 8; i++) {
    // Shoot to every vertex of the twisted trapezoid
    direction.Set(verticesx2[i], verticesy2[i], (i < 4) ? -5 : 5);
    Distref = direction.Mag();
    direction.Normalize();
    Dist = trap2.DistanceToOut(pzero, direction);
    // std::cout << "Dist=" << Dist << "  Distref=" << Distref << std::endl;
    VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, Distref));
  }

  // SafetyToIn(P)

  Dist = trap2.SafetyToIn(pbigx);
  VECGEOM_ASSERT(Dist <= 97.);
  Dist = trap2.SafetyToIn(pbigy);
  VECGEOM_ASSERT(Dist <= 97.);
  Dist = trap1.SafetyToIn(pbigz);
  VECGEOM_ASSERT(Dist <= 95.);
  Dist = trap1.SafetyToIn(ponzm);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.));
  Dist = trap2.SafetyToIn(pzero);
  VECGEOM_ASSERT(Dist < 0.);

  Vec_t testp;
  Precision testValue = 0.15;
  // X
  valid = trap1.Normal(ponxp, normal);
  testp = ponxp + testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist <= testValue);

  testp = ponxp - testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist < 0);

  valid = trap1.Normal(ponxm, normal);
  testp = ponxm + testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist <= testValue);

  testp = ponxm - testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist < 0);

  // Y
  valid = trap1.Normal(ponyp, normal);
  testp = ponyp + testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist <= testValue);

  testp = ponyp - testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist < 0);

  valid = trap1.Normal(ponym, normal);
  testp = ponym + testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist <= testValue);

  testp = ponym - testValue * normal;
  Dist  = trap1.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist < 0);
  // Z
  valid = trap2.Normal(ponzp, normal);
  testp = ponzp + testValue * normal;
  Dist  = trap2.SafetyToIn(testp);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));

  testp = ponzp - testValue * normal;
  Dist  = trap2.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist < 0);

  valid = trap2.Normal(ponzm, normal);
  testp = ponzm + testValue * normal;
  Dist  = trap2.SafetyToIn(testp);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));

  testp = ponzm - testValue * normal;
  Dist  = trap2.SafetyToIn(testp);
  VECGEOM_ASSERT(Dist < 0);

  // DistanceToIn(P,V)
  Vec_t dir;
  dir       = ponxm - pbigmx;
  testValue = dir.Mag();
  dir.Normalize();
  Dist = trap1.DistanceToIn(pbigmx, dir);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));

  dir       = ponxp - pbigx;
  testValue = dir.Mag();
  dir.Normalize();
  Dist = trap1.DistanceToIn(pbigx, dir);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));

  dir       = ponym - pbigmy;
  testValue = dir.Mag();
  dir.Normalize();
  Dist = trap1.DistanceToIn(pbigmy, dir);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));

  dir       = ponyp - pbigy;
  testValue = dir.Mag();
  dir.Normalize();
  Dist = trap1.DistanceToIn(pbigy, dir);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));

  // SamplePointOnSurface + DistanceToIn
  // Shoot from outside to points on surface
  for (int i = 0; i < 100; i++) {
    Vec_t psurf = trap2.GetUnplacedVolume()->SamplePointOnSurface();
    Vec_t start = 100. * psurf;
    dir         = psurf - start;
    testValue   = dir.Mag();
    dir.Normalize();
    Dist = trap2.DistanceToIn(start, dir);
    //      std::cout << "point: " << start << " dir: " << dir << " Dist=" << Dist << "  testValue=" << testValue <<
    //      "\n";
    VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, testValue));
    Dist = trap2.DistanceToIn(psurf, -dir);
    VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));
  }

  // Check Extent and cached BBox

  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  trap2.Extent(minExtent, maxExtent);
  trap2.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-3, -3, -5)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(3, 3, 5)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));
  return true;
}

int main(int argc, char *argv[])
{
  TestGenTrap();
  std::cout << "VecGeom GenTrap passed\n";
  return 0;
}
