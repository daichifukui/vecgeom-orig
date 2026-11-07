//
// File:    TestGenTrap.cpp
// Purpose: Unit tests for the generic trapezoid
//

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Box.h"
#include "ApproxEqual.h"

#include "VecGeom/volumes/GenTrap.h"
#include "VecGeomTest/TestCaseGenTrap.h"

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

  // A lateral-edge root can recover u just beyond 0 or 1 by roundoff. Keep
  // that zero crossing rather than reporting an intersection with a distant cap.
  auto rotated            = vecgeom::test::MakeGenTrapRotatedTopTestSolid();
  auto const &rotatedData = static_cast<UnplacedGenTrap const *>(rotated->GetUnplacedVolume())->GetStruct();
  const Vec_t edgePoint(0.47409767833728811, 5.2290152851178862, 0.);
  const Vec_t edgeDirection(-0.15038329405834167, 0.97504128222447128, 0.16333818545037571);
  VECGEOM_ASSERT(rotated->Inside(edgePoint) == EInside::kSurface);
  VECGEOM_ASSERT(Abs(rotated->DistanceToOut(edgePoint, edgeDirection)) < kTolerance);
  VECGEOM_ASSERT(Abs(rotated->DistanceToIn(edgePoint, -edgeDirection)) < kTolerance);
  VECGEOM_ASSERT(rotated->DistanceToOut(edgePoint, -edgeDirection) > 9.);
  Vec_t edgeNormal(123., 456., 789.);
  SurfaceHitView<Precision> edgeInfo{&edgeNormal};
  VECGEOM_ASSERT(Abs(rotated->DistanceToOut(edgePoint, edgeDirection, kInfLength, &edgeInfo)) < kTolerance);
  // The edge exit is not supporting but still reports a unit normal along the leaving ray.
  VECGEOM_ASSERT(!edgeInfo.fLeftBehind && ApproxEqual<Precision>(edgeNormal.Mag2(), 1.) &&
                 edgeNormal.Dot(edgeDirection) >= -kTolerance);

  // A shallow inward ray must ignore the tolerated backward exit root of its
  // current twisted face and advance to the next outward crossing.
  auto contractTwisted = vecgeom::test::MakeGenTrapTwistedTestSolid();
  const Vec_t shallowPoint(-2.194750716676896, 1.7652851938574736, 1.5480773289554701);
  const Vec_t shallowInward(0.069948142574871516, 0.64279646567621662, 0.76283678533778765);
  VECGEOM_ASSERT(contractTwisted->Inside(shallowPoint) == EInside::kSurface);
  VECGEOM_ASSERT(contractTwisted->DistanceToOut(shallowPoint, shallowInward) > kTolerance);

  std::unique_ptr<VPlacedVolume> capSolids[] = {vecgeom::test::MakeGenTrapPlanarTestSolid(),
                                                vecgeom::test::MakeGenTrapTwistedTestSolid(),
                                                vecgeom::test::MakeGenTrapRotatedTopTestSolid(),
                                                vecgeom::test::MakeGenTrapEMECTestSolid(),
                                                vecgeom::test::MakeGenTrapPartialHeavyTwistTestSolid(),
                                                vecgeom::test::MakeGenTrapMixedPlanarTwistedTestSolid()};
  for (auto const &solid : capSolids) {
    auto const &data = static_cast<UnplacedGenTrap const *>(solid->GetUnplacedVolume())->GetStruct();
    for (Precision sign : {Precision(-1.), Precision(1.)}) {
      const int offset   = sign < 0. ? 0 : 4;
      const Vec_t center = (data.fVertices[offset] + data.fVertices[offset + 1] + data.fVertices[offset + 2] +
                            data.fVertices[offset + 3]) /
                           4.;
      const Vec_t capNormal(0., 0., sign);
      const Vec_t point   = center + .25 * kTolerance * capNormal;
      const Vec_t outward = Vec_t(.6, .8, sign * 1.e-8).Unit();
      Vec_t exitNormal(2., 3., 4.);
      SurfaceHitView<Precision> hit{&exitNormal}, flag;
      VECGEOM_ASSERT(solid->Inside(point) == EInside::kSurface);
      VECGEOM_ASSERT(solid->DistanceToIn(point, outward) == kInfLength);
      VECGEOM_ASSERT(solid->DistanceToOut(point, outward) == 0.);
      VECGEOM_ASSERT(solid->DistanceToOut(point, outward, kInfLength, &hit) == 0.);
      VECGEOM_ASSERT(solid->DistanceToOut(point, outward, kInfLength, &flag) == 0.);
      VECGEOM_ASSERT(hit.fLeftBehind && flag.fLeftBehind && ApproxEqual(exitNormal, capNormal));
      const Vec_t inside       = center - 2. * kTolerance * capNormal;
      const Precision expected = (sign * data.fDz - inside.z()) / outward.z();
      VECGEOM_ASSERT(std::abs(solid->DistanceToOut(inside, outward) - expected) < 1.e-12);
      const Vec_t inward       = Vec_t(.6, .8, -sign * 1.e-8).Unit();
      const Precision nextExit = solid->DistanceToOut(point, inward);
      VECGEOM_ASSERT(nextExit > kTolerance);
      VECGEOM_ASSERT(solid->Inside(point + nextExit * inward) == EInside::kSurface);
#ifndef VECGEOM_NO_WRONGSIDE_CONV
      exitNormal = Vec_t(2., 3., 4.);
      hit.SetLeftBehind(true);
      VECGEOM_ASSERT(solid->DistanceToOut(center + 32. * kTolerance * capNormal, outward, kInfLength, &hit) < 0.);
      VECGEOM_ASSERT(!hit.fLeftBehind && exitNormal == Vec_t(2., 3., 4.));
#endif
    }
  }
  VECGEOM_ASSERT(contractTwisted->DistanceToOut(Vec_t(-1.18791132506324, -2.0788145383257048, -5.00000000025),
                                                Vec_t(0., -1., -1.e-8)) == 0.);

  // Check every twisted patch's edges/corners, together with roots clearly
  // outside its finite bounds. Tolerant edge acceptance must not admit an
  // intersection with an extended face. Entry exercises the full root filter.
  for (int face = 0; face < 4; ++face) {
    const int next = (face + 1) % 4;
    for (Precision v : {-0.01, 0., 0.1, 0.5, 0.9, 1., 1.01}) {
      for (Precision u : {-0.01, 0., 0.5, 1., 1.01}) {
        const auto &vertices     = rotatedData.fVertices;
        const Vec_t point        = (1. - v) * ((1. - u) * vertices[face] + u * vertices[next]) +
                                   v * ((1. - u) * vertices[face + 4] + u * vertices[next + 4]);
        const Vec_t normal       = rotatedData.fSurf[face].EvaluateGradient(point).Unit();
        const Precision distance = GenTrapImplementation::DistanceToSurf(rotatedData, point + 0.01 * normal, -normal,
                                                                         face, false, Precision(0.), Precision(0.02));
        if (u >= 0. && u <= 1. && v >= 0. && v <= 1.)
          VECGEOM_ASSERT(ApproxEqual<Precision>(distance, 0.01));
        else
          VECGEOM_ASSERT(distance == InfinityLength<Precision>());
      }
    }
  }

  // Planar
  Precision verticesx1[8] = {-3, -3, 3, 3, -2, -2, 2, 2};
  Precision verticesy1[8] = {-3, 3, 3, -3, -2, 2, 2, -2};
  // Twisted
  Precision verticesx2[8] = {-3, -3, 3, 3, -2, -2, 2, 2};
  Precision verticesy2[8] = {-3, 3, 3, -3, -1.9, 2, 2, -2};

  // Partial twist with one planar lateral and an adjacent face twisted by
  // almost 88 degrees.
  Precision verticesx3[8] = {-3., -3., 3., 3., -2., -2., -1.8, 3.};
  Precision verticesy3[8] = {-3., 3., 3., -3., -2., 0., 5., -3.};

  SimpleGenTrap trap1("planar_trap", verticesx1, verticesy1, 5);
  SimpleGenTrap trap2("twisted_trap", verticesx2, verticesy2, 5);
  SimpleGenTrap trap3("partial_heavy_twist_trap", verticesx3, verticesy3, 5);

  // A planar lateral remains a global supporting plane even when adjacent
  // laterals are heavily twisted. Convex bottom/top sections put all endpoint
  // vertices behind the plane; linear interpolation preserves that sign at
  // every intermediate z section.
  auto const &partial = trap3.GetUnplacedVolume()->GetStruct();
  VECGEOM_ASSERT(!partial.IsTwisted(0));
  VECGEOM_ASSERT(partial.IsTwisted(1) && partial.IsTwisted(2) && partial.IsTwisted(3));
  VECGEOM_ASSERT(Abs(partial.GetTwist(1)) > 85. * kDegToRad);
  const Vec_t planarHit(-2.5, -0.5, 0.);
  const Vec_t planarNormal = partial.fSurf[0].GetPlaneNormal();
  for (auto const &vertex : partial.fVertices)
    VECGEOM_ASSERT(planarNormal.Dot(vertex - planarHit) <= kTolerance);

  Vec_t hitNormal;
  SurfaceHitView<Precision> hitInfo;
  hitInfo.fNormal       = &hitNormal;
  Precision hitDistance = trap3.DistanceToOut(planarHit - 0.25 * planarNormal, planarNormal, kInfLength, &hitInfo);
  VECGEOM_ASSERT(ApproxEqual<Precision>(hitDistance, 0.25));
  VECGEOM_ASSERT(hitInfo.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(hitNormal, planarNormal));

  const Vec_t twistedHit(-0.95, 2.75, 0.);
  const Vec_t twistedNormal = partial.fSurf[1].EvaluateGradient(twistedHit).Unit();
  hitNormal                 = Vec_t(123., 456., 789.);
  hitDistance = trap3.DistanceToOut(twistedHit - 0.25 * twistedNormal, twistedNormal, kInfLength, &hitInfo);
  VECGEOM_ASSERT(ApproxEqual<Precision>(hitDistance, 0.25));
  VECGEOM_ASSERT(!hitInfo.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(hitNormal, twistedNormal));

  // A fully degenerated lateral is omitted from the planar helper, so helper
  // facet indices no longer match GenericTrap face indices. The exit normal
  // must come directly from the helper facet selected by its minimization.
  Precision degeneratedX[8] = {-1., -1., 1., 1., -1., -1., 1., 1.};
  Precision degeneratedY[8] = {-1., -1., 1., -1., -1., -1., 1., -1.};
  SimpleGenTrap degeneratedTrap("degenerated_planar_trap", degeneratedX, degeneratedY, 5.);
  auto const *helper = degeneratedTrap.GetUnplacedVolume()->GetStruct().fTslHelper;
  VECGEOM_ASSERT(helper != nullptr && helper->GetNfacets() == 3);
  for (size_t face = 0; face < helper->GetNfacets(); ++face) {
    auto const &facet = helper->GetFacet(face);
    Vec_t facePoint(0.);
    for (auto const &vertex : facet.fVertices)
      facePoint += vertex;
    facePoint *= 0.25;
    const Vec_t expectedNormal = facet.GetNormal();
    hitNormal                  = Vec_t(123., 456., 789.);
    hitDistance =
        degeneratedTrap.DistanceToOut(facePoint - 0.25 * expectedNormal, expectedNormal, kInfLength, &hitInfo);
    VECGEOM_ASSERT(ApproxEqual<Precision>(hitDistance, 0.25));
    VECGEOM_ASSERT(hitInfo.fLeftBehind);
    VECGEOM_ASSERT(ApproxEqual(hitNormal, expectedNormal));
  }

  // Extreme flares have genuine lateral exits below an absolute angular
  // cutoff. The nearly horizontal rays must reach that side, not a cap
  // placeholder obtained by regularizing the vanishing Z direction.
  Precision flaredX[8] = {-1., -1., 1., 1., -1.e10, -1.e10, 1.e10, 1.e10};
  Precision flaredY[8] = {-1., 1., 1., -1., -1.e10, 1.e10, 1.e10, -1.e10};
  SimpleGenTrap flaredTrap("flared_planar_trap", flaredX, flaredY, 1.);
  for (Vec_t const &ray :
       {Vec_t(1., 0., 0.), Vec_t(-1., 0., -0.), Vec_t(0., 1., 0.), Vec_t(0., -1., -0.), Vec_t(1., 0., 1.e-40),
        Vec_t(1., 0., -1.e-40), Vec_t(1., 0., 1.e-300), Vec_t(1., 0., -1.e-300)}) {
    hitInfo.fLeftBehind = true;
    hitNormal           = Vec_t(123., 456., 789.);
    hitDistance         = flaredTrap.DistanceToOut(Vec_t(0.), ray, kInfLength, &hitInfo);
    VECGEOM_ASSERT(hitDistance == flaredTrap.DistanceToOut(Vec_t(0.), ray));
    VECGEOM_ASSERT(ApproxEqual<Precision>(hitDistance, 0.5 * (1. + 1.e10)));
    VECGEOM_ASSERT(hitInfo.fLeftBehind);
    for (auto const &vertex : flaredTrap.GetUnplacedVolume()->GetStruct().fVertices)
      VECGEOM_ASSERT(hitNormal.Dot(vertex - hitDistance * ray) <= kTolerance);
  }

  // Vary the flare and ray tilt on both sides of the old angular cutoff.
  // At fixed z the cross section is a square with linearly varying half-width;
  // its unnormalized half-space equations give an independent exit distance.
  for (Precision radius : {1.e8, 1.e10, 1.e12}) {
    for (Precision dz : {1., 2., 10.}) {
      Precision x[8] = {-1., -1., 1., 1., -radius, -radius, radius, radius};
      Precision y[8] = {-1., 1., 1., -1., -radius, radius, radius, -radius};
      SimpleGenTrap variedTrap("varied_flared_trap", x, y, dz);
      const Precision slope = (radius - 1.) / (2. * dz);
      for (Precision z : {-0.75 * dz, 0., 0.75 * dz}) {
        const Precision halfWidth = 1. + slope * (z + dz);
        for (Precision tilt : {-2., -0.5, 0., 0.5, 2.}) {
          const Vec_t ray         = Vec_t(1., 0., tilt / slope).Unit();
          const Precision outward = ray.x() - slope * ray.z();
          Precision expected      = ray.z() == 0. ? kInfLength : (CopySign(dz, ray.z()) - z) / ray.z();
          if (outward > 0.) expected = Min(expected, halfWidth / outward);
          const Vec_t start(0., 0., z);
          hitDistance = variedTrap.DistanceToOut(start, ray, kInfLength, &hitInfo);
          VECGEOM_ASSERT(ApproxEqual<Precision>(hitDistance, expected));
          VECGEOM_ASSERT(hitDistance == variedTrap.DistanceToOut(start, ray));
          if (hitInfo.fLeftBehind)
            for (auto const &vertex : variedTrap.GetUnplacedVolume()->GetStruct().fVertices)
              VECGEOM_ASSERT(hitNormal.Dot(vertex - start - hitDistance * ray) <= kTolerance);
        }
      }
    }
  }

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

  // Check the implicit-gradient fast path against independent patch tangents,
  // including incident-face averages along heavily twisted lateral edges.
  for (auto const *trap : {&trap2, &trap3}) {
    auto const &vertices = trap->GetUnplacedVolume()->GetStruct().fVertices;
    for (int face = 0; face < 4; ++face) {
      const int next = (face + 1) % 4;
      for (Precision v : {0.125, 0.5, 0.875}) {
        for (Precision u : {0.125, 0.5, 0.875}) {
          const Vec_t point = (1. - v) * ((1. - u) * vertices[face] + u * vertices[next]) +
                              v * ((1. - u) * vertices[face + 4] + u * vertices[next + 4]);
          const Vec_t along =
              -(1. - v) * (vertices[next] - vertices[face]) - v * (vertices[next + 4] - vertices[face + 4]);
          const Vec_t up = (1. - u) * (vertices[face + 4] - vertices[face]) + u * (vertices[next + 4] - vertices[next]);
          VECGEOM_ASSERT(trap->Normal(point, normal));
          VECGEOM_ASSERT(ApproxEqual(normal, along.Cross(up).Unit()));
        }
        const Vec_t edge = (1. - v) * vertices[face] + v * vertices[face + 4];
        Vec_t expected(0.);
        for (int incident : {(face + 3) % 4, face}) {
          Vec_t faceNormal;
          Precision uRecovered, vRecovered;
          GenTrapImplementation::UNormal(trap->GetUnplacedVolume()->GetStruct(), edge, incident, faceNormal, uRecovered,
                                         vRecovered);
          expected += faceNormal.Unit();
        }
        VECGEOM_ASSERT(trap->Normal(edge, normal));
        VECGEOM_ASSERT(ApproxEqual(normal, expected.Unit()));
      }
    }
  }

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
#ifndef VECGEOM_NO_WRONGSIDE_CONV
  Dist = trap1.DistanceToOut(pbig, Vec_t(0., -1., 0.));
  VECGEOM_ASSERT(Dist < 0.);
#endif

  // This numerically tangent ray has a roundoff-sized outward projection.
  // A tolerance-limited zero or the next cap is permitted, but not a backward
  // root or an entry/exit pair that both return zero.
  const Vec_t planarSurface(2.1040804228580199, -2.5202331318722297, -0.20233131872229571);
  const Vec_t planarTangent(-0.55579022073045681, 0.082719688327710497, 0.82719688327710506);
  const Precision planarCapDistance = (5. - planarSurface.z()) / planarTangent.z();
  Dist                              = trap1.DistanceToOut(planarSurface, planarTangent);
  VECGEOM_ASSERT(Dist >= 0. && (Dist == 0. || ApproxEqual<Precision>(Dist, planarCapDistance)));
  VECGEOM_ASSERT(trap1.Inside(planarSurface + Dist * planarTangent) == kSurface);
  VECGEOM_ASSERT(Dist > kTolerance || trap1.DistanceToIn(planarSurface, planarTangent) > kTolerance);

  // An exactly tangent direction, with no rounded normal projection, advances
  // along the x side to the y side rather than inventing a zero crossing.
  VECGEOM_ASSERT(ApproxEqual<Precision>(trap1.DistanceToOut(Vec_t(2.5, 0., 0.), Vec_t(0., 1., 0.)), 2.5));

  // A horizontal ray on a cap continues to a lateral, not a zero cap root.
  for (Precision z : {-5., 5.}) {
    hitDistance = trap1.DistanceToOut(Vec_t(0., 0., z), Vec_t(1., 0., 0.), kInfLength, &hitInfo);
    VECGEOM_ASSERT(ApproxEqual<Precision>(hitDistance, 2.5 - 0.1 * z));
    VECGEOM_ASSERT(hitDistance == trap1.DistanceToOut(Vec_t(0., 0., z), Vec_t(1., 0., 0.)));
    VECGEOM_ASSERT(hitInfo.fLeftBehind);
    VECGEOM_ASSERT(ApproxEqual(hitNormal, trap1.GetUnplacedVolume()->GetStruct().fSurf[2].GetPlaneNormal()));
  }

  // From strictly inside a long, thin rotated section, even a projection
  // dominated by cancellation can be the first exit; use its positive sign.
  {
    const Precision c = std::sqrt(0.5);
    Precision x[8], y[8];
    for (int i = 0; i < 8; ++i) {
      const Precision u = (i % 4 < 2) ? -1.e5 : 1.e5;
      const Precision v = (i % 4 == 0 || i % 4 == 3) ? -1.e-5 : 1.e-5;
      x[i]              = c * (u - v);
      y[i]              = c * (u + v);
    }
    SimpleGenTrap thinTrap("thin_rotated_planar_trap", x, y, 1.);
    const Vec_t ray = Vec_t(c * (1. - 7.e-10), c * (1. + 7.e-10), 0.).Unit();
    hitDistance     = thinTrap.DistanceToOut(Vec_t(0.), ray, kInfLength, &hitInfo);
    VECGEOM_ASSERT(hitDistance > 0. && hitDistance < 0.5e5);
    VECGEOM_ASSERT(hitDistance == thinTrap.DistanceToOut(Vec_t(0.), ray));
    VECGEOM_ASSERT(thinTrap.Inside(hitDistance * ray) == kSurface);
    VECGEOM_ASSERT(hitInfo.fLeftBehind);
  }

  // Tolerated outside offsets still exit at zero, even when division by a
  // shallow outward projection would produce a large backward plane root.
  const Vec_t sidePoint(2.5, 0., 0.);
  const Vec_t sideNormal = trap1.GetUnplacedVolume()->GetStruct().fSurf[2].GetPlaneNormal();
  for (Precision offset : {0., 0.25 * kTolerance, 4. * kTolerance}) {
#ifdef VECGEOM_NO_WRONGSIDE_CONV
    if (offset > kTolerance) continue; // Wrong-side queries have no signed contract in this configuration.
#endif
    const Vec_t start = sidePoint + offset * sideNormal;
    for (Precision tilt : {3.e-10, 2.e-9, 1.}) {
      const Vec_t ray = Vec_t(tilt, 1., 0.).Unit();
      hitNormal       = Vec_t(123., 456., 789.);
      hitDistance     = trap1.DistanceToOut(start, ray, kInfLength, &hitInfo);
      VECGEOM_ASSERT(hitDistance == trap1.DistanceToOut(start, ray));
      if (offset < kTolerance) {
        VECGEOM_ASSERT(hitDistance == 0.);
        VECGEOM_ASSERT(hitInfo.fLeftBehind);
        VECGEOM_ASSERT(ApproxEqual(hitNormal, sideNormal));
      } else {
        VECGEOM_ASSERT(hitDistance < 0.);
        VECGEOM_ASSERT(!hitInfo.fLeftBehind);
        VECGEOM_ASSERT(hitNormal == Vec_t(123., 456., 789.));
      }
    }
  }

#ifndef VECGEOM_NO_WRONGSIDE_CONV
  // An inside entry query tangent to a lateral must retain the wrong-side result.
  const Vec_t planarInside(-0.42567816636429079, -0.96656729380353257, -0.14641340116614998);
  const Vec_t planarEntryTangent(-0.086151990442447549, -0.50036116322966739, 0.8615199016124111);
  VECGEOM_ASSERT(trap1.DistanceToIn(planarInside, planarEntryTangent) < 0.);
#endif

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
  VECGEOM_ASSERT(Abs(emecTrap.DistanceToIn(twistedFacePoint, shallowTwistedIn)) < kTolerance);
  const Vec_t otherTwistedFacePoint(-17.365461266498642, 1628.1641876132583, 5.5948444766663776);
  const Vec_t shallowTwistedOut(0.66242373024926748, 0.52547883807656715, -0.53391646569135387);
  VECGEOM_ASSERT(Abs(emecTrap.DistanceToOut(otherTwistedFacePoint, shallowTwistedOut)) < kTolerance);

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

  // Regression: a planar (uniformly-scaled, untwisted) frustum whose input
  // vertices need clockwise reordering must still report the correct
  // lateral face normal. GenTrapStruct::Initialize used to compute fT/fMidXY
  // (and everything FillVerticesAtZ-derived, including the bounding-box
  // pre-cull used by NormalKernel) *before* reordering non-clockwise input
  // vertices, while fSurf (via ComputeTwistedFaces, called after reorder)
  // used the corrected order. The two ended up indexed against different
  // vertex orderings for the same face index, so NormalKernel's primary
  // face-matching loop silently checked the wrong plane against the right
  // bounding box (and vice versa) for every face, always missing, and fell
  // through to picking the geometrically nearest edge by projection instead
  // (right edge) while still reading its normal from the mismatched fSurf
  // (wrong face) -- returning an adjacent face's normal.
  {
    // Bottom is double the top, same aspect ratio and center: a genuine
    // (non-twisted) frustum, and given here in a winding that
    // GenTrapStruct::Initialize must reorder to clockwise.
    constexpr Precision vx[8] = {-40., 40., 40., -40., -20., 20., 20., -20.};
    constexpr Precision vy[8] = {-30., -30., 30., 30., -15., -15., 15., 15.};
    SimpleGenTrap wedge("planar_reordered_trap", vx, vy, 80.);
    VECGEOM_ASSERT(wedge.GetUnplacedVolume()->IsPlanar());

    const Vec_t p(-5.7841484619143824, -25.415278554081816, -31.096304576872672);
    Vec_t normal;
    const bool valid = wedge.Normal(p, normal);
    VECGEOM_ASSERT(valid);
    VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., -0.99563422605928820, 0.093340708693058272)));
  }

  // Regression: a ray tangent to a twisted face and curving inward (LHC
  // arb8_twisted2_v4x4) must not both enter and exit at zero distance.
  {
    constexpr Precision vx[8] = {-5.73235763683136, -8.28939979213252, -24.6960926337979, -20.404204027856,
                                 8.34431726699963,  5.78146812870252,  20.404204027856,   24.6960926337979};
    constexpr Precision vy[8] = {634.784381049799, 634.784381049799, 2033.85006896001, 2033.85006896001,
                                 639.46741836236,  639.46741836236,  2033.85006896001, 2033.85006896001};
    SimpleGenTrap twisted("twisted_tangent", vx, vy, 14.1666666666667);
    const Vec_t p(-2.7268697026841489, 1402.9240662517275, -0.89671219132341662);
    const Vec_t dir(0.73813453341566948, 0.050117719285766721, 0.67278943570245264);
    VECGEOM_ASSERT(twisted.Inside(p) == vecgeom::EInside::kSurface);
    VECGEOM_ASSERT(twisted.DistanceToIn(p, dir) > 0. || twisted.DistanceToOut(p, dir) > 0.);

    // Edge start between a planar and a twisted face, leaving through the
    // planar one: entering the twisted face band is not an entry.
    const Vec_t pedge(3.5551069874425605, 637.87414089007359, 4.5270121642993075);
    const Vec_t dedge(-0.34042091716765249, -0.7197112968431445, 0.60508614952839035);
    VECGEOM_ASSERT(twisted.DistanceToOut(pedge, dedge) <= kTolerance);
    VECGEOM_ASSERT(twisted.DistanceToIn(pedge, dedge) > kTolerance);
  }

  return true;
}

// The ray's own parabola decides on a twisted face, not the normal at the start.
void TestTwistedBandStarts()
{
  using namespace vecgeom;
  using Vec                 = Vector3D<Precision>;
  const Precision twistX[8] = {-3., -2.5, 3., 2.5, -2., -2., 2., 2.};
  const Precision twistY[8] = {-2.5, 3., 2.5, -3., -2., 2., 2., -2.};
  SimpleGenTrap twisted("twisted", twistX, twistY, 5.);

  // Tilted inward, but the face curves away below the band: an exit at once and no entry.
  const Vec graze(-1.5543326359837599, -2.088928494444688, 3.4426574425659826);
  const Vec grazeDir(-0.99983147574179643, 0.018326721496808002, -0.0010730308291370966);
  assert(twisted.Inside(graze) == EInside::kSurface);
  assert(twisted.DistanceToOut(graze, grazeDir) < kTolerance);
  assert(twisted.DistanceToIn(graze, grazeDir) > kTolerance);

  // A shallow ray from the cap band leaves through that cap, not through a lateral face far away.
  const Vec capStart(-1.18791132506324, -2.0788145383257048, -4.99999999975);
  const Vec capDir(0., 1., -5.0000000000000003e-10);
  const Precision capExit = twisted.DistanceToOut(capStart, capDir);
  assert(twisted.Inside(capStart + capExit * capDir) == EInside::kSurface);
  assert(capExit < 1.);

  // A concave section at mid height: this band start is on the extension of face 0, in material.
  const Precision concaveX[8] = {5., 2., 0., -3., -4., 1., 4., 5.}, concaveY[8] = {1., -3., -5., -2., -3., 1., 0., -3.};
  SimpleGenTrap concave("concave_section", concaveX, concaveY, 5.);
  assert(ApproxEqual<Precision>(concave.DistanceToOut(Vec(13. / 8., -9. / 4., -5. / 2.), Vec(1., 0., 0.)), 1. / 56.));

  // A cap band start beyond a lateral face, moving away with a tiny z: the cap root behind it is no entry.
  const Precision emecX[8] = {0.896627857949204, -0.948748880854048, -1.63491584809173, 1.46457499108,
                              -5.65714565287452, -7.50463942638245,  -23.6312418315791, -20.52483214};
  const Precision emecY[8] = {613.710713143274, 613.710713143274, 2000.80727630046, 2000.80727630046,
                              616.052,          616.052,          2008.46,          2008.46};
  SimpleGenTrap emec("emec_cap_band", emecX, emecY, 7.083333333333333);
  assert(emec.DistanceToIn(Vec(-0.0217006650278937, 2000.80727631046, -7.08333333333329), Vec(0., 1., 1.e-16)) >= 0.);

  // A sliding ray reaches the edge of a planar and a twisted face, leaving the twisted one: exit 0 and no entry.
  const Precision heavyX[8] = {-3., -3., 3., 3., -2., -2., -1.8, 3.}, heavyY[8] = {-3., 3., 3., -3., -2., 0., 5., -3.};
  SimpleGenTrap heavy("edge_arrival", heavyX, heavyY, 5.);
  const Vec slide(-2.1299127489790322, -0.93658577892216477, 3.700872512722146);
  const Vec slideDir(9.9503719020998931e-10, -1., -9.9503719020998924e-11);
  const Vec arrival = slide + heavy.DistanceToOut(slide, slideDir) * slideDir;
  assert(heavy.Inside(arrival) == EInside::kSurface);
  assert(heavy.DistanceToOut(arrival, slideDir) < kTolerance);
  assert(heavy.DistanceToIn(arrival, slideDir) > kTolerance);

  // A dip at the edge of the band: exit and entry take the same decision, so they are not both zero.
  const Precision mixedX[8] = {-3., -3., 3., 3., -3., -3., 3., 2.}, mixedY[8] = {-3., 3., 3., -3., -3., 3., 3., -2.};
  SimpleGenTrap mixed("band_edge_dip", mixedX, mixedY, 5.);
  const Vec dip(2.9963358291649791, 2.1106883910731229, -4.7538004332437067);
  const Vec dipDir(0.014941582442326384, 4.1197378002451381e-09, -0.99988836832624428);
  assert(mixed.DistanceToOut(dip, dipDir) > kTolerance || mixed.DistanceToIn(dip, dipDir) > kTolerance);

  // A corner start past two planar faces, moving into both, one very shallowly: the ray is in material at once.
  const Vec corner(-3. + .5 * kTolerance, 3. - .5 * kTolerance, 0.);
  assert(mixed.Inside(corner) == EInside::kSurface);
  assert(mixed.DistanceToIn(corner, Vec(.1, -.5 * kTolerance, 1.).Unit()) == 0.);

  // Tangent at the start, on a face curving away: the ray is in material at once.
  const Precision x[8] = {-3.,
                          -3.,
                          3.,
                          3.,
                          -3. * std::cos(.9) + 5. * std::sin(.9),
                          -3. * std::cos(.9) - 5. * std::sin(.9),
                          3. * std::cos(.9) - 5. * std::sin(.9),
                          3. * std::cos(.9) + 5. * std::sin(.9)};
  const Precision y[8] = {-5.,
                          5.,
                          5.,
                          -5.,
                          -3. * std::sin(.9) - 5. * std::cos(.9),
                          -3. * std::sin(.9) + 5. * std::cos(.9),
                          3. * std::sin(.9) + 5. * std::cos(.9),
                          3. * std::sin(.9) - 5. * std::cos(.9)};
  SimpleGenTrap rotated("rotated", x, y, 7.);
  const Vec tangent(0.27433675387549428, 3.7139865163763766, 5.5497359954943484);
  const Vec tangentDir(0., 0.10175130267515199, -0.99480986746408473);
  assert(rotated.Inside(tangent) == EInside::kSurface);
  assert(rotated.DistanceToIn(tangent, tangentDir) == 0.);
  assert(rotated.DistanceToOut(tangent, tangentDir) > 1.);
}

int main(int argc, char *argv[])
{
  using namespace vecgeom;
  // The mixed planar/twisted cutter from subtraction_arb8_planarcut. A shallow
  // entry must survive rounding in the bounding-box approach point.
  const Precision cutterX[8] = {32.16, 6.025, -6.025, -32.16, 12., 12., -12., -12.};
  const Precision cutterY[8] = {42., -42., -42., 42., -18.000000000000005, -42., -42., -17.999999999999996};
  SimpleGenTrap cutter("boolean_cutter", cutterX, cutterY, 76.751);
  const Vector3D<Precision> direction(0., 1.e-8, -1.);
  for (Precision offset : {2. * kTolerance, 32. * kTolerance}) {
    const Vector3D<Precision> point(1.9888848393947463, -42. - offset, 50.934740397239381);
    const Precision expected = -(point.y() + 42.) / direction.y();
    const Precision distance = cutter.DistanceToIn(point, direction);
    VECGEOM_ASSERT(distance >= 0. && distance < kInfLength);
    VECGEOM_ASSERT(Abs((distance - expected) * direction.y()) < kTolerance);
    // The opposite ray has no forward crossing of this finite face.
    VECGEOM_ASSERT(cutter.DistanceToIn(point, -direction) == kInfLength);
  }

  // Twisted EMEC absorber, planar outer face at y = 2033.8526711998. A start
  // pushed into the solid by the navigator boundary push is inside beyond the
  // kTolerance band; one within the band must enter at once.
  const Precision absorberX[8] = {7.99756590366123,  5.47694531302481,  20.2404602561651,  24.4808466651534,
                                  -5.52619769127065, -8.05255557122508, -24.4808466651534, -20.2404602561651};
  const Precision absorberY[8] = {630.101343737238, 630.101343737238, 2033.8526711998, 2033.8526711998,
                                  634.784381049799, 634.784381049799, 2033.8526711998, 2033.8526711998};
  SimpleGenTrap absorber("emec_absorber", absorberX, absorberY, 14.1666666666667);
  const Vector3D<Precision> entering(0.69339979313604805, -0.4898807167344893, 0.52840667127751972);
  const Vector3D<Precision> pushedPoint(-2.5366860493734293, 2033.8526711949012, 2.1393047346182357);
  VECGEOM_ASSERT(absorber.Inside(pushedPoint) == kInside);
#ifndef VECGEOM_NO_WRONGSIDE_CONV
  VECGEOM_ASSERT(absorber.DistanceToIn(pushedPoint, entering) == -1.);
#else
  VECGEOM_ASSERT(absorber.DistanceToIn(pushedPoint, entering) == 0.);
#endif
  const Vector3D<Precision> bandPoint(-2.5366860493734293, 2033.8526711998 - 0.5 * kTolerance, 2.1393047346182357);
  VECGEOM_ASSERT(absorber.Inside(bandPoint) == kSurface);
  VECGEOM_ASSERT(absorber.DistanceToIn(bandPoint, entering) == 0.);
  VECGEOM_ASSERT(absorber.DistanceToIn(bandPoint, -entering) > kTolerance);

  // Planar GenTrap (ALICE union operand): a shallow ray starting within the
  // band of the bottom cap and moving down reaches the slanted lateral face
  // long before it leaves the band, so it must enter there.
  const Precision planarX[8] = {0.9, 0.9, 8.9, 8.9, -8.9, -8.9, -0.9, -0.9};
  const Precision planarY[8] = {-456.10000610351562, 456.10000610351562, 456.10000610351562, -456.10000610351562,
                                -456.10000610351562, 456.10000610351562, 456.10000610351562, -456.10000610351562};
  SimpleGenTrap planarTrap("planar_cap_band", planarX, planarY, 23.5);
  const Vector3D<Precision> capBandPoint(8.900000511834401, 0., -23.499999999205784);
  const Vector3D<Precision> shallowDown(-1., 0., -1.e-8);
  VECGEOM_ASSERT(planarTrap.Inside(capBandPoint) == kOutside);
  const Precision capBandEntry = planarTrap.DistanceToIn(capBandPoint, shallowDown);
  VECGEOM_ASSERT(capBandEntry > 0. && capBandEntry < 1.e-6);

  // Planar GenTrap (ATLAS ITkStrip hybrid PCB): a start within the band of the
  // bottom cap, laterally inside and leaving through the cap, has no entry. The
  // slab entry bound lies behind the start and is not a distance.
  const Precision pcbX[8] = {-12.25, -7.25, -7.25, -12.25, -12.25, -7.25, -7.25, -12.25};
  const Precision pcbY[8] = {48.725, 48.725, 25.525, 30.525, 48.725, 48.725, 25.525, 30.525};
  SimpleGenTrap pcb("itk_hybrid_pcb", pcbX, pcbY, 0.308);
  const Vector3D<Precision> pcbCapPoint(-7.571427790179704, 30.555800321395157, -0.30799999999996236);
  const Vector3D<Precision> pcbLeaving(0.624890247538633, 0.18829896745386987, -0.7576646206514548);
  VECGEOM_ASSERT(pcb.Inside(pcbCapPoint) == kSurface);
  VECGEOM_ASSERT(pcb.DistanceToIn(pcbCapPoint, pcbLeaving) > kTolerance);
  VECGEOM_ASSERT(pcb.DistanceToOut(pcbCapPoint, pcbLeaving) < kTolerance);
  // Same query on the facet helper used on the device.
  auto const *pcbHelper = pcb.GetUnplacedVolume()->GetStruct().fTslHelper;
  const Precision pcbHelperEntry =
      pcbHelper->DistanceToIn<false, 4>(pcbCapPoint, pcbLeaving, 1. / pcbLeaving.z(), kInfLength);
  VECGEOM_ASSERT(pcbHelperEntry > kTolerance);

  // Planar box-shaped GenTrap (MR review): a start within the top cap band,
  // laterally inside and leaving through the cap at any slope, has no entry on
  // either path, even when its forward cap exit is beyond kTolerance.
  const Precision boxX[8] = {-1., -1., 1., 1., -1., -1., 1., 1.};
  const Precision boxY[8] = {-1., 1., 1., -1., -1., 1., 1., -1.};
  SimpleGenTrap capBox("cap_band_box", boxX, boxY, 1.);
  auto const *boxHelper = capBox.GetUnplacedVolume()->GetStruct().fTslHelper;
  const Vector3D<Precision> boxCapPoint(0., 0., 1. - 0.5 * kTolerance);
  VECGEOM_ASSERT(capBox.Inside(boxCapPoint) == kSurface);
  for (Precision slope : {Precision(1.e-3), Precision(0.1), Precision(0.5)}) {
    const Vector3D<Precision> up = Vector3D<Precision>(1., 0., slope).Unit();
    VECGEOM_ASSERT(capBox.DistanceToIn(boxCapPoint, up) == kInfLength);
    const Precision helperEntry = boxHelper->DistanceToIn<false, 4>(boxCapPoint, up, 1. / up.z(), kInfLength);
    VECGEOM_ASSERT(helperEntry == kInfLength);
    // The same start moving down crosses the box: inside, no entry ahead.
    VECGEOM_ASSERT(capBox.DistanceToOut(boxCapPoint, -up) > 1.);
  }

  // Twisted EMEC lead plate: from a surface start nearly tangent to a twisted
  // face, the root just ahead is crossed inward. The exit is the long chord,
  // not a sliver that would make the navigator bounce between plate and glue.
  const Precision leadX[8] = {-5.75715362927484, -7.61311554160151, -23.9253375286047, -20.7959693927138,
                              7.66735359921104,  5.807157617475,    20.7959693927138,  23.9253375286047};
  const Precision leadY[8] = {625.418306424677, 625.418306424677, 2033.8526711998, 2033.8526711998,
                              630.101343737238, 630.101343737238, 2033.8526711998, 2033.8526711998};
  SimpleGenTrap lead("emec_lead", leadX, leadY, 14.1666666666667);
  const Vector3D<Precision> grazing(-0.31599590437993308, -0.90516808336611521, -0.2842838885171336);
  const Vector3D<Precision> leadStart =
      Vector3D<Precision>(5.4879397520021485, 1426.2516084649392, 3.8031665491821514) - 10. * kTolerance * grazing;
  VECGEOM_ASSERT(lead.Inside(leadStart) == kSurface);
  VECGEOM_ASSERT(lead.DistanceToOut(leadStart, grazing) > 1.);

  // Twisted EMEC glue (ATLAS): a near-tangent ray from the face leaves by at
  // most 0.12 kTolerance, then the face curves back across it and the ray goes
  // deep inside. The excursion within the band is a graze: the ray enters at
  // once and its exit is the far side, not the excursion.
  const Precision glueX[8] = {-5.85644479189334, -7.95725670359399, -24.3212552009646, -20.7790414606894,
                              8.01166701837412,  5.90606244385148,  20.7790414606894,  24.3212552009646};
  const Precision glueY[8] = {625.418306424677, 625.418306424677, 2033.85006896001, 2033.85006896001,
                              630.101343737238, 630.101343737238, 2033.85006896001, 2033.85006896001};
  SimpleGenTrap glue("emec_glue", glueX, glueY, 14.1666666666667);
  const Vector3D<Precision> glueDir =
      Vector3D<Precision>(0.21401638345400584, 0.926584595834684, 0.30925389953102189).Unit();
  const Vector3D<Precision> glueStart =
      Vector3D<Precision>(1.8628404787874899, 881.75059451543495, 0.958669010756239) - 1.e-8 * glueDir;
  VECGEOM_ASSERT(glue.Inside(glueStart) == kSurface);
  VECGEOM_ASSERT(glue.Inside(glueStart + 4.e-3 * glueDir) == kInside);
  VECGEOM_ASSERT(glue.DistanceToIn(glueStart, glueDir) == 0.);
  VECGEOM_ASSERT(glue.DistanceToOut(glueStart, glueDir) > 1.);

  // The ray-entry kernel of twisted GenTraps leaves to the general path what it cannot decide like it.
  int entryFailures = 0;
  auto entryCheck   = [&](bool ok, const char *what) {
    if (!ok) std::cout << "ray-entry kernel: " << what << std::endl;
    entryFailures += !ok;
  };
  {
    auto const &entry = absorber.GetUnplacedVolume()->GetStruct();
    Precision distance;
    // Outside the planar outer face beyond the band, crossing it at cos = -5e-10 along the face centre line:
    // as Geant4, any tilt toward the plane enters, here 10 mm ahead.
    const Vector3D<Precision> along = Vector3D<Precision>(-1.5786, 0., 1.).Unit();
    const Vector3D<Precision> flat  = Vector3D<Precision>(along.x(), -5.e-10, along.z()).Unit();
    const Vector3D<Precision> above(15.78, 2033.8526711998 + 5.e-9, -10.);
    entryCheck(GenTrap_Entry<Precision>(entry, above, flat, kInfLength, distance) && Abs(distance - 10.) < 1.e-3,
               "grazing planar entry");
    // Starts far from the solid, where the quadratics lose precision against kTolerance
    entryCheck(!GenTrap_Entry<Precision>(entry, Vector3D<Precision>(0., 20000., 0.), Vector3D<Precision>(0., -1., 0.),
                                         kInfLength, distance),
               "far start decided");
  }
  {
    // A planar lateral face of almost no area gets the normal (0, 0, 1) through z = 0 in GenTrapStruct; a
    // vertical ray onto the top cap must still enter there.
    const Precision lineX[8] = {-10., -10., 10., 10., -11., -9., 10., 10.};
    const Precision lineY[8] = {-10., 10., 0., 0., -9., 11., 5.e-7, -5.e-7};
    SimpleGenTrap lineFace("line_face", lineX, lineY, 10.);
    entryCheck(!lineFace.GetUnplacedVolume()->IsPlanar(), "line_face is planar");
    const Precision capEntry =
        lineFace.DistanceToIn(Vector3D<Precision>(0., 0., 15.), Vector3D<Precision>(0., 0., -1.));
    entryCheck(Abs(capEntry - 5.) < kTolerance, "line_face cap entry");
  }
  {
    // A start within the band of a twisted face and just past its edge with the next twisted face, outside that
    // face by more than twice the band but within the uv slack of InSurfLimits: the general path's band rules apply.
    const Precision twX[8] = {-30., -30., 30., 30., -25., -35., 20., 35.};
    const Precision twY[8] = {-40., 40., 40., -40., -30., 25., 35., -25.};
    SimpleGenTrap allTwisted("all_twisted", twX, twY, 20.);
    auto const &st    = allTwisted.GetUnplacedVolume()->GetStruct();
    auto const &entry = st.fEntry;
    entryCheck(entry.nt == 4, "all_twisted has four twisted faces");
    auto f    = [&](int i, Vector3D<Precision> const &q) { return st.fSurf[entry.twface[i]].Evaluate(q); };
    auto grad = [&](int i, Vector3D<Precision> const &q) { return st.fSurf[entry.twface[i]].EvaluateGradient(q); };
    // the shared edge of faces 0 and 1 is the generator through vertices 1 and 5; its middle, then 5e-8 beyond it
    // on face 0, and 5e-10 inside face 0
    const Vector3D<Precision> edge = 0.5 * (st.fVertices[1] + st.fVertices[5]);
    const Vector3D<Precision> n0 = grad(0, edge).Unit(), n1 = grad(1, edge).Unit();
    Vector3D<Precision> beyond = n1 - n1.Dot(n0) * n0;
    beyond.Normalize();
    Vector3D<Precision> q = edge + 5.e-8 * beyond;
    for (int it = 0; it < 4; ++it)
      q -= (f(0, q) / grad(0, q).Mag2()) * grad(0, q);
    const Vector3D<Precision> start  = q - 5.e-10 * n0;
    const Vector3D<Precision> inward = (beyond.Cross(n0).Unit() - 0.1 * n0).Unit();
    Precision distance;
    entryCheck(f(1, start) > 2. * kTolerance, "edge start outside the next face");
    entryCheck(!GenTrap_Entry<Precision>(st, start, inward, kInfLength, distance), "edge start in the band decided");
  }
  entryCheck(alignof(GenTrapStruct<Precision>) == kGenTrapStructAlignment, "GenTrapStruct over-aligned");
  VECGEOM_ASSERT(entryFailures == 0);

  {
    // The ray touches x = 2 + yz/4 at t = 1, stays inside, and exits through z = 2 at t = 3.5.
    const Precision touchX[8] = {-2., -2., 1., 3., -2., -2., 3., 1.};
    const Precision touchY[8] = {-2., 2., 2., -2., -2., 2., 2., -2.};
    SimpleGenTrap touch("concave_double_root", touchX, touchY, 2.);
    const Vector3D<Precision> start(2., -0.6, -0.8), direction(0., 0.6, 0.8);
    auto const &data = touch.GetUnplacedVolume()->GetStruct();
    const Precision faceExit =
        GenTrapImplementation::DistanceToSurf<Precision>(data, start, direction, 2, true, 0., kInfLength);
    VECGEOM_ASSERT(faceExit == kInfLength);
    VECGEOM_ASSERT(Abs(touch.DistanceToOut(start, direction) - 3.5) < kTolerance);
  }

  TestGenTrap();
  TestTwistedBandStarts();
  std::cout << "VecGeom GenTrap passed\n";
  return 0;
}
