// Purpose: Unit tests for scaled-shape normal transformations and exit hits.

#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Scale3D.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/Orb.h"
#include "VecGeom/volumes/ScaledShape.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include "VecGeom/volumes/Tube.h"
#include "ApproxEqual.h"

#include <cmath>

using vecgeom::kInfLength;
using vecgeom::Precision;
using Vec_t = vecgeom::Vector3D<Precision>;

int TestScaledShape()
{
  constexpr Precision sx = 2.;
  constexpr Precision sy = 0.5;
  constexpr Precision sz = 1.5;

  vecgeom::Scale3D scale(sx, sy, sz);
  const Vec_t localNormal = Vec_t(1., 1., 1.).Unit();
  const Vec_t expectedNormal(localNormal.x() / sx, localNormal.y() / sy, localNormal.z() / sz);
  VECGEOM_ASSERT(ApproxEqual(scale.InverseTransformNormal(localNormal), expectedNormal.Unit()));
  VECGEOM_ASSERT(ApproxEqual(scale.TransformNormal(expectedNormal.Unit()), localNormal));
  Vec_t transformed;
  scale.InverseTransformNormal(localNormal, transformed);
  VECGEOM_ASSERT(ApproxEqual(transformed, expectedNormal.Unit()));
  scale.TransformNormal(transformed, transformed);
  VECGEOM_ASSERT(ApproxEqual(transformed, localNormal));
  // Normals remain perpendicular to transformed tangents, also under reflection.
  for (Precision xScale : {sx, -sx}) {
    vecgeom::Scale3D reflectedScale(xScale, sy, sz);
    const Vec_t tangent(1., -1., 0.);
    const Vec_t scaledTangent = reflectedScale.InverseTransform(tangent);
    const Vec_t scaledNormal  = reflectedScale.InverseTransformNormal(localNormal);
    VECGEOM_ASSERT(std::abs(scaledTangent.Dot(scaledNormal)) < 1.e-14);
    VECGEOM_ASSERT(ApproxEqual(reflectedScale.TransformNormal(scaledNormal), localNormal));
  }

  vecgeom::UnplacedOrb orb(5.);
  vecgeom::LogicalVolume orbLogical("scaled-orb-source", &orb);
  auto *placedOrb = orbLogical.Place();
  vecgeom::UnplacedScaledShape scaledOrb(placedOrb, sx, sy, sz);

  const Vec_t localHit = localNormal * 5.;
  const Vec_t hitPoint(sx * localHit.x(), sy * localHit.y(), sz * localHit.z());
  const Vec_t direction            = hitPoint.Unit();
  const Precision expectedDistance = hitPoint.Mag();

  VECGEOM_ASSERT(ApproxEqual<Precision>(scaledOrb.DistanceToOut(Vec_t(0.), direction), expectedDistance));

  Vec_t hitNormal(-1., -1., -1.);
  vecgeom::SurfaceHitView<Precision> hit{&hitNormal};
  VECGEOM_ASSERT(
      ApproxEqual<Precision>(scaledOrb.DistanceToOut(Vec_t(0.), direction, kInfLength, &hit), expectedDistance));
  VECGEOM_ASSERT(hit.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(hitNormal, expectedNormal.Unit()));

  Vec_t standaloneNormal;
  VECGEOM_ASSERT(scaledOrb.Normal(hitPoint, standaloneNormal));
  VECGEOM_ASSERT(ApproxEqual(standaloneNormal, expectedNormal.Unit()));

  vecgeom::SurfaceHitView<Precision> flagOnly;
  VECGEOM_ASSERT(
      ApproxEqual<Precision>(scaledOrb.DistanceToOut(Vec_t(0.), direction, kInfLength, &flagOnly), expectedDistance));
  VECGEOM_ASSERT(flagOnly.fLeftBehind);
  // The constituent's finite surface-miss exit and normal must survive nonuniform scaling.
  const Vec_t missPoint(-.3541561555459895, 2.4698242045112364, 1.1310009494958257);
  const Vec_t missDirection(8.9501422227912772e-11, .050815112874698622, -.9987080776200481);
  const Vec_t missNormal = scale.InverseTransformNormal(scale.Transform(missPoint).Unit());
  VECGEOM_ASSERT(scaledOrb.Inside(missPoint) == vecgeom::EnumInside::kSurface);
  VECGEOM_ASSERT(scaledOrb.DistanceToIn(missPoint, missDirection) == kInfLength);
  VECGEOM_ASSERT(scaledOrb.DistanceToOut(missPoint, missDirection) == 0.);
  VECGEOM_ASSERT(scaledOrb.DistanceToOut(missPoint, missDirection, kInfLength, &hit) == 0.);
  VECGEOM_ASSERT(hit.fLeftBehind && ApproxEqual(hitNormal, missNormal));
  VECGEOM_ASSERT(scaledOrb.DistanceToOut(missPoint, missDirection, kInfLength, &flagOnly) == 0.);
  VECGEOM_ASSERT(flagOnly.fLeftBehind);
  // Surface starts use the constituent's accepted-exit convention.
  for (Precision offset : {-0.1 * vecgeom::kTolerance, 0., 0.1 * vecgeom::kTolerance}) {
    hitNormal                = Vec_t(7., 8., 9.);
    const Vec_t start        = hitPoint + offset * direction;
    const Precision distance = scaledOrb.DistanceToOut(start, direction, kInfLength, &hit);
    VECGEOM_ASSERT(std::abs(distance) < vecgeom::kTolerance);
    VECGEOM_ASSERT(hit.fLeftBehind && ApproxEqual(hitNormal, expectedNormal.Unit()));
  }
  hitNormal = Vec_t(7., 8., 9.);
  hit.SetLeftBehind(true);
  VECGEOM_ASSERT(scaledOrb.DistanceToOut(2. * hitPoint, direction, kInfLength, &hit) < -1.e-3);
  VECGEOM_ASSERT(!hit.fLeftBehind && hitNormal == Vec_t(7., 8., 9.));
  flagOnly.SetLeftBehind(true);
  scaledOrb.DistanceToOut(2. * hitPoint, direction, kInfLength, &flagOnly);
  VECGEOM_ASSERT(!flagOnly.fLeftBehind);

  // Outer placement must rotate the scaled normal, not scale the world normal.
  vecgeom::LogicalVolume scaledLogical("placed-scaled-orb", &scaledOrb);
  vecgeom::Transformation3D placement(3., -4., 7., 20., 30., 40.);
  auto *placedScaled         = scaledLogical.Place(&placement);
  const Vec_t worldStart     = placement.InverseTransform(Vec_t(0.));
  const Vec_t worldDirection = placement.InverseTransformDirection(direction);
  VECGEOM_ASSERT(
      ApproxEqual(placedScaled->PlacedDistanceToOut(worldStart, worldDirection, kInfLength, &hit), expectedDistance));
  VECGEOM_ASSERT(hit.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(hitNormal, placement.InverseTransformDirection(expectedNormal.Unit())));

  vecgeom::UnplacedBox box(5., 7., 9.);
  vecgeom::LogicalVolume boxLogical("scaled-box-source", &box);
  auto *placedBox = boxLogical.Place();
  vecgeom::UnplacedScaledShape reflectedBox(placedBox, -sx, sy, sz);
  const Vec_t negativeX(-1., 0., 0.);
  hitNormal = Vec_t(1., 1., 1.);
  VECGEOM_ASSERT(
      ApproxEqual<Precision>(reflectedBox.DistanceToOut(Vec_t(0.), negativeX, kInfLength, &hit), Precision(10.)));
  VECGEOM_ASSERT(hit.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(hitNormal, negativeX));

  vecgeom::GenericUnplacedTube tube(2., 5., 6., 0., vecgeom::kTwoPi);
  vecgeom::LogicalVolume tubeLogical("scaled-tube-source", &tube);
  auto *placedTube = tubeLogical.Place();
  vecgeom::UnplacedScaledShape scaledTube(placedTube, sx, sy, sz);
  hitNormal = Vec_t(1., 1., 1.);
  VECGEOM_ASSERT(
      ApproxEqual<Precision>(scaledTube.DistanceToOut(Vec_t(6., 0., 0.), negativeX, kInfLength, &hit), Precision(2.)));
  VECGEOM_ASSERT(!hit.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(hitNormal, negativeX));
  // Convexity is not inferred from the whole hollow constituent: its outer
  // wall does support the material, while its inner wall does not.
  const Vec_t positiveX(1., 0., 0.);
  VECGEOM_ASSERT(ApproxEqual(scaledTube.DistanceToOut(Vec_t(6., 0., 0.), positiveX, kInfLength, &hit), Precision(4.)));
  VECGEOM_ASSERT(hit.fLeftBehind && ApproxEqual(hitNormal, positiveX));
  VECGEOM_ASSERT(
      ApproxEqual(scaledTube.DistanceToOut(Vec_t(6., 0., 0.), negativeX, kInfLength, &flagOnly), Precision(2.)));
  VECGEOM_ASSERT(!flagOnly.fLeftBehind);

  return 0;
}

int main()
{
  TestScaledShape();
  return 0;
}
