//
// File:    TestExtruded.cpp
// Purpose: Unit tests for extruded solids
//

// Ensure assertions are compiled in.
#undef NDEBUG

#include "VecGeomTest/SurfaceBandTest.h"
#include "VecGeom/base/Assert.h"
#include "VecGeom/base/RNG.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/Extruded.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeomTest/ApproxEqual.h"
#include "VecGeomTest/TestCaseExtruded.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

namespace {

using vecgeom::kInfLength;
using vecgeom::LogicalVolume;
using vecgeom::PlacedExtruded;
using vecgeom::Precision;
using vecgeom::Transformation3D;
using vecgeom::UnplacedExtruded;
using vecgeom::Vector3D;
using vecgeom::VPlacedVolume;
using vecgeom::XtruSection;
using vecgeom::XtruVertex2;
using vecgeom::test::ApproxEqual;

using Vec_t       = Vector3D<Precision>;
namespace EInside = vecgeom::EInside;

constexpr Precision kInvSqrt2 = Precision(0.70710678118654752440);

const XtruVertex2 kDiamondVertices[] = {{100., 0.}, {0., 100.}, {-100., 0.}, {0., -100.}};
const XtruSection kDiamondSections[] = {{{0., 0., -100.}, 1.}, {{0., 0., 100.}, 1.}};

void CheckNoHit(Precision distance) { VECGEOM_ASSERT(distance >= kInfLength); }

void CheckNormal(UnplacedExtruded const &solid, Vec_t const &point, Vec_t const &expected)
{
  Vec_t normal;
  VECGEOM_ASSERT(solid.Normal(point, normal));
  VECGEOM_ASSERT(ApproxEqual(normal, expected));
  VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
}

void CheckSampledSurface(UnplacedExtruded const &solid, unsigned long seed)
{
  vecgeom::RNG::SeedStream(seed);
  for (int i = 0; i < 256; ++i) {
    const Vec_t point = solid.SamplePointOnSurface();
    VECGEOM_ASSERT(solid.Inside(point) == EInside::kSurface);

    Vec_t normal;
    VECGEOM_ASSERT(solid.Normal(point, normal));
    VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
    VECGEOM_ASSERT(solid.SafetyToIn(point) <= vecgeom::kTolerance);
    VECGEOM_ASSERT(solid.SafetyToOut(point) <= vecgeom::kTolerance);
  }
}

void TestConstructionAndProperties()
{
  UnplacedExtruded solid(4, kDiamondVertices, 2, kDiamondSections);

  VECGEOM_ASSERT(solid.GetType() == vecgeom::ESolidType::extruded);
  VECGEOM_ASSERT(solid.GetEntityType() == "Extruded");
  VECGEOM_ASSERT(solid.memory_size() == sizeof(UnplacedExtruded));
  VECGEOM_ASSERT(solid.GetNVertices() == 4);
  VECGEOM_ASSERT(solid.GetNSections() == 2);
  VECGEOM_ASSERT(solid.GetStruct().GetNSegments() == 1);
  VECGEOM_ASSERT(solid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(solid.GetStruct().IsConvexPolygon());
  VECGEOM_ASSERT(solid.IsConvex());

  const int canonicalVertex[] = {0, 3, 2, 1};
  for (int i = 0; i < 4; ++i) {
    Precision x, y;
    solid.GetVertex(i, x, y);
    VECGEOM_ASSERT(ApproxEqual(x, kDiamondVertices[canonicalVertex[i]].x));
    VECGEOM_ASSERT(ApproxEqual(y, kDiamondVertices[canonicalVertex[i]].y));
  }
  for (int i = 0; i < 2; ++i) {
    const auto section = solid.GetSection(i);
    VECGEOM_ASSERT(ApproxEqual(section.fOrigin, kDiamondSections[i].fOrigin));
    VECGEOM_ASSERT(ApproxEqual(section.fScale, kDiamondSections[i].fScale));
  }

  // Exercise both the first calculation and the cached result.
  VECGEOM_ASSERT(ApproxEqual(solid.Capacity(), Precision(4000000.)));
  VECGEOM_ASSERT(ApproxEqual(solid.Capacity(), Precision(4000000.)));
  const Precision expectedArea = Precision(40000.) + Precision(80000.) * std::sqrt(Precision(2.));
  VECGEOM_ASSERT(ApproxEqual(solid.SurfaceArea(), expectedArea));
  VECGEOM_ASSERT(ApproxEqual(solid.SurfaceArea(), expectedArea));

  Vec_t minExtent, maxExtent, minBBox, maxBBox;
  solid.Extent(minExtent, maxExtent);
  solid.GetBBox(minBBox, maxBBox);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-100., -100., -100.)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(100., 100., 100.)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  std::ostringstream printed;
  solid.Print(printed);
  VECGEOM_ASSERT(printed.str().find("UnplacedExtruded") != std::string::npos);
  std::ostringstream streamed;
  solid.StreamInfo(streamed);
  VECGEOM_ASSERT(streamed.str().find("Solid type: Extruded") != std::string::npos);

  const Precision x[] = {100., 0., -100., 0.};
  const Precision y[] = {0., 100., 0., -100.};
  UnplacedExtruded coordinateSolid(4, x, y, -100., 100.);
  VECGEOM_ASSERT(coordinateSolid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(coordinateSolid.IsConvex());
  VECGEOM_ASSERT(ApproxEqual(coordinateSolid.Capacity(), solid.Capacity()));
  VECGEOM_ASSERT(coordinateSolid.Inside(Vec_t(0., 0., 0.)) == EInside::kInside);

  UnplacedExtruded initialized;
  initialized.Initialize(4, kDiamondVertices, 2, kDiamondSections);
  VECGEOM_ASSERT(initialized.GetNVertices() == 4);
  VECGEOM_ASSERT(initialized.GetNSections() == 2);
  initialized.Extent(minExtent, maxExtent);
  initialized.GetBBox(minBBox, maxBBox);
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  std::unique_ptr<UnplacedExtruded> factorySolid(
      vecgeom::GeoManager::MakeInstance<UnplacedExtruded>(4, kDiamondVertices, 2, kDiamondSections));
  VECGEOM_ASSERT(factorySolid != nullptr);
  VECGEOM_ASSERT(factorySolid->Contains(Vec_t(0., 0., 0.)));
  VECGEOM_ASSERT(ApproxEqual(factorySolid->DistanceToIn(Vec_t(0., 0., 101.), Vec_t(0., 0., -1.)), Precision(1.)));
}

void TestRightPrismNavigation()
{
  UnplacedExtruded solid(4, kDiamondVertices, 2, kDiamondSections);
  const Vec_t center(0., 0., 0.);
  const Vec_t top(0., 0., 100.);
  const Vec_t bottom(0., 0., -100.);
  const Vec_t side(50., 50., 0.);
  const Vec_t sideNormal(kInvSqrt2, kInvSqrt2, 0.);

  VECGEOM_ASSERT(solid.Contains(center));
  VECGEOM_ASSERT(solid.Contains(top));
  VECGEOM_ASSERT(!solid.Contains(Vec_t(51., 51., 0.)));
  VECGEOM_ASSERT(!solid.Contains(Vec_t(0., 0., 101.)));

  VECGEOM_ASSERT(solid.Inside(center) == EInside::kInside);
  VECGEOM_ASSERT(solid.Inside(top) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(bottom) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(side) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(100., 0., 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(50., 50., 100.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(51., 51., 0.)) == EInside::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 101.)) == EInside::kOutside);

  CheckNormal(solid, top, Vec_t(0., 0., 1.));
  CheckNormal(solid, bottom, Vec_t(0., 0., -1.));
  CheckNormal(solid, side, sideNormal);
  CheckNormal(solid, Vec_t(-50., 50., 0.), Vec_t(-kInvSqrt2, kInvSqrt2, 0.));
  CheckNormal(solid, Vec_t(-50., -50., 0.), Vec_t(-kInvSqrt2, -kInvSqrt2, 0.));
  CheckNormal(solid, Vec_t(50., -50., 0.), Vec_t(kInvSqrt2, -kInvSqrt2, 0.));
  Vec_t normal;
  VECGEOM_ASSERT(!solid.Normal(center, normal));

  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToOut(center), Precision(100.) * kInvSqrt2));
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToOut(Vec_t(0., 0., 99.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToIn(Vec_t(0., 0., 101.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToIn(side + sideNormal), Precision(1.)));
  VECGEOM_ASSERT(solid.SafetyToIn(center) < 0.);
  VECGEOM_ASSERT(solid.SafetyToOut(Vec_t(0., 0., 101.)) < 0.);
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToIn(top), Precision(0.)));
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToOut(top), Precision(0.)));

  // Normal incidence through both caps, including signed-zero direction components.
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., 101.), Vec_t(0., 0., -1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., 101.), Vec_t(-0., -0., -1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., -101.), Vec_t(0., -0., 1.)), Precision(1.)));

  // Normal incidence through all four lateral faces.
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(side + sideNormal, -sideNormal), Precision(1.)));
  VECGEOM_ASSERT(
      ApproxEqual(solid.DistanceToIn(Vec_t(-50. - kInvSqrt2, 50. + kInvSqrt2, 0.), Vec_t(kInvSqrt2, -kInvSqrt2, 0.)),
                  Precision(1.)));
  VECGEOM_ASSERT(
      ApproxEqual(solid.DistanceToIn(Vec_t(-50. - kInvSqrt2, -50. - kInvSqrt2, 0.), Vec_t(kInvSqrt2, kInvSqrt2, 0.)),
                  Precision(1.)));
  VECGEOM_ASSERT(
      ApproxEqual(solid.DistanceToIn(Vec_t(50. + kInvSqrt2, -50. - kInvSqrt2, 0.), Vec_t(-kInvSqrt2, kInvSqrt2, 0.)),
                  Precision(1.)));

  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(101., 0., 0.), Vec_t(-1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., 101.), Vec_t(0.6, 0., -0.8)), Precision(1.25)));
  CheckNoHit(solid.DistanceToIn(Vec_t(0., 0., 101.), Vec_t(0., 0., 1.)));
  CheckNoHit(solid.DistanceToIn(Vec_t(101., 0., 101.), Vec_t(-0., -0., -1.)));
  CheckNoHit(solid.DistanceToIn(Vec_t(101., 0., 0.), Vec_t(0., 0., 1.)));
  CheckNoHit(solid.DistanceToIn(side + sideNormal, sideNormal));
  VECGEOM_ASSERT(solid.DistanceToIn(center, Vec_t(0., 0., 1.)) < 0.);

  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(top, Vec_t(0., 0., -1.)), Precision(0.)));
  CheckNoHit(solid.DistanceToIn(top, Vec_t(0., 0., 1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(side, -sideNormal), Precision(0.)));
  CheckNoHit(solid.DistanceToIn(side, sideNormal));

  // A non-zero component remains a valid interval constraint even below the geometry tolerance.
  const Precision shallowComponent = Precision(0.5) * vecgeom::kTolerance;
  const Precision tangentComponent = std::sqrt(Precision(1.) - shallowComponent * shallowComponent);
  const Precision shallowX[]       = {-1., 1., 1., -1.};
  const Precision shallowY[]       = {-1.e10, -1.e10, 1.e10, 1.e10};
  UnplacedExtruded shallowSolid(4, shallowX, shallowY, -1., 1.);
  const Vec_t shallowDirection(-shallowComponent, tangentComponent, 0.);
  VECGEOM_ASSERT(
      ApproxEqual(shallowSolid.DistanceToIn(Vec_t(2., 0., 0.), shallowDirection), Precision(1.) / shallowComponent));

  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(center, Vec_t(0., 0., 1.)), Precision(100.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(center, Vec_t(0., 0., -1.)), Precision(100.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(center, Vec_t(1., 0., 0.)), Precision(100.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(center, Vec_t(-1., 0., 0.)), Precision(100.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(center, sideNormal), Precision(100.) * kInvSqrt2));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(side, -sideNormal), Precision(100.) * std::sqrt(Precision(2.))));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(top, Vec_t(0., 0., 1.)), Precision(0.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(top, Vec_t(0., 0., -1.)), Precision(200.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(side, sideNormal), Precision(0.)));
  VECGEOM_ASSERT(solid.DistanceToOut(Vec_t(0., 0., 101.), Vec_t(0., 0., -1.)) < 0.);

  // A candidate from another plane must not survive a later outside-side rejection.
  for (Precision sx : {Precision(-1.), Precision(1.)}) {
    for (Precision sy : {Precision(-1.), Precision(1.)}) {
      const Vec_t outward(sx * kInvSqrt2, sy * kInvSqrt2, 0.);
      const Vec_t outside = Vec_t(sx * 50., sy * 50., 0.) + outward;
      for (Vec_t direction : {outward, -outward, Vec_t(-outward.y(), outward.x(), -0.), Vec_t(0., 0., 1.)}) {
        Vec_t normal(42.);
        vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
        hit.SetLeftBehind(true);
        flag.SetLeftBehind(true);
        const Precision distance = solid.DistanceToOut(outside, direction, kInfLength, &hit);
        VECGEOM_ASSERT(distance == -vecgeom::kTolerance);
        VECGEOM_ASSERT(distance == solid.DistanceToOut(outside, direction));
        VECGEOM_ASSERT(distance == solid.DistanceToOut(outside, direction, kInfLength, &flag));
        VECGEOM_ASSERT(!hit.fLeftBehind && !flag.fLeftBehind);
        VECGEOM_ASSERT(normal == Vec_t(42.));
      }
    }
  }
  // The two planes at the positive-X vertex tie; retain the first side.
  int hitSide = -1;
  VECGEOM_ASSERT(ApproxEqual(solid.GetStruct().fSxtruHelper.DistanceToOutConvex(center, Vec_t(1., 0., 0.), &hitSide),
                             Precision(100.)));
  VECGEOM_ASSERT(hitSide == 0);

  CheckSampledSurface(solid, 66001);
}

void TestScaledOffsetExtrusion()
{
  const XtruVertex2 vertices[] = {{-2., -1.}, {2., -1.}, {2., 1.}, {-2., 1.}};
  const XtruSection sections[] = {{{-1., 0., -3.}, 1.}, {{1., 0., 3.}, 2.}};
  UnplacedExtruded solid(4, vertices, 2, sections);

  VECGEOM_ASSERT(!solid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(solid.GetStruct().fUseTslSections);
  VECGEOM_ASSERT(solid.GetStruct().IsConvexPolygon());
  VECGEOM_ASSERT(solid.IsConvex());
  VECGEOM_ASSERT(ApproxEqual(solid.Capacity(), Precision(112.)));
  const Precision expectedArea =
      Precision(58.) + Precision(12.) * std::sqrt(Precision(37.)) + Precision(6.) * std::sqrt(Precision(13.));
  VECGEOM_ASSERT(ApproxEqual(solid.SurfaceArea(), expectedArea));

  Vec_t minExtent, maxExtent;
  solid.Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-3., -2., -3.)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(5., 2., 3.)));

  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 0.)) == EInside::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(3., 0., 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 1.5, 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 3.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(3.1, 0., 0.)) == EInside::kOutside);

  const Vec_t rightNormal = Vec_t(3., 0., -2.).Normalized();
  CheckNormal(solid, Vec_t(3., 0., 0.), rightNormal);
  CheckNormal(solid, Vec_t(-3., 0., 0.), Vec_t(-1., 0., 0.));
  CheckNormal(solid, Vec_t(0., 1.5, 0.), Vec_t(0., 6., -1.).Normalized());
  CheckNormal(solid, Vec_t(0., -1.5, 0.), Vec_t(0., -6., -1.).Normalized());
  CheckNormal(solid, Vec_t(0., 0., 3.), Vec_t(0., 0., 1.));
  CheckNormal(solid, Vec_t(0., 0., -3.), Vec_t(0., 0., -1.));

  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToOut(Vec_t(0., 0., 0.)), Precision(9.) / std::sqrt(Precision(37.))));
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToIn(Vec_t(3., 0., 0.) + rightNormal), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., 4.), Vec_t(0., 0., -1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., -4.), Vec_t(0., 0., 1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(3., 0., 0.) + rightNormal, -rightNormal), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)), Precision(3.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(0., 0., 0.), Vec_t(-1., 0., 0.)), Precision(3.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(0., 0., 0.), Vec_t(0., 1., 0.)), Precision(1.5)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.)), Precision(3.)));
  CheckNoHit(solid.DistanceToIn(Vec_t(6., 0., 0.), Vec_t(0., 1., 0.)));

  CheckSampledSurface(solid, 66002);
}

void TestMultiSectionExtrusion()
{
  const XtruVertex2 vertices[] = {{-2., -2.}, {2., -2.}, {2., 2.}, {-2., 2.}};
  const XtruSection sections[] = {
      {{0., 0., -4.}, 1.},
      {{1., 0., 0.}, 0.5},
      {{0., 0., 4.}, 1.},
  };
  UnplacedExtruded solid(4, vertices, 3, sections);

  VECGEOM_ASSERT(!solid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(solid.GetStruct().fUseTslSections);
  VECGEOM_ASSERT(solid.GetStruct().IsConvexPolygon());
  VECGEOM_ASSERT(!solid.IsConvex());
  VECGEOM_ASSERT(solid.GetNSections() == 3);
  VECGEOM_ASSERT(solid.GetStruct().GetNSegments() == 2);

  // A tangential direction has no z sign: the starting cap owns the exit normal.
  for (Precision capSign : {Precision(-1.), Precision(1.)}) {
    for (Precision dz : {Precision(-0.), Precision(0.), capSign * vecgeom::kTolerance}) {
      const Vec_t point(0., 0., capSign * 4.);
      const Vec_t direction = Vec_t(1., 0., dz).Normalized();
      Vec_t normal(42.);
      vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
      const Precision distance = solid.DistanceToOut(point, direction, kInfLength, &hit);
      VECGEOM_ASSERT(ApproxEqual(distance, Precision(0.)));
      VECGEOM_ASSERT(distance == solid.DistanceToOut(point, direction));
      VECGEOM_ASSERT(distance == solid.DistanceToOut(point, direction, kInfLength, &flag));
      VECGEOM_ASSERT(hit.fLeftBehind && flag.fLeftBehind);
      VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., capSign)));
    }
  }
  VECGEOM_ASSERT(ApproxEqual(solid.Capacity(), Precision(224.) / Precision(3.)));
  const Precision expectedArea =
      Precision(56.) + Precision(12.) * (std::sqrt(Precision(17.)) + std::sqrt(Precision(5.)));
  VECGEOM_ASSERT(ApproxEqual(solid.SurfaceArea(), expectedArea));

  Vec_t minExtent, maxExtent;
  solid.Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-2., -2., -4.)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(2., 2., 4.)));

  const Vec_t seamPoint(1., 0., 0.);
  VECGEOM_ASSERT(solid.Inside(seamPoint) == EInside::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(2., 0., 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(-0.1, 0., 0.)) == EInside::kOutside);
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToOut(seamPoint), Precision(2.) / std::sqrt(Precision(5.))));

  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(seamPoint, Vec_t(1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(seamPoint, Vec_t(-1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(seamPoint, Vec_t(0., 1., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(seamPoint, Vec_t(0., 0., 1.)), Precision(4.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(seamPoint, Vec_t(0., 0., -1.)), Precision(4.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(1., 0., 5.), Vec_t(0., 0., -1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(1., 0., -5.), Vec_t(0., 0., 1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(3., 0., 0.), Vec_t(-1., 0., 0.)), Precision(1.)));
  CheckNoHit(solid.DistanceToIn(Vec_t(-3., 0., 5.), Vec_t(0., 0., -1.)));

  CheckSampledSurface(solid, 66003);
}

void TestConcaveRightExtrusion()
{
  const XtruVertex2 vertices[] = {
      {-4., -4.}, {4., -4.}, {4., -1.}, {1., -1.}, {1., 4.}, {-4., 4.},
  };
  const XtruSection sections[] = {{{0., 0., -5.}, 1.}, {{0., 0., 5.}, 1.}};
  UnplacedExtruded solid(6, vertices, 2, sections);

  VECGEOM_ASSERT(solid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(!solid.GetStruct().IsConvexPolygon());
  VECGEOM_ASSERT(!solid.IsConvex());
  VECGEOM_ASSERT(ApproxEqual(solid.Capacity(), Precision(490.)));
  VECGEOM_ASSERT(ApproxEqual(solid.SurfaceArea(), Precision(418.)));

  Vec_t minExtent, maxExtent;
  solid.Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-4., -4., -5.)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(4., 4., 5.)));

  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 0.)) == EInside::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(2., -2., 0.)) == EInside::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(2., 2., 0.)) == EInside::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(1., 2., 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(2., -1., 0.)) == EInside::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 5.)) == EInside::kSurface);

  CheckNormal(solid, Vec_t(1., 2., 0.), Vec_t(1., 0., 0.));
  CheckNormal(solid, Vec_t(2., -1., 0.), Vec_t(0., 1., 0.));
  CheckNormal(solid, Vec_t(-4., 0., 0.), Vec_t(-1., 0., 0.));
  CheckNormal(solid, Vec_t(0., 0., 5.), Vec_t(0., 0., 1.));

  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToOut(Vec_t(0., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.SafetyToIn(Vec_t(2., 2., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(2., -2., 0.), Vec_t(0., 1., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(2., -2., 0.), Vec_t(1., 0., 0.)), Precision(2.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(2., 2., 0.), Vec_t(-1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(2., 2., 0.), Vec_t(0., -1., 0.)), Precision(3.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(5., 0., 0.), Vec_t(-1., 0., 0.)), Precision(4.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(5., -2., 0.), Vec_t(-1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., 6.), Vec_t(0., 0., -1.)), Precision(1.)));
  CheckNoHit(solid.DistanceToIn(Vec_t(2., 2., 6.), Vec_t(0., 0., -1.)));
  // A shallow ray leaving a z face exits at once, although it reaches a side
  // 0.1 away still within the z tolerance band.
  VECGEOM_ASSERT(solid.DistanceToOut(Vec_t(-3.9, 0., -5.), Vec_t(-1., 0., -2.e-9).Unit()) == 0.);
  VECGEOM_ASSERT(solid.DistanceToOut(Vec_t(-3.9, 0., 5.), Vec_t(-1., 0., 2.e-9).Unit()) == 0.);
  VECGEOM_ASSERT(solid.DistanceToIn(Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)) < 0.);
  VECGEOM_ASSERT(solid.DistanceToOut(Vec_t(2., 2., 0.), Vec_t(-1., 0., 0.)) < 0.);

  CheckSampledSurface(solid, 66004);
}

void TestConcaveVertexContinuation()
{
  // Leaving one side plane at a reentrant vertex need not leave the polygon.
  // Test both a surface start and a positive-distance touch, across winding,
  // scale and rotation, with the cap and convex-corner cases kept distinct.
  const XtruVertex2 polygon[] = {{-4., -4.}, {-4., 4.}, {-1., 4.}, {-1., -1.}, {4., -1.}, {4., -4.}};
  for (Precision scale : {Precision(.01), Precision(1.), Precision(1000.)}) {
    for (Precision angle : {Precision(0.), Precision(.37)}) {
      const Precision cosine = std::cos(angle), sine = std::sin(angle);
      const auto rotate = [&](Vec_t const &v) {
        return Vec_t(cosine * v.x() - sine * v.y(), sine * v.x() + cosine * v.y(), v.z());
      };
      for (bool reverse : {false, true}) {
        XtruVertex2 vertices[6];
        for (int i = 0; i < 6; ++i) {
          const auto &p = polygon[reverse ? 5 - i : i];
          const auto v  = scale * rotate(Vec_t(p.x, p.y, 0.));
          vertices[i]   = {v.x(), v.y()};
        }
        const XtruSection sections[] = {{{0., 0., -7. * scale}, 1.}, {{0., 0., 7. * scale}, 1.}};
        UnplacedExtruded solid(6, vertices, 2, sections);
        for (Vec_t raw : {Vec_t(-1., 1., 0.), Vec_t(1., -1., 0.), Vec_t(-1., -1., 0.), Vec_t(1., 1., 0.),
                          Vec_t(-.44143707079305639, .73676529179866823, .51216229588917339)}) {
          const Vec_t direction = raw.Normalized();
          for (Precision z : {Precision(-7.), Precision(0.), Precision(7.)}) {
            const Vec_t vertex(-1., -1., z);
            Precision expected = kInfLength;
            if (direction.x() != 0.)
              expected = std::min<Precision>(expected, (direction.x() > 0. ? 5. : -3.) / direction.x());
            if (direction.y() != 0.)
              expected = std::min<Precision>(expected, (direction.y() > 0. ? 5. : -3.) / direction.y());
            if (direction.z() != 0.)
              expected = std::min<Precision>(expected, ((direction.z() > 0. ? 7. : -7.) - z) / direction.z());
            if (direction.x() > 0. && direction.y() > 0.) expected = 0.;
            for (Precision approach : {Precision(0.), Precision(1.)}) {
              const Vec_t start = vertex - approach * direction;
              // Only the transverse corner touch has material on both sides.
              if (approach > 0. && (direction.x() * direction.y() >= 0. || z != 0.)) continue;
              const Vec_t point = scale * rotate(start), dir = rotate(direction);
              Vec_t normal(42.);
              vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
              const Precision distance = solid.DistanceToOut(point, dir);
              VECGEOM_ASSERT(ApproxEqual(distance, scale * (expected + approach)));
              VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, dir, kInfLength, &flag)));
              VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, dir, kInfLength, &hit)));
              VECGEOM_ASSERT(flag.fLeftBehind == hit.fLeftBehind);
              if (expected > 0.) VECGEOM_ASSERT(hit.fLeftBehind);
              // Every exit reports a unit normal along the leaving ray, supporting or not.
              VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
              VECGEOM_ASSERT(normal.Dot(dir) > (hit.fLeftBehind ? Precision(0.) : -vecgeom::kTolerance));
            }
          }
        }
        // Exiting both planes at a convex corner must still return zero.
        VECGEOM_ASSERT(ApproxEqual(
            solid.DistanceToOut(scale * rotate(Vec_t(-4., -4., 0.)), rotate(Vec_t(-1., -1., 0.).Normalized())),
            Precision(0.)));
        // A nearby ray really enters the notch: do not discard its finite exit.
        const Vec_t nearVertex = scale * rotate(Vec_t(100. * vecgeom::kTolerance / scale, -2., 0.));
        VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(nearVertex, rotate(Vec_t(-1., 1., 0.).Normalized())),
                                   scale * std::sqrt(Precision(2.))));
      }
    }
  }
}

void TestConcaveScaledExtrusion()
{
  const XtruVertex2 vertices[] = {
      {-4., -4.}, {4., -4.}, {4., -1.}, {1., -1.}, {1., 4.}, {-4., 4.},
  };
  const XtruSection sections[] = {{{0., 0., -5.}, 1.}, {{0., 0., 5.}, 2.}};
  UnplacedExtruded solid(6, vertices, 2, sections);

  VECGEOM_ASSERT(!solid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(!solid.GetStruct().fUseTslSections);
  VECGEOM_ASSERT(!solid.GetStruct().IsConvexPolygon());
  VECGEOM_ASSERT(!solid.IsConvex());
  VECGEOM_ASSERT(ApproxEqual(solid.Capacity(), Precision(3430.) / Precision(3.)));
  const Precision expectedArea =
      Precision(245.) + Precision(72.) * std::sqrt(Precision(29.)) + Precision(12.) * std::sqrt(Precision(101.));
  VECGEOM_ASSERT(ApproxEqual(solid.SurfaceArea(), expectedArea));

  Vec_t minExtent, maxExtent;
  solid.Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-8., -8., -5.)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(8., 8., 5.)));

  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 0.)) == EInside::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(2.5, 2.5, 0.)) == EInside::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(1.5, 2., 0.)) == EInside::kSurface);
  CheckNormal(solid, Vec_t(1.5, 2., 0.), Vec_t(1., 0., -0.1).Normalized());
  CheckNormal(solid, Vec_t(0., 0., 5.), Vec_t(0., 0., 1.));

  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)), Precision(1.5)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(2.5, 2.5, 0.), Vec_t(-1., 0., 0.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(Vec_t(0., 0., 6.), Vec_t(0., 0., -1.)), Precision(1.)));
  CheckNoHit(solid.DistanceToIn(Vec_t(4., 4., 6.), Vec_t(0., 0., -1.)));

  CheckSampledSurface(solid, 66005);

  // A concave bottom-section vertex belongs to two lateral planes and the
  // cap. Leaving one lateral plane still enters material through the other.
  const XtruVertex2 notch[]  = {{-4., -4.}, {-4., 4.}, {-1., 4.}, {-1., -1.}, {4., -1.}, {4., -4.}};
  const XtruSection layers[] = {{{-.5, .3, -7.}, .8}, {{.7, -.2, -2.}, 1.2}, {{-.2, .5, 3.}, .6}, {{.3, -.4, 7.}, 1.}};
  UnplacedExtruded layered(6, notch, 4, layers);
  const Vec_t point(-1.3, -.5, -7.);
  const Vec_t direction(-.44143707079305639, .73676529179866823, .51216229588917339);
  // The first actual exit is the outer x face of the bottom interval:
  // x = -3.7 - .08 * (z + 7). It occurs before reaching the next section.
  const Precision expected = -2.4 / (direction.x() + .08 * direction.z());
  VECGEOM_ASSERT(point.z() + expected * direction.z() < -2.);
  Vec_t normal(42.);
  vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
  VECGEOM_ASSERT(ApproxEqual(layered.DistanceToOut(point, direction), expected));
  VECGEOM_ASSERT(ApproxEqual(layered.DistanceToOut(point, direction, kInfLength, &flag), expected));
  VECGEOM_ASSERT(ApproxEqual(layered.DistanceToOut(point, direction, kInfLength, &hit), expected));
  VECGEOM_ASSERT(flag.fLeftBehind && hit.fLeftBehind);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1., 0., -.08).Normalized()));
}

void TestContainsSurfaceBand()
{
  const XtruVertex2 vertices[] = {{-4., -4.}, {4., -4.}, {4., -1.}, {1., -1.}, {1., 4.}, {-4., 4.}};
  const XtruSection sections[] = {{{0., 0., -5.}, 1.}, {{0., 0., 5.}, 2.}};
  UnplacedExtruded solid(6, vertices, 2, sections);
  VECGEOM_ASSERT(!solid.GetStruct().fIsSxtru && !solid.GetStruct().fUseTslSections);
  auto &runtime = const_cast<vecgeom::TessellatedRuntimeStruct<Precision> &>(solid.GetStruct().fTslRuntimeHelper);
  for (int sign : {-1, 1}) {
    runtime.fTestDir = (sign * Vec_t(1, 2, 3)).Normalized();
    const Vec_t point(.2, .3, -sign * (5. - .25 * vecgeom::kTolerance));
    VECGEOM_ASSERT(solid.Inside(point) == EInside::kSurface);
    VECGEOM_ASSERT(solid.Contains(point));
    VECGEOM_ASSERT(!solid.Contains(Vec_t(.2, .3, -sign * (5. + .25 * vecgeom::kTolerance))));
  }
}

void TestPlacedExtrusion()
{
  UnplacedExtruded solid(4, kDiamondVertices, 2, kDiamondSections);
  LogicalVolume logical("diamond logical", &solid);
  Transformation3D transform(10., -20., 30.);
  std::unique_ptr<VPlacedVolume> placed(logical.Place("translated diamond", &transform));

  VECGEOM_ASSERT(placed != nullptr);
  VECGEOM_ASSERT(std::string(placed->GetName()) == "translated diamond");
  VECGEOM_ASSERT(dynamic_cast<PlacedExtruded *>(placed.get()) != nullptr);

  const Vec_t worldCenter(10., -20., 30.);
  Vec_t localPoint;
  VECGEOM_ASSERT(placed->Contains(worldCenter, localPoint));
  VECGEOM_ASSERT(ApproxEqual(localPoint, Vec_t(0., 0., 0.)));
  VECGEOM_ASSERT(placed->Inside(worldCenter) == EInside::kInside);
  VECGEOM_ASSERT(placed->Inside(Vec_t(10., -20., 130.)) == EInside::kSurface);
  VECGEOM_ASSERT(ApproxEqual(placed->DistanceToIn(Vec_t(10., -20., 131.), Vec_t(0., 0., -1.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(placed->SafetyToIn(Vec_t(10., -20., 131.)), Precision(1.)));
  VECGEOM_ASSERT(ApproxEqual(placed->PlacedDistanceToOut(worldCenter, Vec_t(0., 0., 1.)), Precision(100.)));
  VECGEOM_ASSERT(ApproxEqual(placed->DistanceToOut(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.)), Precision(100.)));

  Vec_t normal;
  VECGEOM_ASSERT(placed->Normal(Vec_t(10., -20., 130.), normal));
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0., 0., 1.)));
  VECGEOM_ASSERT(ApproxEqual(placed->Capacity(), solid.Capacity()));
  VECGEOM_ASSERT(ApproxEqual(placed->SurfaceArea(), solid.SurfaceArea()));

  Vec_t minExtent, maxExtent;
  placed->Extent(minExtent, maxExtent);
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-90., -120., -70.)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(110., 80., 130.)));

  auto const *typedPlaced = dynamic_cast<PlacedExtruded const *>(placed.get());
  VECGEOM_ASSERT(typedPlaced != nullptr);
  std::unique_ptr<VPlacedVolume const> unspecialized(typedPlaced->ConvertToUnspecialized());
  VECGEOM_ASSERT(unspecialized->Contains(worldCenter));
  VECGEOM_ASSERT(ApproxEqual(unspecialized->DistanceToIn(Vec_t(10., -20., 131.), Vec_t(0., 0., -1.)), Precision(1.)));
}

// A concave polygon with a 3.5 m slanted edge, like the ALICE L3 doors: rays entering through that edge must hit it.
void TestLongSlantedEdge()
{
  const XtruVertex2 vertices[] = {
      {-3000., -3000.}, {3000., -3000.}, {3000., -500.}, {500., 2000.}, {-1000., 2000.}, {-1000., 0.}, {-3000., 0.},
  };
  const XtruSection sections[] = {{{0., 0., -1000.}, 1.}, {{0., 0., 1000.}, 1.}};
  UnplacedExtruded solid(7, vertices, 2, sections);
  VECGEOM_ASSERT(solid.GetStruct().fIsSxtru);
  VECGEOM_ASSERT(!solid.GetStruct().IsConvexPolygon());

  // The slanted edge lies on x + y = 2500; the solid is entirely on the side x + y <= 2500.
  const Vec_t a(3000., -500., 0.), b(500., 2000., 0.);
  const Vec_t normal = Vec_t(1., 1., 0.).Unit();
  const Vec_t along  = (b - a).Unit();
  vecgeom::RNG::SeedStream(20260930);
  auto &rng  = vecgeom::RNG::Instance();
  int misses = 0;
  for (int i = 0; i < 1000; ++i) {
    const Vec_t hit   = a + rng.uniform(0.05, 0.95) * (b - a) + Vec_t(0., 0., rng.uniform(-900., 900.));
    const Vec_t start = hit + rng.uniform(1., 1000.) * normal + rng.uniform(-100., 100.) * along +
                        Vec_t(0., 0., rng.uniform(-50., 50.));
    const Vec_t dir   = (hit - start).Unit();
    const Precision d = solid.DistanceToIn(start, dir);
    if (d >= kInfLength) {
      ++misses;
      continue;
    }
    VECGEOM_ASSERT(std::abs(d - (hit - start).Mag()) < 1e-6);
  }
  VECGEOM_ASSERT(misses == 0);
}
} // namespace

void TestExteriorSurfaceRayMiss()
{
  auto multilayer          = vecgeom::test::MakeExtrudedMultiLayerTestSolid();
  auto shifted             = vecgeom::test::MakeExtrudedShiftedConcaveTestSolid();
  auto star                = vecgeom::test::MakeExtrudedConcaveStarTestSolid();
  VPlacedVolume *solids[]  = {multilayer.get(), shifted.get(), star.get(), star.get()};
  const Vec_t points[]     = {{-2.7487173793894377, 2.4848938226692243, -0.24871737903588376},
                              {-40.889356582518744, -42.696299426785458, -21.691882126500534},
                              {22.139027850369544, 49.275290468882361, -79.991899829793283},
                              {-42.226018543812621, 42.0975376952236, -80.000000000249997}};
  const Vec_t directions[] = {{7.0710678118654759e-09, 1., -7.0710678118654759e-09},
                              {9.8801203375110146e-09, -1., -1.5437688027360961e-09},
                              {-0.029141630954200713, 1.3230092870321484e-09, -0.99957529248442767},
                              {-1., 0., 1.e-8}};
  for (int i = 0; i < 4; ++i) {
    auto const &solid     = *static_cast<UnplacedExtruded const *>(solids[i]->GetUnplacedVolume());
    const auto &point     = points[i];
    const auto &direction = directions[i];
    VECGEOM_ASSERT(solid.Inside(point) == EInside::kSurface);
    // These shallow inward rays leave the finite face before reaching its plane.
    VECGEOM_ASSERT(solid.DistanceToOut(point, direction) == 0.);
    Vec_t expectedNormal, normal(42.);
    VECGEOM_ASSERT(solid.Normal(point, expectedNormal));
    vecgeom::SurfaceHitView<Precision> hit{&normal}, flag;
    VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &hit) == 0.);
    VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &flag) == 0.);
    VECGEOM_ASSERT(ApproxEqual(normal, expectedNormal));
    VECGEOM_ASSERT(hit.fLeftBehind == flag.fLeftBehind);

    // An inward ray that actually enters must retain its later physical exit.
    const Vec_t inward      = -expectedNormal;
    const Precision advance = 4. * vecgeom::kTolerance;
    const Vec_t insidePoint = point + advance * inward;
    VECGEOM_ASSERT(solid.Inside(insidePoint) == EInside::kInside);
    const auto expected = solid.DistanceToOut(insidePoint, inward) + advance;
    VECGEOM_ASSERT(expected > vecgeom::kTolerance && expected < kInfLength);
    VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(point, inward), expected));
    // A finite step limit is a bound, not proof that the ray misses the solid.
    VECGEOM_ASSERT(solid.DistanceToOut(point, inward, expected * .5) >= expected * .5);
  }
}

void TestFullSurfaceBand()
{
  for (auto make :
       {vecgeom::test::MakeExtrudedSimpleConvexTestSolid, vecgeom::test::MakeExtrudedSimpleConcaveTestSolid,
        vecgeom::test::MakeExtrudedShiftedConcaveTestSolid, vecgeom::test::MakeExtrudedConcaveStarTestSolid,
        vecgeom::test::MakeExtrudedMultiLayerTestSolid, vecgeom::test::MakeExtrudedConvexMultiLayerTestSolid}) {
    auto placed         = make();
    const auto &solid   = *static_cast<const UnplacedExtruded *>(placed->GetUnplacedVolume());
    const auto &runtime = solid.GetStruct().fTslRuntimeHelper;
    for (size_t i = 0; i < runtime.fNFacets; ++i) {
      const auto &facet = runtime.fFacets[i];
      vecgeom::test::CheckSurfaceBand(solid, (facet.fVertices[0] + facet.fVertices[1] + facet.fVertices[2]) / 3.,
                                      facet.fNormal);
    }
  }
}

// Sweep finite endpoint classification across the common band, including
// shallow cap rays, section rims and triangles sharing nearly parallel roots.
void TestBandLanding()
{
  using namespace vecgeom;
  for (auto make : {test::MakeExtrudedSimpleConvexTestSolid, test::MakeExtrudedSimpleConcaveTestSolid,
                    test::MakeExtrudedShiftedConcaveTestSolid, test::MakeExtrudedConcaveStarTestSolid,
                    test::MakeExtrudedMultiLayerTestSolid, test::MakeExtrudedConvexMultiLayerTestSolid}) {
    auto placed         = make();
    const auto &solid   = *static_cast<const UnplacedExtruded *>(placed->GetUnplacedVolume());
    const auto &runtime = solid.GetStruct().fTslRuntimeHelper;
    for (size_t i = 0; i < runtime.fNFacets; ++i) {
      const auto &facet = runtime.fFacets[i];
      const Vec_t face  = (facet.fVertices[0] + facet.fVertices[1] + facet.fVertices[2]) / 3.;
      const Vec_t n     = facet.fNormal.Unit();
      const Vec_t t     = n.Cross(std::abs(n.x()) < .9 ? Vec_t(1, 0, 0) : Vec_t(0, 1, 0)).Unit();
      const Vec_t u     = n.Cross(t).Unit();
      for (Precision offset : {-32., -2., -1.25, -.99, -.25, .25, .99, 1.25, 2., 32.}) {
        const Vec_t p    = face + offset * kTolerance * n;
        const auto state = solid.Inside(p);
        VECGEOM_ASSERT(state == (std::abs(offset) < 1. ? kSurface : offset < 0. ? kInside : kOutside));
        for (Vec_t tangent : {t, -t, u, -u})
          for (Precision tilt : {-1.e-8, -2.e-9, -1.e-9, -5.e-10, 0., 5.e-10, 1.e-9, 2.e-9, 1.e-8}) {
            const Vec_t v = (tangent + tilt * n).Unit();
            auto check    = [&](Precision d) {
              if (d >= 0. && d < kInfLength) VECGEOM_ASSERT(solid.Inside(p + d * v) == kSurface);
            };
            if (state != kInside) check(solid.DistanceToIn(p, v));
            if (state != kOutside) {
              const Precision d = solid.DistanceToOut(p, v);
              VECGEOM_ASSERT(d >= 0. && d < kInfLength);
              check(d);
            }
          }
      }
    }
  }
  auto shifted = test::MakeExtrudedShiftedConcaveTestSolid();
  const Vec_t p(-1.6666666666666667, 5., 79.999999967999997), v(1., 0., 5.e-10);
  const Precision d = shifted->DistanceToOut(p, v);
  VECGEOM_ASSERT(d >= 0. && d < kInfLength && shifted->Inside(p + d * v) == kSurface);
  auto multilayer = test::MakeExtrudedMultiLayerTestSolid();
  const Vec_t q(.83333333333333337, -2.1666666685236198, -.66666666592388524);
  const Vec_t w(-1., 4.6423834544262973e-10, -1.8569533817705191e-10);
  const Precision entry = multilayer->DistanceToIn(q, w);
  VECGEOM_ASSERT(entry >= 0. && entry < kInfLength && multilayer->Inside(q + entry * w) == kSurface);
}

// Plane roots behind a band start must not test a different finite face.
void TestConcaveBandForwardStart()
{
  const XtruVertex2 vertices[] = {{-40., -678.8}, {-40., -127.7},  {-262.5, -127.7}, {-262.5, 0.},
                                  {262.5, 0.},    {262.5, -127.7}, {40., -127.7},    {40., -678.8}};
  const XtruSection sections[] = {{{0., 0., -910.}, 1.}, {{0., 0., 910.}, 1.}};
  UnplacedExtruded solid(8, vertices, 2, sections);
  const Vec_t ledge(-100., -127.7 + .25 * vecgeom::kTolerance, 0.), along(-1., 1.e-12, 0.);
  VECGEOM_ASSERT(solid.Inside(ledge) == EInside::kSurface);
  VECGEOM_ASSERT(std::abs(solid.DistanceToOut(ledge, along) - 162.5) <= vecgeom::kTolerance);
  VECGEOM_ASSERT(solid.DistanceToIn(ledge, along) > vecgeom::kTolerance);

  const Vec_t cap(-262.4, -100., 910. - .75 * vecgeom::kTolerance), inward(1., 0., -1.e-9);
  VECGEOM_ASSERT(solid.Inside(cap) == EInside::kSurface);
  VECGEOM_ASSERT(solid.DistanceToIn(cap, inward) == 0.);
  VECGEOM_ASSERT(solid.DistanceToOut(cap, inward) > vecgeom::kTolerance);

  const Vec_t corner(-262.5 + .25 * vecgeom::kTolerance, -100., 910. - .25 * vecgeom::kTolerance);
  const Vec_t outward(-1., 0., -1.e-9);
  VECGEOM_ASSERT(solid.Inside(corner) == EInside::kSurface);
  VECGEOM_ASSERT(solid.DistanceToOut(corner, outward) == 0.);
  VECGEOM_ASSERT(solid.DistanceToIn(corner, outward) > vecgeom::kTolerance);
  const Vec_t capOutward(1., 0., 1.e-9);
  VECGEOM_ASSERT(solid.DistanceToOut(corner, capOutward) == 0.);
  VECGEOM_ASSERT(solid.DistanceToIn(corner, capOutward) > vecgeom::kTolerance);
}

int main()
{
  TestConcaveBandForwardStart();
  TestFullSurfaceBand();
  TestBandLanding();

  TestConstructionAndProperties();
  TestRightPrismNavigation();
  TestScaledOffsetExtrusion();
  TestMultiSectionExtrusion();
  TestConcaveRightExtrusion();
  TestConcaveVertexContinuation();
  TestConcaveScaledExtrusion();
  TestContainsSurfaceBand();
  TestPlacedExtrusion();
  TestLongSlantedEdge();
  TestExteriorSurfaceRayMiss();

  std::cout << "VecGeom Extruded passed\n";
  return 0;
}
