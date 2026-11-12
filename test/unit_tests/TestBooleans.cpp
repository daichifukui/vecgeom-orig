// Purpose: Simple Unit tests for the Boolean volumes

//-- ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/BooleanVolume.h"
#include "VecGeom/volumes/Tube.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/Trd.h"
#include "VecGeom/volumes/Orb.h"
#include "VecGeom/volumes/Torus2.h"
#include "VecGeom/volumes/SExtru.h"
#include "VecGeom/volumes/Polycone.h"
#include "VecGeom/volumes/Extruded.h"
#include "VecGeom/volumes/UnplacedMultiUnion.h"
#include "VecGeom/management/BooleanFactory.h"
#include "VecGeom/volumes/UnplacedScaledShape.h"
#include "VecGeom/volumes/UnplacedHalfSpace.h"
#include "VecGeomTest/ShapeOffBandChecks.h"
#include "VecGeomTest/TestCaseMultiUnion.h"
#include "ApproxEqual.h"
#include <cmath>
#include <memory>
#include <vector>
#include <random>

using namespace vecgeom;

using Vec3D_t = vecgeom::Vector3D<vecgeom::Precision>;

namespace {
unsigned baseInsideCalls = 0;

class InsideCountingBox : public SimpleBox {
public:
  using SimpleBox::SimpleBox;
  EnumInside Inside(Vec3D_t const &point) const override
  {
    ++baseInsideCalls;
    return SimpleBox::Inside(point);
  }
};

void TestDeepSubtractionEntry()
{
  UnplacedBox base(10., 10., 10.), cutter(0.2, 0.2, 20.);
  LogicalVolume baseLogical("entry_base", &base), cutterLogical("entry_cutter", &cutter);
  InsideCountingBox placedBase(&baseLogical, &Transformation3D::kIdentity);
  std::vector<std::unique_ptr<Transformation3D>> transforms;
  std::vector<std::unique_ptr<VUnplacedVolume>> solids;
  std::vector<std::unique_ptr<LogicalVolume>> logicals;
  std::vector<std::unique_ptr<VPlacedVolume>> placements;
  VPlacedVolume const *last = &placedBase;
  unsigned shallowCalls     = 0;
  // The ALICE support disks exposed repeated classification of this left spine.
  for (unsigned i = 0; i < 116; ++i) {
    transforms.emplace_back(new Transformation3D(-8. + 16. * i / 115., 5., 0.));
    placements.emplace_back(cutterLogical.Place(transforms.back().get()));
    solids.emplace_back(new UnplacedBooleanVolume<kSubtraction>(kSubtraction, last, placements.back().get()));
    logicals.emplace_back(new LogicalVolume(solids.back().get()));
    placements.emplace_back(logicals.back()->Place());
    last             = placements.back().get();
    auto const &data = static_cast<UnplacedBooleanVolume<kSubtraction> const *>(solids.back().get())->GetStruct();
    VECGEOM_ASSERT(data.fLeftScore == i + 1 && data.fRightScore == 1);
    if (i == 31) {
      baseInsideCalls = 0;
      VECGEOM_ASSERT(ApproxEqual<Precision>(last->DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.)), 10.));
      shallowCalls = baseInsideCalls;
    }
  }
  baseInsideCalls = 0;
  VECGEOM_ASSERT(ApproxEqual<Precision>(last->DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.)), 10.));
  VECGEOM_ASSERT(baseInsideCalls == shallowCalls &&
                 "Outside-entry classification work must stop growing with subtree depth");
  for (Precision limit : {Precision(0.), Precision(1.), Precision(kInfLength)}) {
    VECGEOM_ASSERT(last->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(1., 0., 0.), limit) == -1.);
  }
  VECGEOM_ASSERT(ApproxEqual<Precision>(last->DistanceToIn(Vec3D_t(-10., 0., 0.), Vec3D_t(1., 0., 0.)), 0.));
  VECGEOM_ASSERT(last->DistanceToIn(Vec3D_t(-10., 0., 0.), Vec3D_t(-1., 0., 0.)) == kInfLength);
}

class InsideCountingUnion : public GenericUnionVolume {
public:
  using GenericUnionVolume::GenericUnionVolume;
  mutable unsigned calls = 0;
  EnumInside Inside(Vec3D_t const &point) const override
  {
    ++calls;
    return GenericUnionVolume::Inside(point);
  }
};

void TestDeepRightSubtractionEntry()
{
  UnplacedBox base(10., 10., 10.), cutter(0.2, 0.2, 20.);
  LogicalVolume baseLogical(&base), cutterLogical(&cutter);
  std::unique_ptr<VPlacedVolume> placedBase(baseLogical.Place());
  std::vector<std::unique_ptr<Transformation3D>> transforms;
  std::vector<std::unique_ptr<VUnplacedVolume>> solids;
  std::vector<std::unique_ptr<LogicalVolume>> logicals;
  std::vector<std::unique_ptr<VPlacedVolume>> placements;
  VPlacedVolume const *last = nullptr;
  for (unsigned i = 0; i < 32; ++i) {
    transforms.emplace_back(new Transformation3D(-8. + 16. * i / 31., 0., 0.));
    placements.emplace_back(cutterLogical.Place(transforms.back().get()));
    auto *leaf = placements.back().get();
    if (!last) {
      last = leaf;
      continue;
    }
    solids.emplace_back(new UnplacedBooleanVolume<kUnion>(kUnion, last, leaf));
    logicals.emplace_back(new LogicalVolume(solids.back().get()));
    placements.emplace_back(logicals.back()->Place());
    last = placements.back().get();
  }
  Transformation3D rightTransform(0., 5., 0., 0., 0., 30.);
  InsideCountingUnion right(logicals.back().get(), &rightTransform);
  UnplacedBooleanVolume<kSubtraction> result(kSubtraction, placedBase.get(), &right);
  VECGEOM_ASSERT(result.GetStruct().fLeftScore == 1 && result.GetStruct().fRightScore == 32);
  VECGEOM_ASSERT(ApproxEqual<Precision>(result.DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.)), 10.));
  VECGEOM_ASSERT(result.DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.), 5.) == kInfLength);
  VECGEOM_ASSERT(right.calls == 0 && "Outside the cutter bounds, its classification must be skipped");

  const auto point     = rightTransform.InverseTransform(Vec3D_t(-8., 0., 0.));
  const auto direction = rightTransform.InverseTransformDirection(Vec3D_t(0., 1., 0.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(result.DistanceToIn(point, direction), 0.2));
  VECGEOM_ASSERT(right.calls > 0 && "A point inside the cutter bounds still requires classification");

  Vec3D_t lower, upper;
  solids.back()->GetBBox(lower, upper);
  solids.back()->SetBBox(Vec3D_t(0.), Vec3D_t(0.));
  right.calls = 0;
  VECGEOM_ASSERT(ApproxEqual<Precision>(result.DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.)), 10.));
  VECGEOM_ASSERT(right.calls > 0 && "Unset bounds must fall back to classification");
  solids.back()->SetBBox(lower, upper);

  // Flattening the cutter replaces the recursive union by a single accelerated leaf.
  result.Flatten();
  VECGEOM_ASSERT(result.GetStruct().fLeftScore == 1 && result.GetStruct().fRightScore == 1);
  VECGEOM_ASSERT(ApproxEqual<Precision>(result.DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.)), 10.));
}

void TestBooleanScoreSaturation()
{
  UnplacedBox box(1., 1., 1.);
  LogicalVolume logical(&box);
  std::unique_ptr<VPlacedVolume> leaf(logical.Place());
  std::vector<std::unique_ptr<VUnplacedVolume>> solids;
  std::vector<std::unique_ptr<LogicalVolume>> logicals;
  std::vector<std::unique_ptr<VPlacedVolume>> placements;
  VPlacedVolume const *last = leaf.get();
  // Shared balanced subtrees count occurrences, with saturation instead of overflow.
  for (unsigned i = 0; i < 18; ++i) {
    auto *node = new UnplacedBooleanVolume<kUnion>(kUnion, last, last);
    solids.emplace_back(node);
    const unsigned expected = Min(1u << i, 65535u);
    VECGEOM_ASSERT(node->GetStruct().fLeftScore == expected);
    VECGEOM_ASSERT(node->GetStruct().fRightScore == expected);
    logicals.emplace_back(new LogicalVolume(node));
    placements.emplace_back(logicals.back()->Place());
    last = placements.back().get();
  }
}

void TestRightNestedSubtractionEntry()
{
  std::vector<std::unique_ptr<VUnplacedVolume>> solids;
  std::vector<std::unique_ptr<LogicalVolume>> logicals;
  std::vector<std::unique_ptr<VPlacedVolume>> placements;
  VPlacedVolume const *last = nullptr;
  // Nested boxes produce alternating material shells: A - (B - (C - ...)).
  for (unsigned i = 1; i <= 9; ++i) {
    solids.emplace_back(new UnplacedBox(i, i, i));
    logicals.emplace_back(new LogicalVolume(solids.back().get()));
    placements.emplace_back(logicals.back()->Place());
    if (last) {
      solids.emplace_back(new UnplacedBooleanVolume<kSubtraction>(kSubtraction, placements.back().get(), last));
      logicals.emplace_back(new LogicalVolume(solids.back().get()));
      placements.emplace_back(logicals.back()->Place());
    }
    last = placements.back().get();
  }
  const auto *data = BooleanHelper::GetBooleanStruct(last->GetUnplacedVolume());
  VECGEOM_ASSERT(data->fLeftScore == 1 && data->fRightScore == 8);
  VECGEOM_ASSERT(ApproxEqual<Precision>(last->DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., 0., 0.)), 11.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(last->DistanceToIn(Vec3D_t(-7.5, 0., 0.), Vec3D_t(1., 0., 0.)), 0.5));
  VECGEOM_ASSERT(last->DistanceToIn(Vec3D_t(-6.5, 0., 0.), Vec3D_t(1., 0., 0.)) == -1.);
}

class InsideCountingSExtru : public SimpleSExtru {
public:
  using SimpleSExtru::SimpleSExtru;
  mutable unsigned calls = 0;
  EnumInside Inside(Vec3D_t const &point) const override
  {
    ++calls;
    return SimpleSExtru::Inside(point);
  }
};

void TestBooleanLeafScores()
{
  Precision x[64], y[64];
  for (unsigned i = 0; i < 64; ++i) {
    const Precision radius = i % 2 ? 3. : 6.;
    x[i]                   = radius * Sin(i * kTwoPi / 64);
    y[i]                   = radius * Cos(i * kTwoPi / 64);
  }
  UnplacedSExtruVolume polygon(64, x, y, -5., 5.);
  LogicalVolume polygonLogical(&polygon);
  InsideCountingSExtru leaf(&polygonLogical, &Transformation3D::kIdentity);
  UnplacedBox box(15., 15., 15.);
  LogicalVolume boxLogical(&box);
  Transformation3D distant(50., 50., 0.);
  std::unique_ptr<VPlacedVolume> farBox(boxLogical.Place(&distant)), host(boxLogical.Place());
  UnplacedBooleanVolume<kSubtraction> left(kSubtraction, &leaf, farBox.get());
  UnplacedBooleanVolume<kSubtraction> right(kSubtraction, host.get(), &leaf);
  VECGEOM_ASSERT(left.GetStruct().fLeftScore == 64 && right.GetStruct().fRightScore == 64);
  const Vec3D_t point(-20., 1., 0.), direction(1., 0., 0.);
  const auto reference = polygon.DistanceToIn(point, direction);
  VECGEOM_ASSERT(reference > 0. && reference < kInfLength);
  VECGEOM_ASSERT(ApproxEqual(left.DistanceToIn(point, direction), reference));
  VECGEOM_ASSERT(ApproxEqual<Precision>(right.DistanceToIn(point, direction), 5.));
  VECGEOM_ASSERT(leaf.calls == 0 && "High-score leaves must be screened on either operand");
  VECGEOM_ASSERT(left.DistanceToIn(Vec3D_t(0.), direction) == -1.);
  VECGEOM_ASSERT(leaf.calls > 0 && "Bounds-contained points still require the leaf classifier");
  const auto surface = point + reference * direction;
  VECGEOM_ASSERT(ApproxEqual<Precision>(left.DistanceToIn(surface, direction), 0.));

  // Exercise either operand order, including union exits that start in the
  // cheap constituent and must reject the expensive one at a handoff.
  UnplacedBooleanVolume<kUnion> united(kUnion, &leaf, host.get());
  UnplacedBooleanVolume<kUnion> reverseUnion(kUnion, host.get(), &leaf);
  UnplacedBooleanVolume<kIntersection> common(kIntersection, &leaf, host.get());
  UnplacedBooleanVolume<kIntersection> reverseCommon(kIntersection, host.get(), &leaf);
  const Vec3D_t inHost(10., 0., 0.), outside(20., 0., 0.);
  leaf.calls = 0;
  VECGEOM_ASSERT(united.Inside(point) == kOutside);
  VECGEOM_ASSERT(reverseUnion.Inside(point) == kOutside);
  VECGEOM_ASSERT(common.Inside(inHost) == kOutside);
  VECGEOM_ASSERT(reverseCommon.Inside(inHost) == kOutside);
  VECGEOM_ASSERT(united.Inside(inHost) == kInside);
  VECGEOM_ASSERT(ApproxEqual(common.DistanceToIn(point, direction), reference));
  VECGEOM_ASSERT(ApproxEqual(reverseCommon.DistanceToIn(point, direction), reference));
  VECGEOM_ASSERT(ApproxEqual<Precision>(united.DistanceToOut(inHost, direction), 5.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(reverseUnion.DistanceToOut(inHost, direction), 5.));
  VECGEOM_ASSERT(united.DistanceToOut(outside, direction) < 0.);
  VECGEOM_ASSERT(reverseUnion.DistanceToOut(outside, direction) < 0.);
  VECGEOM_ASSERT(leaf.calls == 0 && "Union/intersection bounds exclusions must skip operand classification");

  leaf.calls = 0;
  VECGEOM_ASSERT(united.Inside(Vec3D_t(0.)) == kInside);
  VECGEOM_ASSERT(common.Inside(surface) == kSurface);
  VECGEOM_ASSERT(reverseCommon.Inside(surface) == kSurface);
  VECGEOM_ASSERT(common.DistanceToIn(Vec3D_t(0.), direction) == -1.);
  VECGEOM_ASSERT(reverseCommon.DistanceToIn(Vec3D_t(0.), direction) == -1.);
  VECGEOM_ASSERT(leaf.calls > 0 && "Bounds-contained and surface points retain operand classification");

  Vec3D_t lower, upper;
  polygon.GetBBox(lower, upper);
  polygon.SetBBox(Vec3D_t(0.), Vec3D_t(0.));
  leaf.calls = 0;
  VECGEOM_ASSERT(united.Inside(point) == kOutside);
  VECGEOM_ASSERT(common.Inside(inHost) == kOutside);
  VECGEOM_ASSERT(leaf.calls == 2 && "Unset bounds retain the original union/intersection classifiers");
  polygon.SetBBox(lower, upper);

  // Scores propagate through Boolean parents independently of their leaf count.
  LogicalVolume leftLogical(&left);
  std::unique_ptr<VPlacedVolume> placedLeft(leftLogical.Place());
  BooleanStruct parent(kUnion, placedLeft.get(), host.get());
  VECGEOM_ASSERT(parent.fLeftScore == 65 && parent.fRightScore == 1);

  for (unsigned i = 0; i < 64; ++i) {
    x[i] = 6. * Sin(i * kTwoPi / 64);
    y[i] = 6. * Cos(i * kTwoPi / 64);
  }
  UnplacedSExtruVolume convex(64, x, y, -5., 5.);
  LogicalVolume convexLogical(&convex);
  std::unique_ptr<VPlacedVolume> convexPlaced(convexLogical.Place());
  BooleanStruct convexScore(kSubtraction, convexPlaced.get(), host.get());
  VECGEOM_ASSERT(convexScore.fLeftScore == 8);

  Precision z[65], inner[65], outer[65];
  for (unsigned i = 0; i < 65; ++i) {
    z[i]     = -6. + 12. * i / 64.;
    inner[i] = 1.;
    outer[i] = i % 2 ? 6. : 4.;
  }
  GenericUnplacedPolycone polycone(0., kTwoPi, 65, z, inner, outer);
  LogicalVolume polyconeLogical(&polycone);
  std::unique_ptr<VPlacedVolume> polyconePlaced(polyconeLogical.Place());
  BooleanStruct polyconeScore(kSubtraction, polyconePlaced.get(), host.get());
  VECGEOM_ASSERT(polyconeScore.fLeftScore == 8);

  XtruVertex2 vertices[64];
  for (unsigned i = 0; i < 64; ++i) {
    vertices[i].x = x[i];
    vertices[i].y = y[i];
  }
  XtruSection sections[3];
  for (unsigned i = 0; i < 3; ++i) {
    sections[i].fOrigin.Set(0., 0., -5. + 5. * i);
    sections[i].fScale = i == 1 ? 0.8 : 1.;
  }
  UnplacedExtruded general(64, vertices, 3, sections);
  LogicalVolume generalLogical(&general);
  std::unique_ptr<VPlacedVolume> generalPlaced(generalLogical.Place());
  BooleanStruct generalScore(kSubtraction, generalPlaced.get(), host.get());
  VECGEOM_ASSERT(!general.GetStruct().fIsSxtru && generalScore.fLeftScore == 1);
  sections[1] = sections[2];
  UnplacedExtruded simple(64, vertices, 2, sections);
  LogicalVolume simpleLogical(&simple);
  std::unique_ptr<VPlacedVolume> simplePlaced(simpleLogical.Place());
  BooleanStruct simpleScore(kSubtraction, simplePlaced.get(), host.get());
  VECGEOM_ASSERT(simple.GetStruct().fIsSxtru && simpleScore.fLeftScore == 8);
}
void TestIntersectionEntryProgress()
{
  // Zero entries must stay on the physical boundary, for either operand order
  // and across coordinate scales. Internal walking progress is not a hit.
  for (Precision scale : {Precision(0.001), Precision(1.), Precision(1000.)}) {
    UnplacedBox left(5. * scale, 3. * scale, 5. * scale), right(3. * scale, 5. * scale, 4. * scale);
    LogicalVolume leftLogical(&left), rightLogical(&right);
    std::unique_ptr<VPlacedVolume> a(leftLogical.Place()), b(rightLogical.Place());
    const Vec3D_t halfSize(3. * scale, 3. * scale, 4. * scale);
    for (bool swap : {false, true}) {
      UnplacedBooleanVolume<kIntersection> solid(kIntersection, swap ? b.get() : a.get(), swap ? a.get() : b.get());
      for (int x : {-1, 0, 1}) {
        for (int y : {-1, 0, 1}) {
          for (int z : {-1, 0, 1}) {
            const Vec3D_t signs(x, y, z);
            if (signs.Mag2() == 0.) continue;
            const Vec3D_t direction = -signs.Unit();
            for (Precision offset : {-0.2 * kTolerance, 0., 0.2 * kTolerance}) {
              const Vec3D_t point = signs * (halfSize + Vec3D_t(offset));
              VECGEOM_ASSERT(solid.Inside(point) == kSurface);
              const auto distance = solid.DistanceToIn(point, direction);
              VECGEOM_ASSERT(distance >= 0. && distance < 2. * kTolerance);
              VECGEOM_ASSERT(solid.Inside(point + distance * direction) == kSurface);
              VECGEOM_ASSERT(solid.DistanceToIn(point, -direction) >= kInfLength);
            }
          }
        }
      }
    }
  }
}

void TestSubtractionPositiveEntryProgress()
{
  // Coincident cap entries cancel, but a later cutter exit still enters material.
  // A positive distance below the overlap tolerance must not be treated as zero.
  for (Precision scale : {Precision(0.001), Precision(1.), Precision(1000.)}) {
    UnplacedBox host(10. * scale, 10. * scale, 10. * scale), cutter(2. * scale, 2. * scale, 10. * scale);
    LogicalVolume hostLogical(&host), cutterLogical(&cutter);
    for (bool rotate : {false, true}) {
      Transformation3D transform(0., 0., 0., rotate ? 20. : 0., rotate ? 30. : 0., rotate ? 37. : 0.);
      std::unique_ptr<VPlacedVolume> a(hostLogical.Place(&transform)), b(cutterLogical.Place(&transform));
      UnplacedBooleanVolume<kSubtraction> solid(kSubtraction, a.get(), b.get());
      const auto direction = transform.InverseTransformDirection(Vec3D_t(1., 0.2, -0.5).Unit());
      for (int x : {-1, 0, 1}) {
        for (int y : {-1, 0, 1}) {
          const auto cap      = transform.InverseTransform(scale * Vec3D_t(x, y, 10.));
          const auto expected = b->PlacedDistanceToOut(cap, direction);
          for (Precision backoff : {0., 0.2 * kTolerance, 2. * kTolerance, 10. * kTolerance, 0.5 * kConeTolerance,
                                    2. * kConeTolerance, 10. * kConeTolerance}) {
            const auto point    = cap - backoff * direction;
            const auto distance = solid.DistanceToIn(point, direction);
            VECGEOM_ASSERT(std::abs(distance - (expected + backoff)) < 2. * kTolerance);
            VECGEOM_ASSERT(solid.Inside(point + distance * direction) == kSurface);
            VECGEOM_ASSERT(solid.DistanceToIn(point, -direction) == kInfLength);
          }
        }
      }
      // A ray confined to the removed column never enters the subtraction.
      const auto cap   = transform.InverseTransform(Vec3D_t(0., 0., 10. * scale));
      const auto axial = transform.InverseTransformDirection(Vec3D_t(0., 0., -1.));
      for (Precision backoff : {0., 10. * kTolerance, 10. * kConeTolerance})
        VECGEOM_ASSERT(solid.DistanceToIn(cap - backoff * axial, axial) == kInfLength);
    }
  }
}

void TestBooleanExitNormal()
{
  auto check = [](VUnplacedVolume const &solid, Vec3D_t const &point, Vec3D_t const &direction, bool support,
                  Vec3D_t const &expectedNormal) {
    Vec3D_t normal(42.);
    SurfaceHitView<Precision> hit{&normal}, flag;
    hit.SetLeftBehind(true);
    flag.SetLeftBehind(true);
    const auto distance = solid.DistanceToOut(point, direction);
    VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, direction, kInfLength, &hit)));
    VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, direction, kInfLength, &flag)));
    VECGEOM_ASSERT(hit.fLeftBehind == support && flag.fLeftBehind == support);
    VECGEOM_ASSERT(ApproxEqual(normal, distance >= 0. && distance < kInfLength ? expectedNormal : Vec3D_t(42.)));
  };

  UnplacedBox box(5., 5., 5.);
  GenericUnplacedTube tube(2., 4., 6., 0., kTwoPi);
  LogicalVolume boxLogical(&box), tubeLogical(&tube);
  // Both operand orders catch losing supporting exits overwriting a non-supporting
  // winning normal. Rotate the operands together to check the output frame.
  for (auto const &frame : {Transformation3D(), Transformation3D(3., -4., 1., 20., 30., 37.)}) {
    std::unique_ptr<VPlacedVolume> a(boxLogical.Place(&frame)), b(tubeLogical.Place(&frame));
    for (bool swap : {false, true}) {
      UnplacedBooleanVolume<kIntersection> solid(kIntersection, swap ? b.get() : a.get(), swap ? a.get() : b.get());
      auto test = [&](Vec3D_t p, Vec3D_t d, bool support, Vec3D_t normal) {
        check(solid, frame.InverseTransform(p), frame.InverseTransformDirection(d), support,
              frame.InverseTransformDirection(normal));
      };
      test(Vec3D_t(3., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
      test(Vec3D_t(3., 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(-1., 0., 0.));
      test(Vec3D_t(3., 0., 0.), Vec3D_t(0., 0., 1.), true, Vec3D_t(0., 0., 1.));
      test(Vec3D_t(3., 0., 0.), Vec3D_t(-1., 0., 5.).Unit(), true, Vec3D_t(0., 0., 1.));
      test(Vec3D_t(0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(0.));
      test(Vec3D_t(7., 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(0.));
      for (Precision offset : {-0.2 * kTolerance, 0., 0.2 * kTolerance}) {
        test(Vec3D_t(4. + offset, 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
        test(Vec3D_t(2. + offset, 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(-1., 0., 0.));
      }
      test(Vec3D_t(4., 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(-1., 0., 0.));
      test(Vec3D_t(2., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
    }

    UnplacedBooleanVolume<kSubtraction> subtraction(kSubtraction, a.get(), b.get());
    check(subtraction, frame.InverseTransform(Vec3D_t(0.)), frame.InverseTransformDirection(Vec3D_t(0., 0., 1.)), true,
          frame.InverseTransformDirection(Vec3D_t(0., 0., 1.)));
    check(subtraction, frame.InverseTransform(Vec3D_t(0.)), frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)), false,
          frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)));
    check(subtraction, frame.InverseTransform(Vec3D_t(3., 0., 0.)),
          frame.InverseTransformDirection(Vec3D_t(0., 0., 1.)), false, Vec3D_t(0.));
    for (Precision offset : {-0.2 * kTolerance, 0., 0.2 * kTolerance}) {
      check(subtraction, frame.InverseTransform(Vec3D_t(5. + offset, 0., 0.)),
            frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)), true,
            frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)));
      check(subtraction, frame.InverseTransform(Vec3D_t(2. + offset, 0., 0.)),
            frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)), false,
            frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)));
    }
    check(subtraction, frame.InverseTransform(Vec3D_t(7., 0., 0.)),
          frame.InverseTransformDirection(Vec3D_t(1., 0., 0.)), false, Vec3D_t(0.));
  }

  std::unique_ptr<VPlacedVolume> a(boxLogical.Place()), b(tubeLogical.Place());
  UnplacedBooleanVolume<kUnion> united(kUnion, a.get(), b.get());
  check(united, Vec3D_t(0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(1., 0., 0.));
  check(united, Vec3D_t(5., 0., 0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(1., 0., 0.));
  check(united, Vec3D_t(8., 0., 0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(0.));

  // Support propagates through nested intersections, but an unsupported union
  // winner must not inherit a farther clipping operand's normal.
  LogicalVolume unitedLogical(&united);
  std::unique_ptr<VPlacedVolume> u(unitedLogical.Place());
  UnplacedBooleanVolume<kIntersection> clipped(kIntersection, u.get(), b.get());
  check(clipped, Vec3D_t(3., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
  check(clipped, Vec3D_t(3., 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(-1., 0., 0.));
  UnplacedBox bigBox(10., 10., 10.);
  LogicalVolume bigLogical(&bigBox), clippedLogical(&clipped);
  std::unique_ptr<VPlacedVolume> big(bigLogical.Place()), c(clippedLogical.Place());
  UnplacedBooleanVolume<kIntersection> nested(kIntersection, c.get(), big.get());
  check(nested, Vec3D_t(3., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
  check(nested, Vec3D_t(3., 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(-1., 0., 0.));
  UnplacedBooleanVolume<kIntersection> unionWinner(kIntersection, u.get(), big.get());
  check(unionWinner, Vec3D_t(0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(1., 0., 0.));

  // Transformation3D::IsIdentity admits tiny nonzero transforms. At large coordinates
  // even a sub-tolerance rotation has a measurable effect and must not be skipped.
  UnplacedBox longBox(1.e6, 3., 4.);
  LogicalVolume longLogical(&longBox);
  for (auto const &frame : {Transformation3D(), Transformation3D(0., 0.2 * kTolerance, 0., 0., 0., 0.),
                            Transformation3D(0., 0., 0., 0., 0., 1.e-8)}) {
    VECGEOM_ASSERT(frame.IsIdentity());
    std::unique_ptr<VPlacedVolume> operand(longLogical.Place(&frame));
    UnplacedBooleanVolume<kIntersection> solid(kIntersection, operand.get(), operand.get());
    VECGEOM_ASSERT(solid.GetStruct().fIdentityMask == (frame == Transformation3D() ? 3 : 0));
    const Vec3D_t point(5.e5, 0., 0.), direction(0., 1., 0.);
    Vec3D_t expectedNormal(42.), normal(42.);
    SurfaceHitView<Precision> expected{&expectedNormal}, hit{&normal};
    const auto distance = operand->PlacedDistanceToOut(point, direction, kInfLength, &expected);
    VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &hit) == distance);
    VECGEOM_ASSERT(hit.fLeftBehind == expected.fLeftBehind && normal == expectedNormal);
    BooleanStruct replaced(kIntersection, a.get(), a.get());
    replaced.fRightVolume = operand.get();
    replaced.UpdateScores();
    VECGEOM_ASSERT(replaced.fIdentityMask == (frame == Transformation3D() ? 3 : 1));
    replaced.fLeftVolume = operand.get();
    replaced.UpdatePlacementFlags();
    VECGEOM_ASSERT(replaced.fIdentityMask == solid.GetStruct().fIdentityMask);
  }
}

void TestMultiUnionOffBandTranslation()
{
  auto volume = vecgeom::test::MakeMultiUnionBoxesTestSolid();
  const Vec3D_t point(1.6569665385167807, 2.7057947188754037, 2.999999968);
  const Vec3D_t direction(-1., 0., 1.e-8);
  int rays = 0;
  std::vector<vecgeom::test::ShapeOffBandFailure> failures;
  vecgeom::test::EvaluateShapeOffBandRay(volume.get(), point, direction,
                                         vecgeom::test::ShapeOffBandAllowance(volume.get()), rays, failures);
  VECGEOM_ASSERT(rays == 1 && failures.empty());

  const Precision distance = volume->DistanceToOut(point, direction);
  const Precision step     = 16. * vecgeom::test::ShapeOffBandAllowance(volume.get());
  const Vec3D_t closer     = point + (distance - step) * direction;
  const Precision shifted  = distance - step + volume->DistanceToOut(closer, direction);
  // The replay exceeds the ray-distance band but has sub-tolerance normal displacement.
  VECGEOM_ASSERT(std::abs(shifted - distance) > 32. * vecgeom::test::ShapeOffBandAllowance(volume.get()));
  VECGEOM_ASSERT(std::abs((shifted - distance) * direction.z()) < kTolerance);
  VECGEOM_ASSERT(
      BenchmarkDistancesAgree(*volume->GetUnplacedVolume(), point, direction, distance, shifted, kTolerance));
  VECGEOM_ASSERT(
      !BenchmarkDistancesAgree(*volume->GetUnplacedVolume(), point, direction, distance, distance + 1., kTolerance));
  VECGEOM_ASSERT(
      !BenchmarkDistancesAgree(*volume->GetUnplacedVolume(), point, direction, distance, kInfLength, kTolerance));
  VECGEOM_ASSERT(!BenchmarkDistancesAgree(*volume->GetUnplacedVolume(), point, direction, distance, -1., kTolerance));

  // A genuine translated-query error, including a wrong-side sentinel or miss,
  // must still be reported by the evaluator rather than just its comparator.
  class BadTranslationBox : public SimpleBox {
  public:
    using SimpleBox::SimpleBox;
    Precision shiftedExit = 0.;
    Precision DistanceToOut(Vec3D_t const &p, Vec3D_t const &dir, Precision limit = kInfLength) const override
    {
      return p.x() == 0. ? SimpleBox::DistanceToOut(p, dir, limit) : shiftedExit;
    }
  };
  UnplacedBox box(3., 4., 5.);
  LogicalVolume logical("bad-translation", &box);
  BadTranslationBox broken(&logical, &Transformation3D::kIdentity);
  for (Precision exit : {Precision(0.01), Precision(-1.), Precision(kInfLength)}) {
    broken.shiftedExit = exit;
    failures.clear();
    vecgeom::test::EvaluateShapeOffBandRay(&broken, Vec3D_t(0.), Vec3D_t(1., 0., 0.),
                                           vecgeom::test::ShapeOffBandAllowance(&broken), rays, failures);
    VECGEOM_ASSERT(failures.size() == 1 && failures.front().check == "distance_translation");
  }

  // Distinct crossings cannot agree just because their endpoints are surface.
  VECGEOM_ASSERT(!BenchmarkDistancesAgree(box, Vec3D_t(6., 0., 0.), Vec3D_t(-1., 0., 0.), 3., 9., kTolerance));
  UnplacedMultiUnion disjoint;
  disjoint.AddNode(new UnplacedBox(1., 1., 1.), Transformation3D());
  disjoint.AddNode(new UnplacedBox(1., 1., 1.), Transformation3D(0., 4., 0.));
  disjoint.Close();
  VECGEOM_ASSERT(!BenchmarkDistancesAgree(disjoint, Vec3D_t(1., 0., 0.), Vec3D_t(0., 1., 0.), 0., 4., kTolerance));
}

void TestMultiUnionExitNormal()
{
  auto check = [](UnplacedMultiUnion const &solid, Vec3D_t const &point, Vec3D_t const &direction, bool expectedSupport,
                  Vec3D_t const &expectedNormal) {
    Vec3D_t normal(42.);
    SurfaceHitView<Precision> hit{&normal}, flag;
    hit.SetLeftBehind(true);
    flag.SetLeftBehind(true);
    const auto distance = solid.DistanceToOut(point, direction);
    VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, direction, kInfLength, &hit)));
    VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, direction, kInfLength, &flag)));
    VECGEOM_ASSERT(hit.fLeftBehind == expectedSupport && flag.fLeftBehind == expectedSupport);
    VECGEOM_ASSERT(ApproxEqual(normal, distance >= 0. && distance < kInfLength ? expectedNormal : Vec3D_t(42.)));
  };

  // A single component preserves its supporting plane, including rotation.
  for (auto const &frame : {Transformation3D(), Transformation3D(3., -4., 1., 20., 30., 37.)}) {
    UnplacedMultiUnion single;
    single.AddNode(new UnplacedBox(3., 4., 5.), frame);
    single.Close();
    const auto direction = frame.InverseTransformDirection(Vec3D_t(1., 0., 0.));
    check(single, frame.InverseTransform(Vec3D_t(0.)), direction, true, direction);
    for (Precision offset : {-0.2 * kTolerance, 0., 0.2 * kTolerance})
      check(single, frame.InverseTransform(Vec3D_t(3. + offset, 0., 0.)), direction, true, direction);
    check(single, frame.InverseTransform(Vec3D_t(4., 0., 0.)), direction, false, Vec3D_t(0.));
  }

  // Disconnected components can lie ahead of the exited component's plane.
  UnplacedMultiUnion disconnected;
  disconnected.AddNode(new UnplacedBox(3., 4., 5.), Transformation3D());
  disconnected.AddNode(new UnplacedBox(3., 4., 5.), Transformation3D(12., 0., 0.));
  disconnected.Close();
  check(disconnected, Vec3D_t(0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(1., 0., 0.));
  check(disconnected, Vec3D_t(12., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
  check(disconnected, Vec3D_t(0.), Vec3D_t(0., 1., 0.), true, Vec3D_t(0., 1., 0.));
  check(disconnected, Vec3D_t(3., 0., 0.), Vec3D_t(1., 0., 0.), false, Vec3D_t(1., 0., 0.));

  for (Precision spacing : {Precision(4.), Precision(6.)}) {
    UnplacedMultiUnion chain;
    for (int i = 0; i < 4; ++i)
      chain.AddNode(new UnplacedBox(3., 4., 5.), Transformation3D(spacing * i, 0., 0.));
    chain.Close();
    check(chain, Vec3D_t(0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
    check(chain, Vec3D_t(3., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
  }

  UnplacedMultiUnion curved;
  curved.AddNode(new UnplacedOrb(5.), Transformation3D());
  curved.Close();
  const Vec3D_t diagonal = Vec3D_t(1., 2., 3.).Unit();
  check(curved, Vec3D_t(0.), diagonal, true, diagonal);
  check(curved, 5. * diagonal, diagonal, true, diagonal);
  UnplacedMultiUnion hollow;
  hollow.AddNode(new GenericUnplacedTube(2., 5., 6., 0., kTwoPi), Transformation3D());
  hollow.Close();
  check(hollow, Vec3D_t(3., 0., 0.), Vec3D_t(-1., 0., 0.), false, Vec3D_t(-1., 0., 0.));
  check(hollow, Vec3D_t(3., 0., 0.), Vec3D_t(1., 0., 0.), true, Vec3D_t(1., 0., 0.));
}

void TestMultiUnionInternalContact()
{
  UnplacedBox box(1., 2., 2.);
  LogicalVolume logical(&box);
  for (auto const &frame : {Transformation3D(), Transformation3D(3., -4., 1., 0., 0., 37.)}) {
    Transformation3D left(frame), right(frame);
    left.MultiplyFromRight(Transformation3D(-1., 0., 0.));
    right.MultiplyFromRight(Transformation3D(1., 0., 0.));
    std::unique_ptr<VPlacedVolume> a(logical.Place(&left)), b(logical.Place(&right));
    UnplacedBooleanVolume<kUnion> binary(kUnion, a.get(), b.get());
    UnplacedMultiUnion multi;
    multi.AddNode(a.get());
    multi.AddNode(b.get());
    multi.Close();
    const auto point = frame.InverseTransform(Vec3D_t(0.));
    VECGEOM_ASSERT(binary.Inside(point) == kInside);
    VECGEOM_ASSERT(multi.Inside(point) == kInside);
    for (auto const &axis : {Vec3D_t(1., 0., 0.), Vec3D_t(-1., 0., 0.), Vec3D_t(0., 1., 0.),
                             Vec3D_t(0.01, std::sqrt(1. - 0.0001), 0.), Vec3D_t(-0.01, std::sqrt(1. - 0.0001), 0.)}) {
      const auto direction = frame.InverseTransformDirection(axis);
      const auto expected  = 2. / std::max(std::abs(axis.x()), std::abs(axis.y()));
      VECGEOM_ASSERT(ApproxEqual<Precision>(binary.DistanceToOut(point, direction), expected));
      VECGEOM_ASSERT(ApproxEqual<Precision>(multi.DistanceToOut(point, direction), expected));
    }
  }
}

// An inward side-band handoff must continue through the receiving operand to its cap.
void TestUnionInwardSideBand()
{
  Precision ax[] = {-15., 15., 5., 5., -15.};
  Precision ay[] = {12., 12., 22., 82., 82.};
  Precision bx[] = {-15., 5., 5., 93., 93., 73., 73., -15.};
  Precision by[] = {82., 82., 0x1.15428f5c28f5cp+7, 243.5, 256.5, 256.5, 0x1.f58f5c28f5c29p+7, 0x1.23d1eb851eb85p+7};
  UnplacedSExtruVolume shellA(5, ax, ay, -22.25, 22.25);
  UnplacedSExtruVolume shellB(8, bx, by, 0x1.f020c49ba5e35p+2, 22.25);
  LogicalVolume logicalA(&shellA), logicalB(&shellB);
  std::unique_ptr<VPlacedVolume> a(logicalA.Place()), b(logicalB.Place());
  UnplacedBooleanVolume<kUnion> united(kUnion, a.get(), b.get());
  const Vec3D_t points[]     = {{0x1.18531dff9d739p+2, 0x1.47fffffdda3e8p+6, -0x1.520de998774a7p+3},
                                {-0x1.25896a1cf00d2p+3, 0x1.47fffffdda3e8p+6, 0x1.7422080e581a6p+2}};
  const Vec3D_t directions[] = {{0., 0x1.12e0be826d695p-30, 1.}, {0., 0x1.12e0be826d695p-29, 1.}};
  for (int i = 0; i < 2; ++i) {
    VECGEOM_ASSERT(united.Inside(points[i]) == kInside);
    const auto cap = (22.25 - points[i].z()) / directions[i].z();
    VECGEOM_ASSERT(std::abs(united.DistanceToOut(points[i], directions[i]) - cap) <= kTolerance);
  }
}

// Two boxes sharing a face (ALICE FV0RODHOLE2): a ray leaving that face at a
// shallow angle exits both operands at once instead of crawling along it.
void TestUnionSharedFaceExit()
{
  UnplacedBox boxA(1.93, 2.6, 62.5), boxB(2.78, 4.6, 37.25);
  LogicalVolume logicalA(&boxA), logicalB(&boxB);
  Transformation3D shift(0.85, 0., 25.25);
  std::unique_ptr<VPlacedVolume> a(logicalA.Place()), b(logicalB.Place(&shift));
  UnplacedBooleanVolume<kUnion> united(kUnion, a.get(), b.get());
  const Vec3D_t point(-1.93, 0., 0.);
  VECGEOM_ASSERT(united.Inside(point) == kSurface);
  for (Precision tilt : {1.e-3, 1.e-7, 2.e-9}) {
    const auto direction = Vec3D_t(-tilt, 0., 1.).Unit();
    VECGEOM_ASSERT(united.DistanceToOut(point, direction) <= kTolerance);
  }
}

VPlacedVolume const *MakeFactoryChain(unsigned count, bool transformLeft)
{
  auto *base                = new LogicalVolume(new UnplacedBox(6., 6., 3.));
  auto *cutter              = new LogicalVolume(new UnplacedBox(0.25, 0.8, 5.));
  VPlacedVolume const *last = base->Place();
  for (unsigned i = 0; i < count; ++i) {
    auto *right = cutter->Place(new Transformation3D(-4. + i, 0.5, 0., 0., 0., 13. * i));
    if (transformLeft) last = last->GetLogicalVolume()->Place(new Transformation3D(0.05, -0.03, 0., 0., 0., 3.));
    auto *node = new UnplacedBooleanVolume<kSubtraction>(kSubtraction, last, right);
    last       = (new LogicalVolume(node))->Place();
  }
  return last;
}

void CompareFactorySolid(VUnplacedVolume const *original, VUnplacedVolume const *converted)
{
  std::mt19937 random(731);
  std::uniform_real_distribution<Precision> position(-10., 10.), angle(-1., 1.);
  for (unsigned i = 0; i < 2048; ++i) {
    const Vec3D_t point(position(random), position(random), position(random));
    const Vec3D_t direction = Vec3D_t(angle(random), angle(random), angle(random)).Normalized();
    VECGEOM_ASSERT(original->Inside(point) == converted->Inside(point));
    VECGEOM_ASSERT(original->Contains(point) == converted->Contains(point));
    if (original->Inside(point) == kInside) {
      VECGEOM_ASSERT(
          ApproxEqual(original->DistanceToOut(point, direction), converted->DistanceToOut(point, direction)));
    } else {
      const auto entry = original->DistanceToIn(point, direction);
      VECGEOM_ASSERT(ApproxEqual(entry, converted->DistanceToIn(point, direction)));
      if (entry >= 0 && entry < kInfLength) {
        const auto surface = point + entry * direction;
        VECGEOM_ASSERT(converted->Inside(surface) == kSurface);
        Vec3D_t originalNormal, convertedNormal;
        VECGEOM_ASSERT(original->Normal(surface, originalNormal));
        VECGEOM_ASSERT(converted->Normal(surface, convertedNormal));
        VECGEOM_ASSERT(originalNormal.Cross(convertedNormal).Mag2() < 1.e-16);
        VECGEOM_ASSERT(
            ApproxEqual(original->DistanceToOut(surface, direction), converted->DistanceToOut(surface, direction)));
      }
    }
  }
}

void TestScaledBooleanUnlimitedStep()
{
  // Scaling an unlimited query must not turn the finite maximum sentinel into
  // IEEE infinity: subtraction would then try to walk a missed constituent.
  auto *base = (new LogicalVolume(new UnplacedBox(2., 2., 2.)))->Place();
  auto *hole = (new LogicalVolume(new UnplacedBox(0.5, 0.5, 5.)))->Place();
  UnplacedBooleanVolume<kSubtraction> cut(kSubtraction, base, hole);
  UnplacedScaledShape scaledCut(&cut, 0.5, 1., 1.);
  for (Precision limit : {Precision(kInfLength), Precision(0.75 * kInfLength), Precision(100.)}) {
    VECGEOM_ASSERT(scaledCut.DistanceToIn(Vec3D_t(10., 10., 0.), Vec3D_t(1., 0., 0.), limit) == kInfLength);
    VECGEOM_ASSERT(
        ApproxEqual<Precision>(scaledCut.DistanceToOut(Vec3D_t(-0.75, 0., 0.), Vec3D_t(1., 0., 0.), limit), 0.5));
  }
}

void TestBooleanFactory()
{
  for (bool transformed : {false, true}) {
    auto const *chain = MakeFactoryChain(8, transformed)->GetUnplacedVolume();
    VECGEOM_ASSERT(BooleanFactory(0).Create(chain) == chain);
    VECGEOM_ASSERT(BooleanFactory(9).Create(chain) == chain);
    BooleanFactory factory(8);
    auto const *converted = factory.Create(chain);
    VECGEOM_ASSERT(converted != chain && factory.Create(chain) == converted);
    VECGEOM_ASSERT(BooleanFactory(8).Create(converted) == converted);
    auto const *node = BooleanHelper::GetBooleanStruct(converted);
    VECGEOM_ASSERT(node && node->fOp == kSubtraction);
    auto const *cutters = dynamic_cast<UnplacedMultiUnion const *>(node->fRightVolume->GetUnplacedVolume());
    VECGEOM_ASSERT(cutters && cutters->GetNumberOfSolids() == 8);
    VECGEOM_ASSERT(node->fLeftScore == 1 && node->fRightScore == 1);
    CompareFactorySolid(chain, converted);

    // A subtraction nested on the right must retain its positive islands.
    auto *host              = (new LogicalVolume(new UnplacedBox(9., 9., 6.)))->Place();
    auto *right             = (new LogicalVolume(chain))->Place(new Transformation3D(1., -1., 0., 0., 0., 17.));
    auto *outer             = new UnplacedBooleanVolume<kSubtraction>(kSubtraction, host, right);
    auto const *outerResult = factory.Create(outer);
    auto const *outerNode   = BooleanHelper::GetBooleanStruct(outerResult);
    VECGEOM_ASSERT(outerNode && BooleanHelper::GetBooleanStruct(outerNode->fRightVolume->GetUnplacedVolume()));
    CompareFactorySolid(outer, outerResult);

    UnplacedScaledShape scaled(right, -1., 1.5, 0.75);
    auto const *scaledResult = factory.Create(&scaled);
    VECGEOM_ASSERT(scaledResult != &scaled && scaledResult->GetType() == ESolidType::scaled);
    CompareFactorySolid(&scaled, scaledResult);
  }

  auto *leaf                  = new LogicalVolume(new UnplacedBox(0.5, 1., 1.));
  VPlacedVolume const *united = leaf->Place(new Transformation3D(-3.5, 0., 0.));
  for (unsigned i = 1; i < 8; ++i) {
    auto *right = leaf->Place(new Transformation3D(-3.5 + i, 0., 0.));
    united      = (new LogicalVolume(new UnplacedBooleanVolume<kUnion>(kUnion, united, right)))->Place();
  }
  BooleanFactory factory(8);
  auto const *multi = dynamic_cast<UnplacedMultiUnion const *>(factory.Create(united->GetUnplacedVolume()));
  VECGEOM_ASSERT(multi && multi->GetNumberOfSolids() == 8);
  CompareFactorySolid(united->GetUnplacedVolume(), multi);
  // The seven internal contacts must remain inside after flattening.
  for (int i = -3; i <= 3; ++i) {
    VECGEOM_ASSERT(multi->Inside(Vec3D_t(i, 0., 0.)) == kInside);
    VECGEOM_ASSERT(ApproxEqual<Precision>(multi->DistanceToOut(Vec3D_t(i, 0., 0.), Vec3D_t(1., 0., 0.)), 4. - i));
  }
  auto *host = (new LogicalVolume(new UnplacedBox(3., 3., 3.)))->Place();
  UnplacedBooleanVolume<kIntersection> common(kIntersection, host, united);
  auto const *convertedCommon = factory.Create(&common);
  VECGEOM_ASSERT(BooleanHelper::GetBooleanStruct(convertedCommon)->fOp == kIntersection);
  CompareFactorySolid(&common, convertedCommon);

  // An unbounded cutter cannot become a component of the finite BVH.
  auto const *seven = MakeFactoryChain(7, false);
  auto *halfSpace   = (new LogicalVolume(new UnplacedHalfSpace(Vec3D_t(0.), Vec3D_t(0., 1., 0.))))->Place();
  UnplacedBooleanVolume<kSubtraction> unboundedCutter(kSubtraction, seven, halfSpace);
  VECGEOM_ASSERT(factory.Create(&unboundedCutter) == &unboundedCutter);
}
} // namespace

void TestSubtractionCoincidentFaceInside()
{
  // CMS csc_ME13AlumFrame: a slot cut from the top face of a block (coincident +y faces) leaves an open groove. On
  // the shared plane the groove mouth is air, its edge a seam of the solid, and the face beyond the slot the solid's
  // own surface, whatever the rounding of the point.
  auto *block = GeoManager::MakeInstance<UnplacedTrd>(432.1, 589.25, 90.2285, 90.2285, 896.5);
  auto *slot  = GeoManager::MakeInstance<UnplacedTrd>(351.1, 508.25, 3.048, 3.048, 815.5);
  LogicalVolume blockLogical(block), slotLogical(slot);
  Transformation3D identity, up(0., 87.1805, 0.);
  std::unique_ptr<VPlacedVolume> a(blockLogical.Place(&identity)), b(slotLogical.Place(&up));
  UnplacedBooleanVolume<kSubtraction> frame(kSubtraction, a.get(), b.get());
  const Precision z = 429.77994009115031, slotHalf = 351.1 + 157.15 * (z + 815.5) / 1631.,
                  blockHalf = 432.1 + 157.15 * (z + 896.5) / 1793.;
  for (Precision dy : {0., 4.e-13, -4.e-13, 3.e-10, -3.e-10}) {
    const Precision y = 90.2285 + dy;
    VECGEOM_ASSERT(frame.Inside(Vec3D_t(-460.41711684151409, y, z)) == kOutside);
    VECGEOM_ASSERT(frame.Inside(Vec3D_t(0., y, z)) == kOutside);
    VECGEOM_ASSERT(frame.Inside(Vec3D_t(slotHalf, y, z)) == kSurface);
    VECGEOM_ASSERT(frame.Inside(Vec3D_t(0.5 * (slotHalf + blockHalf), y, z)) == kSurface);
  }
}

int TestBooleans()
{
  TestDeepSubtractionEntry();
  TestDeepRightSubtractionEntry();
  TestBooleanScoreSaturation();
  TestRightNestedSubtractionEntry();
  TestBooleanLeafScores();
  TestMultiUnionInternalContact();
  TestUnionSharedFaceExit();
  TestUnionInwardSideBand();
  TestMultiUnionExitNormal();
  TestMultiUnionOffBandTranslation();
  TestBooleanExitNormal();
  TestIntersectionEntryProgress();
  TestSubtractionPositiveEntryProgress();
  TestSubtractionCoincidentFaceInside();
  TestScaledBooleanUnlimitedStep();
  TestBooleanFactory();
  double L = 10.; // global scale

  // make a combination of union and subtraction
  // BOX - ( TUBE + TUBE )   aka a box with 2 holes

  UnplacedBox box(L, L, L);
  auto bv = box.Capacity();
  auto ba = box.SurfaceArea();

  GenericUnplacedTube tube(0., 0.9 * L / 4., L, 0., vecgeom::kTwoPi);
  LogicalVolume lbox("box", &box);
  auto placedbox = lbox.Place();

  // test capacity + surface area
  auto tv  = tube.Capacity();
  auto etv = tube.EstimateCapacity(10000000);
  VECGEOM_ASSERT(std::abs(tv - etv) / etv < 1E-3);
  auto ta  = tube.SurfaceArea();
  auto eta = tube.EstimateSurfaceArea(10000000);
  VECGEOM_ASSERT(std::abs(ta - eta) / ta < 1E-2);

  LogicalVolume ltube("tube", &tube);

  double HalfDiagL    = std::sqrt(2.) * L; // Half diagonal length of box
  double QuarterDiagL = HalfDiagL / 2.;

  auto upperhole = ltube.Place(new Transformation3D(-L / 4, -L / 4, 0.));
  auto lowerhole = ltube.Place(new Transformation3D(L / 4, L / 4, 0.));

  UnplacedBooleanVolume<kUnion> holes(kUnion, upperhole, lowerhole); // 2 holes as a union
  LogicalVolume lholes("CombinedTubes", &holes);
  auto placedholes1 = lholes.Place();
  auto placedholes2 = lholes.Place(new Transformation3D(-L / 2, -L / 2, 0.));

  UnplacedBooleanVolume<kSubtraction> boxminusholes(kSubtraction, placedbox, placedholes2);
  LogicalVolume lboxminusholes("CombinedBoolean", &boxminusholes);
  auto placedcombinedboolean = lboxminusholes.Place();

  // Check Extent and cached BBox
  Vec3D_t minExtent, maxExtent, minBBox, maxBBox;
  holes.Extent(minExtent, maxExtent);
  holes.GetBBox(minBBox, maxBBox);
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));
  boxminusholes.Extent(minExtent, maxExtent);
  boxminusholes.GetBBox(minBBox, maxBBox);
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  auto capacity = boxminusholes.Capacity();
  VECGEOM_ASSERT(capacity > 0);
  VECGEOM_ASSERT(std::fabs(capacity - (bv - 2. * tv)) / capacity < 1E-03);

  auto sarea = boxminusholes.SurfaceArea();
  VECGEOM_ASSERT(sarea > 0);
  // ?? VECGEOM_ASSERT(sarea < (ba + 2. * ta));
  VECGEOM_ASSERT(sarea > ba);

  // Tests on the union first

  // Contains
  {
    bool c = placedholes1->Contains(Vec3D_t(0., 0., 0.));
    VECGEOM_ASSERT(!c);
  }
  {
    bool c = placedholes1->Contains(Vec3D_t(-L / 4, -L / 4, 0.));
    VECGEOM_ASSERT(c);
  }
  {
    bool c = placedholes1->Contains(Vec3D_t(L / 4, L / 4, 0.));
    VECGEOM_ASSERT(c);
  }
  {
    UnplacedBox leftBox(1., 1., 1.);
    UnplacedBox rightBox(0.95, 1., 1.);
    LogicalVolume leftLogical("rotated_touch_left", &leftBox);
    LogicalVolume rightLogical("rotated_touch_right", &rightBox);
    auto *left = leftLogical.Place();
    Transformation3D rightTransform(2., -0.9, 0., 90., 0., 0.);
    auto *right = rightLogical.Place(&rightTransform);
    UnplacedBooleanVolume<kUnion> touchingUnion(kUnion, left, right);
    LogicalVolume touchLogical("rotated_touch_union", &touchingUnion);
    auto *placedTouchingUnion = touchLogical.Place();

    // The shared face is internal to the union; the surface/surface normal
    // comparison must use VPlacedVolume::Normal with the Boolean-local point.
    VECGEOM_ASSERT(placedTouchingUnion->Inside(Vec3D_t(1., 0., 0.)) == EInside::kInside);

    // A tangent ray along this internal union face has no constituent entry,
    // yet the subtraction must still recognize an already-inside start.
    UnplacedBox distantCutter(0.1, 0.1, 0.1);
    LogicalVolume distantLogical("distant_cutter", &distantCutter);
    Transformation3D distantTransform(20., 20., 0.);
    auto *placedDistant = distantLogical.Place(&distantTransform);
    UnplacedBooleanVolume<kSubtraction> cutUnion(kSubtraction, placedTouchingUnion, placedDistant);
    const Vec3D_t seamPoint(1., 0., 0.), tangent(0., 0., 1.);
    VECGEOM_ASSERT(cutUnion.Inside(seamPoint) == EInside::kInside);
    VECGEOM_ASSERT(cutUnion.DistanceToIn(seamPoint, tangent) == -1.);
  }
  {
    UnplacedBox leftBox(0.6, 1., 1.);
    UnplacedBox rightBox(1., 2., 1.);
    LogicalVolume leftLogical("rotated_intersection_left", &leftBox);
    LogicalVolume rightLogical("rotated_intersection_right", &rightBox);
    auto *left = leftLogical.Place();
    Transformation3D rightTransform(-0.5, -1.5, 0., 45., 0., 0.);
    auto *right = rightLogical.Place(&rightTransform);
    UnplacedBooleanVolume<kIntersection> rotatedIntersection(kIntersection, left, right);
    LogicalVolume intersectionLogical("rotated_intersection", &rotatedIntersection);
    auto *placedIntersection = intersectionLogical.Place();

    const Precision invSqrt2 = 1. / std::sqrt(2.);
    const Vec3D_t point(invSqrt2 - 0.5, invSqrt2 - 1.5, 0.);
    Vec3D_t normal;
    bool valid = placedIntersection->Normal(point, normal);

    // The point lies on the rotated right constituent only; selecting the
    // surface by SafetyToOut requires transforming the point to constituent
    // local coordinates before comparing safeties.
    VECGEOM_ASSERT(placedIntersection->Inside(point) == EInside::kSurface);
    VECGEOM_ASSERT(valid);
    VECGEOM_ASSERT(normal.Dot(Vec3D_t(invSqrt2, invSqrt2, 0.)) > 1. - 1.e-12);
  }
  {
    UnplacedBox hostBox(2., 2., 2.);
    UnplacedBox slabBox(1., 1., 1.);
    LogicalVolume hostLogical("subtraction_removed_common_face_host", &hostBox);
    LogicalVolume slabLogical("subtraction_removed_common_face_slab", &slabBox);
    auto *host = hostLogical.Place();
    Transformation3D slabTransform(1., 0., 0.);
    auto *slab = slabLogical.Place(&slabTransform);
    UnplacedBooleanVolume<kSubtraction> subtraction(kSubtraction, host, slab);
    LogicalVolume subtractionLogical("subtraction_removed_common_face", &subtraction);
    auto *placedSubtraction = subtractionLogical.Place();

    // The +X face is common to host and cutter, but the cutter removes all
    // material adjacent to that face. It is a rejection candidate for Boolean
    // surface sampling, not a valid surface point of the subtraction result.
    VECGEOM_ASSERT(placedSubtraction->Inside(Vec3D_t(2., 0., 0.)) != EInside::kSurface);
  }
  {
    UnplacedBox hostBox(2., 2., 2.);
    GenericUnplacedTube tangentTube(0., 1., 3., 0., vecgeom::kTwoPi);
    LogicalVolume hostLogical("subtraction_tangent_contact_host", &hostBox);
    LogicalVolume tubeLogical("subtraction_tangent_contact_tube", &tangentTube);
    auto *host = hostLogical.Place();
    Transformation3D tubeTransform(1., 0., 0.);
    auto *tube = tubeLogical.Place(&tubeTransform);
    UnplacedBooleanVolume<kSubtraction> subtraction(kSubtraction, host, tube);
    LogicalVolume subtractionLogical("subtraction_tangent_contact", &subtraction);
    auto *placedSubtraction = subtractionLogical.Place();

    // Exact tangency leaves a zero-angle contact with no well-defined outward
    // Boolean normal. The surface sampler filters with Inside()==kSurface, so
    // this singular candidate must not be accepted as a result surface point.
    VECGEOM_ASSERT(placedSubtraction->Inside(Vec3D_t(2., 0., 0.)) != EInside::kSurface);
  }
  {
    UnplacedBox hostBox(60., 60., 60.);
    UnplacedTorus2 hollowTorus(5., 10., 30., 0., vecgeom::kTwoPi);
    LogicalVolume hostLogical("subtraction_hollow_torus_host", &hostBox);
    LogicalVolume torusLogical("subtraction_hollow_torus_cutter", &hollowTorus);
    auto *host  = hostLogical.Place();
    auto *torus = torusLogical.Place();
    UnplacedBooleanVolume<kSubtraction> subtraction(kSubtraction, host, torus);
    LogicalVolume subtractionLogical("subtraction_hollow_torus", &subtraction);
    auto *placedSubtraction = subtractionLogical.Place();

    const Vec3D_t nearSideNeutral(27.5, 0., std::sqrt(75.) / 2.);
    const Vec3D_t nearSideHollowDir(-0.25, std::sqrt(11. / 12.), -1. / std::sqrt(48.));
    Precision d = placedSubtraction->DistanceToIn(nearSideNeutral, nearSideHollowDir);
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 0.));
    d = placedSubtraction->DistanceToOut(nearSideNeutral, nearSideHollowDir);
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 30.));

    const Vec3D_t apex(30., 0., 5.);
    const Vec3D_t azimuthal(0., 1., 0.);
    const Precision apexExit = std::sqrt((30. + std::sqrt(75.)) * (30. + std::sqrt(75.)) - 30. * 30.);
    d                        = placedSubtraction->DistanceToOut(apex, azimuthal);
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 0.));
    d = placedSubtraction->DistanceToIn(apex, azimuthal);
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, apexExit));
  }

  {
    double d = placedholes1->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(0., 0., 1.));
    VECGEOM_ASSERT(d == kInfLength);
  }

  {
    double d = placedholes1->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(1., 0., 0.));
    VECGEOM_ASSERT(d == kInfLength);
  }

  {
    double d = placedholes1->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(0., 1., 0.));
    VECGEOM_ASSERT(d == kInfLength);
  }

  {
    double d   = placedholes1->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(1., 1., 0.).Normalized());
    double d2  = placedholes1->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(-1., -1., 0.).Normalized());
    double dt1 = lowerhole->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(1., 1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(dt1, d));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, d2));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, QuarterDiagL / 2. - tube.rmax()));
  }

  {
    double d = placedholes1->PlacedDistanceToOut(Vec3D_t(L / 4, L / 4, 0.), Vec3D_t(1., 1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, tube.rmax()));
  }
  {
    double d = placedholes1->PlacedDistanceToOut(Vec3D_t(-L / 4, -L / 4, 0.), Vec3D_t(1., 1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, tube.rmax()));
  }

  // Test the combined boolean
  {
    bool c = placedcombinedboolean->Contains(Vec3D_t(0., 0., 0.));
    VECGEOM_ASSERT(c);
  }
  {
    bool c = placedcombinedboolean->Contains(Vec3D_t(-L / 2, -L / 2, 0.));
    VECGEOM_ASSERT(c);
  }
  {
    bool c = placedcombinedboolean->Contains(Vec3D_t(-3. * L / 4., -3. * L / 4., 0.));
    VECGEOM_ASSERT(!c);
  }
  {
    bool c = placedcombinedboolean->Contains(Vec3D_t(-L / 4., -L / 4., 0.));
    VECGEOM_ASSERT(!c);
  }
  {
    bool c = placedcombinedboolean->Contains(Vec3D_t(+L / 4., +L / 4., 0.));
    VECGEOM_ASSERT(c);
  }
  {
    bool c = placedcombinedboolean->Contains(Vec3D_t(+3 * L / 4., +3. * L / 4., 0.));
    VECGEOM_ASSERT(c);
  }

  // Test the combined boolean DistanceToOut
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(0., 0., 0.), Vec3D_t(1., 0., 0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(0., 0., 0.), Vec3D_t(-1., -0., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(0., 0., 0.), Vec3D_t(-0., -1., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(0., -0., 0.), Vec3D_t(-0., 0., -1.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(-L / 4, 0., 0.), Vec3D_t(0., -1., 0));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, (L / 2. - 2. * tube.rmax()) / 2.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(-L / 4, 0., 0.), Vec3D_t(0., 1., 0));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(-3. * L / 4, 0., 0.), Vec3D_t(0., -1., 0));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, L / 2. + (L / 2. - 2. * tube.rmax()) / 2.));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(-L / 2, -L / 2., 0.), Vec3D_t(1., 1., 0).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, QuarterDiagL / 2. - tube.rmax()));
  }
  {
    double d = placedcombinedboolean->DistanceToOut(Vec3D_t(L, L, 0.), Vec3D_t(-1., -1., 0).Normalized());
    VECGEOM_ASSERT(d > std::sqrt(2) * L && d < std::sqrt(2) * L * 3 / 2.);
  }

  // Test the combined boolean DistanceToIn
  {
    // needs fix
    // double d = placedcombinedboolean->DistanceToIn(Vec3D_t(0., 0., 0.), Vec3D_t(1., 0., 0.));
    // VECGEOM_ASSERT(d <= 0.);
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-20., 0., 0.), Vec3D_t(1., -0., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(0., -20., 0.), Vec3D_t(0., 1., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10.));
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(20., 20., 20.), Vec3D_t(-1., -1., -1.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 10. * std::sqrt(3.)));
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4., -L / 4., 0.), Vec3D_t(-1., -0., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, tube.rmax()));
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4. - tube.rmax(), -L / 4., 0.), Vec3D_t(1., -0., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, 2. * tube.rmax()));
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4., -L / 4., 0.), Vec3D_t(0, -1., -0.));
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, tube.rmax()));
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4., -L / 4., 0.), Vec3D_t(0, -0., -1.));
    VECGEOM_ASSERT(d == kInfLength);
  }
  {
    double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4., -L / 4., 0.), Vec3D_t(-0, -0, -1.));
    VECGEOM_ASSERT(d == kInfLength);
  }
  {
    // needs reworking verification
    // double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4 - tube.rmax(), -L / 4., 0.), Vec3D_t(-0, -0,
    // -1.));
    // VECGEOM_ASSERT(d == kInfLength);
  }
  {
    // needs reworking + verification
    // double d = placedcombinedboolean->DistanceToIn(Vec3D_t(-L / 4 - tube.rmax() - 0.01, -L / 4., 0.), Vec3D_t(-0, -0,
    // -1.));
    // VECGEOM_ASSERT(d <= 0.);
  }

  // Make combined union of the tubes with a slab
  double Lslab = L / 4. * std::sqrt(2.);
  UnplacedBox slab(Lslab, L / 10., L / 10.);
  LogicalVolume lslab("slab", &slab);

  // two disconnetected tubes are now connected via the rotated slab
  UnplacedBooleanVolume<kUnion> tubesandslabunion(kUnion, placedholes1,
                                                  lslab.Place(new Transformation3D(0., 0., 0., 0., 0., 45)));
  auto placedtubesslabunion = (new LogicalVolume("tubesandslabunion", &tubesandslabunion))->Place();

  {
    double d = placedtubesslabunion->PlacedDistanceToOut(Vec3D_t(0., 0., 0.), Vec3D_t(1., 1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, L / 4 * std::sqrt(2) + tube.rmax()));
  }
  {
    double d = placedtubesslabunion->PlacedDistanceToOut(Vec3D_t(-L / 4, -L / 4, 0.), Vec3D_t(1., 1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, L / 2 * std::sqrt(2) + tube.rmax()));
  }
  {
    double d = placedtubesslabunion->PlacedDistanceToOut(Vec3D_t(L / 4, L / 4, 0.), Vec3D_t(1., 1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, tube.rmax()));
  }
  {
    double d =
        placedtubesslabunion->PlacedDistanceToOut(Vec3D_t(-L / 4, -L / 4, 0.), Vec3D_t(-1., -1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, tube.rmax()));
  }
  {
    double d = placedtubesslabunion->PlacedDistanceToOut(Vec3D_t(L / 4, L / 4, 0.), Vec3D_t(-1., -1., 0.).Normalized());
    VECGEOM_ASSERT(ApproxEqual<Precision>(d, L / 2 * std::sqrt(2) + tube.rmax()));
  }

  return 0;
}

int main(int argc, char *argv[]) { return TestBooleans(); }
