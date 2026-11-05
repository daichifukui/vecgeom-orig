// Purpose: Deterministic helper-level tests for extracted shape contract logic.

#undef NDEBUG

#include "VecGeom/base/FpeEnable.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "VecGeom/base/Assert.h"
#include "VecGeomTest/ApproxEqual.h"
#include "VecGeomTest/ShapeContractChecks.h"
#include "VecGeomTest/ShapeOffBandChecks.h"
#include "VecGeomTest/ShapeSafetyUsefulnessChecks.h"
#include "VecGeomTest/ShapeSampleSet.h"
#include "VecGeomTest/TestCaseCone.h"
#include "VecGeomTest/TestCaseSolids.h"
#include "VecGeomTest/TestCaseSphere.h"
#include "VecGeomTest/TestCaseTube.h"

using vecgeom::Precision;
using Vec_t = vecgeom::Vector3D<Precision>;

namespace {

struct ScriptedProfile {
  vecgeom::EnumInside inside_result = vecgeom::EnumInside::kSurface;
  bool valid_normal                 = true;
  bool write_exit_normal            = true;
  bool exit_left_behind             = false;
  Vec_t normal                      = Vec_t(1., 0., 0.);
  Precision distance_to_in          = 0.;
  Precision distance_to_out         = -1.;
  Precision safety_to_in            = 0.;
  Precision safety_to_out           = 0.;
  Precision approach_solid          = 0.;
};

// This scripted stand-in lets the helper tests assert exact convention-bit and
// violation behavior without duplicating the many geometry-specific ray tables
// already maintained in TestBox, TestTube, and related unit tests.
class ScriptedContractVolume {
public:
  class FakeUnplacedVolume {
  public:
    explicit FakeUnplacedVolume(ScriptedContractVolume const &owner) : fOwner(owner) {}

    Precision ApproachSolid(const Vec_t &point, const Vec_t &) const { return fOwner.ProfileFor(point).approach_solid; }

  private:
    ScriptedContractVolume const &fOwner;
  };

  ScriptedContractVolume() : fUnplaced(*this) {}

  void SetProfile(int key, const ScriptedProfile &profile)
  {
    VECGEOM_ASSERT(key >= 0);
    VECGEOM_ASSERT(key < static_cast<int>(fProfiles.size()));
    fProfiles[key] = profile;
  }

  vecgeom::EnumInside Inside(const Vec_t &point) const { return ProfileFor(point).inside_result; }

  bool Normal(const Vec_t &point, Vec_t &normal) const
  {
    auto const &profile = ProfileFor(point);
    normal              = profile.normal;
    return profile.valid_normal;
  }

  Precision DistanceToIn(const Vec_t &point, const Vec_t &) const { return ProfileFor(point).distance_to_in; }

  Precision SafetyToIn(const Vec_t &point) const { return ProfileFor(point).safety_to_in; }

  Precision SafetyToOut(const Vec_t &point) const { return ProfileFor(point).safety_to_out; }

  Precision DistanceToOut(const Vec_t &point, const Vec_t &) const { return ProfileFor(point).distance_to_out; }

  Precision DistanceToOut(const Vec_t &point, const Vec_t &, Vec_t &normal) const
  {
    auto const &profile = ProfileFor(point);
    normal              = profile.normal;
    return profile.distance_to_out;
  }

  Precision DistanceToOut(const Vec_t &point, const Vec_t &, Precision, vecgeom::SurfaceHitView<Precision> *hit) const
  {
    auto const &profile = ProfileFor(point);
    hit->SetLeftBehind(profile.exit_left_behind);
    if (profile.distance_to_out >= 0. && profile.distance_to_out < vecgeom::kInfLength && profile.write_exit_normal)
      hit->SetNormal(profile.normal);
    return profile.distance_to_out;
  }

  void Extent(Vec_t &min, Vec_t &max) const
  {
    min = Vec_t(-2., -2., -2.);
    max = Vec_t(2., 2., 2.);
  }

  FakeUnplacedVolume const *GetUnplacedVolume() const { return &fUnplaced; }

private:
  ScriptedProfile const &ProfileFor(const Vec_t &point) const
  {
    const int key = static_cast<int>(point.x());
    VECGEOM_ASSERT(key >= 0);
    VECGEOM_ASSERT(key < static_cast<int>(fProfiles.size()));
    return fProfiles[key];
  }

  std::array<ScriptedProfile, 8> fProfiles;
  FakeUnplacedVolume fUnplaced;
};

class OutsideBoundingBoxMissVolume {
public:
  class FakeUnplacedVolume {
  public:
    explicit FakeUnplacedVolume(OutsideBoundingBoxMissVolume const &) {}

    Precision ApproachSolid(const Vec_t &, const Vec_t &) const { return vecgeom::kInfLength; }
  };

  OutsideBoundingBoxMissVolume() : fUnplaced(*this) {}

  vecgeom::EnumInside Inside(const Vec_t &) const { return vecgeom::EnumInside::kOutside; }

  bool Normal(const Vec_t &, Vec_t &) const { return false; }

  Precision DistanceToIn(const Vec_t &point, const Vec_t &) const
  {
    ++fDistanceToInCalls;
    VECGEOM_ASSERT(std::isfinite(point.x()));
    VECGEOM_ASSERT(std::isfinite(point.y()));
    VECGEOM_ASSERT(std::isfinite(point.z()));
    return vecgeom::kInfLength;
  }

  Precision SafetyToIn(const Vec_t &) const { return 1.; }

  Precision SafetyToOut(const Vec_t &) const { return -1.; }

  Precision DistanceToOut(const Vec_t &, const Vec_t &, Vec_t &) const { return -1.; }

  void Extent(Vec_t &min, Vec_t &max) const
  {
    min = Vec_t(-2., -2., -2.);
    max = Vec_t(2., 2., 2.);
  }

  FakeUnplacedVolume const *GetUnplacedVolume() const { return &fUnplaced; }

  int DistanceToInCalls() const { return fDistanceToInCalls; }

private:
  mutable int fDistanceToInCalls = 0;
  FakeUnplacedVolume fUnplaced;
};

class GrazingSurfaceVolume {
public:
  explicit GrazingSurfaceVolume(Precision zero_band                = static_cast<Precision>(vecgeom::kTolerance),
                                vecgeom::EnumInside material_probe = vecgeom::EnumInside::kInside)
      : fZeroBand(zero_band), fMaterialProbe(material_probe)
  {
  }

  vecgeom::EnumInside Inside(const Vec_t &point) const
  {
    return std::abs(point.y()) > vecgeom::test::ShapeTangentialProbeStep(vecgeom::kTolerance)
               ? fMaterialProbe
               : vecgeom::EnumInside::kSurface;
  }

  bool Normal(const Vec_t &, Vec_t &normal) const
  {
    normal = Vec_t(1., 0., 0.);
    return true;
  }

  Precision DistanceToIn(const Vec_t &, const Vec_t &direction) const
  {
    return std::fabs(direction.x()) <= fZeroBand ? 0. : 1.;
  }

  Precision SafetyToIn(const Vec_t &) const { return 0.; }

  Precision SafetyToOut(const Vec_t &) const { return 0.; }

  Precision DistanceToOut(const Vec_t &, const Vec_t &direction, Vec_t &normal) const
  {
    normal = Vec_t(1., 0., 0.);
    return std::fabs(direction.x()) <= fZeroBand ? 0. : 2.;
  }

  void Extent(Vec_t &min, Vec_t &max) const
  {
    min = Vec_t(-2., -2., -2.);
    max = Vec_t(2., 2., 2.);
  }

private:
  Precision fZeroBand = static_cast<Precision>(vecgeom::kTolerance);
  vecgeom::EnumInside fMaterialProbe;
};

class ShallowSurfaceVolume {
public:
  enum class Mode { kHappyPath, kMissInward, kLateOutward, kNegativeOutward, kToleranceNegativeOutward };

  explicit ShallowSurfaceVolume(Mode mode) : fMode(mode) {}

  // Material fills x < 1, so a shallow inward continuation reaches the interior.
  vecgeom::EnumInside Inside(const Vec_t &point) const
  {
    if (point.x() < 1. - vecgeom::kTolerance) return vecgeom::EnumInside::kInside;
    if (point.x() > 1. + vecgeom::kTolerance) return vecgeom::EnumInside::kOutside;
    return vecgeom::EnumInside::kSurface;
  }

  bool Normal(const Vec_t &, Vec_t &normal) const
  {
    normal = Vec_t(1., 0., 0.);
    return true;
  }

  Precision DistanceToIn(const Vec_t &, const Vec_t &direction) const
  {
    if (direction.x() < 0.) return fMode == Mode::kMissInward ? vecgeom::kInfLength : 0.;
    return 1.;
  }

  Precision SafetyToIn(const Vec_t &) const { return 0.; }

  Precision SafetyToOut(const Vec_t &) const { return 0.; }

  Precision DistanceToOut(const Vec_t &, const Vec_t &direction, Vec_t &normal) const
  {
    normal = Vec_t(1., 0., 0.);
    if (direction.x() < 0.) return 2.;
    if (direction.x() > 0.) {
      if (fMode == Mode::kLateOutward) return 2.;
      if (fMode == Mode::kNegativeOutward) return -1.;
      if (fMode == Mode::kToleranceNegativeOutward) {
        return -static_cast<Precision>(0.5) * vecgeom::test::ShapeSurfaceNegativeDistanceTolerance(vecgeom::kTolerance);
      }
      return 0.;
    }
    return 2.;
  }

  void Extent(Vec_t &min, Vec_t &max) const
  {
    min = Vec_t(-2., -2., -2.);
    max = Vec_t(2., 2., 2.);
  }

private:
  Mode fMode = Mode::kHappyPath;
};

auto MakeDistanceToOutCaller()
{
  return [](ScriptedContractVolume const *volume, const Vec_t &point, const Vec_t &direction, Vec_t &normal) {
    return volume->DistanceToOut(point, direction, normal);
  };
}

auto MakeBoundingBoxMissDistanceToOutCaller()
{
  return [](OutsideBoundingBoxMissVolume const *volume, const Vec_t &point, const Vec_t &direction, Vec_t &normal) {
    return volume->DistanceToOut(point, direction, normal);
  };
}

auto MakeGrazingSurfaceDistanceToOutCaller()
{
  return [](GrazingSurfaceVolume const *volume, const Vec_t &point, const Vec_t &direction, Vec_t &normal) {
    return volume->DistanceToOut(point, direction, normal);
  };
}

auto MakeShallowSurfaceDistanceToOutCaller()
{
  return [](ShallowSurfaceVolume const *volume, const Vec_t &point, const Vec_t &direction, Vec_t &normal) {
    return volume->DistanceToOut(point, direction, normal);
  };
}

Precision SolidToleranceForCase(const char *case_name)
{
  auto const *solid_case = vecgeom::test::FindTestCaseSolid(case_name);
  VECGEOM_ASSERT(solid_case != nullptr);
  return solid_case->solid_tolerance;
}

vecgeom::test::ShapeSurfaceCheckOptions SurfaceDistanceToOutFiniteOptions()
{
  vecgeom::test::ShapeSurfaceCheckOptions options;
  options.require_surface_distance_to_out_finite = true;
  return options;
}

vecgeom::test::ShapeSurfaceCheckOptions ShallowSurfaceOptions()
{
  vecgeom::test::ShapeSurfaceCheckOptions options;
  options.require_surface_distance_to_out_finite = true;
  options.enable_shallow_surface_rays            = true;
  return options;
}

vecgeom::test::ShapeSampleSet MakeManualSamples(const std::vector<std::pair<Vec_t, Vec_t>> &inside_samples,
                                                const std::vector<std::pair<Vec_t, Vec_t>> &surface_samples,
                                                const std::vector<std::pair<Vec_t, Vec_t>> &outside_samples)
{
  vecgeom::test::ShapeSampleSet samples;
  samples.max_points_inside  = static_cast<int>(inside_samples.size());
  samples.max_points_surface = static_cast<int>(surface_samples.size());
  samples.max_points_edge    = 0;
  samples.max_points_outside = static_cast<int>(outside_samples.size());

  samples.offset_inside  = 0;
  samples.offset_surface = samples.max_points_inside;
  samples.offset_edge    = samples.offset_surface + samples.max_points_surface;
  samples.offset_outside = samples.offset_edge + samples.max_points_edge;

  samples.points.reserve(samples.max_points_inside + samples.max_points_surface + samples.max_points_outside);
  samples.directions.reserve(samples.points.capacity());

  auto append_samples = [&samples](const std::vector<std::pair<Vec_t, Vec_t>> &entries) {
    for (auto const &entry : entries) {
      samples.points.push_back(entry.first);
      samples.directions.push_back(entry.second);
    }
  };

  append_samples(inside_samples);
  append_samples(surface_samples);
  append_samples(outside_samples);
  return samples;
}

const vecgeom::test::ShapeViolation *FindViolation(const vecgeom::test::ShapeCheckResult &result, const char *message)
{
  for (auto const &violation : result.Violations()) {
    if (violation.message == message) return &violation;
  }
  return nullptr;
}

void CheckSurfaceDistanceToInEnteringBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 1.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  surface_profile.valid_normal    = true;
  volume.SetProfile(1, surface_profile);
  // The ray reaches material, so a late entry is a real violation.
  ScriptedProfile interior_profile;
  interior_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, interior_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(-1., 0., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckSurfaceConventions(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(),
                                                       sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceDistanceToInEntering));
  VECGEOM_ASSERT(result.CountErrors() == 1);
  VECGEOM_ASSERT(result.CountViolationTypes() == 1);

  auto const *violation = FindViolation(
      result, "DistanceToIn for Surface Point entering into the Shape should be 0 within tolerance (VecGeom "
              "convention)");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSurfaceDistanceToInEntering);
  VECGEOM_ASSERT(violation->count == 1);
  VECGEOM_ASSERT(violation->displayed_occurrences.size() == 1);
  VECGEOM_ASSERT(violation->displayed_occurrences.front().context.sample_index == samples.offset_surface);
  VECGEOM_ASSERT(violation->displayed_occurrences.front().context.sample_group ==
                 vecgeom::test::ShapeSampleCategory::kSurface);
  VECGEOM_ASSERT(vecgeom::test::ApproxEqual(violation->displayed_occurrences.front().point, Vec_t(1., 0., 0.)));
  VECGEOM_ASSERT(vecgeom::test::ApproxEqual(violation->displayed_occurrences.front().direction, Vec_t(-1., 0., 0.)));
  VECGEOM_ASSERT(vecgeom::test::ApproxEqual<Precision>(violation->displayed_occurrences.front().distance, 1.));

  auto replay = vecgeom::test::ReplayShapeConventionSample(&volume, view, samples.offset_surface, vecgeom::kTolerance,
                                                           MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.context.sample_index == samples.offset_surface);
  VECGEOM_ASSERT(replay.context.sample_group == vecgeom::test::ShapeSampleCategory::kSurface);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSurfaceDistanceToInEntering);
  VECGEOM_ASSERT(replay.failures.front().message ==
                 "DistanceToIn for Surface Point entering into the Shape should be 0 within tolerance (VecGeom "
                 "convention)");
}

void CheckWrongSideConventionBits()
{
  ScriptedContractVolume volume;
  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = 0.;
  inside_profile.distance_to_out = 2.;
  inside_profile.safety_to_in    = 1.;
  inside_profile.safety_to_out   = 1.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = 2.;
  outside_profile.safety_to_in    = 1.;
  outside_profile.safety_to_out   = 1.;
  volume.SetProfile(2, outside_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(0., 1., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);
  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeConventionChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

#ifdef VECGEOM_NO_WRONGSIDE_CONV
  VECGEOM_ASSERT(summary.Passed());
  VECGEOM_ASSERT(summary.score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);
#else
  const std::uint64_t expected_score = (std::uint64_t(1) << vecgeom::test::kInsideDistanceToIn) |
                                       (std::uint64_t(1) << vecgeom::test::kInsideSafetyToIn) |
                                       (std::uint64_t(1) << vecgeom::test::kOutsideDistanceToOut) |
                                       (std::uint64_t(1) << vecgeom::test::kOutsideSafetyToOut);
  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == expected_score);
  VECGEOM_ASSERT(result.CountErrors() == 4);
  VECGEOM_ASSERT(result.CountViolationTypes() == 4);
#endif
}

void CheckOutsideDistanceToInBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 0.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 1.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  auto samples = MakeManualSamples({}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckOutsideConventions(&volume, view, MakeDistanceToOutCaller(), sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kOutsideDistanceToIn));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "DistanceToIn for Outside Point should be > 0.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->count == 1);
}

void CheckAggregatedSummaryAcrossFamilies()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = -1.;
  inside_profile.distance_to_out = vecgeom::kInfLength;
  inside_profile.safety_to_in    = -1.;
  inside_profile.safety_to_out   = 1.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 1.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  surface_profile.valid_normal    = true;
  volume.SetProfile(1, surface_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 0.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 1.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(0., 1., 0.)}}, {{Vec_t(1., 0., 0.), Vec_t(-1., 0., 0.)}},
                                   {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeConventionChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(!summary.surface_points_passed);
  VECGEOM_ASSERT(!summary.inside_points_passed);
  VECGEOM_ASSERT(!summary.outside_points_passed);

  const std::uint64_t expected_score = (std::uint64_t(1) << vecgeom::test::kSurfaceDistanceToInEntering) |
                                       (std::uint64_t(1) << vecgeom::test::kInsideDistanceToOut) |
                                       (std::uint64_t(1) << vecgeom::test::kOutsideDistanceToIn);
  VECGEOM_ASSERT(summary.score == expected_score);
  VECGEOM_ASSERT(result.CountErrors() == 3);
  VECGEOM_ASSERT(result.CountViolationTypes() == 3);
}

void CheckSurfaceRayNotBothZeroBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = false;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 0.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed =
      vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0., MakeDistanceToOutCaller(), sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceRayNotBothZero));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "DistanceToIn and DistanceToOut cannot both be zero for Surface ray.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSurfaceRayNotBothZero);

  auto replay = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance, 0.,
                                                        MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(!replay.valid_normal);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSurfaceRayNotBothZero);
}

void CheckSurfaceDistanceToOutFiniteBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = false;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 1.;
  surface_profile.distance_to_out = vecgeom::kInfLength;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  const auto options = SurfaceDistanceToOutFiniteOptions();
  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0., MakeDistanceToOutCaller(),
                                                  sink, score, options);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceDistanceToOutFinite));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "DistanceToOut for Surface ray must be finite.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSurfaceDistanceToOutFinite);

  auto replay = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance, 0.,
                                                        MakeDistanceToOutCaller(), options);
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSurfaceDistanceToOutFinite);
}

void CheckSurfaceDistanceToOutRejectsNegativeBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = false;
  surface_profile.distance_to_in  = 1.;
  surface_profile.distance_to_out = -1.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;
  const auto options  = SurfaceDistanceToOutFiniteOptions();
  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0., MakeDistanceToOutCaller(),
                                                  sink, score, options);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceDistanceToOutFinite));
}

void CheckSurfaceDistanceToOutAllowsToleranceNegativeBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = false;
  surface_profile.distance_to_in  = 1.;
  surface_profile.distance_to_out = -static_cast<Precision>(0.5) * vecgeom::kTolerance;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;
  const auto options  = SurfaceDistanceToOutFiniteOptions();
  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0., MakeDistanceToOutCaller(),
                                                  sink, score, options);

  VECGEOM_ASSERT(passed);
  VECGEOM_ASSERT(score == 0);
}

void CheckSurfaceGrazingNotBothZeroBit()
{
  GrazingSurfaceVolume volume;

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(1., 1., 0.).Unit()}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0.,
                                                  MakeGrazingSurfaceDistanceToOutCaller(), sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceGrazingNotBothZero));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "DistanceToIn and DistanceToOut cannot both be zero for grazing Surface ray.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSurfaceGrazingNotBothZero);

  auto replay = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance, 0.,
                                                        MakeGrazingSurfaceDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.valid_normal);
  VECGEOM_ASSERT(replay.surface_kind == vecgeom::test::ShapeSurfaceKind::kSmooth);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSurfaceGrazingNotBothZero);
}

void CheckSurfaceGrazingAllowsSurfaceBandAndOutside()
{
  // Rounded tangents with no definite material ahead may report two zeros.
  // CheckSurfaceGrazingNotBothZeroBit retains the negative control for material.
  for (auto classification : {vecgeom::EnumInside::kSurface, vecgeom::EnumInside::kOutside}) {
    GrazingSurfaceVolume volume(vecgeom::kTolerance, classification);
    auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(1., 1., 0.).Unit()}}, {});
    auto view    = vecgeom::test::MakeShapeContractSampleView(samples);
    auto replay  = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance,
                                                           0., MakeGrazingSurfaceDistanceToOutCaller());
    VECGEOM_ASSERT(replay.grazing_distance_to_in == 0.);
    VECGEOM_ASSERT(replay.grazing_distance_to_out == 0.);
    VECGEOM_ASSERT(replay.Passed());
    VECGEOM_ASSERT(replay.checked_tangential_material_continuation);
    VECGEOM_ASSERT(replay.tangential_material_probe_inside == classification);
  }
}

void CheckSurfaceGrazingAllowsLaterBooleanEntry()
{
  auto volume = vecgeom::test::MakeBooleanNestedTransformedSubtractionTestSolid();
  // The farther tangent probe enters material after leaving a nearby cutter
  // edge; it does not prove immediate material continuation from this start.
  const Vec_t point(3.9320594215893512, 2.0392155646202075, .94077143790744833);
  const Vec_t direction(.028354431352223229, .80113902706990914, -.5978062274083229);
  auto samples = MakeManualSamples({}, {{point, direction}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);
  auto caller  = [](auto const *shape, auto const &p, auto const &d, auto &n) { return shape->DistanceToOut(p, d, n); };
  auto replay = vecgeom::test::ReplayShapeSurfaceSample(volume.get(), view, samples.offset_surface, vecgeom::kTolerance,
                                                        0., caller);
  VECGEOM_ASSERT(replay.Passed());
}

void CheckSurfaceShallowInwardBit()
{
  ShallowSurfaceVolume volume(ShallowSurfaceVolume::Mode::kMissInward);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  const auto options = ShallowSurfaceOptions();
  bool passed        = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0.,
                                                         MakeShallowSurfaceDistanceToOutCaller(), sink, score, options);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceShallowInward));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "DistanceToIn for shallow inward Surface ray should be 0 within tolerance.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSurfaceShallowInward);

  auto replay = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance, 0.,
                                                        MakeShallowSurfaceDistanceToOutCaller(), options);
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.checked_shallow_rays);
  VECGEOM_ASSERT(replay.shallow_inward_distance_to_in == vecgeom::kInfLength);
  VECGEOM_ASSERT(replay.shallow_inward_distance_to_out > vecgeom::kTolerance);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSurfaceShallowInward);
}

void CheckSurfaceShallowOutwardBit()
{
  ShallowSurfaceVolume volume(ShallowSurfaceVolume::Mode::kLateOutward);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  const auto options = ShallowSurfaceOptions();
  bool passed        = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0.,
                                                         MakeShallowSurfaceDistanceToOutCaller(), sink, score, options);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceShallowOutward));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "DistanceToOut for shallow outward Surface ray should be 0 within tolerance.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSurfaceShallowOutward);

  auto replay = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance, 0.,
                                                        MakeShallowSurfaceDistanceToOutCaller(), options);
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.checked_shallow_rays);
  VECGEOM_ASSERT(replay.shallow_outward_distance_to_out > 1.);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSurfaceShallowOutward);
}

void CheckSurfaceShallowOutwardRejectsNegativeBit()
{
  ShallowSurfaceVolume volume(ShallowSurfaceVolume::Mode::kNegativeOutward);
  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;
  vecgeom::test::ShapeSurfaceCheckOptions options;
  options.enable_shallow_surface_rays = true;
  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0.,
                                                  MakeShallowSurfaceDistanceToOutCaller(), sink, score, options);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kSurfaceShallowOutward));
}

void CheckSurfaceShallowOutwardAllowsToleranceNegativeBit()
{
  ShallowSurfaceVolume volume(ShallowSurfaceVolume::Mode::kToleranceNegativeOutward);
  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(0., 1., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;
  vecgeom::test::ShapeSurfaceCheckOptions options;
  options.enable_shallow_surface_rays = true;
  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0.,
                                                  MakeShallowSurfaceDistanceToOutCaller(), sink, score, options);

  VECGEOM_ASSERT(passed);
  VECGEOM_ASSERT(score == 0);
}

/// Surface-point check of one sample with the production shallow-ray options; `inject` replaces the DistanceToOut of
/// the shallow outward ray (outward normal `normal`) when >= 0.
std::uint64_t ShallowOutwardScore(vecgeom::VPlacedVolume const &volume, const Vec_t &point, const Vec_t &direction,
                                  const Vec_t &normal, Precision inject)
{
  auto samples = MakeManualSamples({}, {{point, direction}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);
  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score                             = 0;
  auto options                                    = ShallowSurfaceOptions();
  options.enable_tangential_material_continuation = true;
  auto distance_to_out = [&](const vecgeom::VPlacedVolume *placed, const Vec_t &p, const Vec_t &d, Vec_t &n) {
    const Precision projection = d.Dot(normal);
    if (inject >= 0. && p == point && projection > 0. && projection < 1.e-6) return inject;
    const Precision distance = placed->DistanceToOut(p, d);
    if (distance >= 0. && distance < vecgeom::kInfLength) placed->Normal(p + distance * d, n);
    return distance;
  };
  vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, 0., distance_to_out, sink, score, options);
  return score;
}

void CheckSurfaceShallowOutwardSkippedRecessBit()
{
  // A shallow outward ray along r = 10 crosses an empty recess (r <= 9) for 0.1 < z < top before material resumes.
  // The last start, 300 tolerances below a 500-tolerance recess (beyond the tangential edge probes), makes the
  // excursion short enough to be scanned rather than rejected for its length.
  constexpr std::uint64_t kShallowOutwardBit = std::uint64_t(1) << vecgeom::test::kSurfaceShallowOutward;
  const Vec_t direction(0., 0., 1.), normal(1., 0., 0.);
  const std::pair<Precision, Precision> starts_tops[] = {
      {0., .5}, {0., .101}, {.1 - 300. * vecgeom::kTolerance, .1 + 500. * vecgeom::kTolerance}};
  for (auto const &[start, top] : starts_tops) {
    const Precision r[] = {0., 10., 10., 9., 9., 11., 11., 0.};
    const Precision z[] = {-2., -2., .1, .1, top, top, 2., 2.};
    vecgeom::SimpleGenericPolycone recess("test-generic-polycone-recess", 0., vecgeom::kTwoPi, 8, r, z);
    const Vec_t point(10., 0., start);
    VECGEOM_ASSERT(ShallowOutwardScore(recess, point, direction, normal, -1.) == 0);
    // An exit that skips the recess must not pass as a concave-surface continuation.
    VECGEOM_ASSERT(ShallowOutwardScore(recess, point, direction, normal, 2. - start) & kShallowOutwardBit);
  }
}

void CheckSurfaceShallowOutwardConcaveApexContinuation()
{
  // Near the inner cone apex the shallow outward ray enters the bore far less than kTolerance deep and continues in
  // material up to the outer cone.
  vecgeom::SimpleCone cone("test-cone-halfhollow-taper", 0., 5., 45., 50., 12.5, 0., vecgeom::kTwoPi);
  const Vec_t points[]     = {Vec_t(-0.004081329693063785, -0.0039160720130838348, -12.496857653228385),
                              Vec_t(-0.0045875955153276563, -0.0013747853997455577, -12.497339354743421)};
  const Vec_t directions[] = {Vec_t(0.15421231682411884, -0.73612372162514039, 0.65904508783579474),
                              Vec_t(-0.6951449216824086, 0.22882791349382936, -0.68147730986821453)};
  constexpr std::uint64_t kShallowOutwardBit = std::uint64_t(1) << vecgeom::test::kSurfaceShallowOutward;
  for (int i = 0; i < 2; ++i) {
    Vec_t normal;
    VECGEOM_ASSERT(cone.Normal(points[i], normal));
    VECGEOM_ASSERT(ShallowOutwardScore(cone, points[i], directions[i], normal, -1.) == 0);
    // A continuation that stops in material, short of the exit through the outer cone, is not accepted.
    VECGEOM_ASSERT(ShallowOutwardScore(cone, points[i], directions[i], normal, 5.) & kShallowOutwardBit);
  }
  // A rounded near-generator chord stays in the band and may report the real exit.
  vecgeom::SimpleCone almostCylinder("test-cone-rounded-generator", 31.35, 34.25, 31.0480849430644, 34.25, 20.19, 0.,
                                     vecgeom::kTwoPi);
  const Vec_t point(26.102114725734921, 16.899390937540375, 13.892099865688973);
  const Vec_t direction(.58808851332429335, .59385741204134834, -.5490767475131092);
  Vec_t normal;
  VECGEOM_ASSERT(almostCylinder.Normal(point, normal));
  VECGEOM_ASSERT(ShallowOutwardScore(almostCylinder, point, direction, normal, -1.) == 0);
  VECGEOM_ASSERT(ShallowOutwardScore(almostCylinder, point, direction, normal, 5.) & kShallowOutwardBit);
}

void CheckSurfaceGrazingToleranceTiltsRay()
{
  constexpr Precision kZeroBand         = 1.e-5;
  constexpr Precision kGrazingTolerance = 1.e-4;
  GrazingSurfaceVolume volume(kZeroBand);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(1., 1., 0.).Unit()}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckSurfacePoints(&volume, view, vecgeom::kTolerance, kGrazingTolerance,
                                                  MakeGrazingSurfaceDistanceToOutCaller(), sink, score);

  VECGEOM_ASSERT(passed);
  VECGEOM_ASSERT(score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);

  auto replay = vecgeom::test::ReplayShapeSurfaceSample(&volume, view, samples.offset_surface, vecgeom::kTolerance,
                                                        kGrazingTolerance, MakeGrazingSurfaceDistanceToOutCaller());
  VECGEOM_ASSERT(replay.Passed());
  VECGEOM_ASSERT(replay.grazing_tolerance == kGrazingTolerance);
  VECGEOM_ASSERT(std::fabs(replay.grazing_direction.x()) > kZeroBand);
}

void CheckPreferredTangentIsOrthogonalNearNormal()
{
  // Reproduced by the 10M Hype surface sweep. Subtraction followed by
  // normalization amplified the normal residual in this nearly parallel pair.
  const Vec_t normal = Vec_t(0.75911038649005091, 0.44841548744670007, 0.47188448982866998).Unit();
  const Vec_t direction(-0.76293012156091755, -0.44749046594821817, -0.46657251580058828);
  for (Vec_t preferred : {direction, normal, -normal}) {
    Vec_t tangent;
    VECGEOM_ASSERT(vecgeom::test::BuildPreferredTangentialDirection(normal, preferred, tangent));
    VECGEOM_ASSERT(std::abs(tangent.Mag2() - 1.) < 8. * vecgeom::kEpsilon);
    VECGEOM_ASSERT(std::abs(tangent.Dot(normal)) < 8. * vecgeom::kEpsilon);
  }
}

void CheckCurvedSurfaceDetectorReprojectsSphereAndTubeTangentialProbes()
{
  auto check_curved_surface = [](const vecgeom::VPlacedVolume &volume, const Vec_t &surface_point,
                                 Precision solid_tolerance) {
    VECGEOM_ASSERT(volume.Inside(surface_point) == vecgeom::EnumInside::kSurface);

    Vec_t normal(0., 0., 0.);
    VECGEOM_ASSERT(volume.Normal(surface_point, normal));
    VECGEOM_ASSERT(normal.Mag2() > 0.);
    normal.Normalize();

    std::vector<vecgeom::EnumInside> probe_results;
    std::vector<vecgeom::test::ShapeTangentialProbeReplay> probe_details;
    auto kind = vecgeom::test::DetectSurfaceKind(&volume, surface_point, normal, solid_tolerance, &probe_results,
                                                 &probe_details);

    VECGEOM_ASSERT(kind == vecgeom::test::ShapeSurfaceKind::kSmooth);
    VECGEOM_ASSERT(probe_details.size() == 8);

    for (auto const &probe : probe_details) {
      VECGEOM_ASSERT(probe.probe_inside_result != vecgeom::EnumInside::kInside);
      VECGEOM_ASSERT(probe.reprojection_distance < vecgeom::kInfLength);
      VECGEOM_ASSERT(probe.boundary_inside_result == vecgeom::EnumInside::kSurface);
      VECGEOM_ASSERT(probe.valid_normal);
      VECGEOM_ASSERT(probe.normal_dot_reference > static_cast<Precision>(0.95));
    }
  };

  auto sphere = vecgeom::test::MakeSphereThinShellTestSolid();
  check_curved_surface(*sphere, Vec_t(100., 0., 0.), SolidToleranceForCase("sphere_thin_shell"));

  auto tube = vecgeom::test::MakeTubeFullPhiTestSolid();
  check_curved_surface(*tube, Vec_t(10., 0., 0.), SolidToleranceForCase("tube_fullphi"));
}

void CheckConeClosingRingSurfaceNormalReplay()
{
  auto cone = vecgeom::test::MakeConeClosingRingTestSolid();

  const Vec_t point(-68.59458893161288, -1453.602432155816, 178.65000000000009);
  const Vec_t direction(0.76816543155439787, 0.6314785050975541, -0.10562559994908471);

  VECGEOM_ASSERT(cone->Inside(point) == vecgeom::EnumInside::kSurface);

  auto samples = MakeManualSamples({}, {{point, direction}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  auto distance_to_out = [](const vecgeom::VPlacedVolume *volume, const Vec_t &sample_point, const Vec_t &sample_dir,
                            Vec_t &normal) { return volume->DistanceToOut(sample_point, sample_dir, normal); };

  bool passed = vecgeom::test::CheckSurfaceNormals(cone.get(), view, vecgeom::kConeTolerance, sink, score);

  VECGEOM_ASSERT(passed);
  VECGEOM_ASSERT(score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);

  auto replay = vecgeom::test::ReplayShapeNormalSample(cone.get(), view, samples.offset_surface,
                                                       vecgeom::kConeTolerance, distance_to_out);
  VECGEOM_ASSERT(replay.Passed());
  VECGEOM_ASSERT(replay.valid_normal);
}

void CheckExitNormalAcrossNarrowPhiGap()
{
  auto sphere = vecgeom::test::MakeSphereAlmostFullPhiTestSolid();
  const Vec_t point(1.7407797716236928, 9.4803907667958285, 17.082919682372136);
  const Vec_t direction(-.18009493362164183, -.98082950427456828, .074426463225933742);
  Vec_t normal;
  vecgeom::SurfaceHitView<Precision> hit_info{&normal};
  const Precision distance = sphere->DistanceToOut(point, direction, vecgeom::kInfLength, &hit_info);
  const Vec_t hit          = point + distance * direction;
  // The outward normal crosses a resolved phi gap before a large probe reenters material.
  VECGEOM_ASSERT(sphere->Inside(hit + 2. * vecgeom::kTolerance * normal) == vecgeom::EnumInside::kOutside);
  VECGEOM_ASSERT(sphere->Inside(hit + 25. * vecgeom::kTolerance * normal) == vecgeom::EnumInside::kInside);
  VECGEOM_ASSERT(!vecgeom::test::ExitNormalProbeEnters(sphere.get(), hit, normal, vecgeom::kConeTolerance, distance));
  // The exit-normal caller independently rejects the reversed normal by its ray projection.
  VECGEOM_ASSERT(normal.Dot(direction) > vecgeom::kConeTolerance);
  // A scripted flat boundary whose supplied normal enters material must still be rejected.
  ScriptedContractVolume inward;
  ScriptedProfile profile;
  inward.SetProfile(0, profile);
  profile.inside_result = vecgeom::EnumInside::kInside;
  inward.SetProfile(1, profile);
  VECGEOM_ASSERT(vecgeom::test::ExitNormalProbeEnters(&inward, Vec_t(std::nextafter(1., 0.), 0., 0.), Vec_t(1., 0., 0.),
                                                      vecgeom::kConeTolerance, 10.));
}

void CheckSurfaceNormalValidityBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = false;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(-1., 0., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckSurfaceNormals(&volume, view, vecgeom::kTolerance, sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kNormalSurfaceValid));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "Normal for Surface Point should be valid.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kNormalSurfaceValid);

  auto replay = vecgeom::test::ReplayShapeNormalSample(&volume, view, samples.offset_surface, vecgeom::kTolerance,
                                                       MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(!replay.valid_normal);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kNormalSurfaceValid);
}

void CheckSurfaceNormalUnitLengthBit()
{
  ScriptedContractVolume volume;
  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = true;
  surface_profile.normal          = Vec_t(2., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {{Vec_t(1., 0., 0.), Vec_t(-1., 0., 0.)}}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckSurfaceNormals(&volume, view, vecgeom::kTolerance, sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kNormalSurfaceUnitLength));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "Normal for Surface Point should have unit length.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kNormalSurfaceUnitLength);

  auto replay = vecgeom::test::ReplayShapeNormalSample(&volume, view, samples.offset_surface, vecgeom::kTolerance,
                                                       MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(vecgeom::test::ApproxEqual<Precision>(replay.normal_magnitude, 2.));
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kNormalSurfaceUnitLength);
}

void CheckInsideExitNormalAlwaysWritten()
{
  for (bool supporting : {false, true}) {
    for (bool written : {false, true}) {
      ScriptedContractVolume volume;
      ScriptedProfile profile;
      profile.inside_result     = vecgeom::EnumInside::kInside;
      profile.distance_to_out   = 1.;
      profile.write_exit_normal = written;
      profile.exit_left_behind  = supporting;
      volume.SetProfile(0, profile);
      profile.inside_result = vecgeom::EnumInside::kSurface;
      volume.SetProfile(1, profile);
      auto samples = MakeManualSamples({{Vec_t(0.), Vec_t(1., 0., 0.)}}, {}, {});
      auto view    = vecgeom::test::MakeShapeContractSampleView(samples);
      vecgeom::test::ShapeCheckResult result;
      vecgeom::test::ShapeContractViolationSink sink(result, 1);
      std::uint64_t score = 0;
      const bool passed   = vecgeom::test::CheckInsideExitNormals(&volume, view, vecgeom::kTolerance,
                                                                  MakeDistanceToOutCaller(), sink, score);
      VECGEOM_ASSERT(passed == written);
      VECGEOM_ASSERT(score == (written ? 0 : std::uint64_t(1) << vecgeom::test::kNormalInsideExitUnitLength));
    }
  }
}

void CheckInsideExitNormalOrientationBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = -1.;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_in    = -1.;
  inside_profile.safety_to_out   = 1.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = true;
  surface_profile.normal          = Vec_t(-1., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed =
      vecgeom::test::CheckInsideExitNormals(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kNormalInsideExitOutward));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "Normal at exit point from Inside ray should not oppose the exiting direction.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kNormalInsideExitOutward);

  auto replay = vecgeom::test::ReplayShapeNormalSample(&volume, view, samples.offset_inside, vecgeom::kTolerance,
                                                       MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.boundary_inside_result == vecgeom::EnumInside::kSurface);
  VECGEOM_ASSERT(replay.surface_kind == vecgeom::test::ShapeSurfaceKind::kSmooth);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kNormalInsideExitOutward);
}

void CheckOutsideEntryNormalOrientationBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 1.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = true;
  surface_profile.normal          = Vec_t(-1., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({}, {}, {{Vec_t(2., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed = vecgeom::test::CheckOutsideEntryNormals(&volume, view, vecgeom::kTolerance, sink, score);

  VECGEOM_ASSERT(!passed);
  VECGEOM_ASSERT(score == (std::uint64_t(1) << vecgeom::test::kNormalOutsideEntryInward));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "Normal at entry point from Outside ray should oppose the entering direction.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kNormalOutsideEntryInward);

  auto replay = vecgeom::test::ReplayShapeNormalSample(&volume, view, samples.offset_outside, vecgeom::kTolerance,
                                                       MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.boundary_inside_result == vecgeom::EnumInside::kSurface);
  VECGEOM_ASSERT(replay.surface_kind == vecgeom::test::ShapeSurfaceKind::kSmooth);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kNormalOutsideEntryInward);
}

void CheckOutsideBoundingBoxMissSkipsInfinitePropagation()
{
  OutsideBoundingBoxMissVolume volume;

  auto samples = MakeManualSamples({}, {}, {{Vec_t(10., 0., 0.), Vec_t(0., 1., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  std::uint64_t score = 0;

  bool passed =
      vecgeom::test::CheckOutsideConventions(&volume, view, MakeBoundingBoxMissDistanceToOutCaller(), sink, score);

  VECGEOM_ASSERT(passed);
  VECGEOM_ASSERT(score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);
  VECGEOM_ASSERT(volume.DistanceToInCalls() == 0);

  auto replay = vecgeom::test::ReplayShapeConventionSample(&volume, view, samples.offset_outside, vecgeom::kTolerance,
                                                           MakeBoundingBoxMissDistanceToOutCaller());
  VECGEOM_ASSERT(replay.Passed());
  VECGEOM_ASSERT(replay.approach_distance == vecgeom::kInfLength);
  VECGEOM_ASSERT(replay.distance_to_in == vecgeom::kInfLength);
  VECGEOM_ASSERT(replay.shifted_distance_to_in == vecgeom::kInfLength);
  VECGEOM_ASSERT(vecgeom::test::ApproxEqual(replay.approach_point, Vec_t(10., 0., 0.)));
  VECGEOM_ASSERT(volume.DistanceToInCalls() == 0);
}

void CheckDistanceToOutPositiveBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = -1.;
  inside_profile.distance_to_out = 0.;
  inside_profile.safety_to_in    = -1.;
  inside_profile.safety_to_out   = 0.;
  volume.SetProfile(0, inside_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeDistanceToOutChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (std::uint64_t(1) << vecgeom::test::kDistanceToOutPositive));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "DistanceToOut for Inside Point should be > 0.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToOutPositive);

  auto replay = vecgeom::test::ReplayShapeDistanceToOutSample(&volume, view, samples.offset_inside, vecgeom::kTolerance,
                                                              MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kDistanceToOutPositive);
}

void CheckDistanceToOutSafetyBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = -1.;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_in    = -1.;
  inside_profile.safety_to_out   = 2.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = true;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeDistanceToOutChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (std::uint64_t(1) << vecgeom::test::kDistanceToOutAboveSafety));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "DistanceToOut for Inside Point should be >= SafetyToOut(point) within tolerance.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToOutAboveSafety);
}

void CheckDistanceToOutOnSurfaceBitAndReplay()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = -1.;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_in    = -1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.valid_normal    = true;
  outside_profile.normal          = Vec_t(1., 0., 0.);
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 1.;
  outside_profile.safety_to_out   = -1.;
  volume.SetProfile(1, outside_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeDistanceToOutChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (std::uint64_t(1) << vecgeom::test::kDistanceToOutOnSurface));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(
      result, "DistanceToOut for Inside Point overshoots: propagated exit point should be on the Surface.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToOutOnSurface);

  auto replay = vecgeom::test::ReplayShapeDistanceToOutSample(&volume, view, samples.offset_inside, vecgeom::kTolerance,
                                                              MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.boundary_inside_result == vecgeom::EnumInside::kOutside);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kDistanceToOutOnSurface);
}

void CheckDistanceToOutHappyPath()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_in  = -1.;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_in    = -1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result   = vecgeom::EnumInside::kSurface;
  surface_profile.valid_normal    = true;
  surface_profile.normal          = Vec_t(1., 0., 0.);
  surface_profile.distance_to_in  = 0.;
  surface_profile.distance_to_out = 1.;
  surface_profile.safety_to_in    = 0.;
  surface_profile.safety_to_out   = 0.;
  volume.SetProfile(1, surface_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeDistanceToOutChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(summary.Passed());
  VECGEOM_ASSERT(summary.score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);

  auto replay = vecgeom::test::ReplayShapeDistanceToOutSample(&volume, view, samples.offset_inside, vecgeom::kTolerance,
                                                              MakeDistanceToOutCaller());
  VECGEOM_ASSERT(replay.Passed());
  VECGEOM_ASSERT(replay.boundary_inside_result == vecgeom::EnumInside::kSurface);
  VECGEOM_ASSERT(replay.valid_normal);
}

void CheckDistanceToInApproachBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 1.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = vecgeom::kInfLength;
  volume.SetProfile(2, outside_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.evaluated_outside_rays == 1);
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kDistanceToInApproachFinite));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "ApproachSolid for Outside -> Inside ray should be finite.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToInApproachFinite);

  auto replay =
      vecgeom::test::ReplayShapeDistanceToInSample(&volume, view, samples.offset_outside, vecgeom::kTolerance);
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.target_sample_index == samples.offset_inside);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kDistanceToInApproachFinite);
}

void CheckDistanceToInPositiveBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 0.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 0.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kDistanceToInPositive));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "DistanceToIn for Outside -> Inside ray should be > 0.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToInPositive);
}

void CheckZeroEntryAfterBoundingBoxApproach()
{
  ScriptedContractVolume volume;
  ScriptedProfile outside;
  outside.inside_result  = vecgeom::kOutside;
  outside.approach_solid = 1.25 + 10. * vecgeom::kTolerance;
  volume.SetProfile(1, outside);
  ScriptedProfile target;
  target.inside_result = vecgeom::kInside;
  volume.SetProfile(4, target);
  ScriptedProfile boundary;
  boundary.inside_result   = vecgeom::kSurface;
  boundary.distance_to_out = 1.;
  volume.SetProfile(3, boundary);

  const vecgeom::test::ShapeCheckContext context{0, vecgeom::test::ShapeSampleCategory::kOutside, -1};
  for (auto classification : {vecgeom::kSurface, vecgeom::kOutside, vecgeom::kInside}) {
    boundary.inside_result = classification;
    volume.SetProfile(2, boundary);
    std::uint64_t score = 0;
    auto record         = [&](const vecgeom::test::ShapeCheckContext &failure, const std::string &, Precision) {
      score |= std::uint64_t(1) << failure.convention_bit;
    };
    const bool expected = classification == vecgeom::kSurface;
    VECGEOM_ASSERT(vecgeom::test::EvaluateOutsideDistanceToInSample(&volume, Vec_t(1., 0., 0.), Vec_t(4., 0., 0.),
                                                                    vecgeom::kTolerance, context, record) == expected);
    VECGEOM_ASSERT(score == (expected ? 0 : std::uint64_t(1) << vecgeom::test::kDistanceToInPositive));
    score = 0;
    VECGEOM_ASSERT(vecgeom::test::EvaluateOutsideHitConsistencySample(&volume, Vec_t(1., 0., 0.), Vec_t(4., 0., 0.), 1,
                                                                      vecgeom::kTolerance, MakeDistanceToOutCaller(),
                                                                      context, record) == expected);
    VECGEOM_ASSERT(score == (expected ? 0 : std::uint64_t(1) << vecgeom::test::kHitOutsideEntryFinite));
  }
}

void CheckDistanceToInFiniteBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = vecgeom::kInfLength;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 0.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kDistanceToInFinite));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "DistanceToIn for Outside -> Inside ray should be finite.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToInFinite);
}

void CheckDistanceToInSafetyBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(1, surface_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 2.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kDistanceToInAboveSafety));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "DistanceToIn for Outside -> Inside ray should be >= SafetyToIn(point) within tolerance.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToInAboveSafety);
}

void CheckDistanceToInWithinTargetBitAndReplay()
{
  ScriptedContractVolume volume;

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 2.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 0.;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  ScriptedProfile inside_target_profile;
  inside_target_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(3, inside_target_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(4, surface_profile);

  auto samples =
      MakeManualSamples({{Vec_t(3., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kDistanceToInWithinTarget));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(
      result, "DistanceToIn for Outside -> Inside ray should reach the Surface before the paired Inside target.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToInWithinTarget);

  auto replay =
      vecgeom::test::ReplayShapeDistanceToInSample(&volume, view, samples.offset_outside, vecgeom::kTolerance);
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.target_sample_index == samples.offset_inside);
  VECGEOM_ASSERT(replay.boundary_inside_result == vecgeom::EnumInside::kSurface);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kDistanceToInWithinTarget);
}

void CheckDistanceToInOnSurfaceBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 0.5;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  ScriptedProfile overshoot_profile;
  overshoot_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(1, overshoot_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kDistanceToInOnSurface));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(
      result, "DistanceToIn for Outside -> Inside ray overshoots: propagated entry point should be on the Surface.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kDistanceToInOnSurface);
}

void CheckDistanceToInHappyPath()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile surface_profile;
  surface_profile.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(1, surface_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result   = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in  = 1.;
  outside_profile.distance_to_out = -1.;
  outside_profile.safety_to_in    = 0.5;
  outside_profile.safety_to_out   = -1.;
  outside_profile.approach_solid  = 0.;
  volume.SetProfile(2, outside_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(2., 0., 0.), Vec_t(1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary = vecgeom::test::RunShapeDistanceToInChecks(&volume, view, vecgeom::kTolerance, sink);

  VECGEOM_ASSERT(summary.Passed());
  VECGEOM_ASSERT(summary.evaluated_outside_rays == 1);
  VECGEOM_ASSERT(summary.score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);

  auto replay =
      vecgeom::test::ReplayShapeDistanceToInSample(&volume, view, samples.offset_outside, vecgeom::kTolerance);
  VECGEOM_ASSERT(replay.Passed());
  VECGEOM_ASSERT(replay.target_sample_index == samples.offset_inside);
  VECGEOM_ASSERT(replay.boundary_inside_result == vecgeom::EnumInside::kSurface);
}

void CheckSafetyToOutPositiveBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.;
  volume.SetProfile(0, inside_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kSafetyToOutPositive));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "SafetyToOut for Inside Point should be > 0.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSafetyToOutPositive);
}

void CheckSafetyToOutDistanceBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 2.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile sphere_profile;
  sphere_profile.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(2, sphere_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kSafetyToOutDistanceBound));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(
      result, "SafetyToOut for Inside Point should not exceed DistanceToOut(point, direction) within tolerance.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSafetyToOutDistanceBound);
}

void CheckSafetyToOutSphereBitAndReplay()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 2.;
  inside_profile.safety_to_out   = 1.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile sphere_profile;
  sphere_profile.inside_result = vecgeom::EnumInside::kOutside;
  volume.SetProfile(1, sphere_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kSafetyToOutSafeSphere));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "Point on the SafetyToOut sphere should stay Inside or on the Surface.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSafetyToOutSafeSphere);

  auto replay = vecgeom::test::ReplayShapeSafetySample(&volume, view, samples.offset_inside, vecgeom::kTolerance,
                                                       MakeDistanceToOutCaller());
  VECGEOM_ASSERT(!replay.Passed());
  VECGEOM_ASSERT(replay.sphere_inside_result == vecgeom::EnumInside::kOutside);
  VECGEOM_ASSERT(replay.failures.size() == 1);
  VECGEOM_ASSERT(replay.failures.front().context.convention_bit == vecgeom::test::kSafetyToOutSafeSphere);
}

void CheckSafetyToInPositiveBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 1.;
  outside_profile.safety_to_in   = 0.;
  volume.SetProfile(4, outside_profile);

  auto samples = MakeManualSamples({}, {}, {{Vec_t(4., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kSafetyToInPositive));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(result, "SafetyToIn for Outside Point should be > 0.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSafetyToInPositive);
}

void CheckSafetyToInDistanceBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 0.5;
  outside_profile.safety_to_in   = 1.;
  volume.SetProfile(4, outside_profile);

  ScriptedProfile sphere_profile;
  sphere_profile.inside_result = vecgeom::EnumInside::kOutside;
  volume.SetProfile(3, sphere_profile);

  auto samples = MakeManualSamples({}, {}, {{Vec_t(4., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kSafetyToInDistanceBound));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation = FindViolation(
      result, "SafetyToIn for Outside Point should not exceed DistanceToIn(point, direction) within tolerance.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSafetyToInDistanceBound);
}

void CheckSafetyToInSphereBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 2.;
  outside_profile.safety_to_in   = 1.;
  volume.SetProfile(4, outside_profile);

  ScriptedProfile sphere_profile;
  sphere_profile.inside_result = vecgeom::EnumInside::kInside;
  volume.SetProfile(3, sphere_profile);

  auto samples = MakeManualSamples({}, {}, {{Vec_t(4., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kSafetyToInSafeSphere));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "Point on the SafetyToIn sphere should stay Outside or on the Surface.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kSafetyToInSafeSphere);
}

void CheckSafetyHappyPath()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 2.;
  inside_profile.safety_to_out   = 1.;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile inside_sphere_profile;
  inside_sphere_profile.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(1, inside_sphere_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 2.;
  outside_profile.safety_to_in   = 1.;
  volume.SetProfile(4, outside_profile);

  ScriptedProfile outside_sphere_profile;
  outside_sphere_profile.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(3, outside_sphere_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(4., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeSafetyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(summary.Passed());
  VECGEOM_ASSERT(summary.evaluated_inside_points == 1);
  VECGEOM_ASSERT(summary.evaluated_outside_points == 1);
  VECGEOM_ASSERT(summary.score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);

  auto inside_replay = vecgeom::test::ReplayShapeSafetySample(&volume, view, samples.offset_inside, vecgeom::kTolerance,
                                                              MakeDistanceToOutCaller());
  VECGEOM_ASSERT(inside_replay.Passed());
  VECGEOM_ASSERT(inside_replay.sphere_inside_result == vecgeom::EnumInside::kSurface);

  auto outside_replay = vecgeom::test::ReplayShapeSafetySample(&volume, view, samples.offset_outside,
                                                               vecgeom::kTolerance, MakeDistanceToOutCaller());
  VECGEOM_ASSERT(outside_replay.Passed());
  VECGEOM_ASSERT(outside_replay.sphere_inside_result == vecgeom::EnumInside::kSurface);
}

void CheckHitConsistencyInsideExitSurfaceBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile exit_profile;
  exit_profile.inside_result = vecgeom::EnumInside::kOutside;
  exit_profile.safety_to_in  = 0.5;
  volume.SetProfile(1, exit_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeHitConsistencyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kHitInsideExitOnSurface));
  VECGEOM_ASSERT(result.CountErrors() == 1);

  auto const *violation =
      FindViolation(result, "Inside consistency ray overshoots: propagated exit point should be on the Surface.");
  VECGEOM_ASSERT(violation != nullptr);
  VECGEOM_ASSERT(violation->convention_bit == vecgeom::test::kHitInsideExitOnSurface);
}

void CheckHitConsistencyInsideBoundaryBits()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile boundary_profile;
  boundary_profile.inside_result   = vecgeom::EnumInside::kSurface;
  boundary_profile.distance_to_in  = 0.;
  boundary_profile.distance_to_out = 1.;
  boundary_profile.safety_to_in    = 0.2;
  boundary_profile.safety_to_out   = 0.3;
  boundary_profile.valid_normal    = true;
  boundary_profile.normal          = Vec_t(1., 0., 0.);
  volume.SetProfile(1, boundary_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 2);
  auto summary =
      vecgeom::test::RunShapeHitConsistencyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  const std::uint64_t expected = (static_cast<std::uint64_t>(1) << vecgeom::test::kHitInsideExitSafetyToIn) |
                                 (static_cast<std::uint64_t>(1) << vecgeom::test::kHitInsideExitSafetyToOut);
  VECGEOM_ASSERT(summary.score == expected);
  VECGEOM_ASSERT(result.CountErrors() == 2);
}

void CheckHitConsistencyInsideNormalAgreementBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile boundary_profile;
  boundary_profile.inside_result   = vecgeom::EnumInside::kSurface;
  boundary_profile.distance_to_in  = 1.;
  boundary_profile.distance_to_out = 1.;
  boundary_profile.safety_to_in    = 0.;
  boundary_profile.safety_to_out   = 0.;
  boundary_profile.valid_normal    = true;
  boundary_profile.normal          = Vec_t(-1., 0., 0.);
  volume.SetProfile(1, boundary_profile);

  auto samples = MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {});
  auto view    = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeHitConsistencyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kHitInsideExitNormalAgreement));
  VECGEOM_ASSERT(result.CountErrors() == 1);
}

void CheckHitConsistencyOutsideEntrySurfaceBit()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile inside_exit_profile;
  inside_exit_profile.inside_result   = vecgeom::EnumInside::kSurface;
  inside_exit_profile.distance_to_in  = 0.;
  inside_exit_profile.distance_to_out = 1.;
  inside_exit_profile.safety_to_in    = 0.;
  inside_exit_profile.safety_to_out   = 0.;
  inside_exit_profile.valid_normal    = true;
  inside_exit_profile.normal          = Vec_t(1., 0., 0.);
  volume.SetProfile(1, inside_exit_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 4.;
  outside_profile.safety_to_in   = 1.;
  outside_profile.safety_to_out  = -1.;
  volume.SetProfile(7, outside_profile);

  ScriptedProfile boundary_profile;
  boundary_profile.inside_result = vecgeom::EnumInside::kOutside;
  boundary_profile.safety_to_in  = 0.5;
  volume.SetProfile(3, boundary_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(7., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeHitConsistencyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  VECGEOM_ASSERT(summary.score == (static_cast<std::uint64_t>(1) << vecgeom::test::kHitOutsideEntryOnSurface));
  VECGEOM_ASSERT(result.CountErrors() == 1);
}

void CheckHitConsistencyOutsideBoundaryBits()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile inside_exit_profile;
  inside_exit_profile.inside_result   = vecgeom::EnumInside::kSurface;
  inside_exit_profile.distance_to_in  = 0.;
  inside_exit_profile.distance_to_out = 1.;
  inside_exit_profile.safety_to_in    = 0.;
  inside_exit_profile.safety_to_out   = 0.;
  inside_exit_profile.valid_normal    = true;
  inside_exit_profile.normal          = Vec_t(1., 0., 0.);
  volume.SetProfile(1, inside_exit_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 4.;
  outside_profile.safety_to_in   = 1.;
  outside_profile.safety_to_out  = -1.;
  volume.SetProfile(7, outside_profile);

  ScriptedProfile boundary_profile;
  boundary_profile.inside_result   = vecgeom::EnumInside::kSurface;
  boundary_profile.distance_to_in  = vecgeom::kInfLength;
  boundary_profile.distance_to_out = static_cast<Precision>(-2.);
  boundary_profile.safety_to_in    = 0.2;
  boundary_profile.safety_to_out   = 0.3;
  boundary_profile.valid_normal    = true;
  boundary_profile.normal          = Vec_t(1., 0., 0.);
  volume.SetProfile(3, boundary_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(7., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 4);
  auto summary =
      vecgeom::test::RunShapeHitConsistencyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(!summary.Passed());
  const std::uint64_t expected = (static_cast<std::uint64_t>(1) << vecgeom::test::kHitOutsideEntrySafetyToIn) |
                                 (static_cast<std::uint64_t>(1) << vecgeom::test::kHitOutsideEntrySafetyToOut) |
                                 (static_cast<std::uint64_t>(1) << vecgeom::test::kHitOutsideEntryDistanceToIn) |
                                 (static_cast<std::uint64_t>(1) << vecgeom::test::kHitOutsideEntryDistanceSign);
  VECGEOM_ASSERT(summary.score == expected);
}

void CheckHitConsistencyHappyPathAndReplay()
{
  ScriptedContractVolume volume;

  ScriptedProfile inside_profile;
  inside_profile.inside_result   = vecgeom::EnumInside::kInside;
  inside_profile.distance_to_out = 1.;
  inside_profile.safety_to_out   = 0.5;
  volume.SetProfile(0, inside_profile);

  ScriptedProfile inside_exit_profile;
  inside_exit_profile.inside_result   = vecgeom::EnumInside::kSurface;
  inside_exit_profile.distance_to_in  = 0.;
  inside_exit_profile.distance_to_out = 1.;
  inside_exit_profile.safety_to_in    = 0.;
  inside_exit_profile.safety_to_out   = 0.;
  inside_exit_profile.valid_normal    = true;
  inside_exit_profile.normal          = Vec_t(1., 0., 0.);
  volume.SetProfile(1, inside_exit_profile);

  ScriptedProfile outside_profile;
  outside_profile.inside_result  = vecgeom::EnumInside::kOutside;
  outside_profile.distance_to_in = 4.;
  outside_profile.safety_to_in   = 1.;
  outside_profile.safety_to_out  = -1.;
  volume.SetProfile(7, outside_profile);

  ScriptedProfile entry_profile;
  entry_profile.inside_result   = vecgeom::EnumInside::kSurface;
  entry_profile.distance_to_in  = 0.;
  entry_profile.distance_to_out = 1.;
  entry_profile.safety_to_in    = 0.;
  entry_profile.safety_to_out   = 0.;
  entry_profile.valid_normal    = true;
  entry_profile.normal          = Vec_t(1., 0., 0.);
  volume.SetProfile(3, entry_profile);

  ScriptedProfile exit_profile;
  exit_profile.inside_result = vecgeom::EnumInside::kSurface;
  exit_profile.safety_to_in  = 0.;
  exit_profile.safety_to_out = 0.;
  volume.SetProfile(2, exit_profile);

  auto samples =
      MakeManualSamples({{Vec_t(0., 0., 0.), Vec_t(1., 0., 0.)}}, {}, {{Vec_t(7., 0., 0.), Vec_t(-1., 0., 0.)}});
  auto view = vecgeom::test::MakeShapeContractSampleView(samples);

  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 1);
  auto summary =
      vecgeom::test::RunShapeHitConsistencyChecks(&volume, view, vecgeom::kTolerance, MakeDistanceToOutCaller(), sink);

  VECGEOM_ASSERT(summary.Passed());
  VECGEOM_ASSERT(summary.evaluated_inside_points == 1);
  VECGEOM_ASSERT(summary.evaluated_outside_points == 1);
  VECGEOM_ASSERT(summary.score == 0);
  VECGEOM_ASSERT(result.CountErrors() == 0);

  auto inside_replay = vecgeom::test::ReplayShapeHitConsistencySample(&volume, view, samples.offset_inside,
                                                                      vecgeom::kTolerance, MakeDistanceToOutCaller());
  VECGEOM_ASSERT(inside_replay.Passed());
  VECGEOM_ASSERT(inside_replay.boundary_inside_result == vecgeom::EnumInside::kSurface);

  auto outside_replay = vecgeom::test::ReplayShapeHitConsistencySample(&volume, view, samples.offset_outside,
                                                                       vecgeom::kTolerance, MakeDistanceToOutCaller());
  VECGEOM_ASSERT(outside_replay.Passed());
  VECGEOM_ASSERT(outside_replay.boundary_inside_result == vecgeom::EnumInside::kSurface);
  VECGEOM_ASSERT(outside_replay.exit_inside_result == vecgeom::EnumInside::kSurface);
}

void CheckOffBandBandState()
{
  {
    // The doubling march and three prefix scans skip the short initial interior interval.
    auto cone = vecgeom::test::MakeConeFullPhiTestSolid();
    const Vec_t point(2.4595931534076061, -0.30534828576068734, -11.999999999750001);
    const Vec_t direction(-1., 0., 5e-10);
    Precision witness = 0.;
    VECGEOM_ASSERT(vecgeom::test::ShapeOffBandFirstSide(cone.get(), point, direction, witness) ==
                   vecgeom::EnumInside::kInside);
    VECGEOM_ASSERT(witness > 1.5 && witness < 1.5073524146057382);
  }
  struct ZeroExitTube : vecgeom::SimpleTube {
    using vecgeom::SimpleTube::DistanceToIn;
    using vecgeom::SimpleTube::DistanceToOut;
    using vecgeom::SimpleTube::SimpleTube;
    Precision DistanceToOut(const Vec_t &, const Vec_t &, Precision = vecgeom::kInfLength) const override { return 0.; }
    Precision DistanceToIn(const Vec_t &, const Vec_t &, Precision = vecgeom::kInfLength) const override
    {
      return entry;
    }
    Precision entry = vecgeom::kInfLength;
  };
  ZeroExitTube hollow("band-hollow", 3., 5., 10., 0., vecgeom::kTwoPi);
  ZeroExitTube reentry("band-reentry", 3., 5., 10., 0., vecgeom::kTwoPi);
  reentry.entry = 9e-5;
  vecgeom::SimpleTube full("band-full", 0., 5., 10., 0., vecgeom::kTwoPi);
  auto box   = vecgeom::test::MakeBoxTestSolid();
  auto check = [&](auto const *volume, const Vec_t &point, const Vec_t &direction, const char *name) {
    int rays = 0;
    std::vector<vecgeom::test::ShapeOffBandFailure> failures;
    vecgeom::test::EvaluateShapeOffBandRay(volume, point, direction, vecgeom::test::ShapeOffBandAllowance(volume), rays,
                                           failures);
    return std::count_if(failures.begin(), failures.end(), [&](auto const &f) { return f.check == name; });
  };
  // The inner-wall excursion stays within kTolerance; the exit must follow material.
  const Vec_t shallow = Vec_t(-1.5e-5, 1., 0.).Unit();
  VECGEOM_ASSERT(check(&hollow, Vec_t(3., 0., 0.), shallow, "false_zero_exit") == 1);
  // Re-entry by the first material point loses a step, not material: reported, not failed.
  VECGEOM_ASSERT(check(&reentry, Vec_t(3., 0., 0.), shallow, "false_zero_exit") == 0);
  {
    int rays = 0;
    std::vector<vecgeom::test::ShapeOffBandFailure> failures;
    vecgeom::test::ShapeOffBandLandingSummary landings;
    vecgeom::test::EvaluateShapeOffBandRay(&reentry, Vec_t(3., 0., 0.), shallow,
                                           vecgeom::test::ShapeOffBandAllowance(&reentry), rays, failures, &landings);
    VECGEOM_ASSERT(landings.zero_exit_reentry == 1);
  }
  VECGEOM_ASSERT(check(&hollow, Vec_t(3., 0., 0.), Vec_t(-1e-4, 1., 0.).Unit(), "false_zero_exit") == 0);
  const Precision real_tilt = 1.0001 * std::sqrt(2 * vecgeom::kTolerance / 3.);
  VECGEOM_ASSERT(check(&hollow, Vec_t(3., 0., 0.), Vec_t(-real_tilt, 1., 0.).Unit(), "false_zero_exit") == 0);
  VECGEOM_ASSERT(check(&full, Vec_t(5., 0., 0.), Vec_t(0., 1., 0.), "false_zero_exit") == 0);
  VECGEOM_ASSERT(check(&full, Vec_t(5., 0., 0.), Vec_t(-1., 0., 0.), "band_zero_entry") == 0);
  VECGEOM_ASSERT(check(box.get(), Vec_t(10., 0., 0.), Vec_t(0., 1., 0.), "band_zero_entry") == 0);
  {
    // Native G4Cons also owns this cap-band segment at zero, then exits before the hole.
    auto cone = vecgeom::test::MakeConeFullPhiTestSolid();
    VECGEOM_ASSERT(check(cone.get(), Vec_t(2.920992047235321, -3.8379836418716451, 11.999999999750001),
                         Vec_t(0., 1., -5e-10), "band_zero_entry") == 0);
  }

  ScriptedContractVolume entry;
  ScriptedProfile band;
  band.distance_to_in = band.distance_to_out = 0.;
  entry.SetProfile(0, band);
  ScriptedProfile exterior;
  exterior.inside_result = vecgeom::EnumInside::kOutside;
  exterior.safety_to_in  = 1.;
  entry.SetProfile(1, exterior);
  ScriptedProfile material;
  material.inside_result = vecgeom::EnumInside::kInside;
  material.safety_to_out = 1.;
  entry.SetProfile(2, material);
  VECGEOM_ASSERT(check(&entry, Vec_t(0.), Vec_t(1., 0., 0.), "band_zero_entry") == 1);
  // A positive exit beyond the first exterior witness still skips that exterior.
  band.distance_to_out = 2.;
  entry.SetProfile(0, band);
  VECGEOM_ASSERT(check(&entry, Vec_t(0.), Vec_t(1., 0., 0.), "band_zero_entry") == 1);
}

void CheckOffBandContinuation()
{
  auto box = vecgeom::test::MakeBoxTestSolid();
  std::vector<vecgeom::test::ShapeOffBandFailure> failures;
  vecgeom::test::ShapeOffBandLandingSummary summary;
  // Both nominal states at an off-band point, including arbitrary wrong-side answers.
  for (bool entered : {false, true}) {
    vecgeom::test::EvaluateShapeOffBandContinuation(box.get(), Vec_t(10. + 3 * vecgeom::kTolerance, 0., 0.),
                                                    Vec_t(1., 0., 0.), entered, 32 * vecgeom::kTolerance, summary,
                                                    failures);
    VECGEOM_ASSERT(failures.empty());
  }
  VECGEOM_ASSERT(summary.wrong_side_queries > 0);

  ScriptedContractVolume broken;
  ScriptedProfile inside;
  inside.inside_result   = vecgeom::EnumInside::kInside;
  inside.distance_to_out = vecgeom::kInfLength;
  broken.SetProfile(0, inside);
  summary = {};
  vecgeom::test::EvaluateShapeOffBandContinuation(&broken, Vec_t(0.), Vec_t(1., 0., 0.), true, 32 * vecgeom::kTolerance,
                                                  summary, failures);
  VECGEOM_ASSERT(failures.size() == 2 && failures[0].check == "continuation_lost_exit_forward");
  failures.clear();
  inside.distance_to_out = 0.;
  broken.SetProfile(0, inside);
  vecgeom::test::EvaluateShapeOffBandContinuation(&broken, Vec_t(0.), Vec_t(1., 0., 0.), true, 32 * vecgeom::kTolerance,
                                                  summary, failures);
  VECGEOM_ASSERT(failures.size() == 2 && failures[0].check == "continuation_zero_step_loop_forward");
}

void CheckSafetyUsefulnessDetectors()
{
  auto box = vecgeom::test::MakeBoxTestSolid();
  vecgeom::SimpleTube full("safety-full", 0., 5., 10., 0., vecgeom::kTwoPi);
  vecgeom::test::ShapeSafetyUsefulnessProbe probe;
  vecgeom::test::EvaluateShapeSafetyUsefulnessProbe(box.get(), Vec_t(10., 0., 0.), Vec_t(1., 0., 0.), 1., 1., probe);
  VECGEOM_ASSERT(probe.checked && !probe.zero_safety && !probe.box_safety);
  vecgeom::test::EvaluateShapeSafetyUsefulnessProbe(&full, Vec_t(0., 0., 10.), Vec_t(0., 0., 1.), 1., 1., probe);
  VECGEOM_ASSERT(probe.checked && !probe.zero_safety && !probe.box_safety);
  auto gentrap = vecgeom::test::MakeGenTrapTwistedTestSolid();
  vecgeom::test::EvaluateShapeSafetyUsefulnessProbe(gentrap.get(), Vec_t(3., 3., 0.), Vec_t(1., 0., 0.), 1., 1., probe);
  VECGEOM_ASSERT(probe.checked && probe.box_safety && !probe.zero_safety);
  ScriptedContractVolume zero;
  ScriptedProfile outside;
  outside.inside_result = vecgeom::EnumInside::kOutside;
  outside.safety_to_in  = 0.;
  zero.SetProfile(0, outside);
  vecgeom::test::EvaluateShapeSafetyUsefulnessProbe(&zero, Vec_t(0.), Vec_t(1., 0., 0.), 0.5, 1., probe);
  VECGEOM_ASSERT(probe.checked && probe.zero_safety && !probe.box_safety);
}

void CheckOffBandEndpoints()
{
  ScriptedContractVolume volume;
  const Precision tol = vecgeom::kTolerance;
  ScriptedProfile start;
  start.distance_to_in  = 1.;
  start.distance_to_out = 1.;
  volume.SetProfile(0, start);
  ScriptedProfile hit;
  hit.inside_result = vecgeom::EnumInside::kOutside;
  hit.safety_to_in  = 3 * tol; // Beyond the 2-tolerance rim landing, previously hidden by the 32-tolerance allowance.
  volume.SetProfile(1, hit);
  int rays = 0;
  std::vector<vecgeom::test::ShapeOffBandFailure> failures;
  auto check = [&]() {
    failures.clear();
    vecgeom::test::EvaluateShapeOffBandRay(&volume, Vec_t(0., 0., 0.), Vec_t(1., 0., 0.), 32 * tol, rays, failures);
  };
  check();
  VECGEOM_ASSERT(failures.size() == 2);
  VECGEOM_ASSERT(failures[0].check == "surface_exit_off_boundary");
  VECGEOM_ASSERT(failures[1].check == "surface_entry_off_boundary");
  // Returning zero is also a hit: a strict-inside start must not silently pass.
  start.inside_result   = vecgeom::EnumInside::kInside;
  start.safety_to_out   = 1.25 * tol;
  start.distance_to_out = 0.;
  volume.SetProfile(0, start);
  check();
  VECGEOM_ASSERT(failures.size() == 1 && failures[0].check == "missed_exit");
  start.distance_to_out = -1.;
  volume.SetProfile(0, start);
  check();
  VECGEOM_ASSERT(failures.size() == 1 && failures[0].check == "inside_finite_exit");
  start.inside_result   = vecgeom::EnumInside::kSurface;
  start.distance_to_out = 1.;
  volume.SetProfile(0, start);
  hit.inside_result = vecgeom::EnumInside::kSurface;
  volume.SetProfile(1, hit);
  check();
  VECGEOM_ASSERT(failures.empty());
  // Do not turn the diffuse tolerance edge into a strict floating-point assertion.
  hit.inside_result = vecgeom::EnumInside::kOutside;
  hit.safety_to_in  = tol + std::numeric_limits<Precision>::epsilon();
  volume.SetProfile(1, hit);
  check();
  VECGEOM_ASSERT(failures.empty());
  hit.safety_to_in = 0.;
  volume.SetProfile(1, hit);
  vecgeom::test::ShapeOffBandLandingSummary landing;
  vecgeom::test::EvaluateShapeOffBandRay(&volume, Vec_t(0.), Vec_t(1., 0., 0.), 32 * tol, rays, failures, &landing);
  VECGEOM_ASSERT(landing.unresolved_offsets == 2 && landing.continuation_probes == 4);
}

} // namespace

int main()
{
  CheckOffBandBandState();
  CheckOffBandContinuation();
  CheckSafetyUsefulnessDetectors();
  CheckOffBandEndpoints();
  CheckSurfaceDistanceToInEnteringBit();
  CheckWrongSideConventionBits();
  CheckOutsideDistanceToInBit();
  CheckAggregatedSummaryAcrossFamilies();
  CheckSurfaceRayNotBothZeroBit();
  CheckSurfaceDistanceToOutFiniteBit();
  CheckSurfaceDistanceToOutRejectsNegativeBit();
  CheckSurfaceDistanceToOutAllowsToleranceNegativeBit();
  CheckSurfaceGrazingNotBothZeroBit();
  CheckSurfaceGrazingAllowsSurfaceBandAndOutside();
  CheckSurfaceGrazingAllowsLaterBooleanEntry();
  CheckSurfaceShallowInwardBit();
  CheckSurfaceShallowOutwardBit();
  CheckSurfaceShallowOutwardRejectsNegativeBit();
  CheckSurfaceShallowOutwardAllowsToleranceNegativeBit();
  CheckSurfaceShallowOutwardSkippedRecessBit();
  CheckSurfaceShallowOutwardConcaveApexContinuation();
  CheckSurfaceGrazingToleranceTiltsRay();
  CheckPreferredTangentIsOrthogonalNearNormal();
  CheckCurvedSurfaceDetectorReprojectsSphereAndTubeTangentialProbes();
  CheckConeClosingRingSurfaceNormalReplay();
  CheckExitNormalAcrossNarrowPhiGap();
  CheckSurfaceNormalValidityBit();
  CheckSurfaceNormalUnitLengthBit();
  CheckInsideExitNormalAlwaysWritten();
  CheckInsideExitNormalOrientationBit();
  CheckOutsideEntryNormalOrientationBit();
  CheckOutsideBoundingBoxMissSkipsInfinitePropagation();
  CheckDistanceToOutPositiveBit();
  CheckDistanceToOutSafetyBit();
  CheckDistanceToOutOnSurfaceBitAndReplay();
  CheckDistanceToOutHappyPath();
  CheckDistanceToInApproachBit();
  CheckDistanceToInPositiveBit();
  CheckZeroEntryAfterBoundingBoxApproach();
  CheckDistanceToInFiniteBit();
  CheckDistanceToInSafetyBit();
  CheckDistanceToInWithinTargetBitAndReplay();
  CheckDistanceToInOnSurfaceBit();
  CheckDistanceToInHappyPath();
  CheckSafetyToOutPositiveBit();
  CheckSafetyToOutDistanceBit();
  CheckSafetyToOutSphereBitAndReplay();
  CheckSafetyToInPositiveBit();
  CheckSafetyToInDistanceBit();
  CheckSafetyToInSphereBit();
  CheckSafetyHappyPath();
  CheckHitConsistencyInsideExitSurfaceBit();
  CheckHitConsistencyInsideBoundaryBits();
  CheckHitConsistencyInsideNormalAgreementBit();
  CheckHitConsistencyOutsideEntrySurfaceBit();
  CheckHitConsistencyOutsideBoundaryBits();
  CheckHitConsistencyHappyPathAndReplay();
  return 0;
}
