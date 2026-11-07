// Off-band shallow-ray checks (opt-in "offband" family of ShapeContractTest).
//
// Rays start just beyond the surface tolerance band, on either side of a sampled surface point, with tangent
// directions tilted slightly toward or away from the surface. This is where missed shallow exits, false zero entries
// and far-cap answers hide; random interior/exterior sampling almost never reaches it. Derived from the CMS D110
// solid campaign. See docs/shape_testing.md.

#ifndef VECGEOM_TEST_VECGEOMTEST_SHAPEOFFBANDCHECKS_HH
#define VECGEOM_TEST_VECGEOMTEST_SHAPEOFFBANDCHECKS_HH

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "VecGeom/base/Global.h"
#include "VecGeomTest/Benchmarker.h"
#include "VecGeomTest/ShapeContractChecks.h"

namespace vecgeom {
namespace test {

struct ShapeOffBandLandingSummary {
  // |offset| / kTolerance: <=1, (1,2], (2,32], (32,1024], >1024.
  std::array<int, 5> counts{};
  Precision max_offset    = 0.;
  int continuation_probes = 0;
  int wrong_side_queries  = 0;
  int unresolved_offsets  = 0;
  int zero_exit_reentry   = 0;
  // Exit and entry both at zero: no progress without a navigator push.
  int zero_exit_zero_entry = 0;
};

struct ShapeOffBandCheckSummary {
  int seeds_checked = 0;
  int rays_checked  = 0;
  int failed_rays   = 0;
  std::map<std::string, int> failures_by_check;
  std::map<std::string, std::string> first_failure;
  ShapeOffBandLandingSummary landings;

  bool Passed() const { return failed_rays == 0; }
};

/// One failing off-band ray.
struct ShapeOffBandFailure {
  std::string check;
  Vec_t point;
  Vec_t direction;
  Precision distance = 0.;
  Precision value    = 0.;
};

struct ShapeOffBandReplay {
  ShapeCheckContext context;
  Vec_t surface_point;
  Vec_t normal;
  bool has_normal  = false;
  int rays_checked = 0;
  std::vector<ShapeOffBandFailure> failures;
  ShapeOffBandLandingSummary landings;
};

/// Acceptance threshold: max(32 kTolerance, 1e-11 bounding-box diagonal). Offsets and allowance use the geometric
/// surface tolerance kTolerance, not the looser per-family contract tolerance of curved solids.
template <typename ImplT>
inline Precision ShapeOffBandAllowance(ImplT const *volume)
{
  Vec_t lo, hi;
  volume->Extent(lo, hi);
  return std::max(static_cast<Precision>(32.) * kTolerance, static_cast<Precision>(1e-11) * (hi - lo).Mag());
}

/// Start offsets along the normal: inside the band, just beyond it, farther, and scale-relative.
template <typename ImplT>
inline std::array<Precision, 7> ShapeOffBandOffsets(ImplT const *volume)
{
  Vec_t lo, hi;
  volume->Extent(lo, hi);
  return {static_cast<Precision>(0.25) * kTolerance,
          static_cast<Precision>(0.75) * kTolerance,
          static_cast<Precision>(0.99) * kTolerance,
          static_cast<Precision>(1.25) * kTolerance,
          static_cast<Precision>(2.) * kTolerance,
          static_cast<Precision>(32.) * kTolerance,
          std::max(static_cast<Precision>(1024.) * kTolerance, static_cast<Precision>(1e-8) * (hi - lo).Mag())};
}

/// Tilts of a tangent direction along the normal, down to the cos(90 deg) rounding residual.
inline std::array<Precision, 17> ShapeOffBandTilts()
{
  return {0.,
          -6.123233995736766e-17,
          6.123233995736766e-17,
          -1e-16,
          1e-16,
          -1e-12,
          1e-12,
          -5e-10,
          5e-10,
          -1e-9,
          1e-9,
          -2e-9,
          2e-9,
          -1e-8,
          1e-8,
          -1e-5,
          1e-5};
}

template <typename ImplT>
inline Precision ShapeOffBandSideSafety(ImplT const *volume, const Vec_t &point, Inside_t inside)
{
  if (inside == vecgeom::EnumInside::kInside) return volume->SafetyToOut(point);
  if (inside == vecgeom::EnumInside::kOutside) return volume->SafetyToIn(point);
  return 0.;
}

/// True if the ray crosses material (or, for outside, exterior space) deeper than `deep` at one of the sampled
/// fractions of [0, distance], or, for an infinite distance, anywhere along two bounding-box diagonals.
template <typename ImplT>
inline bool ShapeOffBandPathCrosses(ImplT const *volume, const Vec_t &point, const Vec_t &direction, Precision distance,
                                    bool material, Precision deep)
{
  auto crosses = [&](const Vec_t &q) {
    const auto state = volume->Inside(q);
    if (material) return state == vecgeom::EnumInside::kInside && volume->SafetyToOut(q) > deep;
    return state == vecgeom::EnumInside::kOutside && volume->SafetyToIn(q) > deep;
  };
  if (distance < kInfLength) {
    for (Precision f : {0.1, 0.3, 0.5, 0.7, 0.9})
      if (crosses(point + f * distance * direction)) return true;
    return false;
  }
  Vec_t lo, hi;
  volume->Extent(lo, hi);
  const Precision span = static_cast<Precision>(2.) * (hi - lo).Mag();
  for (int m = 1; m <= 64; ++m)
    if (crosses(point + (span * m / 64) * direction)) return true;
  return false;
}

/// First resolved side of a band start. Refine the prefix before accepting a witness;
/// a coarse march alone can jump a real gap near a concave wall.
template <typename ImplT>
Inside_t ShapeOffBandFirstSide(ImplT const *volume, const Vec_t &point, const Vec_t &direction, Precision &witness)
{
  auto side = [&](Precision t, bool refining = false) {
    const Vec_t q         = point + t * direction;
    const auto state      = volume->Inside(q);
    const Precision scale = std::max({point.Abs().Max(), q.Abs().Max(), std::abs(t)});
    // Inside witnesses get about one ulp of the coordinates: at large radius the band edge is below it.
    const Precision ulps     = state == vecgeom::EnumInside::kOutside || refining ? 8 : 2;
    const Precision roundoff = ulps * std::numeric_limits<Precision>::epsilon() * scale;
    return ShapeOffBandSideSafety(volume, q, state) > kTolerance + roundoff ? state : vecgeom::EnumInside::kSurface;
  };
  Vec_t lo, hi;
  volume->Extent(lo, hi);
  const Precision span = 2 * (hi - lo).Mag();
  Inside_t first       = vecgeom::EnumInside::kSurface;
  for (Precision t = kTolerance; t < span; t *= 2) {
    first = side(t);
    if (first == vecgeom::EnumInside::kSurface) continue;
    witness         = t;
    Precision lower = 0.;
    // Repeatedly resolve the earliest off-band interval, including the whole prefix.
    for (int pass = 0; pass < 3; ++pass) {
      const Precision end = witness;
      for (int i = 1; i <= 64; ++i) {
        const Precision refined = end * i / 64;
        const auto state        = side(refined);
        if (state == vecgeom::EnumInside::kSurface) continue;
        lower   = end * (i - 1) / 64;
        first   = state;
        witness = refined;
        break;
      }
    }
    if (first != vecgeom::EnumInside::kOutside) return first;
    // Look for a missed interior interval before exterior. Revise the state only with a robust
    // witness; keep the original exterior witness so downstream path sampling stays unchanged.
    Precision upper = witness;
    while (upper - lower > kTolerance) {
      const Precision mid = lower + (upper - lower) / 2;
      if (!(mid > lower && mid < upper)) break;
      const auto state = side(mid, true);
      if (state == vecgeom::EnumInside::kInside) {
        witness = mid;
        return state;
      }
      if (state == vecgeom::EnumInside::kSurface) {
        lower = mid;
      } else {
        upper = mid;
      }
    }
    return first;
  }
  return first;
}

/// Continue in the reported state, forward and reversed. A wrong-side answer alone
/// is diagnostic; require lost/skipped material, a correct-side failure or a loop.
template <typename ImplT>
void EvaluateShapeOffBandContinuation(ImplT const *volume, const Vec_t &hit, const Vec_t &direction, bool entered,
                                      Precision allowance, ShapeOffBandLandingSummary &summary,
                                      std::vector<ShapeOffBandFailure> &failures)
{
  for (Precision sign : {1., -1.}) {
    ++summary.continuation_probes;
    Vec_t point   = hit;
    const Vec_t v = sign * direction;
    bool material = entered;
    int zeros     = 0;
    auto fail     = [&](const char *name, Precision d) {
      failures.push_back({std::string("continuation_") + name + (sign > 0 ? "_forward" : "_back"), point, v, d, 0.});
    };
    for (int step = 0; step < 4; ++step) {
      const auto state = volume->Inside(point);
      const bool correct_side =
          state == vecgeom::EnumInside::kSurface || (state == vecgeom::EnumInside::kInside) == material;
      if (!correct_side) ++summary.wrong_side_queries;
      const Precision d = material ? volume->DistanceToOut(point, v) : volume->DistanceToIn(point, v);
      if (!(d < kInfLength)) {
        if ((correct_side && material) ||
            (!material && ShapeOffBandPathCrosses(volume, point, v, kInfLength, true, kTolerance)))
          fail(material ? "lost_exit" : "lost_entry", d);
        break;
      }
      if (d < -kTolerance && correct_side) {
        fail(material ? "lost_exit" : "lost_entry", d);
        break;
      }
      const Precision advance = std::max(Precision(0.), d);
      if (advance > kTolerance && ShapeOffBandPathCrosses(volume, point, v, advance, !material, 4 * allowance))
        fail(material ? "skipped_exit" : "skipped_material", d);
      if (advance <= kTolerance) {
        if (++zeros == 2) {
          // Surface contacts may legitimately be owned by either side.
          if (state != vecgeom::EnumInside::kSurface) fail("zero_step_loop", d);
          break;
        }
      } else {
        zeros = 0;
      }
      point += advance * v;
      material = !material;
    }
  }
}

/// Check every finite entry/exit endpoint, including zero steps and surface starts, against kTolerance.
/// Non-surface endpoints are accepted only at the diffuse band edge within propagation roundoff.
/// The wider allowance applies only to safety, pre-hit state and distance translation checks.
template <typename ImplT>
void EvaluateShapeOffBandRay(ImplT const *volume, const Vec_t &point, const Vec_t &direction, Precision allowance,
                             int &rays_checked, std::vector<ShapeOffBandFailure> &failures,
                             ShapeOffBandLandingSummary *landings = nullptr)
{
  ++rays_checked;
  auto fail = [&](const char *check, Precision distance, Precision value) {
    failures.push_back({check, point, direction, distance, value});
  };
  auto check_endpoint = [&](Precision distance, const char *check, bool entered) {
    const Vec_t hit        = point + distance * direction;
    const auto state       = volume->Inside(hit);
    const Precision offset = ShapeOffBandSideSafety(volume, hit, state);
    if (landings) {
      const int bin = offset <= kTolerance          ? 0
                      : offset <= 2 * kTolerance    ? 1
                      : offset <= 32 * kTolerance   ? 2
                      : offset <= 1024 * kTolerance ? 3
                                                    : 4;
      ++landings->counts[bin];
      landings->max_offset = std::max(landings->max_offset, offset);
    }
    if (state == vecgeom::EnumInside::kSurface) return;
    // Allow final multiply/add and boundary-subtraction rounding at the diffuse edge,
    // without turning a geometry-size tolerance into the endpoint contract.
    const Precision scale    = std::max({point.Abs().Max(), hit.Abs().Max(), std::abs(distance)});
    const Precision roundoff = 8 * std::numeric_limits<Precision>::epsilon() * scale;
    // A surface exit may land past a flared rim, as in Geant4; D8 allows that with a clean continuation.
    const bool rimLanding =
        std::string(check) == "surface_exit_off_boundary" && offset >= kTolerance && offset <= 2 * kTolerance;
    if (!std::isfinite(offset) || (std::abs(offset - kTolerance) > roundoff && !rimLanding)) {
      fail(check, distance, offset);
      if (landings) {
        // A weak safety can hide a far landing; probe these unresolved endpoints too.
        if (!(offset > kTolerance + roundoff)) ++landings->unresolved_offsets;
        EvaluateShapeOffBandContinuation(volume, hit, direction, entered, allowance, *landings, failures);
      }
    }
  };
  // Material or exterior crossed this deep before a reported hit was skipped, not grazed.
  const Precision deep = static_cast<Precision>(4.) * allowance;
  const auto inside    = volume->Inside(point);
  if (inside == vecgeom::EnumInside::kSurface) {
    const Precision exit = volume->DistanceToOut(point, direction);
    if (!(exit < kInfLength))
      fail("surface_exit_infinite", exit, 0.);
    else if (exit < -kTolerance)
      fail("surface_exit_negative", exit, 0.);
    else {
      check_endpoint(std::max(Precision(0.), exit), "surface_exit_off_boundary", false);
      if (exit > kTolerance && ShapeOffBandPathCrosses(volume, point, direction, exit, false, deep))
        fail("surface_exit_skips_outside", exit, 0.);
    }
    const Precision entry = volume->DistanceToIn(point, direction);
    if (entry >= 0. && entry < kInfLength) {
      check_endpoint(entry, "surface_entry_off_boundary", true);
      if (entry > kTolerance && ShapeOffBandPathCrosses(volume, point, direction, entry, true, deep))
        fail("surface_entry_skips_material", entry, 0.);
    }
    if (landings && exit >= -kTolerance && exit <= kTolerance && entry >= -kTolerance && entry <= kTolerance)
      ++landings->zero_exit_zero_entry;
    if (exit <= kTolerance || entry <= kTolerance) {
      Precision witness   = 0.;
      const auto first    = ShapeOffBandFirstSide(volume, point, direction, witness);
      const bool real_gap = entry > kTolerance && entry < kInfLength &&
                            ShapeOffBandPathCrosses(volume, point, direction, entry, false, kTolerance);
      if (exit >= -kTolerance && exit <= kTolerance && first == vecgeom::EnumInside::kInside && !real_gap) {
        // Report-only: re-entry by the first material point costs a step, as in Geant4 on most solids.
        if (entry > witness + kTolerance)
          fail("false_zero_exit", exit, witness);
        else if (landings)
          ++landings->zero_exit_reentry;
      }
      // A zero entry may own the initial band segment if a positive exit ends it
      // before exterior is resolved. A pure graze need not cross material.
      if (entry >= 0. && entry <= kTolerance && first == vecgeom::EnumInside::kOutside &&
          (exit <= kTolerance || exit > witness + kTolerance) &&
          ShapeOffBandPathCrosses(volume, point + witness * direction, direction, kInfLength, true, kTolerance))
        fail("band_zero_entry", entry, witness);
    }
    if (!(entry < kInfLength) && exit <= kTolerance &&
        ShapeOffBandPathCrosses(volume, point, direction, kInfLength, true, deep))
      fail("surface_missed_material", exit, 0.);
    return;
  }
  const bool from_inside = inside == vecgeom::EnumInside::kInside;
  const Precision safety = ShapeOffBandSideSafety(volume, point, inside);
  const Precision distance =
      from_inside ? volume->DistanceToOut(point, direction) : volume->DistanceToIn(point, direction);
  if (from_inside && !(distance >= 0. && distance < kInfLength)) {
    fail("inside_finite_exit", distance, 0.);
    return;
  }
  if (!from_inside && !(distance < kInfLength)) {
    if (ShapeOffBandPathCrosses(volume, point, direction, kInfLength, true, deep)) fail("missed_entry", distance, 0.);
    return;
  }
  if (!(distance >= 0. && distance < kInfLength)) return;
  if (ShapeOffBandPathCrosses(volume, point, direction, distance, !from_inside, deep))
    fail(from_inside ? "exit_skips_outside" : "entry_skips_material", distance, 0.);
  if (safety > distance + allowance) fail("safety_le_directional", distance, safety);

  check_endpoint(distance, from_inside ? "missed_exit" : (distance == 0. ? "false_zero_entry" : "entry_off_boundary"),
                 !from_inside);

  const Precision step = std::max(static_cast<Precision>(16.) * allowance, static_cast<Precision>(1e-8) * distance);
  if (distance > step) {
    const Vec_t before         = point + (distance - step) * direction;
    const auto before_inside   = volume->Inside(before);
    const bool same_side       = (before_inside == vecgeom::EnumInside::kInside) == from_inside;
    const Precision off_before = ShapeOffBandSideSafety(volume, before, before_inside);
    if (before_inside != vecgeom::EnumInside::kSurface && !same_side && off_before > allowance)
      fail("before_hit_state", distance, off_before);
  }
  if (distance > static_cast<Precision>(4.) * step) {
    const Vec_t closer = point + (distance - step) * direction;
    if (volume->Inside(closer) == inside) {
      const Precision rest =
          from_inside ? volume->DistanceToOut(closer, direction) : volume->DistanceToIn(closer, direction);
      const Precision band = std::max(static_cast<Precision>(32.) * allowance, static_cast<Precision>(1e-7) * distance);
      // A shallow ray amplifies surface-band displacement into ray distance.
      // Use the geometric allowance for that displacement, not the wider ray-distance band.
      if (!(rest >= 0. && rest < kInfLength && std::abs(rest - step) <= band) &&
          !BenchmarkDistancesAgree(*volume, closer, direction, step, rest, allowance))
        fail("distance_translation", distance, rest - step);
    }
  }
}

/// All off-band rays seeded by one surface point.
template <typename ImplT>
void EvaluateShapeOffBandSeed(ImplT const *volume, const Vec_t &surface_point, Precision allowance,
                              ShapeOffBandReplay &out)
{
  out.surface_point = surface_point;
  Vec_t normal;
  out.has_normal = volume->Normal(surface_point, normal) && normal.Mag2() > 0.;
  if (!out.has_normal) return;
  normal.Normalize();
  out.normal       = normal;
  const Vec_t axis = std::abs(normal.x()) < 0.9 ? Vec_t(1., 0., 0.) : Vec_t(0., 1., 0.);
  const Vec_t t    = normal.Cross(axis).Unit();
  const Vec_t u    = normal.Cross(t).Unit();
  const std::array<Vec_t, 4> tangents{t, -t, u, -u};

  // From the surface point itself, as from each offset: both normals and every tilted tangent.
  EvaluateShapeOffBandRay(volume, surface_point, normal, allowance, out.rays_checked, out.failures, &out.landings);
  EvaluateShapeOffBandRay(volume, surface_point, -normal, allowance, out.rays_checked, out.failures, &out.landings);
  for (auto const &tangent : tangents)
    for (Precision tilt : ShapeOffBandTilts())
      EvaluateShapeOffBandRay(volume, surface_point, (tangent + tilt * normal).Unit(), allowance, out.rays_checked,
                              out.failures, &out.landings);
  for (Precision offset : ShapeOffBandOffsets(volume)) {
    for (Precision sign : {-1., 1.}) {
      const Vec_t start = surface_point + sign * offset * normal;
      EvaluateShapeOffBandRay(volume, start, normal, allowance, out.rays_checked, out.failures, &out.landings);
      EvaluateShapeOffBandRay(volume, start, -normal, allowance, out.rays_checked, out.failures, &out.landings);
      for (auto const &tangent : tangents)
        for (Precision tilt : ShapeOffBandTilts())
          EvaluateShapeOffBandRay(volume, start, (tangent + tilt * normal).Unit(), allowance, out.rays_checked,
                                  out.failures, &out.landings);
    }
  }
}

inline std::string DescribeShapeOffBandFailure(const ShapeOffBandFailure &failure)
{
  std::ostringstream out;
  out << std::setprecision(17) << "offband " << failure.check << " point=" << FormatVec(failure.point)
      << " direction=" << FormatVec(failure.direction) << " distance=" << failure.distance
      << " value=" << failure.value;
  return out.str();
}

/// Run the off-band family on up to max_seeds surface samples, evenly strided.
template <typename ImplT>
ShapeOffBandCheckSummary RunShapeOffBandChecks(ImplT const *volume, const ShapeContractSampleView &samples,
                                               Precision solid_tolerance, int max_seeds,
                                               ShapeContractViolationSink &sink)
{
  ShapeOffBandCheckSummary summary;
  (void)solid_tolerance;
  const Precision allowance = ShapeOffBandAllowance(volume);
  const int available       = samples.max_points_surface;
  const int seeds           = std::max(1, max_seeds);
  const int stride          = std::max(1, (available + seeds - 1) / seeds); // ceiling: at most max_seeds seeds
  for (int i = 0; i < available; i += stride) {
    const int sample_index = samples.offset_surface + i;
    ShapeOffBandReplay seed;
    seed.context = MakeShapeCheckContext(samples, sample_index);
    EvaluateShapeOffBandSeed(volume, samples.Point(sample_index), allowance, seed);
    ++summary.seeds_checked;
    summary.rays_checked += seed.rays_checked;
    summary.failed_rays += static_cast<int>(seed.failures.size());
    for (int b = 0; b < 5; ++b)
      summary.landings.counts[b] += seed.landings.counts[b];
    summary.landings.max_offset = std::max(summary.landings.max_offset, seed.landings.max_offset);
    summary.landings.continuation_probes += seed.landings.continuation_probes;
    summary.landings.wrong_side_queries += seed.landings.wrong_side_queries;
    summary.landings.unresolved_offsets += seed.landings.unresolved_offsets;
    summary.landings.zero_exit_reentry += seed.landings.zero_exit_reentry;
    summary.landings.zero_exit_zero_entry += seed.landings.zero_exit_zero_entry;
    for (auto const &failure : seed.failures) {
      if (summary.failures_by_check[failure.check] == 0)
        summary.first_failure[failure.check] =
            "sample_index=" + std::to_string(sample_index) + " " + DescribeShapeOffBandFailure(failure);
      ++summary.failures_by_check[failure.check];
    }
    for (auto const &failure : seed.failures)
      sink.Record("Off-band " + failure.check, failure.point, failure.direction, failure.distance, seed.context);
  }
  return summary;
}

template <typename ImplT>
ShapeOffBandReplay ReplayShapeOffBandSample(ImplT const *volume, const ShapeContractSampleView &samples,
                                            int sample_index, Precision solid_tolerance)
{
  ShapeOffBandReplay replay;
  replay.context = MakeShapeCheckContext(samples, sample_index);
  if (replay.context.sample_group != ShapeSampleCategory::kSurface) return replay;
  (void)solid_tolerance;
  EvaluateShapeOffBandSeed(volume, samples.Point(sample_index), ShapeOffBandAllowance(volume), replay);
  return replay;
}

inline std::string DescribeShapeOffBandReplay(const ShapeOffBandReplay &replay)
{
  std::ostringstream out;
  out << std::setprecision(17) << "offband seed sample_index=" << replay.context.sample_index
      << " surface_point=" << FormatVec(replay.surface_point);
  if (!replay.has_normal) {
    out << " (not a surface sample or no normal: nothing to replay)";
    return out.str();
  }
  out << " normal=" << FormatVec(replay.normal) << " rays=" << replay.rays_checked
      << " failures=" << replay.failures.size();
  for (auto const &failure : replay.failures)
    out << "\n  " << DescribeShapeOffBandFailure(failure);
  return out.str();
}

} // namespace test
} // namespace vecgeom

#endif
