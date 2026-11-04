// Safety-usefulness checks (opt-in "safety_usefulness" family of ShapeContractTest).
//
// A conservative safety s must stay useful: alpha * d <= s <= d with a uniform macroscopic alpha (see
// docs/shape_testing.md, "Conservative safety must remain useful"). The exact distance d is not available in general,
// so the check uses d_ref >= d: the offset of a point placed along a surface normal, and the smallest directional
// distance over fixed directions. s / d_ref therefore only understates usefulness: a low ratio can come from boundary
// that all sampled directions miss (e.g. a small Boolean component), so it is reported as a candidate, not a failure.

#ifndef VECGEOM_TEST_VECGEOMTEST_SHAPESAFETYUSEFULNESSCHECKS_HH
#define VECGEOM_TEST_VECGEOMTEST_SHAPESAFETYUSEFULNESSCHECKS_HH

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

#include "VecGeom/base/Global.h"
#include "VecGeomTest/ShapeContractChecks.h"

namespace vecgeom {
namespace test {

/// Record a candidate below this ratio (after a denser confirmation); count below 1/sqrt(2).
inline constexpr Precision kShapeSafetyUsefulnessCandidate = 0.1;
inline constexpr Precision kShapeSafetyUsefulnessReport    = 0.70710678118654752;

struct ShapeSafetyUsefulnessSummary {
  int points_checked  = 0;
  int candidates      = 0;
  int below_report    = 0;
  Precision min_ratio = kInfLength;
};

struct ShapeSafetyUsefulnessProbe {
  bool checked = false;
  bool outside = false;
  Vec_t point;
  Precision safety = 0.;
  Precision d_ref  = 0.;
  Precision ratio  = 0.;
};

struct ShapeSafetyUsefulnessReplay {
  ShapeCheckContext context;
  ShapeSafetyUsefulnessProbe probes[2]; // offset along -normal, +normal
};

/// Unit directions on a Fibonacci sphere: deterministic and evenly spread.
inline Vec_t ShapeFibonacciDirection(int i, int n)
{
  const Precision z   = 1. - (2. * i + 1.) / n;
  const Precision r   = std::sqrt(std::max(Precision(0.), 1. - z * z));
  const Precision phi = i * 2.39996322972865332; // golden angle
  return Vec_t(r * std::cos(phi), r * std::sin(phi), z);
}

/// Smallest directional distance from `point` over `n` Fibonacci directions and `extra`, capped by `bound`.
template <typename ImplT>
inline Precision ShapeSafetyReferenceDistance(ImplT const *volume, const Vec_t &point, bool outside, int n,
                                              const Vec_t &extra, Precision bound)
{
  auto query = [&](const Vec_t &v) {
    return outside ? volume->DistanceToIn(point, v) : volume->DistanceToOut(point, v);
  };
  Precision d_ref = bound;
  for (int i = 0; i <= n; ++i) {
    const Precision d = query(i < n ? ShapeFibonacciDirection(i, n) : extra);
    if (d >= 0. && d < d_ref) d_ref = d;
  }
  return d_ref;
}

/// One point at `offset` from the surface along side * normal.
template <typename ImplT>
void EvaluateShapeSafetyUsefulnessProbe(ImplT const *volume, const Vec_t &surface_point, const Vec_t &normal,
                                        Precision offset, Precision side, ShapeSafetyUsefulnessProbe &out)
{
  const Vec_t point = surface_point + side * offset * normal;
  const auto inside = volume->Inside(point);
  if (inside == vecgeom::EnumInside::kSurface) return;
  const bool outside = inside == vecgeom::EnumInside::kOutside;
  const Vec_t back   = -side * normal; // toward the seed surface
  Precision d_ref    = ShapeSafetyReferenceDistance(volume, point, outside, 16, back, offset);
  if (d_ref < 1e-6) return;
  const Precision s = outside ? volume->SafetyToIn(point) : volume->SafetyToOut(point);
  if (s < kShapeSafetyUsefulnessCandidate * d_ref)
    d_ref = ShapeSafetyReferenceDistance(volume, point, outside, 1024, back, d_ref); // denser before reporting
  out.checked = true;
  out.outside = outside;
  out.point   = point;
  out.safety  = s;
  out.d_ref   = d_ref;
  out.ratio   = s / d_ref;
}

/// Usefulness probes from a surface sample: one point on each side, at a log-spaced offset along the normal.
template <typename ImplT>
void EvaluateShapeSafetyUsefulness(ImplT const *volume, const Vec_t &surface_point, int sample_index,
                                   ShapeSafetyUsefulnessReplay &out)
{
  Vec_t normal;
  if (!volume->Normal(surface_point, normal) || !(normal.Mag2() > 0.)) return;
  normal.Normalize();
  Vec_t lo, hi;
  volume->Extent(lo, hi);
  const Precision diag = (hi - lo).Mag();
  // Deterministic offset in [1e-5, 0.3 diag], log-spaced, from the sample index.
  const Precision frac = std::fmod(sample_index * 0.61803398874989485, 1.);
  const Precision lo_t = 1e-5, hi_t = std::max(Precision(2e-5), 0.3 * diag);
  const Precision offset = std::exp(std::log(lo_t) + frac * (std::log(hi_t) - std::log(lo_t)));
  EvaluateShapeSafetyUsefulnessProbe(volume, surface_point, normal, offset, -1., out.probes[0]);
  EvaluateShapeSafetyUsefulnessProbe(volume, surface_point, normal, offset, 1., out.probes[1]);
}

/// Run the family on up to max_seeds surface samples, evenly strided; candidates go to `sink`.
template <typename ImplT>
ShapeSafetyUsefulnessSummary RunShapeSafetyUsefulnessChecks(ImplT const *volume, const ShapeContractSampleView &samples,
                                                            int max_seeds, ShapeContractViolationSink &sink)
{
  ShapeSafetyUsefulnessSummary summary;
  const int available = samples.max_points_surface;
  const int seeds     = std::max(1, max_seeds);
  const int stride    = std::max(1, (available + seeds - 1) / seeds);
  for (int i = 0; i < available; i += stride) {
    const int sample_index = samples.offset_surface + i;
    ShapeSafetyUsefulnessReplay probe;
    probe.context = MakeShapeCheckContext(samples, sample_index);
    EvaluateShapeSafetyUsefulness(volume, samples.Point(sample_index), sample_index, probe);
    for (auto const &side : probe.probes) {
      if (!side.checked) continue;
      ++summary.points_checked;
      summary.min_ratio = std::min(summary.min_ratio, side.ratio);
      if (side.ratio < kShapeSafetyUsefulnessReport) ++summary.below_report;
      if (side.ratio < kShapeSafetyUsefulnessCandidate) {
        ++summary.candidates;
        sink.Record(side.outside ? "Safety usefulness candidate SafetyToIn" : "Safety usefulness candidate SafetyToOut",
                    side.point, Vec_t(0., 0., 0.), side.safety, probe.context);
      }
    }
  }
  return summary;
}

template <typename ImplT>
ShapeSafetyUsefulnessReplay ReplayShapeSafetyUsefulnessSample(ImplT const *volume,
                                                              const ShapeContractSampleView &samples, int sample_index)
{
  ShapeSafetyUsefulnessReplay replay;
  replay.context = MakeShapeCheckContext(samples, sample_index);
  if (replay.context.sample_group != ShapeSampleCategory::kSurface) return replay;
  EvaluateShapeSafetyUsefulness(volume, samples.Point(sample_index), sample_index, replay);
  return replay;
}

inline std::string DescribeShapeSafetyUsefulnessReplay(const ShapeSafetyUsefulnessReplay &replay)
{
  std::ostringstream out;
  out << std::setprecision(17) << "safety_usefulness sample_index=" << replay.context.sample_index;
  const char *label[2] = {"-normal", "+normal"};
  for (int i = 0; i < 2; ++i) {
    auto const &probe = replay.probes[i];
    out << "\n  " << label[i] << ":";
    if (!probe.checked) {
      out << " no probe (not a surface sample, no normal, surface point or reference distance below 1e-6)";
      continue;
    }
    out << " point=" << FormatVec(probe.point) << (probe.outside ? " SafetyToIn=" : " SafetyToOut=") << probe.safety
        << " d_ref=" << probe.d_ref << " ratio=" << probe.ratio;
  }
  return out.str();
}

} // namespace test
} // namespace vecgeom

#endif
