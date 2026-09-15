//===-- kernel/TessellatedImplementation.h ----------------------------------*- C++ -*-===//
//===--------------------------------------------------------------------------===//
/// @file TessellatedImplementation.h
/// @brief Navigation kernels for tessellated runtime solids.
/// @author mihaela.gheata@cern.ch, sandro.wenzel@cern.ch

#ifndef VECGEOM_VOLUMES_KERNEL_TESSELLATEDIMPLEMENTATION_H_
#define VECGEOM_VOLUMES_KERNEL_TESSELLATEDIMPLEMENTATION_H_

#include "VecGeom/base/Config.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/management/ABBoxImplementation.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include "VecGeom/volumes/TessellatedStruct.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include <VecCore/VecCore>

#include <cstdio>

namespace vecgeom {

VECGEOM_DEVICE_FORWARD_DECLARE(struct TessellatedImplementation;);
VECGEOM_DEVICE_DECLARE_CONV(struct, TessellatedImplementation);

inline namespace VECGEOM_IMPL_NAMESPACE {

class PlacedTessellated;
template <size_t NVERT, typename T>
class TessellatedStruct;
class UnplacedTessellated;

/// IndexedBVH leaves can contain several facets. Retest each conservatively rounded facet AABB so
/// a ray crossing the leaf bounds does not trigger expensive distance work for unrelated facets.
/// The outward-rounded boxes make this extra rejection conservative.
static constexpr bool kCheckFacetBB = true;

/// @brief Implements tessellated-solid navigation using BVH facet queries.
/// @details Point classification uses a fixed test ray and parity counting.
/// Distance and safety helpers query the runtime facet BVH and leave public
/// wrong-side sentinels to the wrapper methods.
struct TessellatedImplementation {

  using PlacedShape_t    = PlacedTessellated;
  using UnplacedStruct_t = TessellatedRuntimeStruct<Precision>;
  using UnplacedVolume_t = UnplacedTessellated;

  /**
   * @brief Traverse ray-intersected facet boxes near-first.
   * @details The visitor receives a mutable traversal bound initialized from
   * @p step. Reducing it prunes later nodes and boxes; returning true skips the
   * remaining facets in the current leaf.
   * @tparam check_leaf_bb Retest each facet AABB within an accepted leaf.
   * @tparam Real_v Query scalar type.
   * @tparam LeafFunction Facet visitor type.
   * @param bvh Facet hierarchy.
   * @param point Local ray origin.
   * @param direction Local ray direction.
   * @param step Initial ray bound.
   * @param visit Exact facet operation receiving `(facetId, traversalBound, approach)`;
   *              it may reduce the ray bound by reference. The approach is a
   *              conservative distance to the facet box (zero when not tested).
   */
  template <bool check_leaf_bb, typename Real_v, typename LeafFunction>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void VisitRayBoxes(FacetBVH_t const &bvh,
                                                                         Vector3D<Real_v> const &point,
                                                                         Vector3D<Real_v> const &direction, Real_v step,
                                                                         LeafFunction &&visit)
  {
    unsigned int stack[FacetBVH_t::kTraversalStackSize];
    int stackSize = 0;
    const Vector3D<float> bvhPoint(static_cast<float>(point[0]), static_cast<float>(point[1]),
                                   static_cast<float>(point[2]));
    const Vector3D<float> invDirection(1.f / vecgeom::NonZero(direction[0]), 1.f / vecgeom::NonZero(direction[1]),
                                       1.f / vecgeom::NonZero(direction[2]));
    const unsigned int octant =
        (invDirection[0] < 0.f ? 1u : 0u) | (invDirection[1] < 0.f ? 2u : 0u) | (invDirection[2] < 0.f ? 4u : 0u);
    float bvhStep = static_cast<float>(step);
    float approach;
    if (!bvh.IntersectNode(0, bvhPoint, invDirection, octant, bvhStep, approach)) return;

    auto const *nodes  = bvh.GetNodes();
    auto const *primId = bvh.GetPrimId();
    unsigned int top   = 0;
    for (;;) {
      while (!nodes[top].IsLeaf()) {
        const unsigned int childL = nodes[top].first;
        const unsigned int childR = childL + 1;
        float approachL, approachR;
        const bool hitL = bvh.IntersectNode(childL, bvhPoint, invDirection, octant, bvhStep, approachL);
        const bool hitR = bvh.IntersectNode(childR, bvhPoint, invDirection, octant, bvhStep, approachR);
        if (hitL) {
          unsigned int near = childL;
          if (hitR) {
            unsigned int far = childR;
            if (approachR < approachL) {
              near = childR;
              far  = childL;
            }
            stack[stackSize++] = far;
          }
          top = near;
        } else if (hitR) {
          top = childR;
        } else {
          goto pop;
        }
      }

      for (int i = 0; i < nodes[top].count; ++i) {
        const int facetId = primId[nodes[top].first + i];
        approach          = 0.f;
        if (check_leaf_bb && !bvh.IntersectBox(facetId, bvhPoint, invDirection, bvhStep, approach)) continue;
        if (visit(facetId, bvhStep, approach)) break;
      }

    pop:
      if (stackSize == 0) return;
      top = stack[--stackSize];
    }
  }

  /**
   * @brief Traverse facet boxes with a mutable squared-Safety bound.
   * @details Children are visited near-first. Entry queries may accept a
   * conservative node estimate instead of descending to facets.
   * @tparam return_top_estimate Permit conservative node estimates.
   * @tparam LeafFunction Facet Safety visitor type.
   * @param bvh Facet hierarchy.
   * @param localpoint Local query point.
   * @param limitSq Initial squared-Safety bound.
   * @param visit Exact facet Safety operation receiving `(facetId, safetySqr)`;
   *              it may reduce the squared bound by reference.
   * @return Reduced or conservatively estimated squared Safety.
   */
  template <bool return_top_estimate, typename LeafFunction>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Precision VisitPointSafetyBoxes(
      FacetBVH_t const &bvh, Vector3D<Precision> const &localpoint, Precision limitSq, LeafFunction &&visit)
  {
    struct StackItem {
      unsigned int node;
      float safetySqr;
    };
    StackItem stack[FacetBVH_t::kTraversalStackSize], *stackPtr = &stack[1];
    const Vector3D<float> point(static_cast<float>(localpoint[0]), static_cast<float>(localpoint[1]),
                                static_cast<float>(localpoint[2]));
    float safetySqr = static_cast<float>(limitSq);
    stack[0]        = StackItem{0, bvh.NodeSafetySqr(0, point)};
    if constexpr (return_top_estimate) {
      if (stack[0].safetySqr > 0.f) return static_cast<Precision>(stack[0].safetySqr);
    }

    auto const *nodes  = bvh.GetNodes();
    auto const *primId = bvh.GetPrimId();
    do {
      const auto current     = *--stackPtr;
      const unsigned int top = current.node;
      if (current.safetySqr > safetySqr) continue;
      if (nodes[top].IsLeaf()) {
        for (int i = 0; i < nodes[top].count; ++i)
          visit(primId[nodes[top].first + i], safetySqr);
        continue;
      }

      const unsigned int childL = nodes[top].first;
      const unsigned int childR = childL + 1;
      const float safetyL       = bvh.NodeSafetySqr(childL, point);
      const float safetyR       = bvh.NodeSafetySqr(childR, point);
      bool traverseL            = safetyL < safetySqr;
      bool traverseR            = safetyR < safetySqr;
      if constexpr (return_top_estimate) {
        constexpr float threshold = 0.1f;
        if (traverseL && safetyL > threshold) {
          traverseL = false;
          safetySqr = vecCore::math::Min(safetySqr, safetyL);
        }
        if (traverseR && safetyR > threshold) {
          traverseR = false;
          safetySqr = vecCore::math::Min(safetySqr, safetyR);
        }
      }
      if (safetyR < safetyL) {
        if (traverseL) *stackPtr++ = StackItem{childL, safetyL};
        if (traverseR) *stackPtr++ = StackItem{childR, safetyR};
      } else {
        if (traverseR) *stackPtr++ = StackItem{childR, safetyR};
        if (traverseL) *stackPtr++ = StackItem{childL, safetyL};
      }
    } while (stackPtr > stack);
    return FacetBVH_t::FinalizeSafetySqr(safetySqr);
  }

  /// @brief Test whether a point is inside the closed tessellated shell.
  /// @details A bounding-box rejection is followed by a parity count of facet
  /// intersections along the cached test direction.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point to test.
  /// @param[out] contains True when the parity count indicates containment.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Contains(UnplacedStruct_t const &tessellated,
                                                                    Vector3D<Real_v> const &point, bool &contains)
  {
    // quick check against bounding box
    contains = false;
    ABBoxImplementation::ABBoxContainsKernel(tessellated.fMinExtent, tessellated.fMaxExtent, point, contains);
    if (!contains) {
      return;
    }

    // More expensive parity check over facet boxes crossed by the test ray.
    int parity_counter = 0;
    VisitRayBoxes<kCheckFacetBB>(
        *tessellated.fBVH, point, tessellated.fTestDir, InfinityLength<Real_v>(), [&](int primID, float &, float) {
          const auto &facet = tessellated.fFacets[primID];
          // Keep the existing unexpanded parity test: extending adjacent
          // facets across a shared edge can add a spurious crossing.
          const auto this_dist = facet.template Distance<false>(point, tessellated.fTestDir /*, CAN GIVE EPSILON*/);
          if (this_dist < InfinityLength<Real_v>()) ++parity_counter;
          return false;
        });
    contains = (parity_counter % 2 == 1);
  }

  /// @brief Test the spatial surface band of a finite triangle.
  /// @details Keep this check out of line on CUDA for the measured distance-query benefit.
  /// @param facet Triangle with a unit normal.
  /// @param point Local point to classify.
  /// @return True within the half-tolerance band of the finite triangle.
  template <typename Real_v>
#ifdef VECCORE_CUDA_DEVICE_COMPILATION
  VECCORE_FORCE_NOINLINE
#else
  VECGEOM_FORCE_INLINE
#endif
      VECCORE_ATT_HOST_DEVICE static bool IsOnFiniteFacet(TriangularTile<Precision> const &facet,
                                                          Vector3D<Real_v> const &point)
  {
    const auto planeDistance = (point - facet.fVertices[0]).Dot(facet.fNormal);
    return Abs(planeDistance) < kHalfTolerance &&
           facet.template SafetySq<Real_v>(point) < Real_v(kHalfTolerance * kHalfTolerance);
  }

  /// @brief Classify a local point as inside, outside, or surface.
  /// @details Uses the same parity count as `Contains`, but with a
  /// tolerance-expanded bounding box and an early surface test based on the
  /// distance to the finite triangle, independently of the test-ray crossing.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point to classify.
  /// @param[out] inside Set to `kInside`, `kOutside`, or `kSurface`.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(UnplacedStruct_t const &tessellated,
                                                                  Vector3D<Real_v> const &point, Inside_t &inside)
  {
    // quick check against (tolerance enlarged) bounding box
    bool contains = false;
    ABBoxImplementation::ABBoxContainsKernel(tessellated.fMinExtent - Vector3D<Real_v>(kHalfTolerance),
                                             tessellated.fMaxExtent + Vector3D<Real_v>(kHalfTolerance), point,
                                             contains);
    if (!contains) {
      inside = kOutside;
      return;
    }

    int parity_counter = 0;
    bool onSurface     = false;
    const Vector3D<float> bvhPoint(point);
    const Vector3D<float> invDirection(1.f / NonZero(tessellated.fTestDir[0]), 1.f / NonZero(tessellated.fTestDir[1]),
                                       1.f / NonZero(tessellated.fTestDir[2]));
    // A surface point must also be close to the enclosing facet box. Include
    // the point's float-rounding error in this rejection-only bound; retain
    // the exact finite-triangle test and its original tolerance below.
    const float surfaceProbe = Max(float(kTolerance), 4.f * kEpsilonT<float> * bvhPoint.Abs().Max());
    // A point within surfaceProbe of a box cannot approach it later than
    // surfaceProbe / min(abs(direction)). Near-zero components only loosen
    // this rejection, so grazing test rays retain the exact surface check.
    const float surfaceApproach = surfaceProbe * invDirection.Abs().Max();
    VisitRayBoxes<kCheckFacetBB>(*tessellated.fBVH, point, tessellated.fTestDir, InfinityLength<Real_v>(),
                                 [&](int primID, float &, float approach) {
                                   const auto &facet = tessellated.fFacets[primID];
                                   if (approach < surfaceApproach && IsOnFiniteFacet(facet, point)) {
                                     onSurface = true;
                                     return true;
                                   }
                                   // Keep parity strict even though physical
                                   // distance queries tolerate shared edges.
                                   const auto this_dist =
                                       facet.template Distance<false>(point, tessellated.fTestDir, -kHalfTolerance);
                                   if (this_dist < InfinityLength<Real_v>()) ++parity_counter;
                                   return false;
                                 });
    if (onSurface) {
      inside = kSurface;
      return;
    }
    contains = (parity_counter % 2 == 1);
    inside   = contains ? Inside_t(kInside) : Inside_t(kOutside);
  }

  /// @brief Compute entry distance without wrong-side classification.
  /// @details The BVH traversal rejects facets whose normal faces away from an
  /// incoming ray. Surface starts can be recorded as a zero-entry fallback, but
  /// an ordinary positive intersection within tolerance wins when present.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Maximum distance to consider.
  /// @param[out] distance Nearest entry candidate or `kInfLength`.
  /// @param allow_surface_zero Allow a tolerated surface start to return zero.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToInNoConv(UnplacedStruct_t const &tessellated,
                                                                              Vector3D<Real_v> const &point,
                                                                              Vector3D<Real_v> const &direction,
                                                                              Real_v const &stepMax, Real_v &distance,
                                                                              bool allow_surface_zero = false)
  {
    distance                        = InfinityLength<Real_v>();
    bool found_surface_entry        = false;
    Real_v surface_entry_projection = Real_v(0.);

    // NOTE: a quick intersection check against the outer bounding box is already done as part of the BVH
    // intersection and does not need to be done in addition here
    VisitRayBoxes<kCheckFacetBB>(*tessellated.fBVH, point, direction, stepMax, [&](int primID, float &bvhStep, float) {
      const auto &facet = tessellated.fFacets[primID];
      // we are checking a triangle. Rule out early by a simple normal check
      const auto sp = facet.fNormal.Dot(direction);
      if (allow_surface_zero && sp < -kToleranceDist<Real_v>) {
        const auto plane_dist = (point - facet.fVertices[0]).Dot(facet.fNormal);
        if (Abs(plane_dist) < kToleranceDist<Real_v> &&
            facet.template SafetySq<Real_v>(point) < kToleranceDistSquared<Real_v>) {
          // Keep this as a fallback only: a positive ordinary intersection,
          // when found within normal tolerance, must win over the surface-zero
          // convention.
          found_surface_entry      = true;
          surface_entry_projection = Max(surface_entry_projection, -sp);
        }
      }
      const bool wrong_orientation = sp > 0.; // coming from outside the dot product must be negative
      if (wrong_orientation) return false;
      const auto this_dist = facet.Distance(point, direction, -kHalfTolerance);
      if (this_dist < distance) {
        // update stuff
        distance = Max(this_dist, Real_v(0.));
        bvhStep  = static_cast<float>(this_dist); // prune later boxes in BVH precision
      }
      return false;
    });
    if (found_surface_entry &&
        (distance == InfinityLength<Real_v>() || distance * surface_entry_projection > kToleranceDist<Real_v>)) {
      distance = Real_v(0.);
    }
  }

  /// @brief Compute distance from an outside or surface point to enter.
  /// @details Performs public wrong-side classification before delegating to
  /// the no-convention helper. Inside starts return `-1`.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Maximum distance to consider.
  /// @param[out] distance Entry distance, `-1`, or `kInfLength`.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToIn(UnplacedStruct_t const &tessellated,
                                                                        Vector3D<Real_v> const &point,
                                                                        Vector3D<Real_v> const &direction,
                                                                        Real_v const &stepMax, Real_v &distance)
  {
#ifndef VECGEOM_NO_WRONGSIDE_CONV
    Inside_t inside;
    Inside<Real_v>(tessellated, point, inside);
    if (inside == kInside) {
      distance = Real_v(-1.);
      return;
    }
    const bool allow_surface_zero = inside == kSurface;
#else
    const bool allow_surface_zero = false;
#endif
    DistanceToInNoConv<Real_v>(tessellated, point, direction, stepMax, distance, allow_surface_zero);
  }

  // An outward facet at a concave edge need not bound the forward material
  // interval. Resolve only such edge hits, using an interval bounded by the
  // next distinct facet intersection rather than a fixed-length push.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsNearFacetEdge(TriangularTile<Precision> const &facet,
                                                                           Vector3D<Real_v> const &hit)
  {
    bool onEdge = false;
    for (int i = 0; i < 3; ++i) {
      const auto edge = facet.fVertices[(i + 1) % 3] - facet.fVertices[i];
      const auto side = edge.Cross(facet.fNormal).Dot(hit - facet.fVertices[i]);
      onEdge |= side * side < kToleranceDistSquared<Real_v> * edge.Mag2();
    }
    return onEdge;
  }

  // Keep the rare extra traversals separate from the ordinary facet reduction.
  template <typename Real_v>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static void ResolveEdgeExit(UnplacedStruct_t const &tessellated,
                                                                             Vector3D<Real_v> hit,
                                                                             Vector3D<Real_v> const &direction,
                                                                             Real_v &distance, int &facetIndex)
  {
    do {
      Real_v next   = InfinityLength<Real_v>();
      int nextFacet = -1;
      VisitRayBoxes<kCheckFacetBB>(*tessellated.fBVH, hit, direction, next, [&](int primID, float &bvhStep, float) {
        const auto &other = tessellated.fFacets[primID];
        // Incident facets contain only the current root. In shallow directions
        // their plane roundoff can otherwise look like a distinct positive root.
        if (Abs((hit - other.fVertices[0]).Dot(other.fNormal)) < kToleranceDist<Real_v> &&
            other.template SafetySq<Real_v>(hit) < kToleranceDistSquared<Real_v>)
          return false;
        const auto candidate = other.Distance(hit, direction, Real_v(0.));
        if (candidate < next) {
          next      = candidate;
          nextFacet = primID;
          bvhStep   = static_cast<float>(candidate);
        }
        return false;
      });
      if (next == InfinityLength<Real_v>()) return;
      // No facet crossing lies inside this interval, so its midpoint decides
      // whether the current edge is an exit or only a touch.
      Inside_t inside;
      Inside<Real_v>(tessellated, hit + (Real_v(0.5) * next) * direction, inside);
      if (inside != kInside) return;
      distance += next;
      facetIndex = nextFacet;
      hit += next * direction;
    } while (!tessellated.FacetSupports(facetIndex) && IsNearFacetEdge(tessellated.fFacets[facetIndex], hit));
  }

  /// @brief Compute exit distance without wrong-side classification.
  /// @details The BVH traversal considers outward-facing facets and accepts
  /// tolerated tangent/outward starts as zero-exit candidates. Concave edge
  /// candidates with forward material continuation are skipped.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Maximum distance to consider.
  /// @param[out] distance Nearest exit candidate, `stepMax` when no exit is
  /// found before a finite limit, or `kInfLength` for an unbounded miss.
  /// @param[out] hitFacet Selected facet index, or -1 if no candidate is accepted;
  /// required only when RecordFacet is true.
  template <typename Real_v, bool AllowSurfaceZero, bool RecordFacet = false>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOutNoConv(UnplacedStruct_t const &tessellated,
                                                                               Vector3D<Real_v> const &point,
                                                                               Vector3D<Real_v> const &direction,
                                                                               Real_v const &stepMax, Real_v &distance,
                                                                               int *hitFacet = nullptr)
  {
    distance         = InfinityLength<Real_v>();
    int nearestFacet = -1;
    if constexpr (RecordFacet) *hitFacet = -1;

    VisitRayBoxes<kCheckFacetBB>(*tessellated.fBVH, point, direction, stepMax, [&](int primID, float &bvhStep, float) {
      const auto &facet = tessellated.fFacets[primID];
      // we are checking a triangle. Rule out early by a simple normal check
      const auto sp                = facet.fNormal.Dot(direction);
      const bool wrong_orientation = sp < 0.; // coming from inside the dot product must be positive
      const auto plane_dist        = (point - facet.fVertices[0]).Dot(facet.fNormal);
      // Accept t=0 for tangent/outward surface starts on the current facet;
      // genuinely inward starts must continue to the next exit surface.
      if (AllowSurfaceZero && sp >= -kToleranceDist<Real_v> && Abs(plane_dist) < kToleranceDist<Real_v>) {
        const auto safety_sq = facet.template SafetySq<Real_v>(point);
        if (safety_sq < kToleranceDistSquared<Real_v>) {
          distance     = Real_v(0.);
          bvhStep      = 0.f;
          nearestFacet = primID;
          return true;
        }
      }
      if (wrong_orientation) return false;
      // the -kHalfTolerance is to get 0 if we are on surface
      const auto this_dist = facet.Distance(point, direction, -kHalfTolerance); // /*, CAN GIVE EPSILON*/);
      if (this_dist < distance) {
        // update stuff
        distance     = Max(this_dist, Real_v(0.));
        bvhStep      = static_cast<float>(this_dist); // prune later boxes in BVH precision
        nearestFacet = primID;
      }
      return false;
    });
    if (nearestFacet >= 0 && !tessellated.FacetSupports(nearestFacet)) {
      const auto hit = point + distance * direction;
      if (IsNearFacetEdge(tessellated.fFacets[nearestFacet], hit)) {
        const auto originalDistance = distance;
        ResolveEdgeExit(tessellated, hit, direction, distance, nearestFacet);
        // Preserve the finite-limit fallback if rejecting a touch moved the
        // first real exit beyond the original search window.
        if (distance > stepMax && distance > originalDistance) {
          distance     = stepMax;
          nearestFacet = -1;
        }
      }
    }
    if constexpr (RecordFacet) *hitFacet = nearestFacet;
    if (distance == InfinityLength<Real_v>() && stepMax < InfinityLength<Real_v>()) {
      distance = stepMax;
    }
  }

  /// @brief Compute distance from an inside or surface point to leave.
  /// @details Performs public wrong-side classification before delegating to
  /// the no-convention helper. Outside starts return `-1`.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Maximum distance to consider.
  /// @param[out] distance Exit distance, `-1`, `stepMax` for finite-limit
  /// misses, or `kInfLength`.
  /// @param[out] hitInfo Optional supporting exit normal; false validity leaves normal storage untouched.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOut(UnplacedStruct_t const &tessellated,
                                                                         Vector3D<Real_v> const &point,
                                                                         Vector3D<Real_v> const &direction,
                                                                         Real_v const &stepMax, Real_v &distance,
                                                                         SurfaceHitView<Real_v> *hitInfo = nullptr)
  {
    if (hitInfo) {
      hitInfo->Clear();
      int hitFacet;
      DistanceToOutWithFacet(tessellated, point, direction, stepMax, distance, hitFacet);
      if (hitFacet >= 0) {
        const bool leftBehind = tessellated.FacetSupports(hitFacet);
        hitInfo->SetLeftBehind(leftBehind);
        if (leftBehind && hitInfo->WantsNormal())
          hitInfo->SetNormal(Vector3D<Real_v>(tessellated.fFacets[hitFacet].fNormal));
      }
      return;
    }
#ifndef VECGEOM_NO_WRONGSIDE_CONV
    Inside_t inside;
    Inside<Real_v>(tessellated, point, inside);
    if (inside == kOutside) {
      distance = Real_v(-1.);
      return;
    }
    if (inside == kSurface) {
      DistanceToOutNoConv<Real_v, true>(tessellated, point, direction, stepMax, distance);
      return;
    }
#endif
    DistanceToOutNoConv<Real_v, false>(tessellated, point, direction, stepMax, distance);
  }

  /// @brief Compute an exit distance and return the facet selected by the existing BVH minimization.
  /// @param tessellated Compact mesh data and facet BVH.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Maximum distance to consider.
  /// @param[out] distance Exit distance with the ordinary wrong-side convention.
  /// @param[out] hitFacet Winning facet, or -1 for an unaccepted crossing.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOutWithFacet(UnplacedStruct_t const &tessellated,
                                                                                  Vector3D<Real_v> const &point,
                                                                                  Vector3D<Real_v> const &direction,
                                                                                  Real_v const &stepMax,
                                                                                  Real_v &distance, int &hitFacet)
  {
    hitFacet = -1;
#ifndef VECGEOM_NO_WRONGSIDE_CONV
    Inside_t inside;
    Inside<Real_v>(tessellated, point, inside);
    if (inside == kOutside) {
      distance = Real_v(-1.);
      return;
    }
    if (inside == kSurface) {
      DistanceToOutNoConv<Real_v, true, true>(tessellated, point, direction, stepMax, distance, &hitFacet);
      return;
    }
#endif
    DistanceToOutNoConv<Real_v, false, true>(tessellated, point, direction, stepMax, distance, &hitFacet);
  }

  /// @brief Compute unsigned safety to enter without wrong-side classification.
  /// @details Uses cached surface anchor points to seed an upper BVH query
  /// limit, then asks the facet BVH for a squared safety estimate.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point.
  /// @param[out] safety Non-negative entry safety.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToInNoConv(UnplacedStruct_t const &tessellated,
                                                                            Vector3D<Real_v> const &point,
                                                                            Real_v &safety)
  {
    int isurf;

    // get a quick upper limit from the min-distance to fixed set of anchor points on the surface
    // --> this limits BVH search from the start
    // TODO: this should also be vectorizable on the CPU
    float upper_limit_sq = InfinityLength<float>();
    const float px = point.x(), py = point.y(), pz = point.z();
    for (int i = 0; i < TessellatedRuntimeStruct<float>::N; ++i) {
      float dx       = tessellated.fTestPoints_x[i] - px;
      float dy       = tessellated.fTestPoints_y[i] - py;
      float dz       = tessellated.fTestPoints_z[i] - pz;
      float dist2    = dx * dx + dy * dy + dz * dz;
      upper_limit_sq = Min(dist2, upper_limit_sq);
    }

    constexpr bool approxSafety = true; // can return early (without detailed safety, but never 0)
    const Real_v safetysq       = SafetySq<Real_v, approxSafety, double>(tessellated, point, isurf, upper_limit_sq);
    safety                      = Sqrt(safetysq);

    // Keep the NoConv helper unsigned; public wrappers own wrong-side conventions.
    // safety on boundary should be zero --> see ShapeTester
    if (safety < kTolerance) {
      safety = 0.;
    }
  }

  /// @brief Compute safety from an outside or surface point to enter.
  /// @details Performs public wrong-side classification before delegating to
  /// the no-convention helper. Inside starts return `-1`, and surface starts
  /// return zero.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point.
  /// @param[out] safety Entry safety, `-1`, or zero for surface starts.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToIn(UnplacedStruct_t const &tessellated,
                                                                      Vector3D<Real_v> const &point, Real_v &safety)
  {
#ifndef VECGEOM_NO_WRONGSIDE_CONV
    Inside_t inside;
    Inside<Real_v>(tessellated, point, inside);
    if (inside == kInside) {
      safety = Real_v(-1.);
      return;
    }
    // Surface-point safety is defined as zero; avoid the expensive BVH safety query in this case.
    if (inside == kSurface) {
      safety = Real_v(0.);
      return;
    }
#endif
    SafetyToInNoConv<Real_v>(tessellated, point, safety);
  }

  /// @brief Compute unsigned safety to leave without wrong-side classification.
  /// @details Uses cached surface anchor points to seed an upper BVH query
  /// limit, then asks the facet BVH for a squared safety estimate.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point.
  /// @param[out] safety Non-negative exit safety.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToOutNoConv(UnplacedStruct_t const &tessellated,
                                                                             Vector3D<Real_v> const &point,
                                                                             Real_v &safety)
  {
    int isurf;
    // get a quick upper limit from the min-distance to fixed set of anchor points on the surface
    // --> this limits BVH search from the start
    // TODO: this should also be vectorizable on the CPU

    float upper_limit_sq = InfinityLength<float>();
    const float px = point.x(), py = point.y(), pz = point.z();
    for (int i = 0; i < TessellatedRuntimeStruct<float>::N; ++i) {
      float dx       = tessellated.fTestPoints_x[i] - px;
      float dy       = tessellated.fTestPoints_y[i] - py;
      float dz       = tessellated.fTestPoints_z[i] - pz;
      float dist2    = dx * dx + dy * dy + dz * dz;
      upper_limit_sq = Min(dist2, upper_limit_sq);
    }

    constexpr bool approxSafety = true;
    Real_v safetysq             = SafetySq<Real_v, approxSafety, double>(tessellated, point, isurf, upper_limit_sq);
    safety                      = Sqrt(safetysq);

    // Keep the NoConv helper unsigned; public wrappers own wrong-side conventions.
    // safety on boundary should be zero --> see ShapeTester
    if (safety < kTolerance) {
      safety = 0.;
    }
  }

  /// @brief Compute safety from an inside or surface point to leave.
  /// @details Performs public wrong-side classification before delegating to
  /// the no-convention helper. Outside starts return `-1`, and surface starts
  /// return zero.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point.
  /// @param[out] safety Exit safety, `-1`, or zero for surface starts.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToOut(UnplacedStruct_t const &tessellated,
                                                                       Vector3D<Real_v> const &point, Real_v &safety)
  {
#ifndef VECGEOM_NO_WRONGSIDE_CONV
    Inside_t inside;
    Inside<Real_v>(tessellated, point, inside);
    if (inside == kOutside) {
      safety = Real_v(-1.);
      return;
    }
    // Surface-point safety is defined as zero; avoid the expensive BVH safety query in this case.
    if (inside == kSurface) {
      safety = Real_v(0.);
      return;
    }
#endif
    SafetyToOutNoConv<Real_v>(tessellated, point, safety);
  }

  /// @brief Compute the normal of the closest tessellated facet.
  /// @tparam Real_v Floating-point scalar type.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point.
  /// @param[out] valid True when a closest facet was identified.
  /// @return Facet normal, or zero when @p valid is false.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Vector3D<Real_v> NormalKernel(UnplacedStruct_t const &tessellated,
                                                                                    Vector3D<Real_v> const &point,
                                                                                    bool &valid)
  {
    // Computes the normal on a surface and returns it as a unit vector
    int isurf = -1;

    // TODO: should constrain search space !
    SafetySq<Real_v, false, double>(tessellated, point, isurf);
    if (isurf != -1) {
      valid = true;
      return tessellated.fFacets[isurf].fNormal;
    }
    valid = false;
    return Vector3D<Real_v>(0., 0., 0.);
  }

  /// @brief Query the BVH for squared distance to the closest relevant facet.
  /// @tparam Real_v Floating-point scalar type returned to callers.
  /// @tparam ToIn Selects the BVH side convention for entry or exit safety.
  /// @tparam T Internal precision used for facet safety comparisons.
  /// @param tessellated Runtime tessellated data.
  /// @param point Local point.
  /// @param[out] isurf Index of the closest visited facet, or `-1`.
  /// @param limit_sq Initial squared-distance limit for BVH pruning.
  /// @return Squared safety estimate returned by the BVH query.
  template <typename Real_v, bool ToIn, typename T = float>
  VECCORE_ATT_HOST_DEVICE static Real_v SafetySq(UnplacedStruct_t const &tessellated, Vector3D<Real_v> const &point,
                                                 int &isurf, Real_v limit_sq = InfinityLength<Real_v>())
  {
    T safetysq = limit_sq;
    isurf      = -1;
    Vector3D<T> pointv(point);

    const auto safety_estimated_sq =
        VisitPointSafetyBoxes<ToIn>(*tessellated.fBVH, point, limit_sq, [&](int primID, float &bvhSafetySqr) {
          const T this_safety_sq = tessellated.fFacets[primID].template SafetySq<T>(pointv);
          if (this_safety_sq < safetysq) {
            safetysq = this_safety_sq;
            isurf    = primID;
          }
          bvhSafetySqr = vecCore::math::Min(bvhSafetySqr, static_cast<float>(this_safety_sq));
        });
    // if (isurf != -1) {
    //  this is the best value
    //   return safetysq;
    // }
    // Somehow we'll need to know the safety was estimated or correct

    return safety_estimated_sq; // an estimate
  }
}; // end TessellatedImplementation

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_KERNEL_TESSELLATEDIMPLEMENTATION_H_
