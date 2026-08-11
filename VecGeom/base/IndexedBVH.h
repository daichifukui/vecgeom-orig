/// \file IndexedBVH.h
/// \brief BVH over a set of primitive AABBs, using explicit child indices.
///
/// Unlike @c BVH (base/BVH.h), which stores a fixed-depth complete binary tree as an implicit heap
/// (children of node `id` at `2*id+1`/`2*id+2`), nodes here carry an explicit child index. Children
/// are still allocated as a contiguous pair, so traversal remains `first`/`first+1`, but the tree may
/// be unbalanced and only grows as deep as the data requires -- the layout needed for high-quality
/// builders (surface area heuristic (SAH) sweep, reinsertion optimization) that do not produce
/// complete trees.
///
/// Intended to eventually supersede @c BVH; both currently coexist behind build-time switches.
///
/// Started June 2026 by Sandro Wenzel (sandro.wenzel@cern.ch) and Tristan Wenzel
/// (tristan.wenzel@cern.ch).

#ifndef VECGEOM_BASE_INDEXEDBVH_H_
#define VECGEOM_BASE_INDEXEDBVH_H_

#include "VecGeom/base/AABB.h"
#include "VecGeom/base/Assert.h"
#include "VecGeom/base/BVH.h" // reuse BVHIntersectContext<Real_t> / BVHPointQueryContext<Real_t>
#include "VecGeom/base/Config.h"
#include "VecGeom/base/Cuda.h"

#include <algorithm>
#include <cstddef>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace vecgeom {
namespace cuda {
template <typename Real_t>
class IndexedBVH;
template <typename Real_t>
struct IndexedBVHNode;
} // namespace cuda
VECGEOM_DEVICE_DECLARE_CONV_TEMPLATE(class, IndexedBVH, typename);
VECGEOM_DEVICE_DECLARE_CONV_TEMPLATE(struct, IndexedBVHNode, typename);
inline namespace VECGEOM_IMPL_NAMESPACE {

/**
 * A single IndexedBVH node, exposed as @c IndexedBVH::Node. Kept top-level (like @c cuda::AABB in BVH)
 * so that @c cuda::IndexedBVHNode<Real_t>* can be named in host code, where @c cuda::IndexedBVH is only
 * forward-declared and its nested types are therefore unnameable.
 *
 * Leaf (@c count > 0): @c first indexes this leaf's first primitive in @c fPrimId. Inner (@c count == 0):
 * its children are the contiguous node pair @c first, @c first + 1.
 */
template <typename Real_t>
struct IndexedBVHNode {
  /// Bounds as [min_x, max_x, min_y, max_y, min_z, max_z]. This supports octant-indexed near/far
  /// loads on CUDA and fixed-address endpoint loads on the host (madmann91 bvh::v2 layout).
  Real_t bounds[6];
  int first{0};
  int count{0};

  VECCORE_ATT_HOST_DEVICE
  bool IsLeaf() const { return count > 0; }

  VECCORE_ATT_HOST_DEVICE
  AABB<Real_t> Bounds() const
  {
    return AABB<Real_t>(Vector3D<Real_t>(bounds[0], bounds[2], bounds[4]),
                        Vector3D<Real_t>(bounds[1], bounds[3], bounds[5]));
  }

  VECCORE_ATT_HOST
  void SetBounds(const AABB<Real_t> &b)
  {
    const auto lo  = b.Min();
    const auto hi  = b.Max();
    const auto inf = std::numeric_limits<Real_t>::infinity();
    // One stored ULP covers query-point narrowing without adding work in PointQuery's hot path.
    bounds[0] = std::nextafter(lo[0], -inf);
    bounds[1] = std::nextafter(hi[0], inf);
    bounds[2] = std::nextafter(lo[1], -inf);
    bounds[3] = std::nextafter(hi[1], inf);
    bounds[4] = std::nextafter(lo[2], -inf);
    bounds[5] = std::nextafter(hi[2], inf);
  }
};

/**
 * @brief BVH over a set of primitive AABBs, built on the host with a cost-based sweep SAH.
 * @details Per-primitive AABBs are retained (indexed by primitive id), so @c Intersect can prefilter
 * each primitive by its own box (@c check_leaf_bb, on by default). Callers whose leaf hook already
 * performs an exact geometric test may pass @c check_leaf_bb=false.
 */
template <typename Real_t>
class IndexedBVH {
public:
  /** Maximum depth of the tree. Bounds the fixed traversal stacks. */
  static constexpr int BVH_MAX_DEPTH = 32;

  using Node = IndexedBVHNode<Real_t>;

  /**
   * Facet-oriented default retained for tessellated and extruded solids. The relatively high primitive cost and
   * small leaf cap reflect the exact facet work performed after an AABB candidate is accepted.
   */
  static constexpr Real_t kCostTraversal = Real_t(1.0);
  static constexpr Real_t kCostIntersect = Real_t(3.0);
  static constexpr int kMaxLeafSize      = 4;

  /// Host-side sweep-SAH policy. It affects construction only and is not stored in the device object.
  struct BuildConfig {
    /// Relative cost of descending through an internal node.
    double traversalCost{double(kCostTraversal)};
    /// Relative cost of testing one primitive in a leaf.
    double primitiveCost{double(kCostIntersect)};
    /// Largest non-improving leaf accepted before forcing a median split.
    int maxLeafSize{kMaxLeafSize};
  };

  /// Keep trees that fit in one binary level of default leaves fine-grained for point location.
  static constexpr int kVolumeFineTreeLevels    = 1;
  static constexpr int kVolumeWideLeafThreshold = kMaxLeafSize * (1 << kVolumeFineTreeLevels);
  static constexpr int kVolumeWideLeafFactor    = 3;

  /**
   * Build policy for daughter-volume navigation.
   * Large trees model an internal-node visit as two child AABB tests and permit wider leaves because
   * their primitive AABB tests are cheap. Small trees retain fine leaves for point location.
   * @param primitiveCount Number of primitive boxes in the hierarchy, including split boxes.
   */
  static constexpr BuildConfig VolumeNavigationBuildConfig(int primitiveCount)
  {
    return primitiveCount <= kVolumeWideLeafThreshold ? BuildConfig{1.0, 2.0, kMaxLeafSize}
                                                      : BuildConfig{2.0, 1.0, kVolumeWideLeafFactor * kMaxLeafSize};
  }

  IndexedBVH() = default;

  /**
   * Constructor.
   * @param rootId Id of the volume/solid this BVH was built for (opaque to this class).
   * @param ptrAABB Array of @p nChild (min,max) corner pairs, one per primitive.
   * @param nChild Number of primitives.
   */
  VECCORE_ATT_HOST
  IndexedBVH(int rootId, Vector3D<Precision> const *ptrAABB, int nChild)
      : IndexedBVH(rootId, ptrAABB, nChild, BuildConfig{})
  {
  }

  /**
   * Construct an identity-mapped hierarchy with an explicit host build policy.
   * @param rootId Id of the volume/solid this BVH was built for.
   * @param ptrAABB Array of @p nChild (min,max) corner pairs.
   * @param nChild Number of primitive boxes.
   * @param config Host-side construction policy.
   */
  VECCORE_ATT_HOST
  IndexedBVH(int rootId, Vector3D<Precision> const *ptrAABB, int nChild, BuildConfig const &config)
      : IndexedBVH(rootId, ptrAABB, nChild, nullptr, 0, config)
  {
  }

  /**
   * Construct a BVH whose primitive boxes optionally map to a smaller set of items.
   * @param rootId Id of the volume/solid this BVH was built for.
   * @param ptrAABB Array of @p nChild (min,max) corner pairs.
   * @param nChild Number of primitive boxes.
   * @param boxToDaughter Optional primitive-box to item map. Null means identity.
   * @param nDaughter Number of mapped items, or zero to derive it from the map.
   * @param config Host-side construction policy.
   */
  VECCORE_ATT_HOST
  IndexedBVH(int rootId, Vector3D<Precision> const *ptrAABB, int nChild, int const *boxToDaughter, int nDaughter = 0,
             BuildConfig const &config = BuildConfig{})
      : fRootId(rootId), fNPrim(nChild)
  {
    VECGEOM_VALIDATE(nChild > 0, << "Cannot construct IndexedBVH for a volume with no primitives!");
    VECGEOM_VALIDATE(config.traversalCost > 0. && config.primitiveCost > 0. && config.maxLeafSize > 0,
                     << "IndexedBVH build costs and maximum leaf size must be positive!");

    if (boxToDaughter) {
      VECGEOM_VALIDATE(nDaughter <= 0 || nDaughter <= nChild,
                       << "Cannot construct IndexedBVH with more mapped items than primitive boxes!");
      int mappedDaughters = 0;
      for (int boxId = 0; boxId < nChild; ++boxId) {
        int const daughterId = boxToDaughter[boxId];
        VECGEOM_VALIDATE(daughterId >= 0, << "Cannot construct IndexedBVH with a negative mapped item id!");
        VECGEOM_VALIDATE(daughterId < nChild, << "Cannot construct IndexedBVH with a sparse mapped-item id!");
        VECGEOM_VALIDATE(nDaughter <= 0 || daughterId < nDaughter,
                         << "Cannot construct IndexedBVH with an item id outside the configured range!");
        mappedDaughters = std::max(mappedDaughters, daughterId + 1);
      }
      if (nDaughter <= 0) nDaughter = mappedDaughters;

      std::vector<bool> seen(nDaughter, false);
      for (int boxId = 0; boxId < nChild; ++boxId)
        seen[boxToDaughter[boxId]] = true;
      VECGEOM_VALIDATE(std::all_of(seen.begin(), seen.end(), [](bool value) { return value; }),
                       << "Cannot construct IndexedBVH when a mapped item has no primitive box!");

      fNDaughter     = nDaughter;
      fBoxToDaughter = new int[nChild];
      std::copy(boxToDaughter, boxToDaughter + nChild, fBoxToDaughter);
    }

    fPrimId = new int[nChild];
    std::iota(fPrimId, fPrimId + nChild, 0);

    // Per-primitive AABBs indexed by primitive id, same role as BVH::fAABBs. Corners are rounded
    // outward when narrowing Precision -> Real_t, so a float BVH over double geometry stays conservative.
    fAABBs = new AABB<Real_t>[nChild];
    for (int i = 0; i < nChild; ++i) {
      Vector3D<Real_t> lo(RoundOutward<true>(ptrAABB[2 * i].x()), RoundOutward<true>(ptrAABB[2 * i].y()),
                          RoundOutward<true>(ptrAABB[2 * i].z()));
      Vector3D<Real_t> hi(RoundOutward<false>(ptrAABB[2 * i + 1].x()), RoundOutward<false>(ptrAABB[2 * i + 1].y()),
                          RoundOutward<false>(ptrAABB[2 * i + 1].z()));
      fAABBs[i] = AABB<Real_t>(lo, hi);
    }

    // A binary tree with at most nChild leaves has at most 2 * nChild - 1 nodes.
    fNodeCapacity = std::max(1, 2 * nChild - 1);
    fNodes        = new Node[fNodeCapacity];
    fNNodes       = 1;
    BuildNode(0, 0, fAABBs, fPrimId, fPrimId + nChild, config);

    // The recursive builder needs worst-case 2*N-1 scratch capacity. SAH normally stops at wider
    // leaves, so discard the unused tail once construction is complete. Traversal indices remain
    // unchanged because the live nodes already occupy the contiguous prefix [0, fNNodes).
    if (fNNodes < fNodeCapacity) {
      auto *compactNodes = new Node[fNNodes];
      std::copy(fNodes, fNodes + fNNodes, compactNodes);
      delete[] fNodes;
      fNodes        = compactNodes;
      fNodeCapacity = fNNodes;
    }
  }

#ifdef VECGEOM_ENABLE_CUDA
  VECCORE_ATT_HOST_DEVICE
  IndexedBVH(int rootId, int nPrim, int nNodes, Node *nodes, int *primId, AABB<Real_t> *aabbs)
      : IndexedBVH(rootId, nPrim, 0, nNodes, nodes, primId, aabbs, nullptr)
  {
  }

  /**
   * Constructor for GPU residency, adopting (without owning) device buffers produced by CopyToGpu();
   * they belong to the surrounding CUDA allocation. Mirrors the device constructor of @c BVH.
   */
  VECCORE_ATT_HOST_DEVICE
  IndexedBVH(int rootId, int nPrim, int nDaughter, int nNodes, Node *nodes, int *primId, AABB<Real_t> *aabbs,
             int *boxToDaughter, int daughterNNodes = 0, Node *daughterNodes = nullptr, int *daughterPrimId = nullptr,
             AABB<Real_t> *daughterAABBs = nullptr)
      : fRootId(rootId), fNPrim(nPrim), fNDaughter(nDaughter), fNNodes(nNodes), fNodeCapacity(nNodes), fNodes(nodes),
        fPrimId(primId), fAABBs(aabbs), fBoxToDaughter(boxToDaughter), fDaughterNNodes(daughterNNodes),
        fDaughterNodeCapacity(daughterNNodes), fDaughterNodes(daughterNodes), fDaughterPrimId(daughterPrimId),
        fDaughterAABBs(daughterAABBs)
  {
  }
#endif

#ifdef VECGEOM_CUDA_INTERFACE
  /** Copy nodes, primitive ids and per-primitive AABBs to the device and construct an instance at
   * @p addr. Unlike BVH::CopyToGpu, this needs no LogicalVolume lookup. */
  DevicePtr<cuda::IndexedBVH<Real_t>> CopyToGpu(void *addr) const;
#endif

  /// Accessors shared by primitive and volume-navigation clients.
  VECCORE_ATT_HOST_DEVICE int GetRootId() const { return fRootId; }
  VECCORE_ATT_HOST_DEVICE int GetRootNChild() const { return fNPrim; }
  VECCORE_ATT_HOST_DEVICE int GetRootNDaughter() const { return fNDaughter; }
  VECCORE_ATT_HOST_DEVICE int GetNNodes() const { return fNNodes; }
  VECCORE_ATT_HOST_DEVICE const Node *GetNodes() const { return fNodes; }
  VECCORE_ATT_HOST_DEVICE const int *GetPrimId() const { return fPrimId; }
  VECCORE_ATT_HOST_DEVICE const AABB<Real_t> *GetAABBs() const { return fAABBs; }
  VECCORE_ATT_HOST_DEVICE const int *GetBoxToDaughter() const { return fBoxToDaughter; }
  VECCORE_ATT_HOST_DEVICE bool HasDaughterMap() const { return fBoxToDaughter != nullptr; }
  VECCORE_ATT_HOST_DEVICE int GetDaughterId(int boxId) const { return fBoxToDaughter ? fBoxToDaughter[boxId] : boxId; }
  VECCORE_ATT_HOST_DEVICE bool UsesOriginalSafetyHierarchy() const { return fDaughterNodes != nullptr; }
  VECCORE_ATT_HOST_DEVICE const AABB<Real_t> *GetDaughterAABBs() const { return fDaughterAABBs; }
  VECCORE_ATT_HOST_DEVICE const AABB<Real_t> *GetSafetyAABBs() const
  {
    return fDaughterAABBs ? fDaughterAABBs : fAABBs;
  }
  VECCORE_ATT_HOST_DEVICE int GetSafetyDaughterId(int boxId) const
  {
    return fDaughterNodes ? boxId : GetDaughterId(boxId);
  }

  std::size_t GetAllocatedSize() const
  {
    std::size_t size = static_cast<std::size_t>(fNodeCapacity) * sizeof(Node) +
                       static_cast<std::size_t>(fNPrim) * (sizeof(int) + sizeof(AABB<Real_t>));
    if (fBoxToDaughter) size += static_cast<std::size_t>(fNPrim) * sizeof(int);
    if (fDaughterNodes) {
      size += static_cast<std::size_t>(fDaughterNodeCapacity) * sizeof(Node) +
              static_cast<std::size_t>(fNDaughter) * (sizeof(int) + sizeof(AABB<Real_t>));
    }
    return size;
  }

  /** Return the compact array bytes allocated by CopyToGpu(), excluding the object itself. */
  std::size_t GetDeviceAllocatedSize() const
  {
    std::size_t size = static_cast<std::size_t>(fNNodes) * sizeof(Node) +
                       static_cast<std::size_t>(fNPrim) * (sizeof(int) + sizeof(AABB<Real_t>));
    if (fBoxToDaughter) size += static_cast<std::size_t>(fNPrim) * sizeof(int);
    if (fDaughterNodes) {
      size += static_cast<std::size_t>(fDaughterNNodes) * sizeof(Node) +
              static_cast<std::size_t>(fNDaughter) * (sizeof(int) + sizeof(AABB<Real_t>));
    }
    return size;
  }

  /** Transfer an identity-mapped BVH into this mapped BVH for Safety queries. */
  VECCORE_ATT_HOST
  void AdoptOriginalSafetyHierarchy(IndexedBVH<Real_t> &source)
  {
    VECGEOM_VALIDATE(fBoxToDaughter && !fDaughterNodes && fNDaughter > 0,
                     << "Original Safety hierarchy requires a mapped IndexedBVH!");
    VECGEOM_VALIDATE(
        source.fRootId == fRootId && source.fNPrim == fNDaughter && !source.fBoxToDaughter && !source.fDaughterNodes,
        << "Original Safety hierarchy does not match the mapped IndexedBVH items!");

    fDaughterNNodes       = source.fNNodes;
    fDaughterNodeCapacity = source.fNodeCapacity;
    fDaughterNodes        = source.fNodes;
    fDaughterPrimId       = source.fPrimId;
    fDaughterAABBs        = source.fAABBs;
    source.fNPrim         = 0;
    source.fNNodes        = 0;
    source.fNodeCapacity  = 0;
    source.fNodes         = nullptr;
    source.fPrimId        = nullptr;
    source.fAABBs         = nullptr;
  }

  ~IndexedBVH() { Clear(); }

  VECCORE_ATT_HOST
  void Clear()
  {
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
    delete[] fNodes;
    fNodes = nullptr;
    delete[] fPrimId;
    fPrimId = nullptr;
    delete[] fAABBs;
    fAABBs = nullptr;
    delete[] fBoxToDaughter;
    fBoxToDaughter = nullptr;
    delete[] fDaughterNodes;
    fDaughterNodes = nullptr;
    delete[] fDaughterPrimId;
    fDaughterPrimId = nullptr;
    delete[] fDaughterAABBs;
    fDaughterAABBs = nullptr;
#endif
  }

  /*
   * Intersect() walks the tree with a ray, calling @p intersect_hook for the primitives of every leaf
   * crossed within the current step; the hook may shrink ctx.step_max to prune, or return true to stop.
   * Semantics match BVH::Intersect(), including check_leaf_bb (see the class doc).
   */
  template <bool check_leaf_bb = true, typename Real_i, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE void Intersect(const Vector3D<Real_i> &localpoint, const Vector3D<Real_i> &localdir,
                                         Real_i step, leaf_function &&intersect_hook) const
  {
    unsigned int stack[BVH_MAX_DEPTH];
    int sp = 0;

    Vector3D<Real_t> binvdir(static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[0]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[1]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[2]));
    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    Real_t bstep = static_cast<Real_t>(step);

    // CUDA reuses these direction-sign bits to select each node's near/far bounds. The host slab
    // path uses fixed-address loads instead; after inlining, the unused sign calculation disappears.
    const unsigned int octant =
        (binvdir[0] < Real_t(0.) ? 1u : 0u) | (binvdir[1] < Real_t(0.) ? 2u : 0u) | (binvdir[2] < Real_t(0.) ? 4u : 0u);

    BVHIntersectContext<Real_t> hitcontext{-1, 0, Real_t(0.), bstep};

    Real_t tmin;
    if (!IntersectOctant(fNodes[0].bounds, blocalpoint, binvdir, octant, bstep, tmin)) return;

    unsigned int top = 0;
    for (;;) {
      while (!fNodes[top].IsLeaf()) {
        const unsigned int childL = fNodes[top].first;
        const unsigned int childR = childL + 1;

        Real_t tminL, tminR;
        const bool hitL = IntersectOctant(fNodes[childL].bounds, blocalpoint, binvdir, octant, bstep, tminL);
        const bool hitR = IntersectOctant(fNodes[childR].bounds, blocalpoint, binvdir, octant, bstep, tminR);

        if (hitL) {
          // Descend into the closer child, defer the other: shrinks bstep as fast as possible.
          unsigned int near = childL;
          if (hitR) {
            unsigned int far = childR;
            if (tminR < tminL) {
              near = childR;
              far  = childL;
            }
            stack[sp++] = far;
          }
          top = near;
        } else if (hitR) {
          top = childR;
        } else {
          goto pop;
        }
      }

      hitcontext.nLeafPrims = fNodes[top].count;
      for (int i = 0; i < fNodes[top].count; ++i) {
        const int prim = fPrimId[fNodes[top].first + i];
        Real_t approach{Real_t(0.)};
        if ((check_leaf_bb && fAABBs[prim].IntersectInvDirApproach(blocalpoint, binvdir, bstep, approach)) ||
            !check_leaf_bb) {
          hitcontext.primID   = prim;
          hitcontext.step_max = bstep;
          hitcontext.tnear    = approach;
          if (intersect_hook(hitcontext)) break;
          bstep = hitcontext.step_max; // set by the hook for pruning
        }
      }

    pop:
      if (sp == 0) return;
      top = stack[--sp];
    }
  }

  /**
   * Descend nodes and primitive boxes containing @p localpoint.
   *
   * The hook receives a primitive-box id and returns true to stop traversal.
   * Mapped clients resolve that id with GetDaughterId().
   */
  template <bool check_leaf_bb = true, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE bool LocatePoint(Vector3D<Precision> localpoint, leaf_function &&primitive_hook) const
  {
    unsigned int stack[BVH_MAX_DEPTH];
    int sp = 0;

    const Vector3D<Real_t> point(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    if (!fNodes[0].Bounds().Contains(point)) return false;

    unsigned int top = 0;
    for (;;) {
      while (!fNodes[top].IsLeaf()) {
        const unsigned int childL = fNodes[top].first;
        const unsigned int childR = childL + 1;
        const bool inL            = fNodes[childL].Bounds().Contains(point);
        const bool inR            = fNodes[childR].Bounds().Contains(point);

        if (inL) {
          if (inR) stack[sp++] = childR;
          top = childL;
        } else if (inR) {
          top = childR;
        } else {
          goto pop;
        }
      }

      for (int i = 0; i < fNodes[top].count; ++i) {
        const int prim = fPrimId[fNodes[top].first + i];
        if ((!check_leaf_bb || fAABBs[prim].Contains(point)) && primitive_hook(prim)) return true;
      }

    pop:
      if (sp == 0) return false;
      top = stack[--sp];
    }
  }

  /** Check daughter intersections using the same mapped-candidate contract as @c BVH. */
  template <typename Navigator, typename Real_i>
  VECCORE_ATT_HOST_DEVICE void CheckDaughterIntersections(const Vector3D<Real_i> &localpoint,
                                                          const Vector3D<Real_i> &localdir, Real_i &step,
                                                          long const last_exited_id, long &hitcandidate_index) const
  {
    const bool mapped = HasDaughterMap();
    Intersect<true>(localpoint, localdir, step, [&](BVHIntersectContext<Real_t> &ctx) {
      const int prim = GetDaughterId(ctx.primID);
      if (last_exited_id >= 0 && Navigator::SkipItem(fRootId, prim, last_exited_id)) return false;

      const auto approach = static_cast<Real_i>(ctx.tnear);
      Real_i dist;
      if (!mapped) {
        dist = Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach * localdir, localdir, step);
        if (dist > Real_i(0.)) dist += approach;
      } else {
        dist = Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach * localdir, localdir,
                                                vecgeom::Max(step - approach, Real_i(0.)));
        if (dist < Real_i(0.)) dist = Real_i(0.);
        dist += approach;
      }
      if (dist < step) {
        dist               = vecgeom::Max(dist, Real_i(0.));
        step               = dist;
        ctx.step_max       = static_cast<Real_t>(dist);
        hitcandidate_index = prim;
      }
      return false;
    });
  }

  /** Run the production ray traversal while collecting benchmark diagnostics. */
  template <typename Navigator, typename Real_i>
  VECCORE_ATT_HOST_DEVICE void CheckDaughterIntersectionsBenchmark(
      const Vector3D<Real_i> &localpoint, const Vector3D<Real_i> &localdir, Real_i &step, long const last_exited_id,
      long &hitcandidate_index, long &total_visited_children, long &total_visited_leaves, long &total_cut_nodes,
      long &total_scheduled_nodes, long *total_intersected_children = nullptr, long *total_candidate_calls = nullptr,
      long *total_deferred_nodes = nullptr, long *total_prunable_deferred_nodes = nullptr,
      long *maximum_stack_depth = nullptr) const
  {
    struct StackItem {
      unsigned int node;
      Real_t tnear;
    };

    total_visited_children = 0;
    total_visited_leaves   = 0;
    total_cut_nodes        = 0;
    total_scheduled_nodes  = 0;
    if (total_intersected_children) *total_intersected_children = 0;
    if (total_candidate_calls) *total_candidate_calls = 0;
    if (total_deferred_nodes) *total_deferred_nodes = 0;
    if (total_prunable_deferred_nodes) *total_prunable_deferred_nodes = 0;
    if (maximum_stack_depth) *maximum_stack_depth = 0;

    StackItem stack[BVH_MAX_DEPTH];
    int sp = 0;

    Vector3D<Real_t> binvdir(static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[0]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[1]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[2]));
    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    Real_t bstep = static_cast<Real_t>(step);
    const unsigned int octant =
        (binvdir[0] < Real_t(0.) ? 1u : 0u) | (binvdir[1] < Real_t(0.) ? 2u : 0u) | (binvdir[2] < Real_t(0.) ? 4u : 0u);

    Real_t rootNear;
    if (!IntersectOctant(fNodes[0].bounds, blocalpoint, binvdir, octant, bstep, rootNear)) {
      ++total_cut_nodes;
      return;
    }

    const bool mapped = HasDaughterMap();
    unsigned int top  = 0;
    for (;;) {
      while (!fNodes[top].IsLeaf()) {
        const unsigned int childL = fNodes[top].first;
        const unsigned int childR = childL + 1;
        Real_t tminL, tminR;
        const bool hitL = IntersectOctant(fNodes[childL].bounds, blocalpoint, binvdir, octant, bstep, tminL);
        const bool hitR = IntersectOctant(fNodes[childR].bounds, blocalpoint, binvdir, octant, bstep, tminR);

        total_scheduled_nodes += static_cast<long>(hitL) + static_cast<long>(hitR);
        if (hitL) {
          unsigned int near = childL;
          if (hitR) {
            unsigned int far = childR;
            Real_t farNear   = tminR;
            if (tminR < tminL) {
              near    = childR;
              far     = childL;
              farNear = tminL;
            }
            stack[sp++] = StackItem{far, farNear};
            if (total_deferred_nodes) ++*total_deferred_nodes;
            if (maximum_stack_depth) *maximum_stack_depth = vecgeom::Max(*maximum_stack_depth, long(sp));
          }
          top = near;
        } else if (hitR) {
          top = childR;
        } else {
          goto pop;
        }
      }

      ++total_visited_leaves;
      for (int i = 0; i < fNodes[top].count; ++i) {
        ++total_visited_children;
        const int boxId = fPrimId[fNodes[top].first + i];
        Real_t approach{Real_t(0.)};
        if (!fAABBs[boxId].IntersectInvDirApproach(blocalpoint, binvdir, bstep, approach)) continue;
        if (total_intersected_children) ++*total_intersected_children;

        const int prim = GetDaughterId(boxId);
        if (last_exited_id >= 0 && Navigator::SkipItem(fRootId, prim, last_exited_id)) continue;
        if (total_candidate_calls) ++*total_candidate_calls;

        const auto approach_i = static_cast<Real_i>(approach);
        Real_i dist;
        if (!mapped) {
          dist = Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach_i * localdir, localdir, step);
          if (dist > Real_i(0.)) dist += approach_i;
        } else {
          dist = Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach_i * localdir, localdir,
                                                  vecgeom::Max(step - approach_i, Real_i(0.)));
          if (dist < Real_i(0.)) dist = Real_i(0.);
          dist += approach_i;
        }
        if (dist < step) {
          dist               = vecgeom::Max(dist, Real_i(0.));
          step               = dist;
          bstep              = static_cast<Real_t>(dist);
          hitcandidate_index = prim;
        }
      }

    pop:
      if (sp == 0) return;
      const auto deferred = stack[--sp];
      if (total_prunable_deferred_nodes && deferred.tnear > bstep) ++*total_prunable_deferred_nodes;
      top = deferred.node;
    }
  }

  /** Return the first approached daughter bound using the same candidate contract as @c BVH. */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE void ApproachNextDaughter(Vector3D<Precision> localpoint, Vector3D<Precision> localdir,
                                                    Precision &step, long const last_exited_id) const
  {
    Intersect<true>(localpoint, localdir, step, [&](BVHIntersectContext<Real_t> &ctx) {
      const int prim  = GetDaughterId(ctx.primID);
      const auto dist = Navigator::CandidateApproachSolid(fRootId, prim, localpoint, localdir);
      if (dist < step && !(dist <= Precision(0.) && Navigator::SkipItem(fRootId, prim, last_exited_id))) {
        step         = dist;
        ctx.step_max = static_cast<Real_t>(dist);
      }
      return false;
    });
  }

  /** Compute Safety for an identity-mapped hierarchy. */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSafety(Vector3D<Precision> localpoint, Precision safety,
                                                  Precision limit            = InfinityLength<Precision>(),
                                                  Precision min_valid_safety = -InfinityLength<Precision>()) const
  {
    return ComputeSafetyImpl<Navigator>(fNodes, fPrimId, fAABBs, true, localpoint, safety, limit, min_valid_safety);
  }

  /** Compute Safety for a mapped hierarchy, selecting the optional original-daughter hierarchy. */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSplitSafety(Vector3D<Precision> localpoint, Precision safety,
                                                       Precision limit            = InfinityLength<Precision>(),
                                                       Precision min_valid_safety = -InfinityLength<Precision>()) const
  {
    const bool useDaughterHierarchy = fDaughterNodes != nullptr;
    return ComputeSafetyImpl<Navigator>(useDaughterHierarchy ? fDaughterNodes : fNodes,
                                        useDaughterHierarchy ? fDaughterPrimId : fPrimId,
                                        useDaughterHierarchy ? fDaughterAABBs : fAABBs, useDaughterHierarchy,
                                        localpoint, safety, limit, min_valid_safety);
  }

  /** Run the production Safety reduction while collecting benchmark diagnostics. */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSafetyBenchmark(Vector3D<Precision> localpoint, Precision safety,
                                                           Precision limit, Precision min_valid_safety,
                                                           long &visited_nodes, long &visited_leaves,
                                                           long &primitive_box_tests, long &relevant_boxes,
                                                           long &limit_shortcuts, long &candidate_calls,
                                                           long &cut_nodes) const
  {
    const bool useDaughterHierarchy = fDaughterNodes != nullptr;
    const Node *nodes               = useDaughterHierarchy ? fDaughterNodes : fNodes;
    const int *primId               = useDaughterHierarchy ? fDaughterPrimId : fPrimId;
    const AABB<Real_t> *aabbs       = useDaughterHierarchy ? fDaughterAABBs : fAABBs;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;
    const Vector3D<Real_t> point(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));

    do {
      const unsigned int id = *--ptr;
      ++visited_nodes;
      if (static_cast<Precision>(ConservativeSafetySqr(nodes[id], point)) > safety * safety) {
        ++cut_nodes;
        continue;
      }

      if (nodes[id].IsLeaf()) {
        ++visited_leaves;
        for (int i = 0; i < nodes[id].count; ++i) {
          ++primitive_box_tests;
          const int boxId       = primId[nodes[id].first + i];
          const int prim        = useDaughterHierarchy ? boxId : GetDaughterId(boxId);
          const auto safetyLeaf = aabbs[boxId].Safety(localpoint);
          if (safetyLeaf >= safety) continue;
          ++relevant_boxes;
          if (safetyLeaf > limit) {
            safety = safetyLeaf;
            ++limit_shortcuts;
            continue;
          }
          ++candidate_calls;
          const Precision dist = Navigator::CandidateSafetyToIn(fRootId, prim, localpoint);
          if (dist > min_valid_safety && dist < safety) safety = dist;
        }
      } else {
        const unsigned int childL = nodes[id].first;
        const unsigned int childR = childL + 1;
        const Real_t safetySqrL   = ConservativeSafetySqr(nodes[childL], point);
        const Real_t safetySqrR   = ConservativeSafetySqr(nodes[childR], point);
        const Precision limitSqr  = safety * safety;
        const bool traverseL      = static_cast<Precision>(safetySqrL) < limitSqr;
        const bool traverseR      = static_cast<Precision>(safetySqrR) < limitSqr;

        if (safetySqrR < safetySqrL) {
          if (traverseL) *ptr++ = childL;
          if (traverseR) *ptr++ = childR;
        } else {
          if (traverseR) *ptr++ = childR;
          if (traverseL) *ptr++ = childL;
        }
      }
    } while (ptr > stack);

    return safety;
  }

  /** Find the first non-excluded daughter containing @p localpoint. */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE vecgeom::Inside_t LevelInside(long const exclude_item_id,
                                                        Vector3D<Precision> const &localpoint, long &container_id,
                                                        Vector3D<Precision> &daughterlocalpoint) const
  {
    vecgeom::Inside_t result = kOutside;
    LocatePoint(localpoint, [&](int boxId) {
      const int prim = GetDaughterId(boxId);
      if (Navigator::SkipItem(fRootId, prim, exclude_item_id)) return false;
      const auto inside = Navigator::CandidateInside(fRootId, prim, localpoint, daughterlocalpoint);
      if (inside == kOutside) return false;
      container_id = Navigator::ItemId(fRootId, prim);
      result       = inside;
      return true;
    });
    return result;
  }

  /*
   * PointQuery() mirrors BVH::PointQuery(): returns a squared safety estimate against the primitives
   * reachable from the root, calling @p primitive_hook for every primitive of every visited leaf,
   * which may shrink ctx.safetySqr.
   */
  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision PointQuery(Vector3D<Precision> localpoint, leaf_function &&primitive_hook,
                                               Precision limit_sq = InfinityLength<Precision>()) const
  {
    return PointQueryImpl<return_top_estimate>(fNodes, fPrimId, localpoint, std::forward<leaf_function>(primitive_hook),
                                               limit_sq);
  }

  /** Point query over the hierarchy selected for mapped-item Safety. */
  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision SafetyPointQuery(Vector3D<Precision> localpoint, leaf_function &&primitive_hook,
                                                     Precision limit_sq = InfinityLength<Precision>()) const
  {
    const Node *nodes = fDaughterNodes ? fDaughterNodes : fNodes;
    const int *primId = fDaughterPrimId ? fDaughterPrimId : fPrimId;
    return PointQueryImpl<return_top_estimate>(nodes, primId, localpoint, std::forward<leaf_function>(primitive_hook),
                                               limit_sq);
  }

  /** Estimate isotropic ray traversal work from surface-area ratios. */
  VECCORE_ATT_HOST void EstimateTraversalWork(double &nodeVisits, double &primitiveBoxTests,
                                              double &candidateCalls) const
  {
    nodeVisits = primitiveBoxTests = candidateCalls = 0.;
    if (!fNodes || !fPrimId || !fAABBs) return;

    const double rootArea = static_cast<double>(fNodes[0].Bounds().SurfaceArea());
    if (!(rootArea > 0.)) return;

    unsigned int stack[BVH_MAX_DEPTH];
    int sp   = 1;
    stack[0] = 0;
    while (sp > 0) {
      const unsigned int id    = stack[--sp];
      const double probability = id == 0 ? 1. : static_cast<double>(fNodes[id].Bounds().SurfaceArea()) / rootArea;
      nodeVisits += probability;
      if (fNodes[id].IsLeaf()) {
        primitiveBoxTests += probability * fNodes[id].count;
        for (int child = 0; child < fNodes[id].count; ++child) {
          const int boxId = fPrimId[fNodes[id].first + child];
          candidateCalls += static_cast<double>(fAABBs[boxId].SurfaceArea()) / rootArea;
        }
      } else {
        stack[sp++] = fNodes[id].first;
        stack[sp++] = fNodes[id].first + 1;
      }
    }
  }

  /** Estimate point-Safety traversal work for the hierarchy selected by SafetyPointQuery(). */
  VECCORE_ATT_HOST void EstimateSafetyWork(double &nodeVisits, double &primitiveBoxTests, double &candidateCalls) const
  {
    nodeVisits = primitiveBoxTests = candidateCalls = 0.;
    const Node *nodes                               = fDaughterNodes ? fDaughterNodes : fNodes;
    const int *primId                               = fDaughterPrimId ? fDaughterPrimId : fPrimId;
    const AABB<Real_t> *aabbs                       = fDaughterAABBs ? fDaughterAABBs : fAABBs;
    if (!nodes || !primId || !aabbs) return;

    const auto volume = [](AABB<Real_t> const &box) {
      const auto extent = box.Size();
      return static_cast<double>(extent[0]) * static_cast<double>(extent[1]) * static_cast<double>(extent[2]);
    };
    const double rootArea   = static_cast<double>(nodes[0].Bounds().SurfaceArea());
    const double rootVolume = volume(nodes[0].Bounds());
    if (!(rootArea > 0.) || !(rootVolume > 0.)) return;

    unsigned int stack[BVH_MAX_DEPTH];
    int sp   = 1;
    stack[0] = 0;
    while (sp > 0) {
      const unsigned int id = stack[--sp];
      nodeVisits += id == 0 ? 1. : static_cast<double>(nodes[id].Bounds().SurfaceArea()) / rootArea;
      if (nodes[id].IsLeaf()) {
        const double occupancy = id == 0 ? 1. : volume(nodes[id].Bounds()) / rootVolume;
        primitiveBoxTests += occupancy * nodes[id].count;
        for (int child = 0; child < nodes[id].count; ++child) {
          const int boxId = primId[nodes[id].first + child];
          candidateCalls += volume(aabbs[boxId]) / rootVolume;
        }
      } else {
        stack[sp++] = nodes[id].first;
        stack[sp++] = nodes[id].first + 1;
      }
    }
  }

private:
  int fRootId{0};
  int fNPrim{0};
  int fNDaughter{0};
  int fNNodes{0};
  int fNodeCapacity{0};
  Node *fNodes{nullptr};
  int *fPrimId{nullptr};
  AABB<Real_t> *fAABBs{nullptr}; ///< Per-primitive AABBs, indexed by primitive id.
  int *fBoxToDaughter{nullptr};  ///< Optional primitive-box id to mapped-item id.
  int fDaughterNNodes{0};
  int fDaughterNodeCapacity{0};
  Node *fDaughterNodes{nullptr};
  int *fDaughterPrimId{nullptr};
  AABB<Real_t> *fDaughterAABBs{nullptr};

  static constexpr Real_t kSafetyShrink = Real_t(1.) - Real_t(8.) * vecgeom::kEpsilonT<Real_t>;

  /** Squared node distance with a cheap downward bias for Real_t arithmetic. */
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Real_t ConservativeSafetySqr(const Node &node,
                                                                                   const Vector3D<Real_t> &point)
  {
    const Real_t dx = vecgeom::Max(vecgeom::Max(node.bounds[0] - point[0], Real_t(0.)), point[0] - node.bounds[1]);
    const Real_t dy = vecgeom::Max(vecgeom::Max(node.bounds[2] - point[1], Real_t(0.)), point[1] - node.bounds[3]);
    const Real_t dz = vecgeom::Max(vecgeom::Max(node.bounds[4] - point[2], Real_t(0.)), point[2] - node.bounds[5]);
    return kSafetyShrink * (dx * dx + dy * dy + dz * dz);
  }

  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision PointQueryImpl(const Node *nodes, const int *primId, Vector3D<Precision> localpoint,
                                                   leaf_function &&primitiveHook, Precision limitSq) const
  {
    struct StackItem {
      unsigned int node;
      Real_t safetySq;
    };
    StackItem stack[BVH_MAX_DEPTH], *ptr = &stack[1];

    const Vector3D<Real_t> point(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    Real_t safetySqr = static_cast<Real_t>(limitSq);

    stack[0].node     = 0;
    stack[0].safetySq = ConservativeSafetySqr(nodes[0], point);
    if (return_top_estimate && stack[0].safetySq > 0.) return stack[0].safetySq;

    do {
      const auto top        = *--ptr;
      const unsigned int id = top.node;
      if (top.safetySq > safetySqr) continue;

      if (nodes[id].IsLeaf()) {
        for (int i = 0; i < nodes[id].count; ++i) {
          const int prim = primId[nodes[id].first + i];
          BVHPointQueryContext<Real_t> ctx{prim, nodes[id].count, safetySqr};
          primitiveHook(ctx);
          safetySqr = vecCore::math::Min(safetySqr, ctx.safetySqr);
        }
      } else {
        const unsigned int childL = nodes[id].first;
        const unsigned int childR = childL + 1;
        const Real_t safetySqrL   = ConservativeSafetySqr(nodes[childL], point);
        const Real_t safetySqrR   = ConservativeSafetySqr(nodes[childR], point);
        bool traverseL            = safetySqrL < safetySqr;
        bool traverseR            = safetySqrR < safetySqr;

        if (return_top_estimate) {
          constexpr float threshold = 0.1;
          if (traverseL && safetySqrL > threshold) {
            traverseL = false;
            safetySqr = vecCore::math::Min(safetySqr, safetySqrL);
          }
          if (traverseR && safetySqrR > threshold) {
            traverseR = false;
            safetySqr = vecCore::math::Min(safetySqr, safetySqrR);
          }
        }
        // The stack is LIFO, so push the farther child first.
        if (safetySqrR < safetySqrL) {
          if (traverseL) *ptr++ = StackItem{childL, safetySqrL};
          if (traverseR) *ptr++ = StackItem{childR, safetySqrR};
        } else {
          if (traverseR) *ptr++ = StackItem{childR, safetySqrR};
          if (traverseL) *ptr++ = StackItem{childL, safetySqrL};
        }
      }
    } while (ptr > stack);

    return kSafetyShrink * safetySqr;
  }

  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSafetyImpl(const Node *nodes, const int *primId, const AABB<Real_t> *aabbs,
                                                      bool identityMapping, Vector3D<Precision> const &localpoint,
                                                      Precision safety, Precision limit, Precision minValidSafety) const
  {
    const Vector3D<Real_t> point(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
    // A tree cannot save many primitive-box tests when there are at most eight of them, while its
    // internal-node tests and stack traffic are measurable on a CPU. Keep the root test for cheap
    // rejection of distant points, then reduce the same primitive AABB lower bounds directly.
    // CandidateSafetyToIn is called under exactly the same pruning conditions as in the tree path,
    // so this changes traversal cost, not the computed safety. CUDA retains tree traversal because
    // the fine-grained culling measured faster there.
    const int primitiveCount = nodes == fDaughterNodes ? fNDaughter : fNPrim;
    if (primitiveCount <= kVolumeWideLeafThreshold) {
      if (static_cast<Precision>(ConservativeSafetySqr(nodes[0], point)) > safety * safety) return safety;
      for (int index = 0; index < primitiveCount; ++index) {
        const int boxId            = primId[index];
        const int prim             = identityMapping ? boxId : GetDaughterId(boxId);
        const Precision safetyLeaf = aabbs[boxId].Safety(localpoint);
        if (safetyLeaf >= safety) continue;
        if (safetyLeaf > limit) {
          safety = safetyLeaf;
          continue;
        }
        const Precision dist = Navigator::CandidateSafetyToIn(fRootId, prim, localpoint);
        if (dist > minValidSafety && dist < safety) safety = dist;
      }
      return safety;
    }
#endif

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    do {
      const unsigned int id = *--ptr;
      if (static_cast<Precision>(ConservativeSafetySqr(nodes[id], point)) > safety * safety) continue;

      if (nodes[id].IsLeaf()) {
        for (int i = 0; i < nodes[id].count; ++i) {
          const int boxId            = primId[nodes[id].first + i];
          const int prim             = identityMapping ? boxId : GetDaughterId(boxId);
          const Precision safetyLeaf = aabbs[boxId].Safety(localpoint);
          if (safetyLeaf >= safety) continue;
          if (safetyLeaf > limit) {
            safety = safetyLeaf;
            continue;
          }
          const Precision dist = Navigator::CandidateSafetyToIn(fRootId, prim, localpoint);
          if (dist > minValidSafety && dist < safety) safety = dist;
        }
      } else {
        const unsigned int childL = nodes[id].first;
        const unsigned int childR = childL + 1;
        const Real_t safetySqrL   = ConservativeSafetySqr(nodes[childL], point);
        const Real_t safetySqrR   = ConservativeSafetySqr(nodes[childR], point);
        const Precision limitSqr  = safety * safety;
        const bool traverseL      = static_cast<Precision>(safetySqrL) < limitSqr;
        const bool traverseR      = static_cast<Precision>(safetySqrR) < limitSqr;

        if (safetySqrR < safetySqrL) {
          if (traverseL) *ptr++ = childL;
          if (traverseR) *ptr++ = childR;
        } else {
          if (traverseR) *ptr++ = childR;
          if (traverseL) *ptr++ = childL;
        }
      }
    } while (ptr > stack);

    return safety;
  }

  /**
   * Ray-box slab test over the valid interval [0, @p step]. On CUDA, @p octant selects the near and
   * far bound of each axis directly. On the host, fixed-address loads followed by min/max compile
   * more efficiently than sign-dependent indexed loads on the measured CPUs. Both paths compute
   * the same entry/exit interval and therefore preserve hit decisions and near-child ordering.
   * @param[out] tmin Entry distance, clamped to >= 0; used by the caller for near/far child ordering.
   * @return whether the ray crosses @p bounds within [0, step].
   */
  VECCORE_ATT_HOST_DEVICE
  static bool IntersectOctant(const Real_t (&bounds)[6], const Vector3D<Real_t> &point, const Vector3D<Real_t> &invdir,
                              unsigned int octant, Real_t step, Real_t &tmin)
  {
#ifdef VECCORE_CUDA_DEVICE_COMPILATION
    // bit_i is 0/1 so 2*axis+bit_i / 2*axis+(1-bit_i) are plain indexed loads, no select per axis.
    const unsigned int bit0 = octant & 1u;
    const unsigned int bit1 = (octant >> 1) & 1u;
    const unsigned int bit2 = (octant >> 2) & 1u;

    const Real_t t0x = (bounds[bit0] - point[0]) * invdir[0];
    const Real_t t1x = (bounds[1 - bit0] - point[0]) * invdir[0];
    const Real_t t0y = (bounds[2 + bit1] - point[1]) * invdir[1];
    const Real_t t1y = (bounds[3 - bit1] - point[1]) * invdir[1];
    const Real_t t0z = (bounds[4 + bit2] - point[2]) * invdir[2];
    const Real_t t1z = (bounds[5 - bit2] - point[2]) * invdir[2];

    using vecCore::math::Max;
    using vecCore::math::Min;
    tmin = Max(Max(Max(t0x, t0y), t0z), Real_t(0.));
    // Same outward bias on the exit t as AABB::ComputeIntersectionInvDir, for float-narrowing safety.
    const Real_t tmax = Min(Min(Min(t1x, t1y), t1z) * (Real_t(1.) + vecgeom::kToleranceDist<Real_t>), step);
    return tmin <= tmax;
#else
    // Load both endpoints from fixed addresses; min/max assigns near and far after multiplication.
    // This is algebraically identical to selecting the bounds first from the direction octant.
    (void)octant;
    const Real_t t0x = (bounds[0] - point[0]) * invdir[0];
    const Real_t t1x = (bounds[1] - point[0]) * invdir[0];
    const Real_t t0y = (bounds[2] - point[1]) * invdir[1];
    const Real_t t1y = (bounds[3] - point[1]) * invdir[1];
    const Real_t t0z = (bounds[4] - point[2]) * invdir[2];
    const Real_t t1z = (bounds[5] - point[2]) * invdir[2];

    using vecCore::math::Max;
    using vecCore::math::Min;
    tmin              = Max(Max(Max(Min(t0x, t1x), Min(t0y, t1y)), Min(t0z, t1z)), Real_t(0.));
    const Real_t tmax = Min(
        Min(Min(Max(t0x, t1x), Max(t0y, t1y)), Max(t0z, t1z)) * (Real_t(1.) + vecgeom::kToleranceDist<Real_t>), step);
    return tmin <= tmax;
#endif
  }

  /**
   * Narrow @p v to @c Real_t rounding outward (down if @c isMin, up otherwise), so converting a double
   * AABB corner to float can only grow the box, never shrink it. A no-op when the narrowing is exact.
   */
  template <bool isMin, typename From>
  VECCORE_ATT_HOST static Real_t RoundOutward(From v)
  {
    Real_t r = static_cast<Real_t>(v);
    if (isMin ? (static_cast<From>(r) > v) : (static_cast<From>(r) < v)) {
      r = isMin ? std::nextafter(r, -std::numeric_limits<Real_t>::infinity())
                : std::nextafter(r, std::numeric_limits<Real_t>::infinity());
    }
    return r;
  }

  /**
   * Strict, stable 3D order along @p sortAxis, breaking ties on the other two axes so STL sorting
   * algorithms never see "equal" elements.
   */
  template <typename T>
  VECCORE_ATT_HOST static bool less3D(const T &left, const T &right, int sortAxis)
  {
    return left[sortAxis] < right[sortAxis] ||
           (left[sortAxis] == right[sortAxis] && (left[(sortAxis + 1) % 3] < right[(sortAxis + 1) % 3] ||
                                                  (left[(sortAxis + 1) % 3] == right[(sortAxis + 1) % 3] &&
                                                   left[(sortAxis + 2) % 3] < right[(sortAxis + 2) % 3])));
  }

  /**
   * Surface areas of the boxes enclosing the primitives left and right of each split position:
   * @c [k].first covers [begin, begin+k), @c [k].second covers [begin+k, end).
   * Ported from BVH.cpp::sweepSurfaceArea().
   */
  VECCORE_ATT_HOST
  static std::vector<std::pair<double, double>> SweepSurfaceArea(AABB<Real_t> const *boxes, int const *begin,
                                                                 int const *end)
  {
    if (begin >= end) return {};

    std::vector<std::pair<double, double>> areas(std::distance(begin, end), {0., 0.});

    AABB<Real_t> box{boxes[*begin]};
    for (auto it = begin + 1; it < end; ++it) {
      areas[it - begin].first = box.SurfaceArea();
      box                     = AABB<Real_t>::Union(box, boxes[*it]);
    }

    AABB<Real_t> box2{boxes[*(end - 1)]};
    for (auto it = end - 1; it >= begin; --it) {
      box2                     = AABB<Real_t>::Union(box2, boxes[*it]);
      areas[it - begin].second = box2.SurfaceArea();
    }

    return areas;
  }

  /**
   * Cost-based sweep SAH split over all three axes, minimizing c_trav + c_isect * sum of
   * child-probability * child-count. The baseline is the cost of not splitting at all, so a split is
   * only reported if genuinely cheaper.
   * @param[out] improves Whether a strictly cost-improving split was found.
   * @return First element of the second group when @p improves, otherwise @p last.
   */
  VECCORE_ATT_HOST
  static int *SweepSAHSplit(AABB<Real_t> const *boxes, int *first, int *last, Real_t nodeArea,
                            BuildConfig const &config, bool &improves)
  {
    const auto n         = std::distance(first, last);
    double bestCost      = double(n) * config.primitiveCost; // baseline: a single leaf
    int bestSplitAxis    = -1;
    int bestSplitOffset  = -1;
    const double invArea = 1.0 / double(nodeArea);

    int currentSortAxis = 0;
    auto sorter         = [boxes, &currentSortAxis](int a, int b) {
      const auto centroidA   = boxes[a].Center();
      const auto centroidB   = boxes[b].Center();
      constexpr double shift = 0.01;
      return less3D(centroidA + shift * (centroidA - boxes[a].Min()), centroidB + shift * (centroidB - boxes[b].Min()),
                    currentSortAxis);
    };

    for (int axis = 0; axis <= 2; ++axis) {
      currentSortAxis = axis;
      std::sort(first, last, sorter);

      const std::vector<std::pair<double, double>> sweep = SweepSurfaceArea(boxes, first, last);

      // k = number of elements in the left group; both groups must be non-empty.
      for (int *splitObject = first + 1; splitObject < last; ++splitObject) {
        const auto k      = std::distance(first, splitObject);
        const double cost = config.traversalCost +
                            config.primitiveCost * (sweep[k].first * invArea * k + sweep[k].second * invArea * (n - k));

        if (cost < bestCost) {
          bestCost        = cost;
          bestSplitAxis   = axis;
          bestSplitOffset = static_cast<int>(k);
        }
      }
    }

    improves = (bestSplitAxis != -1);
    if (!improves) return last;

    currentSortAxis = bestSplitAxis;
    std::sort(first, last, sorter);
    return first + bestSplitOffset;
  }

  /**
   * Median-centroid split along the longest axis of @p bounds, used as fallback when the leaf-size cap
   * forces a split the cost model declines (e.g. coincident boxes). Strictly interior for n >= 2.
   */
  VECCORE_ATT_HOST
  static int *MedianSplitLongestAxis(AABB<Real_t> const *boxes, int *first, int *last, AABB<Real_t> const &bounds)
  {
    const auto size = bounds.Size();
    const int axis  = (size[0] > size[2]) ? (size[0] > size[1] ? 0 : 1) : (size[1] > size[2] ? 1 : 2);
    int *mid        = first + std::distance(first, last) / 2;
    std::nth_element(first, mid, last,
                     [boxes, axis](int a, int b) { return less3D(boxes[a].Center(), boxes[b].Center(), axis); });
    return mid;
  }

  /** Recursively initialize node @p id for the primitive range [first,last). */
  VECCORE_ATT_HOST
  void BuildNode(int id, int depth, AABB<Real_t> const *boxes, int *first, int *last, BuildConfig const &config)
  {
    Node &node  = fNodes[id];
    const int n = static_cast<int>(std::distance(first, last));

    AABB<Real_t> bbox = boxes[*first];
    for (int *it = first + 1; it != last; ++it)
      bbox = AABB<Real_t>::Union(bbox, boxes[*it]);
    node.SetBounds(bbox);

    auto makeLeaf = [&] {
      node.first = static_cast<int>(first - fPrimId);
      node.count = n;
    };

    if (n == 1 || depth >= BVH_MAX_DEPTH) return makeLeaf();

    const Real_t nodeArea = bbox.SurfaceArea();
    bool improves         = false;
    int *pivot = (nodeArea > Real_t(0.)) ? SweepSAHSplit(boxes, first, last, nodeArea, config, improves) : last;

    if (!improves) {
      if (n <= config.maxLeafSize) return makeLeaf();
      // The leaf-size cap still forces a split: fall back to a median split.
      pivot = MedianSplitLongestAxis(boxes, first, last, bbox);
      // Truly degenerate (all primitives coincide): accept an oversized leaf rather than loop forever.
      if (pivot == first || pivot == last) return makeLeaf();
    }

    const int childL = fNNodes++;
    const int childR = fNNodes++;
    node.first       = childL;
    node.count       = 0;

    BuildNode(childL, depth + 1, boxes, first, pivot, config);
    BuildNode(childR, depth + 1, boxes, pivot, last, config);
  }
};

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_BASE_INDEXEDBVH_H_
