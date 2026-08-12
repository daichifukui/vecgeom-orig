/// @file IndexedBVH.h
/// @brief Compact host-built, host/device-queryable BVH with explicit child indices.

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
#include <cstring>
#include <limits>
#include <new>
#include <numeric>
#include <type_traits>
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
 * @brief One node in the flat explicit-index hierarchy.
 *
 * A leaf has `count > 0`; `first` indexes the primitive permutation. An
 * internal node has `count == 0`; its children are `first` and `first + 1`.
 */
template <typename Real_t>
struct IndexedBVHNode {
  Real_t bounds[6]; ///< `[min_x,max_x,min_y,max_y,min_z,max_z]`, optimized for slab endpoint loads.
  int first{0};     ///< Primitive-permutation offset for a leaf, left-child node index otherwise.
  int count{0};     ///< Number of leaf primitives; zero identifies an internal node.

  /** Return whether this node is a leaf. */
  VECCORE_ATT_HOST_DEVICE
  bool IsLeaf() const { return count > 0; }

  /** Reconstruct this node's AABB from its interleaved bounds. */
  VECCORE_ATT_HOST_DEVICE
  AABB<Real_t> Bounds() const
  {
    return AABB<Real_t>(Vector3D<Real_t>(bounds[0], bounds[2], bounds[4]),
                        Vector3D<Real_t>(bounds[1], bounds[3], bounds[5]));
  }

  /** Store @p box with a one-ULP outward bias in the hierarchy precision. */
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
 * @brief Compact explicit-index BVH for primitive or mapped-item acceleration.
 *
 * @details A binary tree is stored in one compact node array. For example:
 *
 * @verbatim
 *                         node 0: inner, first=1
 *                         /                    \
 *        node 1: leaf, first=0,count=2    node 2: inner, first=3
 *                                         /                    \
 *                        node 3: leaf, first=2,count=1    node 4: leaf, first=3,count=2
 *
 * node index:       0       1       2       3       4
 * fNodes:         inner    leaf    inner    leaf    leaf
 * first:            1       0       3       2       3
 * count:            0       2       0       1       2
 *
 * fPrimId:         [4, 1, 0, 3, 2]
 *                    ^-- node 1 uses slots [0,2): box ids 4 and 1
 *
 * box id 4 -> fAABBs[4] -> optional fBoxToDaughter[4]
 * @endverbatim
 *
 * An inner node's children are `first` and `first + 1`. A leaf owns `count`
 * consecutive slots in `fPrimId`, starting at `first`. Each slot gives the box
 * id used to access `fAABBs`. `fBoxToDaughter` is optional and allows several
 * boxes to map to one item.
 * An optional second node/index/AABB set can be used for Safety queries.
 *
 * The host builder tests sweep-SAH splits on all axes. It keeps a leaf when the
 * split cost is not lower, unless the leaf cap forces a longest-axis median
 * split. Traversal is iterative, bounded by `BVH_MAX_DEPTH`, and near-first.
 *
 * CPU and CUDA use the same arrays. The CPU slab test uses fixed endpoint loads
 * and min/max; CUDA selects endpoints with direction-octant bits. CPU Safety
 * scans up to eight boxes directly; CUDA always traverses the tree.
 *
 * @tparam Real_t Scalar type stored in nodes and AABBs. Bounds are rounded
 *                    outward when converted to this type.
 */
template <typename Real_t>
class IndexedBVH {
public:
  /** Maximum construction depth; also bounds every fixed traversal stack. */
  static constexpr int BVH_MAX_DEPTH = 32;

  /// Node representation stored in the flat hierarchy array.
  using Node = IndexedBVHNode<Real_t>;

  /** Default policy for relatively expensive work after accepting an AABB candidate. */
  static constexpr Real_t kCostTraversal = Real_t(1.0); ///< Relative internal-node traversal cost.
  static constexpr Real_t kCostIntersect = Real_t(3.0); ///< Relative exact primitive-candidate cost.
  static constexpr int kMaxLeafSize      = 4;           ///< Default maximum non-improving leaf size.

  /** @brief Host-side sweep-SAH cost model; it is not stored in the hierarchy. */
  struct BuildConfig {
    /// Relative cost of descending through an internal node and testing its children.
    double traversalCost{double(kCostTraversal)};
    /// Relative cost of accepting and processing one primitive in a leaf.
    double primitiveCost{double(kCostIntersect)};
    /// Largest leaf retained when SAH finds no cost-improving split.
    int maxLeafSize{kMaxLeafSize};
  };

  /// Binary levels of default leaves retained by the fine-grained volume policy.
  static constexpr int kVolumeFineTreeLevels = 1;
  /// Largest primitive count using the fine-grained volume policy.
  static constexpr int kVolumeWideLeafThreshold = kMaxLeafSize * (1 << kVolumeFineTreeLevels);
  /// Scale factor converting the default leaf cap to the wide-leaf cap.
  static constexpr int kVolumeWideLeafFactor = 3;

  /**
   * @brief Return a wide-leaf policy for hierarchies with cheap primitive tests.
   *
   * Up to eight boxes use `{1,2,4}`; larger hierarchies use `{2,1,12}`.
   * @p primitiveCount includes mapped or split boxes.
   *
   * @param primitiveCount Number of primitive boxes in the hierarchy.
   * @return Sweep-SAH costs and leaf cap selected for this hierarchy size.
   */
  static constexpr BuildConfig VolumeNavigationBuildConfig(int primitiveCount)
  {
    return primitiveCount <= kVolumeWideLeafThreshold ? BuildConfig{1.0, 2.0, kMaxLeafSize}
                                                      : BuildConfig{2.0, 1.0, kVolumeWideLeafFactor * kMaxLeafSize};
  }

  IndexedBVH() = default;

  /**
   * @brief Construct an identity-mapped hierarchy with the default policy.
   *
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
   * @brief Construct an identity-mapped hierarchy with an explicit host policy.
   *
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
   * @brief Construct a hierarchy whose boxes may map to fewer logical items.
   *
   * @details The optional map must be dense in `[0,nDaughter)` and every item
   * must own at least one box. Repeated item ids are permitted and represent
   * conservative split boxes. Passing zero for @p nDaughter derives the count
   * from the largest mapped id.
   *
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
  /** Opaque byte-offset layout for one non-owning device view and its arrays. */
  struct DeviceImageLayout {
    int rootId{0};
    int nPrim{0};
    int nDaughter{0};
    int nNodes{0};
    int daughterNNodes{0};
    std::size_t nodesOffset{0};
    std::size_t primIdOffset{0};
    std::size_t aabbsOffset{0};
    std::size_t boxToDaughterOffset{0};
    std::size_t daughterNodesOffset{0};
    std::size_t daughterPrimIdOffset{0};
    std::size_t daughterAABBsOffset{0};
  };
  static_assert(std::is_trivially_copyable<DeviceImageLayout>::value,
                "IndexedBVH device-image layout must remain byte-copyable");

  /**
   * @brief Construct an identity-mapped non-owning device view.
   * @param rootId Opaque owner id used by callbacks.
   * @param nPrim Number of primitive boxes.
   * @param nNodes Number of hierarchy nodes.
   * @param nodes Node array.
   * @param primId Primitive-id permutation.
   * @param aabbs Primitive AABB array.
   */
  VECCORE_ATT_HOST_DEVICE
  IndexedBVH(int rootId, int nPrim, int nNodes, Node *nodes, int *primId, AABB<Real_t> *aabbs)
      : IndexedBVH(rootId, nPrim, 0, nNodes, nodes, primId, aabbs, nullptr)
  {
  }

  /**
   * @brief Construct a non-owning device view over already resident arrays.
   *
   * @details This constructor is called by `CopyToGpu()` through placement
   * construction. Device code must not release any supplied buffer.
   *
   * @param rootId Opaque owner id used by query callbacks.
   * @param nPrim Number of primitive boxes in the primary hierarchy.
   * @param nDaughter Number of mapped items, or zero for identity mapping.
   * @param nNodes Number of nodes in the primary hierarchy.
   * @param nodes Primary node array.
   * @param primId Primary primitive-id permutation.
   * @param aabbs Primary primitive AABBs.
   * @param boxToDaughter Optional primitive-box to item map.
   * @param daughterNNodes Number of nodes in the optional Safety hierarchy.
   * @param daughterNodes Optional original-item Safety node array.
   * @param daughterPrimId Optional original-item primitive permutation.
   * @param daughterAABBs Optional original-item AABBs.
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

  /**
   * @brief Replace one packed descriptor with a non-owning view over its arena.
   * @param arena Base address containing the descriptor and copied arrays.
   * @param objectOffset Byte offset of the descriptor/object slot.
   * @param target Optional separate address for the resulting view; the descriptor slot is used when null.
   */
  VECCORE_ATT_HOST_DEVICE
  static void MaterializeDeviceImage(char *arena, std::size_t objectOffset, IndexedBVH<Real_t> *target = nullptr)
  {
    DeviceImageLayout layout;
    memcpy(&layout, arena + objectOffset, sizeof(layout));

    auto *bvh = target ? target : reinterpret_cast<IndexedBVH<Real_t> *>(arena + objectOffset);
    if (layout.nPrim == 0) {
      new (bvh) IndexedBVH<Real_t>();
      return;
    }

    auto *nodes  = reinterpret_cast<Node *>(arena + layout.nodesOffset);
    auto *primId = reinterpret_cast<int *>(arena + layout.primIdOffset);
    auto *aabbs  = reinterpret_cast<AABB<Real_t> *>(arena + layout.aabbsOffset);
    auto *boxToDaughter =
        layout.boxToDaughterOffset ? reinterpret_cast<int *>(arena + layout.boxToDaughterOffset) : nullptr;
    auto *daughterNodes =
        layout.daughterNodesOffset ? reinterpret_cast<Node *>(arena + layout.daughterNodesOffset) : nullptr;
    auto *daughterPrimId =
        layout.daughterPrimIdOffset ? reinterpret_cast<int *>(arena + layout.daughterPrimIdOffset) : nullptr;
    auto *daughterAABBs =
        layout.daughterAABBsOffset ? reinterpret_cast<AABB<Real_t> *>(arena + layout.daughterAABBsOffset) : nullptr;

    new (bvh) IndexedBVH<Real_t>(layout.rootId, layout.nPrim, layout.nDaughter, layout.nNodes, nodes, primId, aabbs,
                                 boxToDaughter, layout.daughterNNodes, daughterNodes, daughterPrimId, daughterAABBs);
  }
#endif

#ifdef VECGEOM_CUDA_INTERFACE
  /**
   * @brief Reserve this BVH's arrays in a packed arena.
   * @param[in,out] nextOffset First free byte; advanced past the reserved arrays.
   * @return Opaque layout consumed by `PackDeviceImage()` and `MaterializeDeviceImage()`.
   */
  DeviceImageLayout MakeDeviceImageLayout(std::size_t &nextOffset) const;

  /**
   * @brief Write this BVH's descriptor and arrays into a host staging arena.
   * @param arena Base address of the staging arena.
   * @param arenaSize Available bytes in @p arena.
   * @param objectOffset Byte offset reserved for this BVH object.
   * @param layout Layout returned by `MakeDeviceImageLayout()` for this BVH.
   */
  void PackDeviceImage(char *arena, std::size_t arenaSize, std::size_t objectOffset,
                       DeviceImageLayout const &layout) const;

  /**
   * @brief Copy all active arrays and placement-construct a device view.
   *
   * @param addr Device address reserved for the `cuda::IndexedBVH` object.
   * @return Device pointer referring to the object constructed at @p addr.
   *
   * All active arrays share one packed allocation. Mapped and original-Safety
   * arrays are present only when needed. No `LogicalVolume` lookup is required.
   */
  DevicePtr<cuda::IndexedBVH<Real_t>> CopyToGpu(void *addr) const;
#endif

  /// Opaque owner id supplied at construction.
  VECCORE_ATT_HOST_DEVICE int GetRootId() const { return fRootId; }
  /// Number of primitive boxes in the primary hierarchy, including split boxes.
  VECCORE_ATT_HOST_DEVICE int GetRootNChild() const { return fNPrim; }
  /// Number of mapped items, or zero for an identity-mapped hierarchy.
  VECCORE_ATT_HOST_DEVICE int GetRootNDaughter() const { return fNDaughter; }
  /// Number of live nodes in the primary hierarchy.
  VECCORE_ATT_HOST_DEVICE int GetNNodes() const { return fNNodes; }
  /// Primary flat node array.
  VECCORE_ATT_HOST_DEVICE const Node *GetNodes() const { return fNodes; }
  /// Primary leaf-slot to primitive-box permutation.
  VECCORE_ATT_HOST_DEVICE const int *GetPrimId() const { return fPrimId; }
  /// Primary primitive AABBs indexed by primitive-box id.
  VECCORE_ATT_HOST_DEVICE const AABB<Real_t> *GetAABBs() const { return fAABBs; }
  /// Optional primitive-box to mapped-item table.
  VECCORE_ATT_HOST_DEVICE const int *GetBoxToDaughter() const { return fBoxToDaughter; }
  /// Whether primitive boxes are mapped to a smaller item set.
  VECCORE_ATT_HOST_DEVICE bool HasDaughterMap() const { return fBoxToDaughter != nullptr; }
  /// Resolve a primitive-box id to its mapped item id, or return it unchanged.
  VECCORE_ATT_HOST_DEVICE int GetDaughterId(int boxId) const { return fBoxToDaughter ? fBoxToDaughter[boxId] : boxId; }
  /// Whether Safety uses an adopted hierarchy over original item AABBs.
  VECCORE_ATT_HOST_DEVICE bool UsesOriginalSafetyHierarchy() const { return fDaughterNodes != nullptr; }
  /// Original item AABBs used by the optional Safety hierarchy.
  VECCORE_ATT_HOST_DEVICE const AABB<Real_t> *GetDaughterAABBs() const { return fDaughterAABBs; }
  /// AABBs belonging to the hierarchy currently selected for Safety.
  VECCORE_ATT_HOST_DEVICE const AABB<Real_t> *GetSafetyAABBs() const
  {
    return fDaughterAABBs ? fDaughterAABBs : fAABBs;
  }
  /// Resolve a Safety primitive id to its original item id.
  VECCORE_ATT_HOST_DEVICE int GetSafetyDaughterId(int boxId) const
  {
    return fDaughterNodes ? boxId : GetDaughterId(boxId);
  }

  /** @return Bytes owned by the active host arrays, excluding the object itself. */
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

  /** @return Active device-array payload bytes, excluding layout, alignment, and object storage. */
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

  /**
   * @brief Adopt an identity-mapped hierarchy for original-item Safety queries.
   *
   * The primary hierarchy remains unchanged. Node, index, and AABB ownership
   * moves from @p source to the optional Safety arrays.
   *
   * @param source Matching identity-mapped hierarchy over exactly
   *               `GetRootNDaughter()` original items.
   */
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

  /** Release every host-owned primary, mapping, and Safety array. */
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

  /**
   * @brief Traverse ray-intersected leaves and invoke a primitive callback.
   *
   * Children are visited near-first. The hook may reduce `step_max`; returning
   * true skips the remaining primitives in the current leaf.
   *
   * @tparam check_leaf_bb Retest each primitive AABB before invoking the hook.
   * @tparam Real_i Scalar query precision.
   * @tparam leaf_function Callable accepting `BVHIntersectContext<Real_t>&`.
   * @param localpoint Ray origin in owner-local coordinates.
   * @param localdir Ray direction in owner-local coordinates.
   * @param step Maximum ray distance considered.
   * @param intersect_hook Primitive candidate callback.
   */
  template <bool check_leaf_bb = true, typename Real_i, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE void Intersect(const Vector3D<Real_i> &localpoint, const Vector3D<Real_i> &localdir,
                                         Real_i step, leaf_function &&intersect_hook) const
  {
    unsigned int stack[kTraversalStackSize];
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
   * @brief Visit primitive boxes containing a point.
   *
   * @tparam check_leaf_bb Retest primitive boxes after the containing leaf.
   * @tparam leaf_function Callable accepting a primitive-box id and returning
   *                       true to stop the complete traversal.
   * @param localpoint Point in owner-local coordinates.
   * @param primitive_hook Primitive-box callback. Mapped clients resolve the
   *                       supplied id with `GetDaughterId()`.
   * @return Whether the callback requested early termination.
   */
  template <bool check_leaf_bb = true, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE bool LocatePoint(Vector3D<Precision> localpoint, leaf_function &&primitive_hook) const
  {
    unsigned int stack[kTraversalStackSize];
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

  /**
   * @brief Find the nearest daughter entry along a bounded ray.
   *
   * Primitive-box ids are mapped before the exact query. The query starts at
   * the box entry distance. A mapped box may start inside its item, so a
   * negative residual distance is clamped to zero.
   *
   * @tparam Navigator Static adapter providing daughter geometry callbacks.
   * @tparam Real_i Scalar query precision.
   * @param localpoint Ray origin in mother-local coordinates.
   * @param localdir Ray direction in mother-local coordinates.
   * @param[in,out] step Maximum step on input; nearest accepted entry on output.
   * @param last_exited_id Placed-volume id excluded from immediate re-entry, or
   *                       a negative value when no exclusion applies.
   * @param[out] hitcandidate_index Daughter index of the nearest accepted hit;
   *                                unchanged when no closer daughter is found.
   */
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

  /**
   * @brief Run `CheckDaughterIntersections()` while collecting traversal work.
   * @details This diagnostic path reproduces the candidate semantics of
   * `CheckDaughterIntersections()`; it is not used by normal queries.
   */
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

    StackItem stack[kTraversalStackSize];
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

  /**
   * @brief Reduce @p step to the nearest approached daughter solid.
   *
   * The hierarchy filters candidate boxes; the callback tests the mapped item.
   *
   * @tparam Navigator Static adapter providing daughter callbacks.
   * @param localpoint Ray origin in mother-local coordinates.
   * @param localdir Ray direction in mother-local coordinates.
   * @param[in,out] step Maximum approach on input; nearest accepted approach
   *                     on output.
   * @param last_exited_id Placed-volume id excluded at non-positive distance.
   */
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

  /**
   * @brief Reduce an initial Safety against an identity-mapped hierarchy.
   *
   * @tparam Navigator Static adapter providing primitive Safety callbacks.
   * @param localpoint Point in owner-local coordinates.
   * @param safety Initial upper bound and current best Safety.
   * @param limit Accuracy limit. A primitive callback is unnecessary when its
   *              conservative AABB Safety already exceeds this value.
   * @param min_valid_safety Ignore exact primitive values at or below this value.
   * @return Minimum accepted primitive Safety or the input @p safety.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSafety(Vector3D<Precision> localpoint, Precision safety,
                                                  Precision limit            = InfinityLength<Precision>(),
                                                  Precision min_valid_safety = -InfinityLength<Precision>()) const
  {
    return ComputeSafetyImpl<Navigator>(fNodes, fPrimId, fAABBs, true, localpoint, safety, limit, min_valid_safety);
  }

  /**
   * @brief Reduce Safety for mapped daughters using the selected hierarchy.
   *
   * Uses the optional Safety hierarchy when present. Otherwise it uses the
   * primary hierarchy and maps each primitive box to its item.
   *
   * @tparam Navigator Static adapter providing daughter Safety callbacks.
   * @param localpoint Point in mother-local coordinates.
   * @param safety Initial upper bound and current best Safety.
   * @param limit Accuracy limit for exact daughter calls.
   * @param min_valid_safety Ignore exact daughter values at or below this value.
   * @return Minimum accepted daughter Safety or the input @p safety.
   */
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

  /** Run `ComputeSplitSafety()` while collecting traversal-work diagnostics. */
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

    unsigned int stack[kTraversalStackSize], *ptr = &stack[1];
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

  /**
   * @brief Find the first non-excluded daughter containing a point.
   *
   * @tparam Navigator Static adapter providing daughter callbacks and ids.
   * @param exclude_item_id Placed-volume id to skip, or a negative value.
   * @param localpoint Point in mother-local coordinates.
   * @param[out] container_id Placed-volume id of the containing daughter.
   * @param[out] daughterlocalpoint Point transformed into that daughter.
   * @return `kInside` or `kSurface` for the first accepted daughter, otherwise
   *         `kOutside`.
   */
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

  /**
   * @brief Traverse primitive candidates using a squared-distance bound.
   *
   * The hook may reduce `safetySqr`. With @p return_top_estimate, the query may
   * return a conservative node bound without visiting its leaves.
   *
   * @tparam return_top_estimate Permit a conservative hierarchy estimate.
   * @tparam leaf_function Callable accepting `BVHPointQueryContext<Real_t>&`.
   * @param localpoint Point in owner-local coordinates.
   * @param primitive_hook Primitive callback.
   * @param limit_sq Initial squared-distance bound.
   * @return Reduced or conservatively estimated squared distance.
   */
  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision PointQuery(Vector3D<Precision> localpoint, leaf_function &&primitive_hook,
                                               Precision limit_sq = InfinityLength<Precision>()) const
  {
    return PointQueryImpl<return_top_estimate>(fNodes, fPrimId, localpoint, std::forward<leaf_function>(primitive_hook),
                                               limit_sq);
  }

  /**
   * @brief Run `PointQuery()` over the hierarchy selected for mapped-item Safety.
   * @details The callback receives original item ids when an adopted Safety
   * hierarchy is active, otherwise primary primitive-box ids.
   */
  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision SafetyPointQuery(Vector3D<Precision> localpoint, leaf_function &&primitive_hook,
                                                     Precision limit_sq = InfinityLength<Precision>()) const
  {
    const Node *nodes = fDaughterNodes ? fDaughterNodes : fNodes;
    const int *primId = fDaughterPrimId ? fDaughterPrimId : fPrimId;
    return PointQueryImpl<return_top_estimate>(nodes, primId, localpoint, std::forward<leaf_function>(primitive_hook),
                                               limit_sq);
  }

  /**
   * @brief Estimate isotropic ray work using surface-area probabilities.
   * @param[out] nodeVisits Estimated internal and leaf node visits.
   * @param[out] primitiveBoxTests Estimated primitive AABB tests.
   * @param[out] candidateCalls Estimated exact primitive callbacks.
   */
  VECCORE_ATT_HOST void EstimateTraversalWork(double &nodeVisits, double &primitiveBoxTests,
                                              double &candidateCalls) const
  {
    nodeVisits = primitiveBoxTests = candidateCalls = 0.;
    if (!fNodes || !fPrimId || !fAABBs) return;

    const double rootArea = static_cast<double>(fNodes[0].Bounds().SurfaceArea());
    if (!(rootArea > 0.)) return;

    unsigned int stack[kTraversalStackSize];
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

  /**
   * @brief Estimate point-Safety work for the selected Safety hierarchy.
   * @details Node visits use boundary-biased surface-area ratios; leaf and
   * candidate work use occupied-volume ratios. The builder uses this estimate
   * only to choose between split and original-AABB Safety hierarchies.
   * @param[out] nodeVisits Estimated node visits.
   * @param[out] primitiveBoxTests Estimated primitive AABB tests.
   * @param[out] candidateCalls Estimated exact item callbacks.
   */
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

    unsigned int stack[kTraversalStackSize];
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
  int fRootId{0};                        ///< Opaque owner id forwarded to query callbacks.
  int fNPrim{0};                         ///< Number of primitive boxes in the primary hierarchy.
  int fNDaughter{0};                     ///< Number of mapped items; zero means identity mapping.
  int fNNodes{0};                        ///< Live nodes in the primary hierarchy.
  int fNodeCapacity{0};                  ///< Host allocation capacity; compacted to `fNNodes` after build.
  Node *fNodes{nullptr};                 ///< Flat primary hierarchy.
  int *fPrimId{nullptr};                 ///< Leaf-slot to primitive-box id permutation.
  AABB<Real_t> *fAABBs{nullptr};         ///< Primary AABBs indexed by primitive-box id.
  int *fBoxToDaughter{nullptr};          ///< Optional primitive-box id to mapped-item id.
  int fDaughterNNodes{0};                ///< Live nodes in the optional original-item Safety hierarchy.
  int fDaughterNodeCapacity{0};          ///< Host capacity of the optional Safety node array.
  Node *fDaughterNodes{nullptr};         ///< Optional original-item Safety hierarchy.
  int *fDaughterPrimId{nullptr};         ///< Optional Safety leaf-slot to original-item permutation.
  AABB<Real_t> *fDaughterAABBs{nullptr}; ///< Optional original-item AABBs for Safety.

  /// Downward relative bias applied to squared AABB Safety in hierarchy precision.
  static constexpr Real_t kSafetyShrink = Real_t(1.) - Real_t(8.) * vecgeom::kEpsilonT<Real_t>;
  /// A depth-N binary DFS may hold N deferred siblings plus the next node.
  static constexpr int kTraversalStackSize = BVH_MAX_DEPTH + 1;

  /**
   * @brief Return a conservative squared distance to one node.
   * @details Bounds are already widened. Multiplying the squared result by
   * `kSafetyShrink` also covers accumulated `Real_t` subtraction, max, square,
   * and addition rounding without a square root in the hot traversal.
   */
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
    StackItem stack[kTraversalStackSize], *ptr = &stack[1];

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

  /**
   * @brief Shared identity/mapped Safety reduction.
   *
   * CPU queries with at most eight boxes scan them after one root test. CUDA
   * and larger CPU queries traverse near-first.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSafetyImpl(const Node *nodes, const int *primId, const AABB<Real_t> *aabbs,
                                                      bool identityMapping, Vector3D<Precision> const &localpoint,
                                                      Precision safety, Precision limit, Precision minValidSafety) const
  {
    const Vector3D<Real_t> point(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
    // For up to eight boxes, one root test plus a linear scan is cheaper on CPU.
    // CUDA keeps tree traversal; candidate predicates are identical.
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

    unsigned int stack[kTraversalStackSize], *ptr = &stack[1];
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
   * @brief Test a ray against one node AABB.
   *
   * CUDA uses @p octant to select slab endpoints. CPU loads both endpoints and
   * applies min/max. Both test the interval `[0,step]`.
   *
   * @param bounds Interleaved minimum/maximum endpoints of the node AABB.
   * @param point Ray origin in the hierarchy coordinate system.
   * @param invdir Component-wise reciprocal ray direction.
   * @param octant Direction-sign bits used by the CUDA endpoint loads; ignored on the host.
   * @param step Maximum accepted ray parameter.
   * @param[out] tmin Entry distance, clamped to >= 0; used by the caller for near/far child ordering.
   * @return Whether the ray crosses @p bounds within `[0,step]`.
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
   * @brief Narrow a bound to `Real_t` without shrinking its AABB.
   *
   * @tparam isMin Round down when true and up otherwise.
   * @tparam From Source scalar type.
   * @param v Bound to convert.
   * @return The converted bound, advanced by one representable value only when
   *         the ordinary conversion rounded inward.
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
   * @brief Lexicographically compare 3D keys starting with one axis.
   *
   * @tparam T Three-component key type.
   * @param left First key.
   * @param right Second key.
   * @param sortAxis Primary axis; the other two axes break ties cyclically.
   * @return Whether @p left precedes @p right. Identical keys remain equivalent.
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
   * @brief Compute prefix/suffix surface areas for one sorted primitive range.
   *
   * @details The returned `[k].first` covers `[begin,begin+k)`, while
   * `[k].second` covers `[begin+k,end)`. Ported from
   * `BVH.cpp::sweepSurfaceArea()`.
   *
   * @param boxes Primitive AABBs indexed by the values in the range.
   * @param begin First primitive-id slot.
   * @param end One-past-last primitive-id slot.
   * @return Prefix/suffix enclosing-box surface areas for all split positions.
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
   * @brief Find a cost-improving sweep-SAH partition over all three axes.
   *
   * Minimizes `c_trav + c_prim * sum(P(child) * N(child))` against the leaf
   * cost. A small extent term orders boxes with equal centroids.
   *
   * @param boxes Primitive AABBs indexed by the mutable range.
   * @param first First primitive-id slot.
   * @param last One-past-last primitive-id slot.
   * @param nodeArea Surface area of the range's enclosing AABB.
   * @param config Relative traversal/primitive costs and leaf cap.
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
   * @brief Partition at the median centroid along the longest node axis.
   *
   * Used when the leaf cap requires a split that SAH rejects.
   *
   * @param boxes Primitive AABBs indexed by the mutable range.
   * @param first First primitive-id slot.
   * @param last One-past-last primitive-id slot.
   * @param bounds Enclosing AABB used to select the longest axis.
   * @return First primitive-id slot in the right partition.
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

  /**
   * @brief Recursively build one node for the primitive range `[first,last)`.
   * @details Stores the range union, accepts a leaf at one primitive or maximum
   * depth, otherwise applies sweep SAH. A non-improving range remains a leaf up
   * to `BuildConfig::maxLeafSize`; larger ranges use the longest-axis median.
   * Child nodes are allocated as one contiguous pair before recursion.
   *
   * @param id Node-array slot to populate.
   * @param depth Current root-relative depth.
   * @param boxes Primitive AABBs indexed by values in `[first,last)`.
   * @param first First primitive-id slot owned by this node.
   * @param last One-past-last primitive-id slot owned by this node.
   * @param config Construction cost model and maximum leaf size.
   */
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
