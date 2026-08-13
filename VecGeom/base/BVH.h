/// \file BVH.h
/// \author Guilherme Amadio

#ifndef VECGEOM_BASE_BVH_H_
#define VECGEOM_BASE_BVH_H_

#include "VecGeom/base/AABB.h"
#include "VecGeom/base/PriorityQueue.h"
#include "VecGeom/base/Config.h"
#include "VecGeom/base/Cuda.h"
#include "VecGeom/navigation/NavStateIndex.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/PlacedVolume.h"
// #include "VecGeom/surfaces/Model.h"

#include <vector>

// Forward-declare CPUsurfData
namespace vgbrep {
template <typename Real_t>
struct CPUsurfData;
}

namespace vecgeom {
namespace cuda {
template <typename Real_t>
class BVH;
}
VECGEOM_DEVICE_DECLARE_CONV_TEMPLATE(class, BVH, typename);
inline namespace VECGEOM_IMPL_NAMESPACE {

class LogicalVolume;
class VPlacedVolume;

/**
 * @brief A struct of hit information that is passed into leaf_function intersection hooks.
 */
template <typename Real_t>
struct BVHIntersectContext {
  int primID;      ///< id of the current primitive in a leaf node
  int nLeafPrims;  ///< the number of leaf primitives in this node
  Real_t tnear;    ///< min distance to bounding box
  Real_t step_max; /// the current step max. Can be modified in hook to prune search;
};

template <typename Real_t>
struct BVHPointQueryContext {
  int primID;       ///< id of the current primitive in a leaf node
  int nLeafPrims;   ///< the number of leaf primitives in this node
  Real_t safetySqr; /// the current best known SafetySqr. Can be modified in hook to prune search;
};

/**
 * @brief Bounding Volume Hierarchy class to represent an axis-aligned bounding volume hierarchy.
 * @details BVH instances can be associated with logical volumes to accelerate queries to their child volumes.
 */
template <typename Real_t>
class BVH {
private:
  uint fRootId = 0; ///< Id of the root element this BVH was constructed for
  /// Number of BVH primitive boxes. This equals the daughter count for the
  /// unsplit case, and exceeds it when one daughter is represented by several
  /// conservative split boxes.
  int fRootNChild = 0;
  /// Number of original daughters when split boxes carry a box-to-daughter map.
  int fRootNDaughter = 0;
  int fDepth         = 0;        ///< Depth of the BVH
  int *fPrimId{nullptr};         ///< Primitive-box ids for each BVH node
  int *fBoxToDaughter{nullptr};  ///< Optional map from primitive-box id to daughter id
  int *fOffset{nullptr};         ///< Offset in @c fPrimId for first child of each BVH node
  int *fNChild{nullptr};         ///< Number of children for each BVH node
  AABB<Real_t> *fNodes{nullptr}; ///< AABBs of BVH nodes
  AABB<Real_t> *fAABBs{nullptr}; ///< AABBs of BVH primitive boxes
  /// Full daughter AABBs owned only by the optional original-daughter Safety hierarchy.
  AABB<Real_t> *fDaughterAABBs{nullptr};
  int fDaughterDepth{0};                 ///< Depth of the optional original-daughter Safety hierarchy
  int *fDaughterPrimId{nullptr};         ///< Primitive ids in the original-daughter Safety hierarchy
  int *fDaughterOffset{nullptr};         ///< Leaf offsets in the original-daughter Safety hierarchy
  int *fDaughterNChild{nullptr};         ///< Leaf child counts in the original-daughter Safety hierarchy
  AABB<Real_t> *fDaughterNodes{nullptr}; ///< Nodes of the original-daughter Safety hierarchy

  static constexpr Real_t kSafetyShrink = Real_t(1.) - Real_t(8.) * vecgeom::kEpsilonT<Real_t>;

  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Real_t ConservativeSafetySqr(const AABB<Real_t> &node,
                                                                                   const Vector3D<Real_t> &point)
  {
    return kSafetyShrink * node.SafetySqr(point);
  }

  /// Construct a mapped BVH with an explicit original-daughter count.
  BVH(int rootID, Vector3D<Precision> *ptrAABB, int nChild, int const *boxToDaughter, int nDaughter, int depth);

public:
  // Default constructor
  BVH()
      : fRootId(0), fRootNChild(0), fRootNDaughter(0), fDepth(0), fPrimId(nullptr), fBoxToDaughter(nullptr),
        fOffset(nullptr), fNChild(nullptr), fNodes(nullptr), fAABBs(nullptr), fDaughterAABBs(nullptr),
        fDaughterDepth(0), fDaughterPrimId(nullptr), fDaughterOffset(nullptr), fDaughterNChild(nullptr),
        fDaughterNodes(nullptr)
  {
  }

  uint GetRootId() const { return fRootId; }
  int GetRootNChild() const { return fRootNChild; };
  VECCORE_ATT_HOST_DEVICE int GetRootNDaughter() const { return fRootNDaughter; };
  /// Translate a primitive-box id to the original daughter id.
  VECCORE_ATT_HOST_DEVICE int GetDaughterId(int boxId) const { return fBoxToDaughter ? fBoxToDaughter[boxId] : boxId; }
  /**
   * Return the AABB array owned by the optional original-daughter Safety hierarchy.
   * @return Full daughter AABBs, or null when Safety uses the primary hierarchy.
   */
  VECCORE_ATT_HOST_DEVICE
  const AABB<Real_t> *GetDaughterAABBs() const { return fDaughterAABBs; };
  int GetDepth() const { return fDepth; };
  const int *GetPrimId() const { return fPrimId; };
  const int *GetBoxToDaughter() const { return fBoxToDaughter; };
  const int *GetOffset() const { return fOffset; };
  const int *GetNChild() const { return fNChild; };
  const AABB<Real_t> *GetAABBs() const { return fAABBs; };
  const AABB<Real_t> *GetNodes() const { return fNodes; };
  /**
   * Report whether Safety traverses the optional original-daughter hierarchy.
   * @return True when Safety uses original daughter AABBs instead of the primary hierarchy.
   */
  VECCORE_ATT_HOST_DEVICE bool UsesOriginalSafetyHierarchy() const { return fDaughterNodes != nullptr; }

  /** Maximum depth. */
  static constexpr int BVH_MAX_DEPTH = 32;
  /**
   * Constructor.
   * @param volume Pointer to logical volume for which the BVH will be created.
   * @param ptrAABB Container of AABBs for this volume
   * @param nChild Number of children of the volume
   * @param depth Depth of the BVH binary tree. Defaults to zero, in which case
   * the actual depth will be chosen dynamically based on the number of child volumes.
   * When a fixed depth is chosen, it cannot be larger than @p BVH_MAX_DEPTH.
   */
  BVH(LogicalVolume const &volume, Vector3D<Precision> *ptrAABB, int nChild, int depth = 0);

  /// Construct a mapped BVH without retaining original daughter AABBs.
  ///
  /// @param volume Logical volume owning the daughters.
  /// @param ptrAABB Primitive-box AABBs, stored as min/max pairs. The boxes
  ///                mapped to each daughter must conservatively cover it.
  /// @param nChild Number of primitive boxes.
  /// @param boxToDaughter Non-negative map from primitive-box id to original
  ///                      daughter id. Daughter ids must form a dense range
  ///                      starting at zero, with every daughter represented.
  /// @param depth Optional requested tree depth, or 0 for automatic depth.
  BVH(LogicalVolume const &volume, Vector3D<Precision> *ptrAABB, int nChild, int const *boxToDaughter, int depth = 0);

  /**
   * Constructor.
   * @param ptrAABB Container of AABBs for this volume
   * @param nChild Number of bounding boxes
   * @param depth Depth of the BVH binary tree. Defaults to zero, in which case
   * the actual depth will be chosen dynamically based on the number of child volumes.
   * When a fixed depth is chosen, it cannot be larger than @p BVH_MAX_DEPTH.
   */
  BVH(int rootID, Vector3D<Precision> *ptrAABB, int nChild, int depth = 0);

  /// Construct a mapped BVH without retaining original daughter AABBs.
  ///
  /// @param rootID Logical-volume id of the BVH root.
  /// @param ptrAABB Primitive-box AABBs, stored as min/max pairs. The boxes
  ///                mapped to each daughter must conservatively cover it.
  /// @param nChild Number of primitive boxes.
  /// @param boxToDaughter Non-negative map from primitive-box id to original
  ///                      daughter id. Daughter ids must form a dense range
  ///                      starting at zero, with every daughter represented.
  /// @param depth Optional requested tree depth, or 0 for automatic depth.
  BVH(int rootID, Vector3D<Precision> *ptrAABB, int nChild, int const *boxToDaughter, int depth = 0);

  /** Destructor. */
  ~BVH() { Clear(); }
  void Clear();

  /**
   * Transfer an identity-mapped BVH into this split BVH for Safety queries.
   *
   * The source must describe exactly this BVH's original daughters. Its AABB
   * and node arrays are transferred into this BVH; the source is left empty
   * and remains safe to destroy.
   *
   * @param source Original-daughter BVH whose arrays are transferred.
   */
  void AdoptOriginalSafetyHierarchy(BVH<Real_t> &source);

  /**
   * Initializer used by BVHcreator. Takes as input pre-constructed BVH buffers.
   * @param id  Id of the logical volume
   * @param nchild Number of primitive boxes
   * @param ndaughter Number of original daughters when split-box data exists
   * @param depth Depth of the BVH binary tree stored in the device buffers.
   * @param dPrimId Device buffer with primitive-box ids
   * @param dBoxToDaughter Optional primitive-box to daughter-id map
   * @param dAABBs Device buffer with primitive-box AABBs
   * @param dDaughterAABBs Optional original daughter AABBs
   * @param dOffset Device buffer with offsets in @c dPrimId for first child of each BVH node
   * @param dNChild Device buffer with number of children for each BVH node
   * @param dNodes AABBs of BVH nodes
   * @param daughterDepth Depth of the optional original-daughter Safety hierarchy
   * @param dDaughterPrimId Primitive ids in the original-daughter Safety hierarchy
   * @param dDaughterOffset Leaf offsets in the original-daughter Safety hierarchy
   * @param dDaughterNChild Leaf child counts in the original-daughter Safety hierarchy
   * @param dDaughterNodes Nodes of the original-daughter Safety hierarchy
   */
  VECCORE_ATT_HOST_DEVICE
  void Set(int id, int nchild, int ndaughter, int depth, int *dPrimId, int *dBoxToDaughter,
           vecgeom::AABB<Real_t> *dAABBs, vecgeom::AABB<Real_t> *dDaughterAABBs, int *dOffset, int *dNChild,
           vecgeom::AABB<Real_t> *dNodes, int daughterDepth = 0, int *dDaughterPrimId = nullptr,
           int *dDaughterOffset = nullptr, int *dDaughterNChild = nullptr,
           vecgeom::AABB<Real_t> *dDaughterNodes = nullptr)
  {
    fRootId        = id;
    fRootNChild    = nchild;
    fRootNDaughter = ndaughter;
    fDepth         = depth;
    SetPointers(dPrimId, dBoxToDaughter, dOffset, dNChild, dAABBs, dNodes, dDaughterAABBs);
    fDaughterDepth  = daughterDepth;
    fDaughterPrimId = dDaughterPrimId;
    fDaughterOffset = dDaughterOffset;
    fDaughterNChild = dDaughterNChild;
    fDaughterNodes  = dDaughterNodes;
  }

  VECCORE_ATT_HOST_DEVICE
  void Set(int id, int nchild, int depth, int *dPrimId, int *dBoxToDaughter, vecgeom::AABB<Real_t> *dAABBs,
           int *dOffset, int *dNChild, vecgeom::AABB<Real_t> *dNodes)
  {
    Set(id, nchild, 0, depth, dPrimId, dBoxToDaughter, dAABBs, nullptr, dOffset, dNChild, dNodes);
  }

  VECCORE_ATT_HOST_DEVICE
  void Set(int id, int nchild, int depth, int *dPrimId, vecgeom::AABB<Real_t> *dAABBs, int *dOffset, int *dNChild,
           vecgeom::AABB<Real_t> *dNodes)
  {
    Set(id, nchild, depth, dPrimId, nullptr, dAABBs, dOffset, dNChild, dNodes);
  }

  /**
   * Setter for all member arrays. Used to update the pointers after a copy from host to device.
   *
   * This lower-level setter updates the primary hierarchy and optional original
   * AABB array, and clears any optional original-daughter Safety hierarchy. Use
   * Set() when device setup also provides that hierarchy. Unsplit callers may
   * pass null optional pointers.
   *
   * @param dPrimId Device buffer with primitive-box ids
   * @param dBoxToDaughter Optional primitive-box to daughter-id map
   * @param dAABBs Device buffer with primitive-box AABBs
   * @param dOffset Device buffer with offsets in @c dPrimId for first child of each BVH node
   * @param dNChild Device buffer with number of children for each BVH node
   * @param dNodes AABBs of BVH nodes
   * @param dDaughterAABBs Optional original daughter AABBs
   */
  VECCORE_ATT_HOST_DEVICE
  void SetPointers(int *dPrimId, int *dBoxToDaughter, int *dOffset, int *dNChild, AABB<Real_t> *dAABBs,
                   AABB<Real_t> *dNodes, AABB<Real_t> *dDaughterAABBs = nullptr)
  {
    fPrimId         = dPrimId;
    fBoxToDaughter  = dBoxToDaughter;
    fOffset         = dOffset;
    fNChild         = dNChild;
    fAABBs          = dAABBs;
    fNodes          = dNodes;
    fDaughterAABBs  = dDaughterAABBs;
    fDaughterDepth  = 0;
    fDaughterPrimId = nullptr;
    fDaughterOffset = nullptr;
    fDaughterNChild = nullptr;
    fDaughterNodes  = nullptr;
  }

  VECCORE_ATT_HOST_DEVICE
  void SetPointers(int *dPrimId, int *dOffset, int *dNChild, AABB<Real_t> *dAABBs, AABB<Real_t> *dNodes)
  {
    SetPointers(dPrimId, nullptr, dOffset, dNChild, dAABBs, dNodes);
  }

#ifdef VECGEOM_ENABLE_CUDA
  /**
   * Constructor for GPU. Takes as input pre-constructed BVH buffers.
   * @param logicalVolume Reference to logical volume on the device
   * @param nChild Number of primitive boxes
   * @param nDaughter Number of original daughters when split-box data exists
   * @param depth Depth of the BVH binary tree stored in the device buffers.
   * @param dPrimId Device buffer with primitive-box ids
   * @param dBoxToDaughter Optional primitive-box to daughter-id map
   * @param dAABBs Device buffer with primitive-box AABBs
   * @param dDaughterAABBs Optional original daughter AABBs
   * @param dOffset Device buffer with offsets in @c dPrimId for first child of each BVH node
   * @param dNChild Device buffer with number of children for each BVH node
   * @param dNodes AABBs of BVH nodes
   * @param daughterDepth Depth of the optional original-daughter Safety hierarchy
   * @param dDaughterPrimId Primitive ids in the original-daughter Safety hierarchy
   * @param dDaughterOffset Leaf offsets in the original-daughter Safety hierarchy
   * @param dDaughterNChild Leaf child counts in the original-daughter Safety hierarchy
   * @param dDaughterNodes Nodes of the original-daughter Safety hierarchy
   */
  VECCORE_ATT_DEVICE
  BVH(LogicalVolume const *logicalVolume, int nChild, int nDaughter, int depth, int *dPrimId, int *dBoxToDaughter,
      AABB<Real_t> *dAABBs, AABB<Real_t> *dDaughterAABBs, int *dOffset, int *dNChild, AABB<Real_t> *dNodes,
      int daughterDepth, int *dDaughterPrimId, int *dDaughterOffset, int *dDaughterNChild,
      AABB<Real_t> *dDaughterNodes);

  /**
   * Constructor for GPU. Takes as input pre-constructed BVH buffers.
   * @param id  Id of the logical volume
   * @param nchild Number of primitive boxes
   * @param ndaughter Number of original daughters when split-box data exists
   * @param depth Depth of the BVH binary tree stored in the device buffers.
   * @param dPrimId Device buffer with primitive-box ids
   * @param dBoxToDaughter Optional primitive-box to daughter-id map
   * @param dAABBs Device buffer with primitive-box AABBs
   * @param dDaughterAABBs Optional original daughter AABBs
   * @param dOffset Device buffer with offsets in @c dPrimId for first child of each BVH node
   * @param dNChild Device buffer with number of children for each BVH node
   * @param dNodes AABBs of BVH nodes
   * @param daughterDepth Depth of the optional original-daughter Safety hierarchy
   * @param dDaughterPrimId Primitive ids in the original-daughter Safety hierarchy
   * @param dDaughterOffset Leaf offsets in the original-daughter Safety hierarchy
   * @param dDaughterNChild Leaf child counts in the original-daughter Safety hierarchy
   * @param dDaughterNodes Nodes of the original-daughter Safety hierarchy
   */
  VECCORE_ATT_HOST_DEVICE
  BVH(int id, int nchild, int ndaughter, int depth, int *dPrimId, int *dBoxToDaughter, vecgeom::AABB<Real_t> *dAABBs,
      vecgeom::AABB<Real_t> *dDaughterAABBs, int *dOffset, int *dNChild, vecgeom::AABB<Real_t> *dNodes,
      int daughterDepth = 0, int *dDaughterPrimId = nullptr, int *dDaughterOffset = nullptr,
      int *dDaughterNChild = nullptr, vecgeom::AABB<Real_t> *dDaughterNodes = nullptr)
      : fRootId(id), fRootNChild(nchild), fRootNDaughter(ndaughter), fDepth(depth), fPrimId(dPrimId),
        fBoxToDaughter(dBoxToDaughter), fOffset(dOffset), fNChild(dNChild), fNodes(dNodes), fAABBs(dAABBs),
        fDaughterAABBs(dDaughterAABBs), fDaughterDepth(daughterDepth), fDaughterPrimId(dDaughterPrimId),
        fDaughterOffset(dDaughterOffset), fDaughterNChild(dDaughterNChild), fDaughterNodes(dDaughterNodes)
  {
  }

  VECCORE_ATT_HOST_DEVICE
  BVH(int id, int nchild, int depth, int *dPrimId, int *dBoxToDaughter, vecgeom::AABB<Real_t> *dAABBs, int *dOffset,
      int *dNChild, vecgeom::AABB<Real_t> *dNodes)
      : BVH(id, nchild, 0, depth, dPrimId, dBoxToDaughter, dAABBs, nullptr, dOffset, dNChild, dNodes)
  {
  }

#endif

#ifdef VECGEOM_CUDA_INTERFACE
  /** Copy and construct an instance of this BVH on the device, at the device address @p addr. */
  DevicePtr<cuda::BVH<Real_t>> CopyToGpu(void *addr) const;
#endif

  // void CopyToGpu(BVH *dBVH) const;

  /** Print a summary of BVH contents */
  VECCORE_ATT_HOST_DEVICE
  void Print(bool verbose = false) const;

  uint GetAllocatedSize() const
  {
    uint nodes = (2 << fDepth) - 1;
    uint size{0};
    // fAABBs
    size += fRootNChild * sizeof(vecgeom::AABB<Real_t>);
    // fNodes
    size += nodes * sizeof(vecgeom::AABB<Real_t>);
    // fNChild
    size += nodes * sizeof(int);
    // fOffset
    size += nodes * sizeof(int);
    // fPrimId
    size += fRootNChild * sizeof(int);
    // fBoxToDaughter
    if (fBoxToDaughter) size += fRootNChild * sizeof(int);
    // fDaughterAABBs
    if (fDaughterAABBs) {
      size += fRootNDaughter * sizeof(vecgeom::AABB<Real_t>);
      if (fDaughterNodes) {
        auto const daughterNodes = (2 << fDaughterDepth) - 1;
        size += fRootNDaughter * sizeof(int);
        size += daughterNodes * (sizeof(vecgeom::AABB<Real_t>) + 2 * sizeof(int));
      }
    }
    return size;
  }

  /**
   * Check ray defined by <tt>localpoint + t * localdir</tt> for intersections with children
   * of the root element of the BVH, and within a maximum distance of @p step
   * along the ray, while ignoring the @p last_exited_id volume.
   * @param[in] localpoint Point in the local coordinates of the BVH root.
   * @param[in] localdir Direction in the local coordinates of the BVH root.
   * @param[in,out] step Maximum step distance for which intersections should be considered.
   * @param[in] last_exited_id Last exited element. This element is ignored when reporting intersections.
   * @param[out] hitcandidate_index Index of element for which closest intersection was found. -1 if no intersection
   * is found within the current step distance.
   */
  /*
   * BVH::ComputeDaughterIntersections() computes the intersection of a ray against all children of
   * the logical volume. A stack is kept of the node ids that need to be checked. It needs to be at
   * most as deep as the binary tree itself because we always first pop the current node, and then
   * add at most the two children. For example, for depth two, we pop the root node, then at most we
   * add both of its leaves onto the stack to be checked. We initialize ptr with &stack[1] such that
   * when we pop the first time as we enter the loop, the position we read from is the first position
   * of the stack, which contains the id 0 for the root node. When we pop the stack such that ptr
   * points before &stack[0], it means we've checked all we needed and the loop can be terminated.
   * In order to determine if a node of the tree is internal or not, we check if the node id of its
   * left child is past the end of the array (in which case we know we are at the maximum depth), or
   * if the sum of children in both leaves is the same as in the current node, as for leaf nodes, the
   * sum of children in the left+right child nodes will be less than for the current node.
   */
  template <typename Navigator, typename Real_i>
  VECCORE_ATT_HOST_DEVICE void CheckDaughterIntersections(const Vector3D<Real_i> &localpoint,
                                                          const Vector3D<Real_i> &localdir, Real_i &step,
                                                          long const last_exited_id, long &hitcandidate_index) const
  {
    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    /* Calculate and reuse inverse direction to save on divisions */
    Vector3D<Real_t> binvdir(static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[0]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[1]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[2]));
    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    Vector3D<Real_t> blocaldir(static_cast<Real_t>(localdir[0]), static_cast<Real_t>(localdir[1]),
                               static_cast<Real_t>(localdir[2]));
    Real_t bstep = static_cast<Real_t>(step);

    do {
      const unsigned int id = *--ptr; /* pop next node id to be checked from the stack */

      // If the current distance is shorter than the distance to the node we can safely ignore it
      Real_t min{vecgeom::InfinityLength<Real_t>()}, max{-vecgeom::InfinityLength<Real_t>()};
      fNodes[id].ComputeIntersectionInvDir(blocalpoint, binvdir, min, max);
      if (min > max || max < Real_t{0.} || min >= step) {
        continue;
      }

      if (fNChild[id] >= 0) {

        /* For leaf nodes, loop over children */
        for (int i = 0; i < fNChild[id]; ++i) {
          const int boxId = fPrimId[fOffset[id] + i];
          const int prim  = GetDaughterId(boxId);
          if (last_exited_id >= 0 && Navigator::SkipItem(fRootId, prim, last_exited_id)) continue;
          /* Check AABB first, then the element itself if needed */
          Real_t splitApproach{Real_t(0.)};
          if (fAABBs[boxId].IntersectInvDirApproach(blocalpoint, binvdir, bstep, splitApproach)) {
            Real_i dist;
            if (!fBoxToDaughter) {
              // Preserve the legacy unsplit and surface-BVH candidate semantics.
              auto const approach_i = static_cast<Real_i>(splitApproach);
              dist =
                  Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach_i * localdir, localdir, step);
              if (dist > Real_i(0.)) dist += approach_i;
            } else {
              // A later slab may approach through an earlier part of the daughter. Clamping a wrong-side residual
              // keeps that slab entry as an upper bound; the slab covering the first hit remains closer and cannot
              // be pruned.
              auto const approach_i = static_cast<Real_i>(splitApproach);
              dist = Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach_i * localdir, localdir,
                                                      vecgeom::Max(step - approach_i, Real_i(0.)));
              if (dist < Real_i(0.)) dist = Real_i(0.);
              dist += approach_i;
            }
            /* If distance to current child is smaller than current step, update step and hitcandidate */
            if (dist < step) {
              dist               = Max(dist, Real_i(0.));
              step               = dist;
              bstep              = static_cast<Real_t>(dist);
              hitcandidate_index = prim;
            }
          }
        }
      } else {
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;

        /* For internal nodes, check AABBs to know if we need to traverse left and right children */
        Real_t tminL = vecgeom::InfinityLength<Real_t>(), tmaxL = -vecgeom::InfinityLength<Real_t>(),
               tminR = vecgeom::InfinityLength<Real_t>(), tmaxR = -vecgeom::InfinityLength<Real_t>();

        fNodes[childL].ComputeIntersectionInvDir(blocalpoint, binvdir, tminL, tmaxL);
        fNodes[childR].ComputeIntersectionInvDir(blocalpoint, binvdir, tminR, tmaxR);

        const bool traverseL = tminL <= tmaxL && tmaxL >= static_cast<Real_t>(0.0) && tminL < bstep;
        const bool traverseR = tminR <= tmaxR && tmaxR >= static_cast<Real_t>(0.0) && tminR < bstep;

        /*
         * If both left and right nodes need to be checked, check closest one first.
         * This ensures step gets short as fast as possible so we can skip more nodes without checking.
         */
        if (tminR < tminL) {
          if (traverseL) *ptr++ = childL;
          if (traverseR) *ptr++ = childR;
        } else {
          if (traverseR) *ptr++ = childR;
          if (traverseL) *ptr++ = childL;
        }
      }
    } while (ptr > stack);
  }

  struct IgnoreArgs {
    template <typename... Args>
    VECCORE_ATT_HOST_DEVICE void operator()(Args &&...) const
    {
    }
  };

  /*
   * BVH::Intersect() intersects the BVH with a ray and calls a user-defined hook when intersecting
   * leaf nodes. Intersection tests is done no further than `step` or when the user hook returns true.
   * TODO: ability to provide external stack
   */
  template <bool check_leaf_bb = true, typename Real_i, typename leaf_function, typename inner_function = IgnoreArgs>
  VECCORE_ATT_HOST_DEVICE void Intersect(const Vector3D<Real_i> &localpoint, const Vector3D<Real_i> &localdir,
                                         Real_i step, leaf_function &&intersect_hook, inner_function &&inner = {}) const
  {
    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    /* Calculate and reuse inverse direction to save on divisions */
    Vector3D<Real_t> binvdir(static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[0]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[1]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[2]));
    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    Vector3D<Real_t> blocaldir(static_cast<Real_t>(localdir[0]), static_cast<Real_t>(localdir[1]),
                               static_cast<Real_t>(localdir[2]));
    Real_t bstep = static_cast<Real_t>(step);

    BVHIntersectContext<Real_t> hitcontext{-1, 0, -1., bstep};

    do {
      const unsigned int id = *--ptr; /* pop next node id to be checked from the stack */

      // If the current distance is shorter than the distance to the node we can safely ignore it
      Real_t tmin{vecgeom::InfinityLength<Real_t>()}, tmax{-vecgeom::InfinityLength<Real_t>()};
      fNodes[id].ComputeIntersectionInvDir(blocalpoint, binvdir, tmin, tmax);
      if (tmin > tmax || tmax < Real_t{0.} || tmin >= bstep) {
        continue;
      }

      if (fNChild[id] >= 0) {

        hitcontext.nLeafPrims = fNChild[id];

        /* For leaf nodes, loop over children */
        for (int i = 0; i < fNChild[id]; ++i) {
          const int prim = fPrimId[fOffset[id] + i];
          Real_t approach{Real_t(0.)};
          if ((check_leaf_bb && fAABBs[prim].IntersectInvDirApproach(blocalpoint, binvdir, bstep, approach)) ||
              !check_leaf_bb) {
            hitcontext.primID   = prim;
            hitcontext.step_max = bstep;
            hitcontext.tnear    = approach;
            // Here we hit the bounding box of a leaf child/primitive and call the user-provided intersection_hook for
            // further
            // treatment
            const auto stop_here = intersect_hook(hitcontext);
            if (stop_here) {
              break;
            }
            // update max step for possible pruning
            // should be set by user in BVHIntersectContext
            bstep = hitcontext.step_max;
          }
        }
      } else {
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;

        inner();

        /* For internal nodes, check AABBs to know if we need to traverse left and right children */
        Real_t tminL = vecgeom::InfinityLength<Real_t>(), tmaxL = -vecgeom::InfinityLength<Real_t>(),
               tminR = vecgeom::InfinityLength<Real_t>(), tmaxR = -vecgeom::InfinityLength<Real_t>();

        fNodes[childL].ComputeIntersectionInvDir(blocalpoint, binvdir, tminL, tmaxL);
        fNodes[childR].ComputeIntersectionInvDir(blocalpoint, binvdir, tminR, tmaxR);

        const bool traverseL = tminL <= tmaxL && tmaxL >= static_cast<Real_t>(0.0) && tminL < bstep;
        const bool traverseR = tminR <= tmaxR && tmaxR >= static_cast<Real_t>(0.0) && tminR < bstep;

        /*
         * If both left and right nodes need to be checked, check closest one first.
         * This ensures step gets short as fast as possible so we can skip more nodes without checking.
         */
        if (tminR < tminL) {
          if (traverseL) *ptr++ = childL;
          if (traverseR) *ptr++ = childR;
        } else {
          if (traverseR) *ptr++ = childR;
          if (traverseL) *ptr++ = childL;
        }
      }
    } while (ptr > stack);
  }

  /**
   * Compute Safety for an identity-mapped BVH.
   *
   * This is the original direct traversal used by ordinary daughter and
   * surface BVHs. Callers handling mapped split BVHs must select
   * ComputeSplitSafety() instead.
   *
   * @param[in] localpoint Point in the local coordinates of the root element.
   * @param[in] safety Maximum Safety. Elements farther than this are not checked.
   * @param[in] limit Do not call primitive Safety when its box is farther than this value.
   * @param[in] min_valid_safety Ignore primitive Safety values at or below this value. The default accepts every
   *   finite value returned by the primitive.
   * @return Minimum between accepted primitive Safety values and input @p safety.
   */
  template <typename Navigator>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Precision
  ComputeSafety(Vector3D<Precision> localpoint, Precision safety, Precision limit = InfinityLength<Precision>(),
                Precision min_valid_safety = -InfinityLength<Precision>()) const
  {
    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    do {
      const unsigned int id = *--ptr;

      // We can safely ignore nodes that are farther than the current safety
      if (fNodes[id].SafetySqr(localpoint) > safety * safety) continue;

      if (fNChild[id] >= 0) {
        // Leaf node: fNChild stores the number of primitive volumes/surfaces.
        for (int i = 0; i < fNChild[id]; ++i) {
          const int prim = fPrimId[fOffset[id] + i];
          if (fAABBs[prim].Safety(localpoint) < safety) {
            auto safety_leaf = fAABBs[prim].Safety(localpoint);
            // If the distance to the current node is larger than the safety we can ignore it
            if (safety_leaf >= safety) continue;
            // Don't check primitives if the safety is larger than the accuracy limit
            if (safety_leaf > limit) {
              safety = safety_leaf;
              continue;
            }
            const Precision dist = Navigator::CandidateSafetyToIn(fRootId, prim, localpoint);
            if (dist > min_valid_safety && dist < safety) safety = dist;
          }
        }
      } else {
        // Inner BVH node. Leaf nodes have fNChild[id] >= 0; inner nodes use heap indexing.
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;

        // Safety to a child AABB is a lower bound for every primitive below that child.
        // If it is already larger than the best safety, the whole subtree can be skipped.
        const Real_t safetyL = fNodes[childL].Safety(localpoint);
        const Real_t safetyR = fNodes[childR].Safety(localpoint);

        const bool traverseL = safetyL < safety;
        const bool traverseR = safetyR < safety;

        // The stack is LIFO: push the farther child first so the closer child
        // is visited next and can tighten safety before the sibling is popped.
        if (safetyR < safetyL) {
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
   * Compute Safety against mapped split-box candidates stored in this BVH.
   *
   * For split daughters, the minimum over the complete slab-box set is a
   * conservative bound because those boxes collectively cover the solid. A
   * split BVH may instead carry an original-daughter hierarchy when its build
   * cost model predicts that hierarchy to be faster for Safety.
   *
   * @param[in] localpoint Point in the local coordinates of the root element.
   * @param[in] safety Maximum Safety. Elements farther than this are not checked.
   * @param[in] limit Do not call primitive Safety when its box is farther than this value.
   * @param[in] min_valid_safety Ignore primitive Safety values at or below this value. The default accepts every
   *   finite value returned by the primitive.
   * @return Minimum between accepted primitive Safety values and input @p safety.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE Precision
  ComputeSplitSafety(Vector3D<Precision> localpoint, Precision safety, Precision limit = InfinityLength<Precision>(),
                     Precision min_valid_safety = -InfinityLength<Precision>()) const
  {
    const bool useDaughterHierarchy = fDaughterNodes != nullptr;
    auto const *nodes               = useDaughterHierarchy ? fDaughterNodes : fNodes;
    auto const *nChild              = useDaughterHierarchy ? fDaughterNChild : fNChild;
    auto const *offset              = useDaughterHierarchy ? fDaughterOffset : fOffset;
    auto const *primId              = useDaughterHierarchy ? fDaughterPrimId : fPrimId;
    auto const *aabbs               = useDaughterHierarchy ? fDaughterAABBs : fAABBs;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    do {
      const unsigned int id = *--ptr;

      // We can safely ignore nodes that are farther than the current safety
      if (nodes[id].SafetySqr(localpoint) > safety * safety) continue;

      if (nChild[id] >= 0) {
        // Leaf node: nChild stores the number of primitive volumes/surfaces.
        for (int i = 0; i < nChild[id]; ++i) {
          const int boxId       = primId[offset[id] + i];
          const int prim        = useDaughterHierarchy ? boxId : GetDaughterId(boxId);
          const auto safetyLeaf = aabbs[boxId].Safety(localpoint);
          if (safetyLeaf >= safety) continue;
          // Don't check primitives if the safety is larger than the accuracy limit
          if (safetyLeaf > limit) {
            safety = safetyLeaf;
            continue;
          }
          const Precision dist = Navigator::CandidateSafetyToIn(fRootId, prim, localpoint);
          if (dist > min_valid_safety && dist < safety) safety = dist;
        }
      } else {
        // Inner BVH node. Leaf nodes have fNChild[id] >= 0; inner nodes use heap indexing.
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;

        // Safety to a child AABB is a lower bound for every primitive below that child.
        // If it is already larger than the best safety, the whole subtree can be skipped.
        const Real_t safetyL = nodes[childL].Safety(localpoint);
        const Real_t safetyR = nodes[childR].Safety(localpoint);

        const bool traverseL = safetyL < safety;
        const bool traverseR = safetyR < safety;

        // The stack is LIFO: push the farther child first so the closer child
        // is visited next and can tighten safety before the sibling is popped.
        if (safetyR < safetyL) {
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
   * Run the production Safety reduction while collecting traversal work.
   *
   * This diagnostic follows the hierarchy selected for production Safety and is not used by navigation. It uses the
   * optional original-daughter hierarchy when present, otherwise the primary identity or split hierarchy.
   *
   * @param[in] localpoint Point in the local coordinates of the root element.
   * @param[in] safety Initial maximum Safety.
   * @param[in] limit Primitive accuracy limit.
   * @param[in] min_valid_safety Lowest accepted primitive Safety.
   * @param[out] visited_nodes Number of popped BVH nodes.
   * @param[out] visited_leaves Number of leaf nodes whose contents were tested.
   * @param[out] primitive_box_tests Number of primitive AABB Safety tests.
   * @param[out] relevant_boxes Primitive boxes below the current Safety.
   * @param[out] limit_shortcuts Relevant boxes resolved without a solid call because they exceed @p limit.
   * @param[out] candidate_calls Daughter solid Safety calls.
   * @param[out] cut_nodes Nodes pruned by their Safety lower bound.
   * @return The same Safety reduction as the production Safety traversal.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE Precision ComputeSafetyBenchmark(Vector3D<Precision> localpoint, Precision safety,
                                                           Precision limit, Precision min_valid_safety,
                                                           long &visited_nodes, long &visited_leaves,
                                                           long &primitive_box_tests, long &relevant_boxes,
                                                           long &limit_shortcuts, long &candidate_calls,
                                                           long &cut_nodes) const
  {
    const bool useDaughterHierarchy = fDaughterNodes != nullptr;
    auto const *nodes               = useDaughterHierarchy ? fDaughterNodes : fNodes;
    auto const *nChild              = useDaughterHierarchy ? fDaughterNChild : fNChild;
    auto const *offset              = useDaughterHierarchy ? fDaughterOffset : fOffset;
    auto const *primId              = useDaughterHierarchy ? fDaughterPrimId : fPrimId;
    auto const *aabbs               = useDaughterHierarchy ? fDaughterAABBs : fAABBs;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    do {
      const unsigned int id = *--ptr;
      ++visited_nodes;
      if (nodes[id].SafetySqr(localpoint) > safety * safety) {
        ++cut_nodes;
        continue;
      }

      if (nChild[id] >= 0) {
        ++visited_leaves;
        for (int i = 0; i < nChild[id]; ++i) {
          ++primitive_box_tests;
          const int boxId       = primId[offset[id] + i];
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
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;
        const Real_t safetyL      = nodes[childL].Safety(localpoint);
        const Real_t safetyR      = nodes[childR].Safety(localpoint);
        const bool traverseL      = safetyL < safety;
        const bool traverseR      = safetyR < safety;

        if (safetyR < safetyL) {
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
   * Compute safety against children of the root element associated with the BVH.
   * @param[in] localpoint Point in the local coordinates of the root element.
   * @param[in] safety Maximum safety. Elements further than this are not checked.
   * @returns Minimum between safety to the closest child of root element and input @p safety.
   */
  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision PointQuery(Vector3D<Precision> localpoint, leaf_function &&primitive_hook,
                                               Precision limit_sq = InfinityLength<Precision>()) const
  {
    struct StackItem {
      unsigned int prim; // id of bounding box
      Real_t safetySq;   // safety square of this bounding box
    };
    StackItem stack[BVH_MAX_DEPTH], *ptr = &stack[1];

    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));

    Real_t safetySqr = static_cast<Real_t>(limit_sq);
    // initialize stack for ROOT node
    stack[0].prim     = 0;
    stack[0].safetySq = ConservativeSafetySqr(fNodes[0], blocalpoint);

    if (return_top_estimate) {
      if (stack[0].safetySq > 0.) {
        // this is the test against the entire bounding box; useful for safetyToIn
        // if we are positive here, it means we are outside of this box and can just return
        return stack[0].safetySq;
      }
    }

    do {
      // pop from the stack
      const auto top        = *--ptr;
      const unsigned int id = top.prim;
      // We can safely ignore nodes that are farther than the current safety
      if (top.safetySq > safetySqr) continue;

      if (fNChild[id] >= 0) {
        // this is a leaf node
        for (int i = 0; i < fNChild[id]; ++i) {
          const int prim = fPrimId[fOffset[id] + i];
          BVHPointQueryContext<Real_t> ctx{prim, fNChild[id], safetySqr};
          primitive_hook(ctx);
          // update safety square
          safetySqr = Min(safetySqr, ctx.safetySqr);
        }
      } else {
        // this is an indermediate node
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;
        const Real_t safetySqrL   = ConservativeSafetySqr(fNodes[childL], blocalpoint);
        const Real_t safetySqrR   = ConservativeSafetySqr(fNodes[childR], blocalpoint);
        bool traverseL            = safetySqrL < safetySqr;
        bool traverseR            = safetySqrR < safetySqr;

        // If we are just interested in quick estimates ... we do not
        // need to traverse further if the safety to intermediate bounding box
        // is already positive (and above a certain threshold).
        // Could be very efficient BVH culling
        if (return_top_estimate) {
          constexpr float threshold = 0.1;
          if (traverseL && safetySqrL > threshold) {
            traverseL = false;
            safetySqr = Min(safetySqr, safetySqrL);
          }
          if (traverseR && safetySqrR > threshold) {
            traverseR = false;
            safetySqr = Min(safetySqr, safetySqrR);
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

  // a special version for safety queries using a priority queue
  template <bool return_top_estimate, typename leaf_function>
  VECCORE_ATT_HOST_DEVICE Precision PointQueryPQ(Vector3D<Precision> localpoint, leaf_function &&primitive_hook,
                                                 Precision limit_sq = InfinityLength<Precision>()) const
  {
    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));

    Real_t safetySqr = static_cast<Real_t>(limit_sq);

    const Real_t rootSafetySq = ConservativeSafetySqr(fNodes[0], blocalpoint);
    if (return_top_estimate) {
      if (rootSafetySq > 0.) return rootSafetySq;
    }
    PriorityQueue<int, Real_t> pq;
    pq.push(0, rootSafetySq);

    while (!pq.empty()) {
      // Skip stale entries that are now beyond current safety
      if (pq.peek_priority() > safetySqr) break; // min-heap: if top is too far, all others are too

      const unsigned int id = pq.pop();

      if (fNChild[id] >= 0) {
        // Leaf node
        for (int i = 0; i < fNChild[id]; ++i) {
          const int prim = fPrimId[fOffset[id] + i];
          BVHPointQueryContext<Real_t> ctx{prim, fNChild[id], safetySqr};
          primitive_hook(ctx);
          safetySqr = Min(safetySqr, ctx.safetySqr);
          pq.trim(safetySqr);
        }
      } else {
        // Internal node
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;

        const Real_t safetySqrL = ConservativeSafetySqr(fNodes[childL], blocalpoint);
        const Real_t safetySqrR = ConservativeSafetySqr(fNodes[childR], blocalpoint);

        // If we are just interested in quick estimates ... we do not
        // need to traverse further if the safety to intermediate bounding box
        // is already positive (and above a certain threshold).
        // Could be very efficient BVH culling
        bool traverseL = safetySqrL < safetySqr;
        bool traverseR = safetySqrR < safetySqr;
        if (return_top_estimate) {
          constexpr float threshold =
              0.1; // <--- could depend on the shape and the material (typical radiation length etc)
          if (safetySqrL > threshold) {
            traverseL = false;
            safetySqr = Min(safetySqr, safetySqrL);
          }
          if (safetySqrR > threshold) {
            traverseR = false;
            safetySqr = Min(safetySqr, safetySqrR);
          }
        }
        if (traverseL) pq.push(childL, safetySqrL);
        if (traverseR) pq.push(childR, safetySqrR);
      }
    }
    return kSafetyShrink * safetySqr;
  }

  /**
   * Find child element inside which the given point @p localpoint is located.
   * @param[in] exclude_item_id Element that should be ignored.
   * @param[in] localpoint Point in the local coordinates of the BVH root element.
   * @param[out] container_id Id of the element in which @p localpoint is contained
   * @param[out] path Navigation state of the container element
   * @returns Whether @p localpoint falls within a child element of this BVH.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE bool LevelLocate(int const exclude_item_id, Vector3D<Real_t> const &localpoint,
                                           int &container_id, vecgeom::NavigationState &path) const
  {
    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    do {
      const unsigned int id = *--ptr;

      if (fNChild[id] >= 0) {
        for (int i = 0; i < fNChild[id]; ++i) {
          const int boxId = fPrimId[fOffset[id] + i];
          const int prim  = GetDaughterId(boxId);
          if (fAABBs[boxId].Contains(localpoint)) {
            if (!Navigator::SkipItem(fRootId, prim, exclude_item_id) &&
                Navigator::CandidateContains(fRootId, prim, localpoint, path)) {
              container_id = Navigator::ItemId(fRootId, prim);
              return true;
            }
          }
        }
      } else {
        const unsigned int childL = 2 * id + 1;
        if (fNodes[childL].Contains(localpoint)) *ptr++ = childL;

        const unsigned int childR = 2 * id + 2;
        if (fNodes[childR].Contains(localpoint)) *ptr++ = childR;
      }
    } while (ptr > stack);

    return false;
  }

  /**
   * Find child element inside which the given point @p localpoint is located.
   * @param[in] exclude_item_id Element that should be ignored.
   * @param[in] localpoint Point in the local coordinates of the BVH root element.
   * @param[out] container_id Id of the element in which @p localpoint is contained
   * @param[out] daughterlocalpoint Point in the local coordinates of the container element
   * @returns Whether @p localpoint falls within a child element of this BVH.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE vecgeom::Inside_t LevelInside(long const exclude_item_id,
                                                        Vector3D<Precision> const &localpoint, long &container_id,
                                                        Vector3D<Precision> &daughterlocalpoint) const
  {
    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    do {
      const unsigned int id = *--ptr;

      if (fNChild[id] >= 0) {
        for (int i = 0; i < fNChild[id]; ++i) {
          const int boxId = fPrimId[fOffset[id] + i];
          const int prim  = GetDaughterId(boxId);
          if (fAABBs[boxId].Contains(localpoint)) {
            if (Navigator::SkipItem(fRootId, prim, exclude_item_id)) continue;
            auto inside = Navigator::CandidateInside(fRootId, prim, localpoint, daughterlocalpoint);
            if (inside != kOutside) {
              container_id = Navigator::ItemId(fRootId, prim);
              return inside;
            }
          }
        }
      } else {
        const unsigned int childL = 2 * id + 1;
        if (fNodes[childL].Contains(localpoint)) *ptr++ = childL;

        const unsigned int childR = 2 * id + 2;
        if (fNodes[childR].Contains(localpoint)) *ptr++ = childR;
      }
    } while (ptr > stack);

    return kOutside;
  }

  /**
   * Check ray defined by <tt>localpoint + t * localdir</tt> for intersections with bounding
   * boxes of children of the root element of the BVH, and within a maximum
   * distance of @p step along the ray. Returns the distance to the first crossed box.
   * @param[in] localpoint Point in the local coordinates of the root element.
   * @param[in] localdir Direction in the local coordinates of the root element.
   * @param[in,out] step Maximum step distance for which intersections should be considered.
   * @param[in] last_exited_id Last exited element. This element is ignored when reporting intersections.
   */
  /*
   * BVH::ApproachNextDaughter is very similar to CheckDaughterIntersections but computes the first
   * hit daughter bounding box instead of the next hit shape. This lighter computation is used to
   * first approach the next hit solid before computing the actual distance, in the attempt to
   * reduce the numerical rounding error due to propagation to boundary.
   */
  template <typename Navigator>
  VECCORE_ATT_HOST_DEVICE void ApproachNextDaughter(Vector3D<Precision> localpoint, Vector3D<Precision> localdir,
                                                    Precision &step, long const last_exited_id) const
  {
    unsigned int stack[BVH_MAX_DEPTH] = {0}, *ptr = &stack[1];

    /* Calculate and reuse inverse direction to save on divisions */
    Vector3D<Real_t> invlocaldir(static_cast<Real_t>(1.0 / NonZero(localdir[0])),
                                 static_cast<Real_t>(1.0 / NonZero(localdir[1])),
                                 static_cast<Real_t>(1.0 / NonZero(localdir[2])));

    do {
      unsigned int id = *--ptr; /* pop next node id to be checked from the stack */

      if (fNChild[id] >= 0) {
        /* For leaf nodes, loop over children */
        for (int i = 0; i < fNChild[id]; ++i) {
          int boxId = fPrimId[fOffset[id] + i];
          int prim  = GetDaughterId(boxId);
          /* Check vecgeom::AABB first, then the element itself if needed */
          if (fAABBs[boxId].IntersectInvDir(localpoint, invlocaldir, step)) {
            const auto dist = Navigator::CandidateApproachSolid(fRootId, prim, localpoint, localdir);
            /* If distance to current child is smaller than current step, update step and hitcandidate */
            if (dist < step && !(dist <= 0.0 && Navigator::SkipItem(fRootId, prim, last_exited_id))) step = dist;
          }
        }
      } else {
        unsigned int childL = 2 * id + 1;
        unsigned int childR = 2 * id + 2;

        /* For internal nodes, check AABBs to know if we need to traverse left and right children */
        Real_t tminL = vecgeom::InfinityLength<Real_t>(), tmaxL = -vecgeom::InfinityLength<Real_t>(),
               tminR = vecgeom::InfinityLength<Real_t>(), tmaxR = -vecgeom::InfinityLength<Real_t>();

        fNodes[childL].ComputeIntersectionInvDir(localpoint, invlocaldir, tminL, tmaxL);
        fNodes[childR].ComputeIntersectionInvDir(localpoint, invlocaldir, tminR, tmaxR);

        bool traverseL = tminL <= tmaxL && tmaxL >= 0.0 && tminL < step;
        bool traverseR = tminR <= tmaxR && tmaxR >= 0.0 && tminR < step;

        /*
         * If both left and right nodes need to be checked, check closest one first.
         * This ensures step gets short as fast as possible so we can skip more nodes without checking.
         */
        if (tminR < tminL) {
          if (traverseL) *ptr++ = childL;
          if (traverseR) *ptr++ = childR;
        } else {
          if (traverseR) *ptr++ = childR;
          if (traverseL) *ptr++ = childL;
        }
      }
    } while (ptr > stack);
  }

  /**
   * Check ray defined by <tt>localpoint + t * localdir</tt> for intersections with children
   * of the root element of the BVH, and within a maximum distance of @p step
   * along the ray, while ignoring the @p last_exited_id volume.
   * @param[in] localpoint Point in the local coordinates of the BVH root.
   * @param[in] localdir Direction in the local coordinates of the BVH root.
   * @param[in,out] step Maximum step distance for which intersections should be considered.
   * @param[in] last_exited_id Last exited element. This element is ignored when reporting intersections.
   * @param[out] hitcandidate_index Index of element for which closest intersection was found. -1 if no intersection
   * is found within the current step distance.
   * @param[out] total_visited_children Number of primitive AABBs tested.
   * @param[out] total_visited_leaves Number of leaf nodes visited.
   * @param[out] total_cut_nodes Number of stacked nodes rejected when popped.
   * @param[out] total_stacked_nodes Number of child nodes pushed onto the traversal stack.
   * @param[out] total_intersected_children Optional number of primitive AABBs intersected by the ray.
   * @param[out] total_candidate_calls Optional number of solid distance calls made after AABB filtering.
   */
  /*
   * This function is meant to be used for benchmarking of the BVH, and not for actual navigation. It gathers stats
   * on the traversal of the BVH tree
   */
  template <typename Navigator, typename Real_i>
  VECCORE_ATT_HOST_DEVICE void CheckDaughterIntersectionsBenchmark(
      const Vector3D<Real_i> &localpoint, const Vector3D<Real_i> &localdir, Real_i &step, long const last_exited_id,
      long &hitcandidate_index, long &total_visited_children, long &total_visited_leaves, long &total_cut_nodes,
      long &total_stacked_nodes, long *total_intersected_children = nullptr,
      long *total_candidate_calls = nullptr) const
  {
    total_visited_children = 0;
    total_visited_leaves   = 0;
    total_cut_nodes        = 0; // Number of nodes put on the stack but skipped when visited due to being too far
    total_stacked_nodes    = 0; // Number of nodes put on the stack to visit
    if (total_intersected_children) *total_intersected_children = 0;
    if (total_candidate_calls) *total_candidate_calls = 0;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;

    /* Calculate and reuse inverse direction to save on divisions */
    Vector3D<Real_t> binvdir(static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[0]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[1]),
                             static_cast<Real_t>(1.0) / vecgeom::NonZero(localdir[2]));
    Vector3D<Real_t> blocalpoint(static_cast<Real_t>(localpoint[0]), static_cast<Real_t>(localpoint[1]),
                                 static_cast<Real_t>(localpoint[2]));
    Vector3D<Real_t> blocaldir(static_cast<Real_t>(localdir[0]), static_cast<Real_t>(localdir[1]),
                               static_cast<Real_t>(localdir[2]));
    Real_t bstep = static_cast<Real_t>(step);

    do {
      const unsigned int id = *--ptr; /* pop next node id to be checked from the stack */

      // If the current distance is shorter than the distance to the node we can safely ignore it
      Real_t min{vecgeom::InfinityLength<Real_t>()}, max{-vecgeom::InfinityLength<Real_t>()};
      fNodes[id].ComputeIntersectionInvDir(blocalpoint, binvdir, min, max);
      if (min > max || max < Real_t{0.} || min >= step) {
        total_cut_nodes++;
        continue;
      }

      if (fNChild[id] >= 0) {
        total_visited_leaves++;
        /* For leaf nodes, loop over children */
        for (int i = 0; i < fNChild[id]; ++i) {
          const int boxId = fPrimId[fOffset[id] + i];
          const int prim  = GetDaughterId(boxId);
          ++total_visited_children;
          if (last_exited_id >= 0 && Navigator::SkipItem(fRootId, prim, last_exited_id)) continue;
          /* Check AABB first, then the element itself if needed */
          Real_t splitApproach{Real_t(0.)};
          if (fAABBs[boxId].IntersectInvDirApproach(blocalpoint, binvdir, bstep, splitApproach)) {
            if (total_intersected_children) ++*total_intersected_children;
            Real_i dist;
            if (!fBoxToDaughter) {
              if (total_candidate_calls) ++*total_candidate_calls;
              auto const approach_i = static_cast<Real_i>(splitApproach);
              dist =
                  Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach_i * localdir, localdir, step);
              if (dist > Real_i(0.)) dist += approach_i;
            } else {
              if (total_candidate_calls) ++*total_candidate_calls;
              auto const approach_i = static_cast<Real_i>(splitApproach);
              dist = Navigator::CandidateDistanceToIn(fRootId, prim, localpoint + approach_i * localdir, localdir,
                                                      vecgeom::Max(step - approach_i, Real_i(0.)));
              if (dist < Real_i(0.)) dist = Real_i(0.);
              dist += approach_i;
            }
            /* If distance to current child is smaller than current step, update step and hitcandidate */
            if (dist < step) {
              dist               = Max(dist, Real_i(0.));
              step               = dist;
              bstep              = static_cast<Real_t>(dist);
              hitcandidate_index = prim;
            }
          }
        }
      } else {
        const unsigned int childL = 2 * id + 1;
        const unsigned int childR = 2 * id + 2;

        /* For internal nodes, check AABBs to know if we need to traverse left and right children */
        Real_t tminL = vecgeom::InfinityLength<Real_t>(), tmaxL = -vecgeom::InfinityLength<Real_t>(),
               tminR = vecgeom::InfinityLength<Real_t>(), tmaxR = -vecgeom::InfinityLength<Real_t>();

        fNodes[childL].ComputeIntersectionInvDir(blocalpoint, binvdir, tminL, tmaxL);
        fNodes[childR].ComputeIntersectionInvDir(blocalpoint, binvdir, tminR, tmaxR);

        const bool traverseL = tminL <= tmaxL && tmaxL >= 0.0 && tminL < step;
        const bool traverseR = tminR <= tmaxR && tmaxR >= 0.0 && tminR < step;

        /*
         * If both left and right nodes need to be checked, check closest one first.
         * This ensures step gets short as fast as possible so we can skip more nodes without checking.
         */
        if (tminR < tminL) {
          if (traverseL) *ptr++ = childL;
          if (traverseR) *ptr++ = childR;
        } else {
          if (traverseR) *ptr++ = childR;
          if (traverseL) *ptr++ = childL;
        }

        if (traverseR) total_stacked_nodes++;
        if (traverseL) total_stacked_nodes++;
      }
    } while (ptr > stack);
  }

  /**
   * Estimate isotropic traversal work from the hierarchy's surface-area ratios.
   *
   * This benchmark/build diagnostic follows the active tree topology. Internal
   * node area estimates node visits, leaf area estimates primitive-box tests,
   * and primitive area estimates solid candidate calls. The values are
   * dimensionless expected counts conditional on intersecting the root AABB.
   *
   * @param[out] node_visits Estimated visited nodes.
   * @param[out] primitive_box_tests Estimated primitive AABB tests.
   * @param[out] candidate_calls Estimated candidate solid calls.
   */
  void EstimateTraversalWork(double &node_visits, double &primitive_box_tests, double &candidate_calls) const
  {
    node_visits         = 0.;
    primitive_box_tests = 0.;
    candidate_calls     = 0.;

    if (!fNodes || !fNChild || !fOffset || !fPrimId || !fAABBs) return;

    const double rootArea = static_cast<double>(fNodes[0].SurfaceArea());
    if (!(rootArea > 0.)) return;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;
    do {
      const unsigned int id        = *--ptr;
      const double nodeProbability = id == 0 ? 1. : static_cast<double>(fNodes[id].SurfaceArea()) / rootArea;
      node_visits += nodeProbability;
      if (fNChild[id] >= 0) {
        primitive_box_tests += nodeProbability * fNChild[id];
        for (int child = 0; child < fNChild[id]; ++child) {
          const int boxId = fPrimId[fOffset[id] + child];
          candidate_calls += static_cast<double>(fAABBs[boxId].SurfaceArea()) / rootArea;
        }
      } else {
        *ptr++ = 2 * id + 1;
        *ptr++ = 2 * id + 2;
      }
    } while (ptr > stack);
  }

  /**
   * Estimate point-query work from the hierarchy's occupied-volume ratios.
   *
   * Unlike EstimateTraversalWork(), which uses surface area as an isotropic
   * ray-intersection proxy, this estimate models the probability that a point
   * lies inside a node or primitive AABB. It is the zero-reach limit of an
   * AABB Safety query and deliberately avoids geometry or random sampling.
   *
   * @param[out] node_visits Estimated visited nodes.
   * @param[out] primitive_box_tests Estimated primitive AABB tests.
   * @param[out] candidate_calls Estimated daughter solid Safety calls.
   */
  void EstimatePointQueryWork(double &node_visits, double &primitive_box_tests, double &candidate_calls) const
  {
    node_visits         = 0.;
    primitive_box_tests = 0.;
    candidate_calls     = 0.;

    if (!fNodes || !fNChild || !fOffset || !fPrimId || !fAABBs) return;

    auto const volume = [](AABB<Real_t> const &box) {
      auto const extent = box.Size();
      return static_cast<double>(extent[0]) * static_cast<double>(extent[1]) * static_cast<double>(extent[2]);
    };
    const double rootVolume = volume(fNodes[0]);
    if (!(rootVolume > 0.)) return;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;
    do {
      const unsigned int id        = *--ptr;
      const double nodeProbability = id == 0 ? 1. : volume(fNodes[id]) / rootVolume;
      node_visits += nodeProbability;
      if (fNChild[id] >= 0) {
        primitive_box_tests += nodeProbability * fNChild[id];
        for (int child = 0; child < fNChild[id]; ++child) {
          const int boxId = fPrimId[fOffset[id] + child];
          candidate_calls += volume(fAABBs[boxId]) / rootVolume;
        }
      } else {
        *ptr++ = 2 * id + 1;
        *ptr++ = 2 * id + 2;
      }
    } while (ptr > stack);
  }

  /**
   * Estimate limited-Safety work for the hierarchy selected for production Safety.
   *
   * Surface-area ratios model node visits for boundary-biased transport points;
   * occupied-volume ratios model primitive-box tests and solid calls. If this
   * BVH carries an original-daughter Safety hierarchy, the estimate follows it
   * instead of the primary split hierarchy.
   *
   * @param[out] node_visits Estimated visited nodes.
   * @param[out] primitive_box_tests Estimated primitive AABB tests.
   * @param[out] candidate_calls Estimated daughter solid Safety calls.
   */
  void EstimateSafetyWork(double &node_visits, double &primitive_box_tests, double &candidate_calls) const
  {
    node_visits         = 0.;
    primitive_box_tests = 0.;
    candidate_calls     = 0.;

    const bool useDaughterHierarchy = fDaughterNodes != nullptr;
    auto const *nodes               = useDaughterHierarchy ? fDaughterNodes : fNodes;
    auto const *nChild              = useDaughterHierarchy ? fDaughterNChild : fNChild;
    auto const *offset              = useDaughterHierarchy ? fDaughterOffset : fOffset;
    auto const *primId              = useDaughterHierarchy ? fDaughterPrimId : fPrimId;
    auto const *aabbs               = useDaughterHierarchy ? fDaughterAABBs : fAABBs;
    if (!nodes || !nChild || !offset || !primId || !aabbs) return;

    auto const volume = [](AABB<Real_t> const &box) {
      auto const extent = box.Size();
      return static_cast<double>(extent[0]) * static_cast<double>(extent[1]) * static_cast<double>(extent[2]);
    };
    const double rootArea   = static_cast<double>(nodes[0].SurfaceArea());
    const double rootVolume = volume(nodes[0]);
    if (!(rootArea > 0.) || !(rootVolume > 0.)) return;

    unsigned int stack[BVH_MAX_DEPTH], *ptr = &stack[1];
    stack[0] = 0;
    do {
      const unsigned int id = *--ptr;
      node_visits += id == 0 ? 1. : static_cast<double>(nodes[id].SurfaceArea()) / rootArea;
      if (nChild[id] >= 0) {
        const double nodeOccupancy = id == 0 ? 1. : volume(nodes[id]) / rootVolume;
        primitive_box_tests += nodeOccupancy * nChild[id];
        for (int child = 0; child < nChild[id]; ++child) {
          const int boxId = primId[offset[id] + child];
          candidate_calls += volume(aabbs[boxId]) / rootVolume;
        }
      } else {
        *ptr++ = 2 * id + 1;
        *ptr++ = 2 * id + 2;
      }
    } while (ptr > stack);
  }

private:
  enum class ConstructionAlgorithm : unsigned int;
  /**
   * Compute internal nodes of the BVH recursively.
   * @param[in] id Node id of node to be computed.
   * @param[in] first Iterator pointing to the position of this node's first volume in @c fPrimId.
   * @param[in] last Iterator pointing to the position of this node's last volume in @c fPrimId.
   * @param[in] nodes Number of nodes for this BVH.
   * @param[in] constructionAlgorithm Index of the splitting function to use.
   *
   * @remark This function computes the bounding box of a node, then chooses a split plane and reorders
   * the elements of @c fPrimId within the first,last range such that volumes for its left child all come
   * before volumes for its right child, then launches itself to compute bounding boxes of each child.
   * Recursion stops when all children lie on one side of the splitting plane, or when the current node
   * contains only a single child volume.
   */
  void ComputeNodes(unsigned int id, int *first, int *last, unsigned int nodes, ConstructionAlgorithm);
};

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif
