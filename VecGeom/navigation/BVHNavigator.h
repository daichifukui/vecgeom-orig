// SPDX-FileCopyrightText: 2020 CERN
// SPDX-License-Identifier: Apache-2.0

/**
 * @file BVHNavigator.h
 * @brief Navigation methods for geometry.
 */

#ifndef BVH_NAVIGATOR_H
#define BVH_NAVIGATOR_H

#include "VecGeom/base/Global.h"
#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/base/Math.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"

#ifdef VECGEOM_ENABLE_CUDA
#include "VecGeom/backend/cuda/Interface.h"
#endif

namespace vecgeom {

class BVHNavigator {

// to avoid changing the user code via templates, the precision is chosen at compile-time in the BVHManager and
// BVHNavigator
#ifdef VECGEOM_BVH_SINGLE
  using Real_t = float;
#else
  using Real_t = double;
#endif

public:
  static constexpr Precision kBoundaryPush = 10 * vecgeom::kTolerance;

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @returns The PlacedVolume defined by @p aLVIndex and @p index
   */
  VECCORE_ATT_HOST_DEVICE
  static VECGEOM_FORCE_INLINE Daughter GetPlacedVolume(int aLVIndex, int index)
  {
#ifdef VECCORE_CUDA_DEVICE_COMPILATION
    VECGEOM_VALIDATE(vecgeom::globaldevicegeomdata::gDeviceLogicalVolumes != nullptr,
                     << "Logical volumes not copied to device");
    return vecgeom::globaldevicegeomdata::gDeviceLogicalVolumes[aLVIndex].GetDaughters()[index];
#else
#ifndef VECCORE_CUDA
    return vecgeom::GeoManager::Instance().GetLogicalVolume(aLVIndex)->GetDaughters()[index];
#else
    // this is the case when we compile with nvcc for host side
    VECGEOM_VALIDATE(false, << "reached unimplement code");
    (void)index; // avoid unused parameter warning.
    (void)aLVIndex;
    return nullptr;
#endif
#endif
  }

  /*
   * @param[in] global_index Global index of a PlacedVolume
   * @returns The PlacedVolume with global index @p global_index
   */
  VECCORE_ATT_HOST_DEVICE
  static VECGEOM_FORCE_INLINE vecgeom::VPlacedVolume *GetPlacedVolume(int global_index)
  {
#ifdef VECCORE_CUDA_DEVICE_COMPILATION
    VECGEOM_VALIDATE(vecgeom::globaldevicegeomdata::gCompactPlacedVolBuffer != nullptr,
                     << "Placed volumes not copied to device");
    return &vecgeom::globaldevicegeomdata::gCompactPlacedVolBuffer[global_index];
#else
#ifndef VECCORE_CUDA
    return vecgeom::GeoManager::Instance().GetPlacedVolume(global_index);
#else
    // this is the case when we compile with nvcc for host side
    VECGEOM_VALIDATE(false, << "reached unimplement code");
    (void)global_index; // avoid unused parameter warning.
    return nullptr;
#endif
#endif
  }

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @aLVIndex
   * @returns The safety to in to the PlacedVolume defined by @p aLVIndex and @p index for the point @p localpoint
   */
  VECCORE_ATT_HOST_DEVICE
  static Precision CandidateSafetyToIn(int aLVIndex, int index, Vector3D<Precision> localpoint)
  {
    return GetPlacedVolume(aLVIndex, index)->SafetyToIn(localpoint);
  };

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @aLVIndex
   * @param[in] localdir Direction in the local coordinates of the LV specified by @aLVIndex
   * @param[in] step Maximum step length
   * @returns The distance to in to the PlacedVolume defined by @p aLVIndex and @p index for the point @p localpoint
   * and direction @p localdir
   */
  VECCORE_ATT_HOST_DEVICE
  static Precision CandidateDistanceToIn(int aLVIndex, int index, Vector3D<Precision> localpoint,
                                         Vector3D<Precision> localdir, Precision step)
  {
    Daughter vol = GetPlacedVolume(aLVIndex, index);
    return vol->DistanceToIn(localpoint, localdir, step);
  };

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @aLVIndex
   * @param[out] daughterlocalpoint Point in the local coordinates of the PlacedVolume defined by
   * @p aLVIndex and @p index
   * @returns Whether @localpoint falls within the PlacedVolume defined by @p aLVIndex and @p index
   */
  VECCORE_ATT_HOST_DEVICE
  static vecgeom::Inside_t CandidateInside(int aLVIndex, int index, Vector3D<Precision> const &localpoint,
                                           Vector3D<Precision> &daughterlocalpoint)
  {
    auto daughter      = GetPlacedVolume(aLVIndex, index);
    daughterlocalpoint = daughter->GetTransformation()->Transform<Precision>(localpoint);
    return daughter->GetUnplacedVolume()->Inside(daughterlocalpoint);
  };

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @aLVIndex
   * @param[out] daughterlocalpoint Point in the local coordinates of the PlacedVolume defined by
   * @p aLVIndex and @p index
   * @returns Whether @localpoint falls within the PlacedVolume defined by @p aLVIndex and @p index
   */
  VECCORE_ATT_HOST_DEVICE
  static bool CandidateContains(int aLVIndex, int index, Vector3D<Precision> const &localpoint,
                                Vector3D<Precision> &daughterlocalpoint)
  {
    auto inside = CandidateInside(aLVIndex, index, localpoint, daughterlocalpoint);
    return inside != EnumInside::kOutside;
  };

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @aLVIndex
   * @param[in] localdir Direction in the local coordinates of the LV specified by @aLVIndex
   * @returns The distance to in to the Bounding Box of the PlacedVolume defined by @p aLVIndex
   * and @p index for the point @p localpoint and direction @p localdir
   */
  VECCORE_ATT_HOST_DEVICE
  static Precision CandidateApproachSolid(int aLVIndex, int index, Vector3D<Precision> localpoint,
                                          Vector3D<Precision> localdir)
  {
    auto vol                            = GetPlacedVolume(aLVIndex, index);
    vecgeom::Transformation3D const *tr = vol->GetTransformation();
    Vector3D<Precision> pv_localpoint   = tr->Transform(localpoint);
    Vector3D<Precision> pv_localdir     = tr->TransformDirection(localdir);
    Vector3D<Precision> pv_invlocaldir(1.0 / vecgeom::NonZero(pv_localdir[0]), 1.0 / vecgeom::NonZero(pv_localdir[1]),
                                       1.0 / vecgeom::NonZero(pv_localdir[2]));
    return vol->GetUnplacedVolume()->ApproachSolid(pv_localpoint, pv_invlocaldir);
  };

  /*
   * Used by the BVH to determine if it needs to skip checking a placed volume. The global index of the volume
   * defined by @p aLVIndex and @p index can only be accessed from the navigator
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @param[in] global_id Global id of a PLacedVolume
   * @returns Whether the global id of the PlacedVolume defined by @p aLVIndex and @p index is the same as @p global_id
   */
  VECCORE_ATT_HOST_DEVICE
  static VECGEOM_FORCE_INLINE bool SkipItem(int aLVIndex, int index, long const global_id)
  {
    return (global_id == GetPlacedVolume(aLVIndex, index)->id());
  }

  VECCORE_ATT_HOST_DEVICE
  static long TestBVHCheckDaughterIntersections(const vecgeom::BVH<Real_t> &bvh, Vector3D<Precision> &localpoint,
                                                Vector3D<Precision> &localdir, Precision &bvhstep)
  {
    long hitcandidate_index = -1;
    long last_exited_id     = -1;
    bvh.CheckDaughterIntersections<BVHNavigator, Precision>(localpoint, localdir, bvhstep, last_exited_id,
                                                            hitcandidate_index);
    return hitcandidate_index;
  }

  /// IndexedBVH counterpart of BVHCheckDaughterIntersections, taking the tree explicitly instead of
  /// looking it up in BVHManager by @p lvid. BVHCheckDaughterIntersections() is the thin BVHManager-backed
  /// wrapper used during real navigation; this is the actual check, public so it can also be driven
  /// directly with a hand-built IndexedBVH (e.g. BVHSubdivisionNavigationReproducer.cpp).
  // Templated on the tree's own storage precision (BVHReal_t), distinct from BVHNavigator's
  // configured Real_t: production calls pass the configured navigation IndexedBVH<Real_t>, but the
  // regression test drives this directly with an IndexedBVH<float> regardless of that configuration.
  template <typename BVHReal_t>
  VECCORE_ATT_HOST_DEVICE static void IndexedBVHCheckDaughterIntersections(
      vecgeom::IndexedBVH<BVHReal_t> const &bvh, int lvid, Vector3D<Precision> const &localpoint,
      Vector3D<Precision> const &localdir, Precision &step, long const last_exited_id, long &hitcandidate_index)
  {
    // check_leaf_bb=true: each box is tested and its approach distance handed over as ctx.tnear,
    // as BVH::CheckDaughterIntersections does before calling DistanceToIn.
    const bool mapped = bvh.HasDaughterMap();
    bvh.template Intersect<true>(localpoint, localdir, step, [&](BVHIntersectContext<BVHReal_t> &ctx) {
      const int prim = bvh.GetDaughterId(ctx.primID);
      if (last_exited_id >= 0 && SkipItem(lvid, prim, last_exited_id)) return false;
      const Precision approach = static_cast<Precision>(ctx.tnear);
      const Precision step_max = static_cast<Precision>(ctx.step_max);
      Precision dist;
      if (!mapped) {
        // Unsplit box: a negative result means the shifted point missed on the wrong side; leave it
        // negative so it never wins against a real candidate.
        dist = CandidateDistanceToIn(lvid, prim, localpoint + approach * localdir, localdir, step_max);
        if (dist > Precision(0.)) dist += approach;
      } else {
        // Split/overlapping box mapping to the same daughter: a later box may approach through an
        // earlier part of the daughter, so a wrong-side negative here does not mean "no hit" -- it means
        // the shifted point is already inside. Clamp to zero and restore the approach distance so this
        // slab still yields a valid upper bound and cannot spuriously prune a farther, correct slab.
        dist = CandidateDistanceToIn(lvid, prim, localpoint + approach * localdir, localdir,
                                     vecCore::math::Max(step_max - approach, Precision(0.)));
        if (dist < Precision(0.)) dist = Precision(0.);
        dist += approach;
      }
      if (dist < step_max) {
        dist               = vecCore::math::Max(dist, Precision(0.));
        ctx.step_max       = static_cast<BVHReal_t>(dist); // prune the remaining search
        step               = dist;
        hitcandidate_index = prim;
      }
      return false; // never stop early: we want the global minimum
    });
  }

  /*
   * @param[in] aLVIndex Global index of a LogicalVolume
   * @param[in] index Index within the list of daughters of the specified LogicalVolume
   * @returns The global id of the PlacedVolume defined by @p aLVIndex and @p index
   */
  VECCORE_ATT_HOST_DEVICE
  static uint ItemId(int aLVIndex, int index) { return GetPlacedVolume(aLVIndex, index)->id(); }

  /**
   * @brief Locate the deepest daughter volume that contains a point, starting from a given placed volume.
   *
   * ## Coordinate frames
   * - **Input point** @p point is in the **parent frame of @p vol** (i.e. the same frame expected by
   *   `VPlacedVolume::Inside` for @p vol).
   * - The NavigationState @p path should point to the **parent frame of @p vol**.
   * @param[in]  vol
   *   The starting placed volume (the mother at which the descent begins). Must be non-null if @p top is true.
   * @param[in]  point
   *   Query point **in the parent frame of @p vol**.
   * @param[in,out] path
   *   Navigation state to be filled. Must start at the  **parent frame of @p vol**.
   * @param[in]  top
   *   If true, the function first validates that the point is inside @p vol. If false, a nullptr is returned
   * @param[in]  exclude
   *   Optional placed volume to exclude once during the descent (useful to avoid immediately
   *   re-entering a volume you just exited). The exclusion is applied only to the first BVH
   *   query and then cleared.
   * @return
   *   The deepest placed volume that contains the point, or `nullptr` if @p top is true and
   *   `vol->Inside(point)` reports outside. When the descent stops at @p vol (i.e. no daughter
   *   contains the point), returns @p vol.
   */
  VECCORE_ATT_HOST_DEVICE
  static Daughter LocatePointIn(vecgeom::VPlacedVolume const *vol, Vector3D<Precision> const &point,
                                vecgeom::NavigationState &path, bool top,
                                vecgeom::VPlacedVolume const *exclude = nullptr)
  {

    // optional check whether the point is inside the provided placed volume vol
    if (top) {
      // Must check the provided volume
      VECGEOM_ASSERT(vol != nullptr);
      auto inside = vol->Inside(point);
      if (inside == kOutside) return nullptr;
      // Set the boundary state to the path
      if (inside == kSurface) path.SetBoundaryState(true);
    }

    path.Push(vol);

    // transform the point into the reference frame of the `vol`
    Vector3D<Precision> currentpoint(vol->GetTransformation()->Transform<Precision>(point));
    Vector3D<Precision> daughterlocalpoint;
    long exclude_id = -1;
    long vol_id     = -1;

    for (auto v = vol; v->GetDaughters().size() > 0;) {

      exclude_id = -1;
      if (exclude != nullptr) {
        exclude_id = exclude->id();
      }
      vol_id = -1;

      auto inside = BVHLevelInside(v->GetLogicalVolume()->id(), exclude_id, currentpoint, vol_id, daughterlocalpoint);
      if (inside == kOutside) break;
      if (inside == kSurface) path.SetBoundaryState(true);

      currentpoint = daughterlocalpoint;
      // Update the current volume v
      v = GetPlacedVolume(vol_id);
      path.Push(v);

      // Only exclude the placed volume once since we could enter it again via a
      // different volume history.
      exclude = nullptr;
    }

    return path.Top();
  }

  /**
   * @brief Find new final NavigationState after a NavigationState has just been left (i.e., after exiting its corresponding top volume)
   * The function will climb up the NavigationStates until the point is inside, and then descend again to find the
   * deepest volume containing the point. The just exited volume will be skipped
   * @param[in]  localpoint   Point in the **local frame of the navigation state (path.Top())**
   * @param[in,out] path      Navigation state of the volume that was just left; updated to the new deepest containing path.
   * @return The deepest placed volume that contains the point (after re-location), or nullptr if no mother exists.
   */
  VECCORE_ATT_HOST_DEVICE
  static Daughter RelocatePoint(Vector3D<Precision> const &localpoint, vecgeom::NavigationState &path)
  {
    vecgeom::VPlacedVolume const *currentmother = path.Top();
    Daughter skip                               = nullptr;
    Vector3D<Precision> transformed             = localpoint;
    // continue to climb up the Navigation tree until a volume is found which contains the volume
    do {
      skip = currentmother;
      path.Pop();
      transformed   = currentmother->GetTransformation()->InverseTransform(transformed);
      currentmother = path.Top();
    } while (currentmother && (currentmother->IsAssembly() || !currentmother->UnplacedContains(transformed)));

    // first volume up the hierarchy is found that contains the point. Now descend to find the deepest state that
    // contains the point
    if (currentmother) {
      return LocatePointInNavState(transformed, path, false, skip);
    }
    return currentmother;
  }

  /**
   * @brief Update NavState path to the deepest state that contains given point starting from the given path.
   * @param[in]  localpoint
   *   localpoint **in the reference frame of @p path.**.
   * @param[in,out] path
   *   Starting NavigationState; output of the final NavigationState
   * @param[in]  top
   *   If true, the function first validates that the point is inside @p path. If false, a nullptr is returned
   * @param[in]  exclude
   *   Optional placed volume to exclude once during the descent
   * @return
   *   The final top-volume of the NavState after finding the deepest NavState that contains the point
   */
  VECCORE_ATT_HOST_DEVICE
  static Daughter LocatePointInNavState(Vector3D<Precision> const &localpoint, vecgeom::NavigationState &path, bool top,
                                        vecgeom::VPlacedVolume const *exclude = nullptr)
  {

    VECGEOM_ASSERT(path.Top() != nullptr);

    auto currentLogical = path.Top()->GetLogicalVolume();
    VECGEOM_ASSERT(currentLogical != nullptr);

    // optional check if point is inside current NavState's top volume
    if (top) {
      auto inside = currentLogical->GetUnplacedVolume()->Inside(localpoint);
      if (inside == kOutside) return nullptr;
      // Set the boundary state to the path
      if (inside == kSurface) path.SetBoundaryState(true);
    }

    Vector3D<Precision> currentpoint(localpoint);
    Vector3D<Precision> daughterlocalpoint;
    // exclude->id() returns unsigned int, but LevelInside takes a long as an input
    long exclude_id = exclude ? static_cast<long>(exclude->id()) : -1;
    long pvol_id    = -1;

    while (currentLogical->GetDaughters().size() > 0) {
      auto inside = BVHLevelInside(currentLogical->id(), exclude_id, currentpoint, pvol_id, daughterlocalpoint);

      if (inside == kOutside) break; // no containing daughter here
      if (inside == kSurface) path.SetBoundaryState(true);

      auto *placed = GetPlacedVolume(pvol_id);
      path.Push(placed);

      // Prepare for next level: switch to daughter's logical volume + daughter-local point
      currentpoint   = daughterlocalpoint;
      currentLogical = placed->GetLogicalVolume();

      // Only exclude the placed volume once since we could enter it again via a
      // different volume history.
      exclude_id = -1;
      exclude    = nullptr;
    }

    return path.Top();
  }

private:
  // BVH access layer: the only places the navigator touches a BVH. Each has the legacy
  // implementation (BVH<Real_t>'s Navigator-templated traversals) and, under
  // VECGEOM_NAVIGATION_INDEXED_BVH, an equivalent built from the geometry-agnostic IndexedBVH
  // primitives plus a closure holding the VecGeom semantics. The closure resolves the primitive-box
  // id to a daughter id, which differs from the box id only when AABB subdivision is active.
  // IndexedBVHCheckDaughterIntersections() itself is public (see above): it takes the IndexedBVH
  // explicitly, so this dispatcher is just the BVHManager lookup for the real navigation path.

  /// Nearest daughter entered within @p step, ignoring @p last_exited_id. Mirrors
  /// BVH::CheckDaughterIntersections.
  VECCORE_ATT_HOST_DEVICE
  static void BVHCheckDaughterIntersections(int lvid, Vector3D<Precision> const &localpoint,
                                            Vector3D<Precision> const &localdir, Precision &step,
                                            long const last_exited_id, long &hitcandidate_index)
  {
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
    IndexedBVHCheckDaughterIntersections(*BVHManager::GetIndexedBVH(lvid), lvid, localpoint, localdir, step,
                                         last_exited_id, hitcandidate_index);
#else
    BVHManager::GetBVH(lvid)->CheckDaughterIntersections<BVHNavigator, Precision>(localpoint, localdir, step,
                                                                                  last_exited_id, hitcandidate_index);
#endif
  }

  /// Distance to the next daughter bounding box, cheaper than a full DistanceToIn. Mirrors
  /// BVH::ApproachNextDaughter.
  VECCORE_ATT_HOST_DEVICE
  static void BVHApproachNextDaughter(int lvid, Vector3D<Precision> localpoint, Vector3D<Precision> localdir,
                                      Precision &step, long const last_exited_id)
  {
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
    auto const *bvh = BVHManager::GetIndexedBVH(lvid);
    bvh->Intersect<true>(localpoint, localdir, step, [&](BVHIntersectContext<Real_t> &ctx) {
      const int prim  = bvh->GetDaughterId(ctx.primID);
      const auto dist = CandidateApproachSolid(lvid, prim, localpoint, localdir);
      if (dist < static_cast<Precision>(ctx.step_max) && !(dist <= 0.0 && SkipItem(lvid, prim, last_exited_id))) {
        ctx.step_max = static_cast<Real_t>(dist);
        step         = dist;
      }
      return false;
    });
#else
    BVHManager::GetBVH(lvid)->ApproachNextDaughter<BVHNavigator>(localpoint, localdir, step, last_exited_id);
#endif
  }

  /// Isotropic safety to the closest daughter, i.e. min(@p safety, ...). Mirrors BVH::ComputeSafety.
  VECCORE_ATT_HOST_DEVICE
  static Precision BVHComputeSafety(int lvid, Vector3D<Precision> localpoint, Precision safety, Precision limit)
  {
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
    // @p limit is only an accuracy hint letting BVH::ComputeSafety return a box safety instead of
    // the exact one; here every visited daughter is always evaluated exactly, so it is unused.
    (void)limit;
    auto const *bvh = BVHManager::GetIndexedBVH(lvid);
    // The result is accumulated in Precision: ctx.safetySqr may be float and only prunes.
    Precision result = safety;
    bvh->PointQuery<false>(
        localpoint,
        [&](BVHPointQueryContext<Real_t> &ctx) {
          const Precision d = CandidateSafetyToIn(lvid, bvh->GetDaughterId(ctx.primID), localpoint);
          if (d < result) result = d;
          const Real_t d2 = static_cast<Real_t>(d > 0. ? d * d : Precision(0.));
          if (d2 < ctx.safetySqr) ctx.safetySqr = d2;
        },
        safety * safety); // node pruning cap, as in BVH::ComputeSafety
    return result;
#else
    auto const *bvh = BVHManager::GetBVH(lvid);
    if (VECGEOM_UNLIKELY(bvh->GetRootNDaughter() > 0)) {
      return bvh->ComputeSplitSafety<BVHNavigator>(localpoint, safety, limit);
    }
    return bvh->ComputeSafety<BVHNavigator>(localpoint, safety, limit);
#endif
  }

  /// Daughter containing @p localpoint, excluding @p exclude_id; fills @p container_id (global
  /// placed volume id) and @p daughterlocalpoint. Mirrors BVH::LevelInside.
  VECCORE_ATT_HOST_DEVICE
  static vecgeom::Inside_t BVHLevelInside(int lvid, long const exclude_id, Vector3D<Precision> const &localpoint,
                                          long &container_id, Vector3D<Precision> &daughterlocalpoint)
  {
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
    auto const *bvh          = BVHManager::GetIndexedBVH(lvid);
    vecgeom::Inside_t result = kOutside;
    bvh->LocatePoint(localpoint, [&](int boxId) {
      const int prim = bvh->GetDaughterId(boxId);
      if (SkipItem(lvid, prim, exclude_id)) return false;
      const auto inside = CandidateInside(lvid, prim, localpoint, daughterlocalpoint);
      if (inside == kOutside) return false;
      container_id = ItemId(lvid, prim);
      result       = inside;
      return true; // found the container: stop the descent
    });
    return result;
#else
    return BVHManager::GetBVH(lvid)->LevelInside<BVHNavigator>(exclude_id, localpoint, container_id,
                                                               daughterlocalpoint);
#endif
  }
  // Computes a step in the current volume from the localpoint into localdir,
  // taking step_limit into account. If a volume is hit, the function calls
  // out_state.SetBoundaryState(true) and hitcandidate is set to the hit
  // daughter volume, or kept unchanged if the current volume is left.
  VECCORE_ATT_HOST_DEVICE
  static Precision ComputeStepAndHit(Vector3D<Precision> const &localpoint, Vector3D<Precision> const &localdir,
                                     Precision step_limit, vecgeom::NavigationState const &in_state,
                                     vecgeom::NavigationState &out_state, Daughter &hitcandidate)
  {
    in_state.CopyTo(&out_state);
    // Just return unchanged current state if the step limit is null or invalid
    if (step_limit <= 0) return 0.;

    Precision step = step_limit;
    Daughter pvol  = in_state.Top();
    // Daughter last_exited = in_state.GetLastExited();
    long hitcandidate_index = -1;
    long last_exited_id     = -1;

    // need to calc DistanceToOut first
    step = pvol->DistanceToOut(localpoint, localdir, step_limit);
    // This should never happen as DistanceToOut should never return infinity (TBC)
    if (step == vecgeom::kInfLength) step = 0.;
    // Most solids ignore step_limit
    step = Min(step, step_limit);
    // Boundary very close or already outside
    if (step < kTolerance) {
      step = Max(Precision(0.), step);
      // Even if the point is outside the volume, we have to set the boundary flag to force relocation
      out_state.SetBoundaryState(true);
      return step;
    }

    // Now distance to children
    if (pvol->GetDaughters().size() > 0) {
      hitcandidate_index = -1;
      // id is an uint, however we use a long in order to be able to fit the full uint range, and -1 in case there is no
      // last exited volume in the navigation state.
      last_exited_id = -1;
      // if (last_exited != nullptr) last_exited_id = last_exited->id();

      BVHCheckDaughterIntersections(pvol->GetLogicalVolume()->id(), localpoint, localdir, step, last_exited_id,
                                    hitcandidate_index);

      if (hitcandidate_index >= 0) {
        // A child was hit within the step_limit
        step         = Max(Precision(0.), step);
        hitcandidate = pvol->GetLogicalVolume()->GetDaughters()[hitcandidate_index];
        out_state.SetBoundaryState(true);
        return step;
      }
    }

    // Is geometry further away than physics step?
    if (step >= step_limit) {
      // Then this is a phyics step and we don't need to do anything.
      out_state.SetBoundaryState(false);
      return step_limit;
    }

    // Otherwise it is a geometry step and we push the point to the boundary.
    out_state.SetBoundaryState(true);
    return step;
  }

  // Computes a step in the current volume from the localpoint into localdir,
  // until the next daughter bounding box, taking step_limit into account.
  VECCORE_ATT_HOST_DEVICE
  static Precision ApproachNextVolume(Vector3D<Precision> const &localpoint, Vector3D<Precision> const &localdir,
                                      Precision step_limit, vecgeom::NavigationState const &in_state)
  {
    Precision step = step_limit;
    Daughter pvol  = in_state.Top();
    // Daughter last_exited = in_state.GetLastExited();

    if (pvol->GetDaughters().size() > 0) {
      // id is an uint, however we use a long in order to be able to fit the full uint range, and -1 in case there is no
      // last exited volume in the navigation state.
      long last_exited_id = -1;
      // if (last_exited != nullptr) last_exited_id = last_exited->id();

      BVHApproachNextDaughter(pvol->GetLogicalVolume()->id(), localpoint, localdir, step, last_exited_id);
      // Make sure we don't "step" on next boundary
      step -= 10 * vecgeom::kTolerance;
    }

    if (step == vecgeom::kInfLength && step_limit > 0) return 0;

    // Is geometry further away than physics step?
    if (step > step_limit) {
      // Then this is a phyics step and we don't need to do anything.
      return step_limit;
    }

    if (step < 0) {
      step = 0;
    }

    return step;
  }

public:
  // Computes the isotropic safety from the globalpoint. The safety must be accurate only below the provided limit.
  VECCORE_ATT_HOST_DEVICE
  static Precision ComputeSafety(Vector3D<Precision> const &globalpoint, vecgeom::NavigationState const &state,
                                 Precision limit = InfinityLength<Precision>())
  {
    Daughter pvol = state.Top();
    if (pvol == nullptr) return kInfLength;
    vecgeom::Transformation3D m;
    state.TopMatrix(m);
    Vector3D<Precision> localpoint = m.Transform(globalpoint);

    // need to calc DistanceToOut first
    Precision safety = pvol->SafetyToOut(localpoint);
    limit            = Min(safety, limit);

    if (safety > 0 && pvol->GetDaughters().size() > 0) {
      safety = BVHComputeSafety(pvol->GetLogicalVolume()->id(), localpoint, safety, limit);
    }

    return safety;
  }

  // Computes a step from the globalpoint (which must be in the current volume)
  // into globaldir, taking step_limit into account. If a volume is hit, the
  // function calls out_state.SetBoundaryState(true) and relocates the state to
  // the next volume.
  VECCORE_ATT_HOST_DEVICE
  static Precision ComputeStepAndPropagatedState(Vector3D<Precision> const &globalpoint,
                                                 Vector3D<Precision> const &globaldir, Precision step_limit,
                                                 vecgeom::NavigationState const &in_state,
                                                 vecgeom::NavigationState &out_state)
  {
    if (in_state.Top() == nullptr) return kInfLength;
    const Precision push = in_state.IsOnBoundary() ? kBoundaryPush : 0.;

    if (step_limit < push) {
      // Go as far as the step limit says, assuming there is no boundary.
      // TODO: Does this make sense?
      in_state.CopyTo(&out_state);
      out_state.SetBoundaryState(false);
      return step_limit;
    }
    step_limit -= push;

    // calculate local point/dir from global point/dir
    Vector3D<Precision> localpoint;
    Vector3D<Precision> localdir;
    // Impl::DoGlobalToLocalTransformation(in_state, globalpoint, globaldir, localpoint, localdir);
    vecgeom::Transformation3D m;
    in_state.TopMatrix(m);
    localpoint = m.Transform(globalpoint);
    localdir   = m.TransformDirection(globaldir);

    Daughter hitcandidate = nullptr;
    // Avoid computing the distance from boundary by pushing the point
    Precision step =
        ComputeStepAndHit(localpoint + push * localdir, localdir, step_limit, in_state, out_state, hitcandidate);
    step += push;

    if (out_state.IsOnBoundary()) {
      // Relocate the point after the step to refine out_state.
      localpoint += (step + kBoundaryPush) * localdir;

      if (!hitcandidate) {
        // We didn't hit a daughter but instead we're exiting the current volume.
        RelocatePoint(localpoint, out_state);
      } else {
        // Otherwise check if we're directly entering other daughters transitively.
        localpoint = hitcandidate->GetTransformation()->Transform(localpoint);
        LocatePointIn(hitcandidate, localpoint, out_state, false);
      }

      if (out_state.Top() != nullptr) {
        while (out_state.Top()->IsAssembly() || out_state.HasSamePathAsOther(in_state)) {
          out_state.Pop();
        }
        VECGEOM_ASSERT(!out_state.Top()->GetLogicalVolume()->GetUnplacedVolume()->IsAssembly());
      }
    }

    return step;
  }

  // Computes a step from the globalpoint (which must be in the current volume)
  // into globaldir, taking step_limit into account. If a volume is hit, the
  // function calls out_state.SetBoundaryState(true) and
  //  - removes all volumes from out_state if the current volume is left, or
  //  - adds the hit daughter volume to out_state if one is hit.
  // However the function does _NOT_ relocate the state to the next volume,
  // that is entering multiple volumes that share a boundary.
  VECCORE_ATT_HOST_DEVICE
  static Precision ComputeStepAndNextVolume(Vector3D<Precision> const &globalpoint,
                                            Vector3D<Precision> const &globaldir, Precision step_limit,
                                            vecgeom::NavigationState const &in_state,
                                            vecgeom::NavigationState &out_state)
  {
    if (in_state.Top() == nullptr) return kInfLength;
    const Precision push = in_state.IsOnBoundary() ? kBoundaryPush : 0.;

    if (step_limit < push) {
      // Go as far as the step limit says, assuming there is no boundary.
      // TODO: Does this make sense?
      in_state.CopyTo(&out_state);
      if (step_limit > kTolerance) out_state.SetBoundaryState(false);
      return step_limit;
    }
    step_limit -= push;

    // calculate local point/dir from global point/dir
    Vector3D<Precision> localpoint;
    Vector3D<Precision> localdir;
    // Impl::DoGlobalToLocalTransformation(in_state, globalpoint, globaldir, localpoint, localdir);
    vecgeom::Transformation3D m;
    in_state.TopMatrix(m);
    localpoint = m.Transform(globalpoint);
    localdir   = m.TransformDirection(globaldir);

    Daughter hitcandidate = nullptr;
    // Avoid computing the distance from boundary by pushing the point
    Precision step =
        ComputeStepAndHit(localpoint + push * localdir, localdir, step_limit, in_state, out_state, hitcandidate);
    step += (step > 0.) * push;

    if (out_state.IsOnBoundary()) {
      if (!hitcandidate) {
        vecgeom::VPlacedVolume const *currentmother = out_state.Top();
        Vector3D<Precision> transformed             = localpoint;
        // Push the point inside the next volume.
        transformed += (step + kBoundaryPush) * localdir;
        do {
          out_state.SetLastExited();
          out_state.Pop();
          transformed   = currentmother->GetTransformation()->InverseTransform(transformed);
          currentmother = out_state.Top();
        } while (currentmother &&
                 (currentmother->IsAssembly() || currentmother->GetUnplacedVolume()->Inside(transformed) != kInside));
      } else {
        out_state.Push(hitcandidate);
      }
    }

    return step;
  }

  // Computes a step from the globalpoint (which must be in the current volume)
  // into globaldir, taking step_limit into account.
  VECCORE_ATT_HOST_DEVICE
  static Precision ComputeStepToApproachNextVolume(Vector3D<Precision> const &globalpoint,
                                                   Vector3D<Precision> const &globaldir, Precision step_limit,
                                                   vecgeom::NavigationState const &in_state)
  {
    if (in_state.Top() == nullptr) return kInfLength;
    // calculate local point/dir from global point/dir
    Vector3D<Precision> localpoint;
    Vector3D<Precision> localdir;
    // Impl::DoGlobalToLocalTransformation(in_state, globalpoint, globaldir, localpoint, localdir);
    vecgeom::Transformation3D m;
    in_state.TopMatrix(m);
    localpoint = m.Transform(globalpoint);
    localdir   = m.TransformDirection(globaldir);

    Precision step = ApproachNextVolume(localpoint, localdir, step_limit, in_state);

    return step;
  }

  // Relocate a state that was returned from ComputeStepAndNextVolume: It
  // recursively locates the pushed point in the containing volume.
  VECCORE_ATT_HOST_DEVICE
  static void RelocateToNextVolume(Vector3D<Precision> const &globalpoint, Vector3D<Precision> const &globaldir,
                                   vecgeom::NavigationState &state)
  {
    // if already outside, don't do anything
    if (state.IsOutside()) return;

    // Push the point inside the next volume.
    // A.G. This should not be needed now since LocatePointIn is boundary-aware
    Vector3D<Precision> pushed = globalpoint /* + kBoundaryPush * globaldir*/;

    // Calculate local point from global point.
    vecgeom::Transformation3D m;
    state.TopMatrix(m);
    Vector3D<Precision> localpoint = m.Transform(pushed);

    // passing the state to check in + the local point in the reference frame of the state
    LocatePointInNavState(localpoint, state, false, state.GetLastExited());

    if (state.Top() != nullptr) {
      while (state.Top()->IsAssembly()) {
        state.Pop();
      }
      VECGEOM_ASSERT(!state.Top()->GetLogicalVolume()->GetUnplacedVolume()->IsAssembly());
    }
  }
};

} // namespace vecgeom

#endif // BVH_NAVIGATOR_H
