#ifndef BVH_SURF_NAVIGATOR_H
#define BVH_SURF_NAVIGATOR_H

#include <VecGeom/base/BVH.h>
#include <VecGeom/base/Vector3D.h>
#include <VecGeom/surfaces/Navigator.h>

namespace vgbrep {
namespace protonav {

// Forward declaration
// This is temporary, just as long as we need to call the BVH from the loop navigator for testing
template <typename Real_t>
VECCORE_ATT_HOST_DEVICE Real_t DistanceToLocalFS(vecgeom::Vector3D<Real_t> const &local,
                                                 vecgeom::Vector3D<Real_t> const &localdir, int volId,
                                                 SurfData<Real_t> const &surfdata, FramedSurface const &framedsurf,
                                                 bool exiting, bool &surfhit);
                                                
template <typename Real_t>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE Real_t LocalLogicSafety(vecgeom::Vector3D<Real_t> const &localpoint, bool exiting,
                                                                int lvol_id, SurfData<Real_t> const &surfdata,
                                                                Real_t safe_max); // Temporarily non default
class BVHSurfNavigator {
public:
  BVHSurfNavigator()  = default;
  ~BVHSurfNavigator() = default;

  /*
   * @param[in] lv_index Global index of a LogicalVolume
   * @param[in] index Index within the list of visible entering surfaces of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @lv_index
   * @param[in] localdir Direction in the local coordinates of the LV specified by @lv_index
   * @param[in] step Maximum step length
   * @returns The distance to in to the Framed surface defined by @p lv_index and @p index for the point @p localpoint
   * and direction @p localdir
   */
  VECCORE_ATT_HOST_DEVICE
  static Precision CandidateDistanceToIn(int lv_index, int index, Vector3D<Precision> localpoint,
                                         Vector3D<Precision> localdir, Precision step)
  {
    auto surfdata = vgbrep::SurfData<Precision>::Instance();
    // Get the shell for this volume
    auto shell = surfdata.fShells[lv_index];

    FramedSurface *framed_surface;
    bool exiting{false};
    const vecgeom::VPlacedVolume* pvol;

    // Retrieve the candidate local surface
    // Different treatment for entering and exiting surfaces
    if (index >= shell.fNsurf) // Entering surfaces
    {
      int exiting_surf_index = index - shell.fNsurf;
      framed_surface = &(surfdata.fLocalSurf[shell.fVisibleSurfaces[exiting_surf_index]]);

      // Get the pvol
      pvol = vecgeom::NavigationState::ToPlacedVolume(shell.fVisibleSurfacesPvol[exiting_surf_index]);
      
      // Get the transformation
      auto pvol_trans = pvol->GetTransformation();

      // Transform the points to the pvol frame
      localpoint = pvol_trans->Transform(localpoint);
      localdir = pvol_trans->TransformDirection(localdir);
      
      // Update the LV index to that of the daughter
      lv_index = pvol->GetLogicalVolume()->id();

    } else { // Exiting surfaces
      exiting = true;
      framed_surface = &(surfdata.fLocalSurf[shell.fSurfaces[index]]);
    }

    // Common part for entering and exiting surfaces
    

    // Check if we intersect the unplaced and the distance
    double intersect_distance{0};
    bool surfhit{false};

    intersect_distance = DistanceToLocalFS(localpoint, localdir, lv_index, 
                                            surfdata, *framed_surface, exiting, surfhit);
    if(surfhit)
    {
      return intersect_distance;
    }
    else
    {
      return vecgeom::kInfLength;
    }
  }

  /*
   * @param[in] lv_index Global index of a LogicalVolume
   * @param[in] index Index within the list of visible entering surfaces of the specified LogicalVolume
   * @param[in] localpoint Point in the local coordinates of the LV specified by @lv_index
   * @returns The safety to in to the Framed surface defined by @p lv_index and @p index for the point @p localpoint
   */
  VECCORE_ATT_HOST_DEVICE
  static Precision CandidateSafetyToIn(int lv_index, int index, Vector3D<Precision> localpoint)
  {
    auto surfdata = vgbrep::SurfData<Precision>::Instance();
    // Get the shell for this volume
    auto shell = surfdata.fShells[lv_index];

    Vector3D<Precision> surface_point;
    Vector3D<Precision> surface_dir;
    FramedSurface *framed_surface;
    const vecgeom::VPlacedVolume* pvol;
    bool exiting{false};

    // Retrieve the candidate local surface
    // Different treatment for entering and exiting surfaces
    if (index >= shell.fNsurf) // Entering surfaces
    {
      int exiting_surf_index = index - shell.fNsurf;
      framed_surface = &(surfdata.fLocalSurf[shell.fVisibleSurfaces[exiting_surf_index]]);
      // Get the pvol
      pvol = vecgeom::NavigationState::ToPlacedVolume(shell.fVisibleSurfacesPvol[exiting_surf_index]);
      // Get the transformation
      auto pvol_trans = pvol->GetTransformation();
      // Compute the transformation to the surface reference frame
      auto surf_trans = surfdata.fLocalTrans[framed_surface->fTrans];
      auto volume_trans = surf_trans * *pvol_trans;
      // Convert the point to surface coordinates
      surface_point = volume_trans.Transform(localpoint);
    } else { // Exiting surfaces
      exiting = true;
      framed_surface = &(surfdata.fLocalSurf[shell.fSurfaces[index]]);
      // Get the local transformation of the surface
      TransformationMP<Precision> &local_trans = surfdata.fLocalTrans[framed_surface->fTrans];
      // In the case of exiting surfaces we only need to apply this transformation
      surface_point = local_trans.Transform(localpoint);
    }

    // Get the unplaced
    UnplacedSurface &unplaced_surface = framed_surface->fSurface;

    // Compute the safety
    // First check coming from left side
    Vector3D<Precision> onsurf_crt;
    Precision safety{vecgeom::InfinityLength<Precision>()}, safety_surf{0}, safety_frame{0};
    bool valid_safety;

    bool can_compute = unplaced_surface.Safety(surface_point, 1, surfdata, safety_surf, onsurf_crt);
    if (!can_compute) {
      // Left side already checked, now check right side
      can_compute = unplaced_surface.Safety(surface_point, 0, surfdata, safety_surf, onsurf_crt);
    }

    // Now compute the safety from the projection of the point on the surface to the frame
    safety_frame = safety_surf;
    // This function returns either the maximum of safety_surf and safety_frame, or the accurate safety 
    // computed using both
    safety_frame = framed_surface->SafetyFrame(onsurf_crt, safety_surf, surfdata, valid_safety);

    if (valid_safety) {
      // If Boolean surface, compute only once safety for the entire volume shell
      if (framed_surface->fLogicId) {
        Precision safety_logic = LocalLogicSafety(localpoint, exiting, lv_index, surfdata, vecgeom::InfinityLength<Precision>());
        vecgeom::NavigationState::TopImpl(framed_surface->fState)->GetLogicalVolume()->id();
        safety       = safety_logic;
      } else {
        safety       = safety_frame;
      }
    }

    return safety;
  }

  /*
   * Used by the BVH to determine if it needs to skip checking a framed surface. The global index of the surface
   * defined by @p lv_index and @p index can only be accessed from the navigator
   * @param[in] lv_index Global index of a LogicalVolume
   * @param[in] index Index within the list of visible entering surfaces of the specified LogicalVolume
   * @param[in] global_id Global id of a FramedSurface
   * @returns Whether the global id of the FramedSurface defined by @p lv_index and @p index is the same as @p global_id
   */
  VECCORE_ATT_HOST_DEVICE
  static VECGEOM_FORCE_INLINE bool SkipItem(int lv_index, int index, long const global_id)
  {
    // There are no global IDs for framed surfaces, return false
    return false;
  }

  VECCORE_ATT_HOST_DEVICE
  static long TestBVHCheckDaughterIntersections(vecgeom::BVH &bvh, Vector3D<Precision> &localpoint,
                                                Vector3D<Precision> &localdir, Precision &bvhstep)
  {
    long hitcandidate_index = -1;
    long last_exited_id     = -1;
    bvh.CheckDaughterIntersections<BVHSurfNavigator>(localpoint, localdir, bvhstep, last_exited_id, hitcandidate_index);
    return hitcandidate_index;
  }

  VECCORE_ATT_HOST_DEVICE
  static double TestBVHComputeSafety(vecgeom::BVH &bvh, Vector3D<Precision> &localpoint, Precision safety)
  {
    return bvh.ComputeSafety<BVHSurfNavigator>(localpoint, safety);
  }

  /// @brief Method computing the distance to the next surface and state after crossing it
  /// @tparam Real_t Floating point type for the interface and data storage
  /// @param point Global point
  /// @param direction Global direction
  /// @param in_state Input navigation state before crossing
  /// @param out_state Output navigation state after crossing
  /// @param surfdata Surface data storage
  /// @param exit_surf data container storing the exited common surface, the side, the frame id, and whether there is an overlap
  /// @param stepmax maximum step
  /// @return Distance to next surface.
  template <typename Real_t>
  VECCORE_ATT_HOST_DEVICE Real_t ComputeStepAndHit(vecgeom::Vector3D<Real_t> const &point,
                                                  vecgeom::Vector3D<Real_t> const &direction,
                                                  vecgeom::NavigationState const &in_state,
                                                  vecgeom::NavigationState &out_state, vecgeom::ExitSurfState &exit_surf,
                                                  Real_t stepmax = vecgeom::InfinityLength<Real_t>())
  {
    auto const &surfdata    = SurfData<Real_t>::Instance();
    bool relocated_left_side  = false;
    bool recompute_onsurf     = false;
    int isurfcross          = 0;
    bool exited_scene         = false;
    FSlocator exiting_FS;


    // Get the BVH for the input navigation state
    auto &bvh = surfdata.fBVH[surfdata.fShells[in_state.GetLogicalId()].fBVH];

    // Convert point and direction to volume coordinates
    vecgeom::Transformation3D lv_trans;
    in_state.TopMatrix(lv_trans);
    auto localpoint = lv_trans.Transform(point);
    auto localdir   = lv_trans.TransformDirection(direction);

    // Call the BVH to get the hit candidate
    auto bvhstep            = stepmax;
    long hitcandidate_index = -1;
    long last_exited_id     = -1;
    TestBVHCheckDaughterIntersections(bvh, localpoint, localdir, bvhstep);
    // bvh.CheckDaughterIntersections<BVHSurfNavigator>(localpoint, localdir, bvhstep, last_exited_id, hitcandidate_index);
    
    // Check if we hit something
    if(hitcandidate_index >= 0)
    {
      // Identify the common surface we hit
      FSlocator fslocator;
      int CSid{0}; // Just for debug
      auto currentShell = surfdata.fShells[in_state.GetLogicalId()];
      if (hitcandidate_index < currentShell.fNsurf) {
        // If the hit candidate is an exiting surface
        // No need to compute a different navigation state
        surfdata.SceneToTouchableLocator(in_state, hitcandidate_index, fslocator);
        CSid = fslocator.GetCSindex();

        FSlocator exiting_FS = fslocator;
        // Compute the propagated point, on the surface reference frame
        auto onsurf_crt = point + bvhstep * direction;
        // Output parameters
        Vector3D<Real_t> recomputed_onsurf;
        NavIndex_t top_exit_state = 0;
        bool exiting_scene = false;
        int surf_index = 0;
        vecgeom::ExitSurfState exit_surf;
        vecgeom::NavigationState out_state;

        // Check whether we are exiting a scene
        CheckFramesExiting(exiting_FS, in_state, /*Don't re-check hitcandidate*/ true, bvhstep, point,
                            direction, onsurf_crt, recomputed_onsurf, surfdata, top_exit_state, exiting_scene,
                            surf_index, exit_surf, out_state);

        if(exiting_scene)
        {
          // If we are exiting a scene, we need to relocate to the parent scene
          while (exiting_scene) {
            Vector3D<Real_t> recomputed_onsurf;
            exited_scene = true;
            // Get the exit frame locator in the parent scene
            out_state.PopScene();
            surfdata.SceneToTouchableLocator(out_state, surf_index, exiting_FS);
            // Find the hit frame on the parent scene side
            bool inframe = CheckFramesExiting(exiting_FS, out_state, true, bvhstep, point,
                                        direction, onsurf_crt, recomputed_onsurf, surfdata,
                                        top_exit_state, exiting_scene, surf_index,
                                        exit_surf, out_state);
            assert(inframe == true);
            relocated_left_side = !exiting_FS.IsLeftSide();
            recompute_onsurf    = true;
          }
          // Update the FSlocator
          fslocator = exiting_FS;
        }

        // Update the CS id in case it changed
        CSid = fslocator.GetCSindex();

      } else {

        auto entering_index   = hitcandidate_index - currentShell.fNsurf;
        auto local_surface_id = currentShell.fVisibleSurfaces[entering_index];
        auto framed_surface   = surfdata.fLocalSurf[local_surface_id];
        auto pvol_id          = currentShell.fVisibleSurfacesPvol[entering_index];
        // Get the placed volume the hit candidate belongs to
        auto pvol = vecgeom::NavigationState::ToPlacedVolume(pvol_id);
        // Create a copy of the navigation state
        auto pvol_navstate(in_state);
        // Get the navigation state of the daughter
        pvol_navstate.Push(pvol);

        surfdata.SceneToTouchableLocator(pvol_navstate, framed_surface.fSurfIndex, fslocator);
        CSid = fslocator.GetCSindex();
      }

      isurfcross = exiting_FS.GetCSindex();

      // Now relocate to the next state
    }
  }
};

} // namespace protonav
} // namespace vgbrep

#endif