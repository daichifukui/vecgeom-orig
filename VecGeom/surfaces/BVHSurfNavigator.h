#ifndef BVH_SURF_NAVIGATOR_H
#define BVH_SURF_NAVIGATOR_H

#include <VecGeom/base/BVH.h>
#include <VecGeom/base/Vector3D.h>
#include <VecGeom/surfaces/Navigator.h>

namespace vgbrep {
namespace protonav {

// DEBUG ONLY
static void TransformBoundingBox(Vector3D<Precision> &lower, Vector3D<Precision> &upper,
                                  TransformationMP<Precision> const &transf)
{
  Vector3D<Precision> delta = upper - lower;
  Precision minx, miny, minz, maxx, maxy, maxz;
  minx = vecgeom::kInfLength;
  minz = vecgeom::kInfLength;
  miny = vecgeom::kInfLength;
  maxx = -vecgeom::kInfLength;
  maxy = -vecgeom::kInfLength;
  maxz = -vecgeom::kInfLength;
  for (int x = 0; x <= 1; ++x)
    for (int y = 0; y <= 1; ++y)
      for (int z = 0; z <= 1; ++z) {
        Vector3D<Precision> corner;
        corner.x()                            = lower.x() + x * delta.x();
        corner.y()                            = lower.y() + y * delta.y();
        corner.z()                            = lower.z() + z * delta.z();
        Vector3D<Precision> transformedcorner = transf.InverseTransform(corner);
        minx                                  = std::min(minx, transformedcorner.x());
        miny                                  = std::min(miny, transformedcorner.y());
        minz                                  = std::min(minz, transformedcorner.z());
        maxx                                  = std::max(maxx, transformedcorner.x());
        maxy                                  = std::max(maxy, transformedcorner.y());
        maxz                                  = std::max(maxz, transformedcorner.z());
      }
  lower.Set(minx, miny, minz);
  upper.Set(maxx, maxy, maxz);
}
//////////////////////////////////////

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
      int entering_surf_index = index - shell.fNsurf;
      framed_surface = &(surfdata.fLocalSurf[shell.fVisibleSurfaces[entering_surf_index]]);
      // Get the pvol
      pvol = vecgeom::NavigationState::ToPlacedVolume(shell.fVisibleSurfacesPvol[entering_surf_index]);
      // Get the transformation
      auto pvol_trans = pvol->GetTransformation();
      // Compute the transformation to the surface reference frame
      auto surf_trans = surfdata.fLocalTrans[framed_surface->fTrans];
      auto volume_trans = surf_trans * *pvol_trans;

      // Convert the point to surface coordinates
      // surface_point = volume_trans.Transform(localpoint);
      surface_point = pvol_trans->Transform(localpoint);
      surface_point = surf_trans.Transform(surface_point);

      // DEBUG
      ///////////////////////////////////////////////////////////////////////////
      // printf("// BVH ENTERING\n");
      // // Print the frame extent
      // Vector3D<Precision> min;
      // Vector3D<Precision> max;
      // framed_surface->fFrame.Extent3D(min, max, surfdata);
      // Vector3D<Precision> min_aux = min;
      // Vector3D<Precision> max_aux = max;
      // Vector3D<Precision> point_aux;
      // TransformBoundingBox(min_aux, max_aux, surf_trans);
      // printf("// Surface Bounding Box, Touchable coordinates\n");
      // printf("draw_bbox({%lf, %lf, %lf}, {%lf, %lf, %lf})\n",
      //             min_aux[0], min_aux[1], min_aux[2],
      //             max_aux[0], max_aux[1], max_aux[2]);

      // point_aux = pvol_trans->Transform(localpoint);
      // printf("// Initial point, Touchable coordinates: (%lf, %lf, %lf)\n", point_aux[0], point_aux[1], point_aux[2]);
      // printf("auto p = TPolyMarker3D();\n");
      // printf("p.SetPoint(0, %lf, %lf, %lf);\n\
      //         \rp.SetMarkerStyle(20);\n\
      //         \rp.SetMarkerSize(1.0);\n\
      //         \rp.Draw();\n", point_aux[0], point_aux[1], point_aux[2]);

      // printf("// Surface Bounding Box, Surface coordinates\n");
      // printf("draw_bbox({%lf, %lf, %lf}, {%lf, %lf, %lf}, 3)\n",
      //             min[0], min[1], min[2],
      //             max[0], max[1], max[2]);
      
      // // point_aux = volume_trans.Transform(localpoint);
      // printf("// Initial point, Surface coordinates: (%lf, %lf, %lf)\n", surface_point[0], surface_point[1], surface_point[2]);
      // printf("auto p = TPolyMarker3D();\n");
      // printf("p.SetPoint(0, %lf, %lf, %lf);\n\
      //         \rp.SetMarkerStyle(21);\n\
      //         \rp.SetMarkerSize(1.0);\n\
      //         \rp.Draw();\n", surface_point[0], surface_point[1], surface_point[2]);

      ///////////////////////////////////////////////////////////////////////////

    } else { // Exiting surfaces
      exiting = true;
      framed_surface = &(surfdata.fLocalSurf[shell.fSurfaces[index]]);
      // Get the local transformation of the surface
      TransformationMP<Precision> &local_trans = surfdata.fLocalTrans[framed_surface->fTrans];
      // In the case of exiting surfaces we only need to apply this transformation
      surface_point = local_trans.Transform(localpoint);
      // surface_point = localpoint;

      // DEBUG
      // printf("// BVH EXITING\n");
      // Vector3D<Precision> min;
      // Vector3D<Precision> max;
      // framed_surface->fFrame.Extent3D(min, max, surfdata);


      // Vector3D<Precision> min_aux = min;
      // Vector3D<Precision> max_aux = max;
      // TransformBoundingBox(min_aux, max_aux, local_trans);
      // printf("// Surface Bounding Box, Touchable coordinates\n");
      // printf("draw_bbox({%lf, %lf, %lf}, {%lf, %lf, %lf})\n",
      //             min_aux[0], min_aux[1], min_aux[2],
      //             max_aux[0], max_aux[1], max_aux[2]);
      // printf("// Initial point, Touchable coordinates: (%lf, %lf, %lf)\n", localpoint[0], localpoint[1], localpoint[2]);
      // printf("auto p = TPolyMarker3D();\n");
      // printf("p.SetPoint(0, %lf, %lf, %lf);\n\
      //         \rp.SetMarkerStyle(20);\n\
      //         \rp.SetMarkerSize(1.0);\n\
      //         \rp.Draw();\n", localpoint[0], localpoint[1], localpoint[2]);

              
      // printf("// Surface Bounding Box, Surface coordinates\n");
      // printf("draw_bbox({%lf, %lf, %lf}, {%lf, %lf, %lf}, 3)\n",
      //             min[0], min[1], min[2],
      //             max[0], max[1], max[2]);
      // printf("// Initial point, Surface coordinates: (%lf, %lf, %lf)\n", surface_point[0], surface_point[1], surface_point[2]);
      // printf("auto p = TPolyMarker3D();\n");
      // printf("p.SetPoint(0, %lf, %lf, %lf);\n\
      //         \rp.SetMarkerStyle(21);\n\
      //         \rp.SetMarkerSize(1.0);\n\
      //         \rp.Draw();\n", surface_point[0], surface_point[1], surface_point[2]);
      /////////////////////////////////////////////////
    }

    // Get the unplaced
    UnplacedSurface &unplaced_surface = framed_surface->fSurface;

    // Compute the safety
    // First check coming from left side
    Vector3D<Precision> onsurf_crt;
    Precision safety{0}, safety_surf{0}, safety_frame{0};
    bool valid_safety{false};
    bool can_compute{false};

    if(exiting)
    {
      can_compute = unplaced_surface.Safety(surface_point, 1, surfdata, safety_surf, onsurf_crt);
    }
    else
    {
      can_compute = unplaced_surface.Safety(surface_point, 0, surfdata, safety_surf, onsurf_crt);
    }

    if(!can_compute || safety_surf < -vecgeom::kToleranceDist<Precision>)
    {
      // printf("// BVH NO UPDATE: %lf\n", safety_surf);
      return vecgeom::InfinityLength<Precision>();
    }

    // bool can_compute = unplaced_surface.Safety(surface_point, 1, surfdata, safety_surf, onsurf_crt);
    // if (!can_compute) {
    //   // Left side already checked, now check right side
    //   can_compute = unplaced_surface.Safety(surface_point, 0, surfdata, safety_surf, onsurf_crt);
    // }
    // safety_surf = abs(safety_surf);


    // Now compute the safety from the projection of the point on the surface to the frame
    safety_frame = safety_surf;
    // This function returns either the maximum of safety_surf and safety_frame, or the accurate safety 
    // computed using both
    safety_frame = framed_surface->LocalSafetyFrame(onsurf_crt, safety_surf, surfdata, valid_safety);

    if (valid_safety) {
      // If Boolean surface, compute only once safety for the entire volume shell
      if (framed_surface->fLogicId) {
        Precision safety_logic = LocalLogicSafety(localpoint, exiting, lv_index, surfdata, vecgeom::InfinityLength<Precision>());
        // vecgeom::NavigationState::TopImpl(framed_surface->fState)->GetLogicalVolume()->id();
        safety       = safety_logic;
      } else {
        safety       = safety_frame;
      }
    }

    // printf("// BVH SAFETY: %lf\n", safety);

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
  VECCORE_ATT_HOST_DEVICE static Real_t ComputeStepAndHit(vecgeom::Vector3D<Real_t> const &point,
                                                  vecgeom::Vector3D<Real_t> const &direction,
                                                  vecgeom::NavigationState const &in_state,
                                                  vecgeom::NavigationState &out_state, FSlocator &hit_FS,
                                                  Real_t stepmax = vecgeom::InfinityLength<Real_t>())
  {
    auto in_navind = in_state.GetNavIndex();
    if (in_navind == 0) return vecgeom::InfinityLength<Real_t>();

    auto const &surfdata    = SurfData<Real_t>::Instance();
    bool relocated_left_side  = false;
    bool recompute_onsurf     = false;
    int isurfcross          = 0;
    bool exited_scene         = false;
    
    // printf("LVol ID: %d\n", in_state.GetLogicalId());

    auto &bvh = surfdata.fBVH[surfdata.fShells[in_state.GetLogicalId()].fBVH];

    vecgeom::Transformation3D lv_trans;
    in_state.TopMatrix(lv_trans);
    auto localpoint = lv_trans.Transform(point);
    auto localdir   = lv_trans.TransformDirection(direction);

    auto bvhstep            = stepmax;
    auto hitcandidate_index = BVHSurfNavigator::TestBVHCheckDaughterIntersections(bvh, localpoint, localdir, bvhstep);

    // Now identify the common surface
    auto currentShell = surfdata.fShells[in_state.GetLogicalId()];
    if (hitcandidate_index < currentShell.fNsurf) {
      // If the hit candidate is an exiting surface
      // No need to compute a different navigation state
      surfdata.SceneToTouchableLocator(in_state, hitcandidate_index, hit_FS);

      // Compute the propagated point
      auto onsurf_crt = point + bvhstep * direction;
      // Output parameters
      Vector3D<Real_t> recomputed_onsurf;
      NavIndex_t top_exit_state = 0;
      bool exiting_scene = false;
      int surf_index = 0;
      vecgeom::NavigationState out_state;

      // Check whether we are exiting a scene
      CheckFramesExiting(hit_FS, in_state, /*Don't re-check hitcandidate*/ true, bvhstep, point,
                          direction, onsurf_crt, recomputed_onsurf, surfdata, top_exit_state, exiting_scene,
                          surf_index, out_state);

      if(exiting_scene)
      {
        // If we are exiting a scene, we need to relocate to the parent scene
        while (exiting_scene) {
          Vector3D<Real_t> recomputed_onsurf;
          // Get the exit frame locator in the parent scene
          out_state.PopScene();
          surfdata.SceneToTouchableLocator(out_state, surf_index, hit_FS);
          // Find the hit frame on the parent scene side
          bool inframe = CheckFramesExiting(hit_FS, out_state, true, bvhstep, point,
                                      direction, onsurf_crt, recomputed_onsurf, surfdata,
                                      top_exit_state, exiting_scene, surf_index, out_state);
          assert(inframe == true);
        }
      }

      // Relocate on the other side of the CS
      // If nothing on the other side no need to relocate
      if (surfdata.GetSide(hit_FS).fNsurf != 0)
      {
        hit_FS.state = out_state;
        // Seek and cross entering frames
        FSlocator out_frame;
        EnterCS(hit_FS, point, direction, bvhstep, onsurf_crt, out_frame);
        auto iframe = hit_FS.frame_id;
        if (iframe >= 0) {
          out_state = out_frame.state;
        }
      }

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

      surfdata.SceneToTouchableLocator(pvol_navstate, framed_surface.fSurfIndex, hit_FS);

      // Seek and cross entering frames
      // Bootstrap the temporary frame locator with the hit CS side
      FSlocator out_frame;
      // Compute the propagated point
      auto onsurf_crt = point + bvhstep * direction;
      EnterCS(hit_FS, point, direction, bvhstep, onsurf_crt, out_frame);
    }
  
    return bvhstep;
  }
};

} // namespace protonav
} // namespace vgbrep

#endif