#ifndef VECGEOM_SURFACE_POLYCONECONVERTER_H_
#define VECGEOM_SURFACE_POLYCONECONVERTER_H_

#include <VecGeom/surfaces/conv/Builder.h>
#include <VecGeom/surfaces/Model.h>

#include <VecGeom/volumes/Polycone.h>

namespace vgbrep {
namespace conv {

/// @brief Converter for Polycone
/// @tparam Real_t Precision type
/// @param polycone Polycone solid to be converted
/// @param logical_id Id of the logical volume
/// @return Conversion success
template <typename Real_t>
bool CreatePolyconeSurfaces(vecgeom::UnplacedPolycone const &polycone, int logical_id)
{
  using RingMask_t      = RingMask<Real_t>;
  using ZPhiMask_t      = ZPhiMask<Real_t>;
  using Quadrilateral_t = QuadrilateralMask<Real_t>;
  using Vector3D        = vecgeom::Vector3D<Real_t>;

  LogicExpressionCPU
      logic; // top & bottom & [rmin] & rmax & (dphi < 180) ? sphi * ephi : sphi | ephi  auto rmin1 = cone.GetRmin1();
  
  auto nz   = polycone.GetNz();
  auto sphi = polycone.GetStartPhi();
  auto dphi = polycone.GetDeltaPhi();
  auto ephi = polycone.GetEndPhi();
  assert(dphi > vecgeom::kTolerance);
  
  bool fullCirc        = ApproxEqual(dphi, vecgeom::kTwoPi);
  bool smallerPi       = dphi < (vecgeom::kPi - vecgeom::kTolerance);
  bool use_surf_safety = true;
  int isurf;
  Real_t surfdata[2];

  // We need angles in degrees for transformations
  auto sphid = vecgeom::kRadToDeg * sphi;
  auto ephid = vecgeom::kRadToDeg * ephi;

  vecgeom::Transformation3D transformation;
  std::vector<Vector3D> vert; // Stores 3D coordinates of the four corners that create a quadrilateral.
  auto csphi = std::cos(sphi);
  auto ssphi = std::sin(sphi);
  auto cephi = std::cos(ephi);
  auto sephi = std::sin(ephi);

  Real_t sign_min;
  Real_t sign_max;

  for (unsigned i=0; i < nz - 1; i++){
    auto z1    = polycone.GetZAtPlane(i);
    auto z2    = polycone.GetZAtPlane(i+1);
    auto rmin1 = polycone.GetRminAtPlane(i);
    auto rmax1 = polycone.GetRmaxAtPlane(i);
    auto rmin2 = polycone.GetRminAtPlane(i+1);
    auto rmax2 = polycone.GetRmaxAtPlane(i+1);

    assert(rmax1 - rmin1 > -vecgeom::kTolerance);
    assert(rmax2 - rmin2 > -vecgeom::kTolerance);

    if (std::abs(z2 - z1) > -vecgeom::kTolerance){
        logic.push_back(lplus); // '('

        if ((i != nz - 2) && (i != 0)){
            // virtual surface at z2
            isurf = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar), Frame{kNoFrame},
                builder::CreateLocalTransformation<Real_t>({0, 0, z2, 0, 0, 0}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(isurf);
            logic.push_back(land);

            // virtual surface at z1
            isurf = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar),
                builder::CreateFrame<Real_t>(kRing, RingMask_t{rmin1, rmax1, fullCirc, sphi, ephi}),
                builder::CreateLocalTransformation<Real_t>({0, 0, z1, 0, 180, -sphid - ephid}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(isurf);
            logic.push_back(land);

        } else if (i == nz - 2) {
            // surface at z2
            isurf = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar), Frame{kNoFrame},
                builder::CreateLocalTransformation<Real_t>({0, 0, z2, 0, 0, 0}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(isurf);
            logic.push_back(land);

        } else if (i == 0) {
            // surface at z1
            isurf = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar),
                builder::CreateFrame<Real_t>(kRing, RingMask_t{rmin1, rmax1, fullCirc, sphi, ephi}),
                builder::CreateLocalTransformation<Real_t>({0, 0, z1, 0, 180, -sphid - ephid}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(isurf);
            logic.push_back(land);
        }

        // inner cone
        if (rmin2 > vecgeom::kTolerance || rmin1 > vecgeom::kTolerance) {
            surfdata[0] = 0.5 * (rmin1 + rmin2);
            surfdata[1] = (rmin2 - rmin1) / (z2 - z1);
            isurf       = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kConical, surfdata, /*flipped=*/true),
                builder::CreateFrame<Real_t>(kZPhi, ZPhiMask_t{z1, z2, fullCirc, sphi, ephi}),
                builder::CreateLocalTransformation<Real_t>({0, 0, 0, 0, 0, 0}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(isurf);
            logic.push_back(land);
        }
        // outer cone
        surfdata[0] = 0.5 * (rmax1 + rmax2);
        surfdata[1] = (rmax2 - rmax1) / (z2 - z1);
        isurf       = builder::CreateLocalSurface<Real_t>(
            builder::CreateUnplacedSurface<Real_t>(kConical, surfdata),
            builder::CreateFrame<Real_t>(kZPhi, ZPhiMask_t{z1, z2, fullCirc, sphi, ephi}),
            builder::CreateLocalTransformation<Real_t>({0, 0, 0, 0, 0, 0}), use_surf_safety);
        builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
        logic.push_back(isurf);

        if (!fullCirc) {
            // corners of the sphi and ephi faces
            std::vector<Vector3D> corners = {{rmin1 * csphi, rmin1 * ssphi, z1}, {rmax1 * csphi, rmax1 * ssphi, z1},
                                            {rmax2 * csphi, rmax2 * ssphi, z2}, {rmin2 * csphi, rmin2 * ssphi, z2},
                                            {rmax1 * cephi, rmax1 * sephi, z1}, {rmin1 * cephi, rmin1 * sephi, z1},
                                            {rmin2 * cephi, rmin2 * sephi, z2}, {rmax2 * cephi, rmax2 * sephi, z2}};

            // plane cap at sphi
            vert           = {corners[0], corners[1], corners[2], corners[3]};
            transformation = builder::TransformationFromPlanarPoints<Real_t>(vert);
            isurf          = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar),
                builder::CreateFrame<Real_t>(kQuadrilateral, Quadrilateral_t{vert[0].x(), vert[0].y(), vert[1].x(), vert[1].y(),
                                                                            vert[2].x(), vert[2].y(), vert[3].x(), vert[3].y()}),
                builder::CreateLocalTransformation<Real_t>(transformation), use_surf_safety && smallerPi);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(land);
            logic.push_back(lplus); // '('
            logic.push_back(isurf);

            // plane cap at sphi+dphi
            vert           = {corners[4], corners[5], corners[6], corners[7]};
            transformation = builder::TransformationFromPlanarPoints<Real_t>(vert);
            isurf          = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar),
                builder::CreateFrame<Real_t>(kQuadrilateral, Quadrilateral_t{vert[0].x(), vert[0].y(), vert[1].x(), vert[1].y(),
                                                                            vert[2].x(), vert[2].y(), vert[3].x(), vert[3].y()}),
                builder::CreateLocalTransformation<Real_t>(transformation), use_surf_safety && smallerPi);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
            logic.push_back(smallerPi ? land : lor);
            logic.push_back(isurf);
            logic.push_back(lminus); // ')'
        }
        logic.push_back(lminus); // ')'
        if (i != nz - 2)
            logic.push_back(lor);

    } else {
        // check where the normal to the inner ring surface will point and calculate rotation
        if((rmin2 - rmin1) > -vecgeom::kTolerance){
            sign_min = 0; // normal vector points up
        }else if((rmin2 - rmin1) < vecgeom::kTolerance){
            sign_min = 180; // normal vector points down
        }else{
            sign_min = 42;
        }

        // check where the normal to the outer ring surface will point and calculate rotation
        if((rmax2 - rmax1) > -vecgeom::kTolerance){
            sign_max = 180; // normal vector points down
        }else if((rmax2 - rmax1) < vecgeom::kTolerance){
            sign_max = 0; // normal vector points up
        }else{
            sign_max = 42;
        }

        // inner ring surface
        if(sign_min != 42){
            isurf = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar),
                builder::CreateFrame<Real_t>(kRing, RingMask_t{std::min(rmin1, rmin2), std::max(rmin1, rmin2), fullCirc, sphi, ephi}),
                builder::CreateLocalTransformation<Real_t>({0, 0, z1, sign_min, 0, 0}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
        }

        // outer ring surface
        if(sign_max != 42){
            isurf = builder::CreateLocalSurface<Real_t>(
                builder::CreateUnplacedSurface<Real_t>(kPlanar),
                builder::CreateFrame<Real_t>(kRing, RingMask_t{std::min(rmax1, rmax2), std::max(rmax1, rmax2), fullCirc, sphi, ephi}),
                builder::CreateLocalTransformation<Real_t>({0, 0, z1, sign_max, 0, 0}), use_surf_safety);
            builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
        }
    }

  }
  builder::AddLogicToShell<Real_t>(logical_id, logic);

  return true;
}

} // namespace conv
} // namespace vgbrep
#endif
