#ifndef VECGEOM_SURFACE_TETCONVERTER_H_
#define VECGEOM_SURFACE_TETCONVERTER_H_

#include <VecGeom/surfaces/conv/Builder.h>
#include <VecGeom/surfaces/Model.h>

#include <VecGeom/volumes/Tet.h>

namespace vgbrep {
namespace conv {

/// @brief Converter for Tet, a tetrahedron
/// @tparam Real_t Precision type
/// @param tet Tet solid to be converted
/// @param logical_id Id of the logical volume
/// @return Conversion success
template <typename Real_t>
bool CreateTetSurfaces(vecgeom::UnplacedTet const &tet, int logical_id)
{
  using Triangle_t = TriangleMask<Real_t>;
  using Vector3D   = vecgeom::Vector3D<Real_t>;

  const auto &tetstr = tet.GetStruct();
  const bool use_surf_safety = true;
  int isurf;
  LogicExpressionCPU logic; // AND logic: 0 & 1 & 2 & 3
  vecgeom::Transformation3D transf;
  std::vector<Vector3D> vert; // Stores coordinates of the four corners that define a tet. It is initialised with 3D coordinates.

  // corners represented as vectors
  auto const *corners = tetstr.fVertex;

  // surface 1:
  vert   = {corners[0], corners[1], corners[2]};
  transf = builder::TransformationFromPlanarPoints<Real_t>(vert);
  isurf  = builder::CreateLocalSurface<Real_t>(
      builder::CreateUnplacedSurface<Real_t>(SurfaceType::kPlanar),
      builder::CreateFrame<Real_t>(FrameType::kTriangle, Triangle_t{vert[0].x(), vert[0].y(),
         vert[1].x(), vert[1].y(), vert[2].x(), vert[2].y()}),
      builder::CreateLocalTransformation<Real_t>(transf), use_surf_safety);
  builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
  logic.push_back(isurf);

  // surface 2:
  vert   = {corners[0], corners[2], corners[3]};
  transf = builder::TransformationFromPlanarPoints<Real_t>(vert);
  isurf  = builder::CreateLocalSurface<Real_t>(
      builder::CreateUnplacedSurface<Real_t>(SurfaceType::kPlanar),
      builder::CreateFrame<Real_t>(FrameType::kTriangle, Triangle_t{vert[0].x(), vert[0].y(),
         vert[1].x(), vert[1].y(), vert[2].x(), vert[2].y()}),
      builder::CreateLocalTransformation<Real_t>(transf), use_surf_safety);
  builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
  logic.push_back(land);
  logic.push_back(isurf);

  // surface 3:
  vert   = {corners[0], corners[3], corners[1]};
  transf = builder::TransformationFromPlanarPoints<Real_t>(vert);
  isurf  = builder::CreateLocalSurface<Real_t>(
      builder::CreateUnplacedSurface<Real_t>(SurfaceType::kPlanar),
      builder::CreateFrame<Real_t>(FrameType::kTriangle, Triangle_t{vert[0].x(), vert[0].y(),
         vert[1].x(), vert[1].y(), vert[2].x(), vert[2].y()}),
      builder::CreateLocalTransformation<Real_t>(transf), use_surf_safety);
  builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
  logic.push_back(land);
  logic.push_back(isurf);

  // surface 4:
  vert   = {corners[1], corners[3], corners[2]};
  transf = builder::TransformationFromPlanarPoints<Real_t>(vert);
  isurf  = builder::CreateLocalSurface<Real_t>(
      builder::CreateUnplacedSurface<Real_t>(SurfaceType::kPlanar),
      builder::CreateFrame<Real_t>(FrameType::kTriangle, Triangle_t{vert[0].x(), vert[0].y(),
         vert[1].x(), vert[1].y(), vert[2].x(), vert[2].y()}),
      builder::CreateLocalTransformation<Real_t>(transf), use_surf_safety);
  builder::AddSurfaceToShell<Real_t>(logical_id, isurf);
  logic.push_back(land);
  logic.push_back(isurf);

  builder::AddLogicToShell<Real_t>(logical_id, logic);
  return true;
}

} // namespace conv
} // namespace vgbrep
#endif
