#include "VecGeom/volumes/UnplacedHalfSpace.h"

#include "VecGeom/base/Assert.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/volumes/SpecializedHalfSpace.h"

#ifdef VECGEOM_ROOT
#include <TGeoHalfSpace.h>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
UnplacedHalfSpaceT<MemSpace::native>::UnplacedHalfSpaceT(Vector3D<Precision> const &point,
                                                         Vector3D<Precision> const &normal)
    : fHalfSpace()
{
  fHalfSpace       = HalfSpaceStruct<Precision>(point, normal);
  fGlobalConvexity = true;
  ComputeBBox();
}

VECCORE_ATT_HOST_DEVICE
void UnplacedHalfSpaceT<MemSpace::native>::Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const
{
  aMin.Set(-kInfLength);
  aMax.Set(kInfLength);
}

#ifndef VECCORE_CUDA
bool UnplacedHalfSpaceT<MemSpace::native>::CalculateClippedExtent(Axis axis, VoxelLimits const &limits,
                                                                  Transformation3D const &, Precision &min,
                                                                  Precision &max) const
{
  if (limits.IsEmpty()) return false;

  // A half-space is unbounded; transforming its sentinel AABB would overflow.
  // The voxel-limited interval is conservative and cannot make Boolean trees falsely empty.
  min = limits.IsLimited(axis) ? limits.Min(axis) : -kInfLength;
  max = limits.IsLimited(axis) ? limits.Max(axis) : kInfLength;
  return true;
}
#endif

Vector3D<Precision> UnplacedHalfSpaceT<MemSpace::native>::SamplePointOnSurface() const { return fHalfSpace.fPoint; }

VECCORE_ATT_HOST_DEVICE
void UnplacedHalfSpaceT<MemSpace::native>::Print() const
{
  printf("UnplacedHalfSpaceT<MemSpace::native> {point=(%.2f, %.2f, %.2f), normal=(%.2f, %.2f, %.2f)}", GetPoint().x(),
         GetPoint().y(), GetPoint().z(), GetNormal().x(), GetNormal().y(), GetNormal().z());
}

void UnplacedHalfSpaceT<MemSpace::native>::Print(std::ostream &os) const
{
  os << "UnplacedHalfSpaceT<MemSpace::native> {point=" << GetPoint() << ", normal=" << GetNormal() << "}";
}

#ifndef VECCORE_CUDA
SolidMesh *UnplacedHalfSpaceT<MemSpace::native>::CreateMesh3D(Transformation3D const &, size_t) const
{
  return new SolidMesh();
}

#ifdef VECGEOM_ROOT
TGeoShape const *UnplacedHalfSpaceT<MemSpace::native>::ConvertToRoot(char const *label) const
{
  double point[3]  = {GetPoint().x(), GetPoint().y(), GetPoint().z()};
  double normal[3] = {GetNormal().x(), GetNormal().y(), GetNormal().z()};
  return new TGeoHalfSpace(label, point, normal);
}
#endif

VPlacedVolume *UnplacedHalfSpaceT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                            Transformation3D const *const transformation,
                                                            VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedHalfSpace(logical_volume, transformation);
    return placement;
  }
  return new SpecializedHalfSpace(logical_volume, transformation);
}

VPlacedVolume *UnplacedHalfSpaceT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                       Transformation3D const *const transformation,
                                                                       VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedHalfSpaceT<MemSpace::native>>(volume, transformation, placement);
}
#else

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedHalfSpaceT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                            Transformation3D const *const transformation, const int id,
                                                            const int copy_no, const int child_id,
                                                            VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedHalfSpace(logical_volume, transformation, id, copy_no, child_id);
    return placement;
  }
  return new SpecializedHalfSpace(logical_volume, transformation, id, copy_no, child_id);
}

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedHalfSpaceT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                       Transformation3D const *const transformation,
                                                                       const int id, const int copy_no,
                                                                       const int child_id,
                                                                       VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedHalfSpaceT<MemSpace::native>>(volume, transformation, id,
                                                                                     copy_no, child_id, placement);
}

#endif

#ifdef VECGEOM_CUDA_INTERFACE

DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedHalfSpaceT<MemSpace::native>::CopyToGpu(
    DevicePtr<VUnplacedVolumeT<MemSpace::device>> const in_gpu_ptr) const
{
  return CopyToGpuImpl<UnplacedHalfSpaceT<MemSpace::native>>(in_gpu_ptr, GetPoint().x(), GetPoint().y(), GetPoint().z(),
                                                             GetNormal().x(), GetNormal().y(), GetNormal().z());
}

DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedHalfSpaceT<MemSpace::native>::CopyToGpu() const
{
  return CopyToGpuImpl<UnplacedHalfSpaceT<MemSpace::native>>();
}

#endif // VECGEOM_CUDA_INTERFACE

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

template size_t DevicePtr<UnplacedHalfSpaceT<MemSpace::device>>::SizeOf();
template void DevicePtr<UnplacedHalfSpaceT<MemSpace::device>>::Construct(Precision px, Precision py, Precision pz,
                                                                         Precision nx, Precision ny,
                                                                         Precision nz) const;

#endif

} // namespace vecgeom
