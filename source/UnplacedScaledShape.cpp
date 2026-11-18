/// \file UnplacedScaledShape.cpp
/// \author Mihaela Gheata (mihaela.gheata@cern.ch)

#include "VecGeom/volumes/UnplacedScaledShape.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/volumes/SpecializedScaledShape.h"
#ifndef VECCORE_CUDA
#include "VecGeom/base/RNG.h"
#endif
#include <stdio.h>

#ifdef VECGEOM_CUDA_INTERFACE
#include "VecGeom/management/CudaManager.h"
#endif

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void UnplacedScaledShapeT<MemSpace::native>::Print() const
{
  printf("UnplacedScaledShapeT<MemSpace::native>: scale:{%g, %g, %g} shape: ", fScaled.fScale.Scale()[0],
         fScaled.fScale.Scale()[1], fScaled.fScale.Scale()[2]);
  fScaled.fPlaced->GetUnplacedVolume()->Print();
}

void UnplacedScaledShapeT<MemSpace::native>::Print(std::ostream &os) const
{
  os << "UnplacedScaledShapeT<MemSpace::native>: " << fScaled.fScale.Scale() << *UnscaledShape();
}

//______________________________________________________________________________
VECCORE_ATT_HOST_DEVICE
bool UnplacedScaledShapeT<MemSpace::native>::Normal(Vector3D<Precision> const &point, Vector3D<Precision> &normal) const
{
  bool valid = false;
  ScaledShapeImplementation::NormalKernel<Precision>(fScaled, point, normal, valid);
  return valid;
}

//______________________________________________________________________________
VECCORE_ATT_HOST_DEVICE
void UnplacedScaledShapeT<MemSpace::native>::Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const
{
  // Returns the full 3D cartesian extent of the solid.
  // First get the extent of the unscaled shape
  fScaled.fPlaced->Extent(aMin, aMax);
  // The center of the extent may not be in the origin
  Vector3D<Precision> pos;
  pos = 0.5 * (aMin + aMax);
  Vector3D<Precision> center, semilengths;
  fScaled.fScale.InverseTransform(pos, center);
  // The lengths are also scaled
  pos = 0.5 * (aMax - aMin);
  fScaled.fScale.InverseTransform(pos, semilengths);
  aMin = center - semilengths;
  aMax = center + semilengths;
}

//______________________________________________________________________________
Vector3D<Precision> UnplacedScaledShapeT<MemSpace::native>::SamplePointOnSurface() const
{
  // Sample the scaled shape
  Vector3D<Precision> sampled;
  fScaled.fScale.InverseTransform(fScaled.fPlaced->GetUnplacedVolume()->SamplePointOnSurface(), sampled);
  return sampled;
}

//______________________________________________________________________________
VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedScaledShapeT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                              Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
                                                              const int id, const int copy_no, const int child_id,
#endif
                                                              VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedScaledShape(logical_volume, transformation
#ifdef VECCORE_CUDA
                                           ,
                                           id, copy_no, child_id
#endif
    );
    return placement;
  }
  return new SpecializedScaledShape(logical_volume, transformation
#ifdef VECCORE_CUDA
                                    ,
                                    id, copy_no, child_id
#endif
  );
}

//______________________________________________________________________________
VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedScaledShapeT<MemSpace::native>::CreateSpecializedVolume(
    LogicalVolume const *const volume, Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
    const int id, const int copy_no, const int child_id,
#endif
    VPlacedVolume *const placement)
{
  return VolumeFactory::CreateByTransformation<UnplacedScaledShapeT<MemSpace::native>>(volume, transformation,
#ifdef VECCORE_CUDA
                                                                                       id, copy_no, child_id,
#endif
                                                                                       placement);
}

#ifdef VECGEOM_CUDA_INTERFACE

//______________________________________________________________________________
DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedScaledShapeT<MemSpace::native>::CopyToGpu(
    DevicePtr<VUnplacedVolumeT<MemSpace::device>> const in_gpu_ptr) const
{
  DevicePtr<VPlacedVolumeT<MemSpace::device>> gpuptr = CudaManager::Instance().LookupPlaced(fScaled.fPlaced);
  Vector3D<Precision> const &scl                     = fScaled.fScale.Scale();
  return CopyToGpuImpl<UnplacedScaledShapeT<MemSpace::native>>(in_gpu_ptr, gpuptr, scl[0], scl[1], scl[2],
                                                               fGlobalConvexity);
}

//______________________________________________________________________________
DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedScaledShapeT<MemSpace::native>::CopyToGpu() const
{
  return CopyToGpuImpl<UnplacedScaledShapeT<MemSpace::native>>();
}

#endif // VECGEOM_CUDA_INTERFACE

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

template size_t DevicePtr<UnplacedScaledShapeT<MemSpace::device>>::SizeOf();
// template void DevicePtr<UnplacedScaledShapeT<MemSpace::device>>::Construct(
//    DevicePtr<VPlacedVolumeT<MemSpace::device>> gpuptr, Scale3D const scale) const;
template void DevicePtr<UnplacedScaledShapeT<MemSpace::device>>::Construct(
    DevicePtr<VPlacedVolumeT<MemSpace::device>> gpuptr, Precision sx, Precision sy, Precision sz,
    bool globalConvexity) const;

#endif

} // namespace vecgeom
