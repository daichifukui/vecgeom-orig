/// \file UnplacedRootVolume.cpp
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "UnplacedRootVolume.h"

#include "PlacedRootVolume.h"

#include <stdio.h>

namespace vecgeom {

void UnplacedRootVolume::Print() const { printf("UnplacedRootVolume"); }

void UnplacedRootVolume::Print(std::ostream &os) const { os << "UnplacedRootVolume"; }

VPlacedVolume *UnplacedRootVolume::SpecializedVolume(LogicalVolume const *const volume,
                                                     Transformation3D const *const transformation,
                                                     VPlacedVolume *const placement) const
{
  if (placement) {
    return new (placement) PlacedRootVolume(fRootShape, volume, transformation);
  }
  return new PlacedRootVolume(fRootShape, volume, transformation);
}

#ifdef VECGEOM_CUDA_INTERFACE
DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedRootVolume::CopyToGpu() const
{
  VECGEOM_VALIDATE(0, << "Attempted to copy unsupported ROOT volume to GPU.");
  return DevicePtr<VUnplacedVolumeT<MemSpace::device>>(nullptr);
}
DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedRootVolume::CopyToGpu(
    DevicePtr<VUnplacedVolumeT<MemSpace::device>> /* gpu_ptr */) const
{
  VECGEOM_VALIDATE(0, << "Attempted to copy unsupported ROOT volume to GPU.");
  return DevicePtr<VUnplacedVolumeT<MemSpace::device>>(nullptr);
}
#endif

} // End namespace vecgeom
