#include "VecGeom/volumes/UnplacedMultiUnion.h"
#include "VecGeom/volumes/SpecializedMultiUnion.h"
#include "VecGeom/base/RNG.h"
#include <stdio.h>

namespace vecgeom {

#if VECGEOM_EMIT_DEFINITIONS

Precision UnplacedMultiUnionT<MemSpace::native>::Capacity() const
{
  if (fMultiUnion->fCapacity >= 0.) {
    return fMultiUnion->fCapacity;
  }
  // Sample in the solid extent and estimate capacity by counting how many points are
  // sampled inside
  const size_t nsamples  = 100000;
  fMultiUnion->fCapacity = EstimateCapacity(nsamples);
  return fMultiUnion->fCapacity;
}

Precision UnplacedMultiUnionT<MemSpace::native>::SurfaceArea() const
{
  if (fMultiUnion->fSurfaceArea >= 0.) {
    return fMultiUnion->fSurfaceArea;
  }
  // Sample points on components, count how many are on the solid surface to correct
  // the surface area of each component
  const size_t nsamples     = 10000;
  fMultiUnion->fSurfaceArea = 0.;
  for (size_t i = 0; i < GetNumberOfSolids(); ++i) {
    size_t nsurf = 0;
    for (size_t ip = 0; ip < nsamples; ++ip) {
      Vector3D<Precision> point =
          GetNode(i)->GetTransformation()->InverseTransform(GetNode(i)->GetUnplacedVolume()->SamplePointOnSurface());
      if (Inside(point) == vecgeom::kSurface) nsurf++;
    }
    fMultiUnion->fSurfaceArea += GetNode(i)->SurfaceArea() * nsurf / nsamples;
  }
  return fMultiUnion->fSurfaceArea;
}

Vector3D<Precision> UnplacedMultiUnionT<MemSpace::native>::SamplePointOnSurface() const
{
  // Select a random component
  auto counter                = 0;
  VPlacedVolume const *volume = nullptr;
  Vector3D<Precision> point;
  size_t id = 0;
  do {
    if (counter == 0) {
      id     = (size_t)RNG::Instance().uniform(0., GetNumberOfSolids());
      volume = GetNode(id);
    }
    point   = volume->GetTransformation()->InverseTransform(volume->GetUnplacedVolume()->SamplePointOnSurface());
    counter = (counter + 1) % 1000;
  } while (Inside(point) != vecgeom::kSurface);
  return point;
}

VECCORE_ATT_HOST_DEVICE
bool UnplacedMultiUnionT<MemSpace::native>::Normal(Vector3D<Precision> const &point, Vector3D<Precision> &normal) const
{
  // Compute normal to solid in a point
  bool valid = false;
  normal     = MultiUnionImplementation::NormalKernel<Precision>(*fMultiUnion, point, valid);
  return valid;
}

#ifndef VECCORE_CUDA
VPlacedVolume *UnplacedMultiUnionT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                             Transformation3D const *const transformation,
                                                             VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedMultiUnion(logical_volume, transformation);
    return placement;
  }
  return new SpecializedMultiUnion(logical_volume, transformation);
}

VPlacedVolume *UnplacedMultiUnionT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                        Transformation3D const *const transformation,
                                                                        VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedMultiUnionT<MemSpace::native>>(volume, transformation,
                                                                                      placement);
}
#else

VECCORE_ATT_DEVICE VPlacedVolume *UnplacedMultiUnionT<MemSpace::native>::Create(
    LogicalVolume const *const logical_volume, Transformation3D const *const transformation, const int id,
    const int copy_no, const int child_id, VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedMultiUnion(logical_volume, transformation, id, copy_no, child_id);
    return placement;
  }
  return new SpecializedMultiUnion(logical_volume, transformation, id, copy_no, child_id);
}

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedMultiUnionT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                        Transformation3D const *const transformation,
                                                                        const int id, const int copy_no,
                                                                        const int child_id,
                                                                        VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedMultiUnionT<MemSpace::native>>(volume, transformation, id,
                                                                                      copy_no, child_id, placement);
}

#endif

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
