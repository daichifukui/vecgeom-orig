#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/utilities/BoundingEnvelope.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/volumes/SpecializedBox.h"
#include "VecGeom/base/RNG.h"

#include "VecGeom/base/Utils3D.h"
#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

#ifndef VECCORE_CUDA
SolidMesh *UnplacedBoxT<MemSpace::native>::CreateMesh3D(Transformation3D const &trans, const size_t nFaces) const
{
  SolidMesh *sm = new SolidMesh();
  sm->ResetMesh(8, 6);
  Vector3D<Precision> const &box  = fBox.fDimensions;
  const Utils3D::Vec_t vertices[] = {{-box[0], -box[1], -box[2]}, {-box[0], box[1], -box[2]}, {box[0], box[1], -box[2]},
                                     {box[0], -box[1], -box[2]},  {-box[0], -box[1], box[2]}, {-box[0], box[1], box[2]},
                                     {box[0], box[1], box[2]},    {box[0], -box[1], box[2]}};
  sm->SetVertices(vertices, 8);
  sm->TransformVertices(trans);

  sm->AddPolygon(4, {0, 1, 2, 3}, true);
  sm->AddPolygon(4, {4, 7, 6, 5}, true);
  sm->AddPolygon(4, {0, 4, 5, 1}, true);
  sm->AddPolygon(4, {1, 5, 6, 2}, true);
  sm->AddPolygon(4, {2, 6, 7, 3}, true);
  sm->AddPolygon(4, {3, 7, 4, 0}, true);

  return sm;
}
#endif

#ifndef VECCORE_CUDA
bool UnplacedBoxT<MemSpace::native>::CalculateClippedExtent(Axis axis, VoxelLimits const &limits,
                                                            Transformation3D const &transform, Precision &min,
                                                            Precision &max) const
{
  const BoundingEnvelope envelope(-fBox.fDimensions, fBox.fDimensions);
  return envelope.CalculateExtent(axis, limits, transform, min, max);
}
#endif

VECCORE_ATT_HOST_DEVICE
void UnplacedBoxT<MemSpace::native>::Print() const
{
  printf("UnplacedBoxT<MemSpace::native> {%.2f, %.2f, %.2f}", x(), y(), z());
}

void UnplacedBoxT<MemSpace::native>::Print(std::ostream &os) const
{
  os << "UnplacedBoxT<MemSpace::native> {" << x() << ", " << y() << ", " << z() << "}";
}

Vector3D<Precision> UnplacedBoxT<MemSpace::native>::SamplePointOnSurface() const
{
  Vector3D<Precision> p(dimensions());

  Precision S[3] = {p[1] * p[2], p[0] * p[2], p[0] * p[1]};

  Precision rand = (S[0] + S[1] + S[2]) * RNG::Instance().uniform(-1.0, 1.0);

  int axis = 0, direction = rand < 0.0 ? -1 : 1;

  rand = std::abs(rand);

  // rand is guaranteed (by the contract of RNG::Instance().uniform(-1.0, 1.0);)
  // to be less than one of the S[axis] since it starts
  // at a random number between 0 and (S[0] + S[1] + S[2])
  // and each iteration exits or subtracts, respectively, S[0] and then S[1]
  // so on the 3rd iteration we have axis==2 and rand <= S[2]
  // Note that an automated tools (clang-tidy for example) will not be
  // able to detect this guarantee and complains about a possible out of
  // bound access (or garbage value).
  while (rand > S[axis])
    rand -= S[axis], axis++;

  p[0] = (axis == 0) ? direction * x() : p[0] * RNG::Instance().uniform(-1.0, 1.0);
  p[1] = (axis == 1) ? direction * y() : p[1] * RNG::Instance().uniform(-1.0, 1.0);
  p[2] = (axis == 2) ? direction * z() : p[2] * RNG::Instance().uniform(-1.0, 1.0);
  return p;
}

#ifndef VECCORE_CUDA
VPlacedVolume *UnplacedBoxT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                      Transformation3D const *const transformation,
                                                      VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedBox(logical_volume, transformation);
    return placement;
  }
  return new SpecializedBox(logical_volume, transformation);
}

VPlacedVolume *UnplacedBoxT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                 Transformation3D const *const transformation,
                                                                 VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedBoxT<MemSpace::native>>(volume, transformation, placement);
}
#else

VECCORE_ATT_DEVICE VPlacedVolume *UnplacedBoxT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                                         Transformation3D const *const transformation,
                                                                         const int id, const int copy_no,
                                                                         const int child_id,
                                                                         VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedBox(logical_volume, transformation, id, copy_no, child_id);
    return placement;
  }
  return new SpecializedBox(logical_volume, transformation, id, copy_no, child_id);
}

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedBoxT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                 Transformation3D const *const transformation,
                                                                 const int id, const int copy_no, const int child_id,
                                                                 VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedBoxT<MemSpace::native>>(volume, transformation, id, copy_no,
                                                                               child_id, placement);
}

#endif

#ifdef VECGEOM_CUDA_INTERFACE

DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedBoxT<MemSpace::native>::CopyToGpu(
    DevicePtr<VUnplacedVolumeT<MemSpace::device>> const in_gpu_ptr) const
{
  return CopyToGpuImpl<UnplacedBoxT<MemSpace::native>>(in_gpu_ptr, x(), y(), z());
}

DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedBoxT<MemSpace::native>::CopyToGpu() const
{
  return CopyToGpuImpl<UnplacedBoxT<MemSpace::native>>();
}

#endif // VECGEOM_CUDA_INTERFACE

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

template size_t DevicePtr<UnplacedBoxT<MemSpace::device>>::SizeOf();
template void DevicePtr<UnplacedBoxT<MemSpace::device>>::Construct(const Precision x, const Precision y,
                                                                   const Precision z) const;

#endif

} // namespace vecgeom
