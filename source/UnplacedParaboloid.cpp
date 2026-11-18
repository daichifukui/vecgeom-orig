// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// @file source/UnplacedParaboloid.cpp
/// @author Marilena Bandieramonte (marilena.bandieramonte@cern.ch)

#include "VecGeom/volumes/UnplacedParaboloid.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/volumes/SpecializedParaboloid.h"
#include "VecGeom/base/RNG.h"
#ifndef VECCORE_CUDA
#include "VecGeom/volumes/utilities/BoundingEnvelope.h"
#endif
#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
UnplacedParaboloidT<MemSpace::native>::UnplacedParaboloidT() : fCubicVolume(0), fSurfaceArea(0)
{
  // default constructor
  fGlobalConvexity = true;
  ComputeBBox();
}

VECCORE_ATT_HOST_DEVICE
UnplacedParaboloidT<MemSpace::native>::UnplacedParaboloidT(const Precision rlo, const Precision rhi, const Precision dz)
    : fParaboloid(rlo, rhi, dz)
{
  CalcCapacity();
  CalcSurfaceArea();
  fGlobalConvexity = true;
  ComputeBBox();
}

VECCORE_ATT_HOST_DEVICE
void UnplacedParaboloidT<MemSpace::native>::CalcCapacity()
{
  fCubicVolume = kPi * fParaboloid.fDz * (fParaboloid.fRlo * fParaboloid.fRlo + fParaboloid.fRhi * fParaboloid.fRhi);
}

VECCORE_ATT_HOST_DEVICE
void UnplacedParaboloidT<MemSpace::native>::CalcSurfaceArea()
{

  Precision h1, h2, A1, A2;
  h1 = -fParaboloid.fB + fParaboloid.fDz;
  h2 = -fParaboloid.fB - fParaboloid.fDz;

  // Calculate surface area for the paraboloid full paraboloid
  // cutoff at z = dz (not the cutoff area though).
  A1 = fParaboloid.fRhi2 + 4 * h1 * h1;
  A1 *= (A1 * A1); // Sets A1 = A1^3
  A1 = kPi * fParaboloid.fRhi / 6 / (h1 * h1) * (sqrt(A1) - fParaboloid.fRhi2 * fParaboloid.fRhi);

  // Calculate surface area for the paraboloid full paraboloid
  // cutoff at z = -dz (not the cutoff area though).
  A2 = fParaboloid.fRlo2 + 4 * (h2 * h2);
  A2 *= (A2 * A2); // Sets A2 = A2^3

  if (h2 != 0)
    A2 = kPi * fParaboloid.fRlo / 6 / (h2 * h2) * (Sqrt(A2) - fParaboloid.fRlo2 * fParaboloid.fRlo);
  else
    A2 = 0.;
  fSurfaceArea = (A1 - A2 + (fParaboloid.fRlo2 + fParaboloid.fRhi2) * kPi);
}

VECCORE_ATT_HOST_DEVICE
void UnplacedParaboloidT<MemSpace::native>::Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const
{
  aMin.x() = -fParaboloid.fDx;
  aMax.x() = fParaboloid.fDx;
  aMin.y() = -fParaboloid.fDy;
  aMax.y() = fParaboloid.fDy;
  aMin.z() = -fParaboloid.fDz;
  aMax.z() = fParaboloid.fDz;
}

#ifndef VECCORE_CUDA
bool UnplacedParaboloidT<MemSpace::native>::CalculateClippedExtent(Axis axis, VoxelLimits const &limits,
                                                                   Transformation3D const &transform, Precision &min,
                                                                   Precision &max) const
{
  const Precision rmax = Max(GetRlo(), GetRhi());
  if (rmax <= kTolerance || GetDz() <= kTolerance)
    return VUnplacedVolume::CalculateClippedExtent(axis, limits, transform, min, max);

  // A full circular cylinder encloses the paraboloid for all z. It is not a
  // parabolic side envelope, but it conservatively rejects transformed AABB
  // corner voxels without introducing z subdivision here.
  BoundingEnvelope envelope;
  envelope.AddLocalConicalFrustum(0., rmax, 0., rmax, -GetDz(), GetDz(), 0., kTwoPi);
  return envelope.CalculateExtent(axis, limits, transform, min, max);
}
#endif

Vector3D<Precision> UnplacedParaboloidT<MemSpace::native>::SamplePointOnSurface() const
{
  // G4 implementation
  Precision A   = SurfaceArea();
  Precision z   = RNG::Instance().uniform(0., 1.);
  Precision phi = RNG::Instance().uniform(0., 2 * kPi);
  if (kPi * (fParaboloid.fRlo2 + fParaboloid.fRhi2) / A >= z) {
    Precision rho;
    // points on the cutting circle surface at -dZ
    if (kPi * fParaboloid.fRlo2 / A > z) {
      rho = fParaboloid.fRlo * Sqrt(RNG::Instance().uniform(0., 1.));
      return Vector3D<Precision>(rho * cos(phi), rho * sin(phi), -fParaboloid.fDz);
    }
    // points on the cutting circle surface at dZ
    else {
      rho = fParaboloid.fRhi * Sqrt(RNG::Instance().uniform(0., 1.));
      return Vector3D<Precision>(rho * cos(phi), rho * sin(phi), fParaboloid.fDz);
    }
  }
  // points on the paraboloid surface
  else {
    z = RNG::Instance().uniform(0., 1.) * 2 * fParaboloid.fDz - fParaboloid.fDz;
    return Vector3D<Precision>(Sqrt(z * fParaboloid.fInvA - fParaboloid.fB * fParaboloid.fInvA) * cos(phi),
                               Sqrt(z * fParaboloid.fInvA - fParaboloid.fB * fParaboloid.fInvA) * sin(phi), z);
  }
}

std::string UnplacedParaboloidT<MemSpace::native>::GetEntityType() const { return "Paraboloid\n"; }

/*
VECCORE_ATT_HOST_DEVICE
void UnplacedParaboloidT<MemSpace::native>::GetParametersList(int, Precision *aArray) const
{
  aArray[0] = GetRadius();
}
*/

VECCORE_ATT_HOST_DEVICE
UnplacedParaboloidT<MemSpace::native> *UnplacedParaboloidT<MemSpace::native>::Clone() const
{
  return new UnplacedParaboloidT<MemSpace::native>(fParaboloid.fRlo, fParaboloid.fRhi, fParaboloid.fDz);
}

// VECCORE_ATT_HOST_DEVICE
std::ostream &UnplacedParaboloidT<MemSpace::native>::StreamInfo(std::ostream &os) const
// Definition taken from UParaboloid
{
  int oldprc = os.precision(16);
  os << "-----------------------------------------------------------\n"
     << "     *** Dump for solid - " << GetEntityType() << " ***\n"
     << "     ===================================================\n"
     << " Solid type: Paraboloid\n"
     << " Parameters: \n"
     << "     Paraboloid Radii Rlo=" << fParaboloid.fRlo << "mm, Rhi" << fParaboloid.fRhi << "mm \n"
     << "     Half-length Dz = " << fParaboloid.fDz << "mm\n";
  os << "-----------------------------------------------------------\n";
  os.precision(oldprc);
  return os;
}

VECCORE_ATT_HOST_DEVICE
void UnplacedParaboloidT<MemSpace::native>::Print() const
{
  // printf("UnplacedParaboloidT<MemSpace::native> {%.2f}", GetRadius());
  printf("UnplacedParaboloidT<MemSpace::native> {%.2f, %.2f, %.2f, %.2f, %.2f}", GetRlo(), GetRhi(), GetDz(), GetA(),
         GetB());
}

void UnplacedParaboloidT<MemSpace::native>::Print(std::ostream &os) const
{
  // os << "UnplacedParaboloidT<MemSpace::native> {" << GetRadius() << "}";
  os << "UnplacedParaboloidT<MemSpace::native> {" << GetRlo() << ", " << GetRhi() << ", " << GetDz() << ", " << GetA()
     << ", " << GetB();
}

#ifndef VECCORE_CUDA
SolidMesh *UnplacedParaboloidT<MemSpace::native>::CreateMesh3D(Transformation3D const &trans, size_t nSegments) const
{
  typedef Vector3D<Precision> Vec_t;
  SolidMesh *sm = new SolidMesh();

  size_t nMeshVertices = (nSegments + 1) * (nSegments + 1);
  Vec_t *vertices      = new Vec_t[nMeshVertices];

  sm->ResetMesh(nMeshVertices, nSegments * nSegments + 2);

  Precision phi_step = 2 * M_PI / nSegments;
  Precision phi      = 0.;

  Precision z_step = 2 * GetDz() / nSegments;
  Precision z      = -GetDz();

  size_t idx = 0;
  for (size_t i = 0; i <= nSegments; ++i, z += z_step, phi = 0.) {
    Precision intermediate = std::sqrt(std::abs((z - GetB()) / GetA()));
    for (size_t j = 0; j <= nSegments; ++j, phi += phi_step) {
      vertices[idx++] = Vec_t(intermediate * std::cos(phi), intermediate * std::sin(phi), z);
    }
  }
  sm->SetVertices(vertices, nMeshVertices);
  delete[] vertices;
  sm->TransformVertices(trans);

  for (size_t j = 0, k = 0; j < nSegments; j++, k++) {
    for (size_t i = 0, l = k + nSegments + 1; i < nSegments; i++, k++, l++) {
      sm->AddPolygon(4, {l + 1, l, k, k + 1}, true);
    }
  }

  Utils3D::vector_t<size_t> indices;
  indices.reserve(nSegments);

  if (GetRlo() != 0.) {
    // lower surface
    for (size_t i = nSegments; i > 0; i--) {
      indices.push_back(i - 1);
    }
    sm->AddPolygon(nSegments, indices, true);
  }

  if (GetRhi() != 0.) {
    // upper surface
    indices.clear();
    for (size_t i = 0, k = (nSegments + 1) * (nSegments); i < nSegments; i++, k++) {
      indices.push_back(k);
    }
    sm->AddPolygon(nSegments, indices, true);
  }

  return sm;
}
#endif

#ifndef VECCORE_CUDA
VPlacedVolume *UnplacedParaboloidT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                             Transformation3D const *const transformation,
                                                             VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedParaboloid(logical_volume, transformation);
    return placement;
  }
  return new SpecializedParaboloid(logical_volume, transformation);
}

VPlacedVolume *UnplacedParaboloidT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                        Transformation3D const *const transformation,
                                                                        VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedParaboloidT<MemSpace::native>>(volume, transformation,
                                                                                      placement);
}
#else

VECCORE_ATT_DEVICE VPlacedVolume *UnplacedParaboloidT<MemSpace::native>::Create(
    LogicalVolume const *const logical_volume, Transformation3D const *const transformation, const int id,
    const int copy_no, const int child_id, VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedParaboloid(logical_volume, transformation, id, copy_no, child_id);
    return placement;
  }
  return new SpecializedParaboloid(logical_volume, transformation, id, copy_no, child_id);
}

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedParaboloidT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                        Transformation3D const *const transformation,
                                                                        const int id, const int copy_no,
                                                                        const int child_id,
                                                                        VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedParaboloidT<MemSpace::native>>(volume, transformation, id,
                                                                                      copy_no, child_id, placement);
}

#endif

#ifdef VECGEOM_CUDA_INTERFACE

DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedParaboloidT<MemSpace::native>::CopyToGpu(
    DevicePtr<VUnplacedVolumeT<MemSpace::device>> const in_gpu_ptr) const
{
  return CopyToGpuImpl<UnplacedParaboloidT<MemSpace::native>>(in_gpu_ptr, GetRlo(), GetRhi(), GetDz());
}

DevicePtr<VUnplacedVolumeT<MemSpace::device>> UnplacedParaboloidT<MemSpace::native>::CopyToGpu() const
{
  return CopyToGpuImpl<UnplacedParaboloidT<MemSpace::native>>();
}

#endif // VECGEOM_CUDA_INTERFACE

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

template size_t DevicePtr<UnplacedParaboloidT<MemSpace::device>>::SizeOf();
template void DevicePtr<UnplacedParaboloidT<MemSpace::device>>::Construct(const Precision rlo, const Precision rhi,
                                                                          const Precision dz) const;

#endif
} // namespace vecgeom
