/// @file PlacedSphere.cpp
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#include "VecGeom/volumes/PlacedSphere.h"
#include "VecGeom/volumes/Sphere.h"
#include "VecGeom/volumes/SpecializedSphere.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedSphereT<MemSpace::native>::PrintType() const { printf("PlacedSphereT<MemSpace::native>"); }

void PlacedSphereT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedSphereT<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedSphereT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleSphere(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}
#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedSphere)

#endif // VECCORE_CUDA

} // namespace vecgeom
