/// @file PlacedExtruded.cpp
/// @author Mihaela Gheata (mihaela.gheata@cern.ch)

#include "VecGeom/volumes/Extruded.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedExtrudedT<MemSpace::native>::PrintType() const { printf("PlacedExtrudedT<MemSpace::native>"); }

void PlacedExtrudedT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedExtrudedT<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedExtrudedT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleExtruded(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedExtruded)

#endif

} // namespace vecgeom
