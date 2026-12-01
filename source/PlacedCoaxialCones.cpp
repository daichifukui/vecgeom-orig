/// @file PlacedCoaxialCones.cpp
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#include "VecGeom/volumes/PlacedCoaxialCones.h"
#include "VecGeom/volumes/SpecializedCoaxialCones.h"

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedCoaxialConesT<MemSpace::native>::PrintType() const { printf("PlacedCoaxialConesT<MemSpace::native>"); }

void PlacedCoaxialConesT<MemSpace::native>::PrintType(std::ostream &s) const
{
  s << "PlacedCoaxialConesT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedCoaxialConesT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleCoaxialCones(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
