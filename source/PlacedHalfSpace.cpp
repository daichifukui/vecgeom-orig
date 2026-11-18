#include "VecGeom/volumes/PlacedHalfSpace.h"

#include "VecGeom/volumes/SpecializedHalfSpace.h"

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedHalfSpaceT<MemSpace::native>::PrintType() const { printf("PlacedHalfSpaceT<MemSpace::native>"); }

void PlacedHalfSpaceT<MemSpace::native>::PrintType(std::ostream &os) const
{
  os << "PlacedHalfSpaceT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedHalfSpaceT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleHalfSpace(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
