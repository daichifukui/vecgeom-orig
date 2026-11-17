/// \file PlacedTrapezoid.cpp
/// \author Guilherme Lima (lima at fnal dot gov)

#include "VecGeom/volumes/PlacedTrapezoid.h"
#include "VecGeom/volumes/SpecializedTrapezoid.h"

#include <cstdio>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedTrapezoidT<MemSpace::native>::PrintType() const { printf("PlacedTrapezoidT<MemSpace::native>"); }

void PlacedTrapezoidT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedTrapezoidT<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedTrapezoidT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleTrapezoid(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedTrapezoid)
#endif

} // End namespace vecgeom
