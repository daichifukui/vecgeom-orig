// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// \file source/PlacedOrb.cpp
/// \author Raman Sehgal

#include "VecGeom/volumes/PlacedOrb.h"
#include "VecGeom/volumes/SpecializedOrb.h"
#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedOrbT<MemSpace::native>::PrintType() const { printf("PlacedOrbT<MemSpace::native>"); }

void PlacedOrbT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedOrbT<MemSpace::native>"; }

#ifndef VECCORE_CUDA
VPlacedVolume const *PlacedOrbT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleOrb(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}
#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedOrb)

#endif // VECCORE_CUDA

} // End namespace vecgeom
