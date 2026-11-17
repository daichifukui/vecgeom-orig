/// \file PlacedHype.cpp
/// \author Marilena Bandieramonte (marilena.bandieramonte@cern.ch)

#include "VecGeom/volumes/PlacedHype.h"
#include "VecGeom/volumes/SpecializedHype.h"
#include "VecGeom/volumes/Hype.h"
#include "VecGeom/base/Global.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedHypeT<MemSpace::native>::PrintType() const { printf("PlacedHypeT<MemSpace::native>"); }

void PlacedHypeT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedHypeT<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedHypeT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleHype(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif // VECGEOM_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedHype, HypeTypes::UniversalHype)

#ifndef VECGEOM_NO_SPECIALIZATION
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedHype, HypeTypes::NonHollowHype)
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedHype, HypeTypes::HollowHype)
#endif

#endif // VECCORE_CUDA
} // End namespace vecgeom
