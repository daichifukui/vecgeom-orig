/*
 * PlacedPolycone.cpp
 *
 *  Created on: Dec 9, 2014
 *      Author: swenzel
 */

#include "VecGeom/volumes/SpecializedPolycone.h"
#include <iostream>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedPolyconeT<MemSpace::native>::PrintType() const { printf("PlacedPolyconeT<MemSpace::native>"); }

void PlacedPolyconeT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedPolyconeT<MemSpace::native>"; }

#ifndef VECCORE_CUDA
VPlacedVolume const *PlacedPolyconeT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimplePolycone(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif // ! VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedPolycone, ConeTypes::UniversalCone)

#ifndef VECGEOM_NO_SPECIALIZATION
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedPolycone, ConeTypes::HollowCone)
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedPolycone, ConeTypes::HollowConeWithSmallerThanPiSector)
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedPolycone, ConeTypes::HollowConeWithBiggerThanPiSector)
VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedPolycone, ConeTypes::HollowConeWithPiSector)
#endif

#endif // VECCORE_CUDA

} // namespace vecgeom
