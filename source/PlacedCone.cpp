/*
 * PlacedCone.cpp
 *
 *  Created on: Jun 13, 2014
 *      Author: swenzel
 */

#include "VecGeom/volumes/PlacedCone.h"
#include "VecGeom/volumes/Cone.h"
#include "VecGeom/volumes/SpecializedCone.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedConeT<MemSpace::native>::PrintType() const { printf("PlacedConeT<MemSpace::native>"); }

void PlacedConeT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedConeT<MemSpace::native>"; }

#ifndef VECCORE_CUDA
VPlacedVolume const *PlacedConeT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleCone(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#endif

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC_3(SpecializedCone, ConeTypes::UniversalCone)

#endif // VECCORE_CUDA

} // End namespace vecgeom
