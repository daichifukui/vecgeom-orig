/// \file PlacedBox.cpp
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "VecGeom/volumes/PlacedBox.h"
#include "VecGeom/volumes/SpecializedBox.h"
#ifdef VECGEOM_ROOT
#include <TGeoBBox.h>
#endif
#ifdef VECGEOM_GEANT4
#include <G4Box.hh>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedBoxT<MemSpace::native>::PrintType() const { printf("PlacedBoxT<MemSpace::native>"); }

void PlacedBoxT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedBoxT<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedBoxT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleBox(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_ROOT
TGeoShape const *PlacedBoxT<MemSpace::native>::ConvertToRoot() const
{
  return new TGeoBBox(GetLabel().c_str(), x(), y(), z());
}
#endif

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedBoxT<MemSpace::native>::ConvertToGeant4() const { return new G4Box("", x(), y(), z()); }
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedBox)

#endif // VECCORE_CUDA

} // End namespace vecgeom
