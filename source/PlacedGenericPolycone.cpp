/// @file PlacedGenericPolycone.cpp
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#include "VecGeom/volumes/PlacedGenericPolycone.h"
#include "VecGeom/volumes/SpecializedGenericPolycone.h"
#ifdef VECGEOM_GEANT4
#include <G4GenericPolycone.hh>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedGenericPolyconeT<MemSpace::native>::PrintType() const { printf("PlacedGenericPolyconeT<MemSpace::native>"); }

void PlacedGenericPolyconeT<MemSpace::native>::PrintType(std::ostream &s) const
{
  s << "PlacedGenericPolyconeT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedGenericPolyconeT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleGenericPolycone(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedGenericPolyconeT<MemSpace::native>::ConvertToGeant4() const
{
  // Return the Geant4 GenericPolycone object
  return new G4GenericPolycone("", GetSPhi(), GetDPhi(), GetNumRz(), &GetR()[0], &GetZ()[0]);
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedGenericPolycone)

#endif // VECCORE_CUDA

} // namespace vecgeom
