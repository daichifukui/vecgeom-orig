/// \file PlacedTorus2.cpp
#include "VecGeom/volumes/PlacedTorus2.h"
#include "VecGeom/volumes/Torus2.h"
#include "VecGeom/volumes/SpecializedTorus2.h"

#ifdef VECGEOM_ROOT
#include <TGeoTorus.h>
#endif

#ifdef VECGEOM_GEANT4
#include <G4Torus.hh>
#endif

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedTorus2T<MemSpace::native>::PrintType() const { printf("PlacedTorus2T<MemSpace::native>"); }

void PlacedTorus2T<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedTorus2T<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedTorus2T<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleTorus2(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_ROOT
TGeoShape const *PlacedTorus2T<MemSpace::native>::ConvertToRoot() const
{
  const UnplacedTorus2 &ut = *(static_cast<UnplacedTorus2 const *>(GetUnplacedVolume()));
  return new TGeoTorus(GetLabel().c_str(), ut.rtor(), ut.rmin(), ut.rmax(), ut.sphi() * kRadToDeg,
                       ut.dphi() * kRadToDeg);
}
#endif

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedTorus2T<MemSpace::native>::ConvertToGeant4() const
{
  const UnplacedTorus2 &ut = *(static_cast<UnplacedTorus2 const *>(GetUnplacedVolume()));
  return new G4Torus(GetLabel().c_str(), ut.rmin(), ut.rmax(), ut.rtor(), ut.sphi(), ut.dphi());
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedTorus2)

#endif

} // namespace vecgeom
