// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// @file source/PlacedParaboloid.cpp
/// @author Marilena Bandieramonte

#include "VecGeom/volumes/PlacedParaboloid.h"
#include "VecGeom/volumes/SpecializedParaboloid.h"
#ifdef VECGEOM_ROOT
#include <TGeoParaboloid.h>
#endif
#ifdef VECGEOM_GEANT4
#include <G4Paraboloid.hh>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedParaboloidT<MemSpace::native>::PrintType() const { printf("PlacedParaboloidT<MemSpace::native>"); }

void PlacedParaboloidT<MemSpace::native>::PrintType(std::ostream &s) const
{
  s << "PlacedParaboloidT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedParaboloidT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleParaboloid(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_ROOT
TGeoShape const *PlacedParaboloidT<MemSpace::native>::ConvertToRoot() const
{
  return new TGeoParaboloid(GetLabel().c_str(), GetRlo(), GetRhi(), GetDz());
}
#endif

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedParaboloidT<MemSpace::native>::ConvertToGeant4() const
{
  return new G4Paraboloid(GetLabel(), GetDz(), GetRlo(), GetRhi());
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedParaboloid)

#endif // VECCORE_CUDA

} // End namespace vecgeom
