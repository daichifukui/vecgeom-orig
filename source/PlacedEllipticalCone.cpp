// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// @file source/PlacedEllipticalCone.cpp
/// @author Raman Sehgal, Evgueni Tcherniaev

#include "VecGeom/volumes/PlacedEllipticalCone.h"
#include "VecGeom/volumes/SpecializedEllipticalCone.h"

#ifdef VECGEOM_GEANT4
#include <G4EllipticalCone.hh>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedEllipticalConeT<MemSpace::native>::PrintType() const { printf("PlacedEllipticalConeT<MemSpace::native>"); }

void PlacedEllipticalConeT<MemSpace::native>::PrintType(std::ostream &s) const
{
  s << "PlacedEllipticalConeT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedEllipticalConeT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleEllipticalCone(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedEllipticalConeT<MemSpace::native>::ConvertToGeant4() const
{
  return new G4EllipticalCone("", GetSemiAxisX(), GetSemiAxisY(), GetZMax(), GetZTopCut());
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedEllipticalCone)

#endif // VECCORE_CUDA

} // namespace vecgeom
