// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// @file source/PlacedEllipticalTube.cpp
/// @author Raman Sehgal, Evgueni Tcherniaev

#include "VecGeom/volumes/PlacedEllipticalTube.h"
#include "VecGeom/volumes/SpecializedEllipticalTube.h"
#ifdef VECGEOM_ROOT
#include <TGeoEltu.h>
#endif
#ifdef VECGEOM_GEANT4
#include <G4EllipticalTube.hh>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedEllipticalTubeT<MemSpace::native>::PrintType() const { printf("PlacedEllipticalTubeT<MemSpace::native>"); }

void PlacedEllipticalTubeT<MemSpace::native>::PrintType(std::ostream &s) const
{
  s << "PlacedEllipticalTubeT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedEllipticalTubeT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleEllipticalTube(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_ROOT
TGeoShape const *PlacedEllipticalTubeT<MemSpace::native>::ConvertToRoot() const
{
  return new TGeoEltu(GetLabel().c_str(), GetDx(), GetDy(), GetDz());
}
#endif

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedEllipticalTubeT<MemSpace::native>::ConvertToGeant4() const
{
  return new G4EllipticalTube("", GetDx(), GetDy(), GetDz());
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedEllipticalTube)

#endif // VECCORE_CUDA

} // namespace vecgeom
