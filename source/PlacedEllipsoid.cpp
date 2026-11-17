// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// @file source/PlacedEllipsoid.cpp
/// @author Evgueni Tcherniaev

#include "VecGeom/volumes/PlacedEllipsoid.h"
#include "VecGeom/volumes/SpecializedEllipsoid.h"

#ifdef VECGEOM_GEANT4
#include <G4Ellipsoid.hh>
#endif

#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedEllipsoidT<MemSpace::native>::PrintType() const { printf("PlacedEllipsoidT<MemSpace::native>"); }

void PlacedEllipsoidT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedEllipsoidT<MemSpace::native>"; }

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedEllipsoidT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleEllipsoid(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedEllipsoidT<MemSpace::native>::ConvertToGeant4() const
{
  return new G4Ellipsoid("", GetDx(), GetDy(), GetDz(), GetZBottomCut(), GetZTopCut());
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

VECGEOM_DEVICE_INST_PLACED_VOLUME_ALLSPEC(SpecializedEllipsoid)

#endif // VECCORE_CUDA

} // namespace vecgeom
