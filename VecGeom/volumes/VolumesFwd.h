//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/volumes/VolumesFwd.h
//! \brief Forward declarations of volume classes templated on the memory space
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/Cuda.h"
#include "VecGeom/base/MemSpace.h"

namespace vecgeom {

#ifdef VECCORE_CUDA
namespace cxx {
#else
inline namespace cxx {
#endif
class CudaManager;
} // namespace cxx

template <MemSpace M>
class VUnplacedVolumeT;
VECGEOM_MEMSPACE_ALIASES(VUnplacedVolume)
template <MemSpace M>
class VPlacedVolumeT;
VECGEOM_MEMSPACE_ALIASES(VPlacedVolume)
template <MemSpace M>
class LogicalVolumeT;
VECGEOM_MEMSPACE_ALIASES(LogicalVolume)

template <MemSpace M>
class UnplacedBoxT;
VECGEOM_MEMSPACE_ALIASES(UnplacedBox)
template <MemSpace M>
class PlacedBoxT;
VECGEOM_MEMSPACE_ALIASES(PlacedBox)
template <MemSpace M>
class UnplacedCoaxialConesT;
VECGEOM_MEMSPACE_ALIASES(UnplacedCoaxialCones)
template <MemSpace M>
class PlacedCoaxialConesT;
VECGEOM_MEMSPACE_ALIASES(PlacedCoaxialCones)
template <MemSpace M>
class UnplacedCutTubeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedCutTube)
template <MemSpace M>
class PlacedCutTubeT;
VECGEOM_MEMSPACE_ALIASES(PlacedCutTube)
template <MemSpace M>
class UnplacedEllipsoidT;
VECGEOM_MEMSPACE_ALIASES(UnplacedEllipsoid)
template <MemSpace M>
class PlacedEllipsoidT;
VECGEOM_MEMSPACE_ALIASES(PlacedEllipsoid)
template <MemSpace M>
class UnplacedEllipticalConeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedEllipticalCone)
template <MemSpace M>
class PlacedEllipticalConeT;
VECGEOM_MEMSPACE_ALIASES(PlacedEllipticalCone)
template <MemSpace M>
class UnplacedEllipticalTubeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedEllipticalTube)
template <MemSpace M>
class PlacedEllipticalTubeT;
VECGEOM_MEMSPACE_ALIASES(PlacedEllipticalTube)
template <MemSpace M>
class UnplacedGenTrapT;
VECGEOM_MEMSPACE_ALIASES(UnplacedGenTrap)
template <MemSpace M>
class PlacedGenTrapT;
VECGEOM_MEMSPACE_ALIASES(PlacedGenTrap)
template <MemSpace M>
class UnplacedHalfSpaceT;
VECGEOM_MEMSPACE_ALIASES(UnplacedHalfSpace)
template <MemSpace M>
class PlacedHalfSpaceT;
VECGEOM_MEMSPACE_ALIASES(PlacedHalfSpace)
template <MemSpace M>
class UnplacedOrbT;
VECGEOM_MEMSPACE_ALIASES(UnplacedOrb)
template <MemSpace M>
class PlacedOrbT;
VECGEOM_MEMSPACE_ALIASES(PlacedOrb)
template <MemSpace M>
class UnplacedParaboloidT;
VECGEOM_MEMSPACE_ALIASES(UnplacedParaboloid)
template <MemSpace M>
class PlacedParaboloidT;
VECGEOM_MEMSPACE_ALIASES(PlacedParaboloid)
template <MemSpace M>
class UnplacedParallelepipedT;
VECGEOM_MEMSPACE_ALIASES(UnplacedParallelepiped)
template <MemSpace M>
class PlacedParallelepipedT;
VECGEOM_MEMSPACE_ALIASES(PlacedParallelepiped)
template <MemSpace M>
class UnplacedTessellatedT;
VECGEOM_MEMSPACE_ALIASES(UnplacedTessellated)
template <MemSpace M>
class PlacedTessellatedT;
VECGEOM_MEMSPACE_ALIASES(PlacedTessellated)
template <MemSpace M>
class UnplacedTetT;
VECGEOM_MEMSPACE_ALIASES(UnplacedTet)
template <MemSpace M>
class PlacedTetT;
VECGEOM_MEMSPACE_ALIASES(PlacedTet)
template <MemSpace M>
class UnplacedTorus2T;
VECGEOM_MEMSPACE_ALIASES(UnplacedTorus2)
template <MemSpace M>
class PlacedTorus2T;
VECGEOM_MEMSPACE_ALIASES(PlacedTorus2)
template <MemSpace M>
class UnplacedMultiUnionT;
VECGEOM_MEMSPACE_ALIASES(UnplacedMultiUnion)
template <MemSpace M>
class PlacedMultiUnionT;
VECGEOM_MEMSPACE_ALIASES(PlacedMultiUnion)
template <MemSpace M>
class UnplacedExtrudedT;
VECGEOM_MEMSPACE_ALIASES(UnplacedExtruded)
template <MemSpace M>
class PlacedExtrudedT;
VECGEOM_MEMSPACE_ALIASES(PlacedExtruded)
template <MemSpace M>
class UnplacedSphereT;
VECGEOM_MEMSPACE_ALIASES(UnplacedSphere)
template <MemSpace M>
class PlacedSphereT;
VECGEOM_MEMSPACE_ALIASES(PlacedSphere)
template <MemSpace M>
class UnplacedTrapezoidT;
VECGEOM_MEMSPACE_ALIASES(UnplacedTrapezoid)
template <MemSpace M>
class PlacedTrapezoidT;
VECGEOM_MEMSPACE_ALIASES(PlacedTrapezoid)
template <MemSpace M>
class UnplacedSExtruVolumeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedSExtruVolume)
template <MemSpace M>
class PlacedSExtruT;
VECGEOM_MEMSPACE_ALIASES(PlacedSExtru)
template <MemSpace M>
class UnplacedTubeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedTube)
template <MemSpace M>
class PlacedTubeT;
VECGEOM_MEMSPACE_ALIASES(PlacedTube)
template <MemSpace M>
class UnplacedConeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedCone)
template <MemSpace M>
class PlacedConeT;
VECGEOM_MEMSPACE_ALIASES(PlacedCone)
template <MemSpace M>
class UnplacedTrdT;
VECGEOM_MEMSPACE_ALIASES(UnplacedTrd)
template <MemSpace M>
class PlacedTrdT;
VECGEOM_MEMSPACE_ALIASES(PlacedTrd)
template <MemSpace M>
class UnplacedHypeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedHype)
template <MemSpace M>
class PlacedHypeT;
VECGEOM_MEMSPACE_ALIASES(PlacedHype)
template <MemSpace M>
class UnplacedPolyconeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedPolycone)
template <MemSpace M>
class PlacedPolyconeT;
VECGEOM_MEMSPACE_ALIASES(PlacedPolycone)
template <MemSpace M>
class UnplacedPolyhedronT;
VECGEOM_MEMSPACE_ALIASES(UnplacedPolyhedron)
template <MemSpace M>
class PlacedPolyhedronT;
VECGEOM_MEMSPACE_ALIASES(PlacedPolyhedron)
template <MemSpace M>
class UnplacedAssemblyT;
VECGEOM_MEMSPACE_ALIASES(UnplacedAssembly)
template <MemSpace M>
class PlacedAssemblyT;
VECGEOM_MEMSPACE_ALIASES(PlacedAssembly)
template <MemSpace M>
class UnplacedScaledShapeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedScaledShape)
template <MemSpace M>
class PlacedScaledShapeT;
VECGEOM_MEMSPACE_ALIASES(PlacedScaledShape)
template <MemSpace M>
class UnplacedGenericPolyconeT;
VECGEOM_MEMSPACE_ALIASES(UnplacedGenericPolycone)
template <MemSpace M>
class PlacedGenericPolyconeT;
VECGEOM_MEMSPACE_ALIASES(PlacedGenericPolycone)
// Solids specialized on a shape type, and the default shape types
namespace TubeTypes {
struct UniversalTube;
}
namespace ConeTypes {
struct UniversalCone;
}
namespace TrdTypes {
struct UniversalTrd;
}
namespace HypeTypes {
struct UniversalHype;
}
template <MemSpace M, typename TubeType = TubeTypes::UniversalTube>
class SUnplacedTubeT;
VECGEOM_MEMSPACE_ALIASES_1T(SUnplacedTube, = TubeTypes::UniversalTube)
template <MemSpace M, typename UnplacedTube_t>
class SPlacedTubeT;
VECGEOM_MEMSPACE_ALIASES_1T(SPlacedTube, )
template <MemSpace M, typename ConeType = ConeTypes::UniversalCone>
class SUnplacedConeT;
VECGEOM_MEMSPACE_ALIASES_1T(SUnplacedCone, = ConeTypes::UniversalCone)
template <MemSpace M, typename UnplacedCone_t>
class SPlacedConeT;
VECGEOM_MEMSPACE_ALIASES_1T(SPlacedCone, )
template <MemSpace M, typename TrdType = TrdTypes::UniversalTrd>
class SUnplacedTrdT;
VECGEOM_MEMSPACE_ALIASES_1T(SUnplacedTrd, = TrdTypes::UniversalTrd)
template <MemSpace M, typename UnplacedTrd_t>
class SPlacedTrdT;
VECGEOM_MEMSPACE_ALIASES_1T(SPlacedTrd, )
template <MemSpace M, typename HypeType = HypeTypes::UniversalHype>
class SUnplacedHypeT;
VECGEOM_MEMSPACE_ALIASES_1T(SUnplacedHype, = HypeTypes::UniversalHype)
template <MemSpace M, typename UnplacedHype_t>
class SPlacedHypeT;
VECGEOM_MEMSPACE_ALIASES_1T(SPlacedHype, )
template <MemSpace M, typename PolyconeType = ConeTypes::UniversalCone>
class SUnplacedPolyconeT;
VECGEOM_MEMSPACE_ALIASES_1T(SUnplacedPolycone, = ConeTypes::UniversalCone)
template <MemSpace M, typename UnplacedPolycone_t>
class SPlacedPolyconeT;
VECGEOM_MEMSPACE_ALIASES_1T(SPlacedPolycone, )

// Volumes implemented in terms of another volume
template <MemSpace M, typename UnplacedBase, typename ImplementingUnplaced>
class SUnplacedImplAsT;
VECGEOM_MEMSPACE_ALIASES_2T(SUnplacedImplAs)
template <MemSpace M, typename Unplaced>
class PlacedImplAsT;
VECGEOM_MEMSPACE_ALIASES_1T(PlacedImplAs, )

} // namespace vecgeom
