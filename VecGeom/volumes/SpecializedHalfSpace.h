/// @file SpecializedHalfSpace.h
/// @brief Specialized placed-volume alias for half-space navigation.

#ifndef VECGEOM_VOLUMES_SPECIALIZEDHALFSPACE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDHALFSPACE_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/PlacedHalfSpace.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedHalfSpace.h"
#include "VecGeom/volumes/kernel/HalfSpaceImplementation.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedHalfSpaceT = SpecializedVolImplHelperT<M, HalfSpaceImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedHalfSpace)
template <MemSpace M>
using SimpleHalfSpaceT = SpecializedHalfSpaceT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleHalfSpace)

} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDHALFSPACE_H_
