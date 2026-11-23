#ifndef VECGEOM_VOLUMES_SPECIALIZEDBOOLEAN_H
#define VECGEOM_VOLUMES_SPECIALIZEDBOOLEAN_H

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/BooleanImplementation.h"
#include "VecGeom/volumes/UnplacedBooleanVolume.h"
#include "VecGeom/volumes/PlacedBooleanVolume.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M, BooleanOperation boolOp>
using SpecializedBooleanVolumeT = SpecializedVolImplHelperT<M, BooleanImplementationT<M, boolOp>>;
VECGEOM_MEMSPACE_ALIASES_1V(SpecializedBooleanVolume, BooleanOperation)

template <MemSpace M>
using GenericPlacedUnionVolumeT = SpecializedBooleanVolumeT<M, kUnion>;
VECGEOM_MEMSPACE_ALIASES(GenericPlacedUnionVolume)
template <MemSpace M>
using GenericPlacedIntersectionVolumeT = SpecializedBooleanVolumeT<M, kIntersection>;
VECGEOM_MEMSPACE_ALIASES(GenericPlacedIntersectionVolume)
template <MemSpace M>
using GenericPlacedSubtractionVolumeT = SpecializedBooleanVolumeT<M, kSubtraction>;
VECGEOM_MEMSPACE_ALIASES(GenericPlacedSubtractionVolume)

template <MemSpace M>
using GenericUnionVolumeT = SpecializedBooleanVolumeT<M, kUnion>;
VECGEOM_MEMSPACE_ALIASES(GenericUnionVolume)
template <MemSpace M>
using GenericIntersectionVolumeT = SpecializedBooleanVolumeT<M, kIntersection>;
VECGEOM_MEMSPACE_ALIASES(GenericIntersectionVolume)
template <MemSpace M>
using GenericSubtractionVolumeT = SpecializedBooleanVolumeT<M, kSubtraction>;
VECGEOM_MEMSPACE_ALIASES(GenericSubtractionVolume)

} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDBOOLEAN_H
