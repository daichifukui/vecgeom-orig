/// @file SpecializedMultiUnion.h
/// @author mihaela.gheata@cern.ch

#ifndef VECGEOM_VOLUMES_SPECIALIZEDMULTIUNION_H_
#define VECGEOM_VOLUMES_SPECIALIZEDMULTIUNION_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/MultiUnionImplementation.h"
#include "VecGeom/volumes/PlacedMultiUnion.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedMultiUnionT = SpecializedVolImplHelperT<M, MultiUnionImplementationT<M>>;
VECGEOM_MEMSPACE_ALIASES(SpecializedMultiUnion)

template <MemSpace M>
using SimpleMultiUnionT = SpecializedMultiUnionT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleMultiUnion)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDMULTIUNION_H_
