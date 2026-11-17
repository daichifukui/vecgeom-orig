#ifndef VECGEOM_VOLUMES_SPECIALIZEDPLACEDSEXTRU_H_
#define VECGEOM_VOLUMES_SPECIALIZEDPLACEDSEXTRU_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/SExtruImplementation.h"
#include "VecGeom/volumes/PlacedSExtru.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedSExtruT = SpecializedVolImplHelperT<M, SExtruImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedSExtru)

template <MemSpace M>
using SimpleSExtruT = SpecializedSExtruT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleSExtru)
} // namespace vecgeom

#endif
