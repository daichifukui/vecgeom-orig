/// @file SpecializedExtruded.h
/// @author mihaela.gheata@cern.ch

#ifndef VECGEOM_VOLUMES_SPECIALIZEDEXTRUDED_H_
#define VECGEOM_VOLUMES_SPECIALIZEDEXTRUDED_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/ExtrudedImplementation.h"
#include "VecGeom/volumes/PlacedExtruded.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedExtrudedT = SpecializedVolImplHelperT<M, ExtrudedImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedExtruded)

template <MemSpace M>
using SimpleExtrudedT = SpecializedExtrudedT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleExtruded)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDEXTRUDED_H_
