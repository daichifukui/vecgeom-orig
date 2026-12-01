/// @file SpecializedTessellated.h
/// @author mihaela.gheata@cern.ch

#ifndef VECGEOM_VOLUMES_SPECIALIZEDTESSELLATED_H_
#define VECGEOM_VOLUMES_SPECIALIZEDTESSELLATED_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/TessellatedImplementation.h"
#include "VecGeom/volumes/PlacedTessellated.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedTessellatedT = SpecializedVolImplHelperT<M, TessellatedImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedTessellated)

template <MemSpace M>
using SimpleTessellatedT = SpecializedTessellatedT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleTessellated)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDTESSELLATED_H_
