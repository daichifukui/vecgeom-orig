#ifndef VECGEOM_VOLUMES_SPECIALIZEDCUTTUBE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDCUTTUBE_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/CutTubeImplementation.h"
#include "VecGeom/volumes/PlacedCutTube.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedCutTube.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedCutTubeT = SpecializedVolImplHelperT<M, CutTubeImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedCutTube)

template <MemSpace M>
using SimpleCutTubeT = SpecializedCutTubeT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleCutTube)
} // namespace vecgeom

#endif
