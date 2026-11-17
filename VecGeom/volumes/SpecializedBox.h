#ifndef VECGEOM_VOLUMES_SPECIALIZEDBOX_H_
#define VECGEOM_VOLUMES_SPECIALIZEDBOX_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/BoxImplementation.h"
#include "VecGeom/volumes/PlacedBox.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedBox.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedBoxT = SpecializedVolImplHelperT<M, BoxImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedBox)

template <MemSpace M>
using SimpleBoxT = SpecializedBoxT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleBox)
} // namespace vecgeom

#endif
