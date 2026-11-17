/// \file SpecializedTorus2.h

#ifndef VECGEOM_VOLUMES_SPECIALIZEDTORUS2_H_
#define VECGEOM_VOLUMES_SPECIALIZEDTORUS2_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/TorusImplementation2.h"
#include "VecGeom/volumes/PlacedTorus2.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

// NOTE: we may want to specialize the torus like we do for the tube
// at the moment this is not done

template <MemSpace M>
using SpecializedTorus2T = SpecializedVolImplHelperT<M, TorusImplementation2>;
VECGEOM_MEMSPACE_ALIASES(SpecializedTorus2)

template <MemSpace M>
using SimpleTorus2T = SpecializedTorus2T<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleTorus2)

} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDTORUS2_H_
