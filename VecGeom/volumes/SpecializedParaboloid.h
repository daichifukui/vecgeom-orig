// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// Declaration of the specialized paraboloid volume.
/// @file volumes/SpecializedParaboloid.h
/// @author Marilena Bandieramonte

#ifndef VECGEOM_VOLUMES_SPECIALIZEDPARABOLOID_H_
#define VECGEOM_VOLUMES_SPECIALIZEDPARABOLOID_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/ParaboloidImplementation.h"
#include "VecGeom/volumes/PlacedParaboloid.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedParaboloid.h"

#include <stdio.h>

namespace vecgeom {

template <MemSpace M>
using SpecializedParaboloidT = SpecializedVolImplHelperT<M, ParaboloidImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedParaboloid)

template <MemSpace M>
using SimpleParaboloidT = SpecializedParaboloidT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleParaboloid)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDPARABOLOID_H_
