/*
 * SpecializedGenTrap.h
 *
 *  Created on: Aug 3, 2014
 *      Author: swenzel
 */

#ifndef VECGEOM_VOLUMES_SPECIALIZEDGENTRAP_H_
#define VECGEOM_VOLUMES_SPECIALIZEDGENTRAP_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/kernel/GenTrapImplementation.h"
#include "VecGeom/volumes/PlacedGenTrap.h"
#include "VecGeom/volumes/UnplacedGenTrap.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

#include <stdio.h>

namespace vecgeom {

template <MemSpace M>
using SpecializedGenTrapT = SpecializedVolImplHelperT<M, GenTrapImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedGenTrap)

template <MemSpace M>
using SimpleGenTrapT = SpecializedGenTrapT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleGenTrap)
} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_SPECIALIZEDGENTRAP_H_ */
