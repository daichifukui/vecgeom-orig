/// @file: SpecializedTrapezoid.h
/// @author Guilherme Lima (lima@fnal.gov)
//
//  2016-07-22 Guilherme Lima  Created
//

#ifndef VECGEOM_VOLUMES_SPECIALIZEDTRAPEZOID_H_
#define VECGEOM_VOLUMES_SPECIALIZEDTRAPEZOID_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/TrapezoidImplementation.h"
#include "VecGeom/volumes/PlacedTrapezoid.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedTrapezoid.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedTrapezoidT = SpecializedVolImplHelperT<M, TrapezoidImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedTrapezoid)

template <MemSpace M>
using SimpleTrapezoidT = SpecializedTrapezoidT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleTrapezoid)

} // namespace vecgeom

#endif
