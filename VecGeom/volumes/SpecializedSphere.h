/// @file SpecializedSphere.h
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_SPECIALIZEDSPHERE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDSPHERE_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/kernel/SphereImplementation.h"
#include "VecGeom/volumes/PlacedSphere.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedSphere.h"

#include <stdio.h>

namespace vecgeom {

template <MemSpace M>
using SpecializedSphereT = SpecializedVolImplHelperT<M, SphereImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedSphere)
template <MemSpace M>
using SimpleSphereT = SpecializedSphereT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleSphere)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDSPHERE_H_
