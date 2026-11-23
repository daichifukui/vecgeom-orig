/// \file SpecializedScaledShape.h
/// \author Mihaela Gheata (mihaela.gheata@cern.ch)

#ifndef VECGEOM_VOLUMES_SPECIALIZEDSCALEDSHAPE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDSCALEDSHAPE_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/kernel/ScaledShapeImplementation.h"
#include "VecGeom/volumes/PlacedScaledShape.h"
#include "VecGeom/volumes/UnplacedScaledShape.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M>
using SpecializedScaledShapeT = SpecializedVolImplHelperT<M, ScaledShapeImplementationT<M>>;
VECGEOM_MEMSPACE_ALIASES(SpecializedScaledShape)

template <MemSpace M>
using SimpleScaledShapeT = SpecializedScaledShapeT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleScaledShape)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDSCALEDSHAPE_H_
