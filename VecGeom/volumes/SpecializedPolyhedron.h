/// \file SpecializedPolyhedron.h
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#ifndef VECGEOM_VOLUMES_SPECIALIZEDPOLYHEDRON_H_
#define VECGEOM_VOLUMES_SPECIALIZEDPOLYHEDRON_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/PolyhedronImplementation.h"
#include "VecGeom/volumes/PlacedPolyhedron.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M, Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
using SpecializedPolyhedronT = SpecializedVolImplHelperT<M, PolyhedronImplementation<innerRadiiT, phiCutoutT>>;
VECGEOM_MEMSPACE_ALIASES_2V(SpecializedPolyhedron, Polyhedron::EInnerRadii, Polyhedron::EPhiCutout)

template <MemSpace M>
using SimplePolyhedronT =
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kGeneric, Polyhedron::EPhiCutout::kGeneric>;
VECGEOM_MEMSPACE_ALIASES(SimplePolyhedron)

} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDPOLYHEDRON_H_
