/// @file SpecializedGenericPolycone.h
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_SPECIALIZEDGENERICPOLYCONE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDGENERICPOLYCONE_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/GenericPolyconeImplementation.h"
#include "VecGeom/volumes/PlacedGenericPolycone.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedGenericPolycone.h"

#include <stdio.h>

namespace vecgeom {

template <MemSpace M>
using SpecializedGenericPolyconeT = SpecializedVolImplHelperT<M, GenericPolyconeImplementation>;
VECGEOM_MEMSPACE_ALIASES(SpecializedGenericPolycone)

template <MemSpace M>
using SimpleGenericPolyconeT = SpecializedGenericPolyconeT<M>;
VECGEOM_MEMSPACE_ALIASES(SimpleGenericPolycone)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDGENERICPOLYCONE_H_
