/*
 * SpecializedPolycone.h
 *
 *  Created on: Dec 8, 2014
 *      Author: swenzel
 */

#ifndef VECGEOM_VOLUMES_SPECIALIZEDPOLYCONE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDPOLYCONE_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/PolyconeImplementation.h"
#include "VecGeom/volumes/PlacedPolycone.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedPolycone.h"

#include <stdio.h>

namespace vecgeom {

template <MemSpace M, typename polyconeTypeT>
using SpecializedPolyconeT = SpecializedVolImplHelperT<M, PolyconeImplementation<polyconeTypeT>>;
VECGEOM_MEMSPACE_ALIASES_1T(SpecializedPolycone, )

template <MemSpace M>
using SimplePolyconeT = SpecializedPolyconeT<M, ConeTypes::UniversalCone>;
VECGEOM_MEMSPACE_ALIASES(SimplePolycone)

template <typename Type>
VECCORE_ATT_DEVICE VPlacedVolume *SUnplacedPolyconeT<MemSpace::native, Type>::Create(
    LogicalVolume const *const logical_volume, Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
    const int id, const int copy_no, const int child_id,
#endif
    VPlacedVolume *const placement)
{
  (void)placement;
  return new SpecializedPolycone<Type>(logical_volume, transformation
#ifdef VECCORE_CUDA
                                       ,
                                       id, copy_no, child_id
#endif
  );
}

} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_SPECIALIZEDPOLYCONE_H_ */
