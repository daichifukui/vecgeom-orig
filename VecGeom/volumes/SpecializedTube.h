#ifndef VECGEOM_VOLUMES_SPECIALIZEDTUBE_H_
#define VECGEOM_VOLUMES_SPECIALIZEDTUBE_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/volumes/kernel/TubeImplementation.h"
#include "VecGeom/volumes/PlacedTube.h"
#include "VecGeom/volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {

template <MemSpace M, typename tubeTypeT>
using SpecializedTubeT = SpecializedVolImplHelperT<M, TubeImplementation<tubeTypeT>>;
VECGEOM_MEMSPACE_ALIASES_1T(SpecializedTube, )

template <MemSpace M>
using SimpleTubeT = SpecializedTubeT<M, TubeTypes::UniversalTube>;
VECGEOM_MEMSPACE_ALIASES(SimpleTube)

template <typename Type>
VECCORE_ATT_DEVICE VPlacedVolume *SUnplacedTubeT<MemSpace::native, Type>::Create(
    LogicalVolume const *const logical_volume, Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
    const int id, const int copy_no, const int child_id,
#endif
    VPlacedVolume *const placement)
{
  (void)placement;
  return new SpecializedTube<Type>(logical_volume, transformation
#ifdef VECCORE_CUDA
                                   ,
                                   id, copy_no, child_id
#endif
  );
}

} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPECIALIZEDTUBE_H_
