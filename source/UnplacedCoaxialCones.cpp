/// @file UnplacedCoaxialCones.cpp
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#include "VecGeom/volumes/EllipticUtilities.h"
#include "VecGeom/volumes/UnplacedCoaxialCones.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/volumes/SpecializedCoaxialCones.h"
#include "VecGeom/base/RNG.h"
#include <stdio.h>
#include <cmath>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void UnplacedCoaxialConesT<MemSpace::native>::Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const {}

std::ostream &UnplacedCoaxialConesT<MemSpace::native>::StreamInfo(std::ostream &os) const
{
  int oldprc = os.precision(16);
  os << "-----------------------------------------------------------\n"
     //  << "     *** Dump for solid - " << GetName() << " ***\n"
     //  << "     ===================================================\n"

     << " Solid type: CoaxialCones\n"
     << " Parameters: \n"

     << "-----------------------------------------------------------\n";
  os.precision(oldprc);

  return os;
}

VECCORE_ATT_HOST_DEVICE
void UnplacedCoaxialConesT<MemSpace::native>::Print() const { printf("CoaxialCones"); }

void UnplacedCoaxialConesT<MemSpace::native>::Print(std::ostream &os) const { os << "CoaxialCones"; }

#ifndef VECCORE_CUDA
VPlacedVolume *UnplacedCoaxialConesT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                               Transformation3D const *const transformation,
                                                               VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedCoaxialCones(logical_volume, transformation);
    return placement;
  }
  return new SpecializedCoaxialCones(logical_volume, transformation);
}

VPlacedVolume *UnplacedCoaxialConesT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                          Transformation3D const *const transformation,
                                                                          VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedCoaxialConesT<MemSpace::native>>(volume, transformation,
                                                                                        placement);
}
#else

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedCoaxialConesT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                               Transformation3D const *const transformation,
                                                               const int id, const int copy_no, const int child_id,
                                                               VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedCoaxialCones(logical_volume, transformation, id, copy_no, child_id);
    return placement;
  }
  return new SpecializedCoaxialCones(logical_volume, transformation, id, copy_no, child_id);
}

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedCoaxialConesT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                          Transformation3D const *const transformation,
                                                                          const int id, const int copy_no,
                                                                          const int child_id,
                                                                          VPlacedVolume *const placement) const
{
  return VolumeFactory::CreateByTransformation<UnplacedCoaxialConesT<MemSpace::native>>(volume, transformation, id,
                                                                                        copy_no, child_id, placement);
}

#endif

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
