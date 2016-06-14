#ifndef VECGEOM_VOLUMES_SPECIALIZEDBOX_H_
#define VECGEOM_VOLUMES_SPECIALIZEDBOX_H_

#include "base/Global.h"

#include "volumes/kernel/BoxImplementation.h"
#include "volumes/PlacedBox.h"
#include "volumes/SpecializedPlacedVolImplHelper.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

template <TranslationCode transCodeT, RotationCode rotCodeT>
using SpecializedBox = SIMDSpecializedVolImplHelper<BoxImplementation, transCodeT, rotCodeT >;

using SimpleBox = SpecializedBox<translation::kGeneric, rotation::kGeneric>;

//#ifndef VECGEOM_NVCC
template <TranslationCode trans_code, RotationCode rot_code>
VPlacedVolume* UnplacedBox::Create(
    LogicalVolume const *const logical_volume,
    Transformation3D const *const transformation,
    VPlacedVolume *const placement) {
  if (placement) {
    new(placement) SpecializedBox<trans_code, rot_code>(logical_volume,
                                                        transformation);
    return placement;
  }
  return new SpecializedBox<trans_code, rot_code>(logical_volume,
                                                  transformation);
}
//#else
//template <TranslationCode trans_code, RotationCode rot_code>
//__device__
//VPlacedVolume* UnplacedBox::Create(
//    LogicalVolume const *const logical_volume,
//    Transformation3D const *const transformation,
//    const int id, VPlacedVolume *const placement) {
//  if (placement) {
//    new(placement) SpecializedBox<trans_code, rot_code>(logical_volume,
//                                                        transformation, id);
//    return placement;
//  }
//  return new SpecializedBox<trans_code, rot_code>(logical_volume,
//                                                  transformation, id);
//}
//#endif

}} // End global namespace


#endif
