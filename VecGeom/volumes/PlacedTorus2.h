#ifndef VECGEOM_VOLUMES_PLACEDTORUS2_H_
#define VECGEOM_VOLUMES_PLACEDTORUS2_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/PlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedTorus2.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

} // namespace VECGEOM_IMPL_NAMESPACE

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class PlacedTorus2T<MemSpace::native> : public PlacedVolumeImplHelper<UnplacedTorus2, VPlacedVolume> {

  using Base = PlacedVolumeImplHelper<UnplacedTorus2, VPlacedVolume>;

public:
  // inherit base-class constructors
  using Base::Base;

#ifndef VECCORE_CUDA
  PlacedTorus2T(char const *const label, LogicalVolume const *const logical_volume,
                Transformation3D const *const transformation)
      : Base(label, logical_volume, transformation)
  {
  }

  PlacedTorus2T(LogicalVolume const *const logical_volume, Transformation3D const *const transformation)
      : PlacedTorus2T("", logical_volume, transformation)
  {
  }
#else
  VECCORE_ATT_DEVICE
  PlacedTorus2T(LogicalVolume const *const logical_volume, Transformation3D const *const transformation, const int id,
                const int copy_no, const int child_id)
      : Base(logical_volume, transformation, id, copy_no, child_id)
  {
  }
#endif
  VECCORE_ATT_HOST_DEVICE
  virtual ~PlacedTorus2T() {}

  VECCORE_ATT_HOST_DEVICE
  virtual void PrintType() const override;
  virtual void PrintType(std::ostream &os) const override;

#ifndef VECCORE_CUDA
  virtual VPlacedVolume const *ConvertToUnspecialized() const override;

#ifdef VECGEOM_ROOT
  virtual TGeoShape const *ConvertToRoot() const override;
#endif

#ifdef VECGEOM_GEANT4
  virtual G4VSolid const *ConvertToGeant4() const override;
#endif
#endif
};
inline namespace VECGEOM_IMPL_NAMESPACE {

////  Maybe this is needed for TorusTypes specializations
// // a placed tube knowing abouts its volume/structural specialization
// template <typename UnplacedTorus_t>
// class SIMDPlacedTorus2 : public PlacedVolumeImplHelper<UnplacedTorus_t, PlacedTorus2> {
//   using Base = PlacedVolumeImplHelper<UnplacedTorus_t, PlacedTorus2>;

// public:
//   typedef UnplacedTorus2 UnplacedShape_t;
//   using Base::Base;
// };

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_PLACEDTORUS2_H_
