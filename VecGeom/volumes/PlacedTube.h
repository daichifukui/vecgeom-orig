#ifndef VECGEOM_VOLUMES_PLACEDTUBE_H_
#define VECGEOM_VOLUMES_PLACEDTUBE_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/kernel/TubeImplementation.h"
#include "VecGeom/volumes/PlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedTube.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

// the base class of all placed tubes
// exists for stronger typing reasons and to be able
// to do runtime type inference on placed volumes

} // namespace VECGEOM_IMPL_NAMESPACE

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class PlacedTubeT<MemSpace::native> : public VPlacedVolume {
  // some common functionality for all placed tubes
  // like constructors
public:
  using VPlacedVolume::VPlacedVolume;

#ifndef VECCORE_CUDA
  PlacedTubeT(char const *const label, LogicalVolume const *const logical_volume,
              Transformation3D const *const transformation)
      : VPlacedVolume(label, logical_volume, transformation)
  {
  }

  PlacedTubeT(LogicalVolume const *const logical_volume, Transformation3D const *const transformation)
      : PlacedTubeT("", logical_volume, transformation)
  {
  }
#else
  VECCORE_ATT_DEVICE PlacedTubeT(LogicalVolume const *const logical_volume,
                                 Transformation3D const *const transformation, const int id, const int copy_no,
                                 const int child_id)
      : VPlacedVolume(logical_volume, transformation, id, copy_no, child_id)
  {
  }
#endif
  VECCORE_ATT_HOST_DEVICE
  virtual ~PlacedTubeT() {}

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

// a placed tube knowing abouts its volume/structural specialization

} // namespace VECGEOM_IMPL_NAMESPACE

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <typename UnplacedTube_t>
class SPlacedTubeT<MemSpace::native, UnplacedTube_t> : public PlacedVolumeImplHelper<UnplacedTube_t, PlacedTube> {
  using Base = PlacedVolumeImplHelper<UnplacedTube_t, PlacedTube>;

public:
  typedef UnplacedTube UnplacedShape_t;
  using Base::Base;
};

inline namespace VECGEOM_IMPL_NAMESPACE {
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_PLACEDTUBE_H_
