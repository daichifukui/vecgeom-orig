#ifndef VECGEOM_VOLUMES_PLACEDTBOOLEAN_H_
#define VECGEOM_VOLUMES_PLACEDTBOOLEAN_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/kernel/BooleanImplementation.h"
#include "VecGeom/volumes/PlacedVolImplHelper.h"
#include "VecGeom/volumes/UnplacedBooleanVolume.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

} // namespace VECGEOM_IMPL_NAMESPACE
// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <BooleanOperation Op>
class PlacedBooleanVolumeT<MemSpace::native, Op>
    : public PlacedVolumeImplHelper<UnplacedBooleanVolume<Op>, VPlacedVolume> {

  using Base          = PlacedVolumeImplHelper<UnplacedBooleanVolume<Op>, VPlacedVolume>;
  using UnplacedVol_t = UnplacedBooleanVolume<Op>;

public:
  using Base::GetLogicalVolume;
#ifndef VECCORE_CUDA
  using Base::Base;
  using Base::Inside;
  PlacedBooleanVolumeT(char const *const label, LogicalVolume const *const logicalVolume,
                       Transformation3D const *const transformation)
      : Base(label, logicalVolume, transformation)
  {
  }

  PlacedBooleanVolumeT(LogicalVolume const *const logicalVolume, Transformation3D const *const transformation)
      : PlacedBooleanVolumeT("", logicalVolume, transformation)
  {
  }
#else
  VECCORE_ATT_DEVICE PlacedBooleanVolumeT(LogicalVolume const *const logicalVolume,
                                          Transformation3D const *const transformation, const int id, const int copy_no,
                                          const int child_id)
      : Base(logicalVolume, transformation, id, copy_no, child_id)
  {
  }
#endif

  VECCORE_ATT_HOST_DEVICE
  virtual ~PlacedBooleanVolumeT() {}

  VECCORE_ATT_HOST_DEVICE
  UnplacedVol_t const *GetUnplacedVolume() const
  {
    return static_cast<UnplacedVol_t const *>(GetLogicalVolume()->GetUnplacedVolume());
  }

  VECCORE_ATT_HOST_DEVICE
  virtual void PrintType() const override;
  virtual void PrintType(std::ostream &) const override;

  // CUDA specific
  virtual int MemorySize() const override { return sizeof(*this); }

  // Comparison specific

#ifndef VECCORE_CUDA
  virtual VPlacedVolume const *ConvertToUnspecialized() const override { return this; }
#ifdef VECGEOM_ROOT
  virtual TGeoShape const *ConvertToRoot() const override;
#endif
#ifdef VECGEOM_GEANT4
  virtual G4VSolid const *ConvertToGeant4() const override;
#endif
#endif // VECGEOM_CUDA

}; // end class declaration
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_PLACEDTBOOLEAN_H_
