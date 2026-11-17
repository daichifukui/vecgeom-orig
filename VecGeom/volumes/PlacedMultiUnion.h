/// @file PlacedMultiUnion.h
/// @author mihaela.gheata@cern.ch

#ifndef VECGEOM_VOLUMES_PLACEDMULTIUNION_H_
#define VECGEOM_VOLUMES_PLACEDMULTIUNION_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/UnplacedMultiUnion.h"
#include "VecGeom/volumes/kernel/MultiUnionImplementation.h"
#include "VecGeom/volumes/PlacedVolImplHelper.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

} // namespace VECGEOM_IMPL_NAMESPACE

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class PlacedMultiUnionT<MemSpace::native> : public PlacedVolumeImplHelper<UnplacedMultiUnion, VPlacedVolume> {
  using Base = PlacedVolumeImplHelper<UnplacedMultiUnion, VPlacedVolume>;

public:
#ifndef VECCORE_CUDA
  // constructor inheritance;
  using Base::Base;
  PlacedMultiUnionT(char const *const label, LogicalVolume const *const logicalVolume,
                    Transformation3D const *const transformation)
      : Base(label, logicalVolume, transformation)
  {
  }

  PlacedMultiUnionT(LogicalVolume const *const logicalVolume, Transformation3D const *const transformation)
      : PlacedMultiUnionT("", logicalVolume, transformation)
  {
  }
#else
  __device__ PlacedMultiUnionT(LogicalVolume const *const logicalVolume, Transformation3D const *const transformation,
                               const int id, const int copy_no, const int child_id)
      : Base(logicalVolume, transformation, id, copy_no, child_id)
  {
  }
#endif

  VECCORE_ATT_HOST_DEVICE
  virtual ~PlacedMultiUnionT() {}

  VECCORE_ATT_HOST_DEVICE
  virtual void PrintType() const override;
  virtual void PrintType(std::ostream &os) const override;

  VECCORE_ATT_HOST_DEVICE
  UnplacedMultiUnion const *GetUnplacedVolume() const
  {
    return static_cast<UnplacedMultiUnion const *>(GetLogicalVolume()->GetUnplacedVolume());
  }

#ifndef VECCORE_CUDA
  /** @brief Memory size in bytes */
  VECGEOM_FORCE_INLINE
  virtual int MemorySize() const override { return sizeof(*this); }

  virtual VPlacedVolume const *ConvertToUnspecialized() const override;

#ifdef VECGEOM_ROOT
  /// Export as ordinary ROOT Boolean unions, preserving component transforms.
  /// @return Composite shape, or null for an empty union or unsupported component.
  virtual TGeoShape const *ConvertToRoot() const override;
#endif
#ifdef VECGEOM_GEANT4
  G4VSolid const *ConvertToGeant4() const override;
#endif
#endif // VECCORE_CUDA
};
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_PLACEDMULTIUNION_H_
