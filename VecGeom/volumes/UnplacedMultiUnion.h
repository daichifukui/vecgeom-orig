#ifndef VECGEOM_VOLUMES_UNPLACEDMULTIUNION_H_
#define VECGEOM_VOLUMES_UNPLACEDMULTIUNION_H_
/**
 @brief Class representing an unplaced union of multiple placed solids, possibly overlapping.
 Implemented based on the class G4MultipleUnion
 @author mihaela.gheata@cern.ch
*/

#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/base/AlignedBase.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "MultiUnionStruct.h"
#include "VecGeom/volumes/kernel/MultiUnionImplementation.h"
#include "VecGeom/volumes/UnplacedVolumeImplHelper.h"

namespace vecgeom {

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class UnplacedMultiUnionT<MemSpace::native> : public UnplacedVolumeImplHelper<MultiUnionImplementation>,
                                              public AlignedBase {

protected:
  MultiUnionStruct fMultiUnion; ///< View of the data, by value
#if !VECGEOM_DEVICE_SOURCE
  MultiUnionStore fStore; ///< Host storage behind fMultiUnion; image shells view the image instead
#endif

public:
  // the constructor
  UnplacedMultiUnionT()
  {
    fGlobalConvexity = false;
    ComputeBBox();
  }

  /// @brief Construct around multi-union data in a device image, as the device manager does.
  /// @details The view is copied; its arrays stay in the image.
  VECCORE_ATT_HOST_DEVICE
  explicit UnplacedMultiUnionT(MultiUnionStruct const &data) : fMultiUnion(data)
  {
    fGlobalConvexity = false;
    ComputeBBox();
  }

  UnplacedMultiUnionT(UnplacedMultiUnionT const &)            = delete;
  UnplacedMultiUnionT &operator=(UnplacedMultiUnionT const &) = delete;

#if !VECGEOM_DEVICE_SOURCE // host shells own their store
  VECCORE_ATT_HOST
  VECGEOM_FORCE_INLINE
  void AddNode(VUnplacedVolume const *volume, Transformation3D const &transform)
  {
    LogicalVolume *lvol = new LogicalVolume(volume);
    VPlacedVolume *pvol = lvol->Place(new Transformation3D(transform));
    fMultiUnion.AddNode(fStore, pvol);
  }

  VECCORE_ATT_HOST
  VECGEOM_FORCE_INLINE
  void AddNode(VPlacedVolume const *volume) { fMultiUnion.AddNode(fStore, volume); }

  VECCORE_ATT_HOST
  void Close()
  {
    fMultiUnion.Close(fStore);
    ComputeBBox();
  }
#endif

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  VPlacedVolume const *GetNode(size_t i) const { return fMultiUnion.fVolumes[i]; }

  /**
   * Replace one component pointer after placed-volume storage is compacted.
   * @param i Component index.
   * @param volume Replacement placed-volume pointer.
   */
  VECCORE_ATT_HOST
  VECGEOM_FORCE_INLINE
  void SetNode(size_t i, VPlacedVolume const *volume) { fMultiUnion.fVolumes[i] = volume; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  virtual ESolidType GetType() const override { return ESolidType::multiunion; }

  VECCORE_ATT_HOST_DEVICE
  MultiUnionStruct const &GetStruct() const { return fMultiUnion; }

  VECCORE_ATT_HOST_DEVICE
  bool Normal(Vector3D<Precision> const &point, Vector3D<Precision> &normal) const override;

  Precision Capacity() const override;

  Precision SurfaceArea() const override;

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  size_t GetNumberOfSolids() const { return fMultiUnion.fVolumes.size(); }

  VECCORE_ATT_HOST_DEVICE
  void Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const override
  {
    aMin = fMultiUnion.fMinExtent;
    aMax = fMultiUnion.fMaxExtent;
  }

  Vector3D<Precision> SamplePointOnSurface() const override;

  std::string GetEntityType() const { return "MultiUnion"; }

  VECCORE_ATT_HOST_DEVICE
  virtual void Print() const override {};

  virtual void Print(std::ostream & /*os*/) const override {};

  VECCORE_ATT_DEVICE
  static VPlacedVolume *Create(LogicalVolume const *const logical_volume, Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
                               const int id, const int copy_no, const int child_id,
#endif
                               VPlacedVolume *const placement = NULL);

private:
  VECCORE_ATT_DEVICE
  virtual VPlacedVolume *SpecializedVolume(LogicalVolume const *const volume,
                                           Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
                                           const int id, const int copy_no, const int child_id,
#endif
                                           VPlacedVolume *const placement = NULL) const override;
};
// End class
} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_UNPLACEDMULTIUNION_H_ */
