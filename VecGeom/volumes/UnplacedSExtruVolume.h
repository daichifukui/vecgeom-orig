#ifndef VECGEOM_VOLUMES_UNPLACED_SEXTRUVOLUME_H_
#define VECGEOM_VOLUMES_UNPLACED_SEXTRUVOLUME_H_

#include "VecGeom/base/AlignedBase.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Cuda.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/PolygonalShell.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/kernel/SExtruImplementation.h"
#include "VecGeom/volumes/UnplacedVolumeImplHelper.h"

namespace vecgeom {

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class UnplacedSExtruVolumeT<MemSpace::native> : public UnplacedVolumeImplHelper<SExtruImplementation>,
                                                public AlignedBase {

private:
  PolygonalShell fPolyShell; ///< View of the data, by value
#if !VECGEOM_DEVICE_SOURCE
  PolygonalShellStore fStore; ///< Host storage behind fPolyShell; image shells view the image instead
#endif

public:
  using Kernel = SExtruImplementation;

#if !VECGEOM_DEVICE_SOURCE // host shells own their store
  UnplacedSExtruVolumeT(int nvertices, Precision *x, Precision *y, Precision lowerz, Precision upperz)
  {
    fPolyShell.Init(fStore, nvertices, x, y, lowerz, upperz);
    fGlobalConvexity = fPolyShell.fPolygon.IsConvex();
    ComputeBBox();
  }
#endif

  /// @brief Construct around polygonal shell data in a device image, as the device manager does.
  /// @details The view is copied; its arrays stay in the image.
  VECCORE_ATT_HOST_DEVICE
  explicit UnplacedSExtruVolumeT(PolygonalShell const &data) : fPolyShell(data)
  {
    fGlobalConvexity = fPolyShell.fPolygon.IsConvex();
    ComputeBBox();
  }

#if !VECGEOM_DEVICE_SOURCE // host shells own their store
  /// @brief Copy with its own polygonal shell
  UnplacedSExtruVolumeT(UnplacedSExtruVolumeT const &other)
  {
    fPolyShell.InitCopy(fStore, other.fPolyShell);
    fGlobalConvexity = other.fGlobalConvexity;
    ComputeBBox();
  }
#endif

  UnplacedSExtruVolumeT &operator=(UnplacedSExtruVolumeT const &) = delete;

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  virtual ESolidType GetType() const override { return ESolidType::sextruded; }

  VECCORE_ATT_HOST_DEVICE
  PolygonalShell const &GetStruct() const { return fPolyShell; }

  Precision Capacity() const override { return fPolyShell.fPolygon.Area() * (fPolyShell.fUpperZ - fPolyShell.fLowerZ); }

  // VECCORE_ATT_HOST_DEVICE
  Precision SurfaceArea() const override { return fPolyShell.SurfaceArea() + 2. * fPolyShell.fPolygon.Area(); }

  VECCORE_ATT_HOST_DEVICE
  void Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const override { fPolyShell.Extent(aMin, aMax); }

#ifndef VECCORE_CUDA
  /// @brief Calculate a conservative clipped extent from the simple extruded polygon shell.
  /// @param axis Mother-frame axis queried after applying `transform`.
  /// @param limits Mother-frame voxel limits used to clip the extent.
  /// @param transform Local-to-mother transform of this solid.
  /// @param[out] min Lower extent along `axis` when the clipped envelope exists.
  /// @param[out] max Upper extent along `axis` when the clipped envelope exists.
  /// @return True when the conservative polygon-shell envelope or fallback intersects `limits`.
  bool CalculateClippedExtent(Axis axis, VoxelLimits const &limits, Transformation3D const &transform, Precision &min,
                              Precision &max) const override;
#endif

  VECCORE_ATT_HOST_DEVICE
  virtual bool Normal(Vector3D<Precision> const &p, Vector3D<Precision> &normal) const override
  {
    bool valid(false);
    normal = SExtruImplementation::NormalKernel(fPolyShell, p, valid);
    return valid;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual void Print() const override;

  virtual void Print(std::ostream &os) const override;

#ifndef VECCORE_CUDA
  virtual SolidMesh *CreateMesh3D(Transformation3D const &trans, size_t nSegments) const override;
#endif

#ifndef VECCORE_CUDA
  // this is the function called from the VolumeFactory
  // this may be specific to the shape
  static VPlacedVolume *Create(LogicalVolume const *const logical_volume, Transformation3D const *const transformation,
                               VPlacedVolume *const placement = NULL);

  VPlacedVolume *SpecializedVolume(LogicalVolume const *const volume, Transformation3D const *const transformation,
                                   VPlacedVolume *const placement) const override;
#else
  VECCORE_ATT_DEVICE
  static VPlacedVolume *Create(LogicalVolume const *const logical_volume, Transformation3D const *const transformation,
                               const int id, const int copy_no, const int child_id,
                               VPlacedVolume *const placement = NULL);
  VECCORE_ATT_DEVICE VPlacedVolume *SpecializedVolume(LogicalVolume const *const volume,
                                                      Transformation3D const *const transformation, const int id,
                                                      const int copy_no, const int child_id,
                                                      VPlacedVolume *const placement) const override;

#endif
};
} // namespace vecgeom

#endif
