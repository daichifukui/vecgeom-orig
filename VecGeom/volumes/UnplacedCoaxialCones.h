/// @file UnplacedCoaxialCones.h
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_UNPLACEDCOAXIALCONES_H_
#define VECGEOM_VOLUMES_UNPLACEDCOAXIALCONES_H_

#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/base/AlignedBase.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/CoaxialConesStruct.h" // the pure CoaxialCones struct
#include "VecGeom/volumes/kernel/CoaxialConesImplementation.h"
#include "VecGeom/volumes/UnplacedVolumeImplHelper.h"

namespace vecgeom {

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class UnplacedCoaxialConesT<MemSpace::native> : public UnplacedVolumeImplHelper<CoaxialConesImplementation>,
                                                public AlignedBase {

private:
  CoaxialConesStruct<Precision> *fCoaxialCones{nullptr};
  bool fOwnsData{false}; ///< True for host-built shells; image shells only view their data

public:
  /*
   * All the required Parametric CoaxialCones Constructor
   *
   */

  UnplacedCoaxialConesT() : fCoaxialCones(new CoaxialConesStruct<Precision>), fOwnsData(true)
  {
    fGlobalConvexity = false;
    ComputeBBox();
  }

  UnplacedCoaxialConesT(unsigned int numOfCones, Precision *rmin1Vect, Precision *rmax1Vect, Precision *rmin2Vect,
                        Precision *rmax2Vect, Precision dz, Precision sphi, Precision dphi)
      : fCoaxialCones(
            new CoaxialConesStruct<Precision>(numOfCones, rmin1Vect, rmax1Vect, rmin2Vect, rmax2Vect, dz, sphi, dphi)),
        fOwnsData(true)
  {
    fGlobalConvexity = false;
    ComputeBBox();
  }

  /// @brief Construct from the coaxial cones data, as the device manager does from a device image.
  /// @details Takes over the image data: its arrays are views of the image, moved instead of copied.
  /// Construct around existing data, as the device manager does in a device image; the data is not owned
  VECCORE_ATT_HOST_DEVICE
  explicit UnplacedCoaxialConesT(CoaxialConesStruct<Precision> &data) : fCoaxialCones(&data)
  {
    fGlobalConvexity = false;
    ComputeBBox();
  }

  UnplacedCoaxialConesT(UnplacedCoaxialConesT const &)            = delete;
  UnplacedCoaxialConesT &operator=(UnplacedCoaxialConesT const &) = delete;

  VECCORE_ATT_HOST_DEVICE
  ~UnplacedCoaxialConesT()
  {
#if !VECGEOM_DEVICE_COMPILE
    if (fOwnsData) delete fCoaxialCones;
#endif
  }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  virtual ESolidType GetType() const override { return ESolidType::coaxialcones; }

  VECCORE_ATT_HOST_DEVICE
  CoaxialConesStruct<Precision> const &GetStruct() const { return *fCoaxialCones; }

  VECCORE_ATT_HOST_DEVICE
  void Extent(Vector3D<Precision> &, Vector3D<Precision> &) const override;

  Precision Capacity() const override { return fCoaxialCones->fCubicVolume; }

  Precision SurfaceArea() const override { return fCoaxialCones->fSurfaceArea; }

  VECCORE_ATT_HOST_DEVICE
  virtual bool Normal(Vector3D<Precision> const &p, Vector3D<Precision> &normal) const override
  {
    return fCoaxialCones->Normal(p, normal);
  }

  std::string GetEntityType() const { return "CoaxialCones"; }

  std::ostream &StreamInfo(std::ostream &os) const;

public:
  virtual int MemorySize() const final { return sizeof(*this); }

  VECCORE_ATT_HOST_DEVICE
  virtual void Print() const override;

  virtual void Print(std::ostream &os) const override;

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
