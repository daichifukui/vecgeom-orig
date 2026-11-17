/// \file PlacedGenTrap.h
/// \author: swenzel
/// Created on: Aug 3, 2014
///  Modified and completed: mihaela.gheata@cern.ch

#ifndef VECGEOM_VOLUMES_PLACEDGENTRAP_H_
#define VECGEOM_VOLUMES_PLACEDGENTRAP_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/UnplacedGenTrap.h"
#include "VecGeom/volumes/kernel/GenTrapImplementation.h"
#include "VecGeom/volumes/PlacedVolImplHelper.h"

namespace vecgeom {
class Transformation3D;
inline namespace VECGEOM_IMPL_NAMESPACE {

} // namespace VECGEOM_IMPL_NAMESPACE

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class PlacedGenTrapT<MemSpace::native> : public PlacedVolumeImplHelper<UnplacedGenTrap, VPlacedVolume> {
  using Base = PlacedVolumeImplHelper<UnplacedGenTrap, VPlacedVolume>;

public:
#ifndef VECCORE_CUDA

  /** @brief PlacedGenTrapT constructor
   * @param label Name of the object
   * @param logicalVolume Logical volume
   * @param transformation Transformation matrix (local to mother)
   * @param halfzheight The half-height of the GenTrap
   */
  // constructor inheritance;
  using Base::Base;
  PlacedGenTrapT(char const *const label, LogicalVolume const *const logicalVolume,
                 Transformation3D const *const transformation)
      : Base(label, logicalVolume, transformation)
  {
  }

  /** @brief PlacedGenTrapT constructor
   * @param logicalVolume Logical volume
   * @param transformation Transformation matrix (local to mother)
   * @param halfzheight The half-height of the GenTrap
   */
  PlacedGenTrapT(LogicalVolume const *const logicalVolume, Transformation3D const *const transformation)
      : PlacedGenTrapT("", logicalVolume, transformation)
  {
  }

#else

  /** @brief PlacedGenTrapT device constructor
   * @param logicalVolume Logical volume
   * @param transformation Transformation matrix (local to mother)
   * @param halfzheight The half-height of the GenTrap
   */
  VECCORE_ATT_DEVICE PlacedGenTrapT(LogicalVolume const *const logicalVolume,
                                    Transformation3D const *const transformation, const int id, const int copy_no,
                                    const int child_id)
      : Base(logicalVolume, transformation, id, copy_no, child_id)
  {
  }

#endif
  /** @brief PlacedGenTrapT destructor */
  VECCORE_ATT_HOST_DEVICE
  virtual ~PlacedGenTrapT() {}

  /** @brief Getter for unplaced volume */
  VECCORE_ATT_HOST_DEVICE
  UnplacedGenTrap const *GetUnplacedVolume() const
  {
    return static_cast<UnplacedGenTrap const *>(GetLogicalVolume()->GetUnplacedVolume());
  }

  /** @brief Getter for one of the 8 vertices in Vector3D<Precision> form */
  VECCORE_ATT_HOST_DEVICE
  Vector3D<Precision> const &GetVertex(int i) const { return GetUnplacedVolume()->GetVertex(i); }

  /** @brief Getter for the half-height */
  VECCORE_ATT_HOST_DEVICE
  Precision GetDZ() const { return GetUnplacedVolume()->GetDZ(); }

  /** @brief Print type name */
  VECCORE_ATT_HOST_DEVICE
  void PrintType() const override;

  /** @brief Print type name */
  void PrintType(std::ostream &os) const override;

  // CUDA specific

  /** @brief Memory size in bytes */
  VECGEOM_FORCE_INLINE
  virtual int MemorySize() const override { return sizeof(*this); }

  // Comparison specific

#ifndef VECCORE_CUDA
  /** @brief Convert to unspecialized placement */
  virtual VPlacedVolume const *ConvertToUnspecialized() const override;
#ifdef VECGEOM_ROOT
  /** @brief Convert to ROOT shape */
  virtual TGeoShape const *ConvertToRoot() const override;
#endif
#ifdef VECGEOM_GEANT4
  /** @brief Convert to Geant4 solid */
  virtual G4VSolid const *ConvertToGeant4() const override;
#endif

#endif // VECCORE_CUDA
};
} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_PLACEDGENTRAP_H_ */
