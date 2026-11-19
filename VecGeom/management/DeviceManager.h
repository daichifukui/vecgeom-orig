/// \file DeviceManager.h
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch); Sandro Wenzel(sandro.wenzel@cern.ch)

#ifndef VECGEOM_MANAGEMENT_DEVICEMANAGER_H_
#define VECGEOM_MANAGEMENT_DEVICEMANAGER_H_

#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/management/DeviceGlobals.h"

#include "VecGeom/base/Vector.h"
#include "VecGeom/volumes/Box.h"

#ifdef VECGEOM_DEVICE_INTERFACE
#include "VecGeom/backend/cuda/Interface.h"
#endif

#include <cstddef>
#include <list>
#include <set>
#include <unordered_map>
#include <vector>

// Compile for vecgeom namespace to work as interface
namespace vecgeom {

class DeviceImage;
struct ShellLayout;
struct ShellRecord;

// Defined in DeviceManager.cu
void DeviceManagerPrintGeometry(VPlacedVolumeT<MemSpace::device> const *const world);
void InitDeviceCompactPlacedVolBufferPtr(void *);
void InitDeviceLogicalVolumesPtr(void *);
void InitDeviceNavIndexPtr(void *gpu_ptr, int maxdepth);
/// Construct the shells of `n` records (DeviceShells.h) stored on the device
void ConstructDeviceShells(void const *records, std::size_t n);
/// Device layouts of the shell types, indexed by tag
void DeviceShellLayouts(ShellLayout *layouts);
/// Transfer the surface model SurfData<Real_t> (VECGEOM_USE_SURF builds)
template <typename Real_t>
void TransferDeviceSurfaceModel();
/// Release the device surface model SurfData<Real_t> (VECGEOM_USE_SURF builds)
template <typename Real_t>
void CleanDeviceSurfaceModel();

/// Parts of the host model that DeviceManager::Synchronize() puts on the device; CleanGpu() releases all of them.
struct DeviceSyncOptions {
  enum class Surfaces { kNone, kFloat, kDouble };
  bool fVolumes      = true;            ///< Volumes and solids; otherwise only the navigation index table
  bool fBVH          = false;           ///< BVHManager hierarchies, after BVHManager::Init(); needs fVolumes
  Surfaces fSurfaces = Surfaces::kNone; ///< Surface model (VECGEOM_USE_SURF), after BrepHelper<Real_t>::Convert()

  bool operator==(DeviceSyncOptions const &other) const
  {
    return fVolumes == other.fVolumes && fBVH == other.fBVH && fSurfaces == other.fSurfaces;
  }
};

class Transformation3D;
template <typename Type>
class Vector;
// Host-only: names the host and device volume types explicitly, also when included by device sources
class DeviceManager {
  using VPlacedVolume   = VPlacedVolumeT<MemSpace::host>;
  using VUnplacedVolume = VUnplacedVolumeT<MemSpace::host>;
  using LogicalVolume   = LogicalVolumeT<MemSpace::host>;

private:
  bool synchronized_;
  int verbose_;
  DeviceSyncOptions fSynced; ///< Parts on the device when synchronized_
  DeviceSyncOptions::Surfaces fSurfacesOnDevice = DeviceSyncOptions::Surfaces::kNone;

  using Daughter_t = VPlacedVolume const *;

  std::set<VUnplacedVolume const *> unplaced_volumes_;
  std::set<LogicalVolume const *> logical_volumes_;
  std::set<VPlacedVolume const *> placed_volumes_;
  std::set<Transformation3D const *> transformations_;

  typedef DevicePtr<char> GpuAddress;

  VPlacedVolume const *world_;
  DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> world_gpu_;
  DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> fPlacedVolumeBufferOnDevice;
  DevicePtr<NavIndex_t> fNavTableOnDevice;

private:
  /// Device geometry arena: the logical volume array, the placed volume buffer, the unplaced volumes, then the
  /// image data (DeviceImage.h). Laid out on the host; offsets are relative to fArena.
  char *fArena           = nullptr;
  std::size_t fLogicalAt = 0; ///< Offset of the logical volume array, indexed by id
  std::size_t fPlacedAt  = 0; ///< Offset of the placed volume buffer, in the order of the host compact buffer
  std::size_t fNumPlaced = 0; ///< Placed volume slots
  /// Arena offsets of the logical and unplaced volumes (placed volumes are found by their buffer index)
  std::unordered_map<void const *, std::size_t> fOffsets;

  std::list<GpuAddress> allocated_memory_;

public:
  /**
   * Retrieve singleton instance.
   */
  static DeviceManager &Instance()
  {
    static DeviceManager instance;
    return instance;
  }

  VPlacedVolume const *world() const;

  vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> const *world_gpu() const;

  /**
   * Stages a new geometry to be copied to the GPU.
   */
  void LoadGeometry(VPlacedVolume const *const volume);

  void LoadGeometry();

  /**
   * Puts the parts of the host model selected by `options` on the device, after releasing the previous ones.
   * The volumes go into one arena: written as a device image (DeviceImage.h) at their final addresses, copied, and
   * constructed there (DeviceShells.h). Without a loaded geometry, the GeoManager world is loaded.
   * \return Pointer to the top volume on the device; null when the volumes are not synchronized.
   */
  DevicePtr<const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> Synchronize(
      DeviceSyncOptions const &options = {});

  /**
   * @brief Allocate device storage owned by this manager.
   * @param bytes Number of bytes to allocate; must be positive.
   * @return Non-owning view of storage released by `CleanGpu()`.
   */
  DevicePtr<char> AllocateDeviceBuffer(std::size_t bytes);

  /**
   * @brief Synchronizes the navigation table on the coprocessor
   */
  bool SynchronizeNavigationTable() { return AllocateNavIndexOnCoproc(); };

  /**
   * Releases all the device data of the manager: the arena, the buffers from AllocateDeviceBuffer() (the BVH
   * hierarchies among them) and the surface model.
   */
  void CleanGpu();

  /**
   * Forget the geometry (to prepare for a new call to LoadGeomtry)
   */
  void Clear();

  /**
   * Launch a CUDA kernel that recursively outputs the geometry loaded onto the
   * device.
   */
  void PrintGeometry() const;

  void set_verbose(const int verbose) { verbose_ = verbose; }

  /// Device address of a placed volume
  DevicePtr<VPlacedVolumeT<MemSpace::device>> LookupPlaced(VPlacedVolume const *const host_ptr) const;
  /// Host placed volume at a device address
  VPlacedVolume const *LookupPlacedCPUPtr(const void *address) const;

private:
  DeviceManager();
  DeviceManager(DeviceManager const &);
  DeviceManager &operator=(DeviceManager const &);

  /**
   * Recursively scans placed volumes to retrieve all unique objects
   * for copying to the GPU.
   */
  void ScanGeometry(VPlacedVolume const *const volume);

  /** Allocator method for the navigation index table */
  bool AllocateNavIndexOnCoproc();

  /// Reserve the volume slots at the start of the image and record their offsets
  void LayoutVolumes(DeviceImage &image);

  /// Device address of a geometry object
  GpuAddress Lookup(void const *host) const;

  DevicePtr<VUnplacedVolumeT<MemSpace::device>> LookupUnplaced(VUnplacedVolume const *const host_ptr) const;

  DevicePtr<LogicalVolumeT<MemSpace::device>> LookupLogical(LogicalVolume const *const host_ptr) const;

  /// Device size of an object: from the device layouts for shells, from the object otherwise.
  template <typename Type>
  size_t DeviceSize(Type const *const obj) const;

  /**
   * Write transformations, logical volumes, daughter lists and the data of the other shells into a device
   * image, with a construction record per shell.
   */
  void BuildShellImage(DeviceImage &image, std::vector<ShellRecord> &records);

  /// Lay out the arena, copy its image data to the device and construct the volumes there.
  void ConstructShells();
};
} // namespace vecgeom

#endif // VECGEOM_MANAGEMENT_DEVICEMANAGER_H_
