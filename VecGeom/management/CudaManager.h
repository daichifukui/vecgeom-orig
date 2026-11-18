/// \file CudaManager.h
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch); Sandro Wenzel(sandro.wenzel@cern.ch)

#ifndef VECGEOM_MANAGEMENT_CUDAMANAGER_H_
#define VECGEOM_MANAGEMENT_CUDAMANAGER_H_

#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/management/DeviceGlobals.h"

#include "VecGeom/base/Vector.h"
#include "VecGeom/volumes/Box.h"

#ifdef VECGEOM_CUDA_INTERFACE
#include "VecGeom/backend/cuda/Interface.h"
#endif

#include <cstddef>
#include <list>
#include <map>
#include <set>
#include <vector>

// Compile for vecgeom namespace to work as interface
namespace vecgeom {

class DeviceImage;
struct ShellLayout;
struct ShellRecord;

// Defined in CudaManager.cu
void CudaManagerPrintGeometry(VPlacedVolumeT<MemSpace::device> const *const world);
void InitDeviceCompactPlacedVolBufferPtr(void *);
void InitDeviceLogicalVolumesPtr(void *);
void InitDeviceNavIndexPtr(void *gpu_ptr, int maxdepth);
/// Construct the shells of `n` records (DeviceShells.h) stored on the device
void ConstructDeviceShells(void const *records, std::size_t n);
/// Device layouts of the shell types, indexed by tag
void DeviceShellLayouts(ShellLayout *layouts);

class Transformation3D;
template <typename Type>
class Vector;
// Host-only: names the host and device volume types explicitly, also when included by device sources
class CudaManager {
  using VPlacedVolume   = VPlacedVolumeT<MemSpace::host>;
  using VUnplacedVolume = VUnplacedVolumeT<MemSpace::host>;
  using LogicalVolume   = LogicalVolumeT<MemSpace::host>;

private:
  bool synchronized_;
  int verbose_;

  using Daughter_t        = VPlacedVolume const *;
  using CudaDaughter_t    = VPlacedVolumeT<MemSpace::device> const *;
  using CudaDaughterPtr_t = DevicePtr<VPlacedVolumeT<MemSpace::device>>;

  std::set<VUnplacedVolume const *> unplaced_volumes_;
  std::set<LogicalVolume const *> logical_volumes_;
  std::set<VPlacedVolume const *> placed_volumes_;
  std::set<Transformation3D const *> transformations_;

  typedef void const *CpuAddress;
  typedef DevicePtr<char> GpuAddress;
  typedef std::map<const CpuAddress, GpuAddress> MemoryMap;
  typedef std::map<GpuAddress, CpuAddress> PlacedVolumeMemoryMap;
  typedef std::map<GpuAddress, GpuAddress> GpuMemoryMap;

  VPlacedVolume const *world_;
  DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> world_gpu_;
  DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> fPlacedVolumeBufferOnDevice;
  DevicePtr<NavIndex_t> fNavTableOnDevice;

private:
  /**
   * Contains a mapping between objects stored in host memory and pointers to
   * equivalent objects stored on the GPU. Stored GPU pointers are pointing to
   * allocated memory, but do not necessary have meaningful data stored at the
   * addresses yet.
   * \sa AllocateGeometry()
   * \sa CleanGpu()
   */
  MemoryMap memory_map_;
  GpuMemoryMap gpu_memory_map_;
  /**
   * inverse memory_map for fast GPU pointer to CPU conversion
   *
   */
  PlacedVolumeMemoryMap fGPUtoCPUmapForPlacedVolumes_;

  std::list<GpuAddress> allocated_memory_;

public:
  /**
   * Retrieve singleton instance.
   */
  static CudaManager &Instance()
  {
    static CudaManager instance;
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
   * Synchronizes the loaded geometry to the GPU by allocating space,
   * creating new objects with correct pointers, then copying them to the GPU.
   * \return Pointer to top volume on the GPU.
   */
  DevicePtr<const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> Synchronize();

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
   * Deallocates all GPU pointers stored in the memory table.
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

  // /**
  //  * Launch a CUDA kernel that will locate points in the geometry
  //  */
  // void LocatePoints(SOA3D<Precision> const &container, const int depth,
  //                   int *const output) const;

  void set_verbose(const int verbose) { verbose_ = verbose; }

  template <typename Type>
  GpuAddress Lookup(Type const *const key) const;

  template <typename Type>
  GpuAddress Lookup(DevicePtr<Type> key) const;

  DevicePtr<VUnplacedVolumeT<MemSpace::device>> LookupUnplaced(VUnplacedVolume const *const host_ptr) const;

  DevicePtr<LogicalVolumeT<MemSpace::device>> LookupLogical(LogicalVolume const *const host_ptr) const;

  DevicePtr<VPlacedVolumeT<MemSpace::device>> LookupPlaced(VPlacedVolume const *const host_ptr) const;
  VPlacedVolume const *LookupPlacedCPUPtr(const void *address);

  DevicePtr<Transformation3D> LookupTransformation(Transformation3D const *const host_ptr) const;

  DevicePtr<Vector<CudaDaughter_t>> LookupDaughters(Vector<Daughter_t> *const host_ptr) const;

  DevicePtr<CudaDaughter_t> LookupDaughterArray(Vector<Daughter_t> *const host_ptr) const;

private:
  CudaManager();
  CudaManager(CudaManager const &);
  CudaManager &operator=(CudaManager const &);

  /**
   * Recursively scans placed volumes to retrieve all unique objects
   * for copying to the GPU.
   */
  void ScanGeometry(VPlacedVolume const *const volume);

  /**
   * Allocates all objects retrieved by ScanGeometry() on the GPU, storing
   * pointers in the memory table for future reference.
   */
  void AllocateGeometry();

  /**
   * Converts object pointers to void pointers so they can be used as lookup in
   * the memory table.
   */
  template <typename Type>
  static CpuAddress ToCpuAddress(Type const *const ptr)
  {
    return static_cast<CpuAddress>(ptr);
  }

  /**
   * Helper routine allocate GPU memory for a collection of object
   */
  template <typename Coll>
  bool AllocateCollectionOnCoproc(const char *verbose_title, const Coll &data, bool isplaced = false, size_t align = 1);

  /**
   * Helper routine allocate GPU memory for placed volume objects
   */
  bool AllocatePlacedVolumesOnCoproc();

  /** Allocator method for the navigation index table */
  bool AllocateNavIndexOnCoproc();

  // template <typename TrackContainer>
  // void LocatePointsTemplate(TrackContainer const &container, const int n,
  //                           const int depth, int *const output) const;

  /// Copy all placed volumes to the device, except those built from the device image.
  void CopyPlacedVolumes() const;

  /// Device size of an object: from the device layouts for shells, from the object otherwise.
  template <typename Type>
  size_t DeviceSize(Type const *const obj) const;

  /**
   * Write logical volumes, daughter lists and the data of the other shells into a device image,
   * with a construction record per shell. Addresses of daughter lists are registered if `final`.
   */
  void BuildShellImage(DeviceImage &image, std::vector<ShellRecord> &records, bool final);

  /// Copy the device image to the GPU and construct its shells there.
  void ConstructShells();
};

// void CudaManagerLocatePoints(VPlacedVolume const *const world,
//                              SOA3D<Precision> const *const points,
//                              const int n, const int depth, int *const output);

inline auto CudaManager::LookupPlacedCPUPtr(const void *address) -> VPlacedVolume const *
{
  const VPlacedVolume *cpu_ptr =
      (const VPlacedVolume *)fGPUtoCPUmapForPlacedVolumes_[GpuAddress(const_cast<void *>(address))];
  VECGEOM_ASSERT(cpu_ptr != NULL);
  return cpu_ptr;
}
} // namespace vecgeom

#endif // VECGEOM_MANAGEMENT_CUDAMANAGER_H_
