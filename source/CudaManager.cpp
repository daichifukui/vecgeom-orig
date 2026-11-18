/// \file CudaManager.cpp
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "VecGeom/management/CudaManager.h"

#include "VecGeom/base/Assert.h"
#include "VecGeom/management/DeviceImage.h"
#include "VecGeom/management/DeviceShells.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/base/Array.h"
#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/Logger.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/management/NavIndexTable.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/PlacedBooleanVolume.h"
#include "VecGeom/volumes/PlacedMultiUnion.h"
#include "VecGeom/volumes/PlacedScaledShape.h"

#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/UnplacedPolyhedron.h"
#include "VecGeom/volumes/UnplacedPolycone.h"

#include <algorithm>
#include <stdio.h>
#include <iostream>
#include <vector>
#include <set>
#include <stdexcept>
#include <string>
#include <typeindex>
#include <unordered_map>

namespace vecgeom {

CudaManager::CudaManager() : world_gpu_(), fGPUtoCPUmapForPlacedVolumes_()
{
  synchronized_ = true;
  world_        = NULL;
  verbose_      = 0;
}

VPlacedVolume const *CudaManager::world() const
{
  VECGEOM_ASSERT(world_ != nullptr);
  return world_;
}

vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> const *CudaManager::world_gpu() const
{
  // VECGEOM_ASSERT(world_gpu_ != nullptr);
  return world_gpu_;
}

namespace {
/**
 * Bulk-copy unplaced volume instances to the GPU.
 * Some of these volumes have very costly copy functions that have to allocate memory.
 * This function sorts volumes by type, and calls a specialised bulk-copy function for the slowest
 * volume types.
 */
void CopyUnplacedVolumes(
    std::vector<vecgeom::VUnplacedVolume const *> &&volumesToCopy,
    std::vector<vecgeom::DevicePtr<vecgeom::VUnplacedVolumeT<vecgeom::MemSpace::device>>> &&devPtrs)
{
  using vecgeom::VUnplacedVolume;
  VECGEOM_ASSERT(volumesToCopy.size() == devPtrs.size());

  std::unordered_map<std::type_index,
                     std::pair<std::vector<VUnplacedVolume const *>,
                               std::vector<vecgeom::DevicePtr<vecgeom::VUnplacedVolumeT<vecgeom::MemSpace::device>>>>>
      typesToCopy;
  for (auto i = 0u; i < volumesToCopy.size(); ++i) {
    auto *host_ptr = volumesToCopy[i];
    const std::type_index tidx{typeid(*host_ptr)};
    typesToCopy[tidx].first.push_back(host_ptr);
    typesToCopy[tidx].second.push_back(std::move(devPtrs[i]));
  }

  for (auto const &typeAndVolumes : typesToCopy) {
    const std::type_index &tid = typeAndVolumes.first;
    const auto &volumeData     = typeAndVolumes.second;

    if (tid == std::type_index(typeid(UnplacedPolyhedron))) {
      UnplacedPolyhedron::CopyToGpu(volumeData.first, volumeData.second);
    } else {
      for (auto i = 0u; i < volumeData.first.size(); ++i) {
        volumeData.first[i]->CopyToGpu(volumeData.second[i]);
      }
    }
  }
}

using HostShellTypes = DeviceShellTypes<MemSpace::host>;

/// Shell tag of a dynamic type; -1 for classes that copy themselves
template <class... T>
int ShellTagImpl(std::type_info const &type, TypeList<T...>)
{
  static std::unordered_map<std::type_index, int> const tags = [] {
    std::unordered_map<std::type_index, int> map;
    int i = 0;
    (map.emplace(typeid(T), i++), ...);
    return map;
  }();
  auto const it = tags.find(type);
  return it == tags.end() ? -1 : it->second;
}

int ShellTag(std::type_info const &type) { return ShellTagImpl(type, HostShellTypes{}); }

/// Device layouts of the shell types, checked against the host data the image holds
std::vector<ShellLayout> const &ShellLayouts()
{
  static std::vector<ShellLayout> const layouts = [] {
    std::vector<ShellLayout> l(HostShellTypes::kSize);
    DeviceShellLayouts(l.data());
    for (int tag = 0; tag < HostShellTypes::kSize; ++tag) {
      ForShellType(
          tag,
          [&](auto *type) {
            using T = std::remove_pointer_t<decltype(type)>;
            if (l[tag].fArgsSize != ShellArgsSize<T>())
              throw std::runtime_error(std::string("device layout of ") + typeid(T).name() +
                                       " does not match the host image");
          },
          HostShellTypes{});
    }
    return l;
  }();
  return layouts;
}

/// Alignment of the unplaced volume collection: at least 16 bytes, and that of every shell
size_t ShellAlignment()
{
  size_t align = 16;
  for (ShellLayout const &layout : ShellLayouts())
    align = std::max(align, layout.fAlign);
  return align;
}

template <class T>
unsigned int SizeFromHighestId(std::set<T const *> const &items)
{
  if (items.empty()) return 0;
  auto iter =
      std::max_element(items.begin(), items.end(), [](T const *lhs, T const *rhs) { return lhs->id() < rhs->id(); });
  return (*iter)->id() + 1;
}

} // namespace

template <typename Type>
size_t CudaManager::DeviceSize(Type const *const obj) const
{
  int const tag = ShellTag(typeid(*obj));
  return tag < 0 ? obj->DeviceSizeOf() : ShellLayouts()[tag].fSize;
}

void CudaManager::BuildShellImage(DeviceImage &image, std::vector<ShellRecord> &records, bool final)
{
  records.clear();
  auto const translate = [this](void const *host) -> void * { return host ? Lookup(host).GetPtr() : nullptr; };

  int const logicalTag = ShellTag(typeid(LogicalVolume));
  for (LogicalVolume const *lv : logical_volumes_) {
    Vector<Daughter_t> const &daughters = *lv->fDaughters;
    size_t const array                  = image.WriteArray(daughters.begin(), daughters.size(), translate);
    size_t const vector =
        image.Emplace<Vector<Daughter_t>>(static_cast<Daughter_t *>(image.Address(array)), daughters.size());
    if (final) {
      memory_map_[ToCpuAddress(lv->fDaughters)]          = GpuAddress(image.Address(vector));
      gpu_memory_map_[GpuAddress(image.Address(vector))] = GpuAddress(image.Address(array));
    }
    LogicalShellArgs const args{LookupUnplaced(lv->GetUnplacedVolume()).GetPtr(), image.Address(vector), lv->id()};
    records.push_back({logicalTag, LookupLogical(lv).GetPtr(), image.Address(image.Write(args, translate))});
  }

  for (VUnplacedVolume const *vol : unplaced_volumes_) {
    int const tag = ShellTag(typeid(*vol));
    if (tag < 0) continue;
    ForShellType(
        tag,
        [&](auto *type) {
          using T = std::remove_pointer_t<decltype(type)>;
          if constexpr (!IsLogicalShell<T> && !IsPlacedShell<T>) {
            typename T::UnplacedStruct_t const &data = static_cast<T const *>(vol)->GetStruct();
            UnplacedShellArgs const args{image.Address(image.Write(data, translate)), vol->GetBaseState()};
            records.push_back({tag, LookupUnplaced(vol).GetPtr(), image.Address(image.Write(args, translate))});
          }
        },
        HostShellTypes{});
  }

  for (VPlacedVolume const *pvol : placed_volumes_) {
    int const tag = ShellTag(typeid(*pvol));
    if (tag < 0) continue;
    PlacedShellArgs const args{LookupLogical(pvol->GetLogicalVolume()).GetPtr(),
                               LookupTransformation(pvol->GetTransformation()).GetPtr(), pvol->id(), pvol->GetCopyNo(),
                               pvol->GetChildId()};
    records.push_back({tag, LookupPlaced(pvol).GetPtr(), image.Address(image.Write(args, translate))});
  }
}

void CudaManager::ConstructShells()
{
  // Size the image with a null base, then build it at the device address of its allocation
  std::vector<ShellRecord> records;
  auto const noTranslate = [](void const *) -> void * { return nullptr; };
  DeviceImage sizing(nullptr);
  BuildShellImage(sizing, records, false);
  sizing.WriteArray(records.data(), records.size(), noTranslate);

  GpuAddress const buffer = AllocateDeviceBuffer(sizing.Size());
  DeviceImage image(buffer.GetPtr());
  BuildShellImage(image, records, true);
  size_t const recordsAt = image.WriteArray(records.data(), records.size(), noTranslate);
  VECGEOM_VALIDATE(image.Size() == sizing.Size(), << "device image size differs between passes");

  vecgeom::CopyToGpu(image.Bytes(), static_cast<char *>(buffer.GetPtr()), image.Size());
  ConstructDeviceShells(image.Address(recordsAt), records.size());
}

vecgeom::DevicePtr<const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> CudaManager::Synchronize()
{
  Stopwatch timer, overalltimer;
  overalltimer.Start();
  if (verbose_ > 0) VECGEOM_LOG(status) << "Starting synchronization to GPU";

#ifdef VECGEOM_USE_NAVINDEX
  if (NavIndexTable::Instance()->GetTableSize() == 0)
    throw std::runtime_error("VECGEOM_USE_NAVINDEX is defined but navigation index table is not built");
#endif

  // Will return null if no geometry is loaded
  if (synchronized_) return vecgeom::DevicePtr<const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>>(world_gpu_);

  CleanGpu();

  // Populate the memory map with GPU addresses

  AllocateGeometry();

  // Create new objects with pointers adjusted to point to GPU memory, then
  // copy them to the allocated memory locations on the GPU.

  if (verbose_ > 1) std::cerr << "Copying geometry to GPU..." << std::endl;

  if (verbose_ > 2) std::cerr << "\nCopying unplaced volumes...";
  timer.Start();
  {
    std::vector<VUnplacedVolume const *> volumesToCopy;
    std::vector<vecgeom::DevicePtr<vecgeom::VUnplacedVolumeT<vecgeom::MemSpace::device>>> devPtrs;
    for (VUnplacedVolume const *vol : unplaced_volumes_) {
      if (ShellTag(typeid(*vol)) >= 0) continue;
      volumesToCopy.emplace_back(vol);
      devPtrs.emplace_back(LookupUnplaced(vol));
    }
    CopyUnplacedVolumes(std::move(volumesToCopy), std::move(devPtrs));
  }
  timer.Stop();
  if (verbose_ > 2) std::cerr << " OK;\tTIME NEEDED " << timer.Elapsed() << "s \n";

  if (verbose_ > 2) std::cerr << "Copying transformations_...";
  timer.Start();
  {
    std::vector<Transformation3D const *> trafos;
    std::vector<DevicePtr<Transformation3D>> devPtrs;
    for (Transformation3D const *trafo : transformations_) {
      trafos.push_back(trafo);
      devPtrs.push_back(LookupTransformation(trafo));
    }

    Transformation3D::CopyManyToGpu(trafos, devPtrs);
  }
  timer.Stop();
  if (verbose_ > 2) std::cerr << " OK;\tTIME NEEDED " << timer.Elapsed() << "s \n";

  if (verbose_ > 2) std::cerr << "Copying placed volumes...";
  timer.Start();

  CopyPlacedVolumes();

  timer.Stop();
  if (verbose_ > 2) std::cerr << (verbose_ > 3 ? "\n\t" : " ") << "OK;\tTIME NEEDED " << timer.Elapsed() << "s \n";

  if (verbose_ > 2) std::cerr << "Constructing logical volumes and image-built volumes...";
  timer.Start();
  ConstructShells();
  timer.Stop();
  if (verbose_ > 2) std::cerr << " OK;\tTIME NEEDED " << timer.Elapsed() << "s \n";

  if (verbose_ > 2) std::cerr << "Copying bounding boxes...";
  timer.Start();
  {
    std::vector<VUnplacedVolume const *> volumes;
    std::vector<DevicePtr<VUnplacedVolumeT<MemSpace::device>>> devPtrs;
    for (VUnplacedVolume const *vol : unplaced_volumes_) {
      volumes.push_back(vol);
      devPtrs.push_back(LookupUnplaced(vol));
    }

    VUnplacedVolume::CopyBBoxesToGpu(volumes, devPtrs);
  }
  timer.Stop();
  if (verbose_ > 2) std::cerr << " OK;\tTIME NEEDED " << timer.Elapsed() << "s \n";

  synchronized_ = true;

  world_gpu_ = LookupPlaced(world_);

  overalltimer.Stop();
  if (verbose_ > 0) std::cerr << "Geometry synchronized to GPU in " << overalltimer.Elapsed() << " s.\n";

  return world_gpu_;
}

void CudaManager::LoadGeometry(VPlacedVolume const *const volume)
{

  if (world_ == volume) return;

  CleanGpu();

  logical_volumes_.clear();
  unplaced_volumes_.clear();
  placed_volumes_.clear();
  transformations_.clear();

  world_ = volume;
  ScanGeometry(volume);

  // Already set by CleanGpu(), but keep it here for good measure
  synchronized_ = false;
}

void CudaManager::LoadGeometry() { LoadGeometry(GeoManager::Instance().GetWorld()); }

void CudaManager::CleanGpu()
{

  if (allocated_memory_.empty() && memory_map_.empty() && world_gpu_ == NULL) return;

  if (verbose_ > 1) std::cerr << "Cleaning GPU...";

  for (auto i = allocated_memory_.begin(), i_end = allocated_memory_.end(); i != i_end; ++i) {
    i->Deallocate();
  }
  allocated_memory_.clear();
  memory_map_.clear();
  gpu_memory_map_.clear();

  world_gpu_    = vecgeom::DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>>();
  synchronized_ = false;

  if (verbose_ > 1) std::cerr << " OK\n";
}

DevicePtr<char> CudaManager::AllocateDeviceBuffer(std::size_t bytes)
{
  VECGEOM_ASSERT(bytes > 0);
  DevicePtr<char> buffer;
  buffer.Allocate(bytes);
  allocated_memory_.push_back(buffer);
  return buffer;
}

void CudaManager::Clear()
{
  CleanGpu();

  world_        = nullptr;
  synchronized_ = false;

  logical_volumes_.clear();
  unplaced_volumes_.clear();
  placed_volumes_.clear();
  transformations_.clear();
}

// allocates space to transfer a collection/container to the GPU
// a typical collection is a set/vector of placed volume pointers etc.
template <typename Coll>
bool CudaManager::AllocateCollectionOnCoproc(const char *verbose_title, const Coll &data, bool isforplacedvol,
                                             size_t min_align /* = 1*/)
{
  // NOTE: Code need to be enhanced to propagate the error correctly.

  if (verbose_ > 2) std::cerr << "Allocating " << verbose_title << "...";

  // Utility to align up to a power of 2
  auto AlignUp = [](size_t x, size_t a) { return (x + (a - 1)) & ~(a - 1); };

  // calculate total size of buffer on GPU to hold the GPU copies of the collection
  size_t off = 0;
  for (auto i : data) {
    off = AlignUp(off, min_align); // align start of this object
    off += DeviceSize(i);          // advance by its size
  }

  const size_t totalSize = off;
  GpuAddress base; // holds the device pointer
  base.Allocate(totalSize);
  allocated_memory_.push_back(base);

  // record a GPU memory location for each object in the collection to be copied
  off = 0;
  for (auto i : data) {
    off                 = AlignUp(off, min_align);
    GpuAddress obj_addr = base + off;
    assert(((reinterpret_cast<size_t>(obj_addr.GetPtr()) & (min_align - 1)) == 0) && "device pointer not aligned");
    memory_map_[ToCpuAddress(i)] = obj_addr;
    if (isforplacedvol) fGPUtoCPUmapForPlacedVolumes_[obj_addr] = i;
    off += DeviceSize(i);
  }

  if (verbose_ > 2) {
    std::cerr << " OK: #elems in alloc_mem=" << allocated_memory_.size() << ", mem_map=" << memory_map_.size() << "\n";
  }

  return true;
}

// Copy navigation index table on the coprocessor
bool CudaManager::AllocateNavIndexOnCoproc()
{
  if (!GeoManager::gNavIndex) return false;
  auto table_size = NavIndexTable::Instance()->GetTableSize();
  auto table      = NavIndexTable::Instance()->GetTable();

  if (verbose_ > 2) std::cerr << "Allocating navigation index table...";

  GpuAddress gpu_address;
  gpu_address.Allocate(table_size);

  // store this address for later access (on the host)
  fNavTableOnDevice = DevicePtr<NavIndex_t>(gpu_address);
  // this address has to be made known globally to the device side
  vecgeom::InitDeviceNavIndexPtr(gpu_address.GetPtr(), GeoManager::Instance().getMaxDepth());

  allocated_memory_.push_back(gpu_address);

  // Copy the table
  CopyToGpu((char *)table, gpu_address.GetPtr(), table_size);

  if (verbose_ > 2) std::cerr << " OK\n";
  return true;
}

// a special treatment for placed volumes to ensure same order of placed volumes in compact buffer
// as on CPU
bool CudaManager::AllocatePlacedVolumesOnCoproc()
{
  // check if geometry is closed
  if (!GeoManager::Instance().IsClosed()) {
    VECGEOM_LOG(warning) << "Geometry on host side MUST be closed before copying to DEVICE";
  }

  // Allocate one past the highest maximum reachable element ID
  unsigned int size = SizeFromHighestId(placed_volumes_);

  if (verbose_ > 2) std::cerr << "Allocating " << size << " placed volumes...";

  size_t totalSize = 0;
  // calculate total size of buffer on GPU to hold the GPU copies of the collection
  for (unsigned int i = 0; i < size; ++i) {
    VECGEOM_ASSERT(&GeoManager::gCompactPlacedVolBuffer[i] != nullptr);
    totalSize += DeviceSize(&GeoManager::gCompactPlacedVolBuffer[i]);
  }

  GpuAddress gpu_address;
  gpu_address.Allocate(totalSize);
  VECGEOM_DEVICE_API_CALL(GetLastError());

  // store this address for later access (on the host)
  fPlacedVolumeBufferOnDevice = DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>>(gpu_address);
  // this address has to be made known globally to the device side
  vecgeom::InitDeviceCompactPlacedVolBufferPtr(gpu_address.GetPtr());
  VECGEOM_DEVICE_API_CALL(GetLastError());

  allocated_memory_.push_back(gpu_address);

  // record a GPU memory location for each object in the collection to be copied
  // since the pointers in GeoManager::gCompactPlacedVolBuffer are sorted by the volume id, we are
  // getting the same order on the GPU/device automatically
  for (unsigned int i = 0; i < size; ++i) {
    VPlacedVolume const *ptr                   = &GeoManager::gCompactPlacedVolBuffer[i];
    memory_map_[ToCpuAddress(ptr)]             = gpu_address;
    fGPUtoCPUmapForPlacedVolumes_[gpu_address] = ptr;
    gpu_address += DeviceSize(ptr);
  }

  if (verbose_ > 2) std::cerr << " OK\n";

  return true;
}

void CudaManager::AllocateGeometry()
{

  if (verbose_ > 1) std::cerr << "Allocating geometry on GPU...";

  {
    if (verbose_ > 2) std::cerr << "Allocating logical volumes...";

    // Allocate one past the highest maximum reachable element ID
    unsigned int size = SizeFromHighestId(logical_volumes_);

    size_t const logicalSize = ShellLayouts()[ShellTag(typeid(LogicalVolume))].fSize;
    GpuAddress gpu_array;
    gpu_array.Allocate(size * logicalSize);
    allocated_memory_.push_back(gpu_array);

    vecgeom::InitDeviceLogicalVolumesPtr(gpu_array.GetPtr());

    for (LogicalVolume const *lv : logical_volumes_) {
      // Assign addresses on the gpu array based on the volume id
      memory_map_[ToCpuAddress(lv)] = gpu_array + lv->id() * logicalSize;
    }

    if (verbose_ > 2) std::cerr << " OK\n";
  }

  AllocateCollectionOnCoproc("unplaced volumes", unplaced_volumes_, false, ShellAlignment());
  VECGEOM_DEVICE_API_CALL(GetLastError());

  // the allocation for placed volumes is a bit different (due to compact buffer treatment), so we call a specialized
  // function
  AllocatePlacedVolumesOnCoproc(); // for placed volumes
  VECGEOM_DEVICE_API_CALL(GetLastError());

  // allocate the navigation index table (if any) on the coprocessor
  AllocateNavIndexOnCoproc();
  VECGEOM_DEVICE_API_CALL(GetLastError());

  // this we should only do if not using inplace transformations
  AllocateCollectionOnCoproc("transformations", transformations_);
  VECGEOM_DEVICE_API_CALL(GetLastError());

  VECGEOM_DEVICE_API_CALL(GetLastError());

  if (verbose_ > 2) {
    std::cerr << " geometry OK: #elems in alloc_mem=" << allocated_memory_.size() << ", mem_map=" << memory_map_.size()
              << ", dau_gpu_c_array=" << gpu_memory_map_.size() << "\n";
  }

  if (verbose_ > 0) {
    std::cerr << "NUMBER OF PLACED VOLUMES: " << placed_volumes_.size() << '\n';
    std::cerr << "NUMBER OF UNPLACED VOLUMES: " << unplaced_volumes_.size() << '\n';
  }
}

void CudaManager::ScanGeometry(VPlacedVolume const *const volume)
{

  placed_volumes_.insert(volume);
  logical_volumes_.insert(volume->GetLogicalVolume());
  transformations_.insert(volume->GetTransformation());
  unplaced_volumes_.insert(volume->GetUnplacedVolume());

  if (auto v = dynamic_cast<PlacedBooleanVolume<kUnion> const *>(volume)) {
    ScanGeometry(v->GetUnplacedVolume()->GetLeft());
    ScanGeometry(v->GetUnplacedVolume()->GetRight());
  }
  if (auto v = dynamic_cast<PlacedBooleanVolume<kIntersection> const *>(volume)) {
    ScanGeometry(v->GetUnplacedVolume()->GetLeft());
    ScanGeometry(v->GetUnplacedVolume()->GetRight());
  }
  if (auto v = dynamic_cast<PlacedBooleanVolume<kSubtraction> const *>(volume)) {
    ScanGeometry(v->GetUnplacedVolume()->GetLeft());
    ScanGeometry(v->GetUnplacedVolume()->GetRight());
  }

  if (auto v = dynamic_cast<PlacedScaledShape const *>(volume)) {
    ScanGeometry(v->GetUnplacedVolume()->fScaled.fPlaced);
  }

  if (auto v = dynamic_cast<PlacedMultiUnion const *>(volume)) {
    auto const *multiUnion = v->GetUnplacedVolume();
    for (size_t i = 0; i < multiUnion->GetNumberOfSolids(); ++i)
      ScanGeometry(multiUnion->GetNode(i));
  }

  for (Daughter_t *i = volume->GetDaughters().begin(); i != volume->GetDaughters().end(); ++i) {
    ScanGeometry(*i);
  }
}

template <typename Type>
typename CudaManager::GpuAddress CudaManager::Lookup(Type const *const key) const
{
  const CpuAddress cpu_address = ToCpuAddress(key);
  const auto iter              = memory_map_.find(cpu_address);
  VECGEOM_ASSERT(iter != memory_map_.end());
  return iter->second;
}

template <typename Type>
typename CudaManager::GpuAddress CudaManager::Lookup(DevicePtr<Type> key) const
{
  GpuAddress gpu_address(key);
  const auto iter = gpu_memory_map_.find(gpu_address);
  VECGEOM_ASSERT(iter != gpu_memory_map_.end());
  return iter->second;
}

DevicePtr<VUnplacedVolumeT<MemSpace::device>> CudaManager::LookupUnplaced(VUnplacedVolume const *const host_ptr) const
{
  return DevicePtr<VUnplacedVolumeT<MemSpace::device>>(Lookup(host_ptr));
}

DevicePtr<LogicalVolumeT<MemSpace::device>> CudaManager::LookupLogical(LogicalVolume const *const host_ptr) const
{
  return DevicePtr<LogicalVolumeT<MemSpace::device>>(Lookup(host_ptr));
}

DevicePtr<VPlacedVolumeT<MemSpace::device>> CudaManager::LookupPlaced(VPlacedVolume const *const host_ptr) const
{
  return DevicePtr<VPlacedVolumeT<MemSpace::device>>(Lookup(host_ptr));
}

DevicePtr<Transformation3D> CudaManager::LookupTransformation(Transformation3D const *const host_ptr) const
{
  return DevicePtr<Transformation3D>(Lookup(host_ptr));
}

DevicePtr<Vector<CudaManager::CudaDaughter_t>> CudaManager::LookupDaughters(Vector<Daughter> *const host_ptr) const
{
  return DevicePtr<Vector<CudaManager::CudaDaughter_t>>(Lookup(host_ptr));
}

DevicePtr<CudaManager::CudaDaughter_t> CudaManager::LookupDaughterArray(Vector<Daughter> *const host_ptr) const
{
  GpuAddress daughters_(LookupDaughters(host_ptr));
  return DevicePtr<CudaManager::CudaDaughter_t>(Lookup(daughters_));
}

void CudaManager::PrintGeometry() const { CudaManagerPrintGeometry(world_gpu()); }

/**
 * Sort all placed volumes by type, and bulk-copy all instances of each type to the device.
 */
void CudaManager::CopyPlacedVolumes() const
{
  struct TypeInfoForPlaced {
    std::vector<vecgeom::VPlacedVolume const *> hostVol;
    std::vector<vecgeom::DevicePtr<vecgeom::LogicalVolumeT<vecgeom::MemSpace::device>>> logical;
    std::vector<vecgeom::DevicePtr<vecgeom::Transformation3D>> trafo;
    std::vector<vecgeom::CudaManager::CudaDaughterPtr_t> gpuVol;
  };

  std::unordered_map<std::type_index, TypeInfoForPlaced> typesToCopy;
  for (VPlacedVolume const *pvol : placed_volumes_) {
    if (ShellTag(typeid(*pvol)) >= 0) continue;
    const std::type_index tidx{typeid(*pvol)};

    auto &typeInfo = typesToCopy[std::type_index(typeid(*pvol))];
    typeInfo.hostVol.push_back(pvol);
    typeInfo.logical.push_back(LookupLogical(pvol->GetLogicalVolume()));
    typeInfo.trafo.push_back(LookupTransformation(pvol->GetTransformation()));
    typeInfo.gpuVol.push_back(LookupPlaced(pvol));

    // check (assert) that everything is ok concerning the order of placed volume objects
    // also asserts that sizeof(vecgeom::VPlacedVolume) == sizeof(vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>)
    VECGEOM_ASSERT((size_t)(pvol) ==
                   (size_t)(&GeoManager::gCompactPlacedVolBuffer[0]) + sizeof(vecgeom::VPlacedVolume) * pvol->id());
#ifdef VECGEOM_ENABLE_CUDA
    VECGEOM_ASSERT((size_t)(LookupPlaced(pvol).GetPtr()) ==
                   (size_t)(fPlacedVolumeBufferOnDevice.GetPtr()) + sizeof(vecgeom::VPlacedVolume) * pvol->id());
#endif
  }

  for (const auto &type_volInfo : typesToCopy) {
    const auto &volInfo                 = type_volInfo.second;
    const VPlacedVolume *const firstVol = volInfo.hostVol.front();
    if (verbose_ > 3) {
      std::cerr << "\n\t" << volInfo.hostVol.size() << "\t" << type_volInfo.first.name();
    }
    firstVol->CopyManyToGpu(volInfo.hostVol, volInfo.logical, volInfo.trafo, volInfo.gpuVol);
  }
}

// template <typename TrackContainer>
// void CudaManager::LocatePointsTemplate(TrackContainer const &container,
//                                        const int n, const int depth,
//                                        int *const output) const {
//   CudaManagerLocatePoints(world_gpu(), container, n, depth, output);
// }

// void CudaManager::LocatePoints(SOA3D<Precision> const &container,
//                                const int depth, int *const output) const {
//   Precision *const x_gpu =
//       AllocateOnGpu<Precision>(sizeof(Precision)*container.size());
//   Precision *const y_gpu =
//       AllocateOnGpu<Precision>(sizeof(Precision)*container.size());
//   Precision *const z_gpu =
//       AllocateOnGpu<Precision>(sizeof(Precision)*container.size());
//   SOA3D<Precision> *const soa3d_gpu = container.CopyToGpu(x_gpu, y_gpu, z_gpu);
//   LocatePointsTemplate(soa3d_gpu, container.size(), depth, output);
//   CudaFree(x_gpu);
//   CudaFree(y_gpu);
//   CudaFree(z_gpu);
//   CudaFree(soa3d_gpu);
// }
} // End namespace vecgeom
