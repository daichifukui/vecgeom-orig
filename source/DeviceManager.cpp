/// \file DeviceManager.cpp
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "VecGeom/management/DeviceManager.h"

#include "VecGeom/base/Assert.h"
#include "VecGeom/management/DeviceImage.h"
#include "VecGeom/management/DeviceShells.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/base/Array.h"
#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/Logger.h"
#include "VecGeom/management/VolumeFactory.h"
#include "VecGeom/management/NavIndexTable.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/PlacedAssembly.h"
#include "VecGeom/volumes/PlacedBooleanVolume.h"
#include "VecGeom/volumes/PlacedMultiUnion.h"
#include "VecGeom/volumes/PlacedScaledShape.h"

#include "VecGeom/volumes/UnplacedVolume.h"
#include "VecGeom/volumes/UnplacedPolyhedron.h"
#include "VecGeom/volumes/UnplacedPolycone.h"

#include <algorithm>
#include <cstdint>
#include <stdio.h>
#include <iostream>
#include <vector>
#include <set>
#include <stdexcept>
#include <string>
#include <typeindex>
#include <unordered_map>

namespace vecgeom {

DeviceManager::DeviceManager() : world_gpu_()
{
  synchronized_ = true;
  world_        = NULL;
  verbose_      = 0;
}

VPlacedVolume const *DeviceManager::world() const
{
  VECGEOM_ASSERT(world_ != nullptr);
  return world_;
}

vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> const *DeviceManager::world_gpu() const
{
  // VECGEOM_ASSERT(world_gpu_ != nullptr);
  return world_gpu_;
}

namespace {
using HostShellTypes = DeviceShellTypes<MemSpace::host>;

/// Shell tag of a dynamic type; -1 for types without device construction (PlacedAssembly)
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

/// Device size of a placed volume: all placed shells share it (they add no data to VPlacedVolume)
size_t PlacedShellSize()
{
  static size_t const size = [] {
    size_t placedSize = 0;
    for (int tag = 0; tag < HostShellTypes::kSize; ++tag)
      ForShellType(
          tag,
          [&](auto *type) {
            using T = std::remove_pointer_t<decltype(type)>;
            if constexpr (IsPlacedShell<T>) {
              if (placedSize && placedSize != ShellLayouts()[tag].fSize)
                throw std::runtime_error("placed volume types differ in device size");
              placedSize = ShellLayouts()[tag].fSize;
            }
          },
          HostShellTypes{});
    return placedSize;
  }();
  return size;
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
size_t DeviceManager::DeviceSize(Type const *const obj) const
{
  int const tag = ShellTag(typeid(*obj));
  if (tag >= 0) return ShellLayouts()[tag].fSize;
  // Placed volumes without device construction (assemblies) keep an unconstructed slot in the compact buffer
  if constexpr (std::is_base_of<VPlacedVolume, Type>::value) return PlacedShellSize();
  throw std::runtime_error(std::string(typeid(*obj).name()) + " has no device construction (see DeviceShells.h)");
}

void DeviceManager::BuildShellImage(DeviceImage &image, std::vector<ShellRecord> &records)
{
  records.clear();
  auto const translate = [this](void const *host) -> void * { return host ? Lookup(host).GetPtr() : nullptr; };

  // Transformations: plain values, referenced by the placed volume records
  std::unordered_map<Transformation3D const *, void *> trafoAddress;
  for (Transformation3D const *trafo : transformations_) {
    void *const address = image.Address(image.Write(*trafo, translate));
    trafoAddress[trafo] = address;
  }

  int const logicalTag = ShellTag(typeid(LogicalVolume));
  for (LogicalVolume const *lv : logical_volumes_) {
    Span<Daughter_t> const daughters = lv->fDaughters;
    size_t const array               = image.WriteArray(daughters.data(), daughters.size(), translate);
    size_t const span =
        image.Emplace<Span<Daughter_t>>(static_cast<Daughter_t *>(image.Address(array)), daughters.size());
    LogicalShellArgs const args{LookupUnplaced(lv->GetUnplacedVolume()).GetPtr(), image.Address(span), lv->id()};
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
            void *dataAddress = nullptr;
            if constexpr (HasUnplacedStruct<T>::value)
              dataAddress = image.Address(image.Write(static_cast<T const *>(vol)->GetStruct(), translate));
            UnplacedShellArgs const args{dataAddress, vol->GetBaseState()};
            records.push_back({tag, LookupUnplaced(vol).GetPtr(), image.Address(image.Write(args, translate))});
          }
        },
        HostShellTypes{});
  }

  for (VPlacedVolume const *pvol : placed_volumes_) {
    int const tag = ShellTag(typeid(*pvol));
    if (tag < 0) {
      // Assemblies have no device construction; any other placed type must be in DeviceShellTypes
      if (dynamic_cast<PlacedAssembly const *>(pvol)) continue;
      throw std::runtime_error(std::string(typeid(*pvol).name()) + " has no device construction (see DeviceShells.h)");
    }
    PlacedShellArgs const args{LookupLogical(pvol->GetLogicalVolume()).GetPtr(),
                               trafoAddress.at(pvol->GetTransformation()), pvol->id(), pvol->GetCopyNo(),
                               pvol->GetChildId()};
    records.push_back({tag, LookupPlaced(pvol).GetPtr(), image.Address(image.Write(args, translate))});
  }
}

void DeviceManager::LayoutVolumes(DeviceImage &image)
{
  size_t const align = ShellAlignment();
  fOffsets.clear();
  fOffsets.reserve(logical_volumes_.size() + unplaced_volumes_.size());

  size_t const logicalSize = ShellLayouts()[ShellTag(typeid(LogicalVolume))].fSize;
  fLogicalAt               = image.Allocate(SizeFromHighestId(logical_volumes_) * logicalSize, align);
  for (LogicalVolume const *lv : logical_volumes_)
    fOffsets[lv] = fLogicalAt + lv->id() * logicalSize;

  // One past the highest reachable placed volume id, in the order of the host compact buffer
  fNumPlaced = SizeFromHighestId(placed_volumes_);
  fPlacedAt  = image.Allocate(fNumPlaced * PlacedShellSize(), align);

  for (VUnplacedVolume const *vol : unplaced_volumes_)
    fOffsets[vol] = image.Allocate(DeviceSize(vol), align);
}

auto DeviceManager::Lookup(void const *host) const -> GpuAddress
{
  // Integer arithmetic: the sizing pass lays out the arena at a null base
  auto const address = [this](size_t offset) {
    return GpuAddress(reinterpret_cast<void *>(reinterpret_cast<std::uintptr_t>(fArena) + offset));
  };
  // Placed volumes: from their index in the host compact buffer
  auto const at     = reinterpret_cast<std::uintptr_t>(host);
  auto const placed = reinterpret_cast<std::uintptr_t>(GeoManager::gCompactPlacedVolBuffer);
  if (at >= placed && at < placed + fNumPlaced * sizeof(VPlacedVolume))
    return address(fPlacedAt + (at - placed) / sizeof(VPlacedVolume) * PlacedShellSize());
  return address(fOffsets.at(host));
}

auto DeviceManager::LookupPlacedCPUPtr(const void *address) const -> VPlacedVolume const *
{
  std::ptrdiff_t const at = static_cast<char const *>(address) - (fArena + fPlacedAt);
  VECGEOM_ASSERT(at >= 0 && at % PlacedShellSize() == 0 && size_t(at) / PlacedShellSize() < fNumPlaced);
  return &GeoManager::gCompactPlacedVolBuffer[at / PlacedShellSize()];
}

void DeviceManager::ConstructShells()
{
  // Two passes over the same layout: the first one, at a null base, sizes the arena
  std::vector<ShellRecord> records;
  auto const noTranslate = [](void const *) -> void * { return nullptr; };
  size_t shellsEnd = 0, navTableAt = 0, recordsAt = 0;
  auto const build = [&](DeviceImage &image) {
    LayoutVolumes(image);
    shellsEnd = image.Size();
    BuildShellImage(image, records);
    if (GeoManager::gNavIndex)
      navTableAt = image.WriteArray(NavIndexTable::Instance()->GetTable(),
                                    NavIndexTable::Instance()->GetTableSize() / sizeof(NavIndex_t), noTranslate);
    recordsAt = image.WriteArray(records.data(), records.size(), noTranslate);
  };
  fArena = nullptr;
  DeviceImage sizing(nullptr);
  build(sizing);

  fArena = AllocateDeviceBuffer(sizing.Size()).GetPtr();
  VECGEOM_VALIDATE(reinterpret_cast<std::uintptr_t>(fArena) % ShellAlignment() == 0,
                   << "device arena is not aligned for the volume types");
  DeviceImage image(fArena);
  build(image);
  VECGEOM_VALIDATE(image.Size() == sizing.Size(), << "device image size differs between passes");

  // The volume slots are constructed on the device: copy only the data after them
  vecgeom::CopyToGpu(image.Bytes() + shellsEnd, fArena + shellsEnd, image.Size() - shellsEnd);
  InitDeviceLogicalVolumesPtr(fArena + fLogicalAt);
  fPlacedVolumeBufferOnDevice = DevicePtr<VPlacedVolumeT<MemSpace::device>>(GpuAddress(fArena + fPlacedAt));
  InitDeviceCompactPlacedVolBufferPtr(fArena + fPlacedAt);
  if (GeoManager::gNavIndex) {
    fNavTableOnDevice = DevicePtr<NavIndex_t>(GpuAddress(fArena + navTableAt));
    InitDeviceNavIndexPtr(fArena + navTableAt, GeoManager::Instance().getMaxDepth());
  }
  ConstructDeviceShells(image.Address(recordsAt), records.size());

  if (verbose_ > 0) {
    std::cerr << "NUMBER OF PLACED VOLUMES: " << placed_volumes_.size() << '\n';
    std::cerr << "NUMBER OF UNPLACED VOLUMES: " << unplaced_volumes_.size() << '\n';
    std::cerr << "DEVICE ARENA: " << image.Size() << " bytes, " << image.Size() - shellsEnd << " copied\n";
  }
}

vecgeom::DevicePtr<const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> DeviceManager::Synchronize(
    DeviceSyncOptions const &options)
{
  using Surfaces = DeviceSyncOptions::Surfaces;
  if (options.fBVH && !options.fVolumes) throw std::invalid_argument("DeviceManager: the device BVH needs the volumes");
#ifndef VECGEOM_USE_SURF
  if (options.fSurfaces != Surfaces::kNone)
    throw std::invalid_argument("DeviceManager: VecGeom is built without the surface model");
#endif
  if (options.fVolumes && !world_ && GeoManager::Instance().GetWorld()) LoadGeometry();

  // Will return null if no geometry is loaded
  if (synchronized_ && options == fSynced)
    return vecgeom::DevicePtr<const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>>(world_gpu_);

  Stopwatch timer, overalltimer;
  overalltimer.Start();
  if (verbose_ > 0) VECGEOM_LOG(status) << "Starting synchronization to GPU";

#ifdef VECGEOM_USE_NAVINDEX
  if (NavIndexTable::Instance()->GetTableSize() == 0)
    throw std::runtime_error("VECGEOM_USE_NAVINDEX is defined but navigation index table is not built");
#endif

  CheckDeviceCodeLoaded();
  CleanGpu();

  if (options.fVolumes && world_) {
    if (!GeoManager::Instance().IsClosed())
      VECGEOM_LOG(warning) << "Geometry on host side MUST be closed before copying to DEVICE";

    if (verbose_ > 2) std::cerr << "\nBuilding the device arena and constructing its volumes...";
    timer.Start();
    ConstructShells();
    timer.Stop();
    if (verbose_ > 2) std::cerr << " OK;\tTIME NEEDED " << timer.Elapsed() << "s \n";
    world_gpu_ = LookupPlaced(world_);
  } else {
    AllocateNavIndexOnCoproc();
  }

  if (options.fBVH) BVHManager::DeviceInit();

#ifdef VECGEOM_USE_SURF
  if (options.fSurfaces == Surfaces::kFloat) TransferDeviceSurfaceModel<float>();
  if (options.fSurfaces == Surfaces::kDouble) TransferDeviceSurfaceModel<double>();
  fSurfacesOnDevice = options.fSurfaces;
#endif

  synchronized_ = true;
  fSynced       = options;

  overalltimer.Stop();
  if (verbose_ > 0) std::cerr << "Geometry synchronized to GPU in " << overalltimer.Elapsed() << " s.\n";

  return world_gpu_;
}

void DeviceManager::LoadGeometry(VPlacedVolume const *const volume)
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

void DeviceManager::LoadGeometry() { LoadGeometry(GeoManager::Instance().GetWorld()); }

void DeviceManager::CleanGpu()
{

  if (allocated_memory_.empty() && world_gpu_ == NULL && fSurfacesOnDevice == DeviceSyncOptions::Surfaces::kNone)
    return;

  if (verbose_ > 1) std::cerr << "Cleaning GPU...";

#ifdef VECGEOM_USE_SURF
  if (fSurfacesOnDevice == DeviceSyncOptions::Surfaces::kFloat) CleanDeviceSurfaceModel<float>();
  if (fSurfacesOnDevice == DeviceSyncOptions::Surfaces::kDouble) CleanDeviceSurfaceModel<double>();
  fSurfacesOnDevice = DeviceSyncOptions::Surfaces::kNone;
#endif

  // The device BVH hierarchies live in a buffer released here
  if (!allocated_memory_.empty()) BVHManager::DeviceClear();
  for (auto i = allocated_memory_.begin(), i_end = allocated_memory_.end(); i != i_end; ++i) {
    i->Deallocate();
  }
  allocated_memory_.clear();
  fArena = nullptr;
  fOffsets.clear();
  fNumPlaced = 0;

  world_gpu_    = vecgeom::DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>>();
  synchronized_ = false;

  if (verbose_ > 1) std::cerr << " OK\n";
}

DevicePtr<char> DeviceManager::AllocateDeviceBuffer(std::size_t bytes)
{
  VECGEOM_ASSERT(bytes > 0);
  DevicePtr<char> buffer;
  buffer.Allocate(bytes);
  allocated_memory_.push_back(buffer);
  return buffer;
}

void DeviceManager::Clear()
{
  CleanGpu();

  world_        = nullptr;
  synchronized_ = false;

  logical_volumes_.clear();
  unplaced_volumes_.clear();
  placed_volumes_.clear();
  transformations_.clear();
}

// Copy navigation index table on the coprocessor
bool DeviceManager::AllocateNavIndexOnCoproc()
{
  if (!GeoManager::gNavIndex) return false;
  auto table_size = NavIndexTable::Instance()->GetTableSize();
  auto table      = NavIndexTable::Instance()->GetTable();

  if (verbose_ > 2) std::cerr << "Allocating navigation index table...";

  GpuAddress gpu_address = AllocateDeviceBuffer(table_size);

  // store this address for later access (on the host)
  fNavTableOnDevice = DevicePtr<NavIndex_t>(gpu_address);
  // this address has to be made known globally to the device side
  vecgeom::InitDeviceNavIndexPtr(gpu_address.GetPtr(), GeoManager::Instance().getMaxDepth());

  // Copy the table
  CopyToGpu((char *)table, gpu_address.GetPtr(), table_size);

  if (verbose_ > 2) std::cerr << " OK\n";
  return true;
}

void DeviceManager::ScanGeometry(VPlacedVolume const *const volume)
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

DevicePtr<VUnplacedVolumeT<MemSpace::device>> DeviceManager::LookupUnplaced(VUnplacedVolume const *const host_ptr) const
{
  return DevicePtr<VUnplacedVolumeT<MemSpace::device>>(Lookup(host_ptr));
}

DevicePtr<LogicalVolumeT<MemSpace::device>> DeviceManager::LookupLogical(LogicalVolume const *const host_ptr) const
{
  return DevicePtr<LogicalVolumeT<MemSpace::device>>(Lookup(host_ptr));
}

DevicePtr<VPlacedVolumeT<MemSpace::device>> DeviceManager::LookupPlaced(VPlacedVolume const *const host_ptr) const
{
  return DevicePtr<VPlacedVolumeT<MemSpace::device>>(Lookup(host_ptr));
}

void DeviceManager::PrintGeometry() const { DeviceManagerPrintGeometry(world_gpu()); }

} // End namespace vecgeom
