/// \file DeviceManager.cu
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "VecGeom/management/DeviceManager.h"
#include "VecGeom/management/DeviceShells.h"
#include "VecGeom/base/Assert.h"

#include <stdio.h>
#include <stdexcept>
#include <string>

#include "VecGeom/backend/cuda/Backend.h"

#ifdef VECGEOM_USE_SURF
#include "VecGeom/surfaces/cuda/BrepCudaManager.h"
#endif

namespace vecgeom {

__global__ void InitDeviceCompactPlacedVolBufferPtrCudaKernel(void *gpu_ptr)
{
  // gpu_ptr is some pointer on the device that was allocated by some other means
  globaldevicegeomdata::gCompactPlacedVolBuffer = (vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> *)gpu_ptr;
}

void InitDeviceCompactPlacedVolBufferPtr(void *gpu_ptr)
{
  VECGEOM_VALIDATE(gpu_ptr != nullptr, << "Placed volumes not copied to device");
  InitDeviceCompactPlacedVolBufferPtrCudaKernel<<<1, 1>>>(gpu_ptr);
  VECGEOM_DEVICE_API_CALL(GetLastError());
}

__global__ void InitDeviceLogicalVolumesPtrCudaKernel(void *gpu_ptr)
{
  // gpu_ptr is some pointer on the device that was allocated by some other means
  globaldevicegeomdata::gDeviceLogicalVolumes = (vecgeom::LogicalVolumeT<vecgeom::MemSpace::device> *)gpu_ptr;
}

// The kernels of a shared VecGeom are in libvecgeom_final, or in the device link of the program. Without them a
// HIP launch crashes instead of returning an error, so check that one kernel is registered before the first launch.
// (CUDA reports the missing final library at link time.)
void CheckDeviceCodeLoaded()
{
#ifdef VECGEOM_ENABLE_HIP
  hipFuncAttributes attributes;
  auto const status =
      hipFuncGetAttributes(&attributes, reinterpret_cast<const void *>(&InitDeviceLogicalVolumesPtrCudaKernel));
  if (status != hipSuccess) {
    (void)hipGetLastError();
    throw std::runtime_error(std::string("VecGeom device code is not loaded (") + hipGetErrorString(status) +
                             "): link libvecgeom_final (the final library of a shared VecGeom) or device-link "
                             "libvecgeom_static");
  }
#endif
}

void InitDeviceLogicalVolumesPtr(void *gpu_ptr)
{
  VECGEOM_VALIDATE(gpu_ptr != nullptr, << "Logical volumes not copied to device");
  InitDeviceLogicalVolumesPtrCudaKernel<<<1, 1>>>(gpu_ptr);
  VECGEOM_DEVICE_API_CALL(GetLastError());
}

__global__ void InitDeviceNavIndexPtrCudaKernel(void *gpu_ptr, int maxdepth)
{
  // gpu_ptr is some pointer on the device that was allocated by some other means
  globaldevicegeomdata::gNavIndex = (NavIndex_t *)gpu_ptr;
  globaldevicegeomdata::gMaxDepth = maxdepth;
}

void InitDeviceNavIndexPtr(void *gpu_ptr, int maxdepth)
{
  InitDeviceNavIndexPtrCudaKernel<<<1, 1>>>(gpu_ptr, maxdepth);
}

__global__ void DeviceManagerPrintGeometryKernel(vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> const *const world)
{
  printf("Geometry loaded on GPU:\n");
  world->PrintContent();
}

__global__ void ConstructShellsKernel(ShellRecord const *records, std::size_t n)
{
  for (std::size_t i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += blockDim.x * gridDim.x)
    ConstructShellRecord(records[i], DeviceShellTypes<MemSpace::device>{});
}

void ConstructDeviceShells(void const *records, std::size_t n)
{
  if (n == 0) return;
  constexpr unsigned int kThreads = 128;
  ConstructShellsKernel<<<(n + kThreads - 1) / kThreads, kThreads>>>(static_cast<ShellRecord const *>(records), n);
  VECGEOM_DEVICE_API_CALL(GetLastError());
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
}

namespace {
template <class... T>
void FillShellLayouts(ShellLayout *layouts, TypeList<T...>)
{
  int i = 0;
  ((layouts[i++] = ShellLayout{sizeof(T), alignof(T), ShellArgsSize<T>()}), ...);
}
} // namespace

void DeviceShellLayouts(ShellLayout *layouts) { FillShellLayouts(layouts, DeviceShellTypes<MemSpace::device>{}); }

#ifdef VECGEOM_USE_SURF
template <typename Real_t>
void TransferDeviceSurfaceModel()
{
  vgbrep::BrepCudaManager<Real_t>::Instance().TransferSurfData(vgbrep::SurfData<Real_t>::Instance());
}

template <typename Real_t>
void CleanDeviceSurfaceModel()
{
  vgbrep::BrepCudaManager<Real_t>::Instance().Cleanup();
}

template void TransferDeviceSurfaceModel<float>();
template void TransferDeviceSurfaceModel<double>();
template void CleanDeviceSurfaceModel<float>();
template void CleanDeviceSurfaceModel<double>();
#endif

void DeviceManagerPrintGeometry(vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> const *const world)
{
  DeviceManagerPrintGeometryKernel<<<1, 1>>>(world);
  VECGEOM_DEVICE_API_SYMBOL(GetLastError)();
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
}
} // End namespace vecgeom
