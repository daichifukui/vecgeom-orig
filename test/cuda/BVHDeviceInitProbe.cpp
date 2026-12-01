#include "Frontend.h"
#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/DeviceManager.h"
#include "VecGeom/management/GeoManager.h"

#include <cstdlib>
#include <iostream>

using namespace vecgeom;

int main(int argc, char **argv)
{
  if (argc < 2) {
    std::cerr << "usage: " << argv[0] << " file.gdml\n";
    return EXIT_FAILURE;
  }

  Stopwatch total;
  Stopwatch timer;
  total.Start();

  timer.Start();
  if (!vgdml::Frontend::Load(argv[1], false, 0.1, false)) {
    std::cerr << "failed to load GDML: " << argv[1] << "\n";
    return EXIT_FAILURE;
  }
  auto const loadSeconds = timer.Stop();

  auto &geoManager = GeoManager::Instance();
  if (!geoManager.IsClosed()) {
    std::cerr << "geometry did not close\n";
    return EXIT_FAILURE;
  }

  VECGEOM_DEVICE_API_CALL(DeviceSetLimit(VECGEOM_DEVICE_API_SYMBOL(LimitStackSize), 64 * 1024));
  VECGEOM_DEVICE_API_CALL(DeviceSetLimit(VECGEOM_DEVICE_API_SYMBOL(LimitMallocHeapSize), 64 * 1024 * 1024));

  timer.Start();
  BVHManager::Init();
  auto const bvhInitSeconds = timer.Stop();

  auto &cudaManager = DeviceManager::Instance();
  timer.Start();
  cudaManager.LoadGeometry(geoManager.GetWorld());
  auto const worldGpu = cudaManager.Synchronize();
  if (worldGpu.GetPtr() == nullptr) {
    std::cerr << "failed to upload world volume to GPU\n";
    return EXIT_FAILURE;
  }
  auto const uploadSeconds = timer.Stop();

  std::size_t freeBeforeBVH = 0;
  std::size_t totalMemory   = 0;
  VECGEOM_DEVICE_API_CALL(MemGetInfo(&freeBeforeBVH, &totalMemory));
  timer.Start();
  auto const *deviceBVH = BVHManager::DeviceInit();
  if (deviceBVH == nullptr) {
    std::cerr << "failed to initialize device BVH table\n";
    return EXIT_FAILURE;
  }
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  auto const deviceBvhSeconds = timer.Stop();
  std::size_t freeAfterBVH    = 0;
  VECGEOM_DEVICE_API_CALL(MemGetInfo(&freeAfterBVH, &totalMemory));
  auto const buildStats = BVHManager::GetBuildStatistics();

  std::cout << "GDML " << argv[1] << "\n";
  std::cout << "placed_volumes " << geoManager.GetPlacedVolumesCount() << "\n";
  std::cout << "logical_volumes " << geoManager.GetRegisteredVolumesCount() << "\n";
  std::cout << "total_nodes " << geoManager.GetTotalNodeCount() << "\n";
  std::cout << "load_close_s " << loadSeconds << "\n";
  std::cout << "bvh_init_s " << bvhInitSeconds << "\n";
  std::cout << "cuda_upload_s " << uploadSeconds << "\n";
  std::cout << "device_bvh_init_s " << deviceBvhSeconds << "\n";
  std::cout << "device_bvh_memory_bytes " << freeBeforeBVH - freeAfterBVH << "\n";
  std::cout << "device_bvh_allocations " << buildStats.deviceAllocationCount << "\n";
  std::cout << "device_bvh_requested_bytes " << buildStats.deviceAllocatedBytes << "\n";
  std::cout << "total_s " << total.Stop() << "\n";

  return EXIT_SUCCESS;
}
