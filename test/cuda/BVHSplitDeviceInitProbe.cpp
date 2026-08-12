#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/CudaManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"

#include <cstdlib>
#include <iostream>

using namespace vecgeom;

bool ValidateSplitBVHOnDevice(int logicalId, int boxId, int expectedDaughters, int expectedDaughter);

int main()
{
  UnplacedBox worldBox(500., 500., 50.);
  UnplacedBox skinnyBox(120., 0.25, 0.25);
  LogicalVolume world("split_device_world", &worldBox);
  LogicalVolume skinny("split_device_skinny", &skinnyBox);
  Transformation3D left(-180., 0., 0., 0., 0., 45.);
  Transformation3D center(0., 0., 0., 0., 0., 45.);
  Transformation3D right(180., 0., 0., 0., 0., 45.);
  world.PlaceDaughter("left_skinny", &skinny, &left);
  world.PlaceDaughter("center_skinny", &skinny, &center);
  world.PlaceDaughter("right_skinny", &skinny, &right);

  auto config                     = BVHManager::GetAABBSubdivisionConfig();
  config.mode                     = AABBSubdivisionMode::kBalanced;
  config.balancedMaxM             = 4;
  config.balancedMinCostReduction = -1.;
  config.minSafetyCostReduction   = 1.;
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::SetBuildThreadCount(1);

  auto *worldPlaced = world.Place();
  auto &geoManager  = GeoManager::Instance();
  geoManager.SetWorld(worldPlaced);
  geoManager.CloseGeometry();
  BVHManager::Init();

  auto const *hostBVH  = BVHManager::GetBVH(world.id());
  int const nDaughters = world.GetDaughters().size();
  if (!hostBVH || hostBVH->GetRootNChild() <= nDaughters || !hostBVH->HasDaughterMap() ||
      !hostBVH->UsesOriginalSafetyHierarchy() || !hostBVH->GetDaughterAABBs()) {
    std::cerr << "host split BVH was not constructed\n";
    return EXIT_FAILURE;
  }
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  auto const *hostLegacyBVH = BVHManager::GetLegacyBVH(world.id());
  if (!hostLegacyBVH || hostLegacyBVH->GetRootNChild() != hostBVH->GetRootNChild() ||
      !hostLegacyBVH->GetBoxToDaughter() || !hostLegacyBVH->UsesOriginalSafetyHierarchy() ||
      !hostLegacyBVH->GetDaughterAABBs()) {
    std::cerr << "matching legacy split BVH was not constructed\n";
    return EXIT_FAILURE;
  }
#endif

  // An identity mapping would return boxId here. Selecting the first box past
  // the daughter count therefore detects a missing device mapping unambiguously.
  int const boxId      = nDaughters;
  int const daughterId = hostBVH->GetDaughterId(boxId);
  if (daughterId < 0 || daughterId >= nDaughters) {
    std::cerr << "host split BVH has an invalid daughter mapping\n";
    return EXIT_FAILURE;
  }
  VECGEOM_DEVICE_API_CALL(DeviceSetLimit(VECGEOM_DEVICE_API_SYMBOL(LimitStackSize), 64 * 1024));
  auto &cudaManager = CudaManager::Instance();
  // CloseGeometry() may compact and replace placed-volume addresses. Upload the
  // current registered world, not the pre-compaction pointer returned by Place().
  cudaManager.LoadGeometry(geoManager.GetWorld());
  if (!cudaManager.Synchronize()) {
    std::cerr << "failed to upload synthetic split geometry\n";
    return EXIT_FAILURE;
  }
  if (!BVHManager::DeviceInit()) {
    std::cerr << "failed to initialize split BVHs on the device\n";
    return EXIT_FAILURE;
  }
  if (!BVHManager::GetDeviceBVH()) {
    std::cerr << "failed to initialize IndexedBVHs on the device\n";
    return EXIT_FAILURE;
  }
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  if (!BVHManager::GetDeviceLegacyBVH()) {
    std::cerr << "failed to initialize legacy BVHs on the device\n";
    return EXIT_FAILURE;
  }
#endif

  if (!ValidateSplitBVHOnDevice(world.id(), boxId, nDaughters, daughterId)) {
    std::cerr << "device split BVH state differs from the host\n";
    return EXIT_FAILURE;
  }

  // CleanGpu owns the packed arena. Re-upload and reconstruct it to exercise
  // cleanup registration rather than relying on process-exit CUDA cleanup.
  cudaManager.CleanGpu();
  if (!cudaManager.Synchronize() || !BVHManager::DeviceInit() ||
      !ValidateSplitBVHOnDevice(world.id(), boxId, nDaughters, daughterId)) {
    std::cerr << "device split BVH cleanup/reinitialization failed\n";
    return EXIT_FAILURE;
  }
  BVHManager::SetAABBSubdivisionConfig(AABBSubdividerConfig{});
  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  geoManager.Clear();
  return EXIT_SUCCESS;
}
