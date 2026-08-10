#include "VecGeom/base/Assert.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/management/BVHManager.h"

using namespace vecgeom;

__global__ void ValidateSplitBVHKernel(int logicalId, int boxId, int expectedDaughters, int expectedDaughter,
                                       bool *valid)
{
  auto const *bvh = BVHManager::GetBVH(logicalId);
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
  auto const *indexed = BVHManager::GetIndexedBVH(logicalId);
  if (!bvh || !indexed || !bvh->UsesOriginalSafetyHierarchy() || !indexed->UsesOriginalSafetyHierarchy() ||
      bvh->GetDaughterId(boxId) != expectedDaughter || indexed->GetDaughterId(boxId) != expectedDaughter ||
      !bvh->GetDaughterAABBs() || !indexed->GetDaughterAABBs() || indexed->GetRootNChild() <= expectedDaughters ||
      indexed->GetRootNDaughter() != expectedDaughters || expectedDaughter < 0 ||
      expectedDaughter >= expectedDaughters) {
#else
  if (!bvh || bvh->UsesOriginalSafetyHierarchy() || bvh->GetDaughterId(boxId) != expectedDaughter ||
      bvh->GetDaughterAABBs() || expectedDaughter < 0 || expectedDaughter >= expectedDaughters) {
#endif
    *valid = false;
    return;
  }

  *valid = true;
}

bool ValidateSplitBVHOnDevice(int logicalId, int boxId, int expectedDaughters, int expectedDaughter)
{
  bool *deviceValid = cxx::AllocateOnGpu<bool>();
  ValidateSplitBVHKernel<<<1, 1>>>(logicalId, boxId, expectedDaughters, expectedDaughter, deviceValid);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());

  bool valid = false;
  cxx::CopyFromGpu(deviceValid, &valid, sizeof(valid));
  cxx::FreeFromGpu(deviceValid);
  return valid;
}
