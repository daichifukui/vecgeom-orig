#include "VecGeom/base/Assert.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/management/BVHManager.h"

using namespace vecgeom;

__global__ void ValidateSplitBVHKernel(int logicalId, int boxId, int expectedDaughters, int expectedDaughter,
                                       bool *valid)
{
  auto const *bvh = BVHManager::GetBVH(logicalId);
  if (!bvh || bvh->GetDaughterId(boxId) != expectedDaughter || bvh->GetRootNChild() <= expectedDaughters ||
      bvh->GetRootNDaughter() != expectedDaughters || expectedDaughter < 0 || expectedDaughter >= expectedDaughters) {
    *valid = false;
    return;
  }

  if (!bvh->GetNodes() || !bvh->GetPrimId() || !bvh->GetAABBs() || !bvh->GetBoxToDaughter()) {
    *valid = false;
    return;
  }

  int locatedBox = -1;
  const Vector3D<float> point(0.f, 0.f, 0.f);
  if (!bvh->NodeContains(0, point)) {
    *valid = false;
    return;
  }
  for (int slot = 0; slot < bvh->GetRootNChild(); ++slot) {
    const int candidate = bvh->GetPrimId()[slot];
    if (bvh->BoxContains(candidate, point)) {
      locatedBox = candidate;
      break;
    }
  }
  const bool located = locatedBox >= 0;
  if (!located || bvh->GetDaughterId(locatedBox) != 1 ||
      bvh->BoxSafety(locatedBox, Vector3D<Precision>(point)) > Precision(0.)) {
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
