#include "VecGeom/base/Assert.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/management/BVHManager.h"

using namespace vecgeom;

struct CountPointQueryHook {
  int *count;

  template <typename Real_t>
  VECCORE_ATT_DEVICE void operator()(BVHPointQueryContext<Real_t> &) const
  {
    ++*count;
  }
};

struct LocatePointHook {
  int *boxId;

  VECCORE_ATT_DEVICE bool operator()(int id) const
  {
    *boxId = id;
    return true;
  }
};

template <typename Real_t>
VECCORE_ATT_DEVICE bool ContainsOrigin(AABB<Real_t> const &box)
{
  return box.Contains(Vector3D<Real_t>(0., 0., 0.));
}

__global__ void ValidateSplitBVHKernel(int logicalId, int boxId, int expectedDaughters, int expectedDaughter,
                                       bool *valid)
{
  auto const *bvh = BVHManager::GetBVH(logicalId);
  if (!bvh || !bvh->UsesOriginalSafetyHierarchy() || bvh->GetDaughterId(boxId) != expectedDaughter ||
      !bvh->GetDaughterAABBs() || bvh->GetRootNChild() <= expectedDaughters ||
      bvh->GetRootNDaughter() != expectedDaughters || expectedDaughter < 0 || expectedDaughter >= expectedDaughters) {
    *valid = false;
    return;
  }

  int primaryCalls = 0;
  bvh->PointQuery<false>(Vector3D<Precision>(0., 0., 0.), CountPointQueryHook{&primaryCalls});
  int safetyCalls = 0;
  bvh->SafetyPointQuery<false>(Vector3D<Precision>(0., 0., 0.), CountPointQueryHook{&safetyCalls});
  int locatedBox     = -1;
  const bool located = bvh->LocatePoint(Vector3D<Precision>(0., 0., 0.), LocatePointHook{&locatedBox});
  if (primaryCalls != bvh->GetRootNChild() || safetyCalls != expectedDaughters || !located ||
      bvh->GetDaughterId(locatedBox) != 1 || !ContainsOrigin(bvh->GetDaughterAABBs()[1])) {
    *valid = false;
    return;
  }
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  auto const *legacy = BVHManager::GetLegacyBVH(logicalId);
  if (!legacy || !legacy->UsesOriginalSafetyHierarchy() || legacy->GetDaughterId(boxId) != expectedDaughter ||
      !legacy->GetDaughterAABBs() || legacy->GetRootNDaughter() != expectedDaughters) {
    *valid = false;
    return;
  }
#endif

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
