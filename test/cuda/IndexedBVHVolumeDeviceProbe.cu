#include "VecGeom/backend/cuda/Backend.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/base/IndexedBVH.h"

using namespace vecgeom;

struct LocateHook {
  int *boxId;

  VECCORE_ATT_DEVICE bool operator()(int id) const
  {
    *boxId = id;
    return true;
  }
};

struct PointHook {
  int *calls;

  VECCORE_ATT_DEVICE void operator()(BVHPointQueryContext<float> &) const { ++*calls; }
};

__global__ void ValidateKernel(IndexedBVH<float> const *bvh, bool *valid)
{
  bool result = bvh && bvh->GetRootId() == 31 && bvh->GetRootNChild() == 4 && bvh->GetRootNDaughter() == 2 &&
                bvh->GetBoxToDaughter() && bvh->GetDaughterId(3) == 1 && bvh->UsesOriginalSafetyHierarchy() &&
                bvh->GetDaughterAABBs() && bvh->GetSafetyAABBs() == bvh->GetDaughterAABBs();

  int locatedBox = -1;
  result &= bvh->LocatePoint(Vector3D<Precision>(3., 0., 0.), LocateHook{&locatedBox});
  result &= locatedBox == 2 && bvh->GetDaughterId(locatedBox) == 1;

  int primaryCalls = 0;
  bvh->PointQuery<false>(Vector3D<Precision>(1., 0., 0.), PointHook{&primaryCalls});
  result &= primaryCalls == 4;

  int safetyCalls = 0;
  bvh->SafetyPointQuery<false>(Vector3D<Precision>(1., 0., 0.), PointHook{&safetyCalls});
  result &= safetyCalls == 2;

  *valid = result;
}

bool ValidateIndexedBVHVolumeOnDevice(cuda::IndexedBVH<float> const *deviceBVH)
{
  bool *deviceValid = cxx::AllocateOnGpu<bool>();
  ValidateKernel<<<1, 1>>>(deviceBVH, deviceValid);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());

  bool valid = false;
  cxx::CopyFromGpu(deviceValid, &valid, sizeof(valid));
  cxx::FreeFromGpu(deviceValid);
  return valid;
}
