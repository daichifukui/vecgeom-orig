#include "VecGeom/backend/cuda/Backend.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/base/IndexedBVH.h"

using namespace vecgeom;

__global__ void ValidateKernel(IndexedBVH<float> const *bvh, bool *valid)
{
  bool result = bvh && bvh->GetRootId() == 31 && bvh->GetRootNChild() == 4 && bvh->GetRootNDaughter() == 2 &&
                bvh->GetNodes() && bvh->GetPrimId() && bvh->GetAABBs() && bvh->GetBoxToDaughter() &&
                bvh->GetDaughterId(3) == 1;

  int locatedBox = -1;
  const Vector3D<float> point(3.f, 0.f, 0.f);
  result &= bvh->NodeContains(0, point);
  for (int slot = 0; slot < bvh->GetRootNChild(); ++slot) {
    const int boxId = bvh->GetPrimId()[slot];
    if (bvh->BoxContains(boxId, point)) {
      locatedBox = boxId;
      break;
    }
  }
  result &= locatedBox >= 0;
  result &= locatedBox == 2 && bvh->GetDaughterId(locatedBox) == 1;
  result &= bvh->BoxSafety(locatedBox, Vector3D<Precision>(point)) <= Precision(0.);

  const Vector3D<float> rayPoint(-10.f, 0.f, 0.f);
  const Vector3D<float> inverseDirection(1.f, InfinityLength<float>(), InfinityLength<float>());
  float approach;
  result &= bvh->IntersectNode(0, rayPoint, inverseDirection, 0u, 100.f, approach);
  result &= bvh->IntersectBox(locatedBox, rayPoint, inverseDirection, 100.f, approach);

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
