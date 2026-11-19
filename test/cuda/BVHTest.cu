#include "VecGeom/management/BVHManager.h"

#include <err.h>

using namespace vecgeom;

__global__ void check_device_bvh_kernel(int id)
{
  if (auto const *bvh = BVHManager::GetBVH(id))
    printf("IndexedBVH root=%d primitives=%d nodes=%d\n", bvh->GetRootId(), bvh->GetRootNChild(), bvh->GetNNodes());
}

void check_device_bvh(int id)
{
  check_device_bvh_kernel<<<1, 1>>>(id);
  if (VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)() != VECGEOM_DEVICE_API_SYMBOL(Success))
    warnx("Invalid BVH for volume with id = %d\n", id);
}
