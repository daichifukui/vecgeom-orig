// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
#include "VecGeom/backend/cuda/Backend.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/navigation/NavView.h"

namespace vecgeom {
namespace test {

__global__ void CheckBoundaryNormalsKernel(NavParams<MemSpace::device> setup, bool *passed)
{
  using Real3              = NavView::Real3;
  Real3 const positions[]  = {{0, -30, 0}, {36, 0, 0}, {10, 18, 30}, {10, 5, 30}, {-27, 0, 0}, {0, 0, 90}};
  Real3 const directions[] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, 1, 0}, {-1, 0, 0}, {0, 0, 1}};
  int const i              = threadIdx.x;
  if (i * sizeof(Real3) >= sizeof(positions)) return;

  NavView::NavState current, next;
  Real3 position, direction;
  NavView view(setup, current, next, position, direction);
  view.Initialize(unknown_path, positions[i], directions[i]);

  auto result = view.FindNextBoundary(100);
  bool valid  = result.GetKind() == NavFindResultKind::hit;
  if (valid) {
    view.MoveToBoundary(result.GetDistance());
    valid &= (view.CalcNextNormal() - directions[i]).Mag() < 1e-12;
  }
  passed[i] = valid;
}

bool CheckBoundaryNormalsOnDevice(NavParams<MemSpace::device> setup)
{
  bool *device_passed = cxx::AllocateOnGpu<bool>(6 * sizeof(bool));
  CheckBoundaryNormalsKernel<<<1, 32>>>(setup, device_passed);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  bool passed[6];
  cxx::CopyFromGpu(device_passed, passed, sizeof(passed));
  cxx::FreeFromGpu(device_passed);
  for (bool value : passed)
    if (!value) return false;
  return true;
}

} // namespace test
} // namespace vecgeom
