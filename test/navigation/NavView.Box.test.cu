// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
#include "VecGeom/backend/cuda/Backend.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/navigation/NavView.h"

namespace vecgeom {
namespace test {

__global__ void CheckBoxNormalsKernel(cuda::VPlacedVolume const *world, bool *passed)
{
  using Real3 = NavView::Real3;
  NavView::NavState current, next;
  Real3 position(10, 0, 0), direction(1, 0, 0);
  BVHNavigator::LocatePointIn(world, position, current, true);
  NavView view(current, next, position, direction);
  auto result = view.FindNextBoundary(100);
  bool valid  = result.GetKind() == NavFindResultKind::hit;
  if (valid) {
    valid &= Abs(result.GetDistance() - 10) < 1e-12;
    view.MoveToBoundary(result.GetDistance());
    valid &= (view.CalcNextNormal() - direction).Mag() < 1e-12;
    view.CrossBoundary();
  }

  view.Initialize({NavView::GetWorldPath()}, {25, 0, 0}, {-1, 0, 0});
  result = view.FindNextBoundary(200);
  valid &= result.GetKind() == NavFindResultKind::hit;
  if (result.GetKind() == NavFindResultKind::hit) {
    valid &= Abs(result.GetDistance() - 5) < 1e-12;
    view.MoveToBoundary(result.GetDistance());
    auto normal = view.CalcNextNormal();
    valid &= (normal - direction).Mag() < 1e-12;
    view.ChangeDirection({1, 0, 0});
    valid &= (view.CalcNextNormal() - normal).Mag() < 1e-12;
  }

  view.Initialize({NavView::GetWorldPath()}, {25, 0, 0}, {1, 0, 0});
  auto ordinary = view.FindNextBoundary(100);
  valid &= ordinary.GetKind() == NavFindResultKind::hit;
  if (ordinary.GetKind() == NavFindResultKind::hit) {
    view.MoveToBoundary(ordinary.GetDistance());
    valid &= next.IsOutside();
    valid &= (view.CalcNextNormal() - direction).Mag() < 1e-12;
  }
  *passed = valid;
}

bool CheckBoxNormalsOnDevice(cuda::VPlacedVolume const *world)
{
  bool *device_passed = cxx::AllocateOnGpu<bool>();
  CheckBoxNormalsKernel<<<1, 1>>>(world, device_passed);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  bool passed = false;
  cxx::CopyFromGpu(device_passed, &passed, sizeof(passed));
  cxx::FreeFromGpu(device_passed);
  return passed;
}

} // namespace test
} // namespace vecgeom
