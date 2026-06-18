/// \file BVHManager.cpp
/// \author Guilherme Amadio

#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/Logger.h"
#ifndef VECCORE_CUDA
#include "VecGeom/volumes/utilities/AABBSubdivider.h"
#endif

#include <vector>

namespace vecgeom {
#ifdef VECCORE_CUDA
inline
#endif
    namespace cuda {

template <typename Real_t>
BVH<Real_t> *AllocateDeviceBVHBuffer(size_t n);
template <typename Real_t>
BVH<Real_t> *GetDeviceBVHBuffer();
void FreeDeviceBVHBuffer();

} // namespace cuda

inline namespace VECGEOM_IMPL_NAMESPACE {
#ifndef VECCORE_CUDA
namespace {

Precision SurfaceArea(Vector3D<Precision> const &lower, Vector3D<Precision> const &upper)
{
  auto extent = upper - lower;
  if (extent[0] <= 0 || extent[1] <= 0 || extent[2] <= 0) return 0;
  return 2 * (extent[0] * extent[1] + extent[1] * extent[2] + extent[2] * extent[0]);
}

bool ShouldTrySubdivision(VPlacedVolume const *daughter, Vector3D<Precision> const &aabbLower,
                          Vector3D<Precision> const &aabbUpper)
{
  if (!daughter || daughter->IsAssembly()) return false;

  Vector3D<Precision> extentLower, extentUpper;
  daughter->GetUnplacedVolume()->Extent(extentLower, extentUpper);

  constexpr Precision kMinAABBInflation = 50.;
  const Precision localExtentSA         = SurfaceArea(extentLower, extentUpper);
  const Precision globalAABBSA          = SurfaceArea(aabbLower, aabbUpper);
  return localExtentSA > 0 && globalAABBSA > kMinAABBInflation * localExtentSA;
}

bool AcceptSubdivision(AABBSubdivisionResult const &result)
{
  constexpr Precision kMinSurfaceAreaReduction = 0.50;
  return result.chosenM > 1 && !result.slabs.empty() && result.globalSA > 0 &&
         result.finalSA < (1 - kMinSurfaceAreaReduction) * result.globalSA;
}

} // namespace
#endif

void BVHManager::Init()
{
  std::vector<LogicalVolume const *> lvols;
  GeoManager::Instance().GetAllLogicalVolumes(lvols);
  // There may be volumes not used in the hierarchy, so the maximum index may be larger
  hBVH<Real_t>.resize(GeoManager::Instance().GetLogicalVolumesMap().size());
  for (auto logical_volume : lvols) {
    int n{0};
    auto ptrAABB = ABBoxManager<Precision>::Instance().GetABBoxes(logical_volume, n);
    if (n == 0) {
      hBVH<Real_t>[logical_volume->id()] = nullptr;
      continue;
    }

#ifndef VECCORE_CUDA
    std::vector<Vector3D<Precision>> boxes;
    std::vector<int> boxToDaughter;
    boxes.reserve(2 * n);
    boxToDaughter.reserve(n);

    auto &subdivider = AABBSubdivider::Instance();
    for (int daughterId = 0; daughterId < n; ++daughterId) {
      VPlacedVolume const *daughter = logical_volume->GetDaughters()[daughterId];
      bool useSubdivision          = false;

      if (ShouldTrySubdivision(daughter, ptrAABB[2 * daughterId], ptrAABB[2 * daughterId + 1])) {
        auto result = subdivider.SubdivideAuto(daughter);
        if (AcceptSubdivision(result)) {
          for (auto const &slab : result.slabs) {
            boxes.push_back(slab.min);
            boxes.push_back(slab.max);
            boxToDaughter.push_back(daughterId);
          }
          useSubdivision = true;
        }
      }

      if (!useSubdivision) {
        boxes.push_back(ptrAABB[2 * daughterId]);
        boxes.push_back(ptrAABB[2 * daughterId + 1]);
        boxToDaughter.push_back(daughterId);
      }
    }

    hBVH<Real_t>[logical_volume->id()] =
        !boxes.empty() ? new BVH<Real_t>(*logical_volume, boxes.data(), boxToDaughter.size(), boxToDaughter.data())
                       : nullptr;
#else
    hBVH<Real_t>[logical_volume->id()] = new BVH<Real_t>(*logical_volume, ptrAABB, n);
#endif
  }
}

cuda::BVH<BVHManager::Real_t> const *BVHManager::DeviceInit()
{
#ifdef VECGEOM_CUDA_INTERFACE
  int n = hBVH<Real_t>.size();

  cuda::BVH<Real_t> *ptr = vecgeom::cuda::AllocateDeviceBVHBuffer<Real_t>(n);

  for (int id = 0; id < n; ++id) {
    if (!hBVH<Real_t>[id]) continue;

    hBVH<Real_t>[id]->CopyToGpu(&reinterpret_cast<cxx::BVH<Real_t> *>(ptr)[id]);
  }
  return ptr;
#else
  VECGEOM_LOG(error) << "Cannot initialize BVH device: CUDA is not configured";
  return nullptr;
#endif
}

cuda::BVH<BVHManager::Real_t> const *BVHManager::GetDeviceBVH()
{
#ifdef VECGEOM_CUDA_INTERFACE
  return cuda::GetDeviceBVHBuffer<Real_t>();
#else
  return nullptr;
#endif
}

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom
