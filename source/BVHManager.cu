/// \file BVHManager.cu
/// \author Guilherme Amadio

#include "VecGeom/management/BVHManager.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/navigation/BVHSafetyEstimator.h"

#include "VecGeom/base/Assert.h"

namespace vecgeom {
inline namespace cuda {
/**
 * @brief Allocate and publish the device array of IndexedBVHs.
 * @tparam Real_t Hierarchy storage precision.
 * @param n Number of device hierarchy objects.
 * @return Allocated device-array base address, also stored in `dBVH<Real_t>`.
 */
template <typename Real_t>
inline IndexedBVH<Real_t> *AllocateDeviceIndexedBVHBuffer(size_t n)
{
  IndexedBVH<Real_t> *ptr = nullptr;
  VECGEOM_DEVICE_API_CALL(Malloc((void **)&ptr, n * sizeof(IndexedBVH<Real_t>)));
  VECGEOM_DEVICE_API_CALL(MemcpyToSymbol(dBVH<Real_t>, &ptr, sizeof(ptr)));
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  return ptr;
}

/**
 * @brief Read back the published IndexedBVH device-array address.
 * @tparam Real_t Hierarchy storage precision.
 * @return Device-array base address stored in `dBVH<Real_t>`.
 */
template <typename Real_t>
inline IndexedBVH<Real_t> *GetDeviceIndexedBVHBuffer()
{
  IndexedBVH<Real_t> *ptr = nullptr;
  VECGEOM_DEVICE_API_CALL(MemcpyFromSymbol(&ptr, dBVH<Real_t>, sizeof(ptr)));
  return ptr;
}

#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
template <typename Real_t>
inline BVH<Real_t> *AllocateDeviceLegacyBVHBuffer(size_t n)
{
  BVH<Real_t> *ptr = nullptr;
  VECGEOM_DEVICE_API_CALL(Malloc((void **)&ptr, n * sizeof(BVH<Real_t>)));
  VECGEOM_DEVICE_API_CALL(MemcpyToSymbol(dLegacyBVH<Real_t>, &ptr, sizeof(ptr)));
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  return ptr;
}

template <typename Real_t>
inline BVH<Real_t> *GetDeviceLegacyBVHBuffer()
{
  BVH<Real_t> *ptr = nullptr;
  VECGEOM_DEVICE_API_CALL(MemcpyFromSymbol(&ptr, dLegacyBVH<Real_t>, sizeof(ptr)));
  return ptr;
}
#endif

// Temporary hack (used already in LogicalVolume.cpp) implementing the Instance functionality
// on device for BVHSafetyEstimator and BVHNavigatorV in the absence of the corresponding
// implementation files
VECCORE_ATT_DEVICE
BVHSafetyEstimator *gBVHSafetyEstimator = nullptr;

VECCORE_ATT_DEVICE
VSafetyEstimator *BVHSafetyEstimator::Instance()
{
  if (gBVHSafetyEstimator == nullptr) gBVHSafetyEstimator = new BVHSafetyEstimator();
  return gBVHSafetyEstimator;
}

template IndexedBVH<float> *AllocateDeviceIndexedBVHBuffer<float>(size_t);
template IndexedBVH<double> *AllocateDeviceIndexedBVHBuffer<double>(size_t);

template IndexedBVH<float> *GetDeviceIndexedBVHBuffer<float>();
template IndexedBVH<double> *GetDeviceIndexedBVHBuffer<double>();

#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
template BVH<float> *AllocateDeviceLegacyBVHBuffer<float>(size_t);
template BVH<double> *AllocateDeviceLegacyBVHBuffer<double>(size_t);

template BVH<float> *GetDeviceLegacyBVHBuffer<float>();
template BVH<double> *GetDeviceLegacyBVHBuffer<double>();
#endif

} // namespace cuda
} // namespace vecgeom
