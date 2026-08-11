/// @file IndexedBVH.cpp
/// @brief Device-transfer support for the compact IndexedBVH representation.

#include "VecGeom/base/IndexedBVH.h"

#ifdef VECGEOM_CUDA_INTERFACE
#include "VecGeom/backend/cuda/Interface.h"
#include <stdexcept>
#endif

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

#ifdef VECGEOM_CUDA_INTERFACE
template <typename Real_t>
DevicePtr<cuda::IndexedBVH<Real_t>> IndexedBVH<Real_t>::CopyToGpu(void *addr) const
{
  if (!addr) throw std::logic_error("Cannot copy IndexedBVH into a null pointer!");

  cuda::IndexedBVHNode<Real_t> *dNodes;
  int *dPrimId;
  cuda::AABB<Real_t> *dAABBs;
  int *dBoxToDaughter                          = nullptr;
  cuda::IndexedBVHNode<Real_t> *dDaughterNodes = nullptr;
  int *dDaughterPrimId                         = nullptr;
  cuda::AABB<Real_t> *dDaughterAABBs           = nullptr;

  // The primary hierarchy is exactly three flat POD arrays: packed nodes, the primitive-id
  // permutation, and per-primitive AABBs. A split hierarchy adds one box-to-daughter map; only a
  // separately selected Safety hierarchy adds another node/permutation/AABB triplet. Host and
  // device node types share their layout, so use sizeof() on the host type.
  VECGEOM_DEVICE_API_CALL(Malloc((void **)&dNodes, fNNodes * sizeof(Node)));
  VECGEOM_DEVICE_API_CALL(Malloc((void **)&dPrimId, fNPrim * sizeof(int)));
  VECGEOM_DEVICE_API_CALL(Malloc((void **)&dAABBs, fNPrim * sizeof(AABB<Real_t>)));

  VECGEOM_DEVICE_API_CALL(
      Memcpy((void *)dNodes, (void *)fNodes, fNNodes * sizeof(Node), VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
  VECGEOM_DEVICE_API_CALL(
      Memcpy((void *)dPrimId, (void *)fPrimId, fNPrim * sizeof(int), VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
  VECGEOM_DEVICE_API_CALL(Memcpy((void *)dAABBs, (void *)fAABBs, fNPrim * sizeof(AABB<Real_t>),
                                 VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));

  if (fBoxToDaughter) {
    VECGEOM_DEVICE_API_CALL(Malloc((void **)&dBoxToDaughter, fNPrim * sizeof(int)));
    VECGEOM_DEVICE_API_CALL(Memcpy((void *)dBoxToDaughter, (void *)fBoxToDaughter, fNPrim * sizeof(int),
                                   VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
  }

  if (fDaughterNodes) {
    VECGEOM_DEVICE_API_CALL(Malloc((void **)&dDaughterNodes, fDaughterNNodes * sizeof(Node)));
    VECGEOM_DEVICE_API_CALL(Malloc((void **)&dDaughterPrimId, fNDaughter * sizeof(int)));
    VECGEOM_DEVICE_API_CALL(Malloc((void **)&dDaughterAABBs, fNDaughter * sizeof(AABB<Real_t>)));
    VECGEOM_DEVICE_API_CALL(Memcpy((void *)dDaughterNodes, (void *)fDaughterNodes, fDaughterNNodes * sizeof(Node),
                                   VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
    VECGEOM_DEVICE_API_CALL(Memcpy((void *)dDaughterPrimId, (void *)fDaughterPrimId, fNDaughter * sizeof(int),
                                   VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
    VECGEOM_DEVICE_API_CALL(Memcpy((void *)dDaughterAABBs, (void *)fDaughterAABBs, fNDaughter * sizeof(AABB<Real_t>),
                                   VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
  }

  DevicePtr<cuda::IndexedBVH<Real_t>> dBVH(addr);
  dBVH.Construct(fRootId, fNPrim, fNDaughter, fNNodes, dNodes, dPrimId, dAABBs, dBoxToDaughter, fDaughterNNodes,
                 dDaughterNodes, dDaughterPrimId, dDaughterAABBs);
  return dBVH;
}

template DevicePtr<cuda::IndexedBVH<float>> IndexedBVH<float>::CopyToGpu(void *) const;
template DevicePtr<cuda::IndexedBVH<double>> IndexedBVH<double>::CopyToGpu(void *) const;
#endif // VECGEOM_CUDA_INTERFACE

} // namespace VECGEOM_IMPL_NAMESPACE

#ifdef VECCORE_CUDA
namespace cxx {

template void DevicePtr<cuda::IndexedBVH<float>>::Construct(int, int, int, int, cuda::IndexedBVHNode<float> *, int *,
                                                            cuda::AABB<float> *, int *, int,
                                                            cuda::IndexedBVHNode<float> *, int *,
                                                            cuda::AABB<float> *) const;
template void DevicePtr<cuda::IndexedBVH<double>>::Construct(int, int, int, int, cuda::IndexedBVHNode<double> *, int *,
                                                             cuda::AABB<double> *, int *, int,
                                                             cuda::IndexedBVHNode<double> *, int *,
                                                             cuda::AABB<double> *) const;

} // namespace cxx
#endif

} // namespace vecgeom
