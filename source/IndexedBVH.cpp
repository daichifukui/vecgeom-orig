/// \file IndexedBVH.cpp
/// \brief Host/device transfer support for IndexedBVH (see base/IndexedBVH.h).
///
/// Started June 2026 by Sandro Wenzel (sandro.wenzel@cern.ch) and Tristan Wenzel
/// (tristan.wenzel@cern.ch).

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
  int *dBoxToDaughter = nullptr;

  // Three flat POD arrays (vs. five for BVH): packed nodes, the primitive-id permutation, and the
  // per-primitive AABBs. Host and device node types share their layout, so sizeof() the host one.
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

  DevicePtr<cuda::IndexedBVH<Real_t>> dBVH(addr);
  dBVH.Construct(fRootId, fNPrim, fNNodes, dNodes, dPrimId, dAABBs, dBoxToDaughter);
  return dBVH;
}

template DevicePtr<cuda::IndexedBVH<float>> IndexedBVH<float>::CopyToGpu(void *) const;
template DevicePtr<cuda::IndexedBVH<double>> IndexedBVH<double>::CopyToGpu(void *) const;
#endif // VECGEOM_CUDA_INTERFACE

} // namespace VECGEOM_IMPL_NAMESPACE

#ifdef VECCORE_CUDA
namespace cxx {

template void DevicePtr<cuda::IndexedBVH<float>>::Construct(int, int, int, cuda::IndexedBVHNode<float> *, int *,
                                                            cuda::AABB<float> *, int *) const;
template void DevicePtr<cuda::IndexedBVH<double>>::Construct(int, int, int, cuda::IndexedBVHNode<double> *, int *,
                                                             cuda::AABB<double> *, int *) const;

} // namespace cxx
#endif

} // namespace vecgeom
