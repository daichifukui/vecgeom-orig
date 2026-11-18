/// \file Vector.cpp
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "VecGeom/base/Vector.h"
#include "VecGeom/volumes/VolumesFwd.h"

namespace vecgeom {

#ifdef VECCORE_CUDA

template size_t DevicePtr<Vector<Precision>>::SizeOf();
template void DevicePtr<Vector<Precision>>::Construct(DevicePtr<Precision> const arr, const size_t size) const;
template void DevicePtr<Vector<Precision>>::Construct(DevicePtr<Precision> const arr, const size_t size,
                                                      const size_t maxsize) const;

template size_t DevicePtr<Vector<VPlacedVolumeT<MemSpace::device> *>>::SizeOf();
template void DevicePtr<Vector<VPlacedVolumeT<MemSpace::device> *>>::Construct(
    DevicePtr<VPlacedVolumeT<MemSpace::device> *> const arr, const size_t size) const;
template void DevicePtr<Vector<VPlacedVolumeT<MemSpace::device> *>>::Construct(
    DevicePtr<VPlacedVolumeT<MemSpace::device> *> const arr, const size_t size, const size_t maxsize) const;

template size_t DevicePtr<Vector<VPlacedVolumeT<MemSpace::device> const *>>::SizeOf();
template void DevicePtr<Vector<VPlacedVolumeT<MemSpace::device> const *>>::Construct(
    DevicePtr<VPlacedVolumeT<MemSpace::device> const *> const arr, const size_t size) const;
template void DevicePtr<Vector<VPlacedVolumeT<MemSpace::device> const *>>::Construct(
    DevicePtr<VPlacedVolumeT<MemSpace::device> const *> const arr, const size_t size, const size_t maxsize) const;

#endif

} // namespace vecgeom
