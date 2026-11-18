/// \file AOS3D.cpp
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#include "VecGeom/base/AOS3D.h"

#ifdef VECGEOM_ENABLE_CUDA
#include "VecGeom/backend/cuda/Interface.h"
#endif

namespace vecgeom {

#ifdef VECCORE_CUDA

template size_t DevicePtr<AOS3D<Precision>>::SizeOf();
template void DevicePtr<AOS3D<Precision>>::Construct(DevicePtr<Vector3D<Precision>> content, size_t size) const;

#endif

} // End namespace vecgeom
