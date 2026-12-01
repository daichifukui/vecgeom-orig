/// \file CudaManager.h
/// \brief Deprecated header: the device geometry manager is DeviceManager (DeviceManager.h).

#ifndef VECGEOM_MANAGEMENT_CUDAMANAGER_H_
#define VECGEOM_MANAGEMENT_CUDAMANAGER_H_

#include "VecGeom/management/DeviceManager.h"

namespace vecgeom {
using CudaManager [[deprecated("CudaManager is renamed DeviceManager (VecGeom/management/DeviceManager.h)")]] =
    DeviceManager;
} // namespace vecgeom

#endif // VECGEOM_MANAGEMENT_CUDAMANAGER_H_
