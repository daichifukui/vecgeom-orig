//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/volumes/VolumesFwd.h
//! \brief Forward declarations of volume classes templated on the memory space
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/Cuda.h"
#include "VecGeom/base/MemSpace.h"

namespace vecgeom {

#ifdef VECCORE_CUDA
namespace cxx {
#else
inline namespace cxx {
#endif
class CudaManager;
} // namespace cxx

template <MemSpace M>
class VUnplacedVolumeT;
VECGEOM_MEMSPACE_ALIASES(VUnplacedVolume)
template <MemSpace M>
class VPlacedVolumeT;
VECGEOM_MEMSPACE_ALIASES(VPlacedVolume)
template <MemSpace M>
class LogicalVolumeT;
VECGEOM_MEMSPACE_ALIASES(LogicalVolume)

} // namespace vecgeom
