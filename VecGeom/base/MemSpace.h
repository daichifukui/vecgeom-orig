//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/base/MemSpace.h
//---------------------------------------------------------------------------//
#pragma once

#include "Macros.h"
#include <type_traits>

namespace vecgeom {

//! Memory location of data
enum class MemSpace {
  host,   //!< CPU memory
  device, //!< GPU memory
  mapped, //!< Unified virtual address space (both host and device)
  size_,
#if VECGEOM_DEVICE_SOURCE
  native = device, //!< When compiling CUDA files, \c device else \c host
#else
  native = host,
#endif
};

//! Switch between host or device type based on memspace
template <MemSpace M, class HT, class DT>
using MemSpaceCond_t = std::conditional_t<M == MemSpace::host, HT, std::conditional_t<M == MemSpace::device, DT, void>>;

} // namespace vecgeom
