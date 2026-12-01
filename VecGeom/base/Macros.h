//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/base/Macros.h
//! \brief Macro function definitions used throughout VecGeom
/*!
 * \note The  \c __CLANGD__ and \c __DOXYGEN__ macros are not defined by the
 *tools but must be set by the build system. For clang, add to your \c .clangd file:
  <code>
  CompileFlags:
   Add: [-D__CLANGD__]
  </code>
 * and for Doxygen,
  <code>
  PREDEFINED = __DOXYGEN__=0x011100
  </code>
 * (where the version number is encoded as a hexadecimal).
 */
//---------------------------------------------------------------------------//
#pragma once

#include <VecCore/CUDA.h>

//! Enable a function's use in device code as well as host
#define VECGEOM_FUNCTION VECCORE_ATT_HOST_DEVICE

/*!
 * \def VECGEOM_DEVICE_SOURCE
 *
 * Defined and true if building a HIP or CUDA source file. This is a generic
 * replacement for \c __CUDACC__ .
 */
/*!
 * \def VECGEOM_DEVICE_COMPILE
 *
 * Defined and true if building device code in HIP or CUDA. This is a generic
 * replacement for \c __CUDA_ARCH__ .
 */
#if defined(__CUDACC__) || defined(__HIP__)
#define VECGEOM_DEVICE_SOURCE 1
#elif defined(__DOXYGEN__) || defined(__CLANGD__)
#define VECGEOM_DEVICE_SOURCE 0
#endif

#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define VECGEOM_DEVICE_COMPILE 1
#elif defined(__DOXYGEN__) || defined(__CLANGD__)
#define VECGEOM_DEVICE_COMPILE 0
#endif

/*!
 * \def VECGEOM_EMIT_DEFINITIONS
 *
 * False only in the host pass of a translation unit compiled with
 * \c VECGEOM_DEVICE_ONLY_TU: VecGeom sources compiled by the device compiler,
 * whose host code always comes from the host compiler. Source files wrap their
 * definitions in it so that the device compiler emits no host code that the
 * host compiler also emits. Declarations, device variables and kernel launch
 * code stay outside the guard.
 */
#if defined(VECGEOM_DEVICE_ONLY_TU) && (defined(__CUDACC__) || defined(__HIP__)) && \
    !(defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
#define VECGEOM_EMIT_DEFINITIONS 0
#else
#define VECGEOM_EMIT_DEFINITIONS 1
#endif

/*!
 * \def VECGEOM_DISCARD
 *
 * The argument is an unevaluated operand which will generate no code but force
 * the expression to be used. This can be used in place of the \code
 * [[maybe_unused]] \endcode attribute, which actually generates warnings in
 * older versions of GCC.
 */
#define VECGEOM_DISCARD(CODE) static_cast<void>(sizeof(CODE));
