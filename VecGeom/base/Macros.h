//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/base/Macros.h
//! \brief Macro function definitions used throughout VecGeom
//---------------------------------------------------------------------------//
#pragma once

#include <VecCore/CUDA.h>

//! Enable a function's use in device code as well as host
#define VECGEOM_FUNCTION VECCORE_ATT_HOST_DEVICE
