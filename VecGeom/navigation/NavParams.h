//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/navigation/NavParams.h
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/MemSpace.h"
#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/PlacedVolume.h"

namespace vecgeom {

VECGEOM_HOST_FORWARD_DECLARE(class VPlacedVolume;);
VECGEOM_DEVICE_FORWARD_DECLARE(class VPlacedVolume;);

// Placed volumes are different types on host and device
template <MemSpace M>
using PlacedVolume = MemSpaceCond_t<M, vecgeom::cxx::VPlacedVolume, vecgeom::cuda::VPlacedVolume>;

//! NavView setup for host or device code
template <MemSpace M>
struct NavParams {
  //! World pointer used in \c UnknownPath initialization
  PlacedVolume<M> const *world{nullptr};
};

} // namespace vecgeom
