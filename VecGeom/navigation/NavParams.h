//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/navigation/NavParams.h
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/MemSpace.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/PlacedVolume.h"

namespace vecgeom {

// Placed volumes are different types on host and device
template <MemSpace M>
using PlacedVolume = MemSpaceCond_t<M, vecgeom::VPlacedVolumeT<vecgeom::MemSpace::host>,
                                    vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>>;

//! NavView setup for host or device code
template <MemSpace M>
struct NavParams {
  //! World pointer used in \c UnknownPath initialization
  PlacedVolume<M> const *world{nullptr};
};

} // namespace vecgeom
