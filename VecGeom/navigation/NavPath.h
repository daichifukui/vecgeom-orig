//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/navigation/NavPath.h
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/Config.h"

#if VECGEOM_NAV == VECGEOM_NAV_INDEX
#include "VecGeom/base/Global.h"
#elif VECGEOM_NAV == VECGEOM_NAV_TUPLE
#include "NavTuple.h"
#endif

namespace vecgeom {
//---------------------------------------------------------------------------//

#if VECGEOM_NAV == VECGEOM_NAV_INDEX
using OpaqueNavPath = ::vecgeom::NavIndex_t;
#elif VECGEOM_NAV == VECGEOM_NAV_TUPLE
using OpaqueNavPath = ::vecgeom::NavTuple_t;
#endif

//! Tag struct to indicate point-in-volume location is to be performed
struct UnknownPath {};

//! Tag instance to imply "locate within world volume"
constexpr inline UnknownPath unknown_path{};

//! Tag struct to indicate an exact path is known
struct FullPath {
  OpaqueNavPath path{};
  bool boundary{false};
};

//---------------------------------------------------------------------------//
} // namespace vecgeom
