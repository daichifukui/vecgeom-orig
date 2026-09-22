/// \file NavStateFwd.h
/// \author Andrei Gheata (andrei.gheata@cern.ch)
/// \date 12.03.2014

#ifndef VECGEOM_NAVIGATION_NAVSTATEFWD_H_
#define VECGEOM_NAVIGATION_NAVSTATEFWD_H_

#include "VecGeom/base/Cuda.h"
#include "VecGeom/base/Config.h"

#ifdef VECGEOM_USE_NAVTUPLE
#define VECGEOM_NAV_STATE_IMPL NavStateTuple
#else
#define VECGEOM_NAV_STATE_IMPL NavStateIndex
#endif
namespace vecgeom {

VECGEOM_HOST_FORWARD_DECLARE(class VECGEOM_NAV_STATE_IMPL;);
VECGEOM_HOST_FORWARD_DECLARE(using NavigationState = VECGEOM_NAV_STATE_IMPL;);

VECGEOM_DEVICE_FORWARD_DECLARE(class VECGEOM_NAV_STATE_IMPL;);
VECGEOM_DEVICE_FORWARD_DECLARE(using NavigationState = VECGEOM_NAV_STATE_IMPL;);

class NavStateTuple;
inline namespace VECGEOM_IMPL_NAMESPACE {

class NavStateIndex;
using NavigationState = VECGEOM_NAV_STATE_IMPL;

} // namespace VECGEOM_IMPL_NAMESPACE

} // namespace vecgeom

#undef VECGEOM_NAV_STATE_IMPL

#endif // VECGEOM_NAVIGATION_NAVSTATEFWD_H_
