/// \file NavStateFwd.h
/// \author Andrei Gheata (andrei.gheata@cern.ch)
/// \date 12.03.2014

#ifndef VECGEOM_NAVIGATION_NAVSTATEFWD_H_
#define VECGEOM_NAVIGATION_NAVSTATEFWD_H_

#include "VecGeom/base/Cuda.h"
#include "VecGeom/base/Config.h"

#ifdef VECGEOM_USE_NAVTUPLE
#define NavigationStateImpl NavStateTuple
#else
#define NavigationStateImpl NavStateIndex
#endif
namespace vecgeom {

class NavStateTuple;
class NavStateIndex;
/// Navigation state: plain data (indices only), the same type on host and device
using NavigationState = NavigationStateImpl;
VECGEOM_FLAVORLESS(NavigationState)

} // namespace vecgeom

#undef NavigationStateImpl

#endif // VECGEOM_NAVIGATION_NAVSTATEFWD_H_
