/*
 * ScaledShapeStruct.h
 *
 *  Created on: 22.08.2016
 *      Author: mgheata
 */

#ifndef VECGEOM_VOLUMES_SCALEDSHAPESTRUCT_H_
#define VECGEOM_VOLUMES_SCALEDSHAPESTRUCT_H_
#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Scale3D.h"

namespace vecgeom {

/**
 * A plain struct without member functions to encapsulate just the parameters
 * of the scaled shape
 */
template <MemSpace M, typename T = double>
struct ScaledShapeStructT {
  VPlacedVolumeT<M> const *fPlaced; /// Need a placed volume for the navigation interface
  Scale3D fScale;                   /// Scale object

  /// Members a device image rewrites (see DeviceImage)
  template <class V>
  void Visit(V &v) const
  {
    v(fPlaced);
  }

  VECCORE_ATT_HOST_DEVICE
  ScaledShapeStructT() : fPlaced(nullptr), fScale() {}

  VECCORE_ATT_HOST_DEVICE
  ScaledShapeStructT(VPlacedVolumeT<M> const *placed, Precision sx, Precision sy, Precision sz)
      : fPlaced(placed), fScale(sx, sy, sz)
  {
  }
};
VECGEOM_MEMSPACE_ALIASES_1T(ScaledShapeStruct, = double)
} // namespace vecgeom

#endif
