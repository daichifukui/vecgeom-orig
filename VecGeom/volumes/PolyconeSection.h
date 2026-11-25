/*
 * ConeStruct.h
 *
 *  Created on: May 11, 2017
 *      Author: Raman Sehgal
 */
#ifndef VECGEOM_POLYCONESECTION_H_
#define VECGEOM_POLYCONESECTION_H_

#include "VecGeom/volumes/RadialConeStruct.h"

#include <type_traits>

namespace vecgeom {

// helper structure to encapsulate a section

struct PolyconeSection {
  VECCORE_ATT_HOST_DEVICE
  PolyconeSection() : fShift(0.0), fTubular(0), fConvex(0) {}

  RadialConeStruct<Precision> fSolid;
  Precision fShift;
  bool fTubular;
  bool fConvex; // True when the outer face supports the complete polycone RZ contour.
};

static_assert(std::is_trivially_copyable<PolyconeSection>::value,
              "PolyconeSection must stay a trivially copyable view");
} // namespace vecgeom

#endif
