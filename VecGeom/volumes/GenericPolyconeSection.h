/// @file GenericPolyconeSection.h
/// @brief Generic polycone z-section storage.
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_GENERICPOLYCONESECTION_H_
#define VECGEOM_GENERICPOLYCONESECTION_H_

#include "VecGeom/volumes/ConeStruct.h"
#include "VecGeom/volumes/CoaxialConesStruct.h"
#include "VecGeom/base/Span.h"

#include <type_traits>

namespace vecgeom {

/// @brief One z section of a generic polycone.
/// @details Generic polycones are decomposed into adjacent z intervals. Each
/// section views a shifted coaxial-cones helper describing the radial contours
/// in that interval. Navigation kernels transform polycone-local points by
/// `fShift` before forwarding to this helper.
struct GenericPolyconeSection {
  /// @brief Construct an empty section.
  VECCORE_ATT_HOST_DEVICE
  GenericPolyconeSection() : fCoaxialCones(0), fShift(0.0), fTubular(0), fConvex(0) {}

  /// Coaxial-cones helper describing the section-local radial contours.
  CoaxialConesStruct<Precision> *fCoaxialCones;

  /// Z shift from polycone coordinates to the section-local frame.
  double fShift;

  /// Whether the section is tubular.
  bool fTubular;

  /// Whether the section is convex with respect to the whole polycone.
  bool fConvex;

  /// Per-cone classification of outer faces that support the complete contour, viewing storage of the polycone.
  Span<const int> fOuterFaceSupports;

  /// Members a device image rewrites (see DeviceImage); the coaxial cones are owned
  template <class V>
  void Visit(V &v) const
  {
    v.Owned(fCoaxialCones);
    v(fOuterFaceSupports);
  }
};

static_assert(std::is_trivially_copyable<GenericPolyconeSection>::value,
              "GenericPolyconeSection must stay a trivially copyable view");
} // namespace vecgeom

#endif
