#pragma once

#include "VecGeom/base/Cuda.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/base/SOA3D.h"
#include "VecGeom/volumes/SurfaceHitDispatch.h"
#include <algorithm>
#include "VecGeom/base/Assert.h"

#ifdef VECGEOM_DISTANCE_DEBUG
#include "VecGeom/volumes/utilities/ResultComparator.h"
#endif

namespace vecgeom {

// putting a forward declaration by hand
// VECGEOM_DEVICE_DECLARE_CONV_TEMPLATE_1t_2v(class, SpecializedVolImplHelper, typename, TranslationCode,
//                                            translation::kGeneric, RotationCode, rotation::kGeneric);

template <MemSpace M, class Specialization>
class SpecializedVolImplHelperT;

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <class Specialization>
class SpecializedVolImplHelperT<MemSpace::native, Specialization>
    : public Specialization::template PlacedShape_t<MemSpace::native> {

  using PlacedShape_t    = typename Specialization::template PlacedShape_t<MemSpace::native>;
  using UnplacedVolume_t = typename Specialization::template UnplacedVolume_t<MemSpace::native>;

public:
#ifndef VECCORE_CUDA
  SpecializedVolImplHelperT(VPlacedVolume const *other)
      : PlacedShape_t(other->GetName(), other->GetLogicalVolume(), other->GetTransformation())
  {
  }

  SpecializedVolImplHelperT(char const *const label, LogicalVolume const *const logical_volume,
                            Transformation3D const *const transformation)
      : PlacedShape_t(label, logical_volume, transformation)
  {
  }

  SpecializedVolImplHelperT(char const *const label, LogicalVolume *const logical_volume,
                            Transformation3D const *const transformation)
      : PlacedShape_t(label, logical_volume, transformation)
  {
  }

  SpecializedVolImplHelperT(LogicalVolume const *const logical_volume, Transformation3D const *const transformation)
      : SpecializedVolImplHelperT("", logical_volume, transformation)
  {
  }

  // this constructor mimics the constructor from the Unplaced solid
  // it ensures that placed volumes can be constructed just like ordinary Geant4/ROOT solids
  template <typename... ArgTypes>
  SpecializedVolImplHelperT(char const *const label, ArgTypes... params)
      : SpecializedVolImplHelperT(label, new LogicalVolume(new UnplacedVolume_t(params...)),
                                  &Transformation3D::kIdentity)
  {
  }

#else // Compiling for CUDA
  VECCORE_ATT_DEVICE SpecializedVolImplHelperT(LogicalVolume const *const logical_volume,
                                               Transformation3D const *const transformation, const unsigned int id,
                                               const int copy_no, const int child_id)
      : PlacedShape_t(logical_volume, transformation, id, copy_no, child_id)
  {
  }
#endif
  using PlacedShape_t::Contains;
  using PlacedShape_t::DistanceToIn;
  using PlacedShape_t::DistanceToOut;
  using PlacedShape_t::Inside;
  using PlacedShape_t::PlacedShape_t;
  using PlacedShape_t::SafetyToIn;
  using PlacedShape_t::SafetyToOut;
  using PlacedShape_t::UnplacedContains;

  virtual int MemorySize() const override { return sizeof(*this); }

  VECCORE_ATT_HOST_DEVICE
  virtual EnumInside Inside(Vector3D<Precision> const &point) const override
  {
    Inside_t output;
    Transformation3D const *tr = this->GetTransformation();
    Specialization::Inside(*this->GetUnplacedStruct(), tr->Transform<Precision>(point), output);
    return (EnumInside)output;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual bool Contains(Vector3D<Precision> const &point) const override
  {
    bool output(false);
    Transformation3D const *tr = this->GetTransformation();
    Vector3D<Precision> lp     = tr->Transform<Precision>(point);
    Specialization::Contains(*this->GetUnplacedStruct(), lp, output);
    return output;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual bool Contains(Vector3D<Precision> const &point, Vector3D<Precision> &localPoint) const override
  {
    bool output(false);
    Transformation3D const *tr = this->GetTransformation();
    localPoint                 = tr->Transform<Precision>(point);
    Specialization::Contains(*this->GetUnplacedStruct(), localPoint, output);
#ifdef VECGEOM_DISTANCE_DEBUG
    DistanceComparator::CompareUnplacedContains(this, output, localPoint);
#endif
    return output;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual Precision DistanceToIn(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                                 const Precision stepMax = kInfLength) const override
  {
    VECGEOM_ASSERT(direction.IsNormalized() && " direction not normalized in call to DistanceToIn ");
    Precision output(kInfLength);
    Transformation3D const *tr = this->GetTransformation();
    Specialization::DistanceToIn(*this->GetUnplacedStruct(), tr->Transform(point), tr->TransformDirection(direction),
                                 stepMax, output);
#ifdef VECGEOM_DISTANCE_DEBUG
    DistanceComparator::CompareDistanceToIn(this, output, point, direction, stepMax);
#endif
    return output;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual Precision PlacedDistanceToOut(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                                        const Precision stepMax = kInfLength) const override
  {
    VECGEOM_ASSERT(direction.IsNormalized() && " direction not normalized in call to PlacedDistanceToOut ");
    Transformation3D const *tr = this->GetTransformation();
    Precision output(-1.);
    Specialization::DistanceToOut(*this->GetUnplacedStruct(), tr->Transform(point), tr->TransformDirection(direction),
                                  stepMax, output);

#ifdef VECGEOM_DISTANCE_DEBUG
    DistanceComparator::CompareDistanceToOut(this, output, tr->Transform(point), tr->TransformDirection(direction),
                                             stepMax);
#endif
    return output;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual Precision PlacedDistanceToOut(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                                        const Precision stepMax, SurfaceHitView<Precision> *hit_info) const override
  {
    VECGEOM_ASSERT(direction.IsNormalized() && " direction not normalized in call to PlacedDistanceToOut ");
    if (!hit_info) return PlacedDistanceToOut(point, direction, stepMax);

    hit_info->Clear();
    Transformation3D const *tr         = this->GetTransformation();
    Vector3D<Precision> localPoint     = tr->Transform(point);
    Vector3D<Precision> localDirection = tr->TransformDirection(direction);
    Vector3D<Precision> localNormal(0.); // stays zero unless the kernel reports an exit normal
    SurfaceHitView<Precision> localHitInfo;
    localHitInfo.fNormal = hit_info->WantsNormal() ? &localNormal : nullptr;
    Precision output     = -1.;
    if constexpr (SurfaceHitDispatch::HasDistanceToOutWithHit<Specialization, typename Specialization::UnplacedStruct_t,
                                                              Precision>::value) {
      Specialization::DistanceToOut(*this->GetUnplacedStruct(), localPoint, localDirection, stepMax, output,
                                    &localHitInfo);
    } else {
      output = this->GetUnplacedVolume()->DistanceToOut(localPoint, localDirection, stepMax, &localHitInfo);
    }
    hit_info->SetLeftBehind(localHitInfo.fLeftBehind);
    if (hit_info->WantsNormal() && localNormal.Mag2() > Precision(0.)) {
      hit_info->SetNormal(tr->InverseTransformDirection(localNormal));
    }

#ifdef VECGEOM_DISTANCE_DEBUG
    DistanceComparator::CompareDistanceToOut(this, output, localPoint, localDirection, stepMax);
#endif
    return output;
  }

  VECCORE_ATT_HOST_DEVICE
  virtual Precision SafetyToIn(Vector3D<Precision> const &point) const override
  {
    Precision output(kInfLength);
    Transformation3D const *tr     = this->GetTransformation();
    Vector3D<Precision> localPoint = tr->Transform(point);
    Specialization::SafetyToIn(*this->GetUnplacedStruct(), localPoint, output);
    return output;
  }

}; // End class SpecializedVolImplHelper

VECGEOM_MEMSPACE_ALIASES_1T(SpecializedVolImplHelper, )
} // namespace vecgeom
