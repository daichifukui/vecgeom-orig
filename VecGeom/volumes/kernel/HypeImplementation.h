//===-- kernel/HypeImplementation.h - Instruction class definition -------*- C++ -*-===//
//
//                     GeantV - VecGeom
//
// This file is distributed under the LGPL
// License. See LICENSE.TXT for details.
//
//===----------------------------------------------------------------------===//
/// @file HypeImplementation.h
/// @brief Navigation kernels for the hyperboloid shape.
/// @author Marilena Bandieramonte (marilena.bandieramonte@cern.ch)

#ifndef VECGEOM_VOLUMES_KERNEL_HYPEIMPLEMENTATION_H_
#define VECGEOM_VOLUMES_KERNEL_HYPEIMPLEMENTATION_H_

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/volumes/kernel/BoxImplementation.h"
#include "VecGeom/volumes/HypeStruct.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include <VecCore/VecCore>
#include "VecGeom/volumes/HypeUtilities.h"
#include "VecGeom/volumes/kernel/shapetypes/HypeTypes.h"

// different SafetyToIn implementations
// #define ACCURATE_BB
#define ACCURATE_BC

namespace vecgeom {

VECGEOM_DEVICE_DECLARE_CONV_TEMPLATE(struct, HypeImplementation, typename);

template <typename T>
struct HypeStruct;
inline namespace VECGEOM_IMPL_NAMESPACE {

/// @brief Implements Hype navigation and classification kernels.
/// @details The template parameter selects whether the inner hyperbolic surface
/// is known to exist at compile time or must be checked from the runtime
/// `HypeStruct`.
template <typename hypeTypeT>
struct HypeImplementation {

  using UnplacedStruct_t = HypeStruct<Precision>;
  template <MemSpace M>
  using UnplacedVolume_t = SUnplacedHypeT<M, hypeTypeT>;
  template <MemSpace M>
  using PlacedShape_t = SPlacedHypeT<M, UnplacedVolume_t<M>>;

  /// @brief Fill the optional normal and supporting-plane result for a selected exit.
  /// @details Caps and zero-stereo outer cylinders support the complete solid.
  /// Hyperbolic and inner walls do not, but still report their outward normal
  /// (the surface gradient, negated on the inner wall).
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SetExitHit(
      UnplacedStruct_t const &hype, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction, Real_v distance,
      HypeUtilities::ExitSurface surface, SurfaceHitView<Real_v> *hitInfo)
  {
    bool const outerCylinder = surface == HypeUtilities::ExitSurface::kOuter && hype.fTOut2 == 0.;
    hitInfo->SetLeftBehind(surface == HypeUtilities::ExitSurface::kZ || outerCylinder);
    if (!hitInfo->WantsNormal()) return;

    if (surface == HypeUtilities::ExitSurface::kZ) {
      hitInfo->SetNormal(Vector3D<Real_v>(Real_v(0.), Real_v(0.), Sign(direction.z())));
    } else if (outerCylinder) {
      Vector3D<Real_v> const hit = point + distance * direction;
      Real_v const invRmax       = Real_v(1.) / Sqrt(hit.Perp2());
      hitInfo->SetNormal(Vector3D<Real_v>(hit.x() * invRmax, hit.y() * invRmax, Real_v(0.)));
    } else {
      Vector3D<Real_v> const hit = point + distance * direction;
      bool const inner           = surface == HypeUtilities::ExitSurface::kInner;
      Real_v const t2            = inner ? Real_v(hype.fTIn2) : Real_v(hype.fTOut2);
      Vector3D<Real_v> normal(hit.x(), hit.y(), -t2 * hit.z());
      if (inner) normal = -normal;
      // The gradient vanishes at the apex of a degenerate (rmin = 0) inner
      // surface, where no surface normal exists: fall back to the ray direction.
      const Real_v mag2 = normal.Mag2();
      hitInfo->SetNormal(mag2 > Real_v(0.) ? normal / Sqrt(mag2) : direction);
    }
  }

  /// @brief Test whether a local point is contained in or on the Hype.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param point Local point to test.
  /// @param[out] inside Set to true unless the point is completely outside.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Contains(UnplacedStruct_t const &hype,
                                                                    Vector3D<Real_v> const &point, bool &inside)
  {
    bool unused(false), outside(false);
    GenericKernelForContainsAndInside<Real_v, false>(hype, point, unused, outside);
    inside = !outside;
  }

  /// @brief Classify a local point as inside, outside, or surface.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param point Local point to classify.
  /// @param[out] inside Set to `kInside`, `kOutside`, or `kSurface`.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(UnplacedStruct_t const &hype,
                                                                  Vector3D<Real_v> const &point, Inside_t &inside)
  {
    inside = EInside::kSurface;
    bool completelyinside(false), completelyoutside(false);
    GenericKernelForContainsAndInside<Real_v, true>(hype, point, completelyinside, completelyoutside);
    if (completelyoutside) inside = EInside::kOutside;
    if (completelyinside) inside = EInside::kInside;
  }

  /// @brief Compute strict inside/outside flags for point classification.
  /// @details Classification combines z extent, outer hyperbolic surface, and
  /// the optional inner hyperbolic surface. Points in tolerance bands can leave
  /// both flags false.
  /// @tparam Real_v Floating-point scalar type.
  /// @tparam ForInside When true, also compute the strict-inside flag.
  /// @param hype Hype runtime data.
  /// @param point Local point to classify.
  /// @param[out] completelyinside Set when the point is strictly inside.
  /// @param[out] completelyoutside Set when the point is clearly outside.
  template <typename Real_v, bool ForInside>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void GenericKernelForContainsAndInside(
      UnplacedStruct_t const &hype, Vector3D<Real_v> const &point, bool &completelyinside, bool &completelyoutside)
  {
    using namespace ::vecgeom::HypeTypes;
    completelyoutside = Abs(point.z()) > hype.fDz + kTolerance;
    if (completelyoutside) return;
    const Real_v r2    = point.Perp2();
    const Real_v oRad2 = hype.fRmax2 + hype.fTOut2 * point.z() * point.z();
    const bool onOuter =
        (ForInside || r2 > oRad2) && HypeUtilities::InSurfaceBand(r2, point.z(), hype.fRmax2, hype.fTOut2);
    completelyoutside = r2 > oRad2 && !onOuter;
    if (completelyoutside) return;
    if (ForInside) completelyinside = Abs(point.z()) < hype.fDz - kTolerance && r2 < oRad2 && !onOuter;
    if (checkInnerSurfaceTreatment<hypeTypeT>(hype)) {
      const Real_v iRad2 = hype.fRmin2 + hype.fTIn2 * point.z() * point.z();
      const bool onInner =
          (ForInside || r2 < iRad2) && HypeUtilities::InSurfaceBand(r2, point.z(), hype.fRmin2, hype.fTIn2);
      completelyoutside = r2 < iRad2 && !onInner;
      if (ForInside) completelyinside &= r2 > iRad2 && !onInner;
    }
  }

private:
  // Local quadratic solve; distant entry retains its separate approach offset.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToInLocal(UnplacedStruct_t const &hype,
                                                                             Vector3D<Real_v> const &point,
                                                                             Vector3D<Real_v> const &direction,
                                                                             Real_v const & /*stepMax*/,
                                                                             Real_v &distance)
  {
    using namespace ::vecgeom::HypeTypes;
    Real_v absZ = Abs(point.z());
    distance    = kInfLength;
    Real_v zDist(kInfLength), dist(kInfLength);
    Real_v r = point.Perp2();

    bool surfaceCond = HypeUtilities::IsPointOnSurfaceAndMovingInside<Real_v, hypeTypeT>(hype, point, direction);
    if (surfaceCond) {
      distance = Real_v(0.);
      return;
    }

    bool cond = HypeUtilities::IsCompletelyInside<Real_v, hypeTypeT>(hype, point);
    if (cond) {
      distance = Real_v(-1.0);
      return;
    }

    bool isPointAboveOrBelowHypeAndGoingInside = (absZ > hype.fDz) && (point.z() * direction.z() < Real_v(0.));
    Real_v rp2(0.);
    if (isPointAboveOrBelowHypeAndGoingInside) {
      bool hittingZPlane =
          HypeUtilities::GetPointOfIntersectionWithZPlane<Real_v, hypeTypeT, true>(hype, point, direction, zDist);
      if (hittingZPlane) {
        distance = zDist;
        return;
      }
      Real_v x = point.x() + zDist * direction.x();
      Real_v y = point.y() + zDist * direction.y();
      rp2      = x * x + y * y;
    }

    bool hittingOuterSurfaceFromOutsideZRange = isPointAboveOrBelowHypeAndGoingInside && (rp2 >= hype.fEndOuterRadius2);
    bool hittingOuterSurfaceFromWithinZRange =
        ((r > ((hype.fRmax2 + hype.fTOut2 * absZ * absZ)))) && (absZ >= Real_v(0.)) && (absZ <= hype.fDz);

    cond = (hittingOuterSurfaceFromOutsideZRange || hittingOuterSurfaceFromWithinZRange ||
            (HypeUtilities::IsPointOnOuterSurfaceAndMovingOutside<Real_v>(hype, point, direction))) &&
           HypeHelpers<Real_v, true, false>::GetPointOfIntersectionWithHyperbolicSurface(hype, point, direction, dist);
    if (cond) distance = dist;

    if (checkInnerSurfaceTreatment<hypeTypeT>(hype)) {
      if (cond) return;
      bool hittingInnerSurfaceFromOutsideZRange =
          isPointAboveOrBelowHypeAndGoingInside && (rp2 <= hype.fEndInnerRadius2);
      bool hittingInnerSurfaceFromWithinZRange =
          (r < ((hype.fRmin2 + hype.fTIn2 * absZ * absZ))) && (absZ >= Real_v(0.)) && (absZ <= hype.fDz);

      // If it hits inner hyperbolic surface then distance will be the distance to inner hyperbolic surface
      // Or if the point is on the inner Hyperbolic surface but going out then the distance will be the distance to
      // opposite inner hyperbolic surface.
      cond = (hittingInnerSurfaceFromOutsideZRange || hittingInnerSurfaceFromWithinZRange ||
              (HypeUtilities::IsPointOnInnerSurfaceAndMovingOutside<Real_v, hypeTypeT>(hype, point, direction))) &&
             HypeHelpers<Real_v, true, true>::GetPointOfIntersectionWithHyperbolicSurface(hype, point, direction, dist);
      if (cond) distance = dist;
    }
  }

  // Isolate distant setup and its offset from the ordinary local solve.
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE static void DistanceToInFar(UnplacedStruct_t const &hype,
                                                                             Vector3D<Real_v> const &point,
                                                                             Vector3D<Real_v> const &direction,
                                                                             Real_v &distance)
  {
    // The pad keeps the approached point outside the solid surface band.
    const BoxStruct<Precision> box(hype.fEndOuterRadius + 2. * kTolerance, hype.fEndOuterRadius + 2. * kTolerance,
                                   hype.fDz + 2. * kTolerance);
    Real_v offset;
    BoxImplementation::DistanceToIn(box, point, direction, Real_v(kInfLength), offset);
    distance = InfinityLength<Real_v>();
    if (offset >= InfinityLength<Real_v>()) return;
    const Vector3D<Real_v> nearPoint = point + offset * direction;
    DistanceToInLocal(hype, nearPoint, direction, Real_v(kInfLength), distance);
    if (distance >= 0. && distance < InfinityLength<Real_v>()) distance += offset;
  }

public:
  /// @brief Compute the first valid entry distance.
  /// @details Surface starts moving into material return zero, clearly inside
  /// starts return `-1`, and misses keep `kInfLength`. Candidate hits are
  /// checked against the z caps and active inner/outer hyperbolic surfaces.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param initialPoint Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Unused by this implementation.
  /// @param[out] distance Entry distance, `0`, `-1`, or `kInfLength`.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToIn(UnplacedStruct_t const &hype,
                                                                        Vector3D<Real_v> const &initialPoint,
                                                                        Vector3D<Real_v> const &direction,
                                                                        Real_v const &stepMax, Real_v &distance)
  {
    // Distant quadratic error grows as epsilon * distance^2 / radius.
    // Approach the padded bbox only beyond the precision budget and eight bounding radii.
    const Real_v point2 = initialPoint.Mag2();
    if (point2 > (kTolerance / (64. * kEpsilonT<Real_v>)) * hype.fRmax &&
        point2 > 64. * (hype.fEndOuterRadius2 + hype.fDz2))
      DistanceToInFar(hype, initialPoint, direction, distance);
    else
      DistanceToInLocal(hype, initialPoint, direction, stepMax, distance);
  }

  /// @brief Compute the first valid exit distance.
  /// @details Surface starts moving out of material return zero, clearly
  /// outside starts return `-1`, and misses keep `kInfLength`. Exit candidates
  /// are the z cap, outer hyperbolic surface, and optional inner surface.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param stepMax Unused by this implementation.
  /// @param[out] distance Exit distance, `0`, `-1`, or `kInfLength`.
  /// @param[out] hitInfo Optional exit-normal destination and supporting-plane result.
  template <typename Real_v, bool RecordHitInfo, bool BandAware = true>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOutImpl(
      UnplacedStruct_t const &hype, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction,
      Real_v const & /* stepMax */, Real_v &distance, SurfaceHitView<Real_v> *hitInfo)
  {
    using namespace ::vecgeom::HypeTypes;
    if constexpr (RecordHitInfo) hitInfo->Clear();
    distance = kInfLength;
    Real_v zDist(kInfLength), dist(kInfLength);

    HypeUtilities::ExitSurface hitSurface = HypeUtilities::ExitSurface::kNone;
    bool cond;
    int outerSide = 2, innerSide = 2;
    if constexpr (RecordHitInfo) {
      hitSurface = HypeUtilities::SelectSurfaceExit<Real_v, hypeTypeT>(hype, point, direction);
      cond       = hitSurface != HypeUtilities::ExitSurface::kNone;
    } else if constexpr (BandAware) {
      // A wall band start: decide each wall's band side once, for the zero exit and for the roots.
      const Real_v rho2 = point.Perp2();
      if (HypeUtilities::InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2))
        outerSide = HypeUtilities::HyperbolicBandSide<Real_v, false>(hype, point, direction);
      if (checkInnerSurfaceTreatment<hypeTypeT>(hype) &&
          HypeUtilities::InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2))
        innerSide = HypeUtilities::HyperbolicBandSide<Real_v, true>(hype, point, direction);
      cond =
          Abs(point.z()) <= hype.fDz + kTolerance &&
          (HypeUtilities::CapExitNow<Real_v, hypeTypeT>(hype, point, direction) || outerSide == 1 || innerSide == -1);
    } else {
      // Not in a wall band: only a cap can give a zero exit.
      cond = HypeUtilities::CapExitNow<Real_v, hypeTypeT>(hype, point, direction);
    }
    if (cond) {
      distance = Real_v(0.);
      if constexpr (RecordHitInfo) {
        // Only the finite wall span can supply boundary-hit output.
        if (Abs(point.z()) < hype.fDz + kTolerance) SetExitHit(hype, point, direction, distance, hitSurface, hitInfo);
      }
      return;
    }

    cond = HypeUtilities::IsCompletelyOutside<Real_v, hypeTypeT>(hype, point);
    if (cond) {
      distance = Real_v(-1.);
      return;
    }

    HypeUtilities::GetPointOfIntersectionWithZPlane<Real_v, hypeTypeT, false>(hype, point, direction, zDist);
    // Clearly outside starts were rejected; a backward cap is a zero surface exit.
    if (zDist < Real_v(0.)) zDist = Real_v(0.);

    HypeHelpers<Real_v, false, false, BandAware>::GetPointOfIntersectionWithHyperbolicSurface(hype, point, direction,
                                                                                              dist, outerSide);
    if (dist < Real_v(0.)) dist = InfinityLength<Real_v>();
    distance = Min(zDist, dist);
    if constexpr (RecordHitInfo)
      hitSurface = zDist <= dist ? HypeUtilities::ExitSurface::kZ : HypeUtilities::ExitSurface::kOuter;

    if (checkInnerSurfaceTreatment<hypeTypeT>(hype)) {
      HypeHelpers<Real_v, false, true, BandAware>::GetPointOfIntersectionWithHyperbolicSurface(hype, point, direction,
                                                                                               dist, innerSide);
      if (dist < Real_v(0.)) dist = InfinityLength<Real_v>();
      if constexpr (RecordHitInfo) {
        if (dist < distance) hitSurface = HypeUtilities::ExitSurface::kInner;
      }
      distance = Min(distance, dist);
    }

    if constexpr (RecordHitInfo) SetExitHit(hype, point, direction, distance, hitSurface, hitInfo);
  }

  /// @brief Compute the first valid exit distance and optionally return a supporting normal.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param point Local point, expected inside or on the boundary.
  /// @param direction Unit local direction.
  /// @param stepMax Unused by this implementation.
  /// @param[out] distance Exit distance, or the existing wrong-side sentinel.
  /// @param[out] hitInfo Optional normal storage and supporting-plane result.
  /// @details Only caps and cylindrical outer walls set `leftBehind`. Every finite exit supplies a requested normal;
  /// wrong-side starts leave caller-owned normal storage untouched.
  /// Starts in a hyperbolic wall band: the band-aware root selection, kept out of the ordinary exit path.
  template <typename Real_v>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOutFromWallBand(
      UnplacedStruct_t const &hype, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction,
      Real_v const &stepMax, Real_v &distance)
  {
    DistanceToOutImpl<Real_v, false, true>(hype, point, direction, stepMax, distance, nullptr);
  }

  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOut(UnplacedStruct_t const &hype,
                                                                         Vector3D<Real_v> const &point,
                                                                         Vector3D<Real_v> const &direction,
                                                                         Real_v const &stepMax, Real_v &distance,
                                                                         SurfaceHitView<Real_v> *hitInfo = nullptr)
  {
    if (hitInfo)
      DistanceToOutImpl<Real_v, true>(hype, point, direction, stepMax, distance, hitInfo);
    else if (VECGEOM_UNLIKELY((HypeUtilities::InWallBand<Real_v, hypeTypeT>(hype, point))))
      DistanceToOutFromWallBand(hype, point, direction, stepMax, distance);
    else
      DistanceToOutImpl<Real_v, false, false>(hype, point, direction, stepMax, distance, nullptr);
  }

  /// @brief Compute safety from an exterior point to the Hype.
  /// @details Returns `-1` for clearly inside starts, zero for points in the
  /// classification tolerance region, and otherwise estimates the nearest cap
  /// or hyperbolic-surface approach.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param point Local point, expected outside.
  /// @param[out] safety Safety estimate to the solid.
  template <class Real_v>
  VECCORE_ATT_HOST_DEVICE static void SafetyToIn(UnplacedStruct_t const &hype, Vector3D<Real_v> const &point,
                                                 Real_v &safety)
  {
    Real_v absZ = Abs(point.z());
    Real_v r2   = point.Perp2();
    Real_v r    = Sqrt(r2);

    // New Simple Algo
    safety = 0.;
    // If point is inside then safety should be -1.
    bool compIn(false), compOut(false);
    GenericKernelForContainsAndInside<Real_v, true>(hype, point, compIn, compOut);
    if (!compIn && !compOut) return;

    if (compIn) {
      safety = Real_v(-1.0);
      return;
    }

    Real_v sigz = absZ - hype.fDz;
    if (sigz > kHalfTolerance) {
      if (r < hype.fEndOuterRadius && r > hype.fEndInnerRadius) {
        safety = sigz;
        return;
      }
      if (r > hype.fEndOuterRadius) {
        Real_v dr = r - hype.fEndOuterRadius;
        safety    = Sqrt(dr * dr + sigz * sigz);
        return;
      }
      if (r < hype.fEndInnerRadius) {
        Real_v dr      = r - hype.fEndInnerRadius;
        Real_v innerNz = hype.fDz * hype.fTIn2;
        // The rim is nearest when the displacement lies in its outward normal
        // cone. Otherwise the endcap tangent to the convex inner r(z) profile
        // gives a lower bound without another square root or division.
        if (sigz * hype.fEndInnerRadius < -dr * innerNz)
          safety = (sigz * innerNz - dr * hype.fEndInnerRadius) * hype.fEndInnerNormalInv;
        else
          safety = Sqrt(dr * dr + sigz * sigz);
        return;
      }
    }

    if (absZ > Real_v(0.) && absZ < hype.fDz) {
      Real_v outerRad2 = hype.fRmax2 + hype.fTOut2 * absZ * absZ;
      if (r2 > outerRad2) {
        safety = HypeUtilities::ApproxDistOutside<Real_v>(r, absZ, hype.fRmax, hype.fTOut);
        return;
      }

      Real_v innerRad2 = hype.fRmin2 + hype.fTIn2 * absZ * absZ;
      if (r2 < innerRad2) {
        safety = HypeUtilities::ApproxDistInside<Real_v>(r, absZ, hype.fRmin, hype.fTIn2);
      }
    }
  }

  /// @brief Compute safety from an interior point to leave the Hype.
  /// @details Returns `-1` for clearly outside starts, zero for points in the
  /// classification tolerance region, and otherwise the minimum of cap, outer
  /// surface, and optional inner-surface safety estimates.
  /// @tparam Real_v Floating-point scalar type.
  /// @param hype Hype runtime data.
  /// @param point Local point, expected inside.
  /// @param[out] safety Safety estimate to the boundary.
  template <class Real_v>
  VECCORE_ATT_HOST_DEVICE static void SafetyToOut(UnplacedStruct_t const &hype, Vector3D<Real_v> const &point,
                                                  Real_v &safety)
  {
    using namespace ::vecgeom::HypeTypes;
    safety      = Real_v(0.);
    Real_v r    = Sqrt(point.x() * point.x() + point.y() * point.y());
    Real_v absZ = Abs(point.z());
    bool inside(false), outside(false);

    GenericKernelForContainsAndInside<Real_v, true>(hype, point, inside, outside);
    if (!inside && !outside) return;

    if (outside) {
      safety = Real_v(-1.0);
      return;
    }

    Real_v distZ               = Abs(absZ - hype.fDz);
    Real_v distInner           = Real_v(0.);
    const bool hasInnerSurface = checkInnerSurfaceTreatment<hypeTypeT>(hype);
    if (hasInnerSurface) {
      distInner =
          hype.fStIn ? HypeUtilities::ApproxDistOutside<Real_v>(r, absZ, hype.fRmin, hype.fTIn) : (r - hype.fRmin);
    } else if (!hype.fStIn) {
      distInner = InfinityLength<Real_v>();
    }

    Real_v distOuter = HypeUtilities::ApproxDistInside<Real_v>(r, absZ, hype.fRmax, hype.fTOut2);
    safety           = Min(distInner, distOuter);
    safety           = Min(safety, distZ);
  }
};
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_KERNEL_HYPEIMPLEMENTATION_H_
