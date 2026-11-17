// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// @file volumes/kernel/EllipticalConeImplementation.h
/// @brief Navigation kernels for the elliptical cone primitive.
/// @author Raman Sehgal, Evgueni Tcherniaev

#ifndef VECGEOM_VOLUMES_KERNEL_ELLIPTICALCONEIMPLEMENTATION_H_
#define VECGEOM_VOLUMES_KERNEL_ELLIPTICALCONEIMPLEMENTATION_H_

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/volumes/EllipticalConeStruct.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include <VecCore/VecCore>

#include <cstdio>
#include <iomanip>

namespace vecgeom {

VECGEOM_DEVICE_FORWARD_DECLARE(struct EllipticalConeImplementation;);
VECGEOM_DEVICE_DECLARE_CONV(struct, EllipticalConeImplementation);

template <typename T>
struct EllipticalConeStruct;
inline namespace VECGEOM_IMPL_NAMESPACE {

/// @brief Implements classification, distance, safety, and normal queries for an elliptical cone.
/// @details The lateral surface is evaluated in scaled cone coordinates,
/// `(x/dx)^2 + (y/dy)^2 = (z - dz)^2`, and intersected with the two z cuts.
/// Distance kernels solve the resulting quadratic and then clip the accepted
/// interval against the z planes and the physical lower nappe.
struct EllipticalConeImplementation {

  template <MemSpace M>

  using PlacedShape_t    = PlacedEllipticalConeT<M>;
  using UnplacedStruct_t = EllipticalConeStruct<Precision>;
  template <MemSpace M>
  using UnplacedVolume_t = UnplacedEllipticalConeT<M>;

  // The conservative lateral safety bounds physical normal distance from below.
  // Refine only its near-zero band; at the axis the minimum-slope bound is exact.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool InLateralBand(UnplacedStruct_t const &cone, Real_v px,
                                                                         Real_v py, Real_v rho, Real_v ds)
  {
    if (Abs(ds) >= kTolerance) return false;
    if (rho == Real_v(0.)) return true;
    const Real_v gx       = px * cone.invDx;
    const Real_v gy       = py * cone.invDy;
    const Real_v residual = ds * rho;
    const Real_v tol      = kTolerance * cone.cosAxisMin;
    return residual * residual < tol * tol * (gx * gx + gy * gy + rho * rho);
  }

  // Near a generator or a double apex root, solve at the apex plane and clip
  // the lower nappe to the caps. Keep this correction separate to limit ordinary-query live
  // state; request the cap flag only when exit-normal information is needed.
  template <typename Real_v>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static Real_v GeneratorExit(UnplacedStruct_t const &cone,
                                                                             Vector3D<Real_v> const &point,
                                                                             Vector3D<Real_v> const &direction,
                                                                             bool *hitZ = nullptr)
  {
    const Real_v px = point.x() * cone.invDx, py = point.y() * cone.invDy;
    const Real_v pz = point.z() - cone.fDz;
    const Real_v vx = direction.x() * cone.invDx, vy = direction.y() * cone.invDy;
    const Real_v originalVz = direction.z(), Ar = vx * vx + vy * vy;
    Real_v vz        = originalVz;
    const bool tinyA = Abs(Ar - vz * vz) < Real_v(2. * kEpsilon) * vz * vz;
    const Real_v Br = px * vx + py * vy, B0 = Br - pz * vz;
    const Real_v rho = Sqrt(px * px + py * py);
    if (tinyA && Abs(B0) <= Real_v(2. * kEpsilon) * Max(Abs(Br), Abs(pz * vz)) &&
        InLateralBand(cone, px, py, rho, (rho + pz) * cone.cosAxisMin))
      return Real_v(0.);
    if (tinyA) vz += Abs(vz) * Real_v(2. * kEpsilon);
    const Real_v offset = -pz / originalVz;
    const Real_v qx = px + offset * vx, qy = py + offset * vy;
    const Real_v vr = Sqrt(Ar), A = (vr - vz) * (vr + vz);
    const Real_v B = qx * vx + qy * vy, C = qx * qx + qy * qy;
    const Real_v D = B * B - A * C;
    if (D < Real_v(0.)) return Real_v(0.);
    const Real_v tmp = -B - CopySign(Sqrt(D), B);
    const Real_v t1  = tmp / A + offset;
    Real_v t2        = tmp != Real_v(0.) ? C / tmp : Real_v(0.);
    if (tinyA && B != Real_v(0.)) t2 = -C / (Real_v(2.) * B);
    t2 += offset;
    const Real_v tmin = Min(t1, t2), tmax = Max(t1, t2);
    const Real_v cap   = CopySign(Real_v(cone.fZCut), originalVz);
    const Real_v tzout = (cap - point.z()) / originalVz;
    Real_v tout        = tzout;
    if (A >= Real_v(0.)) {
      if ((pz + vz * tmax >= Real_v(0.) && tzout > tmax) || (pz >= Real_v(0.) && vz >= Real_v(0.))) return Real_v(0.);
      tout = Min(tout, tmax);
    } else if (vz > Real_v(0.)) {
      tout = Min(tout, tmin);
    }
    if (hitZ) *hitZ = tout == tzout;
    return Max(Real_v(0.), tout);
  }

  /// @brief Store the supporting normal for a selected elliptical-cone exit.
  /// @tparam Real_v Scalar floating-point type used by the distance kernel.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param distance Returned exit distance.
  /// @param hitZ True when a z-cut plane supplied the exit.
  /// @param[out] hitInfo Non-null requested normal destination and supporting-plane result.
  /// @details A truncated elliptical cone is convex, so its cap and lateral
  /// gradient normals both define supporting exit planes.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SetExitHit(UnplacedStruct_t const &ellipticalcone,
                                                                      Vector3D<Real_v> const &point,
                                                                      Vector3D<Real_v> const &direction,
                                                                      Real_v distance, bool hitZ,
                                                                      SurfaceHitView<Real_v> *hitInfo)
  {
    if (hitInfo->WantsNormal()) {
      const Vector3D<Real_v> hit = point + distance * direction;
      Vector3D<Real_v> normal;
      if (hitZ) {
        normal.Set(Real_v(0.), Real_v(0.), Sign(hit.z()));
      } else {
        normal.Set(hit.x() * ellipticalcone.invDx * ellipticalcone.invDx,
                   hit.y() * ellipticalcone.invDy * ellipticalcone.invDy, ellipticalcone.fDz - hit.z());
        if (normal.Mag2() > Real_v(0.))
          normal.Normalize();
        else
          normal.Set(Real_v(0.), Real_v(0.), Real_v(1.)); // The cut can coincide with the apex.
      }
      hitInfo->SetNormal(normal);
    }
    hitInfo->SetLeftBehind(true);
  }

  /// @brief Tests whether a point is not outside the elliptical cone.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param[out] inside Set to true for inside or surface points.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Contains(UnplacedStruct_t const &ellipticalcone,
                                                                    Vector3D<Real_v> const &point, bool &inside)
  {
    bool unused = false, outside = false;
    GenericKernelForContainsAndInside<Real_v, false>(ellipticalcone, point, unused, outside);
    inside = !outside;
  }

  /// @brief Classifies a point against the elliptical cone.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param[out] inside Set to `kInside`, `kSurface`, or `kOutside`.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(UnplacedStruct_t const &ellipticalcone,
                                                                  Vector3D<Real_v> const &point, Inside_t &inside)
  {
    bool completelyinside = false, completelyoutside = false;
    GenericKernelForContainsAndInside<Real_v, true>(ellipticalcone, point, completelyinside, completelyoutside);
    inside = Inside_t(EInside::kSurface);
    if (completelyoutside) inside = Inside_t(EInside::kOutside);
    if (completelyinside) inside = Inside_t(EInside::kInside);
  }

  /// @brief Shared scalar classification predicate for `Contains` and `Inside`.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @tparam ForInside Whether the inside classification band is required.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param[out] completelyinside Set when the point is inside beyond tolerance.
  /// @param[out] completelyoutside Set when the point is outside beyond tolerance.
  template <typename Real_v, bool ForInside>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void GenericKernelForContainsAndInside(
      UnplacedStruct_t const &ellipticalcone, Vector3D<Real_v> const &point, bool &completelyinside,
      bool &completelyoutside)
  {
    Real_v px     = point.x() * ellipticalcone.invDx;
    Real_v py     = point.y() * ellipticalcone.invDy;
    Real_v pz     = point.z();
    Real_v rho    = Sqrt(px * px + py * py);
    Real_v hp     = rho + pz;
    Real_v ds     = (hp - ellipticalcone.fDz) * ellipticalcone.cosAxisMin;
    Real_v dz     = Abs(pz) - ellipticalcone.fZCut;
    Real_v safety = Max(ds, dz);

    completelyoutside = safety > kTolerance;
    if (ForInside) completelyinside = safety < -kTolerance;
    if (Abs(ds) < kTolerance && dz < kTolerance) {
      const bool onLateral = InLateralBand(ellipticalcone, px, py, rho, ds);
      completelyoutside |= ds > Real_v(0.) && !onLateral;
      if (ForInside) completelyinside |= ds < Real_v(0.) && !onLateral && dz < -kTolerance;
    }
    return;
  }

  /// @brief Computes the distance from an outside point to the cone boundary.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param direction Unit direction in local coordinates.
  /// @param stepMax Unused step limit kept for the common volume interface.
  /// @param[out] distance Entry distance, or `kInfLength` when no forward entry is found.
  /// @details The method solves the lateral quadratic in scaled coordinates and
  /// clips the candidate interval to the z cuts. Far points moving toward the
  /// cone are translated closer to the bounding sphere before solving to reduce
  /// roundoff, and the reported distance includes that offset.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToIn(UnplacedStruct_t const &ellipticalcone,
                                                                        Vector3D<Real_v> const &point,
                                                                        Vector3D<Real_v> const &direction,
                                                                        Real_v const & /*stepMax*/, Real_v &distance)
  {
    Real_v kTwoEpsilon = 2. * kEpsilon;
    distance           = Real_v(kInfLength);
    Real_v offset(0.);
    Vector3D<Real_v> p(point);

    // Move point closer, if required
    Real_v Rfar2(1024. * ellipticalcone.fRsph * ellipticalcone.fRsph); // 1024 = 32 * 32
    if ((p.Mag2() > Rfar2) && (direction.Dot(p) < Real_v(0.))) offset = p.Mag() - Real_v(2.) * ellipticalcone.fRsph;
    p += offset * direction;

    // Special cases to keep in mind:
    //   0) Point is on the surface and leaving the solid
    //   1) Trajectory is parallel to the surface (A = 0, single root at t = -C/2B)
    //   2) No intersection (D < 0) or touch (D < eps) with lateral surface
    //   3) Exception: when the trajectory traverses the apex (D < eps) and A < 0
    //      then always there is an intersection with the solid

    // Set working variables, transform elliptical cone to cone
    Real_v px        = p.x() * ellipticalcone.invDx;
    Real_v py        = p.y() * ellipticalcone.invDy;
    Real_v pz        = p.z();
    Real_v pz0       = p.z() - ellipticalcone.fDz; // pz if apex would be in origin
    const Real_v sfz = Abs(pz) - ellipticalcone.fZCut;
    Real_v nz        = Sqrt(px * px + py * py);
    const Real_v sfr = (nz + pz0) * ellipticalcone.cosAxisMin;
    // Decide the band before forming the quadratic to limit live intermediates.
    const bool onLateral = InLateralBand(ellipticalcone, px, py, nz, sfr);
    Real_v vx            = direction.x() * ellipticalcone.invDx;
    Real_v vy            = direction.y() * ellipticalcone.invDy;
    Real_v vz            = direction.z();

    // Compute coefficients of the quadratic equation: A t^2 + 2B t + C = 0
    Real_v Ar = vx * vx + vy * vy;
    Real_v Br = px * vx + py * vy;
    Real_v Cr = px * px + py * py;
    // 1) Check if A = 0
    // If so, slightly modify vz to avoid degeneration of the quadratic equation
    // The magnitude of vz will be modified in a way that preserves correct behavior when 0) point is leaving the solid
    Real_v vzvz = vz * vz;
    bool tinyA  = Abs(Ar - vzvz) < kTwoEpsilon * vzvz;
    if (tinyA) vz += Abs(vz) * kTwoEpsilon;

    Real_v Az = vz * vz;
    Real_v Bz = pz0 * vz;
    Real_v A  = Ar - Az;
    Real_v B  = Br - Bz;
    Real_v B0 = Br - pz0 * direction.z(); // B calculated with original v.z()
    Real_v C  = Cr - pz0 * pz0;
    Real_v D  = B * B - A * C;
    // Shift near-generator and nearly coincident apex roots to avoid cancellation.
    // For A < 0, the discriminant at the apex plane is B^2 + |A| C.
    Real_v rootOffset = Real_v(0.);
    if ((Abs(A) < Real_v(1.e-2) * Ar || (A < Real_v(0.) && Abs(D) < Real_v(1.e-2) * B * B)) &&
        direction.z() != Real_v(0.)) {
      rootOffset      = -pz0 / direction.z();
      const Real_v qx = px + rootOffset * vx, qy = py + rootOffset * vy;
      const Real_v vr = Sqrt(Ar);
      A               = (vr - vz) * (vr + vz);
      B = B0 = qx * vx + qy * vy;
      C      = qx * qx + qy * qy;
      D      = B * B - A * C;
    }

    // 0) Check if point is leaving the solid
    if (Abs(p.x()) + Abs(p.y()) < Real_v(0.1) * kHalfTolerance) nz = Real_v(1.);
    Real_v pzA           = pz0 + ellipticalcone.dApex; // slightly shifted apex position for "flying away" check
    Real_v lateralMotion = Br + nz * vz;
    bool done =
        (sfz > -kTolerance && pz * vz >= Real_v(0.)) ||
        ((sfr >= Real_v(0.) || onLateral) && lateralMotion >= Real_v(0.)) ||
        (pz0 * ellipticalcone.cosAxisMin > -kHalfTolerance && (Cr - pzA * pzA) <= Real_v(0.) && A >= Real_v(0.));
    // lateralMotion is nz times the lateral-surface derivative; scale the tolerance by the same factor.
    done |= sfz < kTolerance && onLateral && lateralMotion >= -kHalfTolerance * nz;

    // 2) Check if scratching (D < eps & A > 0) or no intersection (D < 0)
    // 3) if (D < eps & A < 0) then trajectory traverses the apex area - continue calculation
    if (sfr <= Real_v(0.) && D < Real_v(0.)) D = Real_v(0.);
    done |= (D < Real_v(0.)) || ((D < kTwoEpsilon * B * B) && (A >= Real_v(0.)));
    if (done) return;

    // Find intersection with Z planes
    Real_v invz  = Real_v(-1.) / NonZero(direction.z());
    Real_v dz    = CopySign(Real_v(ellipticalcone.fZCut), invz);
    Real_v tzin  = (pz - dz) * invz;
    Real_v tzout = (pz + dz) * invz;

    // Find roots of the quadratic equation
    Real_v tmp = -B - CopySign(Sqrt(D), B);
    Real_v t1  = tmp / A;
    Real_v t2(0.);
    if (tmp != Real_v(0.)) t2 = C / tmp;
    if (tinyA && B != Real_v(0.)) t2 = -C / (Real_v(2.) * B0); // A ~ 0, t = -C / 2B
    t1 += rootOffset;
    t2 += rootOffset;
    Real_v tmin = Min(t1, t2);
    Real_v tmax = Max(t1, t2);

    // Set default - intersection with lower nappe (A > 0)
    Real_v trin  = tmin;
    Real_v trout = tmax;
    // Check if intersection with upper nappe only, return infinity
    done |= (A >= Real_v(0.) && pz0 + vz * tmin >= Real_v(0.));
    if (done) return;

    // Check if intersection with both nappes (A < 0)
    if (A < Real_v(0.)) {
      trin  = Real_v(-kInfLength);
      trout = Real_v(kInfLength);
      if (vz < Real_v(0.)) trin = tmax;
      if (vz > Real_v(0.)) trout = tmin;
    }

    // Set distance
    // No special check for inside points, distance for inside points will be negative
    Real_v tin  = Max(tzin, trin);
    Real_v tout = Min(tzout, trout);
    if ((tout - tin) >= kHalfTolerance) distance = tin + offset;
  }

  /// @brief Computes the distance from an inside point to leave the cone.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param direction Unit direction in local coordinates.
  /// @param stepMax Unused step limit kept for the common volume interface.
  /// @param[out] distance Exit distance, `0` for tolerated no-exit/tangent cases, or `-1` for outside starts.
  /// @param[out] hitInfo Optional exit-normal destination and supporting-plane result.
  /// @details The lateral quadratic is clipped against the two z planes. The
  /// upper nappe is rejected because it is not part of the physical solid; when
  /// both nappes are intersected, only the forward lower-nappe exit candidate is used.
  /// A requested normal reuses the selected cap or lateral candidate.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOut(UnplacedStruct_t const &ellipticalcone,
                                                                         Vector3D<Real_v> const &point,
                                                                         Vector3D<Real_v> const &direction,
                                                                         Real_v const & /* stepMax */, Real_v &distance,
                                                                         SurfaceHitView<Real_v> *hitInfo = nullptr)
  {
    if (hitInfo) hitInfo->Clear();

    Real_v kTwoEpsilon = 2. * kEpsilon;
    distance           = Real_v(0.);

    // Special cases to keep in mind:
    //   0) Point is on the surface and leaving the solid
    //   1) Trajectory is parallel to the surface (A = 0, single root at t = -C/2B)
    //   2) No intersection (D < 0) or touch (D < eps) with lateral surface
    //   3) Exception: when the trajectory traverses the apex (D < eps) and A < 0
    //      then always there is an intersection with the solid

    // Set working variables, transform elliptical cone to cone
    Real_v px  = point.x() * ellipticalcone.invDx;
    Real_v py  = point.y() * ellipticalcone.invDy;
    Real_v pz  = point.z();
    Real_v pz0 = pz - ellipticalcone.fDz; // pz if apex would be in origin
    Real_v rho = Sqrt(px * px + py * py);
    Real_v hp  = rho + pz;
    Real_v sfr = (hp - ellipticalcone.fDz) * ellipticalcone.cosAxisMin;
    Real_v sfz = Abs(pz) - ellipticalcone.fZCut;

    // Check if point is outside
    bool outside = sfz > kTolerance || (sfr > Real_v(0.) && !InLateralBand(ellipticalcone, px, py, rho, sfr));
    if (outside) {
      distance = Real_v(-1.);
      return;
    }

    // Compute coefficients of the quadratic equation: A t^2 + 2B t + C = 0
    Real_v vx = direction.x() * ellipticalcone.invDx;
    Real_v vy = direction.y() * ellipticalcone.invDy;
    Real_v vz = direction.z();
    Real_v Ar = vx * vx + vy * vy;
    if (Abs(Ar - vz * vz) < Real_v(1.e-2) * Ar && vz != Real_v(0.)) {
      bool hitZ = false;
      distance  = GeneratorExit(ellipticalcone, point, direction, hitInfo ? &hitZ : nullptr);
      if (hitInfo) SetExitHit(ellipticalcone, point, direction, distance, hitZ, hitInfo);
      return;
    }

    Real_v Br = px * vx + py * vy;
    Real_v Cr = px * px + py * py;
    // Find intersection with Z planes
    Real_v tzout = kMaximum;
    if (vz != Real_v(0.)) tzout = (CopySign(Real_v(ellipticalcone.fZCut), vz) - pz) / direction.z();

    // An axial ray from the axis exits through a cut; no quadratic is needed.
    if (Cr == Real_v(0.) && Ar == Real_v(0.)) {
      distance = Max(Real_v(0.), tzout);
      if (hitInfo) SetExitHit(ellipticalcone, point, direction, distance, true, hitInfo);
      return;
    }

    // Near-degenerate directions have already used GeneratorExit.
    Real_v Az = vz * vz;
    Real_v Bz = pz0 * vz;
    Real_v A  = Ar - Az;
    Real_v B  = Br - Bz;
    Real_v C  = Cr - pz0 * pz0;
    Real_v D  = B * B - A * C;
    if (A < Real_v(0.) && Abs(D) < Real_v(1.e-2) * B * B && vz != Real_v(0.)) {
      bool hitZ = false;
      distance  = GeneratorExit(ellipticalcone, point, direction, hitInfo ? &hitZ : nullptr);
      if (hitInfo) SetExitHit(ellipticalcone, point, direction, distance, hitZ, hitInfo);
      return;
    }
    if (sfr <= Real_v(0.) && D < Real_v(0.)) D = Real_v(0.);

    // 2) Check if scratching (D < eps & A > 0) or no intersection (D < 0)
    // 3) if (D < eps & A < 0) then trajectory traverses the apex area - continue calculation
    bool done = false;
    done |= (D < Real_v(0.)) || (D < kTwoEpsilon * B * B && A >= Real_v(0.));
    if (done) {
      if (hitInfo) {
        const bool onLateral = InLateralBand(ellipticalcone, px, py, rho, sfr);
        const bool onZ       = Abs(sfz) < kTolerance;
        // A tolerated point above an apex cut is on the unphysical nappe.
        // Prefer an outward/tangent cap plane; its support does not degenerate.
        const bool exitingCap = onZ && point.z() * direction.z() >= Real_v(0.);
        if (onLateral || onZ) SetExitHit(ellipticalcone, point, direction, distance, exitingCap, hitInfo);
      }
      return;
    }

    // Find roots of the quadratic equation
    Real_v tmp = -B - CopySign(Sqrt(D), B);
    Real_v t1  = tmp / A;
    Real_v t2(0.);
    if (tmp != Real_v(0.)) t2 = C / tmp;
    Real_v tmin = Min(t1, t2);
    Real_v tmax = Max(t1, t2);

    // Set default - intersection with lower nappe (A > 0)
    Real_v trout = tmax;
    // Check if intersection with upper nappe only or flying away, return 0
    done |= ((A >= Real_v(0.) && pz0 + vz * tmax >= Real_v(0.)) || (pz0 >= Real_v(0.) && vz >= Real_v(0.)));
    if (done) {
      if (hitInfo) {
        const bool onLateral  = InLateralBand(ellipticalcone, px, py, rho, sfr);
        const bool onZ        = Abs(sfz) < kTolerance;
        const bool exitingCap = onZ && point.z() * direction.z() >= Real_v(0.);
        if (onLateral || onZ) SetExitHit(ellipticalcone, point, direction, distance, exitingCap, hitInfo);
      }
      return;
    }

    // Check if intersection with both nappes (A < 0)
    if (A < Real_v(0.)) {
      trout = Real_v(kInfLength);
      if (vz > Real_v(0.)) trout = tmin;
    }

    // A backward exit from an accepted surface start means it is already outside.
    distance = Max(Real_v(0.), Min(tzout, trout));
    if (hitInfo) SetExitHit(ellipticalcone, point, direction, distance, tzout <= trout, hitInfo);
  }

  /// @brief Computes an outside safety estimate to the elliptical cone.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param[out] safety Maximum of the lateral and z-cut outside distances, clamped to zero in tolerance.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToIn(UnplacedStruct_t const &ellipticalcone,
                                                                      Vector3D<Real_v> const &point, Real_v &safety)
  {
    Real_v px  = point.x() * ellipticalcone.invDx;
    Real_v py  = point.y() * ellipticalcone.invDy;
    Real_v pz  = point.z();
    Real_v rho = Sqrt(px * px + py * py);
    Real_v hp  = rho + pz;
    Real_v ds  = (hp - ellipticalcone.fDz) * ellipticalcone.cosAxisMin;
    Real_v dz  = Abs(pz) - ellipticalcone.fZCut;
    safety     = Max(ds, dz);
    if (Abs(safety) < kTolerance) {
      const bool onLateral = InLateralBand(ellipticalcone, px, py, rho, ds);
      if ((ds <= Real_v(0.) || onLateral) && (dz > -kTolerance || onLateral)) safety = Real_v(0.);
    }
  }

  /// @brief Computes an inside safety estimate to the elliptical cone boundary.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param[out] safety Minimum of the lateral and z-cut inside distances, clamped to zero in tolerance.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToOut(UnplacedStruct_t const &ellipticalcone,
                                                                       Vector3D<Real_v> const &point, Real_v &safety)
  {
    Real_v px  = point.x() * ellipticalcone.invDx;
    Real_v py  = point.y() * ellipticalcone.invDy;
    Real_v pz  = point.z();
    Real_v rho = Sqrt(px * px + py * py);
    Real_v hp  = rho + pz;
    Real_v ds  = (ellipticalcone.fDz - hp) * ellipticalcone.cosAxisMin;
    Real_v dz  = ellipticalcone.fZCut - Abs(pz);
    safety     = Min(ds, dz);
    if (Abs(safety) < kTolerance) {
      const bool onLateral = InLateralBand(ellipticalcone, px, py, rho, ds);
      if ((ds >= Real_v(0.) || onLateral) && (dz < kTolerance || onLateral)) safety = Real_v(0.);
    }
  }

  /// @brief Returns the outward normal for a point on the elliptical cone boundary.
  /// @tparam Real_v Scalar floating-point type used by the query.
  /// @param ellipticalcone Cached unplaced cone data.
  /// @param point Point in local coordinates.
  /// @param[out] valid Set to false when the point is not within surface tolerance.
  /// @return Unit normal on the closest boundary; edge normals average the adjacent surfaces.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Vector3D<Real_v> NormalKernel(
      UnplacedStruct_t const &ellipticalcone, Vector3D<Real_v> const &point, bool &valid)
  {
    // Computes the normal on a surface and returns it as a unit vector
    //   In case if the point is further than kTolerance from the surface, set valid=false
    //   Must return a valid vector (even if the point is not on the surface)
    //
    //   On an edge provide an average normal of the corresponding base and lateral surface
    Vector3D<Real_v> normal(0., 0., 0.);
    valid = true;

    // Check z planes
    Real_v px        = point.x();
    Real_v py        = point.y();
    Real_v pz        = point.z();
    Real_v dz        = Abs(pz) - ellipticalcone.fZCut;
    const bool onCap = Abs(dz) < kTolerance;
    if (onCap) normal[2] = Sign(pz);

    // Check lateral surface
    Real_v nx         = px * ellipticalcone.invDx * ellipticalcone.invDx;
    Real_v ny         = py * ellipticalcone.invDy * ellipticalcone.invDy;
    const Real_v rho2 = px * nx + py * ny;
    if (rho2 == Real_v(0.)) {
      // The lateral gradient is undefined on the axis. Test the actual axial
      // distance, and use the cap or symmetric apex normal without normalization.
      const Real_v ds = (pz - ellipticalcone.fDz) * ellipticalcone.cosAxisMin;
      valid           = onCap || (Abs(ds) < kTolerance && dz < kTolerance);
      return Vector3D<Real_v>(Real_v(0.), Real_v(0.), onCap || ds <= dz ? Sign(pz) : Real_v(1.));
    }
    const Real_v rho = Sqrt(rho2);
    Vector3D<Real_v> nside(nx, ny, rho);
    Real_v ds = (rho + pz - ellipticalcone.fDz) * ellipticalcone.cosAxisMin;
    // Reuse the physical gradient in the squared normal-distance band.
    const Real_v residual = ds * rho;
    const Real_v tol      = kTolerance * ellipticalcone.cosAxisMin;
    if (residual * residual < tol * tol * (nx * nx + ny * ny + rho * rho) && dz < kTolerance) {
      // Only a cap rim needs the normalized sum of two surface normals.
      nside = nside.Unit();
      return onCap ? (normal + nside).Unit() : nside;
    }

    // Check if done
    if (onCap && ds <= Real_v(0.)) return normal;

    // Point is not on the surface - normally, this should never be
    // Return normal to the nearest surface
    valid     = false;
    normal[2] = Sign(pz);
    if (ds > dz) normal = nside.Unit();
    return normal;
  }
};
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_KERNEL_ELLIPTICALCONEIMPLEMENTATION_H_
