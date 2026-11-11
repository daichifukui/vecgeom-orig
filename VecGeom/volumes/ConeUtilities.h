/// @file ConeUtilities.h
/// @brief Shared local predicates and distance helpers for cone kernels.
#ifndef VECGEOM_CONEUTILITIES_H_
#define VECGEOM_CONEUTILITIES_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/Wedge_Evolution.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/ConeStruct.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include "VecGeom/volumes/kernel/shapetypes/ConeTypes.h"
#include "VecGeom/volumes/kernel/TubeImplementation.h"
namespace vecgeom {

inline namespace VECGEOM_IMPL_NAMESPACE {

class UnplacedCone;
template <typename T>
struct ConeStruct;
using UnplacedStruct_t = ConeStruct<Precision>;

namespace ConeUtilities {

/// @brief Return the cached or runtime phi-span category used by sector tests.
/// @tparam ShapeType Cone shape tag carrying the phi-sector category.
/// @param volume Cone data with the runtime phi span for unknown-angle tags.
/// @return True for one-pi and smaller-than-pi sectors.
template <typename ShapeType>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsCyclicalSectorSmallerThanPi(UnplacedStruct_t const &volume)
{
  using namespace ::vecgeom::ConeTypes;
  if (SectorType<ShapeType>::value == kUnknownAngle) return volume.fDPhi <= kPi;
  return SectorType<ShapeType>::value == kOnePi || SectorType<ShapeType>::value == kSmallerThanPi;
}

/// @brief Return whether the cone phi sector contains a local `(x,y)` point.
/// @details The predicate uses only the signed cross products against the two
/// phi boundary rays. For spans up to pi both side tests must pass; for wider
/// sectors either side test is sufficient. The tolerance is explicit because
/// distance checks conventionally use `kTolerance`, while Inside-consistent
/// handoff checks use `kTolerance`.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ShapeType Cone shape tag carrying the phi-sector category.
/// @tparam onSurfaceT If true, test only whether the point is on a phi plane.
/// @tparam includeSurface If false, require a strict interior sector point.
/// @param volume Cone data with cached phi boundary rays.
/// @param x Local x coordinate.
/// @param y Local y coordinate.
/// @param[out] ret Result of the sector predicate.
/// @param tolerance Signed-side tolerance for the two phi boundary tests.
template <typename Real_v, typename ShapeType, bool onSurfaceT, bool includeSurface = true>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void PointInCyclicalSector(UnplacedStruct_t const &volume,
                                                                               Real_v const &x, Real_v const &y,
                                                                               bool &ret,
                                                                               Precision tolerance = kTolerance)
{
  Real_v startx = volume.fAlongPhi1x;
  Real_v starty = volume.fAlongPhi1y;
  Real_v endx   = volume.fAlongPhi2x;
  Real_v endy   = volume.fAlongPhi2y;

  Real_v startCheck = (-x * starty) + (y * startx);
  Real_v endCheck   = (-endx * y) + (endy * x);
  Real_v tol(tolerance);

  if (onSurfaceT) {
    ret = (Abs(startCheck) <= tol) || (Abs(endCheck) <= tol);
  } else {
    bool smallerthanpi = IsCyclicalSectorSmallerThanPi<ShapeType>(volume);
    if (smallerthanpi) {
      if (includeSurface)
        ret = (startCheck >= -tol) && (endCheck >= -tol);
      else
        ret = (startCheck >= tol) && (endCheck >= tol);
    } else {
      if (includeSurface)
        ret = (startCheck >= -tol) || (endCheck >= -tol);
      else
        ret = (startCheck >= tol) || (endCheck >= tol);
    }
  }
}

/// @brief Classify a point against the phi sector using Inside tolerances.
/// @details Points in the tolerance band of a phi plane leave both `inside` and
/// `outside` false so that `Inside` reports `kSurface`.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ShapeType Cone shape tag carrying the phi-sector category.
/// @param volume Cone data with cached phi boundary rays.
/// @param x Local x coordinate.
/// @param y Local y coordinate.
/// @param[out] inside True only for strictly inside sector points.
/// @param[out] outside True only for strictly outside sector points.
template <typename Real_v, typename ShapeType>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void ClassifyPointInCyclicalSector(UnplacedStruct_t const &volume,
                                                                                       Real_v const &x, Real_v const &y,
                                                                                       bool &inside, bool &outside)
{
  Real_v startx = volume.fAlongPhi1x;
  Real_v starty = volume.fAlongPhi1y;
  Real_v endx   = volume.fAlongPhi2x;
  Real_v endy   = volume.fAlongPhi2y;

  Real_v startCheck = (-x * starty) + (y * startx);
  Real_v endCheck   = (-endx * y) + (endy * x);
  Real_v zero(0.);
  Real_v tol(kTolerance);
  bool smallerthanpi = IsCyclicalSectorSmallerThanPi<ShapeType>(volume);

  if (smallerthanpi) {
    inside  = (startCheck > tol) && (endCheck > tol);
    outside = (startCheck < -tol) || (endCheck < -tol);
  } else {
    inside  = (startCheck > tol) || (endCheck > tol);
    outside = (startCheck < -tol) && (endCheck < -tol);
  }

  auto unresolved = !(inside || outside);
  if (!unresolved) return;

  bool onStartSurface = ((x * startx) + (y * starty) >= zero) && (Abs(startCheck) < tol);
  bool onEndSurface   = ((x * endx) + (y * endy) >= zero) && (Abs(endCheck) < tol);
  bool onSurface      = onStartSurface || onEndSurface;

  bool exactOutside = startCheck < zero;
  if (smallerthanpi) {
    exactOutside |= endCheck < zero;
  } else {
    exactOutside &= endCheck < zero;
  }

  outside |= !onSurface && exactOutside;
  inside |= !onSurface && !exactOutside;
}

/// @brief Return the inner or outer cone radius at a local z coordinate.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ForInnerRadius Selects `rmin(z)` when true and `rmax(z)` otherwise.
/// @param cone Cone data with cached slopes and offsets.
/// @param pointZ Local z coordinate.
/// @return Interpolated radius for the requested cone side.
template <typename Real_v, bool ForInnerRadius, typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Real_v GetRadiusOfConeAtPoint(ConeStructT const &cone,
                                                                                  Real_v const pointZ)
{

  if (ForInnerRadius) {
    if (cone.fRmin1 == cone.fRmin2) {
      return cone.fRmin1;
    } else {
      return cone.fInnerSlope * pointZ + cone.fInnerOffset;
    }

  } else {
    if (cone.fRmax1 == cone.fRmax2) {
      return cone.fRmax1;
    } else {
      return cone.fOuterSlope * pointZ + cone.fOuterOffset;
    }
  }
}

/// @brief Reject the radial extension of a finite cone's surface band near a cap.
/// @details The finite solid lies between its minimum inner and maximum outer
/// radii. Away from the caps, the ordinary conical band already implies these bounds.
/// @param cone Cone data.
/// @param absz Absolute local z coordinate.
/// @param radiusSquared Squared transverse radius.
/// @return True when the point exceeds a finite radial bound by more than kTolerance.
template <typename Real_v, typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsBeyondFiniteRadialBounds(ConeStructT const &cone,
                                                                                    Real_v absz, Real_v radiusSquared)
{
  if (absz < Real_v(cone.fDz - kTolerance)) return false;
  const Real_v outer = Real_v(Max(cone.fRmax1, cone.fRmax2) + kTolerance);
  const Real_v inner = Real_v(Max(Precision(0.), Min(cone.fRmin1, cone.fRmin2) - kTolerance));
  return radiusSquared > outer * outer || radiusSquared < inner * inner;
}

/// @brief Side a band start moves to: +1 into material, -1 out of it, 0 along the surface.
/// @details With F = rho^2 - r^2 = c + 2bt + at^2 along the ray, b decides unless the ray turns back (a*b < 0)
/// within the band and the cone's z range, or b is within its rounding bound: then the curvature a decides.
template <bool Inner, typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static int BandSide(ConeStructT const &cone,
                                                                 Vector3D<Precision> const &point,
                                                                 Vector3D<Precision> const &direction)
{
  const Precision r    = GetRadiusOfConeAtPoint<Precision, Inner>(cone, point.z());
  const Precision dirT = direction.z() * (Inner ? cone.fInnerSlope : cone.fOuterSlope);
  const Precision px = point.x() * direction.x(), py = point.y() * direction.y(), rt = r * dirT;
  const Precision b = px + py - rt;
  const Precision a = direction.Perp2() - dirT * dirT;
  // F shifted by the band edge on b's side, 2 tol r(z(t)), never reaches zero: the ray turns inside the band.
  bool turns = a * b < 0.;
  if (turns) {
    const Precision tol = (b > 0. ? 2. : -2.) * (Inner ? cone.fInnerTolerance : cone.fOuterTolerance);
    const Precision bh = b - 0.5 * tol * dirT, ch = point.Perp2() - r * r - tol * r;
    // It must also come back to its starting depth, at t = -2b/a, before leaving the cone's z range.
    turns = ch * a >= bh * bh && Abs(point.z() - 2. * b / a * direction.z()) <= cone.fDz;
  }
  const Precision side = !turns && Abs(b) > 4. * kEpsilon * (Abs(px) + Abs(py) + Abs(rt)) ? b : a;
  // Material lies at rho > r for the inner surface, rho < r for the outer one.
  const Precision into = Inner ? side : -side;
  return (into > 0.) - (into < 0.);
}

/// @brief Rounding bound of a direction's projection on a phi-face normal: below it the ray runs along the face.
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Real_v PhiMotionBound(Vector3D<Real_v> const &dir,
                                                                          Precision normal_x, Precision normal_y)
{
  return Real_v(4. * kEpsilon) * (Abs(dir.x() * normal_x) + Abs(dir.y() * normal_y));
}

/// @brief Intersect a trajectory with one cone phi plane.
/// @details Points on the phi plane lie on `s * (alongX, alongY)`. Points on
/// the trajectory lie on `(x, y) + t * (vx, vy)`, which gives
/// `t = (alongY * x - alongX * y) / (vy * alongX - vx * alongY)`. For two
/// non-colinear phi planes the hit must also stay on the positive half-line of
/// the chosen phi boundary.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ConeType Cone shape tag.
/// @tparam PositiveDirectionOfPhiVector Require the hit on the positive phi ray
/// when true.
/// @tparam insectorCheck True for DistanceToIn-style entering checks; false for
/// DistanceToOut-style exiting checks.
/// @tparam ConeStructT Cone data representation.
/// @param alongX Phi boundary ray x component.
/// @param alongY Phi boundary ray y component.
/// @param normal_x Inward phi-plane normal x component.
/// @param normal_y Inward phi-plane normal y component.
/// @param cone Cone data used for z and radial acceptance.
/// @param pos Local start point.
/// @param dir Local direction.
/// @param[out] dist Distance to the phi-plane hit or `kInfLength`.
/// @param[out] ok True only when the hit satisfies side, z, radial, and ray
/// acceptance checks.
template <typename Real_v, typename ConeType, bool PositiveDirectionOfPhiVector, bool insectorCheck,
          typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void PhiPlaneTrajectoryIntersection(
    Precision alongX, Precision alongY, Precision normal_x, Precision normal_y, ConeStructT const &cone,
    Vector3D<Real_v> const &pos, Vector3D<Real_v> const &dir, Real_v &dist, bool &ok)
{
  const Real_v zero(0.0);
  dist = kInfLength;

  // Wedge normals point towards the wedge interior, so the admissible side
  // depends on whether the caller is searching for an entering or exiting hit.
  const Real_v normalDot = (dir.x() * normal_x) + (dir.y() * normal_y);
  ok                     = (insectorCheck ? normalDot : -normalDot) > PhiMotionBound(dir, normal_x, normal_y);
  if (!ok) return;

  // Apply the tolerance to the plane distance, not along the ray: for shallow
  // rays a start within tolerance of the plane maps to a large negative root.
  // Reuse the admitted projection: independently fused equivalent products
  // can have opposite signs for a tangent ray. Admission excludes a zero divisor.
  const Real_v planeDistance = -(normal_x * pos.x() + normal_y * pos.y());
  dist                       = planeDistance / normalDot;
  if (dist < zero) {
    if (Abs(planeDistance) > Real_v(kTolerance)) {
      ok = false;
      return;
    }
    dist = zero;
  }

  if (insectorCheck) {
    Real_v hitx          = pos.x() + dist * dir.x();
    Real_v hity          = pos.y() + dist * dir.y();
    Real_v hitz          = pos.z() + dist * dir.z();
    Real_v r2            = (hitx * hitx) + (hity * hity);
    Real_v innerRadIrTol = GetRadiusOfConeAtPoint<Real_v, true>(cone, hitz) + kTolerance;
    Real_v outerRadIrTol = GetRadiusOfConeAtPoint<Real_v, false>(cone, hitz) - kTolerance;

    // Cap-band hits still own the phi plane, as for the conical roots.
    ok = Abs(hitz) < cone.fDz + kTolerance && (r2 >= innerRadIrTol * innerRadIrTol) &&
         (r2 <= outerRadIrTol * outerRadIrTol);
    if (!ok) return;

    // For cones with two distinct phi planes, keep only intersections on the
    // positive half-line of the chosen boundary ray.
    if (PositiveDirectionOfPhiVector) {
      ok = ((hitx * alongX) + (hity * alongY)) > zero;
    }
  } else {
    if (PositiveDirectionOfPhiVector) {
      Real_v hitx = pos.x() + dist * dir.x();
      Real_v hity = pos.y() + dist * dir.y();
      ok          = ((hitx * alongX) + (hity * alongY)) >= zero;
    }
  }
}

/// @brief Return the normal of the selected conical surface at a local point.
/// @details Inner-surface normals point toward the cone hole and outer-surface
/// normals point away from the solid.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ForInnerSurface Selects the inner conical side when true.
/// @param cone Cone data with cached normal factors.
/// @param point Local point on the requested conical surface.
/// @return Non-normalized outward normal for the requested solid side.
template <typename Real_v, bool ForInnerSurface, typename ConeStructT>
VECCORE_ATT_HOST_DEVICE static Vector3D<Real_v> GetNormal(ConeStructT const &cone, Vector3D<Real_v> const &point)
{
  Real_v rho = point.Perp();
  Vector3D<Real_v> norm(0., 0., 0.);

  if (ForInnerSurface) {
    Precision rmin1 = cone.fRmin1;
    Precision rmin2 = cone.fRmin2;
    if ((rmin1 == rmin2) && (rmin1 != 0.)) {
      norm.Set(-point.x(), -point.y(), 0.);
    } else {
      Precision secRMin = cone.fSecRMin;
      norm.Set(-point.x(), -point.y(), cone.fZNormInner * (rho * secRMin));
    }
  } else {
    Precision rmax1 = cone.fRmax1;
    Precision rmax2 = cone.fRmax2;
    if ((rmax1 == rmax2) && (rmax1 != 0.)) {
      norm.Set(point.x(), point.y(), 0.);
    } else {
      Precision secRMax = cone.fSecRMax;
      norm.Set(point.x(), point.y(), cone.fZNormOuter * (rho * secRMax));
    }
  }
  return norm;
}

/// @brief Check whether a point is on the selected conical surface.
/// @details Uses the same squared-radial tolerance band as cone classification
/// and normal selection so surface-start distance conventions stay aligned with
/// Inside/Contains boundary handling.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ForInnerSurface Selects the inner conical side when true.
/// @param cone Cone data with cached radial tolerances.
/// @param point Local point to test.
/// @return True when the point is within the selected radial tolerance band and
/// inside the z extent.
template <typename Real_v, bool ForInnerSurface, typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsOnConicalSurface(ConeStructT const &cone,
                                                                            Vector3D<Real_v> const &point)
{
  const Real_v rho           = point.Perp2();
  const Real_v coneRad       = GetRadiusOfConeAtPoint<Real_v, ForInnerSurface>(cone, point.z());
  const Real_v coneRad2      = coneRad * coneRad;
  const Precision tolerance  = (ForInnerSurface) ? cone.fInnerTolerance : cone.fOuterTolerance;
  const Real_v toleranceBand = Real_v(2. * tolerance) * coneRad;
  return (rho >= coneRad2 - toleranceBand) && (rho <= coneRad2 + toleranceBand) &&
         (Abs(point.z()) < (cone.fDz + kTolerance));
}

/// @brief Test whether a surface-start direction leaves the selected cone side.
/// @pre `point` is on the selected conical surface according to
/// `IsOnConicalSurface`.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ForInnerSurface Selects the inner conical side when true.
/// @param cone Cone data with cached normal factors.
/// @param point Local point on the selected conical surface.
/// @param direction Local direction.
/// @return True when the direction has a non-negative dot product with the
/// selected surface normal.
template <typename Real_v, bool ForInnerSurface, typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsMovingOutsideConicalSurface(
    ConeStructT const &cone, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction)
{
  return direction.Dot(GetNormal<Real_v, ForInnerSurface>(cone, point)) >= Real_v(0.);
}

/// @brief Test whether a surface-start direction enters through the selected cone side.
/// @pre `point` is on the selected conical surface according to
/// `IsOnConicalSurface`.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam ForInnerSurface Selects the inner conical side when true.
/// @param cone Cone data with cached normal factors.
/// @param point Local point on the selected conical surface.
/// @param direction Local direction.
/// @return True when the direction has a non-positive dot product with the
/// selected surface normal.
template <typename Real_v, bool ForInnerSurface, typename ConeStructT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsMovingInsideConicalSurface(ConeStructT const &cone,
                                                                                      Vector3D<Real_v> const &point,
                                                                                      Vector3D<Real_v> const &direction)
{
  return direction.Dot(GetNormal<Real_v, ForInnerSurface>(cone, point)) <= Real_v(0.);
}

/// @brief Check whether a local point lies on the start-phi boundary ray.
/// @details The point must be on the positive half-line of the boundary ray and
/// within `kTolerance` of its plane.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @param cone Cone data with cached start-phi ray.
/// @param point Local point to test.
/// @return True for points on the start-phi boundary ray.
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsOnStartPhi(UnplacedStruct_t const &cone,
                                                                      Vector3D<Real_v> const &point)
{
  Real_v startCheck = (-point.x() * cone.fAlongPhi1y) + (point.y() * cone.fAlongPhi1x);
  return ((point.x() * cone.fAlongPhi1x) + (point.y() * cone.fAlongPhi1y) >= Real_v(0.)) &&
         (Abs(startCheck) < Real_v(kTolerance));
}

/// @brief Check whether a local point lies on the end-phi boundary ray.
/// @details The point must be on the positive half-line of the boundary ray and
/// within `kTolerance` of its plane.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @param cone Cone data with cached end-phi ray.
/// @param point Local point to test.
/// @return True for points on the end-phi boundary ray.
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsOnEndPhi(UnplacedStruct_t const &cone,
                                                                    Vector3D<Real_v> const &point)
{
  Real_v endCheck = (-cone.fAlongPhi2x * point.y()) + (cone.fAlongPhi2y * point.x());
  return ((point.x() * cone.fAlongPhi2x) + (point.y() * cone.fAlongPhi2y) >= Real_v(0.)) &&
         (Abs(endCheck) < Real_v(kTolerance));
}

} // namespace ConeUtilities

/// @brief Shared cone helper kernels for vector and scalar arithmetic paths.
/// @details The generic template path and the scalar specialization intentionally
/// stay side by side because the scalar path carries a few convention-preserving
/// shortcuts that are cheaper than the vector mask machinery.
/// @tparam Real_v Scalar or vector arithmetic type.
/// @tparam coneTypeT Cone shape tag.
template <class Real_v, class coneTypeT, class ConeStructT = ConeStruct<Precision>>
class ConeHelpers {

public:
  ConeHelpers() {}
  ~ConeHelpers() {}

  /// @brief Find a valid conical-surface intersection for DistanceToIn/Out.
  /// @details Surface starts may return zero distance when the direction crosses
  /// the selected conical side and the phi-sector check accepts the point. Other
  /// candidates are filtered by the quadratic root, z extent, and phi sector.
  /// Outer surface-band starts require a real entry chord; no-continuation exits
  /// return zero. Squared-radius roundoff preserves transformed boundary chords.
  /// @tparam ForDistToIn True for entering-distance convention, false for
  /// exiting-distance convention.
  /// @tparam ForInnerSurface Selects the inner conical side when true.
  /// @param cone Cone data with cached slopes, tolerances, and phi state.
  /// @param point Local start point.
  /// @param direction Local direction.
  /// @param[out] distance Accepted distance when the method returns true.
  /// @return True only when a valid conical-surface candidate is found.
  template <bool ForDistToIn, bool ForInnerSurface>
  VECCORE_ATT_HOST_DEVICE static bool DetectIntersectionAndCalculateDistanceToConicalSurface(
      ConeStructT const &cone, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction, Real_v &distance,
      evolution::Wedge const *externalWedge = nullptr)
  {

    using namespace ConeUtilities;
    using namespace ConeTypes;
    const Real_v zero(0.0);

    distance              = kInfLength;
    bool onConicalSurface = IsOnConicalSurface<Real_v, ForInnerSurface>(cone, point);
    if constexpr (ForDistToIn) {
      if (onConicalSurface && IsBeyondFiniteRadialBounds(cone, Abs(point.z()), point.Perp2())) onConicalSurface = false;
    }
    // Inside rejects starts beyond the z band; their entry is still ahead.
    if (onConicalSurface && (!ForDistToIn || Abs(point.z()) < Real_v(cone.fDz + kTolerance))) {
      Vector3D<Real_v> normal = ConeUtilities::GetNormal<Real_v, ForInnerSurface>(cone, point);
      Real_v normalDot        = direction.Dot(normal);
      if (Abs(normalDot) == zero && !(ForDistToIn && ForInnerSurface)) return false;

      // GetNormal() is not normalized, so use only the geometric sign here:
      // fixed positive dot-product tolerances would be scale-dependent.
      bool movingAcrossSurface = ForDistToIn ? normalDot <= zero : normalDot >= zero;

      if (movingAcrossSurface) {
        if constexpr (ForDistToIn && !ForInnerSurface) {
          const Real_v radius = GetRadiusOfConeAtPoint<Real_v, false>(cone, point.z());
          const Real_v dirT   = direction.z() * cone.fOuterSlope;
          const Real_v a      = direction.Perp2() - dirT * dirT;
          const Real_v b      = point.x() * direction.x() + point.y() * direction.y() - radius * dirT;
          const Real_v c      = point.Perp2() - radius * radius;
          // Tolerance alone cannot admit an outer start whose line never reaches material.
          if (a > zero && c > Real_v(8. * kEpsilon) * point.Perp2() && b * b < a * c) return false;
        }
        if (externalWedge) {
          if (externalWedge->ContainsWithBoundary(point)) {
            distance = zero;
            return true;
          }
          if constexpr (!(ForDistToIn && ForInnerSurface)) return false;
        } else if constexpr (NeedsPhiTreatment<coneTypeT>::value == kNo) {
          distance = zero;
          return true;
        } else {
          if (!checkPhiTreatment<coneTypeT>(cone)) {
            distance = zero;
            return true;
          }
          bool insector(false);
          ConeUtilities::PointInCyclicalSector<Real_v, coneTypeT, false, true>(cone, point.x(), point.y(), insector,
                                                                               kTolerance);
          if (insector) {
            distance = zero;
            return true;
          }
        }
      }
    }

    Real_v pDotV2D = point.x() * direction.x() + point.y() * direction.y();

    Real_v a(0.), b(0.), c(0.);
    Precision fDz = cone.fDz;
    if (ForInnerSurface) {

      Precision rmin1 = cone.fRmin1;
      Precision rmin2 = cone.fRmin2;
      Real_v exactB2(0.), exactAC(0.);
      if (rmin1 == rmin2) {
        b = pDotV2D;
        a = direction.Perp2();
        c = point.Perp2() - rmin2 * rmin2;
      } else {

        Precision t = cone.fTanInnerApexAngle;
        Real_v newPz(0.);
        if (cone.fRmin2 > cone.fRmin1)
          newPz = (point.z() + fDz + cone.fInnerConeApex) * t;
        else
          newPz = (point.z() - fDz - cone.fInnerConeApex) * t;

        Real_v dirT = direction.z() * t;
        a           = (direction.x() * direction.x()) + (direction.y() * direction.y()) - dirT * dirT;

        b = pDotV2D - (newPz * dirT);
        c = point.Perp2() - (newPz * newPz);
        if constexpr (ForDistToIn) {
          // b^2 - ac == |newPz*v - dirT*p|^2 - (p x v)^2 in xy, without cancellation for distant starts.
          const Real_v ex = newPz * direction.x() - dirT * point.x();
          const Real_v ey = newPz * direction.y() - dirT * point.y();
          const Real_v cr = point.x() * direction.y() - point.y() * direction.x();
          exactB2         = ex * ex + ey * ey;
          exactAC         = cr * cr;
        }
      }

      Real_v b2 = b * b;
      Real_v ac = a * c;
      if constexpr (ForDistToIn) {
        if (rmin1 != rmin2) {
          b2 = exactB2;
          ac = exactAC;
        }
      }
      if (b2 < ac) return false;
      Real_v d2 = b2 - ac;

      Real_v delta = Sqrt(Abs(d2));
      if (ForDistToIn) {
        if (b >= zero) {
          distance = c / NonZero(-b - delta);
        } else {
          distance = (-b + delta) / NonZero(a);
        }
      } else {
        if (b == zero && delta == zero) return false;
        if (b >= zero) {
          distance = (-b - delta) / NonZero(a);
        } else {
          distance = c / NonZero(-b + delta);
        }
      }

      if (distance < zero) return false;
      Real_v newZ = point.z() + (direction.z() * distance);
      // Cap-band roots still own the inner wall; entry also respects the finite rim.
      if (Abs(newZ) >= fDz + kTolerance) return false;
      if constexpr (ForDistToIn) {
        if (Abs(newZ) >= fDz - kTolerance &&
            IsBeyondFiniteRadialBounds(cone, Abs(newZ), (point + distance * direction).Perp2()))
          return false;
      }

    } else {

      Real_v exactB2(0.), exactAC(0.);
      if (cone.fRmax1 == cone.fRmax2) {
        b = pDotV2D;
        a = direction.Perp2();
        c = point.Perp2() - cone.fRmax2 * cone.fRmax2;
      } else {

        // Match the surface-start predicate; apex reconstruction can disagree by roundoff on steep walls.
        const Real_v newPz = GetRadiusOfConeAtPoint<Real_v, false>(cone, point.z());
        Real_v dirT        = direction.z() * cone.fOuterSlope;
        a                  = direction.x() * direction.x() + direction.y() * direction.y() - dirT * dirT;
        b                  = pDotV2D - (newPz * dirT);
        c                  = point.Perp2() - (newPz * newPz);
        if constexpr (ForDistToIn) {
          // b^2 - ac == |newPz*v - dirT*p|^2 - (p x v)^2 in xy, without cancellation for distant starts.
          const Real_v ex = newPz * direction.x() - dirT * point.x();
          const Real_v ey = newPz * direction.y() - dirT * point.y();
          const Real_v cr = point.x() * direction.y() - point.y() * direction.x();
          exactB2         = ex * ex + ey * ey;
          exactAC         = cr * cr;
        }
      }
      if constexpr (!ForDistToIn) {
        // Both squared radii contribute roundoff; preserve the unresolved boundary chord.
        if (VECGEOM_UNLIKELY(onConicalSurface && c < Real_v(8. * kEpsilon) * point.Perp2())) c = Min(c, zero);
      }
      Real_v b2 = b * b;
      Real_v ac = a * c;
      if constexpr (ForDistToIn) {
        if (cone.fRmax1 != cone.fRmax2) {
          b2 = exactB2;
          ac = exactAC;
        }
      }
      if (b2 < ac) {
        if constexpr (ForDistToIn) return false;
        if (!onConicalSurface || a <= zero) return false;
        // A tolerated outer-wall start with no real chord has no material continuation.
        distance = zero;
      } else {
        Real_v d2    = b2 - ac;
        Real_v delta = Sqrt(Abs(d2));

        if (ForDistToIn) {
          if (b == zero && delta == zero) return false;
          if (b > zero) {
            distance = (-b - delta) / NonZero(a);
          } else {
            distance = c / NonZero(-b + delta);
          }
          Real_v newZ = point.z() + (direction.z() * distance);
          if (Abs(newZ) >= cone.fDz + kTolerance) return false;
          if (Abs(newZ) >= cone.fDz - kTolerance &&
              IsBeyondFiniteRadialBounds(cone, Abs(newZ), (point + distance * direction).Perp2()))
            return false;
        } else {
          if (b < zero) {
            distance = (-b + delta) / NonZero(a);
          } else if (onConicalSurface) {
            distance = (-b - delta) / NonZero(a);
          } else {
            distance = c / NonZero(-b - delta);
          }
          if (distance <= zero) return false;
        }
      }
    }

    if constexpr (NeedsPhiTreatment<coneTypeT>::value != kNo) {
      if (checkPhiTreatment<coneTypeT>(cone)) {
        Real_v hitx = point.x() + distance * direction.x();
        Real_v hity = point.y() + distance * direction.y();
        bool insector(false);
        ConeUtilities::PointInCyclicalSector<Real_v, coneTypeT, false, true>(cone, hitx, hity, insector, kTolerance);
        if (!insector) return false;
      }
    }
    if (externalWedge && !externalWedge->ContainsWithBoundary(point + distance * direction)) return false;
    return true;
  }

  /// @brief Populate strict inside/outside flags for Contains and Inside.
  /// @details Contains uses only the outside flag. Inside also requires the
  /// strict inside flag; points not classified into either flag remain surface.
  /// @tparam ForInside Whether to compute strict-inside information.
  /// @param cone Cone data with cached radial and phi state.
  /// @param point Local point to classify.
  /// @param[out] completelyinside Strict inside flag, meaningful when
  /// `ForInside` is true.
  /// @param[out] completelyoutside Strict outside flag.
  template <bool ForInside>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void GenericKernelForContainsAndInside(
      ConeStructT const &cone, Vector3D<Real_v> const &point, bool &completelyinside, bool &completelyoutside)
  {
    // very fast check on z-height
    constexpr Precision zTolerance = kTolerance;
    Real_v absz                    = Abs(point[2]);
    completelyoutside              = absz > MakePlusTolerant<true>(cone.fDz, zTolerance);
    if (ForInside) {
      completelyinside = absz < MakeMinusTolerant<true>(cone.fDz, zTolerance);
    }
    if (completelyoutside) return;

    // check on RMAX
    Real_v rmax(0.);
    Real_v r2 = point.x() * point.x() + point.y() * point.y();
    if (ConeUtilities::IsBeyondFiniteRadialBounds(cone, absz, r2)) {
      completelyoutside = true;
      return;
    }
    // calculate cone radius at the z-height of position
    if (cone.fRmax1 == cone.fRmax2)
      rmax = Real_v(cone.fRmax1);
    else
      rmax = cone.fOuterSlope * point.z() + cone.fOuterOffset;

    completelyoutside |= r2 > MakePlusTolerantSquare<true>(rmax, cone.fOuterTolerance);
    if (ForInside) {
      completelyinside &= r2 < MakeMinusTolerantSquare<true>(rmax, cone.fOuterTolerance);
    }
    if (completelyoutside) return;

    // check on RMIN
    if (ConeTypes::checkRminTreatment<coneTypeT>(cone)) {
      Real_v rmin = cone.fInnerSlope * point.z() + cone.fInnerOffset;

      completelyoutside |= r2 < MakeMinusTolerantSquare<true>(rmin, cone.fInnerTolerance);
      if (ForInside) {
        completelyinside &= r2 > MakePlusTolerantSquare<true>(rmin, cone.fInnerTolerance);
      }
      if (completelyoutside) return;
    }

    if constexpr (ConeTypes::NeedsPhiTreatment<coneTypeT>::value != ConeTypes::kNo) {
      if (ConeTypes::checkPhiTreatment<coneTypeT>(cone)) {
        bool completelyoutsidephi = false;
        bool completelyinsidephi  = false;
        cone.fPhiWedge.template GenericKernelForContainsAndInside<Real_v, true>(point, completelyinsidephi,
                                                                                completelyoutsidephi);
        completelyoutside |= completelyoutsidephi;
        if (ForInside) completelyinside &= completelyinsidephi;
      }
    }
  }

  /// @brief Classify a local point as outside, surface, or inside.
  /// @details The method maps the strict flags from
  /// `GenericKernelForContainsAndInside` to `EInside`; unresolved tolerance-band
  /// points remain `kSurface`.
  /// @param cone Cone data with cached radial and phi state.
  /// @param point Local point to classify.
  /// @param[out] inside Classification result.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(ConeStructT const &cone,
                                                                  Vector3D<Real_v> const &point, Inside_t &inside)
  {

    bool completelyinside(false), completelyoutside(false);
    GenericKernelForContainsAndInside<true>(cone, point, completelyinside, completelyoutside);
    inside = EInside::kSurface;
    if (completelyoutside) inside = Inside_t(EInside::kOutside);
    if (completelyinside) inside = Inside_t(EInside::kInside);
  }
};

/// @brief Scalar specialization of the shared cone helper kernels.
/// @details Keeps scalar-only branch structure and direct booleans while
/// preserving the same classification contracts as the generic path.
/// @tparam coneTypeT Cone shape tag.
template <class coneTypeT, class ConeStructT>
class ConeHelpers<Precision, coneTypeT, ConeStructT> {

public:
  ConeHelpers() {}
  ~ConeHelpers() {}

  /// @brief Decide an entry from a start in this conical surface's band.
  /// @return +1 to enter at zero, -1 when this surface gives no entry, 0 to continue with the roots.
  template <bool ForInnerSurface>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static int BandStartEntry(ConeStructT const &cone,
                                                                           Vector3D<Precision> const &point,
                                                                           Vector3D<Precision> const &direction,
                                                                           evolution::Wedge const *externalWedge)
  {
    using namespace ConeUtilities;
    using namespace ConeTypes;
    const int side = BandSide<ForInnerSurface>(cone, point, direction);
    if (side == 0 && !ForInnerSurface) return -1;
    if constexpr (!ForInnerSurface) {
      // A ray leaving a convex outer surface never comes back through it.
      const Precision dirT = direction.z() * cone.fOuterSlope;
      if (side < 0 && direction.Perp2() >= dirT * dirT) return -1;
    }

    bool isMovingInside = side > 0;

    if constexpr (!ForInnerSurface) {
      // As G4Cons: where the wall is thinner than the band, a zero entry needs the point beyond the inner band.
      if (isMovingInside && checkRminTreatment<coneTypeT>(cone)) {
        const Precision innerRad = GetRadiusOfConeAtPoint<Precision, true>(cone, point.z());
        isMovingInside           = point.Perp2() > MakePlusTolerantSquare<true>(innerRad, cone.fInnerTolerance);
      }
      if (isMovingInside) {
        const Precision radius = GetRadiusOfConeAtPoint<Precision, false>(cone, point.z());
        const Precision dirT   = direction.z() * cone.fOuterSlope;
        const Precision a      = direction.Perp2() - dirT * dirT;
        const Precision b      = point.x() * direction.x() + point.y() * direction.y() - radius * dirT;
        const Precision c      = point.Perp2() - radius * radius;
        if (a > 0. && c > 8. * kEpsilon * point.Perp2() && b * b < a * c) return -1;
      }
    }
    if (externalWedge) {
      if (isMovingInside && externalWedge->ContainsWithBoundary(point)) return 1;
      if constexpr (!ForInnerSurface) return -1;
    } else if constexpr (NeedsPhiTreatment<coneTypeT>::value == kNo) {
      if (isMovingInside) return 1;
    } else {
      bool insector(false);
      ConeUtilities::PointInCyclicalSector<Precision, coneTypeT, false, true>(cone, point.x(), point.y(), insector,
                                                                              kTolerance);
      if (insector && isMovingInside) return 1;
    }
    return 0;
  }

  /// @brief Find a valid scalar conical-surface intersection for DistanceToIn/Out.
  /// @details Surface starts may return zero distance when the direction crosses
  /// the selected conical side and the phi-sector check accepts the point. Other
  /// candidates are filtered by the quadratic root, z extent, and phi sector.
  /// Outer surface-band starts require a real entry chord; no-continuation exits
  /// return zero. Squared-radius roundoff preserves transformed boundary chords.
  /// @tparam ForDistToIn True for entering-distance convention, false for
  /// exiting-distance convention.
  /// @tparam ForInnerSurface Selects the inner conical side when true.
  /// @param cone Cone data with cached slopes, tolerances, and phi state.
  /// @param point Local start point.
  /// @param direction Local direction.
  /// @param[out] distance Accepted distance when the method returns true.
  /// @return True only when a valid conical-surface candidate is found.
  template <bool ForDistToIn, bool ForInnerSurface>
  VECCORE_ATT_HOST_DEVICE static bool DetectIntersectionAndCalculateDistanceToConicalSurface(
      ConeStructT const &cone, Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
      Precision &distance, evolution::Wedge const *externalWedge = nullptr)
  {

    using namespace ConeUtilities;
    using namespace ConeTypes;
    distance                = kInfLength;
    const Precision pDotV2D = point.x() * direction.x() + point.y() * direction.y();
    bool onConicalSurface   = IsOnConicalSurface<Precision, ForInnerSurface>(cone, point);
    // An axis band start has no conical normal; retain the cap-only solve.
    if (!ForDistToIn && !ForInnerSurface && onConicalSurface && point.Perp2() == 0.) return false;
    if constexpr (ForDistToIn) {
      if (onConicalSurface && IsBeyondFiniteRadialBounds(cone, Abs(point.z()), point.Perp2())) onConicalSurface = false;
    }

    // Inside rejects starts beyond the z band; their entry is still ahead.
    if (ForDistToIn && onConicalSurface && Abs(point.z()) < cone.fDz + kTolerance) {
      const int start = BandStartEntry<ForInnerSurface>(cone, point, direction, externalWedge);
      if (start > 0) {
        distance = 0.;
        return true;
      }
      if (start < 0) return false;
    }

    bool ok(false);

    Precision a(kInfLength), b(kInfLength), c(kInfLength);
    if (ForInnerSurface) {

      Precision exactB2(0.), exactAC(0.);
      if (cone.fRmin1 == cone.fRmin2) {
        b = pDotV2D;
        a = direction.Perp2();
        c = point.Perp2() - cone.fRmin2 * cone.fRmin2;
      } else {

        Precision newPz(0.);
        if (cone.fRmin2 > cone.fRmin1)
          newPz = (point.z() + cone.fDz + cone.fInnerConeApex) * cone.fTanInnerApexAngle;
        else
          newPz = (point.z() - cone.fDz - cone.fInnerConeApex) * cone.fTanInnerApexAngle;

        Precision dirT = direction.z() * cone.fTanInnerApexAngle;
        a              = (direction.x() * direction.x()) + (direction.y() * direction.y()) - dirT * dirT;

        b = pDotV2D - (newPz * dirT);
        c = point.Perp2() - (newPz * newPz);
        if constexpr (ForDistToIn) {
          // b^2 - ac == |newPz*v - dirT*p|^2 - (p x v)^2 in xy, without cancellation for distant starts.
          const Precision ex = newPz * direction.x() - dirT * point.x();
          const Precision ey = newPz * direction.y() - dirT * point.y();
          const Precision cr = point.x() * direction.y() - point.y() * direction.x();
          exactB2            = ex * ex + ey * ey;
          exactAC            = cr * cr;
        }
      }

      Precision b2 = b * b;
      Precision ac = a * c;
      if constexpr (ForDistToIn) {
        if (cone.fRmin1 != cone.fRmin2) {
          b2 = exactB2;
          ac = exactAC;
        }
      }
      // A line that misses the bore stays in material, also from the band.
      if (b2 < ac) return false;
      if (!ForDistToIn && onConicalSurface) {
        // A chord within squared-radius roundoff does not resolve a bore crossing.
        if (b2 - ac <= 8. * kEpsilon * Abs(a) * point.Perp2()) return false;
        // Entry's decision, so a band start cannot enter and exit at zero.
        if (BandSide<true>(cone, point, direction) >= 0) return false;
        distance = 0.;
      } else {
        Precision delta = Sqrt(b2 - ac);
        if (ForDistToIn) {
          if (b >= 0.) {
            distance = (c / NonZero(-b - delta));
          } else {
            distance = (-b + delta) / NonZero(a);
          }
        } else {
          if (b == 0. && delta == 0.) return false;
          if (b >= 0.) {
            distance = (-b - delta) / NonZero(a);
          } else {
            distance = (c / NonZero(-b + delta));
          }
        }
      }

      if (distance < 0.) return false;
      Precision newZ = point.z() + (direction.z() * distance);
      // Cap-band roots still own the inner wall; entry also respects the finite rim.
      ok = Abs(newZ) < cone.fDz + kTolerance;
      if constexpr (ForDistToIn) {
        if (ok && Abs(newZ) >= cone.fDz - kTolerance)
          ok = !IsBeyondFiniteRadialBounds(cone, Abs(newZ), (point + distance * direction).Perp2());
      }

    } else {

      Precision exactB2(0.), exactAC(0.);
      if (cone.fRmax1 == cone.fRmax2) {

        a = direction.Perp2();
        b = pDotV2D;
        c = (point.Perp2() - cone.fRmax2 * cone.fRmax2);
      } else {

        const Precision newPz = GetRadiusOfConeAtPoint<Precision, false>(cone, point.z());
        Precision dirT        = direction.z() * cone.fOuterSlope;
        a                     = direction.x() * direction.x() + direction.y() * direction.y() - dirT * dirT;
        b                     = (pDotV2D - (newPz * dirT));
        c                     = (point.Perp2() - (newPz * newPz));
        if constexpr (ForDistToIn) {
          // b^2 - ac == |newPz*v - dirT*p|^2 - (p x v)^2 in xy, without cancellation for distant starts.
          const Precision ex = newPz * direction.x() - dirT * point.x();
          const Precision ey = newPz * direction.y() - dirT * point.y();
          const Precision cr = point.x() * direction.y() - point.y() * direction.x();
          exactB2            = ex * ex + ey * ey;
          exactAC            = cr * cr;
        }
      }
      if constexpr (!ForDistToIn) {
        if (VECGEOM_UNLIKELY(onConicalSurface && c < 8. * kEpsilon * point.Perp2())) c = Min(c, Precision(0.));
      }
      Precision b2 = b * b;
      Precision ac = a * c;
      if constexpr (ForDistToIn) {
        if (cone.fRmax1 != cone.fRmax2) {
          b2 = exactB2;
          ac = exactAC;
        }
      }
      Precision d2 = b2 - ac;
      if (d2 < 0.) {
        if constexpr (ForDistToIn) return false;
        if (!onConicalSurface || a <= 0.) return false;
        // Keep the zero candidate through the common phi and external-wedge filters.
        distance = 0.;
        ok       = true;
      } else {
        Precision delta = Sqrt(d2);

        if (ForDistToIn) {
          if (b == 0. && delta == 0.) return false;
          if (b > 0.) {
            distance = (-b - delta) / NonZero(a);
          } else {
            distance = (c / NonZero(-b + delta));
          }
          Precision newZ = point.z() + (direction.z() * distance);
          ok             = (Abs(newZ) < cone.fDz + kTolerance);
          if (ok && Abs(newZ) >= cone.fDz - kTolerance)
            ok = !IsBeyondFiniteRadialBounds(cone, Abs(newZ), (point + distance * direction).Perp2());
        } else {
          // Only an outward crossing (or convex tangency) can leave at zero.
          if (onConicalSurface && b >= 0. && c >= 0.) {
            distance = 0.;
          } else if (b < 0.) {
            distance = (-b + delta) / NonZero(a);
          } else {
            distance = (c / NonZero(-b - delta));
          }
          ok = distance >= 0. && (b != 0. || a > 0.);
        }
      }

      if (distance < 0.) return false;
    }
    if constexpr (NeedsPhiTreatment<coneTypeT>::value != kNo) {
      if (checkPhiTreatment<coneTypeT>(cone)) {
        Precision hitx(0), hity(0);
        bool insector(false);
        if (distance < kInfLength) {
          hitx = point.x() + distance * direction.x();
          hity = point.y() + distance * direction.y();
        }

        ConeUtilities::PointInCyclicalSector<Precision, coneTypeT, false, true>(cone, hitx, hity, insector, kTolerance);
        ok &= ((insector) && (distance < kInfLength));
      }
    }
    if (externalWedge && ok && !externalWedge->ContainsWithBoundary(point + distance * direction)) return false;
    return ok;
  }

  /// @brief Populate scalar strict inside/outside flags for Contains and Inside.
  /// @details Contains uses only the outside flag. Inside also requires the
  /// strict inside flag; points not classified into either flag remain surface.
  /// @tparam ForInside Whether to compute strict-inside information.
  /// @param cone Cone data with cached radial and phi state.
  /// @param point Local point to classify.
  /// @param[out] completelyinside Strict inside flag, meaningful when
  /// `ForInside` is true.
  /// @param[out] completelyoutside Strict outside flag.
  template <bool ForInside>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void GenericKernelForContainsAndInside(
      ConeStructT const &cone, Vector3D<Precision> const &point, bool &completelyinside, bool &completelyoutside)
  {

    // very fast check on z-height
    constexpr Precision zTolerance = kTolerance;
    Precision absz                 = Abs(point[2]);
    completelyoutside              = absz > MakePlusTolerant<true>(cone.fDz, zTolerance);
    if (ForInside) {
      completelyinside = absz < MakeMinusTolerant<ForInside>(cone.fDz, zTolerance);
    }
    if (completelyoutside) return;

    // check on RMAX
    Precision r2 = point.x() * point.x() + point.y() * point.y();
    if (ConeUtilities::IsBeyondFiniteRadialBounds(cone, absz, r2)) {
      completelyoutside = true;
      return;
    }
    // calculate cone radius at the z-height of position
    Precision rmax = 0.;
    if (cone.fRmax1 == cone.fRmax2)
      rmax = cone.fRmax1;
    else
      rmax = cone.fOuterSlope * point.z() + cone.fOuterOffset;

    completelyoutside |= r2 > MakePlusTolerantSquare<true>(rmax, cone.fOuterTolerance);
    if (ForInside) {
      completelyinside &= r2 < MakeMinusTolerantSquare<ForInside>(rmax, cone.fOuterTolerance);
    }
    if (completelyoutside) return;

    // check on RMIN
    if (ConeTypes::checkRminTreatment<coneTypeT>(cone)) {
      Precision rmin = cone.fInnerSlope * point.z() + cone.fInnerOffset;

      completelyoutside |= r2 <= MakeMinusTolerantSquare<true>(rmin, cone.fInnerTolerance);
      if (ForInside) {
        completelyinside &= r2 > MakePlusTolerantSquare<ForInside>(rmin, cone.fInnerTolerance);
      }
      if (completelyoutside) return;
    }

    if constexpr (ConeTypes::NeedsPhiTreatment<coneTypeT>::value != ConeTypes::kNo) {
      if (ConeTypes::checkPhiTreatment<coneTypeT>(cone)) {
        bool completelyoutsidephi(false);
        bool completelyinsidephi(false);
        cone.fPhiWedge.template GenericKernelForContainsAndInside<ForInside>(point, completelyinsidephi,
                                                                             completelyoutsidephi);
        completelyoutside |= completelyoutsidephi;
        if (ForInside) completelyinside &= completelyinsidephi;
      }
    }
  }

  /// @brief Classify a scalar local point as outside, surface, or inside.
  /// @details The method maps the strict flags from
  /// `GenericKernelForContainsAndInside` to `EInside`; unresolved tolerance-band
  /// points remain `kSurface`.
  /// @param cone Cone data with cached radial and phi state.
  /// @param point Local point to classify.
  /// @param[out] inside Classification result.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(ConeStructT const &cone,
                                                                  Vector3D<Precision> const &point, Inside_t &inside)
  {
    bool completelyinside(false), completelyoutside(false);
    GenericKernelForContainsAndInside<true>(cone, point, completelyinside, completelyoutside);
    inside = EInside::kSurface;
    if (completelyoutside) inside = EInside::kOutside;
    if (completelyinside) inside = EInside::kInside;
  }
};
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif
