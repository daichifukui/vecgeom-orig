/// @file HypeUtilities.h
/// @brief Helper predicates and root calculations for Hype navigation kernels.
/// @author Raman Sehgal

#ifndef VOLUMES_HYPEUTILITIES_H_
#define VOLUMES_HYPEUTILITIES_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/base/Assert.h"
#include "VecGeom/volumes/Wedge_Evolution.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include "VecGeom/volumes/kernel/shapetypes/HypeTypes.h"
#include <cstdio>

namespace vecgeom {

inline namespace VECGEOM_IMPL_NAMESPACE {

class UnplacedHype;
template <typename T>
struct HypeStruct;

namespace HypeUtilities {
using UnplacedStruct_t = HypeStruct<Precision>;

/// Boundary selected by an exiting surface start or distance minimization.
enum class ExitSurface : unsigned char { kNone, kZ, kOuter, kInner };

/// @brief Test the physical kTolerance band of an infinite hyperbolic wall.
/// @details Scale the implicit residual by its gradient, with squared quantities
/// to avoid a square root. The zero-radius cone uses its exact distance band,
/// including the apex where the gradient vanishes.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool InSurfaceBand(Real_v rho2, Real_v z, Precision r02, Precision t2)
{
  const Real_v zTerm    = t2 * z * z;
  const Real_v residual = rho2 - (r02 + zTerm);
  const Real_v tol2     = kTolerance * kTolerance;
  if (r02 == 0.) {
    const Real_v band2 = tol2 * (1. + t2);
    const Real_v sum   = rho2 + zTerm;
    return sum < band2 || residual * residual < band2 * (2. * sum - band2);
  }
  return residual * residual < 4. * tol2 * (rho2 + t2 * zTerm);
}

/// @brief True if the point lies in the band of a hyperbolic wall; the residual bound comes first.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool InWallBand(UnplacedStruct_t const &hype,
                                                             Vector3D<Real_v> const &point)
{
  const Real_v rho2 = point.Perp2(), z2 = point.z() * point.z();
  if (Abs(rho2 - hype.fTOut2 * z2 - hype.fRmax2) <
          Real_v(4. * kTolerance) * (hype.fEndOuterRadius + hype.fTOut2 * hype.fDz) &&
      InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2))
    return true;
  return ::vecgeom::HypeTypes::checkInnerSurfaceTreatment<hypeType>(hype) &&
         Abs(rho2 - hype.fTIn2 * z2 - hype.fRmin2) <
             Real_v(4. * kTolerance) * (hype.fEndOuterRadius + hype.fTIn2 * hype.fDz) &&
         InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2);
}

/// @brief Test whether a point is clearly outside all Hype bounds.
/// @tparam Real_v Floating-point scalar type.
/// @tparam hypeType Hype specialization controlling inner-surface treatment.
/// @param hype Hype runtime data.
/// @param point Local point to test.
/// @return True when z extent, outer radius, or active inner surface rejects the point.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool IsCompletelyOutside(UnplacedStruct_t const &hype,
                                                                      Vector3D<Real_v> const &point)
{
  using namespace ::vecgeom::HypeTypes;
  Real_v r2    = point.Perp2();
  Real_v oRad2 = (hype.fRmax2 + hype.fTOut2 * point.z() * point.z());

  if (Abs(point.z()) > (hype.fDz + kTolerance)) return true;
  if (r2 > oRad2 && !InSurfaceBand(r2, point.z(), hype.fRmax2, hype.fTOut2)) return true;

  if (checkInnerSurfaceTreatment<hypeType>(hype)) {
    Real_v iRad2 = (hype.fRmin2 + hype.fTIn2 * point.z() * point.z());
    return r2 < iRad2 && !InSurfaceBand(r2, point.z(), hype.fRmin2, hype.fTIn2);
  }
  return false;
}

/// @brief Test whether a point is clearly inside all active Hype bounds.
/// @tparam Real_v Floating-point scalar type.
/// @tparam hypeType Hype specialization controlling inner-surface treatment.
/// @param hype Hype runtime data.
/// @param point Local point to test.
/// @return True when the point is separated from all active boundaries by tolerance.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool IsCompletelyInside(UnplacedStruct_t const &hype,
                                                                     Vector3D<Real_v> const &point)
{
  using namespace ::vecgeom::HypeTypes;
  Real_v r2    = point.Perp2();
  Real_v oRad2 = (hype.fRmax2 + hype.fTOut2 * point.z() * point.z());

  bool completelyinside = (Abs(point.z()) < (hype.fDz - kTolerance)) &&
                          (r2 < oRad2 && !InSurfaceBand(r2, point.z(), hype.fRmax2, hype.fTOut2));
  if (checkInnerSurfaceTreatment<hypeType>(hype)) {
    Real_v iRad2 = (hype.fRmin2 + hype.fTIn2 * point.z() * point.z());
    completelyinside &= (r2 > iRad2 && !InSurfaceBand(r2, point.z(), hype.fRmin2, hype.fTIn2));
  }
  return completelyinside;
}

/// @brief Return squared inner or outer hyperbolic radius at a z coordinate.
/// @tparam Real_v Floating-point scalar type.
/// @tparam ForInnerRad Selects inner radius when true, outer radius when false.
/// @param hype Hype runtime data.
/// @param z Local z coordinate.
/// @return Squared hyperbolic radius.
template <typename Real_v, bool ForInnerRad>
VECCORE_ATT_HOST_DEVICE Real_v RadiusHypeSq(UnplacedStruct_t const &hype, Real_v z)
{

  if (ForInnerRad)
    return (hype.fRmin2 + hype.fTIn2 * z * z);
  else
    return (hype.fRmax2 + hype.fTOut2 * z * z);
}

/// @brief Which edge of a surface band a ray from inside the band reaches first: +1 the side where the residual
/// grows, -1 the other, 0 neither. Along the ray the residual is exactly `c + 2 b t + a t^2`; `band2` is the square
/// of the band half-width in residual units.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE int BandSide(Real_v c, Real_v b, Real_v a, Real_v band2)
{
  // s is the first-order direction (b), or the second-order one (a) when b vanishes; the ray keeps it unless the
  // curvature turns it back first without leaving the band: b^2 - a c <= |a| band.
  // Branch-free: from a band start the signs are unpredictable.
  const Real_v lead  = b != Real_v(0.) ? b : a;
  const int s        = int(lead > Real_v(0.)) - int(lead < Real_v(0.));
  const Real_v reach = b * b - a * c;
  const bool keep    = (s * a >= Real_v(0.)) | ((reach > Real_v(0.)) & (reach * reach > a * a * band2));
  return keep ? s : -s;
}

/// @brief Band side reached first from a start in the outer (`Inner` false) or inner hyperbolic surface band.
template <typename Real_v, bool Inner>
VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE int HyperbolicBandSide(UnplacedStruct_t const &hype,
                                                                      Vector3D<Real_v> const &point,
                                                                      Vector3D<Real_v> const &direction)
{
  const Precision t2 = Inner ? hype.fTIn2 : hype.fTOut2;
  const Real_v c     = point.Perp2() - t2 * point.z() * point.z() - (Inner ? hype.fRmin2 : hype.fRmax2);
  const Real_v b     = point.x() * direction.x() + point.y() * direction.y() - t2 * point.z() * direction.z();
  const Real_v a     = direction.Perp2() - t2 * direction.z() * direction.z();
  const Real_v band2 = Real_v(4. * kTolerance * kTolerance) * point.Perp2();
  // A ray that leaves the slab through a cap before leaving this band (a ruling) is the caps' to decide. Only a
  // residual change below 2 band over the slab, |2b| dz |vz| + |a| dz^2 < 2 band vz^2, needs the exact check.
  const Real_v vz = direction.z(), dz = CopySign(Real_v(hype.fDz), vz) - point.z();
  const Real_v change = Abs(Real_v(2.) * b) * Abs(dz * vz) + Abs(a) * dz * dz;
  if (vz != Real_v(0.) && change * change < Real_v(4.) * band2 * vz * vz * vz * vz) {
    const Real_v cap    = dz / vz;
    const Real_v end    = c + cap * (Real_v(2.) * b + cap * a);
    const Real_v vertex = a != Real_v(0.) ? -b / a : Real_v(-1.);
    const Real_v top    = vertex > Real_v(0.) && vertex < cap ? c - b * b / a : c;
    if (end * end < band2 && top * top < band2) return 0;
  }
  return BandSide<Real_v>(c, b, a, band2);
}

/// @brief Test whether an outer-surface point moves into material.
/// @tparam Real_v Floating-point scalar type.
/// @param hype Hype runtime data.
/// @param point Local point on the outer hyperbolic surface.
/// @param direction Unit local direction.
/// @return True when resolved first-order or tangential second-order motion enters material.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE bool IsPointMovingInsideOuterSurface(UnplacedStruct_t const &hype,
                                                             Vector3D<Real_v> const &point,
                                                             Vector3D<Real_v> const &direction)
{
  return HyperbolicBandSide<Real_v, false>(hype, point, direction) < 0;
}

/// @brief Test whether an inner-surface point moves into material.
/// @tparam Real_v Floating-point scalar type.
/// @param hype Hype runtime data.
/// @param point Local point on the inner hyperbolic surface.
/// @param direction Unit local direction.
/// @return True when the directional derivative points away from the hollow region.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE bool IsPointMovingInsideInnerSurface(UnplacedStruct_t const &hype,
                                                             Vector3D<Real_v> const &point,
                                                             Vector3D<Real_v> const &direction)
{
  return HyperbolicBandSide<Real_v, true>(hype, point, direction) > 0;
}

/// @brief Test whether a boundary point has an entering direction.
/// @details Checks z caps first, then outer and optional inner hyperbolic
/// surfaces. Direction tests use local surface derivatives rather than a full
/// point classification.
/// @tparam Real_v Floating-point scalar type.
/// @tparam hypeType Hype specialization controlling inner-surface treatment.
/// @param hype Hype runtime data.
/// @param point Local boundary candidate.
/// @param direction Unit local direction.
/// @return True when the point is on an active surface and the ray enters material.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool IsPointOnSurfaceAndMovingInside(UnplacedStruct_t const &hype,
                                                                                  Vector3D<Real_v> const &point,
                                                                                  Vector3D<Real_v> const &direction)
{
  using namespace ::vecgeom::HypeTypes;
  if (Abs(point.z()) > hype.fDz + kTolerance) return false;
  Real_v rho2 = point.Perp2();

  Real_v absZ = Abs(point.z());
  bool zSurf  = Abs(absZ - hype.fDz) < kTolerance &&
                (rho2 < RadiusHypeSq<Real_v, false>(hype, point.z()) ||
                 InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2)) &&
                (!checkInnerSurfaceTreatment<hypeType>(hype) || rho2 > RadiusHypeSq<Real_v, true>(hype, point.z()) ||
                 InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2));
  if (zSurf) {
    // At a rim the cap enters only if the wall band does not lead out first.
    if (!(point.z() * direction.z() < Real_v(0.))) return false;
    if (InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2) &&
        HyperbolicBandSide<Real_v, false>(hype, point, direction) > 0)
      return false;
    return !(checkInnerSurfaceTreatment<hypeType>(hype) && InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2) &&
             HyperbolicBandSide<Real_v, true>(hype, point, direction) < 0);
  }

  bool outerHypeSurf = InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2);
  if (outerHypeSurf) return IsPointMovingInsideOuterSurface<Real_v>(hype, point, direction);

  if (checkInnerSurfaceTreatment<hypeType>(hype)) {
    bool innerHypeSurf = InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2);
    if (innerHypeSurf) return IsPointMovingInsideInnerSurface<Real_v>(hype, point, direction);
  }
  return false;
}

/// @brief At a cap rim, true if the wall band leads the ray out first: no cap entry there.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE bool RimLeadsOut(UnplacedStruct_t const &hype,
                                                                Vector3D<Real_v> const &hit,
                                                                Vector3D<Real_v> const &direction)
{
  const Real_v r2 = hit.Perp2();
  if (InSurfaceBand(r2, Real_v(hype.fDz), hype.fRmax2, hype.fTOut2) &&
      HyperbolicBandSide<Real_v, false>(hype, hit, direction) > 0)
    return true;
  return ::vecgeom::HypeTypes::checkInnerSurfaceTreatment<hypeType>(hype) &&
         InSurfaceBand(r2, Real_v(hype.fDz), hype.fRmin2, hype.fTIn2) &&
         HyperbolicBandSide<Real_v, true>(hype, hit, direction) < 0;
}

/// @brief Intersect a ray with the selected z cap and validate the cap annulus.
/// @tparam Real_v Floating-point scalar type.
/// @tparam hypeType Hype specialization controlling inner-surface treatment.
/// @tparam ForDistToIn Selects the cap facing an incoming point when true.
/// @param hype Hype runtime data.
/// @param point Local start point.
/// @param direction Unit local direction.
/// @param[out] zDist Distance to the selected z plane.
/// @return True when the intersection lies in the cap annulus.
template <typename Real_v, typename hypeType, bool ForDistToIn>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool GetPointOfIntersectionWithZPlane(UnplacedStruct_t const &hype,
                                                                                   Vector3D<Real_v> const &point,
                                                                                   Vector3D<Real_v> const &direction,
                                                                                   Real_v &zDist)
{
  using namespace ::vecgeom::HypeTypes;
  if (direction.z() == Real_v(0.)) {
    zDist = InfinityLength<Real_v>();
    return false;
  }
  zDist = (Sign(ForDistToIn ? point.z() : direction.z()) * hype.fDz - point.z()) / NonZero(direction.z());

  const Vector3D<Real_v> hit = point + zDist * direction;
  auto r2                    = hit.Perp2();
  // Accept rim rounding within the same physical band as classification.
  const bool withinOuter = r2 < hype.fEndOuterRadius2 || InSurfaceBand(r2, Real_v(hype.fDz), hype.fRmax2, hype.fTOut2);
  const bool withinInner = !checkInnerSurfaceTreatment<hypeType>(hype) || r2 > hype.fEndInnerRadius2 ||
                           InSurfaceBand(r2, Real_v(hype.fDz), hype.fRmin2, hype.fTIn2);
  const bool within      = withinOuter && withinInner;
  if constexpr (ForDistToIn) {
    // An entry at a rim also needs the wall band not to lead out first.
    const Real_v rim = Real_v(4. * kTolerance) * hype.fEndOuterRadius;
    if (VECGEOM_UNLIKELY(Abs(r2 - hype.fEndOuterRadius2) < rim ||
                         (checkInnerSurfaceTreatment<hypeType>(hype) && Abs(r2 - hype.fEndInnerRadius2) < rim)))
      return within && !RimLeadsOut<Real_v, hypeType>(hype, hit, direction);
  }
  return within;
}

/// @brief Test whether an outer-surface point moves out of material.
/// @tparam Real_v Floating-point scalar type.
/// @param hype Hype runtime data.
/// @param point Local point on the outer hyperbolic surface.
/// @param direction Unit local direction.
/// @return True for outward motion or a tolerated start with no forward wall crossing.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE bool IsPointMovingOutsideOuterSurface(UnplacedStruct_t const &hype,
                                                              Vector3D<Real_v> const &point,
                                                              Vector3D<Real_v> const &direction)
{
  return HyperbolicBandSide<Real_v, false>(hype, point, direction) > 0;
}

/// @brief Test whether an inner-surface point moves out of material.
/// @details At the exact zero-radius apex, the quadratic term decides the
/// crossing sense because the surface gradient vanishes.
/// @tparam Real_v Floating-point scalar type.
/// @param hype Hype runtime data.
/// @param point Local point on the inner hyperbolic surface.
/// @param direction Unit local direction.
/// @return True when the ray crosses into the hollow region.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE bool IsPointMovingOutsideInnerSurface(UnplacedStruct_t const &hype,
                                                              Vector3D<Real_v> const &point,
                                                              Vector3D<Real_v> const &direction)
{
  const int side = HyperbolicBandSide<Real_v, true>(hype, point, direction);
  if (side != 0 || hype.fRmin != 0. || point.Mag2() != Real_v(0.)) return side < 0;
  // At the zero-radius apex the gradient vanishes: material is outside the inner cone.
  return direction.Perp2() - hype.fTIn2 * direction.z() * direction.z() < Real_v(0.);
}

/// @brief Test whether a point on the outer surface has an exiting direction.
/// @tparam Real_v Floating-point scalar type.
/// @param hype Hype runtime data.
/// @param point Local boundary candidate.
/// @param direction Unit local direction.
/// @return True for an outer hyperbolic-surface point moving out of material.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool IsPointOnOuterSurfaceAndMovingOutside(
    UnplacedStruct_t const &hype, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction)
{
  Real_v rho2 = point.x() * point.x() + point.y() * point.y();
  Real_v absZ = Abs(point.z());
  bool outerHypeSurf =
      (InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2)) && (absZ >= Real_v(0.)) && (absZ < hype.fDz);
  return outerHypeSurf && IsPointMovingOutsideOuterSurface<Real_v>(hype, point, direction);
}

/// @brief Test whether a point on the inner surface has an exiting direction.
/// @tparam Real_v Floating-point scalar type.
/// @tparam hypeType Hype specialization controlling inner-surface treatment.
/// @param hype Hype runtime data.
/// @param point Local boundary candidate.
/// @param direction Unit local direction.
/// @return True for an active inner-surface point moving into the hollow region.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool IsPointOnInnerSurfaceAndMovingOutside(
    UnplacedStruct_t const &hype, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction)
{
  using namespace ::vecgeom::HypeTypes;
  Real_v rho2 = point.x() * point.x() + point.y() * point.y();
  Real_v absZ = Abs(point.z());
  if (checkInnerSurfaceTreatment<hypeType>(hype)) {
    bool innerHypeSurf =
        (InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2)) && (absZ >= Real_v(0.)) && (absZ < hype.fDz);
    return innerHypeSurf && HypeUtilities::IsPointMovingOutsideInnerSurface<Real_v>(hype, point, direction);
  }
  return false;
}

/// @brief True for a start on a cap, within its annulus band, moving out of the slab.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool CapExitNow(UnplacedStruct_t const &hype,
                                                             Vector3D<Real_v> const &point,
                                                             Vector3D<Real_v> const &direction)
{
  using namespace ::vecgeom::HypeTypes;
  const Real_v rho2 = point.x() * point.x() + point.y() * point.y();
  return Abs(Abs(point.z()) - hype.fDz) < kTolerance && point.z() * direction.z() > Real_v(0.) &&
         (rho2 < RadiusHypeSq<Real_v, false>(hype, point.z()) ||
          InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2)) &&
         (!checkInnerSurfaceTreatment<hypeType>(hype) || rho2 > RadiusHypeSq<Real_v, true>(hype, point.z()) ||
          InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2));
}

/// @brief Test whether a boundary point has an exiting direction.
/// @details Checks z caps first, then outer and optional inner hyperbolic
/// surfaces. Direction tests use local surface derivatives.
/// @tparam Real_v Floating-point scalar type.
/// @tparam hypeType Hype specialization controlling inner-surface treatment.
/// @param hype Hype runtime data.
/// @param point Local boundary candidate.
/// @param direction Unit local direction.
/// @return True when the point is on an active surface and the ray exits material.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE bool IsPointOnSurfaceAndMovingOutside(UnplacedStruct_t const &hype,
                                                                                   Vector3D<Real_v> const &point,
                                                                                   Vector3D<Real_v> const &direction)
{
  using namespace ::vecgeom::HypeTypes;
  if (Abs(point.z()) > hype.fDz + kTolerance) return false;
  if (CapExitNow<Real_v, hypeType>(hype, point, direction)) return true;
  Real_v rho2 = point.x() * point.x() + point.y() * point.y();

  bool outerHypeSurf = InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2);
  bool out           = outerHypeSurf && HypeUtilities::IsPointMovingOutsideOuterSurface<Real_v>(hype, point, direction);
  if (out) return true;

  if (checkInnerSurfaceTreatment<hypeType>(hype)) {
    bool innerHypeSurf = InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2);
    return innerHypeSurf && HypeUtilities::IsPointMovingOutsideInnerSurface<Real_v>(hype, point, direction);
  }

  return false;
}

/// @brief Select the active boundary crossed by an exiting surface start.
/// @details Mirrors the ordinary zero-exit predicate, including lateral
/// extensions. The caller checks the finite z extent before reporting a hit.
template <typename Real_v, typename hypeType>
VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE ExitSurface SelectSurfaceExit(UnplacedStruct_t const &hype,
                                                                           Vector3D<Real_v> const &point,
                                                                           Vector3D<Real_v> const &direction)
{
  using namespace ::vecgeom::HypeTypes;
  if (Abs(point.z()) > hype.fDz + kTolerance) return ExitSurface::kNone;
  Real_v const rho2 = point.Perp2();

  Real_v const absZ = Abs(point.z());
  bool const zSurf =
      Abs(absZ - hype.fDz) < kTolerance &&
      (rho2 < RadiusHypeSq<Real_v, false>(hype, point.z()) ||
       InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2)) &&
      (!checkInnerSurfaceTreatment<hypeType>(hype) || rho2 > RadiusHypeSq<Real_v, true>(hype, point.z()) ||
       InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2));
  if (zSurf && point.z() * direction.z() > Real_v(0.)) return ExitSurface::kZ;

  bool const outerSurface = InSurfaceBand(rho2, point.z(), hype.fRmax2, hype.fTOut2);
  if (outerSurface && IsPointMovingOutsideOuterSurface<Real_v>(hype, point, direction)) return ExitSurface::kOuter;

  if (checkInnerSurfaceTreatment<hypeType>(hype)) {
    bool const innerSurface = InSurfaceBand(rho2, point.z(), hype.fRmin2, hype.fTIn2);
    if (innerSurface && IsPointMovingOutsideInnerSurface<Real_v>(hype, point, direction)) return ExitSurface::kInner;
  }
  return ExitSurface::kNone;
}

/// @brief Approximate distance from outside a hyperbolic surface.
/// @tparam Real_v Floating-point scalar type.
/// @param pr Radial coordinate of the query point.
/// @param pz Absolute z coordinate of the query point.
/// @param r0 Radius at z=0.
/// @param tanPhi Tangent of the surface stereo angle.
/// @return Local approximate safety to the surface.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE Real_v ApproxDistOutside(Real_v pr, Real_v pz, Precision r0, Precision tanPhi)
{
  // The zero-stereo limit is a cylinder; the hyperbolic construction divides by tanPhi.
  if (tanPhi == 0.) return pr - r0;

  Real_v r1 = Sqrt(r0 * r0 + tanPhi * tanPhi * pz * pz);
  Real_v z1 = pz;
  Real_v r2 = pr;
  Real_v z2 = Sqrt((pr * pr - r0 * r0) / (tanPhi * tanPhi));
  Real_v dz = z2 - z1;
  Real_v dr = r2 - r1;
  Real_v r3 = Sqrt(dr * dr + dz * dz);
  return (r3 < vecCore::NumericLimits<Real_v>::Min()) ? (r2 - r1) : (r2 - r1) * dz / r3;
}

/// @brief Approximate distance from inside a hyperbolic surface.
/// @tparam Real_v Floating-point scalar type.
/// @param pr Radial coordinate of the query point.
/// @param pz Absolute z coordinate of the query point.
/// @param r0 Radius at z=0.
/// @param tan2Phi Squared tangent of the surface stereo angle.
/// @return Local approximate safety to the surface.
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE Real_v ApproxDistInside(Real_v pr, Real_v pz, Precision r0, Precision tan2Phi)
{
  Real_v tan2Phi_v(tan2Phi);
  if (tan2Phi_v < vecCore::NumericLimits<Real_v>::Min()) return r0 - pr;

  Real_v rh  = Sqrt(r0 * r0 + pz * pz * tan2Phi_v);
  Real_v dr  = -rh;
  Real_v dz  = pz * tan2Phi_v;
  Real_v len = Sqrt(dr * dr + dz * dz);

  return Abs((pr - rh) * dr) / len;
}

} // namespace HypeUtilities

/// @brief Select and validate hyperbolic-surface ray roots.
/// @tparam Real_v Floating-point scalar type.
/// @tparam ForDistToIn Selects entry root ordering when true, exit ordering when false.
/// @tparam ForInnerSurface Selects inner surface when true, outer surface when false.
///
/// @details The helper solves the quadratic for the selected hyperbolic surface,
/// chooses the root matching the entry/exit convention, converts negative roots
/// to infinity, and accepts only roots whose propagated z coordinate remains
/// within the Hype z extent. From a start in the surface band, the band edge the
/// ray reaches first decides, as in the zero exit and entry tests.
template <class Real_v, bool ForDistToIn, bool ForInnerSurface, bool BandAware = true>
class HypeHelpers {

  // Keep the uncommon near-generator solve out of the ordinary root path.
  VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE static Real_v InnerConeRoot(HypeStruct<Precision> const &hype,
                                                                             Vector3D<Real_v> const &point,
                                                                             Vector3D<Real_v> const &direction)
  {
    const Real_v offset = -point.z() / direction.z();
    const Real_v qx = point.x() + offset * direction.x(), qy = point.y() + offset * direction.y();
    const Real_v vr = Sqrt(direction.Perp2()), vz = hype.fTIn * Abs(direction.z());
    const Real_v a = (vr - vz) * (vr + vz), b = qx * direction.x() + qy * direction.y();
    const Real_v c = qx * qx + qy * qy, disc = b * b - a * c;
    if (!(disc > 0.)) return InfinityLength<Real_v>();
    const Real_v root = Sqrt(disc);
    if (ForDistToIn ? b < 0. : b > 0.) {
      if (a == 0.) return InfinityLength<Real_v>();
      return offset + (-b + (ForDistToIn ? root : -root)) / a;
    }
    return offset + c / (-b + (ForDistToIn ? -root : root));
  }

  /// From a start in a hyperbolic surface band: the crossing where the residual rises (`rise`) or falls through 0.
  /// It is now if the ray first leaves the band on that side; otherwise only the later root, if the ray turns back.
  VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE static bool BandStartCrossing(HypeStruct<Precision> const &hype,
                                                                               Vector3D<Real_v> const &point,
                                                                               Vector3D<Real_v> const &direction,
                                                                               Real_v c, Real_v b, Real_v a, bool rise,
                                                                               Real_v &dist, int side = 2)
  {
    // The caller may already know the band side of this start (2: not known).
    if (side == 2) side = HypeUtilities::HyperbolicBandSide<Real_v, ForInnerSurface>(hype, point, direction);
    if (side == 0) return false;
    if (side == (rise ? 1 : -1)) {
      dist = Real_v(0.);
    } else {
      if (rise ? !(a > Real_v(0.)) : !(a < Real_v(0.))) return false;
      // The later root, without cancellation; near a generator of a zero-radius cone, from the apex plane.
      Real_v cc = c, bb = b, start = Real_v(0.);
      if (ForInnerSurface && hype.fRmin == 0. && Abs(a) < Real_v(.01) * direction.Perp2() &&
          direction.z() != Real_v(0.)) {
        start           = -point.z() / direction.z();
        const Real_v qx = point.x() + start * direction.x();
        const Real_v qy = point.y() + start * direction.y();
        bb              = qx * direction.x() + qy * direction.y();
        cc              = qx * qx + qy * qy;
      }
      const Real_v q = -(bb + CopySign(Sqrt(Max(bb * bb - a * cc, Real_v(0.))), bb));
      dist           = start + (q != Real_v(0.) ? Max(q / a, cc / q) : Real_v(0.));
    }
    const Real_v z = point.z() + dist * direction.z();
    // An entry in the cap band must move into the slab, as the cap-first entry.
    if (ForDistToIn && Abs(z) > hype.fDz - kTolerance && z * direction.z() >= Real_v(0.)) return false;
    return Abs(z) <= hype.fDz;
  }

public:
  HypeHelpers() {}
  ~HypeHelpers() {}

  /// @brief Compute the selected hyperbolic-surface ray intersection.
  /// @param hype Hype runtime data.
  /// @param point Local start point.
  /// @param direction Unit local direction.
  /// @param[out] dist Selected distance or infinity for a rejected negative root.
  /// @return True when a finite selected root exists inside the z extent.
  VECCORE_ATT_HOST_DEVICE
  static bool GetPointOfIntersectionWithHyperbolicSurface(HypeStruct<Precision> const &hype,
                                                          Vector3D<Real_v> const &point,
                                                          Vector3D<Real_v> const &direction, Real_v &dist, int side = 2)
  {
    if (ForInnerSurface) {
      Real_v a = direction.Perp2() - hype.fTIn2 * direction.z() * direction.z();
      Real_v b = (direction.x() * point.x() + direction.y() * point.y() - hype.fTIn2 * direction.z() * point.z());
      Real_v c = point.Perp2() - hype.fTIn2 * point.z() * point.z() - hype.fRmin2;
      // A start in this band: the band edge it reaches first decides; leaving the other way, only a later crossing.
      // |c| first: the band is at most 2 kTolerance (R_end + t2 dz) in residual units. Tested after the ordinary
      // root so that its computation stays straight-line code.
      const bool bandStart =
          BandAware &&
          VECGEOM_UNLIKELY(Abs(c) < Real_v(4. * kTolerance) * (hype.fEndOuterRadius + hype.fTIn2 * hype.fDz)) &&
          HypeUtilities::InSurfaceBand(point.Perp2(), point.z(), hype.fRmin2, hype.fTIn2);
      // Recenter zero-radius inner cones at the apex plane near a generator.
      if (hype.fRmin == 0. && Abs(a) < Real_v(.01) * direction.Perp2()) {
        if (bandStart) return BandStartCrossing(hype, point, direction, c, b, a, ForDistToIn, dist, side);
        dist = InnerConeRoot(hype, point, direction);
        if (dist < 0.) dist = InfinityLength<Real_v>();
        return Abs(point.z() + dist * direction.z()) <= hype.fDz;
      }
      Real_v disc = b * b - a * c;
      if (!(disc > Real_v(0.)) && !bandStart) return false;
      Real_v sqrtDisc = Sqrt(Max(disc, Real_v(0.)));

      // At a=0, the c/denominator form already gives the linear crossing.
      // The other root has the wrong derivative sign and must not divide by a.
      if (bandStart) return BandStartCrossing(hype, point, direction, c, b, a, ForDistToIn, dist, side);
      if (ForDistToIn) {
        if (b < Real_v(0.)) {
          if (VECGEOM_UNLIKELY(a == Real_v(0.))) return false;
          dist = (-b + sqrtDisc) / a;
        } else {
          dist = c / (-b - sqrtDisc);
        }
      } else {
        if (b > Real_v(0.)) {
          if (VECGEOM_UNLIKELY(a == Real_v(0.))) return false;
          dist = (-b - sqrtDisc) / a;
        } else {
          dist = c / (-b + sqrtDisc);
        }
      }

    } else {
      Real_v a    = direction.Perp2() - hype.fTOut2 * direction.z() * direction.z();
      Real_v b    = (direction.x() * point.x() + direction.y() * point.y() - hype.fTOut2 * direction.z() * point.z());
      Real_v c    = point.Perp2() - hype.fTOut2 * point.z() * point.z() - hype.fRmax2;
      Real_v disc = b * b - a * c;
      // A start in this band: the band edge it reaches first decides; leaving the other way, only a later crossing.
      // |c| first: the band is at most 2 kTolerance (R_end + t2 dz) in residual units. Tested after the ordinary
      // root so that its computation stays straight-line code.
      const bool bandStart =
          BandAware &&
          VECGEOM_UNLIKELY(Abs(c) < Real_v(4. * kTolerance) * (hype.fEndOuterRadius + hype.fTOut2 * hype.fDz)) &&
          HypeUtilities::InSurfaceBand(point.Perp2(), point.z(), hype.fRmax2, hype.fTOut2);
      if (!(disc > Real_v(0.)) && !bandStart) return false;
      Real_v sqrtDisc = Sqrt(Max(disc, Real_v(0.)));

      // As for the inner surface, only the direct quotient needs an a=0 guard.
      if (bandStart) return BandStartCrossing(hype, point, direction, c, b, a, !ForDistToIn, dist, side);
      if (ForDistToIn) {
        if (b >= Real_v(0.)) {
          if (VECGEOM_UNLIKELY(a == Real_v(0.))) return false;
          dist = (-b - sqrtDisc) / a;
        } else {
          dist = c / (-b + sqrtDisc);
        }
      } else {
        if (b < Real_v(0.)) {
          if (VECGEOM_UNLIKELY(a == Real_v(0.))) return false;
          dist = (-b + sqrtDisc) / a;
        } else {
          dist = c / (-b - sqrtDisc);
        }
      }
    }

    if (dist < Real_v(0.)) dist = InfinityLength<Real_v>();

    Real_v newPtZ = point.z() + dist * direction.z();
    return (Abs(newPtZ) <= hype.fDz);
  }
};

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif /* VOLUMES_HYPEUTILITIES_H_ */
