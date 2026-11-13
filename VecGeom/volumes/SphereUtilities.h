#ifndef VECGEOM_VOLUMES_SPHEREUTILITIES_H_
#define VECGEOM_VOLUMES_SPHEREUTILITIES_H_

#include "VecGeom/base/Global.h"

#ifndef VECCORE_CUDA
#include "VecGeom/base/RNG.h"
#endif

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/Wedge_Evolution.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/SphereStruct.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include <cstdio>

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

class UnplacedSphere;
template <typename T>
struct SphereStruct;

template <typename T>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE T sqr(T x)
{
  return x * x;
}

#ifndef VECCORE_CUDA
// Generate radius in annular ring according to uniform area
template <typename T>
inline T GetRadiusInRing(T rmin, T rmax)
{
  if (rmin == rmax) return rmin;

  T rng(RNG::Instance().uniform(0.0, 1.0));

  if (rmin <= T(0.0)) return rmax * Sqrt(rng);

  T rmin2 = rmin * rmin;
  T rmax2 = rmax * rmax;

  return Sqrt(rng * (rmax2 - rmin2) + rmin2);
}
#endif

namespace SphereUtilities {
using UnplacedStruct_t = SphereStruct<Precision>;

/// (p - O).(p + O) with the radial origin O of a far section: |p|^2 - |O|^2 free of the cancellation of the squares.
template <class Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Real_v ShiftedSquare(UnplacedStruct_t const &unplaced,
                                                                  Vector3D<Real_v> const &point)
{
  Vector3D<Real_v> const origin = unplaced.fRadialOrigin;
  return (point - origin).Dot(point + origin);
}

/// Square term of the radial residuals |p|^2 - R^2 = RadialSquare + fRadialOffset(Min|Max): |p|^2, or the shifted
/// square for a far section (SphereStruct::fFarSection, selected at compile time by the kernels).
template <class Real_v, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Real_v RadialSquare(UnplacedStruct_t const &unplaced,
                                                                 Vector3D<Real_v> const &point)
{
  if constexpr (FarSection)
    return ShiftedSquare<Real_v>(unplaced, point);
  else
    return point.Mag2();
}

/// Radial residual |p|^2 - R^2 of the inner or outer radius.
template <class Real_v, bool Inner, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Real_v RadialResidual(UnplacedStruct_t const &unplaced,
                                                                   Vector3D<Real_v> const &point)
{
  return RadialSquare<Real_v, FarSection>(unplaced, point) +
         (Inner ? unplaced.fRadialOffsetMin : unplaced.fRadialOffsetMax);
}

/// Whether the radial residuals put the point between the inner and outer radius.
template <class Real_v, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool InRadialRange(UnplacedStruct_t const &unplaced,
                                                                Vector3D<Real_v> const &point)
{
  const Real_v square = RadialSquare<Real_v, FarSection>(unplaced, point);
  return square + unplaced.fRadialOffsetMin >= Real_v(0.) && square + unplaced.fRadialOffsetMax <= Real_v(0.);
}

/// Whether the point is strictly inside the outer radius and outside any inner radius.
template <class Real_v, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool StrictlyInRadialRange(UnplacedStruct_t const &unplaced,
                                                                        Vector3D<Real_v> const &point)
{
  const Real_v square = RadialSquare<Real_v, FarSection>(unplaced, point);
  return (!unplaced.fRmin || square + unplaced.fRadialOffsetMin > Real_v(0.)) &&
         square + unplaced.fRadialOffsetMax < Real_v(0.);
}

/// Half width of the radial surface band on the residual: |p| = R +- tol is |p|^2 - R^2 = +-2 R tol to first order.
template <class Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Real_v RadialBand(Precision radius)
{
  return Real_v(2. * kToleranceDist<Real_v> * radius);
}

template <class Real_v, bool FarSection>
VECCORE_ATT_HOST_DEVICE bool IsPointOnInnerRadius(UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point)
{
  return Abs(RadialResidual<Real_v, true, FarSection>(unplaced, point)) <= RadialBand<Real_v>(unplaced.fRmin);
}

template <class Real_v, bool FarSection>
VECCORE_ATT_HOST_DEVICE bool IsPointOnOuterRadius(UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point)
{
  return Abs(RadialResidual<Real_v, false, FarSection>(unplaced, point)) <= RadialBand<Real_v>(unplaced.fRmax);
}

template <class Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsPointOnStartPhi(UnplacedStruct_t const &unplaced,
                                                                    Vector3D<Real_v> const &point)
{

  return unplaced.fPhiWedge.IsOnSurfaceGeneric<Real_v>(unplaced.fPhiWedge.GetAlong1(), unplaced.fPhiWedge.GetNormal1(),
                                                       point);
}

template <class Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsPointOnEndPhi(UnplacedStruct_t const &unplaced,
                                                                  Vector3D<Real_v> const &point)
{

  return unplaced.fPhiWedge.IsOnSurfaceGeneric<Real_v>(unplaced.fPhiWedge.GetAlong2(), unplaced.fPhiWedge.GetNormal2(),
                                                       point);
}

template <class Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsPointOnStartTheta(UnplacedStruct_t const &unplaced,
                                                                      Vector3D<Real_v> const &point)
{

  return unplaced.fThetaCone.IsOnSurfaceGeneric<Real_v, true>(point);
}

template <class Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsPointOnEndTheta(UnplacedStruct_t const &unplaced,
                                                                    Vector3D<Real_v> const &point)
{

  return unplaced.fThetaCone.IsOnSurfaceGeneric<Real_v, false>(point);
}

template <class Real_v, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsCompletelyOutside(UnplacedStruct_t const &unplaced,
                                                                      Vector3D<Real_v> const &localPoint)
{

  // |p| > R + tol is |p|^2 - R^2 > tol (2 R + tol).
  const Real_v square = RadialSquare<Real_v, FarSection>(unplaced, localPoint);
  bool outsideRadiusRange =
      square + unplaced.fRadialOffsetMax > Real_v(kTolerance * (2. * unplaced.fRmax + kTolerance)) ||
      square + unplaced.fRadialOffsetMin < Real_v(-kTolerance * (2. * unplaced.fRmin - kTolerance));
  bool outsidePhiRange = false, insidePhiRange = false;
  unplaced.fPhiWedge.GenericKernelForContainsAndInside<Real_v, true>(localPoint, insidePhiRange, outsidePhiRange);
  bool outsideThetaRange = unplaced.fThetaCone.IsCompletelyOutside<Real_v>(localPoint);
  bool completelyoutside = outsideRadiusRange || outsidePhiRange || outsideThetaRange;
  return completelyoutside;
}

template <class Real_v, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsCompletelyInside(UnplacedStruct_t const &unplaced,
                                                                     Vector3D<Real_v> const &localPoint)
{
  const Real_v square = RadialSquare<Real_v, FarSection>(unplaced, localPoint);
  bool insideRadiusRange =
      square + unplaced.fRadialOffsetMax < Real_v(-kTolerance * (2. * unplaced.fRmax - kTolerance)) &&
      square + unplaced.fRadialOffsetMin > Real_v(kTolerance * (2. * unplaced.fRmin + kTolerance));
  bool outsidePhiRange = false, insidePhiRange = false;
  unplaced.fPhiWedge.GenericKernelForContainsAndInside<Real_v, true>(localPoint, insidePhiRange, outsidePhiRange);
  // As Inside: a point in the axis band is on the phi surface.
  insidePhiRange &= unplaced.fFullPhiSphere || localPoint.Perp2() >= Real_v(kTolerance * kTolerance);
  bool insideThetaRange = unplaced.fThetaCone.IsCompletelyInside<Real_v>(localPoint);
  bool completelyinside = insideRadiusRange && insidePhiRange && insideThetaRange;
  return completelyinside;
}

template <class Real_v, bool ForInnerRadius, bool MovingOut, bool FarSection>
VECCORE_ATT_HOST_DEVICE bool IsPointOnRadialSurfaceAndMovingOut(UnplacedStruct_t const &unplaced,
                                                                Vector3D<Real_v> const &point,
                                                                Vector3D<Real_v> const &dir)
{
  // Rays from rmax+tolerance or rmin-tolerance can be moving out even if not going fully "backward"
  if (MovingOut) {
    if (ForInnerRadius) {
      return IsPointOnInnerRadius<Real_v, FarSection>(unplaced, point) && (dir.Dot(-point) > kToleranceDist<Real_v>);
    } else {
      return IsPointOnOuterRadius<Real_v, FarSection>(unplaced, point) && (dir.Dot(point) > -kToleranceDist<Real_v>);
    }
  } else {
    if (ForInnerRadius) {
      return IsPointOnInnerRadius<Real_v, FarSection>(unplaced, point) && (dir.Dot(-point) < -kToleranceDist<Real_v>);
    } else
      return IsPointOnOuterRadius<Real_v, FarSection>(unplaced, point) && (dir.Dot(point) < -kToleranceDist<Real_v>);
  }
}

template <class Real_v, bool ForStartTheta>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Real_v ThetaConeImplicitMotion(UnplacedStruct_t const &unplaced,
                                                                            Vector3D<Real_v> const &point,
                                                                            Vector3D<Real_v> const &dir)
{
  auto theta = ForStartTheta ? unplaced.fSTheta : unplaced.eTheta;
  if (theta == kHalfPi) return -dir.z();

  const Real_v sine         = ForStartTheta ? unplaced.sinSTheta : unplaced.sinETheta;
  const Real_v cosine       = ForStartTheta ? unplaced.cosSTheta : unplaced.cosETheta;
  const Real_v rho          = Sqrt(point.Perp2());
  const Real_v radialMotion = rho > Real_v(0.) ? (point.x() * dir.x() + point.y() * dir.y()) / rho : Sqrt(dir.Perp2());
  // Normal-distance motion remains valid at offset starts and nearly flat
  // cones. Preserve the implicit-gradient sign expected by IsThetaConeMotion.
  const Real_v motion = cosine * radialMotion - sine * dir.z();
  return theta < kHalfPi ? motion : -motion;
}

template <class Real_v, bool ForStartTheta, bool MovingOut>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsThetaConeMotion(UnplacedStruct_t const &unplaced,
                                                                    Real_v const &motion)
{
  auto theta = ForStartTheta ? unplaced.fSTheta : unplaced.eTheta;
  if (ForStartTheta) {
    if (MovingOut) return theta <= kHalfPi ? motion < -kToleranceDist<Real_v> : motion > kToleranceDist<Real_v>;
    return theta <= kHalfPi ? motion > kToleranceDist<Real_v> : motion < -kToleranceDist<Real_v>;
  }

  if (MovingOut) return theta <= kHalfPi ? motion > kToleranceDist<Real_v> : motion < -kToleranceDist<Real_v>;
  return theta <= kHalfPi ? motion < -kToleranceDist<Real_v> : motion > kToleranceDist<Real_v>;
}

template <class Real_v, bool ForStartTheta, bool MovingOut>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsPointOnThetaSurfaceAndMovingOut(UnplacedStruct_t const &unplaced,
                                                                                    Vector3D<Real_v> const &point,
                                                                                    Vector3D<Real_v> const &dir)
{
  if (!unplaced.fThetaCone.IsOnSurfaceGeneric<Real_v, ForStartTheta>(point)) return false;

  // Exit and entry must not both be zero: a cone curving away decides against the normal at the start.
  if constexpr (!MovingOut) {
    Real_v first, second;
    bool hitFirst, hitSecond;
    unplaced.fThetaCone.DistanceToOut(point, dir, first, second, hitFirst, hitSecond);
    if (ForStartTheta ? hitFirst && first == Real_v(0.) : hitSecond && second == Real_v(0.)) return false;
  }
  auto motion = ThetaConeImplicitMotion<Real_v, ForStartTheta>(unplaced, point, dir);
  return IsThetaConeMotion<Real_v, ForStartTheta, MovingOut>(unplaced, motion);
}

template <class Real_v, bool MovingOut, bool FarSection>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool IsPointOnSurfaceAndMovingOut(UnplacedStruct_t const &unplaced,
                                                                               Vector3D<Real_v> const &point,
                                                                               Vector3D<Real_v> const &dir)
{

  bool tempOuterRad = IsPointOnRadialSurfaceAndMovingOut<Real_v, false, MovingOut, FarSection>(unplaced, point, dir);
  bool tempInnerRad = false, tempStartPhi = false, tempEndPhi = false, tempStartTheta = false, tempEndTheta = false;
  if (unplaced.fRmin)
    tempInnerRad = IsPointOnRadialSurfaceAndMovingOut<Real_v, true, MovingOut, FarSection>(unplaced, point, dir);
  // Entry in the shared axis band is decided by the ray's phi, not either face alone.
  if (unplaced.fDPhi < (kTwoPi - kHalfTolerance) && (MovingOut || point.Perp2() > Real_v(kTolerance * kTolerance))) {
    tempStartPhi = unplaced.fPhiWedge.IsPointOnSurfaceAndMovingOut<Real_v, true, MovingOut>(point, dir);
    tempEndPhi   = unplaced.fPhiWedge.IsPointOnSurfaceAndMovingOut<Real_v, false, MovingOut>(point, dir);
  }
  if (unplaced.fDTheta < (kPi - kHalfTolerance)) {
    tempStartTheta = IsPointOnThetaSurfaceAndMovingOut<Real_v, true, MovingOut>(unplaced, point, dir);
    tempEndTheta   = IsPointOnThetaSurfaceAndMovingOut<Real_v, false, MovingOut>(unplaced, point, dir);
  }

  const bool inRadialRange = (tempStartPhi || tempEndPhi || tempStartTheta || tempEndTheta) &&
                             InRadialRange<Real_v, FarSection>(unplaced, point);
  bool isPointOnSurfaceAndMovingOut =
      ((tempOuterRad || tempInnerRad) && unplaced.fPhiWedge.Contains<Real_v>(point) &&
       unplaced.fThetaCone.Contains<Real_v>(point)) ||
      ((tempStartPhi || tempEndPhi) && inRadialRange && unplaced.fThetaCone.Contains<Real_v>(point)) ||
      ((tempStartTheta || tempEndTheta) && inRadialRange && unplaced.fPhiWedge.Contains<Real_v>(point));

  return isPointOnSurfaceAndMovingOut;
}

} // namespace SphereUtilities
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_SPHEREUTILITIES_H_
