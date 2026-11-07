/*
 * ThetaCone_Evolution.h
 *
 *      Author: Raman Sehgal
 */

#ifndef VECGEOM_VOLUMES_THETACONE_EVOLUTION_H_
#define VECGEOM_VOLUMES_THETACONE_EVOLUTION_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include <VecCore/VecCore>
namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {

/**
 * A class representing a ThetaCone (basically a double cone) which is represented by an angle theta ( 0 < theta < Pi).
 *It
 *
 * The ThetaCone has an "startTheta" and "endTheta" angle. For an angle = 90 degree, the ThetaCone is essentially
 * XY plane with circular boundary. Usually the ThetaCone is used to cut out "theta" sections along z-direction.
 *
 *
 * Note: This class is meant as an auxiliary class so it is a bit outside the ordinary volume
 * hierarchy.
 *
 *      \ ++++ /
 *       \    /
 *        \  /
 *         \/
 *         /\
 *        /  \
 *       /    \
 *      / ++++ \
 *
 *DistanceToIn and DistanceToOut provides distances with the First and Second ThetaCone in "distThetaCone1" and
 *"distThetaCone2" reference variables.
 *Reference bool variable "intsect1" and "intsect2" is used to detect the real intersection cone, i.e. whether the point
 *really intersects with a ThetaCone or not.
 */
class ThetaCone {

private:
  Precision fSTheta; // starting angle
  Precision fDTheta; // delta angle
  Precision kAngTolerance;
  Precision halfAngTolerance;
  Precision fETheta; // ending angle
  Precision tanSTheta;
  Precision tanETheta;
  Precision tanBisector;
  Precision slope1, slope2;
  Precision tanSTheta2;
  Precision tanETheta2;
  Precision sinSTheta, cosSTheta, sinETheta, cosETheta;

public:
  VECCORE_ATT_HOST_DEVICE
  ThetaCone() {}

  VECCORE_ATT_HOST_DEVICE
  ThetaCone(Precision sTheta, Precision dTheta) : fSTheta(sTheta), fDTheta(dTheta), kAngTolerance(kTolerance)
  {

    // initialize angles
    fETheta               = fSTheta + fDTheta;
    halfAngTolerance      = (0.5 * kAngTolerance);
    Precision tempfSTheta = fSTheta;
    Precision tempfETheta = fETheta;

    if (fSTheta > kPi / 2) tempfSTheta = kPi - fSTheta;
    if (fETheta > kPi / 2) tempfETheta = kPi - fETheta;

    tanSTheta   = tan(tempfSTheta);
    tanSTheta2  = tanSTheta * tanSTheta;
    tanETheta   = tan(tempfETheta);
    tanETheta2  = tanETheta * tanETheta;
    tanBisector = tan(tempfSTheta + (fDTheta / 2));
    if (fSTheta > kPi / 2 && fETheta > kPi / 2) tanBisector = tan(tempfSTheta - (fDTheta / 2));
    slope1    = tan(kPi / 2 - fSTheta);
    slope2    = tan(kPi / 2 - fETheta);
    sinSTheta = Sin(fSTheta);
    cosSTheta = fSTheta == kHalfPi ? 0. : Cos(fSTheta);
    sinETheta = Sin(fETheta);
    cosETheta = fETheta == kHalfPi ? 0. : Cos(fETheta);
  }

  VECCORE_ATT_HOST_DEVICE
  ~ThetaCone() {}

  VECCORE_ATT_HOST_DEVICE
  Precision GetSlope1() const { return slope1; }

  VECCORE_ATT_HOST_DEVICE
  Precision GetSlope2() const { return slope2; }

  VECCORE_ATT_HOST_DEVICE
  Precision GetTanSTheta2() const { return tanSTheta2; }

  VECCORE_ATT_HOST_DEVICE
  Precision GetTanETheta2() const { return tanETheta2; }

  /* Function to calculate normal at a point to the Cone formed at
   * by StartTheta.
   *
   * @inputs : Vector3D : Point at which normal needs to be calculated
   *
   * @output : Vector3D : calculated normal at the input point.
   */
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Vector3D<Real_v> GetNormal1(Vector3D<Real_v> const &point) const
  {
    // At pi/2 the cone degenerates to the z = 0 plane, where its gradient vanishes.
    if (fSTheta == kHalfPi) return Vector3D<Real_v>(0., 0., 1.);

    Vector3D<Real_v> normal(2. * point.x(), 2. * point.y(), -2. * tanSTheta2 * point.z());

    if (fSTheta <= kPi / 2.)
      return -normal;
    else
      return normal;
  }

  /* Function to calculate normal at a point to the Cone formed at
   *  by EndTheta.
   *
   * @inputs : Vector3D : Point at which normal needs to be calculated
   *
   * @output : Vector3D : calculated normal at the input point.
   */

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Vector3D<Real_v> GetNormal2(Vector3D<Real_v> const &point) const
  {
    if (fETheta == kHalfPi) return Vector3D<Real_v>(0., 0., -1.);

    Vector3D<Real_v> normal(2 * point.x(), 2 * point.y(), -2 * tanETheta2 * point.z());

    if (fETheta <= kPi / 2.)
      return normal;
    else
      return -normal;
  }

  /* Function Name : GetNormal<Real_v, ForStartTheta>()
   *
   * The function is the templatized version GetNormal1() and GetNormal2() function with one more template
   * parameter and will return the normal depending upon the boolean template parameter "ForStartTheta"
   * which if passed as true, will return normal to the StartingTheta of ThetaCone,
   * if passed as false, will return normal to the EndingTheta of ThetaCone
   *
   * from user point of view the same work can be done by calling GetNormal1() and GetNormal2()
   * functions, but this implementation will be used by "IsPointOnSurfaceAndMovingOut()" function
   */
  template <typename Real_v, bool ForStartTheta>
  VECCORE_ATT_HOST_DEVICE Vector3D<Real_v> GetNormal(Vector3D<Real_v> const &point) const
  {

    if (ForStartTheta) {
      if (fSTheta == kHalfPi) return Vector3D<Real_v>(0., 0., 1.);

      Vector3D<Real_v> normal(point.x(), point.y(), -tanSTheta2 * point.z());

      if (fSTheta <= kHalfPi)
        return -normal;
      else
        return normal;

    } else {
      if (fETheta == kHalfPi) return Vector3D<Real_v>(0., 0., -1.);

      Vector3D<Real_v> normal(point.x(), point.y(), -tanETheta2 * point.z());

      if (fETheta <= kHalfPi)
        return normal;
      else
        return -normal;
    }
  }

  /* Function Name :  IsOnSurfaceGeneric<Real_v, ForStartTheta>()
   *
   * This version of IsOnSurfaceGeneric is having one more template parameter of type boolean,
   * which if passed as true, will check whether the point is on StartingTheta Surface of ThetaCone,
   * and if passed as false, will check whether the point is on EndingTheta Surface of ThetaCone
   *
   * this implementation will be used by "IsPointOnSurfaceAndMovingOut()" function.
   */
  template <typename Real_v, bool ForStartTheta>
  VECCORE_ATT_HOST_DEVICE bool IsOnSurfaceGeneric(Vector3D<Real_v> const &point) const
  {
    const Precision theta = ForStartTheta ? fSTheta : fETheta;
    if ((ForStartTheta && theta == 0.) || (!ForStartTheta && theta == kPi)) return false;
    return Abs(SurfaceResidual<Real_v, ForStartTheta>(point, Sqrt(point.Perp2()))) < Real_v(kTolerance);
  }

  /* Function Name : IsPointOnSurfaceAndMovingOut<Real_v, ForStartTheta, MovingOut>
   *
   * This function is written to check if the point is on surface and is moving inside or outside.
   * This will basically be used by "DistanceToInKernel()" and "DistanceToOutKernel()" of the shapes,
   * which uses ThetaCone.
   *
   * It contains two extra template boolean parameters "ForStartTheta" and "MovingOut",
   * So call like "IsPointOnSurfaceAndMovingOut<Real_v,true,true>" will check whether the points is on
   * the StartingTheta Surface of Theta and moving outside.
   *
   * So overall can be called in following four combinations
   * 1) "IsPointOnSurfaceAndMovingOut<Real_v,true,true>" : Point on StartingTheta surface of ThetaCone and moving OUT
   * 2) "IsPointOnSurfaceAndMovingOut<Real_v,true,false>" : Point on StartingTheta surface of ThetaCone and moving IN
   * 3) "IsPointOnSurfaceAndMovingOut<Real_v,false,true>" : Point on EndingTheta surface of ThetaCone and moving OUT
   * 4) "IsPointOnSurfaceAndMovingOut<Real_v,false,false>" : Point on EndingTheta surface of ThetaCone and moving IN
   *
   * Very useful for DistanceToIn and DistanceToOut.
   */
  template <typename Real_v, bool ForStartTheta, bool MovingOut>
  VECCORE_ATT_HOST_DEVICE bool IsPointOnSurfaceAndMovingOut(Vector3D<Real_v> const &point,
                                                            Vector3D<Real_v> const &dir) const
  {

    if (MovingOut) {
      return IsOnSurfaceGeneric<Real_v, ForStartTheta>(point) &&
             (dir.Dot(GetNormal<Real_v, ForStartTheta>(point)) > Real_v(0.));
    } else {
      return IsOnSurfaceGeneric<Real_v, ForStartTheta>(point) &&
             (dir.Dot(GetNormal<Real_v, ForStartTheta>(point)) < Real_v(0.));
    }
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE bool Contains(Vector3D<Real_v> const &point) const
  {
    bool unused  = false;
    bool outside = false;
    GenericKernelForContainsAndInside<Real_v, false>(point, unused, outside);
    return !outside;
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE bool ContainsWithBoundary(Vector3D<Real_v> const &point) const
  {
    return Contains(point);
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Inside_t Inside(Vector3D<Real_v> const &point) const
  {
    bool completelyinside  = false;
    bool completelyoutside = false;
    GenericKernelForContainsAndInside<Real_v, true>(point, completelyinside, completelyoutside);
    Inside_t inside(EInside::kSurface);
    if (completelyoutside) inside = Inside_t(EInside::kOutside);
    if (completelyinside) inside = Inside_t(EInside::kInside);
    return inside;
  }

  /**
   * estimate of the smallest distance to the ThetaCone boundary when
   * the point is located outside the ThetaCone
   */
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Real_v SafetyToIn(Vector3D<Real_v> const &point) const
  {
    Real_v safeTheta(0.);
    Real_v pointRad = Sqrt(point.x() * point.x() + point.y() * point.y());
    Real_v sfTh1    = DistanceToLine<Real_v>(slope1, pointRad, point.z());
    Real_v sfTh2    = DistanceToLine<Real_v>(slope2, pointRad, point.z());

    safeTheta = Min(sfTh1, sfTh2);
    bool done = Contains<Real_v>(point);
    if (done) return Real_v(0.);

    // Case 1 : Both cones are in Positive Z direction
    if (fSTheta < kPi / 2 + halfAngTolerance) {
      if (fETheta < kPi / 2 + halfAngTolerance) {
        if (fSTheta < fETheta) {
          if (!done && point.z() < Real_v(0.)) safeTheta = sfTh2;
        }
      }

      // Case 2 : First Cone is in Positive Z direction and Second is in Negative Z direction
      if (fETheta > kPi / 2 + halfAngTolerance) {
        if (fSTheta < fETheta) {
          if (!done && point.z() > Real_v(0.)) safeTheta = sfTh1;
          if (!done && point.z() < Real_v(0.)) safeTheta = sfTh2;
        }
      }
    }

    // Case 3 : Both cones are in Negative Z direction
    if (fETheta > kPi / 2 + halfAngTolerance) {
      if (fSTheta > kPi / 2 + halfAngTolerance) {
        if (fSTheta < fETheta) {
          if (!done && point.z() > Real_v(0.)) safeTheta = sfTh1;
        }
      }
    }

    return safeTheta;
  }

  /**
   * estimate of the smallest distance to the ThetaCone boundary when
   * the point is located inside the ThetaCone ( within the defining phi angle )
   */
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Real_v SafetyToOut(Vector3D<Real_v> const &point) const
  {

    Real_v pointRad    = Sqrt(point.x() * point.x() + point.y() * point.y());
    Real_v bisectorRad = Abs(point.z() * tanBisector);

    bool condition = false;
    Real_v sfTh1   = DistanceToLine<Real_v>(slope1, pointRad, point.z());
    Real_v sfTh2   = DistanceToLine<Real_v>(slope2, pointRad, point.z());

    // Case 1 : Both cones are in Positive Z direction
    if (fSTheta < kPi / 2 + halfAngTolerance) {
      if (fETheta < kPi / 2 + halfAngTolerance) {
        if (fSTheta < fETheta) {
          condition = (pointRad < bisectorRad) && (fSTheta != Real_v(0.));
        }
      }

      // Case 2 : First Cone is in Positive Z direction and Second is in Negative Z direction
      if (fETheta > kPi / 2 + halfAngTolerance) {
        if (fSTheta < fETheta) {
          condition = sfTh1 < sfTh2;
        }
      }
    }

    // Case 3 : Both cones are in Negative Z direction
    if (fETheta > kPi / 2 + halfAngTolerance) {
      if (fSTheta > kPi / 2 + halfAngTolerance) {
        if (fSTheta < fETheta) {
          condition = !((pointRad < bisectorRad) && (fETheta != Real_v(kPi)));
        }
      }
    }

    return condition ? sfTh1 : sfTh2;
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Real_v DistanceToLine(Precision const &slope, Real_v const &x, Real_v const &y) const
  {

    Real_v dist = (y - slope * x) / Sqrt(Real_v(1.) + slope * slope);
    return Abs(dist);
  }

private:
  // Keep uncommon surface-continuation work out of the ordinary root path.
  template <typename Real_v, bool Start, bool ForExit>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE bool SurfaceContinuation(Vector3D<Real_v> const &point,
                                                                          Vector3D<Real_v> const &dir, Real_v rho,
                                                                          Real_v pDotV2d, Real_v dirRho2,
                                                                          Real_v surface, Real_v discriminant,
                                                                          Real_v &distance, bool &intersects) const
  {
    const Real_v sine   = Start ? sinSTheta : sinETheta;
    const Real_v cosine = Start ? cosSTheta : cosETheta;
    // At an offset surface start, the squared-cone gradient also changes with
    // the radius. Use the normal-distance derivative to decide continuation.
    const Real_v derivative = cosine * pDotV2d - sine * dir.z() * rho;
    Real_v motion =
        rho > Real_v(0.) ? (Start ? -derivative : derivative) : SurfaceResidual<Real_v, Start>(dir, Sqrt(dirRho2));
    const Real_v cross     = point.x() * dir.y() - point.y() * dir.x();
    const Real_v curvature = (Start ? -cosine : cosine) * cross * cross;
    // Along the ray rho is a hyperbola, so the residual's peak is exact: the motion is
    // tangential if the ray turns back (turn > 0, a >= 0) before leaving the band.
    const Real_v side = motion > Real_v(0.) ? Real_v(1.) : Real_v(-1.);
    const Real_v turn = side * (Start ? cosine : -cosine);
    const Real_v a    = cosine * cosine * dirRho2 - sine * sine * dir.z() * dir.z();
    const Real_v peak = (side * surface - Real_v(kTolerance) + turn * rho) * dirRho2 -
                        side * (Start ? sine : -sine) * dir.z() * pDotV2d;
    if (Abs(motion) <= Real_v(8. * kEpsilon) * rho ||
        (turn > Real_v(0.) && a >= Real_v(0.) && peak < Abs(cross) * Sqrt(a)))
      motion = Real_v(0.);
    // An outward-running generator stays on this face; rounding must not
    // invent a zero root in one of the optional-output instantiations.
    if (motion == Real_v(0.) && Abs(cross) <= Real_v(8. * kEpsilon) * rho && point.z() * dir.z() >= Real_v(0.))
      return true;
    if (motion == Real_v(0.) && curvature != Real_v(0.)) {
      // A tangent follows the curvature. Suppress the opposite zero root,
      // whose sign otherwise depends on rounding of the quadratic.
      intersects = ForExit ? curvature > Real_v(0.) : curvature < Real_v(0.);
      if (intersects) distance = Real_v(0.);
      return true;
    }
    if (ForExit ? (motion > Real_v(0.) || (discriminant < Real_v(0.) && surface > Real_v(0.))) : motion < Real_v(0.)) {
      distance   = Real_v(0.);
      intersects = true;
      return true;
    }
    return false;
  }

  // Select the directed root of one physical cone; the opposite nappe is not a boundary.
  // Near a generator, form the quadratic at the apex plane to avoid cancelling distant roots.
  template <typename Real_v, bool Start, bool ForExit>
  VECCORE_ATT_HOST_DEVICE void DistanceToCone(Vector3D<Real_v> const &point, Vector3D<Real_v> const &dir, Real_v rho,
                                              Real_v pDotV2d, Real_v dirRho2, Real_v &distance, bool &intersects,
                                              bool checkSurface = true) const
  {
    const Precision theta = Start ? fSTheta : fETheta;
    distance              = Real_v(kInfLength);
    intersects            = false;
    if ((Start && theta == 0.) || (!Start && theta == kPi)) return;
    const Real_v surface = checkSurface ? SurfaceResidual<Real_v, Start>(point, rho) : Real_v(kInfLength);
    const bool onSurface = checkSurface && Abs(surface) < Real_v(kTolerance);
    if (theta == kHalfPi) {
      const Real_v motion = Start ? dir.z() : -dir.z();
      if (ForExit ? motion <= Real_v(0.) : motion >= Real_v(0.)) return;
      distance   = onSurface ? Real_v(0.) : -point.z() / dir.z();
      intersects = distance >= Real_v(0.);
      return;
    }
    const Real_v sine   = Start ? sinSTheta : sinETheta;
    const Real_v cosine = Start ? cosSTheta : cosETheta;
    const Real_v sin2 = sine * sine, cos2 = cosine * cosine;
    const Real_v ar = cos2 * dirRho2, az = sin2 * dir.z() * dir.z();
    Real_v a                   = ar - az;
    Real_v b                   = cos2 * pDotV2d - sin2 * point.z() * dir.z();
    Real_v c                   = checkSurface ? (rho * cosine - point.z() * sine) * (rho * cosine + point.z() * sine)
                                              : cos2 * point.Perp2() - sin2 * point.z() * point.z();
    Real_v discriminant        = b * b - a * c;
    const bool outwardNegative = Start ? theta < kHalfPi : theta > kHalfPi;
    if (onSurface && SurfaceContinuation<Real_v, Start, ForExit>(point, dir, rho, pDotV2d, dirRho2, surface,
                                                                 discriminant, distance, intersects))
      return;
    Real_v offset(0.);
    if (Abs(a) < Real_v(1.e-2) * Max(ar, az) && dir.z() != Real_v(0.)) {
      offset          = -point.z() / dir.z();
      const Real_v qx = point.x() + offset * dir.x(), qy = point.y() + offset * dir.y();
      const Real_v vr = Abs(cosine) * Sqrt(dirRho2), vz = sine * dir.z();
      a            = (vr - vz) * (vr + vz);
      b            = cos2 * (qx * dir.x() + qy * dir.y());
      c            = cos2 * (qx * qx + qy * qy);
      discriminant = b * b - a * c;
    }
    if (discriminant < Real_v(0.)) return;
    const bool negativeRoot = ForExit ? outwardNegative : !outwardNegative;
    if (a == Real_v(0.)) {
      if (negativeRoot ? b >= Real_v(0.) : b <= Real_v(0.)) return;
      distance = -c / (Real_v(2.) * b);
    } else {
      const Real_v root = Sqrt(discriminant);
      if (negativeRoot)
        distance = b < Real_v(0.) ? c / NonZero(-b + root) : (-b - root) / a;
      else
        distance = b > Real_v(0.) ? c / NonZero(-b - root) : (-b + root) / a;
    }
    distance += offset;
    if (distance < Real_v(0.) || distance >= Real_v(kInfLength)) return;
    const Real_v hitZ  = point.z() + distance * dir.z();
    const bool onNappe = theta < kHalfPi ? hitZ >= Real_v(0.) : hitZ <= Real_v(0.);
    if (!onNappe || discriminant == Real_v(0.)) {
      const Vector3D<Real_v> hit = point + distance * dir;
      if (hit.Mag2() >= Real_v(kTolerance * kTolerance)) return;
      if (discriminant == Real_v(0.)) {
        const Real_v continuation = SurfaceResidual<Real_v, Start>(dir, Sqrt(dirRho2));
        if (ForExit ? continuation <= Real_v(0.) : continuation >= Real_v(0.)) return;
      }
    }
    intersects = true;
  }

public:
  /// Compute material-entering roots on the two physical theta boundaries.
  /// @param point Local start; @param dir normalized direction.
  /// @param[out] first,second Directed roots; inactive boundaries have no hit.
  /// @param[out] hitFirst,hitSecond Whether each root is a forward physical crossing.
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE void DistanceToIn(Vector3D<Real_v> const &point, Vector3D<Real_v> const &dir, Real_v &first,
                                            Real_v &second, bool &hitFirst, bool &hitSecond) const
  {
    const Real_v rho = Sqrt(point.Perp2()), mixed = point.x() * dir.x() + point.y() * dir.y(), dirRho2 = dir.Perp2();
    DistanceToCone<Real_v, true, false>(point, dir, rho, mixed, dirRho2, first, hitFirst);
    DistanceToCone<Real_v, false, false>(point, dir, rho, mixed, dirRho2, second, hitSecond);
  }

  /// Compute material-exiting roots on the two physical theta boundaries.
  /// @param point Local start; @param dir normalized direction.
  /// @param[out] first,second Directed roots; inactive boundaries have no hit.
  /// @param[out] hitFirst,hitSecond Whether each root is a forward physical crossing.
  /// @param checkSurface May be false only for a start strictly inside both theta bands.
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE void DistanceToOut(Vector3D<Real_v> const &point, Vector3D<Real_v> const &dir, Real_v &first,
                                             Real_v &second, bool &hitFirst, bool &hitSecond,
                                             bool checkSurface = true) const
  {
    // Sphere already knows when the start is safely inside both theta cuts.
    const Real_v rho   = checkSurface ? Sqrt(point.Perp2()) : Real_v(0.);
    const Real_v mixed = point.x() * dir.x() + point.y() * dir.y(), dirRho2 = dir.Perp2();
    DistanceToCone<Real_v, true, true>(point, dir, rho, mixed, dirRho2, first, hitFirst, checkSurface);
    DistanceToCone<Real_v, false, true>(point, dir, rho, mixed, dirRho2, second, hitSecond, checkSurface);
  }

private:
  // Signed cone-line residual, positive outside. Only inside the band can a
  // projection behind the generator require the larger distance to the apex.
  template <typename Real_v, bool Start>
  VECCORE_ATT_HOST_DEVICE Real_v SurfaceResidual(Vector3D<Real_v> const &point, Real_v rho) const
  {
    const Precision sine   = Start ? sinSTheta : sinETheta;
    const Precision cosine = Start ? cosSTheta : cosETheta;
    Real_v distance        = rho * cosine - point.z() * sine;
    if (Abs(distance) < Real_v(kTolerance) && rho * sine + point.z() * cosine < Real_v(0.))
      distance = CopySign(Sqrt(point.Mag2()), distance);
    return Start ? -distance : distance;
  }

public:
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE bool IsCompletelyInside(Vector3D<Real_v> const &point) const
  {
    bool inside = false, outside = false;
    GenericKernelForContainsAndInside<Real_v, true>(point, inside, outside);
    return inside;
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE bool IsCompletelyOutside(Vector3D<Real_v> const &point) const
  {
    bool inside = false, outside = false;
    GenericKernelForContainsAndInside<Real_v, false>(point, inside, outside);
    return outside;
  }

  template <typename Real_v, bool ForInside>
  VECCORE_ATT_HOST_DEVICE void GenericKernelForContainsAndInside(Vector3D<Real_v> const &point, bool &inside,
                                                                 bool &outside) const
  {
    const Real_v rho   = Sqrt(point.Perp2());
    const Real_v start = fSTheta == 0. ? Real_v(-kInfLength) : SurfaceResidual<Real_v, true>(point, rho);
    const Real_v end   = fETheta == kPi ? Real_v(-kInfLength) : SurfaceResidual<Real_v, false>(point, rho);
    outside            = start > Real_v(kTolerance) || end > Real_v(kTolerance);
    if (ForInside) inside = start < Real_v(-kTolerance) && end < Real_v(-kTolerance);
  }

}; // end of class ThetaCone
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_THETACONE_EVOLUTION_H_ */
