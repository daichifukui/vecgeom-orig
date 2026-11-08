/// @file GenericPolyconeImplementation.h
/// @brief Generic polycone kernel helpers and public implementation entry points.
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_KERNEL_GENERICPOLYCONEIMPLEMENTATION_H_
#define VECGEOM_VOLUMES_KERNEL_GENERICPOLYCONEIMPLEMENTATION_H_

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/GenericPolyconeStruct.h"
#include "VecGeom/volumes/SurfaceHitView.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include <VecCore/VecCore>
#include "VecGeom/volumes/kernel/CoaxialConesImplementation.h"
#include "VecGeom/volumes/kernel/shapetypes/ConeTypes.h"

#include <cstdio>

namespace vecgeom {

VECGEOM_DEVICE_FORWARD_DECLARE(struct GenericPolyconeImplementation;);
VECGEOM_DEVICE_DECLARE_CONV(struct, GenericPolyconeImplementation);

inline namespace VECGEOM_IMPL_NAMESPACE {

class PlacedGenericPolycone;
template <typename T>
struct GenericPolyconeStruct;
class UnplacedGenericPolycone;

/// @brief Kernel implementation for generic polycones.
/// @details A generic polycone is represented as ordered z sections. Each
/// section owns a shifted `CoaxialConesStruct` that describes the radial
/// contours in that z interval. This implementation combines the per-section
/// cone queries to provide point classification, distances, safeties, normals,
/// and extent calculations for the full piecewise-linear `r(z)` solid.
struct GenericPolyconeImplementation {

  using PlacedShape_t    = PlacedGenericPolycone;
  using UnplacedStruct_t = GenericPolyconeStruct<Precision>;
  using UnplacedVolume_t = UnplacedGenericPolycone;
  using SectionImpl_t    = ConeImplementation<ConeTypes::UniversalCone>;

  /// @brief Run one coaxial section exit and optionally retain its winning cone.
  /// @details The ordinary instantiation forwards unchanged to the existing
  /// coaxial-cones kernel. Hit-aware queries use the same maximum-distance
  /// reduction while retaining only the selected cone index. A shared-cap
  /// continuation can recover a radial exit inside the primitive's wider
  /// surface band without treating that internal cap as a solid boundary.
  template <typename Real_v, bool RecordHitInfo, bool ContinueThroughCap = false>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SectionDistanceToOut(GenericPolyconeSection const &section,
                                                                                Vector3D<Real_v> const &point,
                                                                                Vector3D<Real_v> const &direction,
                                                                                Real_v const &stepMax, Real_v &distance,
                                                                                unsigned int &selectedCone)
  {
    if constexpr (!RecordHitInfo && !ContinueThroughCap) {
      CoaxialConesImplementation::template DistanceToOut<Real_v>(*section.fCoaxialCones, point, direction, stepMax,
                                                                 distance);
    } else {
      distance     = Real_v(-1.);
      selectedCone = section.fCoaxialCones->fConeStructVector.size();
      for (unsigned int coneIndex = 0; coneIndex < section.fCoaxialCones->fConeStructVector.size(); ++coneIndex) {
        Real_v coneDistance(kInfLength);
        const auto &cone = *section.fCoaxialCones->fConeStructVector[coneIndex];
        bool continued   = false;
        if constexpr (ContinueThroughCap) {
          const Real_v radius      = ConeUtilities::GetRadiusOfConeAtPoint<Real_v, false>(cone, point.z());
          const Real_v rho2        = point.Perp2();
          const Real_v innerRadius = ConeUtilities::GetRadiusOfConeAtPoint<Real_v, true>(cone, point.z());
          if (rho2 < MakeMinusTolerantSquare<true>(radius, Real_v(kTolerance) * cone.fSecRMax) &&
              ((cone.fRmin1 == 0. && cone.fRmin2 == 0.) ||
               rho2 > MakePlusTolerantSquare<true>(innerRadius, Real_v(kTolerance) * cone.fSecRMin))) {
            // Select the physical continuation before solving; an internal cap
            // cannot invoke the primitive's wider radial surface convention.
            continued      = true;
            const Real_v a = direction.Perp2();
            const Real_v b = point.x() * direction.x() + point.y() * direction.y();
            coneDistance =
                (direction.z() > Real_v(0.) ? cone.fDz - point.z() : -cone.fDz - point.z()) / NonZero(direction.z());
            const Real_v outerDirT         = direction.z() * cone.fOuterSlope;
            const Real_v outerA            = a - outerDirT * outerDirT;
            const Real_v outerB            = b - radius * outerDirT;
            const Real_v outerC            = rho2 - radius * radius;
            const Real_v outerDiscriminant = outerB * outerB - outerA * outerC;
            if (outerDiscriminant >= Real_v(0.)) {
              const Real_v delta = Sqrt(outerDiscriminant);
              const Real_v outerExit =
                  outerB >= Real_v(0.) ? outerC / NonZero(-outerB - delta) : (-outerB + delta) / NonZero(outerA);
              if (outerExit > Real_v(0.)) coneDistance = Min(coneDistance, outerExit);
            }
            if (cone.fRmin1 > 0. || cone.fRmin2 > 0.) {
              // Solve the real inner side without the primitive's wider surface shortcut.
              const Real_v dirT         = direction.z() * cone.fInnerSlope;
              const Real_v innerA       = a - dirT * dirT;
              const Real_v innerB       = b - innerRadius * dirT;
              const Real_v innerC       = rho2 - innerRadius * innerRadius;
              const Real_v discriminant = innerB * innerB - innerA * innerC;
              if (discriminant >= Real_v(0.) && (innerB != Real_v(0.) || discriminant != Real_v(0.))) {
                const Real_v delta = Sqrt(discriminant);
                const Real_v innerExit =
                    innerB >= Real_v(0.) ? (-innerB - delta) / NonZero(innerA) : innerC / NonZero(-innerB + delta);
                if (innerExit >= Real_v(0.)) coneDistance = Min(coneDistance, innerExit);
              }
            }
            if (!cone.IsFullPhi()) {
              // Keep real phi exits, including an outward start on a phi face.
              Real_v phiExit(kInfLength);
              bool validPhi     = false;
              const auto &wedge = cone.fPhiWedge;
              ConeUtilities::PhiPlaneTrajectoryIntersection<Real_v, ConeTypes::UniversalCone, true, false>(
                  cone.fAlongPhi1x, cone.fAlongPhi1y, wedge.GetNormal1().x(), wedge.GetNormal1().y(), cone, point,
                  direction, phiExit, validPhi);
              if (validPhi) coneDistance = Min(coneDistance, phiExit);
              ConeUtilities::PhiPlaneTrajectoryIntersection<Real_v, ConeTypes::UniversalCone, true, false>(
                  cone.fAlongPhi2x, cone.fAlongPhi2y, wedge.GetNormal2().x(), wedge.GetNormal2().y(), cone, point,
                  direction, phiExit, validPhi);
              if (validPhi) coneDistance = Min(coneDistance, phiExit);
            }
          }
        }
        if (!continued) SectionImpl_t::template DistanceToOut<Real_v>(cone, point, direction, stepMax, coneDistance);
        if (coneDistance > distance) {
          distance = coneDistance;
          // Keep the failed-solve sentinel, but do not record it as a boundary.
          selectedCone =
              coneDistance == Real_v(kInfLength) ? section.fCoaxialCones->fConeStructVector.size() : coneIndex;
        }
      }
    }
  }

  /// @brief Record a final outer-face hit when its RZ line supports the full contour.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SetOuterExitHit(GenericPolyconeSection const &section,
                                                                           unsigned int coneIndex,
                                                                           Vector3D<Real_v> const &hitPoint,
                                                                           Vector3D<Real_v> const &dir,
                                                                           SurfaceHitView<Real_v> *hitInfo)
  {
    if (coneIndex >= section.fOuterFaceSupports.size() || !section.fOuterFaceSupports[coneIndex]) return;

    ConeStruct<Precision> const &cone = *section.fCoaxialCones->fConeStructVector[coneIndex];
    const Vector3D<Real_v> localPoint = hitPoint - Vector3D<Real_v>(Real_v(0.), Real_v(0.), Real_v(section.fShift));
    const Real_v rho                  = localPoint.Perp();
    if (Abs(StrictOuterSurfaceDistance(cone, Vector3D<Precision>(localPoint), rho)) >= kTolerance) return;
    if (localPoint.x() * dir.x() + localPoint.y() * dir.y() - rho * cone.fOuterSlope * dir.z() < Real_v(0.)) return;

    hitInfo->SetLeftBehind(true);
    if (hitInfo->WantsNormal()) {
      // Reuse the cone's cached unit-normal factors rather than normalizing the gradient again.
      const Real_v invRhoSec = cone.fInvSecRMax / NonZero(rho);
      hitInfo->SetNormal(Vector3D<Real_v>(localPoint.x() * invRhoSec, localPoint.y() * invRhoSec, cone.fZNormOuter));
    }
  }

  /// @brief Classify a final section exit against whole-solid supporting surfaces.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SetSupportingExitHit(
      UnplacedStruct_t const &polycone, int sectionIndex, unsigned int coneIndex, Vector3D<Real_v> const &hitPoint,
      Vector3D<Real_v> const &dir, SurfaceHitView<Real_v> *hitInfo)
  {
    const bool lowerCap = Abs(hitPoint.z() - Real_v(polycone.GetZAtPlane(0))) < Real_v(kTolerance);
    const bool upperCap =
        Abs(hitPoint.z() - Real_v(polycone.GetZAtPlane(polycone.GetNSections()))) < Real_v(kTolerance);
    // At a closing vertex an incident cap can face against the actual exit.
    if ((lowerCap && dir.z() < Real_v(0.)) || (upperCap && dir.z() > Real_v(0.))) {
      SectionImpl_t::SetZExitHit(hitInfo, upperCap);
      return;
    }

    GenericPolyconeSection const &section = polycone.GetSection(sectionIndex);
    SetOuterExitHit(section, coneIndex, hitPoint, dir, hitInfo);
    if (hitInfo->fLeftBehind) return;

    const Vector3D<Real_v> localPoint = hitPoint - Vector3D<Real_v>(Real_v(0.), Real_v(0.), Real_v(section.fShift));
    if (polycone.fDPhi < kTwoPi && coneIndex < section.fCoaxialCones->fConeStructVector.size()) {
      ConeStruct<Precision> const &cone = *section.fCoaxialCones->fConeStructVector[coneIndex];
      if (ConeUtilities::IsOnStartPhi<Real_v>(cone, localPoint) && dir.Dot(cone.fPhiWedge.GetNormal1()) < Real_v(0.)) {
        SectionImpl_t::template SetPhiExitHit<Real_v, true>(cone, hitInfo);
        return;
      }
      if (ConeUtilities::IsOnEndPhi<Real_v>(cone, localPoint) && dir.Dot(cone.fPhiWedge.GetNormal2()) < Real_v(0.)) {
        SectionImpl_t::template SetPhiExitHit<Real_v, false>(cone, hitInfo);
        return;
      }
    }

    // Non-supporting exit. An exit on a section z end crosses an internal step
    // (+-z along the ray); otherwise report the owning surface normal (inner
    // cone, non-supporting outer piece).
    hitInfo->SetLeftBehind(false);
    if (hitInfo->WantsNormal()) {
      Vector3D<Precision> normal(0., 0., dir.z() > Real_v(0.) ? 1. : -1.);
      const bool stepExit = Abs(Abs(localPoint.z()) - Real_v(section.fCoaxialCones->fDz)) < Real_v(kTolerance) &&
                            localPoint.z() * dir.z() > Real_v(0.);
      // The winning cone also supplies its nearest normal for tolerance-sized
      // exits whose hit point has rounded past the strict surface band.
      if (!stepExit) {
        const auto &cone = *section.fCoaxialCones->fConeStructVector[coneIndex];
        // Select the departing side rather than averaging entering and exiting faces at a vertex.
        if (ConeUtilities::IsOnConicalSurface<Real_v, false>(cone, localPoint) &&
            dir.Dot(ConeUtilities::GetNormal<Real_v, false>(cone, localPoint)) > Real_v(0.)) {
          SectionImpl_t::template SetConicalExitHit<Real_v, false>(cone, localPoint, dir, Real_v(0.), hitInfo);
          hitInfo->SetLeftBehind(false);
          return;
        }
        if ((cone.fRmin1 > 0. || cone.fRmin2 > 0.) &&
            ConeUtilities::IsOnConicalSurface<Real_v, true>(cone, localPoint) &&
            dir.Dot(ConeUtilities::GetNormal<Real_v, true>(cone, localPoint)) > Real_v(0.)) {
          SectionImpl_t::template SetConicalExitHit<Real_v, true>(cone, localPoint, dir, Real_v(0.), hitInfo);
          return;
        }
        cone.Normal(Vector3D<Precision>(localPoint), normal);
      }
      hitInfo->SetNormal(Vector3D<Real_v>(normal));
    }
  }

  /// @brief Compute the signed distance to a cone outer side surface.
  /// @details Uses the original outer radii stored in the cone struct rather
  /// than radii widened for degenerate cone handling. The caller passes
  /// precomputed `rho` so strict-surface scans do not repeatedly calculate the
  /// same cylindrical radius.
  /// @param cone Cone section to test.
  /// @param point Section-local query point.
  /// @param rho Cylindrical radius of `point`.
  /// @return Signed distance to the outer side surface.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Precision StrictOuterSurfaceDistance(
      ConeStruct<Precision> const &cone, Vector3D<Precision> const &point, Precision rho)
  {
    if (Abs(cone.fRmax1 - cone.fRmax2) < cone.fOuterTolerance) {
      return rho - cone.fRmax2;
    }

    const Precision projectedRadius = rho - point.z() * cone.fTanRMax;
    const Precision referenceRadius = cone.fRmax2 - cone.fDz * cone.fTanRMax;
    return (projectedRadius - referenceRadius) / cone.fSecRMax;
  }

  /// @brief Compute the signed distance to a cone inner side surface.
  /// @details Uses the original inner radii stored in the cone struct rather
  /// than radii widened for degenerate cone handling. The result is used only
  /// as a strict surface ownership test, so callers compare its absolute value
  /// with tolerance.
  /// @param cone Cone section to test.
  /// @param point Section-local query point.
  /// @param rho Cylindrical radius of `point`.
  /// @return Signed distance to the inner side surface.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Precision StrictInnerSurfaceDistance(
      ConeStruct<Precision> const &cone, Vector3D<Precision> const &point, Precision rho)
  {
    if (Abs(cone.fRmin1 - cone.fRmin2) < cone.fInnerTolerance) {
      return rho - cone.fRmin2;
    }

    const Precision projectedRadius = rho - point.z() * cone.fTanRMin;
    const Precision referenceRadius = cone.fRmin2 - cone.fDz * cone.fTanRMin;
    return (projectedRadius - referenceRadius) / cone.fSecRMin;
  }

  /// @brief Test whether a point belongs to a cone z-plane annulus.
  /// @details This is a strict bounded-plane test: the point must be on the
  /// requested z plane and inside the original radial interval of that plane.
  /// It is used to distinguish real endcap ownership from artifacts of widened
  /// degenerate radii.
  /// @param cone Cone section to test.
  /// @param point Section-local query point.
  /// @param upperPlane Selects the upper z plane when true, lower when false.
  /// @param rho Cylindrical radius of `point`.
  /// @return True if the point is on the selected bounded z plane.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsWithinStrictZPlaneBand(ConeStruct<Precision> const &cone,
                                                                                    Vector3D<Precision> const &point,
                                                                                    bool upperPlane, Precision rho)
  {
    const Precision planeZ      = upperPlane ? cone.fDz : -cone.fDz;
    const Precision surfaceRMin = upperPlane ? cone.fRmin2 : cone.fRmin1;
    const Precision surfaceRMax = upperPlane ? cone.fRmax2 : cone.fRmax1;
    return Abs(point.z() - planeZ) < kTolerance && rho > (surfaceRMin - kTolerance) && rho < (surfaceRMax + kTolerance);
  }

  /// @brief Test whether a point is on any strictly owned cone surface.
  /// @details Checks z-plane annuli, inner/outer conical surfaces, and phi
  /// planes using the original cone dimensions. This is deliberately stricter
  /// than the normal cone classification because generic-polycone convention
  /// repair must not treat artificial widened surfaces as real boundaries.
  /// @param cone Cone section to test.
  /// @param point Section-local query point.
  /// @param rho Cylindrical radius of `point`.
  /// @return True if the point lies on a real boundary of `cone`.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsOnStrictConeSurface(ConeStruct<Precision> const &cone,
                                                                                 Vector3D<Precision> const &point,
                                                                                 Precision rho)
  {
    if (Abs(point.z()) > (cone.fDz + kTolerance)) {
      return false;
    }

    if (IsWithinStrictZPlaneBand(cone, point, false, rho) || IsWithinStrictZPlaneBand(cone, point, true, rho)) {
      return true;
    }

    if (Abs(StrictOuterSurfaceDistance(cone, point, rho)) < kTolerance) {
      return true;
    }

    if ((cone.fRmin1 > Precision(0.) || cone.fRmin2 > Precision(0.)) &&
        Abs(StrictInnerSurfaceDistance(cone, point, rho)) < kTolerance) {
      return true;
    }

    if (!cone.IsFullPhi() &&
        (ConeUtilities::IsOnStartPhi<Precision>(cone, point) || ConeUtilities::IsOnEndPhi<Precision>(cone, point))) {
      return true;
    }

    return false;
  }

  /// @brief Test whether a point is on any strictly owned cone surface.
  /// @details Convenience overload that computes the cylindrical radius once
  /// for callers that do not already have it.
  /// @param cone Cone section to test.
  /// @param point Section-local query point.
  /// @return True if the point lies on a real boundary of `cone`.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsOnStrictConeSurface(ConeStruct<Precision> const &cone,
                                                                                 Vector3D<Precision> const &point)
  {
    return IsOnStrictConeSurface(cone, point, point.Perp());
  }

  /// @brief Reconstruct a normal from strictly owned section surfaces.
  /// @details Multiple coaxial cone pieces may meet at the same section-local
  /// point. Normals from all strictly owning cone pieces are accumulated and
  /// normalized so edge/corner points can still produce a stable direction.
  /// @param section Generic polycone section to test.
  /// @param localPoint Section-local query point.
  /// @param normal Output normal when a strict owner is found.
  /// @return True if at least one strict surface contributed a valid normal.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool TryGetStrictSectionSurfaceNormal(
      GenericPolyconeSection const &section, Vector3D<Precision> const &localPoint, Vector3D<Precision> &normal)
  {
    normal.Set(0.);
    bool valid = false;
    for (auto const *cone : section.fCoaxialCones->fConeStructVector) {
      Vector3D<Precision> coneNormal;
      if (cone->Normal(localPoint, coneNormal) && IsOnStrictConeSurface(*cone, localPoint)) {
        normal += coneNormal;
        valid = true;
      }
    }

    if (!valid || normal.Mag2() < kToleranceSquared) {
      normal.Set(0.);
      return false;
    }

    normal.Normalize();
    return true;
  }

  /// @brief Cheaply reject points that cannot be on a section surface.
  /// @details This protects the positive-distance `DistanceToIn` convention
  /// repair from scanning all cone pieces for ordinary outside rays. The first
  /// test uses squared radial bounds and the section z range; only plausible
  /// surface starts pay the square root and strict per-cone surface checks.
  /// @param section Generic polycone section to test.
  /// @param localPoint Section-local query point.
  /// @return True if the point is close enough to require strict surface tests.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsNearSectionSurface(GenericPolyconeSection const &section,
                                                                                Vector3D<Precision> const &localPoint)
  {
    const Precision rawMinRadius = section.fCoaxialCones->fMinR - kTolerance;
    const Precision minRadius    = rawMinRadius > Precision(0.) ? rawMinRadius : Precision(0.);
    const Precision maxRadius    = section.fCoaxialCones->fMaxR + kTolerance;
    const Precision rho2         = localPoint.Perp2();
    if (Abs(localPoint.z()) > section.fCoaxialCones->fDz + kTolerance || rho2 < minRadius * minRadius ||
        rho2 > maxRadius * maxRadius) {
      return false;
    }

    const Precision rho = Sqrt(rho2);
    for (auto const *cone : section.fCoaxialCones->fConeStructVector) {
      if (IsOnStrictConeSurface(*cone, localPoint, rho)) return true;
    }

    return Abs(rho - section.fCoaxialCones->fMinR) < kTolerance || Abs(rho - section.fCoaxialCones->fMaxR) < kTolerance;
  }

  /// @brief Check that a ray from a section surface point travels through section material.
  /// @details An inward face normal is not enough at a profile vertex, where the ray can leave the material wedge.
  /// @param remaining Section exit distance from the point pushed by kTolerance along the ray.
  /// @return True if the pushed point is not outside and more than kTolerance from the section exit.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool TravelsIntoSection(GenericPolyconeSection const &section,
                                                                              Vector3D<Precision> const &localPoint,
                                                                              Vector3D<Precision> const &direction,
                                                                              Precision &remaining)
  {
    const Vector3D<Precision> pushedPoint = localPoint + direction * kTolerance;
    Inside_t pushedInside                 = EInside::kOutside;
    CoaxialConesImplementation::template Inside<Precision>(*section.fCoaxialCones, pushedPoint, pushedInside);
    remaining = kInfLength;
    if (pushedInside == EInside::kOutside) return false;
    CoaxialConesImplementation::template DistanceToOut<Precision>(*section.fCoaxialCones, pushedPoint, direction,
                                                                  kInfLength, remaining);
    return remaining > kTolerance && remaining < kInfLength;
  }

  /// @brief Check whether a section z boundary is exposed to the polycone exterior.
  /// @details A section-local end plane is not always a real polycone boundary:
  /// another section can occupy the same global z plane. The boundary is exposed
  /// at the first/last section, when the neighboring section classifies the
  /// point as outside, or when the point is on a radial ring that remains a true
  /// surface after the section hand-off.
  /// @param polycone Generic polycone storage.
  /// @param index Index of `section` in `polycone`.
  /// @param section Section owning `localPoint`.
  /// @param globalPoint Polycone-local query point.
  /// @param localPoint Section-local query point.
  /// @return True if the z boundary is a real exposed surface.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsExposedSectionZBoundary(
      UnplacedStruct_t const &polycone, int index, GenericPolyconeSection const &section,
      Vector3D<Precision> const &globalPoint, Vector3D<Precision> const &localPoint)
  {
    const bool onLowerPlane = Abs(localPoint.z() + section.fCoaxialCones->fDz) < kTolerance;
    const bool onUpperPlane = Abs(localPoint.z() - section.fCoaxialCones->fDz) < kTolerance;

    if (!onLowerPlane && !onUpperPlane) {
      return false;
    }

    if (onLowerPlane) {
      if (index == 0) {
        return true;
      }

      GenericPolyconeSection const &lowerSection = polycone.GetSection(index - 1);
      const auto lowerLocalPoint                 = globalPoint - Vector3D<Precision>(0, 0, lowerSection.fShift);
      Inside_t lowerInside                       = EInside::kOutside;
      CoaxialConesImplementation::template Inside<Precision>(*lowerSection.fCoaxialCones, lowerLocalPoint, lowerInside);
      if (lowerInside == EInside::kOutside) {
        return true;
      }

      return CoaxialConesImplementation::template IsOnRing<Precision, true>(*section.fCoaxialCones, localPoint) ||
             CoaxialConesImplementation::template IsOnRing<Precision, false>(*lowerSection.fCoaxialCones,
                                                                             lowerLocalPoint);
    }

    if (index == polycone.GetNSections() - 1) {
      return true;
    }

    GenericPolyconeSection const &upperSection = polycone.GetSection(index + 1);
    const auto upperLocalPoint                 = globalPoint - Vector3D<Precision>(0, 0, upperSection.fShift);
    Inside_t upperInside                       = EInside::kOutside;
    CoaxialConesImplementation::template Inside<Precision>(*upperSection.fCoaxialCones, upperLocalPoint, upperInside);
    if (upperInside == EInside::kOutside) {
      return true;
    }

    return CoaxialConesImplementation::template IsOnRing<Precision, false>(*section.fCoaxialCones, localPoint) ||
           CoaxialConesImplementation::template IsOnRing<Precision, true>(*upperSection.fCoaxialCones, upperLocalPoint);
  }

  /// @brief Check radial ownership of a coaxial-cones z plane using squared radius.
  /// @details This is the cheap equivalent of asking whether a point on a
  /// section transition is covered by a neighbor section. It avoids the full
  /// coaxial-cones classifier and reports radial ring edges separately because
  /// those remain exposed polycone surfaces.
  /// @param coaxialCones Coaxial-cones section helper.
  /// @param localPoint Section-local point on the queried z plane.
  /// @param lowerPlane Select lower z plane when true, upper z plane otherwise.
  /// @param r2 Squared radial coordinate of `localPoint`.
  /// @param onRing Output true if the point is on an inner/outer radial ring.
  /// @return True if the z-plane annulus contains the point.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsOnZPlaneBand(
      CoaxialConesStruct<Precision> const &coaxialCones, Vector3D<Precision> const &localPoint, bool lowerPlane,
      Precision r2, bool &onRing)
  {
    bool inBand = false;
    onRing      = false;
    for (auto const *cone : coaxialCones.fConeStructVector) {
      const Precision planeZ = lowerPlane ? -cone->fDz : cone->fDz;
      const bool onPlane     = Abs(localPoint.z() - planeZ) < kTolerance;
      if (!onPlane) continue;

      const Precision rmin      = lowerPlane ? cone->fRmin1 : cone->fRmin2;
      const Precision rmax      = lowerPlane ? cone->fRmax1 : cone->fRmax2;
      const Precision minRadius = Max(Precision(0.), rmin - kTolerance);
      const Precision maxRadius = rmax + kTolerance;
      const bool aboveInner     = rmin < kTolerance || r2 > minRadius * minRadius;

      const Precision rminLow  = Max(Precision(0.), rmin - kTolerance);
      const Precision rminHigh = rmin + kTolerance;
      const Precision rmaxLow  = Max(Precision(0.), rmax - kTolerance);
      const Precision rmaxHigh = rmax + kTolerance;
      const bool inRadialBand  = aboveInner && r2 < maxRadius * maxRadius;
      const bool onRadialRing =
          (r2 > rminLow * rminLow && r2 < rminHigh * rminHigh) || (r2 > rmaxLow * rmaxLow && r2 < rmaxHigh * rmaxHigh);
      if (!inRadialBand && !onRadialRing) continue;

      // Shared z-plane ownership is valid only inside the phi wedge; otherwise
      // partial-phi outside points would be treated as material hand-offs.
      if (!cone->fPhiWedge.ContainsWithBoundary(localPoint)) continue;

      if (inRadialBand) inBand = true;
      onRing |= onRadialRing;
    }
    return inBand;
  }

  /// @brief Return whether a section-local point is in the band of a conical wall or of a phi face.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool OnSectionSideBand(GenericPolyconeSection const &section,
                                                                             Vector3D<Real_v> const &point)
  {
    for (auto const *cone : section.fCoaxialCones->fConeStructVector) {
      if (cone->fDPhi < kTwoPi && cone->fPhiWedge.Inside(point) != EInside::kInside) return true;
      if (Abs(SectionImpl_t::template SafeDistanceToConicalSurface<Real_v, false>(*cone, point)) < Real_v(kTolerance))
        return true;
      if (cone->fRmin1 > 0. || cone->fRmin2 > 0.) {
        if (Abs(SectionImpl_t::template SafeDistanceToConicalSurface<Real_v, true>(*cone, point)) < Real_v(kTolerance))
          return true;
      }
    }
    return false;
  }

  /// @brief Return whether a band start reaches @p hit inside the end of its own section.
  template <typename Real_v>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static bool StartFollowsMaterial(UnplacedStruct_t const &polycone,
                                                                                  int startIndex, bool upperEnd,
                                                                                  Vector3D<Real_v> const &point,
                                                                                  Vector3D<Real_v> const &hit)
  {
    GenericPolyconeSection const &section = polycone.GetSection(startIndex);
    const Real_v rho                      = hit.Perp();
    bool inMaterial                       = false;
    for (auto const *cone : section.fCoaxialCones->fConeStructVector) {
      if (cone->fDPhi < kTwoPi && cone->fPhiWedge.Inside(point) != EInside::kInside) return false;
      inMaterial |= rho > Real_v((upperEnd ? cone->fRmin2 : cone->fRmin1) + kTolerance) &&
                    rho < Real_v((upperEnd ? cone->fRmax2 : cone->fRmax1) - kTolerance);
    }
    if (!inMaterial || Abs(hit.z() - point.z()) <= Real_v(kTolerance)) return false;
    if (polycone.GetSectionIndex(point.z()) != startIndex) return false;
    return OnSectionSideBand(section, point - Vector3D<Precision>(0, 0, section.fShift));
  }

  /// @brief Test whether a section-local z-plane point is an internal hand-off.
  /// @details Section cone helpers report their own z end planes as surfaces.
  /// Generic polycones must ignore that zero when the same global z plane is
  /// covered by a neighboring section and is therefore not exposed.
  VECCORE_ATT_HOST_DEVICE static bool IsNonExposedSectionZBoundary(UnplacedStruct_t const &polycone, int index,
                                                                   GenericPolyconeSection const &section,
                                                                   Vector3D<Precision> const &globalPoint,
                                                                   Vector3D<Precision> const &localPoint)
  {
    const bool onLowerPlane = Abs(localPoint.z() + section.fCoaxialCones->fDz) < kTolerance;
    const bool onUpperPlane = Abs(localPoint.z() - section.fCoaxialCones->fDz) < kTolerance;
    if (!onLowerPlane && !onUpperPlane) return false;

    const int neighborIndex = onLowerPlane ? index - 1 : index + 1;
    if (neighborIndex < 0 || neighborIndex >= polycone.GetNSections()) return false;

    GenericPolyconeSection const &neighborSection = polycone.GetSection(neighborIndex);
    const auto neighborLocalPoint                 = globalPoint - Vector3D<Precision>(0, 0, neighborSection.fShift);
    const Precision r2                            = localPoint.Perp2();

    bool currentRing       = false;
    bool neighborRing      = false;
    const bool currentBand = IsOnZPlaneBand(*section.fCoaxialCones, localPoint, onLowerPlane, r2, currentRing);
    const bool neighborBand =
        IsOnZPlaneBand(*neighborSection.fCoaxialCones, neighborLocalPoint, !onLowerPlane, r2, neighborRing);
    return currentBand && neighborBand && !currentRing && !neighborRing && !OnSectionSideBand(section, localPoint) &&
           !OnSectionSideBand(neighborSection, neighborLocalPoint);
  }

  /// @brief Compute inside safety to section lateral/phi boundaries only.
  /// @details Used to replace a section-local zero z safety when that z plane
  /// is an internal hand-off, not a real generic-polycone boundary.
  VECCORE_ATT_HOST_DEVICE static bool ComputeSectionSafetyToOutIgnoringZ(GenericPolyconeSection const &section,
                                                                         Vector3D<Precision> const &localPoint,
                                                                         Precision &safety)
  {
    safety             = kInfLength;
    bool found         = false;
    bool haveRadius    = false;
    Precision r        = 0.;
    const Precision r2 = localPoint.Perp2();
    for (auto const *cone : section.fCoaxialCones->fConeStructVector) {
      if (Abs(localPoint.z()) > cone->fDz + kTolerance) continue;

      const Precision outerRadius = Abs(cone->fRmax1 - cone->fRmax2) < cone->fOuterTolerance
                                        ? cone->fRmax2
                                        : cone->fRmax2 - cone->fDz * cone->fTanRMax + localPoint.z() * cone->fTanRMax;
      const Precision outerLimit  = outerRadius + kTolerance * cone->fSecRMax;
      if (r2 > outerLimit * outerLimit) continue;

      if (cone->fRmin1 > Precision(0.) || cone->fRmin2 > Precision(0.)) {
        const Precision innerRadius = Abs(cone->fRmin1 - cone->fRmin2) < cone->fInnerTolerance
                                          ? cone->fRmin2
                                          : cone->fRmin2 - cone->fDz * cone->fTanRMin + localPoint.z() * cone->fTanRMin;
        const Precision innerLimit  = Max(Precision(0.), innerRadius - kTolerance * cone->fSecRMin);
        if (r2 < innerLimit * innerLimit) continue;
      }

      // The squared radial band rejects most non-owning cone pieces. Only the
      // remaining candidates pay the sqrt needed by the exact side safeties.
      if (!haveRadius) {
        r          = Sqrt(r2);
        haveRadius = true;
      }

      Precision coneSafety = -StrictOuterSurfaceDistance(*cone, localPoint, r);
      if (coneSafety < -kTolerance) continue;

      if (cone->fRmin1 > Precision(0.) || cone->fRmin2 > Precision(0.)) {
        const Precision innerSafety = StrictInnerSurfaceDistance(*cone, localPoint, r);
        if (innerSafety < -kTolerance) continue;
        coneSafety = Min(coneSafety, innerSafety);
      }

      if (!cone->IsFullPhi()) {
        const Precision phiSafety = cone->fPhiWedge.SafetyToOut(localPoint);
        if (phiSafety < -kTolerance) continue;
        coneSafety = Min(coneSafety, phiSafety);
      }

      safety = Min(safety, Max(Precision(0.), coneSafety));
      found  = true;
    }
    return found;
  }

  /// @brief Test whether a shared z-plane point lies on a radial shell edge.
  /// @details Generic polycones can have radial shell edges at section
  /// transitions. Unlike a fully shared z plane, these edges remain true surface
  /// points and must not be collapsed to inside when both adjacent sections
  /// classify the point as surface.
  /// @param polycone Generic polycone storage.
  /// @param indexLow Lower adjacent section index.
  /// @param indexHigh Upper adjacent section index.
  /// @param localPoint Polycone-local query point.
  /// @return True if the point belongs to a shared radial ring.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool IsSharedSectionRing(UnplacedStruct_t const &polycone,
                                                                               int indexLow, int indexHigh,
                                                                               Vector3D<Real_v> const &localPoint)
  {
    GenericPolyconeSection const &sectionLow  = polycone.GetSection(indexLow);
    GenericPolyconeSection const &sectionHigh = polycone.GetSection(indexHigh);
    const auto localLowPoint                  = localPoint - Vector3D<Precision>(0, 0, sectionLow.fShift);
    const auto localHighPoint                 = localPoint - Vector3D<Precision>(0, 0, sectionHigh.fShift);

    return CoaxialConesImplementation::template IsOnRing<Real_v, false>(*sectionLow.fCoaxialCones, localLowPoint) ||
           CoaxialConesImplementation::template IsOnRing<Real_v, true>(*sectionHigh.fCoaxialCones, localHighPoint);
  }

  /// @brief Repair `SafetyToIn` answers for near-surface convention queries.
  /// @details This is intentionally not inlined: for normal outside queries the
  /// current-section safety is not close to zero, so keeping the full
  /// classification and normal-reconstruction block out of the hot caller
  /// avoids register pressure and code-size overhead. The helper handles the
  /// current sign convention for wrong-side inside starts and exact surface
  /// starts, including exposed section z boundaries.
  /// @param polycone Generic polycone storage.
  /// @param index Index of `sec` in `polycone`.
  /// @param sec Section used for the current safety estimate.
  /// @param point Polycone-local query point.
  /// @param safety Input/output safety value.
  /// @return True if the helper changed `safety` to a convention value.
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE VECCORE_FORCE_NOINLINE static bool RepairSafetyToInNearSurface(
      UnplacedStruct_t const &polycone, int index, GenericPolyconeSection const &sec, Vector3D<Real_v> const &point,
      Real_v &safety)
  {
    const auto localPoint = point - Vector3D<Precision>(0, 0, sec.fShift);
    Vector3D<Precision> localPointPrecision(localPoint.x(), localPoint.y(), localPoint.z());
    Vector3D<Precision> normal;
    bool completelyInside(false), completelyOutside(false);
    GenericKernelForContainsAndInside<Real_v, true>(polycone, point, completelyInside, completelyOutside);
    if (completelyInside) {
      // SafetyToIn is an outside-state query; strictly inside starts are the
      // wrong side under the current VecGeom sign convention.
      safety = Real_v(-1.);
      return true;
    }
    if (!completelyInside && !completelyOutside) {
      safety = Real_v(0.);
      return true;
    }

    bool surfacePoint = TryGetStrictSectionSurfaceNormal(sec, localPointPrecision, normal);
    if (!surfacePoint) {
      surfacePoint = sec.fCoaxialCones->Normal(localPointPrecision, normal);
    }
    const bool onSectionZBoundary = Abs(localPointPrecision.z() - sec.fCoaxialCones->fDz) < kTolerance ||
                                    Abs(localPointPrecision.z() + sec.fCoaxialCones->fDz) < kTolerance;
    if (surfacePoint &&
        (!onSectionZBoundary ||
         IsExposedSectionZBoundary(polycone, index, sec, Vector3D<Precision>(point.x(), point.y(), point.z()),
                                   localPointPrecision))) {
      safety = Real_v(0.);
      return true;
    }

    return false;
  }

  /// @brief Classify a point against one generic-polycone section.
  /// @details The generic polycone is decomposed into z sections, each backed
  /// by a coaxial-cones helper shifted to its own local origin. This helper
  /// applies that shift and forwards to the section-level classifier.
  /// @param unplaced Generic polycone storage.
  /// @param isect Section index, or a negative value for an outside result.
  /// @param polyconePoint Polycone-local query point.
  /// @param secFullyInside Output true when the section owns the point inside.
  /// @param secFullyOutside Output true when the section classifies outside.
  template <typename Real_v, bool ForInside>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void GenericKernelForASection(
      UnplacedStruct_t const &unplaced, int isect, Vector3D<Real_v> const &polyconePoint, bool &secFullyInside,
      bool &secFullyOutside)
  {

    using namespace ConeTypes;

    if (isect < 0) {
      secFullyInside  = false;
      secFullyOutside = true;
      return;
    }

    GenericPolyconeSection const &sec = unplaced.GetSection(isect);
    Vector3D<Precision> secLocalp     = polyconePoint - Vector3D<Precision>(0, 0, sec.fShift);
#ifdef POLYCONEDEBUG
    std::cerr << " isect=" << isect << "/" << unplaced.GetNSections() << " secLocalP=" << secLocalp
              << ", secShift=" << sec.fShift << " sec.fSolid=" << sec.fSolid << std::endl;
    if (sec.fSolid) sec.fSolid->Print();
#endif

    CoaxialConesImplementation::template GenericKernelForContainsAndInside<Real_v, ForInside>(
        *sec.fCoaxialCones, secLocalp, secFullyInside, secFullyOutside);
  }

  /// @brief Check whether a point is inside or on the generic polycone.
  /// @param genericPolycone Generic polycone storage.
  /// @param point Polycone-local query point.
  /// @param inside Output true for inside or surface points.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Contains(UnplacedStruct_t const &genericPolycone,
                                                                    Vector3D<Real_v> const &point, bool &inside)
  {
    bool unused(false), outside(false);
    GenericKernelForContainsAndInside<Real_v, false>(genericPolycone, point, unused, outside);
    inside = !outside;
  }

  /// @brief Classify a point as inside, outside, or surface.
  /// @param genericPolycone Generic polycone storage.
  /// @param point Polycone-local query point.
  /// @param inside Output `EInside` classification.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(UnplacedStruct_t const &genericPolycone,
                                                                  Vector3D<Real_v> const &point, Inside_t &inside)
  {
    bool completelyinside(false), completelyoutside(false);
    GenericKernelForContainsAndInside<Real_v, true>(genericPolycone, point, completelyinside, completelyoutside);
    inside = EInside::kSurface;
    if (completelyoutside) inside = EInside::kOutside;
    if (completelyinside) inside = EInside::kInside;
  }

  /// @brief Shared point-classification implementation for `Contains` and `Inside`.
  /// @details The z coordinate is probed at `z +/- kTolerance` to handle points
  /// near section transition planes. `Contains` only needs to prove outside,
  /// while `Inside` also needs a positive inside decision; when two neighboring
  /// sections both report surface, shared z planes are treated as inside except
  /// for radial shell rings that remain exposed surfaces.
  /// @param unplaced Generic polycone storage.
  /// @param localPoint Polycone-local query point.
  /// @param completelyInside Output true when the point is conclusively inside.
  /// @param completelyOutside Output true when the point is conclusively outside.
  template <typename Real_v, bool ForInside>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void GenericKernelForContainsAndInside(
      UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &localPoint, bool &completelyInside,
      bool &completelyOutside)
  {
    int indexLow  = unplaced.GetSectionIndex(localPoint.z() - kTolerance);
    int indexHigh = unplaced.GetSectionIndex(localPoint.z() + kTolerance);
    if (indexLow < 0 && indexHigh < 0) {
      completelyOutside = true;
      return;
    }
    if (indexLow < 0 && indexHigh == 0) {
      // Check location in section 0 and return
      GenericKernelForASection<Real_v, ForInside>(unplaced, 0, localPoint, completelyInside, completelyOutside);
      return;
    }
    if (indexHigh < 0 && indexLow == (unplaced.GetNSections() - 1)) {
      // Check location in section N-1 and return
      GenericKernelForASection<Real_v, ForInside>(unplaced, (unplaced.GetNSections() - 1), localPoint, completelyInside,
                                                  completelyOutside);

      return;
    }
    if (indexLow >= 0 && indexHigh >= 0) {
      if (indexLow == indexHigh) {
        // Check location in section indexLow and return
        GenericKernelForASection<Real_v, ForInside>(unplaced, indexLow, localPoint, completelyInside,
                                                    completelyOutside);

        return;
      } else {

        bool secInLow = false, secOutLow = false;
        bool secInHigh = false, secOutHigh = false;

        GenericKernelForASection<Real_v, ForInside>(unplaced, indexLow, localPoint, secInLow, secOutLow);
        GenericKernelForASection<Real_v, ForInside>(unplaced, indexHigh, localPoint, secInHigh, secOutHigh);
        bool surfLow  = !secInLow && !secOutLow;
        bool surfHigh = !secInHigh && !secOutHigh;

        if (surfLow && surfHigh) {
          // Match PolyconeImplementation for shared z planes, except keep
          // generic-polycone radial shell edges, walls and phi faces as true surface boundaries.
          GenericPolyconeSection const &low  = unplaced.GetSection(indexLow);
          GenericPolyconeSection const &high = unplaced.GetSection(indexHigh);
          completelyInside = !IsSharedSectionRing<Real_v>(unplaced, indexLow, indexHigh, localPoint) &&
                             !OnSectionSideBand(low, localPoint - Vector3D<Precision>(0, 0, low.fShift)) &&
                             !OnSectionSideBand(high, localPoint - Vector3D<Precision>(0, 0, high.fShift));
          return;
        } else {
          // else if point is on surface of only one of the two sections then point is actually on surface , the default
          // case,
          // so no need to check

          // What needs to check is if it is outside both ie. Outside indexLow section and Outside indexHigh section
          // then it is certainly outside
          if (secOutLow && secOutHigh) {
            completelyOutside = true;
            return;
          }
        }
      }
    }
  }

private:
  // Keep the rare surface convention repair out of ordinary section entry queries.
  template <typename Real_v>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static bool IsInwardSurfaceEntry(
      UnplacedStruct_t const &polycone, int index, Vector3D<Real_v> const &p,
      Vector3D<Precision> const &localPointPrecision, Vector3D<Real_v> const &v, Real_v distance)
  {
    const auto &sec = polycone.GetSection(index);
    Vector3D<Precision> normal;
    const bool onSectionZBoundary = Abs(localPointPrecision.z() - sec.fCoaxialCones->fDz) < kTolerance ||
                                    Abs(localPointPrecision.z() + sec.fCoaxialCones->fDz) < kTolerance;
    const bool strictSurfaceEntry = TryGetStrictSectionSurfaceNormal(sec, localPointPrecision, normal);
    bool surfaceEntry             = strictSurfaceEntry;
    if (!surfaceEntry && !onSectionZBoundary) {
      surfaceEntry = sec.fCoaxialCones->Normal(localPointPrecision, normal);
    }
    const Real_v normalApproach = -v.Dot(normal);
    Precision remaining         = kInfLength;
    return surfaceEntry &&
           // Shallow inward rays from an exact section surface can make
           // the cone kernel report the next crossing instead of the zero
           // entry. Generic coaxial sections can have degenerate
           // endpoints where the strict per-cone ownership test misses
           // the boundary; in that case a valid section normal is still
           // enough to identify the surface. Require a meaningful inward
           // normal displacement to avoid collapsing true grazing rays to
           // zero for both DistanceToIn/Out. Section end planes often
           // include reduced-contour slivers at vertices. Do not use a
           // fallback normal there to turn a tiny positive hit into a
           // zero-distance entry.
           (!onSectionZBoundary ||
            IsExposedSectionZBoundary(polycone, index, sec, Vector3D<Precision>(p.x(), p.y(), p.z()),
                                      localPointPrecision)) &&
           normalApproach > Real_v(0.) && distance * normalApproach > Real_v(kTolerance) &&
           TravelsIntoSection(sec, localPointPrecision, Vector3D<Precision>(v.x(), v.y(), v.z()), remaining);
  }

public:
  /// @brief Compute distance from an outside point to the generic polycone.
  /// @details The ray is tested against section coaxial-cone helpers in the
  /// direction of increasing or decreasing z. Surface-start convention repair
  /// is intentionally guarded: positive hits are only converted to zero when
  /// the start is plausibly on a real section surface and the ray moves inward
  /// with a meaningful normal component. This avoids turning grazing rays into
  /// simultaneous zero `DistanceToIn`/`DistanceToOut` answers.
  /// @param polycone Generic polycone storage.
  /// @param point Polycone-local ray origin.
  /// @param direction Polycone-local ray direction.
  /// @param stepMax Maximum accepted ray distance.
  /// @param distance Output distance, or `kInfLength` when no entry is found.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToIn(UnplacedStruct_t const &polycone,
                                                                        Vector3D<Real_v> const &point,
                                                                        Vector3D<Real_v> const &direction,
                                                                        Real_v const &stepMax, Real_v &distance)
  {
    // using namespace PolyconeTypes;
    Vector3D<Real_v> p = point;
    Vector3D<Real_v> v = direction;

#ifdef POLYCONEDEBUG
    std::cerr << "Polycone::DistToIn() (spot 1): point=" << point << ", dir=" << direction << ", localPoint=" << p
              << ", localDir=" << v << "\n";
#endif

    // TODO: add bounding box check maybe??

    distance      = kInfLength;
    int increment = (v.z() > 0) ? 1 : -1;
    if (v.z() == Real_v(0.)) increment = 0;
    int index = polycone.GetSectionIndex(p.z());
    if (index < 0) {
      const bool lowerCap  = index == -1;
      index                = lowerCap ? 0 : polycone.GetNSections() - 1;
      const Precision capZ = polycone.GetZAtPlane(lowerCap ? 0 : polycone.GetNSections());
      const bool outsideZ  = lowerCap ? p.z() < Real_v(capZ - kTolerance) : p.z() > Real_v(capZ + kTolerance);
      if (outsideZ) {
        if (lowerCap ? v.z() <= Real_v(0.) : v.z() >= Real_v(0.)) return;
        const Real_v toCap = (Real_v(capZ) - p.z()) / v.z();
        const auto &sec    = polycone.GetSection(index);
        auto capPoint      = p + toCap * v;
        capPoint.z()       = Real_v(capZ) - Real_v(sec.fShift);
        bool onRing        = false;
        // The full solid owns its terminal cap, including a collapsed annulus.
        if (IsOnZPlaneBand(*sec.fCoaxialCones, Vector3D<Precision>(capPoint), lowerCap, capPoint.Perp2(), onRing)) {
          distance = toCap;
          return;
        }
        if (polycone.fDPhi < kTwoPi && sec.fCoaxialCones->fConeStructVector.size() > 0) {
          const auto &wedge = sec.fCoaxialCones->fConeStructVector[0]->fPhiWedge;
          const auto n1 = wedge.GetNormal1(), n2 = wedge.GetNormal2();
          const bool leaves1 =
              capPoint.x() * n1.x() + capPoint.y() * n1.y() < Real_v(0.) && v.x() * n1.x() <= -v.y() * n1.y();
          const bool leaves2 =
              capPoint.x() * n2.x() + capPoint.y() * n2.y() < Real_v(0.) && v.x() * n2.x() <= -v.y() * n2.y();
          // Every section shares this wedge; an exterior cap ray leaving it has no future material.
          if (polycone.fDPhi <= kPi ? leaves1 || leaves2 : leaves1 && leaves2) return;
        }
      }
    }

    const int startIndex = index;
    if (index >= 0 && index < polycone.GetNSections()) {
      GenericPolyconeSection const &sec = polycone.GetSection(index);
      const auto localPoint             = p - Vector3D<Precision>(0, 0, sec.fShift);
      const bool onSectionZBoundary     = Abs(localPoint.z() - Real_v(sec.fCoaxialCones->fDz)) < Real_v(kTolerance) ||
                                          Abs(localPoint.z() + Real_v(sec.fCoaxialCones->fDz)) < Real_v(kTolerance);
      if (onSectionZBoundary) {
        const Vector3D<Precision> localPointPrecision(localPoint.x(), localPoint.y(), localPoint.z());
        if (IsNonExposedSectionZBoundary(polycone, index, sec, Vector3D<Precision>(p.x(), p.y(), p.z()),
                                         localPointPrecision)) {
          // A start on an internal section hand-off is inside the full generic
          // polycone; DistanceToIn must report the wrong-side convention.
          distance = Real_v(-1.);
          return;
        }
        if (v.z() == Real_v(0.)) {
          const int neighbor = localPoint.z() < Real_v(0.) ? index - 1 : index + 1;
          Precision lateralSafety;
          if (neighbor >= 0 && neighbor < polycone.GetNSections() &&
              ComputeSectionSafetyToOutIgnoringZ(sec, localPointPrecision, lateralSafety) && lateralSafety > kTolerance)
            index = neighbor;
        }
      }
    }

    bool triedNeighbor = false;
    do {
      // now we have to find a section
      GenericPolyconeSection const &sec = polycone.GetSection(index);
      auto localPoint                   = p - Vector3D<Precision>(0, 0, sec.fShift);

#ifdef POLYCONEDEBUG
      std::cerr << "Polycone::DistToIn() (spot 2):" << " index=" << index << " NSec=" << polycone.GetNSections()
                << " &sec=" << &sec << " - secPars:" << " secOffset=" << sec.fShift << " Dz=" << sec.fSolid->GetDz()
                << " Rmin1=" << sec.fSolid->GetRmin1() << " Rmin2=" << sec.fSolid->GetRmin2()
                << " Rmax1=" << sec.fSolid->GetRmax1() << " Rmax2=" << sec.fSolid->GetRmax2()
                << " -- calling Cone::DistToIn()...\n";
#endif

      // An adjacent section shares ownership of its incoming plane band.
      const bool allowPreCapBand =
          index != startIndex && Abs(localPoint.z()) < Real_v(sec.fCoaxialCones->fDz + kTolerance);
      CoaxialConesImplementation::template DistanceToIn<Real_v>(*sec.fCoaxialCones, localPoint, v, stepMax, distance,
                                                                allowPreCapBand);

      // A start already in the cap band can enter a side before the rounded plane crossing.
      if (distance > Real_v(kTolerance) && distance < Real_v(kInfLength) &&
          Abs(localPoint.z()) > Real_v(sec.fCoaxialCones->fDz + kTolerance)) {
        const Real_v localHitZ        = p.z() + distance * v.z() - Real_v(sec.fShift);
        const bool onSectionZBoundary = Abs(localHitZ - Real_v(sec.fCoaxialCones->fDz)) < Real_v(kTolerance) ||
                                        Abs(localHitZ + Real_v(sec.fCoaxialCones->fDz)) < Real_v(kTolerance);
        if (onSectionZBoundary && localHitZ * v.z() < Real_v(0.)) {
          const Vector3D<Real_v> hit = p + distance * v;
          const Vector3D<Precision> localHitPrecision(hit.x(), hit.y(), localHitZ);
          const Real_v planeZ =
              Real_v(sec.fShift) + (localHitPrecision.z() > Precision(0.) ? Real_v(sec.fCoaxialCones->fDz)
                                                                          : -Real_v(sec.fCoaxialCones->fDz));
          const Real_v planeDistance = (planeZ - p.z()) / v.z();
          // Only an incoming cap candidate may be snapped; a neighboring radial root keeps its travel.
          if (distance <= planeDistance) {
            if (IsNonExposedSectionZBoundary(polycone, index, sec, Vector3D<Precision>(hit.x(), hit.y(), hit.z()),
                                             localHitPrecision)) {
              distance = kInfLength;
            } else {
              distance = planeDistance;
            }
          }
        }
      }

      bool correctedZero = false;
      if (distance >= Real_v(0.) && distance <= Real_v(kTolerance)) {
        const bool onSectionZBoundary = Abs(localPoint.z() - Real_v(sec.fCoaxialCones->fDz)) < Real_v(kTolerance) ||
                                        Abs(localPoint.z() + Real_v(sec.fCoaxialCones->fDz)) < Real_v(kTolerance);
        if (onSectionZBoundary) {
          Vector3D<Precision> localPointPrecision(localPoint.x(), localPoint.y(), localPoint.z());
          if (IsNonExposedSectionZBoundary(polycone, index, sec, Vector3D<Precision>(p.x(), p.y(), p.z()),
                                           localPointPrecision)) {
            // The section cone sees its own endcap, but the generic polycone
            // owns this shared z plane as interior material.
            distance      = Real_v(-1.);
            correctedZero = true;
          }
        }
      }

      if (!correctedZero && distance > Real_v(0.) && distance < Real_v(kInfLength)) {
        if (Abs(localPoint.z()) < Real_v(sec.fCoaxialCones->fDz + kTolerance)) {
          Vector3D<Precision> localPointPrecision(localPoint.x(), localPoint.y(), localPoint.z());
          if (IsNearSectionSurface(sec, localPointPrecision)) {
            if (IsInwardSurfaceEntry(polycone, index, p, localPointPrecision, v, distance)) distance = Real_v(0.);
          }
        }
      }

#ifdef POLYCONEDEBUG
      std::cerr << "Polycone::DistToIn() (spot 3):" << " distToIn() = " << distance << "\n";
#endif

      if (distance < kInfLength) break;
      if (!increment) {
        // A horizontal start in a shared-plane band can still enter the neighboring section.
        if (triedNeighbor) break;
        triedNeighbor   = true;
        const Real_v dz = Real_v(sec.fCoaxialCones->fDz);
        if (index + 1 < polycone.GetNSections() && Abs(localPoint.z() - dz) < Real_v(kTolerance))
          ++index;
        else if (index > 0 && Abs(localPoint.z() + dz) < Real_v(kTolerance))
          --index;
        else
          break;
        continue;
      }
      index += increment;
    } while (index >= 0 && index < polycone.GetNSections());
    // Material crossing a shared plane is no entry: the band start already follows it.
    if (increment && distance > Real_v(0.) && distance < kInfLength && index - increment >= 0 &&
        index - increment < polycone.GetNSections() &&
        Abs(p.z() + distance * v.z() - Real_v(polycone.GetZAtPlane(increment > 0 ? index : index + 1))) <
            Real_v(kTolerance) &&
        StartFollowsMaterial(polycone, index - increment, increment > 0, p, p + distance * v))
      distance = Real_v(0.);
    return;
  }

  /// @brief Compute distance from an inside point to leave the generic polycone.
  /// @details For multi-section shapes the method walks section by section in
  /// the ray z direction, accumulating local exits and re-entering the next
  /// section at shared z transitions. Boundary starts at the outer z limits are
  /// handled explicitly so the section walk always makes progress.
  /// @param polycone Generic polycone storage.
  /// @param point Polycone-local ray origin.
  /// @param dir Polycone-local ray direction.
  /// @param stepMax Maximum accepted ray distance.
  /// @param distance Output distance, `-1` for wrong-side starts, or accumulated exit distance.
  template <typename Real_v, bool RecordHitInfo>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOutImpl(UnplacedStruct_t const &polycone,
                                                                             Vector3D<Real_v> const &point,
                                                                             Vector3D<Real_v> const &dir,
                                                                             Real_v const &stepMax, Real_v &distance,
                                                                             SurfaceHitView<Real_v> *hitInfo)
  {
    if constexpr (RecordHitInfo) hitInfo->Clear();
    distance            = kInfLength;
    Vector3D<Real_v> pn = point;
    Precision dist      = 0.;
    int increment       = (dir.z() > 0) ? 1 : -1;
    if (dir.z() == Real_v(0.)) increment = 0;

    // specialization for N==1??? It should be a cone in the first place
    if (polycone.GetNSections() == 1) {
      const GenericPolyconeSection &section = polycone.GetSection(0);

      unsigned int selectedCone = 0;
      SectionDistanceToOut<Real_v, RecordHitInfo>(section, point - Vector3D<Precision>(0, 0, section.fShift), dir,
                                                  stepMax, distance, selectedCone);
      if constexpr (RecordHitInfo) {
        if (selectedCone < section.fCoaxialCones->fConeStructVector.size())
          SetSupportingExitHit(polycone, 0, selectedCone, point + distance * dir, dir, hitInfo);
      }

      return;
    }

    int indexLow  = polycone.GetSectionIndex(point.z() - kTolerance);
    int indexHigh = polycone.GetSectionIndex(point.z() + kTolerance);
    int index     = 0;
    if (indexLow < 0 && indexHigh < 0) {
      distance = -1;
      return;
    }

    if (indexLow < 0 && indexHigh >= 0) {
      // At the lower z boundary, a downward ray exits immediately; otherwise
      // use the first real section so the section-walk loop can make progress.
      if (dir.z() < -kTolerance) {
        distance = 0.;
        if constexpr (RecordHitInfo) {
          // The legacy zero return also covers radial misses on this infinite z plane.
          const auto &section = polycone.GetSection(indexHigh);
          Inside_t capInside;
          CoaxialConesImplementation::Inside(*section.fCoaxialCones, point - Vector3D<Real_v>(0., 0., section.fShift),
                                             capInside);
          if (capInside != EInside::kOutside) SectionImpl_t::SetZExitHit(hitInfo, false);
        }
        return;
      }
      indexLow = indexHigh;
    }

    if (indexLow >= 0 && indexHigh < 0) {
      // At the upper z boundary, an upward ray exits immediately; otherwise
      // use the last real section. Without this, the loop body is skipped while
      // indexLow remains valid forever.
      if (dir.z() > kTolerance) {
        distance = 0.;
        if constexpr (RecordHitInfo) {
          // An exit normal is valid only on the finite cap, not its whole plane.
          const auto &section = polycone.GetSection(indexLow);
          Inside_t capInside;
          CoaxialConesImplementation::Inside(*section.fCoaxialCones, point - Vector3D<Real_v>(0., 0., section.fShift),
                                             capInside);
          if (capInside != EInside::kOutside) SectionImpl_t::SetZExitHit(hitInfo, true);
        }
        return;
      }
      indexHigh = indexLow;
    }

    if (indexLow >= 0 && indexHigh >= 0 && indexLow != indexHigh) {
      // At a radial step the point can belong only to the upper section.
      // Resolve start ownership before treating a section-local miss as outside.
      Inside_t lowInside                        = EInside::kOutside;
      Inside_t highInside                       = EInside::kOutside;
      GenericPolyconeSection const &lowSection  = polycone.GetSection(indexLow);
      GenericPolyconeSection const &highSection = polycone.GetSection(indexHigh);
      CoaxialConesImplementation::template Inside<Real_v>(
          *lowSection.fCoaxialCones, point - Vector3D<Precision>(0, 0, lowSection.fShift), lowInside);
      CoaxialConesImplementation::template Inside<Real_v>(
          *highSection.fCoaxialCones, point - Vector3D<Precision>(0, 0, highSection.fShift), highInside);

      const bool lowOwns  = lowInside != EInside::kOutside;
      const bool highOwns = highInside != EInside::kOutside;
      if (!lowOwns && !highOwns) {
        distance = -1.;
        return;
      }

      // A nonzero z component selects the forward side even at grazing incidence.
      int selectedIndex = indexLow;
      if (!lowOwns)
        selectedIndex = indexHigh;
      else if (highOwns && dir.z() > 0.)
        selectedIndex = indexHigh;
      indexLow = indexHigh = selectedIndex;
    }

    Inside_t inside;
    Precision totalDistance                      = 0.;
    int count                                    = 0;
    [[maybe_unused]] int finalSectionIndex       = 0;
    [[maybe_unused]] unsigned int finalConeIndex = 0;
    do {

      if (indexLow >= 0 && indexHigh >= 0) {
        count++;
        index                                 = indexLow;
        const GenericPolyconeSection &section = polycone.GetSection(index);
        pn.z() -= section.fShift;
        CoaxialConesImplementation::template Inside<Real_v>(*section.fCoaxialCones, pn, inside);
        if (inside == EInside::kOutside) {
          if (count == 1) {
            distance = -1;
            return;
          } else {
            distance = totalDistance;
            if constexpr (RecordHitInfo) {
              GenericPolyconeSection const &finalSection = polycone.GetSection(finalSectionIndex);
              if (finalConeIndex < finalSection.fCoaxialCones->fConeStructVector.size())
                SetSupportingExitHit(polycone, finalSectionIndex, finalConeIndex, point + distance * dir, dir, hitInfo);
            }
            return;
          }
        } else {
          unsigned int selectedCone = 0;
          if (VECGEOM_UNLIKELY(count > 1 &&
                               Abs(Abs(pn.z()) - Real_v(section.fCoaxialCones->fDz)) < Real_v(kTolerance) &&
                               pn.z() * dir.z() < Real_v(0.)))
            SectionDistanceToOut<Real_v, RecordHitInfo, true>(section, pn, dir, stepMax, dist, selectedCone);
          else
            SectionDistanceToOut<Real_v, RecordHitInfo>(section, pn, dir, stepMax, dist, selectedCone);
          if constexpr (RecordHitInfo) {
            finalSectionIndex = index;
            finalConeIndex    = selectedCone;
          }
          if (totalDistance < kTolerance && dist < kTolerance) {
            Vector3D<Precision> localPointPrecision(pn.x(), pn.y(), pn.z());
            Vector3D<Precision> normal;
            bool surfaceEntry = TryGetStrictSectionSurfaceNormal(section, localPointPrecision, normal);
            if (!surfaceEntry) {
              surfaceEntry = section.fCoaxialCones->Normal(localPointPrecision, normal);
            }
            if (surfaceEntry && dir.Dot(normal) < Real_v(0.)) {
              // Starting exactly on an exposed section boundary and heading
              // inward must not make DistanceToOut report the current surface.
              // Probe inside the same section and add back the local push.
              const Vector3D<Real_v> pushedPoint = pn + dir * Real_v(kTolerance);
              Inside_t pushedInside              = EInside::kOutside;
              CoaxialConesImplementation::template Inside<Real_v>(*section.fCoaxialCones, pushedPoint, pushedInside);
              if (pushedInside != EInside::kOutside) {
                Precision pushedDistance = kInfLength;
                unsigned int pushedCone  = 0;
                SectionDistanceToOut<Real_v, RecordHitInfo>(section, pushedPoint, dir, stepMax, pushedDistance,
                                                            pushedCone);
                // A vertex start can face an inward normal while leaving the material wedge.
                if (pushedDistance > kTolerance && pushedDistance < kInfLength) {
                  dist = pushedDistance + kTolerance;
                  if constexpr (RecordHitInfo) finalConeIndex = pushedCone;
                }
              }
            }
          }
          if (dist < 0.) break;
          totalDistance += dist;
          pn += dir * dist;
          pn.z() += section.fShift;
        }
        indexLow += increment;
        indexHigh += increment;
      }
    } while (increment != 0 && indexLow > -1 && indexLow < polycone.GetNSections()); // end of do-while
    distance = totalDistance;
    if constexpr (RecordHitInfo) {
      GenericPolyconeSection const &finalSection = polycone.GetSection(finalSectionIndex);
      if (finalConeIndex < finalSection.fCoaxialCones->fConeStructVector.size())
        SetSupportingExitHit(polycone, finalSectionIndex, finalConeIndex, point + distance * dir, dir, hitInfo);
    }
    return;
  }

  /// @brief Compute an exit distance and optionally return a supporting normal.
  /// @details Only whole-solid supporting faces set `leftBehind`; every finite exit
  /// supplies a requested outward normal. Section handoffs remain internal.
  /// @param polycone Generic polycone storage.
  /// @param point Polycone-local ray origin.
  /// @param dir Polycone-local ray direction.
  /// @param stepMax Distance limit, retaining the existing distance-query semantics.
  /// @param distance Output exit distance or the existing wrong-side result.
  /// @param hitInfo Optional exit-normal destination and `leftBehind` result.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOut(UnplacedStruct_t const &polycone,
                                                                         Vector3D<Real_v> const &point,
                                                                         Vector3D<Real_v> const &dir,
                                                                         Real_v const &stepMax, Real_v &distance,
                                                                         SurfaceHitView<Real_v> *hitInfo = nullptr)
  {
    if (hitInfo)
      DistanceToOutImpl<Real_v, true>(polycone, point, dir, stepMax, distance, hitInfo);
    else
      DistanceToOutImpl<Real_v, false>(polycone, point, dir, stepMax, distance, nullptr);
    if (dir.z() == Real_v(0.) && distance > Real_v(kTolerance) && distance < Real_v(kInfLength) &&
        LeavesStepCorner(polycone, point, dir)) {
      distance = Real_v(0.);
      if (hitInfo) {
        hitInfo->SetLeftBehind(false);
        if (hitInfo->WantsNormal()) hitInfo->SetNormal(dir);
      }
    }
  }

  /// @brief Return whether a ray in a section plane starts at a step corner and moves off the shared material.
  /// @details Only the corner exits at once, as in G4Polycone: material lies on both sides just behind the start, and
  /// on one side only just ahead of it. A start elsewhere on the step face keeps its real exit.
  template <typename Real_v>
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static bool LeavesStepCorner(UnplacedStruct_t const &polycone,
                                                                              Vector3D<Real_v> const &point,
                                                                              Vector3D<Real_v> const &dir)
  {
    const auto covers = [&](int index, bool upperEnd, Real_v const &rho) {
      for (auto const *cone : polycone.GetSection(index).fCoaxialCones->fConeStructVector) {
        const Precision rmin = upperEnd ? cone->fRmin2 : cone->fRmin1, rmax = upperEnd ? cone->fRmax2 : cone->fRmax1;
        if (rho >= Real_v(rmin) && rho < Real_v(rmax)) return true;
      }
      return false;
    };
    const int count = polycone.GetNSections();
    for (int plane = 1; plane < count; ++plane) {
      if (Abs(point.z() - Real_v(polycone.GetZAtPlane(plane))) >= Real_v(kTolerance)) continue;
      const auto shared = [&](Real_v const &rho) { return covers(plane - 1, true, rho) && covers(plane, false, rho); };
      const Real_v radial = point.x() * dir.x() + point.y() * dir.y();
      if (radial == Real_v(0.)) return false;
      const Real_v rho  = point.Perp();
      const Real_v step = radial > Real_v(0.) ? Real_v(2. * kTolerance) : Real_v(-2. * kTolerance);
      return shared(Abs(rho - step)) && !shared(Abs(rho + step));
    }
    return false;
  }

  /// @brief Compute safety from an outside point to the generic polycone.
  /// @details The current section gives the initial safety bound, then
  /// neighboring sections are scanned only while their z-plane distance can
  /// still improve that bound. Near-zero current-section safeties are passed to
  /// a cold convention-repair helper so exact surface and wrong-side starts are
  /// treated consistently without bloating the common outside path.
  /// @param polycone Generic polycone storage.
  /// @param point Polycone-local query point.
  /// @param safety Output safety, `0` on surface, or `-1` for wrong-side inside starts.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToIn(UnplacedStruct_t const &polycone,
                                                                      Vector3D<Real_v> const &point, Real_v &safety)
  {

    Vector3D<Real_v> p = point;
    int index          = polycone.GetSectionIndex(p.z());

    bool needZ = false;
    if (index < 0) {
      needZ = true;
      if (index == -1) index = 0;
      if (index == -2) index = polycone.GetNSections() - 1;
    }
    Precision minSafety               = 0; //= SafetyFromOutsideSection(index, p);
    GenericPolyconeSection const &sec = polycone.GetSection(index);
    // safety to current segment
    if (needZ) {
      CoaxialConesImplementation::template SafetyToIn<Real_v>(*sec.fCoaxialCones,
                                                              p - Vector3D<Precision>(0, 0, sec.fShift), safety);
    } else

      CoaxialConesImplementation::template SafetyToIn<Real_v>(*sec.fCoaxialCones,
                                                              p - Vector3D<Precision>(0, 0, sec.fShift), safety);

    if (!needZ && safety < Real_v(kTolerance) &&
        RepairSafetyToInNearSurface<Real_v>(polycone, index, sec, point, safety)) {
      return;
    }

    if (safety < kTolerance) return;
    minSafety       = safety;
    Precision zbase = polycone.fZs[index + 1];
    // going right
    for (int i = index + 1; i < polycone.GetNSections(); ++i) {
      Precision dz = polycone.fZs[i] - zbase;
      if (dz >= minSafety) break;

      GenericPolyconeSection const &sect = polycone.GetSection(i);
      CoaxialConesImplementation::template SafetyToIn<Real_v>(*sect.fCoaxialCones,
                                                              p - Vector3D<Precision>(0, 0, sect.fShift), safety);
      if (safety < minSafety) minSafety = safety;
    }

    // going left if this is possible
    if (index > 0) {
      zbase = polycone.fZs[index - 1];
      for (int i = index - 1; i >= 0; --i) {
        Precision dz = zbase - polycone.fZs[i];
        if (dz >= minSafety) break;
        GenericPolyconeSection const &sect = polycone.GetSection(i);

        CoaxialConesImplementation::template SafetyToIn<Real_v>(*sect.fCoaxialCones,
                                                                p - Vector3D<Precision>(0, 0, sect.fShift), safety);

        if (safety < minSafety) minSafety = safety;
      }
    }
    safety = minSafety;

    return;
  }

  /// @brief Compute safety from an inside point to the generic polycone boundary.
  /// @details The method first enforces the current `SafetyToOut` convention by
  /// classifying the point. It then computes the current-section exit safety and
  /// checks neighboring sections only while their z distance can reduce the
  /// current minimum.
  /// @param polycone Generic polycone storage.
  /// @param point Polycone-local query point.
  /// @param safety Output safety, `0` on surface, or `-1` for wrong-side outside starts.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToOut(UnplacedStruct_t const &polycone,
                                                                       Vector3D<Real_v> const &point, Real_v &safety)
  {
    bool compIn(false), compOut(false);
    GenericKernelForContainsAndInside<Real_v, true>(polycone, point, compIn, compOut);
    if (compOut) {
      safety = -1;
      return;
    }

    if (!compIn && !compOut) {
      safety = 0.;
      return;
    }

    int index = polycone.GetSectionIndex(point.z());
    if (index < 0) {
      safety = -1;
      return;
    }

    GenericPolyconeSection const &sec = polycone.GetSection(index);

    Vector3D<Real_v> p = point - Vector3D<Precision>(0, 0, sec.fShift);
    CoaxialConesImplementation::template SafetyToOut<Real_v>(*sec.fCoaxialCones, p, safety);

    Precision minSafety = safety;
    if (minSafety >= Precision(0.) && minSafety < kTolerance) {
      const Vector3D<Precision> globalPoint(point.x(), point.y(), point.z());
      const Vector3D<Precision> localPoint(p.x(), p.y(), p.z());
      if (IsNonExposedSectionZBoundary(polycone, index, sec, globalPoint, localPoint)) {
        // Ignore a section-local z endcap safety when that plane is internal
        // to the full generic polycone.
        Precision lateralSafety = kInfLength;
        if (ComputeSectionSafetyToOutIgnoringZ(sec, localPoint, lateralSafety)) {
          safety = minSafety = lateralSafety;
        }
      }
    }
    if (minSafety == kInfLength) {
      safety = 0.;
      return;
    }
    if (minSafety < kTolerance) {
      safety = 0.;
      return;
    }

    Precision zbase = polycone.fZs[index + 1];
    for (int i = index + 1; i < polycone.GetNSections(); ++i) {
      Precision dz = polycone.fZs[i] - zbase;
      if (dz >= minSafety) break;
      GenericPolyconeSection const &sect = polycone.GetSection(i);
      p                                  = point - Vector3D<Precision>(0, 0, sect.fShift);

      CoaxialConesImplementation::template SafetyToIn<Real_v>(*sect.fCoaxialCones, p, safety);

      if (safety >= Real_v(0.) && safety < Real_v(kTolerance)) {
        const Vector3D<Precision> globalPoint(point.x(), point.y(), point.z());
        const Vector3D<Precision> localPoint(p.x(), p.y(), p.z());
        if (IsNonExposedSectionZBoundary(polycone, i, sect, globalPoint, localPoint)) {
          Precision lateralSafety = kInfLength;
          if (ComputeSectionSafetyToOutIgnoringZ(sect, localPoint, lateralSafety)) safety = lateralSafety;
        }
      }
      if (safety >= Real_v(0.) && safety < minSafety) minSafety = safety;
    }

    if (index > 0) {
      zbase = polycone.fZs[index - 1];
      for (int i = index - 1; i >= 0; --i) {
        Precision dz = zbase - polycone.fZs[i];
        if (dz >= minSafety) break;
        GenericPolyconeSection const &sect = polycone.GetSection(i);
        p                                  = point - Vector3D<Precision>(0, 0, sect.fShift);

        CoaxialConesImplementation::template SafetyToIn<Real_v>(*sect.fCoaxialCones, p, safety);

        if (safety >= Real_v(0.) && safety < Real_v(kTolerance)) {
          const Vector3D<Precision> globalPoint(point.x(), point.y(), point.z());
          const Vector3D<Precision> localPoint(p.x(), p.y(), p.z());
          if (IsNonExposedSectionZBoundary(polycone, i, sect, globalPoint, localPoint)) {
            Precision lateralSafety = kInfLength;
            if (ComputeSectionSafetyToOutIgnoringZ(sect, localPoint, lateralSafety)) safety = lateralSafety;
          }
        }
        if (safety >= Real_v(0.) && safety < minSafety) minSafety = safety;
      }
    }

    safety = minSafety;
    return;
  }
};
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_KERNEL_GENERICPOLYCONEIMPLEMENTATION_H_
