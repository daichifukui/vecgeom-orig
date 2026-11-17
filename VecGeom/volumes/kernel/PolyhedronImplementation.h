/// \file PolyhedronImplementation.h
/// \brief Polyhedron kernel helpers and public implementation entry points.
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#ifndef VECGEOM_VOLUMES_KERNEL_POLYHEDRONIMPLEMENTATION_H_
#define VECGEOM_VOLUMES_KERNEL_POLYHEDRONIMPLEMENTATION_H_

#include <cstdio>
#include "VecGeom/volumes/VolumesFwd.h"

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/kernel/GenericKernels.h"
#include "VecGeom/volumes/kernel/TubeImplementation.h"
#include "VecGeom/volumes/Quadrilaterals.h"
#include "VecGeom/volumes/PolyhedronStruct.h"
#include "VecGeom/volumes/SurfaceHitView.h"

namespace vecgeom {

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
struct PolyhedronImplementation {

  template <MemSpace M>

  using PlacedShape_t    = PlacedPolyhedronT<M>;
  using UnplacedStruct_t = PolyhedronStruct<Precision>;
  template <MemSpace M>
  using UnplacedVolume_t = UnplacedPolyhedronT<M>;

  /// @brief Boundary family selected by a `DistanceToOut` query.
  enum class ExitSurface { kNone, kInner, kPhi, kOuter, kZMin, kZMax };

  /// @brief Selected boundary family and quadrilateral index.
  struct ExitHit {
    ExitSurface surface{ExitSurface::kNone};
    int face{-1};
  };

  /// @brief Locate the z-segment owning a point.
  /// @param unplaced Polyhedron storage.
  /// @param pointZ Z-coordinate of the query point.
  /// @return Index of the owning z-segment. Returns `-1` below the first
  ///         z-plane and `N` above the last z-plane, where `N` is the segment
  ///         count.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static int FindZSegment(UnplacedStruct_t const &unplaced,
                                                                       Real_v const &pointZ);

  /// @brief Locate the phi-segment owning a point.
  /// @param unplaced Polyhedron storage.
  /// @param point Query point.
  /// @return Index of the owning phi-segment, or `-1` if no segment matches.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static int FindPhiSegment(UnplacedStruct_t const &unplaced,
                                                                         Vector3D<Real_v> const &point);

  /// @brief Compute the first valid entry distance against one z-segment shell.
  /// @param unplaced Polyhedron storage.
  /// @param segmentIndex Z-segment index to test.
  /// @param point Ray origin.
  /// @param direction Ray direction.
  /// @return Distance to the closest accepted quadrilateral hit.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Real_v DistanceToInZSegment(UnplacedStruct_t const &unplaced,
                                                                                  int segmentIndex,
                                                                                  Vector3D<Real_v> const &point,
                                                                                  Vector3D<Real_v> const &direction);

  /// @brief Material intervals of a ray in one z-segment, with every boundary moved inward by shift: the outer prism,
  ///        the z slab and the phi wedge (convex up to a half turn, else a union of two half-spaces), minus the hole.
  /// @return Number of intervals [lo[i], hi[i]] written, at most 4.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static int MaterialIntervals(
      UnplacedStruct_t const &unplaced, int zIndex, Vector3D<Precision> const &point,
      Vector3D<Precision> const &direction, Precision shift, Precision *lo, Precision *hi)
  {
    ZSegment const &segment = unplaced.fZSegments[zIndex];
    const Precision inf     = InfinityLength<Precision>();
    // Keep t where depth + t * along <= 0.
    auto clip = [](Precision depth, Precision along, Precision &a, Precision &b) {
      if (along > 0.)
        b = Min(b, -depth / along);
      else if (along < 0.)
        a = Max(a, -depth / along);
      else if (depth > 0.)
        b = -InfinityLength<Precision>();
    };
    auto planes = [&](Quadrilaterals const &shell, Precision offset, Precision &a, Precision &b) {
      for (int i = 0; i < shell.size(); ++i)
        clip(point.Dot(shell.GetNormal(i)) + shell.GetDistance(i) + offset, direction.Dot(shell.GetNormal(i)), a, b);
    };
    Precision a = -inf, b = inf;
    planes(segment.outer, shift, a, b);
    clip(point.z() - unplaced.fZPlanes[zIndex + 1] + shift, direction.z(), a, b);
    clip(unplaced.fZPlanes[zIndex] - point.z() + shift, -direction.z(), a, b);
    // Wedge pieces: one convex piece, or one piece per half-space.
    Precision wa[2] = {a, a}, wb[2] = {b, b};
    int pieces = 1;
    if (unplaced.fHasPhiCutout && segment.phi.size() == 2) {
      if (unplaced.fPhiDelta <= kPi) {
        planes(segment.phi, shift, wa[0], wb[0]);
      } else {
        pieces = 2;
        for (int i = 0; i < 2; ++i)
          clip(point.Dot(segment.phi.GetNormal(i)) + segment.phi.GetDistance(i) + shift,
               direction.Dot(segment.phi.GetNormal(i)), wa[i], wb[i]);
      }
    }
    Precision ha = inf, hb = -inf;
    if (segment.hasInnerRadius()) {
      ha = -inf, hb = inf;
      planes(segment.inner, -shift, ha, hb);
    }
    int count = 0;
    for (int w = 0; w < pieces; ++w) {
      if (!(wa[w] < wb[w])) continue;
      if (!(ha < hb) || hb <= wa[w] || ha >= wb[w]) {
        lo[count] = wa[w], hi[count++] = wb[w];
        continue;
      }
      if (wa[w] < ha) lo[count] = wa[w], hi[count++] = ha;
      if (hb < wb[w]) lo[count] = hb, hi[count++] = wb[w];
    }
    return count;
  }

  /// @brief Band start in a blade, where the bands of the inner and the outer shell of one wall overlap.
  /// @details Each shell is the intersection of its planes, so planes decide, not finite faces. The ray enters if it
  ///          reaches material deeper than the band before it is beyond the band outside, both found by clipping the
  ///          ray to every z-segment.
  /// @param distance Output: for an entering ray where it leaves the material it entered, otherwise its next entry.
  /// @return -1 not in a blade; 1 the ray enters material; 0 it does not: exit zero, no entry.
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static int BladeSide(UnplacedStruct_t const &unplaced, int zIndex,
                                                                      Vector3D<Precision> const &point,
                                                                      Vector3D<Precision> const &direction,
                                                                      Precision &distance)
  {
    ZSegment const &segment = unplaced.fZSegments[zIndex];
    // In a shell's band: within the band of one of its planes, beyond none of them by the band (inner normals point
    // into material, outer ones out of it).
    auto inBand = [&point](Quadrilaterals const &shell) {
      bool near = false;
      for (int i = 0; i < shell.size(); ++i) {
        const Precision depth = point.Dot(shell.GetNormal(i)) + shell.GetDistance(i);
        if (depth >= kTolerance) return false;
        near |= depth > -kTolerance;
      }
      return near;
    };
    if (!inBand(segment.inner) || !inBand(segment.outer)) return -1;
    // The wall may continue in other segments: clip the ray to all of them. Same-z rings have no volume.
    const int segments = unplaced.fZSegments.size();
    Precision lo[4], hi[4];
    // First time in material deeper than the band.
    Precision deep = InfinityLength<Precision>();
    for (int k = 0; k < segments; ++k)
      if (!unplaced.fSameZ[k])
        for (int i = 0, n = MaterialIntervals(unplaced, k, point, direction, kTolerance, lo, hi); i < n; ++i)
          if (hi[i] > 0. && lo[i] < hi[i]) deep = Min(deep, Max(lo[i], Precision(0.)));
    // First time beyond the band outside: leave the union of the expanded intervals covering the start. A start not
    // covered is beyond the band (past a cap): not in a blade.
    Precision away = -InfinityLength<Precision>();
    for (bool grown = true; grown && away <= deep;) {
      grown = false;
      for (int k = 0; k < segments; ++k)
        if (!unplaced.fSameZ[k])
          for (int i = 0, n = MaterialIntervals(unplaced, k, point, direction, -kTolerance, lo, hi); i < n; ++i)
            if (lo[i] <= Max(away, Precision(0.)) && hi[i] > Max(away, Precision(0.))) away = hi[i], grown = true;
    }
    if (away < 0.) return -1;
    // Entering, also with no gap between the band and the deep material: the exit is where the ray leaves the material
    // it got deep into. Not entering: the next entry is the first material interval after the ray left the band.
    const bool enters = deep < InfinityLength<Precision>() && deep <= away;
    distance          = enters ? deep : InfinityLength<Precision>();
    for (bool grown = enters; true;) {
      grown = false;
      for (int k = 0; k < segments; ++k)
        if (!unplaced.fSameZ[k])
          for (int i = 0, n = MaterialIntervals(unplaced, k, point, direction, 0., lo, hi); i < n; ++i) {
            if (enters && lo[i] <= distance && hi[i] > distance) distance = hi[i], grown = true;
            if (!enters && lo[i] >= away && lo[i] < hi[i]) distance = Min(distance, lo[i]);
          }
      if (!grown) break;
    }
    return int(enters);
  }

  /// @brief Whether z-segment zIndex has a wall thin enough for both bands to hold a point: a plane tilted by a holds
  ///        its band within kTolerance / cos(a) radially, and the thickness is linear in z, so its ends decide.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool ThinWall(UnplacedStruct_t const &unplaced, int zIndex)
  {
    const Precision dz    = unplaced.fZPlanes[zIndex + 1] - unplaced.fZPlanes[zIndex];
    const Precision slope = Max(Abs(unplaced.fRMin[zIndex + 1] - unplaced.fRMin[zIndex]),
                                Abs(unplaced.fRMax[zIndex + 1] - unplaced.fRMax[zIndex]));
    const Precision thin =
        Min(unplaced.fRMax[zIndex] - unplaced.fRMin[zIndex], unplaced.fRMax[zIndex + 1] - unplaced.fRMin[zIndex + 1]);
    return thin * thin * dz * dz <= 4. * kTolerance * kTolerance * (dz * dz + slope * slope);
  }

  /// @brief Blade decision for a start in z-segment zIndex (see BladeSide), out of the hot paths.
  /// @param distance Output, see BladeSide. @param segment Output: the blade's z-segment.
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static int Blade(UnplacedStruct_t const &unplaced, int zIndex,
                                                                  Vector3D<Precision> const &point,
                                                                  Vector3D<Precision> const &direction,
                                                                  Precision &distance, int &segment)
  {
    const int zMax = unplaced.fZSegments.size();
    zIndex         = zIndex < 0 ? 0 : (zIndex >= zMax ? zMax - 1 : zIndex);
    segment        = BladeSegment(unplaced, zIndex, point, direction);
    return segment < 0 ? -1 : BladeSide(unplaced, segment, point, direction, distance);
  }

  /// @brief Exit face at a point of the boundary: the incident plane the ray leaves through most steeply, among the
  ///        faces of segment zIndex and its neighbours (an internal z step is a same-z ring's face), or a terminal cap.
  /// @param segment Output: the z-segment owning the selected face.
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static ExitHit BladeExitFace(UnplacedStruct_t const &unplaced,
                                                                              int zIndex,
                                                                              Vector3D<Precision> const &point,
                                                                              Vector3D<Precision> const &direction,
                                                                              int &segment)
  {
    const int zMax = unplaced.fZSegments.size();
    ExitHit hit{ExitSurface::kNone, -1};
    Precision best = -InfinityLength<Precision>();
    segment        = -1;
    // Only the first and last z planes are caps of the solid.
    if (direction.z() < 0. && Abs(point.z() - unplaced.fZPlanes[0]) < kTolerance)
      best = -direction.z(), hit = {ExitSurface::kZMin, -1};
    if (direction.z() > 0. && Abs(point.z() - unplaced.fZPlanes[zMax]) < kTolerance)
      best = direction.z(), hit = {ExitSurface::kZMax, -1};
    // sign: +1 where the normal leaves the material (outer, phi), -1 for inner faces.
    auto scan = [&](Quadrilaterals const &shell, Precision sign, ExitSurface surface, int k, bool bounded) {
      for (int i = 0; i < shell.size(); ++i) {
        const Precision along = sign * direction.Dot(shell.GetNormal(i));
        if (Abs(point.Dot(shell.GetNormal(i)) + shell.GetDistance(i)) < kTolerance &&
            (!bounded || shell.RayHitsQuadrilateral(i, point)) && along > best)
          best = along, hit = {surface, i}, segment = k;
      }
    };
    // Finite faces first: neighbours contribute their radial faces (a step is a same-z ring's face), only the owning
    // segment its phi faces. A band start beyond every finite face falls back to the owning segment's planes.
    for (int bounded = 1; bounded >= 0 && hit.surface == ExitSurface::kNone; --bounded)
      for (int k = Max(zIndex - 1, 0); k <= Min(zIndex + 1, zMax - 1); ++k) {
        if (!bounded && k != zIndex) continue;
        ZSegment const &s = unplaced.fZSegments[k];
        scan(s.outer, 1., ExitSurface::kOuter, k, bounded);
        if (s.hasInnerRadius()) scan(s.inner, -1., ExitSurface::kInner, k, bounded);
        if (unplaced.fHasPhiCutout && k == zIndex) scan(s.phi, 1., ExitSurface::kPhi, k, bounded);
      }
    return hit;
  }

  /// @brief Blade segment for a start: the one the ray moves into at a z plane.
  VECCORE_ATT_HOST_DEVICE static int BladeSegment(UnplacedStruct_t const &unplaced, int zIndex,
                                                  Vector3D<Precision> const &point,
                                                  Vector3D<Precision> const &direction)
  {
    const int zMax = unplaced.fZSegments.size();
    if (direction.z() >= 0. && zIndex + 1 < zMax && Abs(point.z() - unplaced.fZPlanes[zIndex + 1]) < kTolerance)
      ++zIndex;
    else if (direction.z() < 0. && zIndex > 0 && Abs(point.z() - unplaced.fZPlanes[zIndex]) < kTolerance)
      --zIndex;
    return unplaced.fSameZ[zIndex] || !unplaced.fZSegments[zIndex].hasInnerRadius() || !ThinWall(unplaced, zIndex)
               ? -1
               : zIndex;
  }

  /// @brief Compute the first valid exit distance against one z-segment shell.
  /// @param unplaced Polyhedron storage.
  /// @param segmentIndex Z-segment index to test.
  /// @param zMin Lower z bound of the owning segment.
  /// @param zMax Upper z bound of the owning segment.
  /// @param point Ray origin.
  /// @param direction Ray direction.
  /// @param hit Optional scalar output identifying the accepted face.
  /// @return Distance to the closest accepted quadrilateral hit.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static Real_v DistanceToOutZSegment(
      UnplacedStruct_t const &unplaced, int segmentIndex, Precision zMin, Precision zMax, Vector3D<Real_v> const &point,
      Vector3D<Real_v> const &direction, ExitHit *hit = nullptr);

  /// @brief Compute the exact squared safety to one z-segment shell.
  /// @param unplaced Polyhedron storage.
  /// @param segmentIndex Z-segment index to test.
  /// @param phiIndex Input/output phi-segment index, updated for the winning
  ///        feature.
  /// @param point Query point.
  /// @param pt_inside Whether the public caller classified the point as inside.
  /// @param iSurf Output identifier of the closest feature family.
  /// @return Exact squared distance to the closest quadrilateral feature of the
  ///         selected z-segment.
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static Precision SafetyToZSegmentSquared(UnplacedStruct_t const &unplaced, int segmentIndex, int &phiIndex,
                                           Vector3D<Precision> const &point, bool pt_inside, int &iSurf);

  /// @brief Minimize a distance-to-boundary candidate with the endcap distance.
  /// @param unplaced Polyhedron storage.
  /// @param goingRight Whether the ray advances towards increasing z.
  /// @param point Ray origin.
  /// @param direction Ray direction.
  /// @param distance Input/output minimum distance.
  /// @return `true` when the endcap replaced the input candidate.
  template <bool pointInsideT>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool DistanceToEndcaps(UnplacedStruct_t const &unplaced,
                                                                             bool goingRight,
                                                                             Vector3D<Precision> const &point,
                                                                             Vector3D<Precision> const &direction,
                                                                             Precision &distance);

  /// @brief Populate a supporting normal for a selected exit face.
  /// @param unplaced Polyhedron storage.
  /// @param segmentIndex Owning z-segment, or `-1` for a global endcap.
  /// @param hit Selected boundary family and quadrilateral index.
  /// @param hitInfo Exit-normal destination and `leftBehind` result.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SetExitHit(UnplacedStruct_t const &unplaced,
                                                                      int segmentIndex, ExitHit const &hit,
                                                                      SurfaceHitView<Real_v> *hitInfo);

  /// @brief Minimize a squared safety candidate with the closest endcap.
  /// @param unplaced Polyhedron storage.
  /// @param point Query point.
  /// @param distance Input/output squared safety estimate.
  /// @param iz Output normal direction for the winning endcap.
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static void SafetyToEndcapsSquared(UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point,
                                     Precision &distance, int &iz);

  /// @brief Squared distance to finite faces for a known angular classification.
  /// @param unplaced Polyhedron storage.
  /// @param point Query point in local coordinates.
  /// @param phiIndex Bracketing facet, or -1 for a point in the cutout.
  /// @param pointInside Whether the query is inside; includes both phi faces.
  /// @return Squared boundary distance, including finite cap and same-z edges.
  /// @details Used when the projected outline cannot provide the required
  ///          safety quality. The caller handles wrong-side sentinels.
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static Precision SafetyToFiniteFacesSquared(UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point,
                                              int phiIndex, bool pointInside);

  /// @brief Conservative squared safety from the full-phi RZ outline.
  /// The maximum facet projection is a non-expansive map into (r,z), so
  /// distance to the mapped boundary cannot exceed the 3D safety. Axis edges
  /// close the outline for parity but are not physical boundary surfaces.
  /// At the query's phi, lifting an outline boundary point back to the solid
  /// stretches only r, by at most sec(halfSideAngle). The public safeties limit that
  /// factor to sqrt(2), using finite faces for larger facet spans.
  /// @param unplaced Polyhedron storage with cached outline geometry.
  /// @param point Query point in local coordinates.
  /// @param normSign +1 for SafetyToIn, -1 for SafetyToOut.
  /// @param wrongSide Output: parity places the point on the wrong side,
  ///        excluding points within the surface tolerance.
  /// @return Nonnegative squared safety; the caller applies the -1 sentinel.
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static Precision SafetyToRZOutlineSquared(UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point,
                                            Precision normSign, bool &wrongSide);

  /// @brief Check whether a point lies inside the infinite phi cutout wedge.
  /// @param segment Segment providing the phi planes.
  /// @param largePhiCutout Whether the excluded wedge is larger than pi.
  /// @param point Query point.
  /// @return `true` when the point is inside the infinite wedge.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool InPhiCutoutWedge(ZSegment const &segment,
                                                                            bool largePhiCutout,
                                                                            Vector3D<Precision> const &point);

  /// @brief Inside kernel for repeated-z border segments.
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static Inside_t InsideSegBorder(UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point, int zIndex);

  /// @brief Whether `z` is within tolerance of a z limit of segment `zIndex`.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static bool NearSectionPlane(UnplacedStruct_t const &unplaced,
                                                                            int zIndex, Precision z)
  {
    return Min(z - unplaced.fZPlanes[zIndex], unplaced.fZPlanes[zIndex + 1] - z) < kTolerance;
  }

  /// @brief Inside for a point at an interior z limit of a segment, which the neighboring segment's faces also bound.
  /// @details Out of line, with the point by value: `Inside` stays free of a stack frame.
  /// @param here Classification against segment `zIndex`.
  __attribute__((noinline)) VECCORE_ATT_HOST_DEVICE static Inside_t InsideAtSectionPlane(
      UnplacedStruct_t const &unplaced, int zIndex, Inside_t here, Precision x, Precision y, Precision z);

  /// @brief Segment beside connector `zIndex` on the point's side, if the walk would leave that side behind.
  /// @return `zIndex` when the walk reaches the point's side by itself.
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static int SegmentBesideConnector(UnplacedStruct_t const &unplaced,
                                                                                 int zIndex, Precision z,
                                                                                 bool goingRight)
  {
    // On the plane itself both sides are the point's: start on the one the walk would leave behind.
    const bool above = goingRight ? z > unplaced.fZPlanes[zIndex] : z >= unplaced.fZPlanes[zIndex];
    const int side   = above ? zIndex + 1 : zIndex - 1;
    return above == goingRight || side < 0 || side >= int(unplaced.fZSegments.size()) ? zIndex : side;
  }

  /// @brief Surface normal kernel.
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static bool NormalKernel(UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point,
                           Vector3D<Precision> &normal);

  /// @brief Public contains entry point for unplaced helpers.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void UnplacedContains(UnplacedStruct_t const &unplaced,
                                                                            Vector3D<Real_v> const &point,
                                                                            bool &inside);

  /// @brief Public contains entry point.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Contains(UnplacedStruct_t const &unplaced,
                                                                    Vector3D<Real_v> const &point, bool &inside);

  /// @brief Public inside entry point.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void Inside(UnplacedStruct_t const &unplaced,
                                                                  Vector3D<Real_v> const &point, Inside_t &inside);

  /// @brief `Inside` against one z segment.
  /// @param[out] section The segment if the point was classified against its shells, otherwise unset.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void InsideSegment(UnplacedStruct_t const &unplaced,
                                                                         Vector3D<Real_v> const &point,
                                                                         Inside_t &inside, int &section);

  /// @brief Public `DistanceToIn` entry point.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToIn(UnplacedStruct_t const &unplaced,
                                                                        Vector3D<Real_v> const &point,
                                                                        Vector3D<Real_v> const &direction,
                                                                        Real_v const &stepMax, Real_v &distance);

  /// @brief Public `DistanceToOut` entry point.
  /// @details Always reports the exit-surface normal; `leftBehind` is set only
  /// for whole-solid supporting faces.
  /// @param unplaced Polyhedron storage and cached supporting-plane classification.
  /// @param point Polyhedron-local ray origin.
  /// @param direction Polyhedron-local ray direction.
  /// @param stepMax Distance limit, retaining the existing distance-query semantics.
  /// @param distance Output exit distance or the existing wrong-side result.
  /// @param hitInfo Optional exit-normal destination and `leftBehind` result.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOut(UnplacedStruct_t const &unplaced,
                                                                         Vector3D<Real_v> const &point,
                                                                         Vector3D<Real_v> const &direction,
                                                                         Real_v const &stepMax, Real_v &distance,
                                                                         SurfaceHitView<Real_v> *hitInfo = nullptr);

  /// @brief Whether a start past a cap owns a zero exit: the ray passes over the hole of that cap's ring before coming
  ///        back through the cap plane, and no face enters it at zero.
  /// @details Over the hole the ray is outside, so it had no material to leave. The zero entry is the one
  ///          `DistanceToIn` decides: the cap crossing and the same segment entry queries.
  VECCORE_FORCE_NOINLINE VECCORE_ATT_HOST_DEVICE static bool CapOwnsBandStart(UnplacedStruct_t const &unplaced,
                                                                              Vector3D<Precision> const &point,
                                                                              Vector3D<Precision> const &direction,
                                                                              Precision back)
  {
    if (back < kTolerance) return false;
    const int last       = unplaced.fZPlanes.size() - 1;
    const bool top       = point.z() - unplaced.fZPlanes[last] > unplaced.fZPlanes[0] - point.z();
    const Precision hole = (top ? unplaced.fRMin[last] : unplaced.fRMin[0]) - kTolerance;
    if (!(hole > 0.)) return false;
    // The hole is where every side's mid-phi projection is below its radius.
    Precision enter = 0., leave = back;
    for (int i = 0; i < unplaced.fSideCount; ++i) {
      const PhiMidTrig trig = unplaced.fPhiMid[i];
      const Precision a     = point.x() * trig.cosMid + point.y() * trig.sinMid - hole;
      const Precision b     = direction.x() * trig.cosMid + direction.y() * trig.sinMid;
      if (b == 0.) {
        if (a >= 0.) return false;
      } else if (b > 0.) {
        leave = Min(leave, -a / b);
      } else {
        enter = Max(enter, -a / b);
      }
    }
    if (!(enter < leave)) return false;
    for (int k = 0; k < last; ++k)
      if (DistanceToInZSegment<Precision>(unplaced, k, point, direction) < kTolerance) return false;
    return true;
  }

  /// @brief Compile-time-selected `DistanceToOut` implementation.
  template <typename Real_v, bool RecordHitInfo>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void DistanceToOutImpl(UnplacedStruct_t const &unplaced,
                                                                             Vector3D<Real_v> const &point,
                                                                             Vector3D<Real_v> const &direction,
                                                                             Real_v const &stepMax, Real_v &distance,
                                                                             SurfaceHitView<Real_v> *hitInfo);

  /// @brief Public `SafetyToIn` entry point.
  /// @details Outside the tolerance band, entry safety is at least the true
  ///          boundary distance divided by sqrt(2). Cutout queries and facets
  ///          spanning more than pi/2 use finite-face distances.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToIn(UnplacedStruct_t const &unplaced,
                                                                      Vector3D<Real_v> const &point, Real_v &safety);

  /// @brief Public `SafetyToOut` entry point.
  /// @details Uses the same sqrt(2) quality bound as SafetyToIn. Wider facets
  ///          use finite-face distances after wrong-side rejection.
  template <typename Real_v>
  VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE static void SafetyToOut(UnplacedStruct_t const &unplaced,
                                                                       Vector3D<Real_v> const &point, Real_v &safety);

}; // End struct PolyhedronImplementation

#ifndef VECCORE_CUDA
/// Device type of a host Polyhedron kernel: without CUDA volume specialization, the generic one
template <Polyhedron::EInnerRadii R, Polyhedron::EPhiCutout P>
struct kCudaType<PolyhedronImplementation<R, P>> {
#ifdef VECGEOM_CUDA_VOLUME_SPECIALIZATION
  using type_t = PolyhedronImplementation<R, P>;
#else
  using type_t = PolyhedronImplementation<Polyhedron::EInnerRadii::kGeneric, Polyhedron::EPhiCutout::kGeneric>;
#endif
};
#endif

namespace {

/// @brief Decide whether inner radii participate in the current query.
/// @param hasInnerRadius Runtime segment flag.
/// @return `true` when inner radii must be tested.
template <Polyhedron::EInnerRadii innerRadiiT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool TreatInner(bool hasInnerRadius)
{
  return hasInnerRadius;
}

/// @brief Specialized `TreatInner` for solids without inner radii.
template <>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool TreatInner<Polyhedron::EInnerRadii::kFalse>(bool /*hasInnerRadius*/)
{
  return false;
}

/// @brief Decide whether phi-cutout handling participates in the current query.
/// @param hasPhiCutout Runtime solid flag.
/// @return `true` when phi-cutout checks must be evaluated.
template <Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool TreatPhi(bool /*hasPhiCutout*/)
{
  return true;
}

/// @brief Specialized `TreatPhi` for full-phi polyhedra.
template <>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool TreatPhi<Polyhedron::EPhiCutout::kFalse>(bool /*hasPhiCutout*/)
{
  return false;
}

/// @brief Specialized `TreatPhi` for runtime-selected phi cutouts.
template <>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool TreatPhi<Polyhedron::EPhiCutout::kGeneric>(bool hasPhiCutout)
{
  return hasPhiCutout;
}

/// @brief Decide whether the excluded phi wedge is larger than pi.
/// @param largePhiCutout Runtime solid flag.
/// @return `true` when the cutout exceeds pi.
template <Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool LargePhiCutout(bool largePhiCutout)
{
  return largePhiCutout;
}

/// @brief Specialized large-cutout selector for templates known to be small.
template <>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool LargePhiCutout<Polyhedron::EPhiCutout::kTrue>(bool /*largePhiCutout*/)
{
  return false;
}

/// @brief Specialized large-cutout selector for templates known to exceed pi.
template <>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool LargePhiCutout<Polyhedron::EPhiCutout::kLarge>(
    bool /*largePhiCutout*/)
{
  return true;
}

} // End anonymous namespace

namespace {

/// @brief Scalar helper locating a z-segment from the raw z-plane array.
/// @param pointZ Query z coordinate.
/// @param begin Pointer to the first z plane.
/// @param size Number of z planes.
/// @return Segment index convention used by `FindZSegment`.
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE int FindZSegmentKernel(Real_v const &pointZ, Precision const *begin,
                                                                    size_t size);
template <>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE int FindZSegmentKernel<Precision>(Precision const &pointZ,
                                                                               Precision const *begin, size_t size)
{
  int index            = size - 1;
  Precision const *end = begin + index;
  // Modified algorithm to select the first section the position is close to
  // within boundary tolerance. This is important for degenerated Z polyhedra
  while (begin <= end && pointZ < *end + kTolerance) {
    --index;
    --end;
  }
  if ((size_t(index + 2) < size) && (pointZ > *(end + 1) - kTolerance)) return (index + 1);
  return index;
}
} // End anonymous namespace

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE int PolyhedronImplementation<innerRadiiT, phiCutoutT>::FindZSegment(
    UnplacedStruct_t const &unplaced, Real_v const &pointZ)
{
  return FindZSegmentKernel<Real_v>(pointZ, &unplaced.fZPlanes[0], unplaced.fZPlanes.size());
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE int PolyhedronImplementation<innerRadiiT, phiCutoutT>::FindPhiSegment(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point)
{

  // Bounds between phi sections are represented as planes through the origin,
  // with the normal pointing along the phi direction.
  // To find the correct section, the point is projected onto each plane. If the
  // point is in front of a plane, but behind the subsequent plane, it must be
  // between them.

  int index                           = -1;
  SOA3D<Precision> const &phiSections = unplaced.fPhiSections;
  Real_v projectionFirst, projectionSecond;
  projectionFirst = point[0] * phiSections.x(0) + point[1] * phiSections.y(0) + point[2] * phiSections.z(0);
  for (int i = 1, iMax = unplaced.fSideCount + 1; i < iMax; ++i) {
    projectionSecond = point[0] * phiSections.x(i) + point[1] * phiSections.y(i) + point[2] * phiSections.z(i);
    if (projectionFirst > -kTolerance && projectionSecond < kTolerance) {
      index = i - 1;
      break;
    }
    projectionFirst = projectionSecond;
  }

  return index;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE Real_v PolyhedronImplementation<innerRadiiT, phiCutoutT>::DistanceToInZSegment(
    UnplacedStruct_t const &unplaced, int segmentIndex, Vector3D<Real_v> const &point,
    Vector3D<Real_v> const &direction)
{

  Real_v distance;
  bool done = false;

  ZSegment const &segment = unplaced.fZSegments[segmentIndex];

  // If the outer shell is hit, this will always be the correct result, except
  // for a zero crossing at a knife edge (rmin = rmax) that leaves an incident
  // inner face into the hole: it does not enter the solid. The start must be on
  // that face, not only in its plane: same-z steps have coplanar inner and outer rings.
  // A step ring has a kink at its edge, as the walls of the hole.
  distance = unplaced.fSameZ[segmentIndex] ? segment.outer.DistanceToIn<Real_v, false, true>(point, direction)
                                           : segment.outer.DistanceToIn<Real_v, false>(point, direction);
  if (TreatInner<innerRadiiT>(segment.hasInnerRadius()) && distance < kTolerance) {
    for (int i = 0; i < segment.inner.size(); ++i) {
      auto const normal  = segment.inner.GetNormal(i);
      const Real_v depth = point.Dot(normal) + segment.inner.GetDistance(i);
      if (Abs(depth) >= kTolerance) continue;
      const Real_v along = direction.Dot(normal);
      if ((along < 0. || (along == 0. && depth < 0.)) && segment.inner.RayHitsQuadrilateral(i, point)) {
        distance = InfinityLength<Real_v>();
        break;
      }
    }
  }
  done = distance < InfinityLength<Real_v>();
  if (done) return distance;

  // If the outer shell is not hit and the phi cutout sides are hit, this will
  // always be the correct result
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout)) {
    if (!done) distance = segment.phi.DistanceToIn<Real_v, false>(point, direction);
    if (unplaced.fHasLargePhiCutout) {
      // NOTE: The statement above is NOT always true: if fHasLargePhiCutout is false there can be a first hit of the
      // inner surface coming from the endcap holes
      done |= distance < InfinityLength<Real_v>();
      if (done) return distance;
    }
  }

  // Finally treat inner shell
  if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
    Real_v distrmin = segment.inner.DistanceToIn<Real_v, true>(point, direction);
    // A zero inner crossing on an edge shared with an outer plane that the ray
    // leaves does not enter the solid (e.g. a knife edge where rmin = rmax).
    if (distrmin < kTolerance) {
      for (int i = 0; i < segment.outer.size(); ++i) {
        auto const normal  = segment.outer.GetNormal(i);
        const Real_v depth = point.Dot(normal) + segment.outer.GetDistance(i);
        if (Abs(depth) >= kTolerance) continue;
        const Real_v along = direction.Dot(normal);
        if ((along > 0. || (along == 0. && depth > 0.)) && segment.outer.RayHitsQuadrilateral(i, point)) {
          distrmin = InfinityLength<Real_v>();
          break;
        }
      }
    }
    if (!done && distance > distrmin) distance = distrmin;
  }

  return distance;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE Real_v PolyhedronImplementation<innerRadiiT, phiCutoutT>::DistanceToOutZSegment(
    UnplacedStruct_t const &unplaced, int segmentIndex, Precision zMin, Precision zMax, Vector3D<Real_v> const &point,
    Vector3D<Real_v> const &direction, ExitHit *hit)
{

  bool done       = false;
  Real_v distance = InfinityLength<Real_v>();

  ZSegment const &segment = unplaced.fZSegments[segmentIndex];

  // Check inner shell first, as it would always be the correct result
  if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
    int face = -1;
    distance = segment.inner.DistanceToIn<Real_v, false, true>(point, direction, &face);
    if (distance < kTolerance) {
      const int count    = segment.inner.size();
      const int previous = face ? face - 1 : count - 1;
      const int next     = face + 1 == count ? 0 : face + 1;
      // Smooth-face starts need no scan. At an axial tip all planes are
      // incident, so the neighboring-plane test retains the full check.
      const bool nearEdge =
          Abs(point.Dot(segment.inner.GetNormal(previous)) + segment.inner.GetDistance(previous)) < kTolerance ||
          Abs(point.Dot(segment.inner.GetNormal(next)) + segment.inner.GetDistance(next)) < kTolerance;
      // Entering one inner facet at a shared edge need not enter the hole.
      // Reject a zero crossing if another incident hole plane is moving out.
      for (int i = 0; nearEdge && i < count; ++i) {
        auto const normal = segment.inner.GetNormal(i);
        if (Abs(point.Dot(normal) + segment.inner.GetDistance(i)) < kTolerance && direction.Dot(normal) > kTolerance) {
          distance = InfinityLength<Real_v>();
          break;
        }
      }
    }
    if (distance < InfinityLength<Real_v>() && direction.z() != 0.) {
      const bool forward     = direction.z() > 0.;
      const Real_v crossingZ = point.z() + distance * direction.z();
      const int increment    = forward ? 1 : -1;
      int nextSegment        = segmentIndex + increment;
      // A repeated-z connector has no hole of its own.
      while (nextSegment >= 0 && nextSegment < int(unplaced.fZSegments.size()) && unplaced.fSameZ[nextSegment])
        nextSegment += increment;
      if (Abs(crossingZ - (forward ? zMax : zMin)) < kTolerance && nextSegment >= 0 &&
          nextSegment < int(unplaced.fZSegments.size())) {
        auto const &inner   = unplaced.fZSegments[nextSegment].inner;
        const auto crossing = point + distance * direction;
        // At a reentrant z-edge, crossing this facet need not enter the
        // hole: an incident inner plane in the next segment can lead into material.
        // Past a same-z step the hole may be narrower: the crossing then runs into the ring.
        if (inner.size() == 0 || (nextSegment != segmentIndex + increment &&
                                  inner.Inside<Precision, Inside_t>(crossing) == EInside::kOutside))
          distance = InfinityLength<Real_v>();
        for (int i = 0; i < inner.size(); ++i) {
          auto const normal = inner.GetNormal(i);
          if (Abs(crossing.Dot(normal) + inner.GetDistance(i)) < kTolerance && direction.Dot(normal) > kTolerance) {
            distance = InfinityLength<Real_v>();
            break;
          }
        }
      }
    }
    if (hit && distance < InfinityLength<Real_v>()) *hit = {ExitSurface::kInner, face};
    // Even if an inner surface is hit, there may be a phi hit before if there is no large phi cut
    if (unplaced.fHasLargePhiCutout) {
      done = distance < InfinityLength<Real_v>();
      if (done) return distance;
    }
  }

  // Check phi cutout if necessary. It is also possible to return here if a
  // result is found
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout)) {
    int face       = -1;
    Real_v distphi = segment.phi.DistanceToIn<Real_v, true, true>(point, direction, hit ? &face : nullptr);
    if (distance > distphi) {
      distance = distphi;
      if (hit) *hit = {ExitSurface::kPhi, face};
    }
  }

  done = distance > -kTolerance && distance < InfinityLength<Real_v>();
  if (done) return distance;

  // Finally check outer shell
  int face       = -1;
  Real_v distout = segment.outer.DistanceToOut<Real_v>(point, direction, zMin, zMax, hit ? &face : nullptr);
  // Continuation needs real motion along z, not a rounded direction.
  if (distout < InfinityLength<Real_v>() && Abs(direction.z()) > kTolerance) {
    const int increment    = direction.z() > 0. ? 1 : -1;
    const Real_v crossingZ = point.z() + distout * direction.z();
    if (Abs(crossingZ - (increment > 0 ? zMax : zMin)) < kTolerance) {
      int nextSegment = segmentIndex + increment;
      // A repeated-z connector has no forward material interval of its own.
      while (nextSegment >= 0 && nextSegment < int(unplaced.fZSegments.size()) &&
             unplaced.fZPlanes[nextSegment] == unplaced.fZPlanes[nextSegment + 1])
        nextSegment += increment;
      if (nextSegment >= 0 && nextSegment < int(unplaced.fZSegments.size())) {
        auto const &outer   = unplaced.fZSegments[nextSegment].outer;
        const auto crossing = point + distout * direction;
        bool entersNext     = outer.size() > 0;
        // Outer continuation requires every incident plane to admit the ray.
        // One inward plane at a vertex must not hide another outward crossing.
        for (int i = 0; entersNext && i < outer.size(); ++i) {
          auto const normal          = outer.GetNormal(i);
          const Real_v planeDistance = crossing.Dot(normal) + outer.GetDistance(i);
          if (planeDistance > kTolerance || (planeDistance > -kTolerance && direction.Dot(normal) >= 0.))
            entersNext = false;
        }
        if (entersNext) distout = InfinityLength<Real_v>();
      }
    }
  }
  if (!done) {
    distance = distout;
    if (hit && distout < InfinityLength<Real_v>()) *hit = {ExitSurface::kOuter, face};
  }

  return distance;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Precision
PolyhedronImplementation<innerRadiiT, phiCutoutT>::SafetyToZSegmentSquared(UnplacedStruct_t const &unplaced,
                                                                           int segmentIndex, int &phiIndex,
                                                                           Vector3D<Precision> const &point,
                                                                           bool pt_inside, int &iSurf)
{

  ZSegment const &segment = unplaced.fZSegments[segmentIndex];
  bool in_cutout          = phiIndex < 0;

  Precision safetySquared = InfinityLength<Precision>();
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout) && segment.phi.size() == 2) {
    //  Check if points is in the cutout wedge first.
    if (pt_inside || in_cutout) {
      // If point is in the cutout or if the call comes from SafetyToOut we need to check both phi planes
      iSurf         = 0;
      safetySquared = segment.phi.ScalarDistanceSquared(0, point);
      Precision saf = segment.phi.ScalarDistanceSquared(1, point);
      if (saf < safetySquared) {
        safetySquared = saf;
        iSurf         = 1;
      }
      // If the point is within the phi cutout wedge, we still need to check the
      // inner part
      if (in_cutout) {
        if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
          if (segment.inner.size() > 0) {
            Precision safetySquaredInner = segment.inner.ScalarDistanceSquared(0, point);
            if (safetySquaredInner < safetySquared) {
              iSurf         = 2;
              phiIndex      = 0;
              safetySquared = safetySquaredInner;
            }
            if (segment.inner.size() > 1) {
              safetySquaredInner = segment.inner.ScalarDistanceSquared(segment.inner.size() - 1, point);
              if (safetySquaredInner < safetySquared) {
                iSurf         = 2;
                phiIndex      = segment.inner.size() - 1;
                safetySquared = safetySquaredInner;
              }
            }
          }
        }
        return safetySquared;
      }
    }
  }

  if (in_cutout && segmentIndex > 0 && segmentIndex < unplaced.fZSegments.size() - 1 &&
      unplaced.fZPlanes[segmentIndex] == unplaced.fZPlanes[segmentIndex + 1]) {
    // We are checking a segment at same Z. We have to check the inner and outer
    // quadrilaterals for first and last phi
    Precision safetySquaredOuter = InfinityLength<Precision>();
    if (segment.outer.size() > 0) {
      safetySquaredOuter = segment.outer.ScalarDistanceSquared(0, point);
      if (safetySquaredOuter < safetySquared) {
        iSurf         = 3;
        phiIndex      = 0;
        safetySquared = safetySquaredOuter;
      }
      if (segment.outer.size() > 1) {
        safetySquaredOuter = segment.outer.ScalarDistanceSquared(segment.outer.size() - 1, point);
        if (safetySquaredOuter < safetySquared) {
          iSurf         = 3;
          phiIndex      = segment.outer.size() - 1;
          safetySquared = safetySquaredOuter;
        }
      }
    }
    Precision safetySquaredInner = InfinityLength<Precision>();
    if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
      if (segment.inner.size() > 0) {
        safetySquaredInner = segment.inner.ScalarDistanceSquared(0, point);
        if (safetySquaredInner < safetySquared) {
          iSurf         = 2;
          phiIndex      = 0;
          safetySquared = safetySquaredInner;
        }
        if (segment.inner.size() > 1) {
          safetySquaredInner = segment.inner.ScalarDistanceSquared(segment.inner.size() - 1, point);
          if (safetySquaredInner < safetySquared) {
            iSurf         = 2;
            phiIndex      = segment.inner.size() - 1;
            safetySquared = safetySquaredInner;
          }
        }
      }
    }
    return safetySquared;
  }

  // Otherwise check the outer shell
  // TODO: we need to check segment.outer.size() > 0
  Precision safetySquaredOuter = InfinityLength<Precision>();
  if (segment.outer.size() > 0) safetySquaredOuter = segment.outer.ScalarDistanceSquared(phiIndex, point);

  // And finally the inner
  Precision safetySquaredInner = InfinityLength<Precision>();
  if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
    if (segment.inner.size() > 0) safetySquaredInner = segment.inner.ScalarDistanceSquared(phiIndex, point);
  }
  if (safetySquaredInner < safetySquared) {
    iSurf         = 2;
    safetySquared = safetySquaredInner;
  }
  if (safetySquaredOuter < safetySquared) {
    iSurf         = 3;
    safetySquared = safetySquaredOuter;
  }
  return safetySquared;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <bool pointInsideT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool PolyhedronImplementation<innerRadiiT, phiCutoutT>::DistanceToEndcaps(
    UnplacedStruct_t const &unplaced, bool /*goingRight*/, Vector3D<Precision> const &point,
    Vector3D<Precision> const &direction, Precision &distance)
{

  ZSegment const *segment;
  Precision zPlane;

  // Determine whether to use first segment/first endcap or last segment/second
  // endcap
  // NOTE: might make this more elegant
  if (pointInsideT) // inside version
  {
    if (direction[2] < 0) {
      segment = &unplaced.fZSegments[0];
      zPlane  = unplaced.fZPlanes[0];
    } else {
      segment = &unplaced.fZSegments[unplaced.fZSegments.size() - 1];
      zPlane  = unplaced.fZPlanes[unplaced.fZSegments.size()];
    }
  } else // outside version
  {
    if (direction[2] < 0) {
      segment = &unplaced.fZSegments[unplaced.fZSegments.size() - 1];
      zPlane  = unplaced.fZPlanes[unplaced.fZSegments.size()];
    } else {
      segment = &unplaced.fZSegments[0];
      zPlane  = unplaced.fZPlanes[0];
    }
  }

  // Decide on the plane distance: a start inside the cap's tolerance band crosses it now, however grazing the ray.
  const Precision ahead = direction[2] < 0 ? point[2] - zPlane : zPlane - point[2];
  if (ahead < -kTolerance) return false;
  Precision distanceTest = Max(ahead, Precision(0.)) / NonZero(Abs(direction[2]));
  // If the distance is not better there's no reason to check for validity
  if (distanceTest >= distance) return false;

  Vector3D<Precision> intersection = point + distanceTest * direction;
  // Intersection point must be inside outer shell and outside inner shell
  if (!segment->outer.Contains<Precision>(intersection)) return false;
  if (TreatInner<innerRadiiT>(segment->hasInnerRadius())) {
    if constexpr (pointInsideT) {
      // Keep the hole's surface band in the cap footprint: a shallow material
      // ray can reach this band before crossing any finite inner face.
      bool inHole = true;
      for (int i = 0; inHole && i < segment->inner.size(); ++i)
        inHole = intersection.Dot(segment->inner.GetNormal(i)) + segment->inner.GetDistance(i) < -kTolerance;
      if (inHole) return false;
    } else {
      if (segment->inner.Contains<Precision>(intersection)) return false;
    }
  }
  // Intersection point must not be in phi cutout wedge
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout)) {
    if (InPhiCutoutWedge(*segment, unplaced.fHasLargePhiCutout, intersection)) {
      return false;
    }
  }

  distance = distanceTest;
  return true;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::SetExitHit(
    UnplacedStruct_t const &unplaced, int segmentIndex, ExitHit const &hit, SurfaceHitView<Real_v> *hitInfo)
{
  bool leftBehind = false;
  Vector3D<Precision> normal;

  if (hit.surface == ExitSurface::kZMin || hit.surface == ExitSurface::kZMax) {
    leftBehind = true;
    normal.Set(0., 0., hit.surface == ExitSurface::kZMin ? -1. : 1.);
  } else if (segmentIndex >= 0 && segmentIndex < unplaced.fZSegments.size() && hit.face >= 0) {
    ZSegment const &segment = unplaced.fZSegments[segmentIndex];
    if (hit.surface == ExitSurface::kOuter) {
      leftBehind = segment.outerSupports;
      normal     = segment.outer.GetNormal(hit.face);
    } else if (hit.surface == ExitSurface::kPhi) {
      leftBehind = unplaced.fHasLargePhiCutout;
      normal     = segment.phi.GetNormal(hit.face);
    } else if (hit.surface == ExitSurface::kInner) {
      // Inner-shell planes face away from the axis; the solid's outward normal is the opposite.
      normal = -segment.inner.GetNormal(hit.face);
    }
  }

  hitInfo->SetLeftBehind(leftBehind);
  if (hitInfo->WantsNormal() && normal.Mag2() > 0.) hitInfo->SetNormal(Vector3D<Real_v>(normal));
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<
    innerRadiiT, phiCutoutT>::SafetyToEndcapsSquared(UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point,
                                                     Precision &distanceSquared, int &iz)
{

  // Compute both distances (simple subtractions) to determine which is closer
  Precision firstDistance = unplaced.fZPlanes[0] - point[2];
  Precision lastDistance  = unplaced.fZPlanes[unplaced.fZSegments.size()] - point[2];

  // Only treat the closest endcap
  bool isFirst            = Abs(firstDistance) < Abs(lastDistance);
  iz                      = 0;
  ZSegment const &segment = isFirst ? unplaced.fZSegments[0] : unplaced.fZSegments[unplaced.fZSegments.size() - 1];

  Precision distanceTest        = isFirst ? firstDistance : lastDistance;
  Precision distanceTestSquared = distanceTest * distanceTest;
  // No need to investigate further if distance is larger anyway
  if (distanceTestSquared >= distanceSquared) return;

  // Check if projection is within the endcap bounds
  Vector3D<Precision> intersection(point[0], point[1], point[2] + distanceTest);
  if (!segment.outer.Contains<Precision>(intersection)) return;
  if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
    if (segment.inner.Contains<Precision>(intersection)) return;
  }
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout)) {
    if (InPhiCutoutWedge(segment, unplaced.fHasLargePhiCutout, intersection)) {
      return;
    }
  }

  iz              = (isFirst) ? -1 : 1;
  distanceSquared = distanceTestSquared;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE bool PolyhedronImplementation<innerRadiiT, phiCutoutT>::InPhiCutoutWedge(
    ZSegment const &segment, bool largePhiCutout, Vector3D<Precision> const &point)
{
  bool pointSeg0 = point.Dot(segment.phi.GetNormal(0)) + segment.phi.GetDistance(0) >= kTolerance;
  bool pointSeg1 = point.Dot(segment.phi.GetNormal(1)) + segment.phi.GetDistance(1) >= kTolerance;
  // For a cutout larger than 180 degrees, the point is in the wedge if it is
  // in front of at least one plane.
  if (LargePhiCutout<phiCutoutT>(largePhiCutout)) {
    return pointSeg0 || pointSeg1;
  }
  // Otherwise it should be in front of both planes
  return pointSeg0 && pointSeg1;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECCORE_ATT_HOST_DEVICE Inside_t PolyhedronImplementation<innerRadiiT, phiCutoutT>::InsideAtSectionPlane(
    UnplacedStruct_t const &unplaced, int zIndex, Inside_t here, Precision x, Precision y, Precision z)
{
  // At a connector the lower limit is the upper one too: the point's side decides.
  const bool lower =
      unplaced.fSameZ[zIndex] ? z < unplaced.fZPlanes[zIndex] : z - unplaced.fZPlanes[zIndex] < kTolerance;
  const int neighbor = lower ? zIndex - 1 : zIndex + 1;
  // Past a cap, or at a step whose ring is another segment.
  if (neighbor < 0 || neighbor >= int(unplaced.fZSegments.size()) || unplaced.fSameZ[neighbor]) return here;
  ZSegment const &next = unplaced.fZSegments[neighbor];
  const Vector3D<Precision> point(x, y, z);
  const Inside_t outer = next.outer.Inside<Precision, Inside_t>(point);
  const Inside_t inner = TreatInner<innerRadiiT>(next.hasInnerRadius()) ? next.inner.Inside<Precision, Inside_t>(point)
                                                                        : Inside_t(EInside::kOutside);
  if (here == EInside::kInside)
    return outer == EInside::kInside && inner == EInside::kOutside ? EInside::kInside : EInside::kSurface;
  return outer != EInside::kOutside && inner != EInside::kInside ? EInside::kSurface : EInside::kOutside;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECCORE_ATT_HOST_DEVICE Inside_t PolyhedronImplementation<innerRadiiT, phiCutoutT>::InsideSegBorder(
    UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point, int zIndex)
{
  // Check Inside if the point is in between two non-continuous "border-like"
  // segments. The zIndex corresponds to the lesser index of the 2 planes having the same Z.
  // The Quadrilaterals algorithm for Inside in this case does not work.

  ZSegment const &segment = unplaced.fZSegments[zIndex];
  // Identify phi index
  int phiIndex = FindPhiSegment<Precision>(unplaced, point);
  if (phiIndex < 0) return EInside::kOutside;
  // Identical repeated-z profiles have no connector facets; reuse the cached radial normal.
  // Get the vector perpendicular to the rmax edge of the outer quadrilateral
  Vector3D<Precision> const &vout = segment.outer.size()   ? segment.outer.GetSideVectors()[0].GetNormals()[phiIndex]
                                    : segment.inner.size() ? segment.inner.GetSideVectors()[0].GetNormals()[phiIndex]
                                                           : Vector3D<Precision>(unplaced.fPhiMid[phiIndex].cosMid,
                                                                                 unplaced.fPhiMid[phiIndex].sinMid, 0.);
  // Compute the projection of the point vectoron the vout vector. This
  // corresponds to a "radius" or the point.
  Precision rdotvout = Abs<Precision>(point.Dot(vout));
  // Now compare the point radius with the ranges corresponding to the lower
  // and upper segments
  bool in1 = (rdotvout > unplaced.fRMin[zIndex] - kTolerance) && (rdotvout < unplaced.fRMax[zIndex] + kTolerance);
  bool in2 =
      (rdotvout > unplaced.fRMin[zIndex + 1] - kTolerance) && (rdotvout < unplaced.fRMax[zIndex + 1] + kTolerance);
  if (in1 && in2) {
    if ((rdotvout < unplaced.fRMin[zIndex] + kTolerance) || (rdotvout > unplaced.fRMax[zIndex] - kTolerance) ||
        (rdotvout < unplaced.fRMin[zIndex + 1] + kTolerance) || (rdotvout > unplaced.fRMax[zIndex + 1] - kTolerance))
      return EInside::kSurface;
    return EInside::kInside;
  }
  if (!in1 && !in2) return EInside::kOutside;
  return EInside::kSurface;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECCORE_ATT_HOST_DEVICE bool PolyhedronImplementation<innerRadiiT, phiCutoutT>::NormalKernel(
    UnplacedStruct_t const &unplaced, Vector3D<Precision> const &point, Vector3D<Precision> &normal)
{

  Precision safety = InfinityLength<Precision>();
  const int zMax   = unplaced.fZSegments.size();
  int zIndex       = FindZSegment<Precision>(unplaced, point[2]);
  if (zIndex < 0) {
    normal = Vector3D<Precision>(0, 0, -1);
    return true;
  }

  if (zIndex >= zMax) {
    normal = Vector3D<Precision>(0, 0, 1);
    return true;
  }

  int iSeg = zIndex;
  Precision dz;
  int iSurf    = -1;
  int iz       = 0;
  int phiIndex = FindPhiSegment<Precision>(unplaced, point);

  if (zMax == 1 && phiIndex >= 0 && !TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout) &&
      !TreatInner<innerRadiiT>(unplaced.fZSegments[0].hasInnerRadius()) && unplaced.fRMax[0] == unplaced.fRMax[1] &&
      point[2] >= unplaced.fZPlanes[0] && point[2] <= unplaced.fZPlanes[1]) {
    const auto &outer                    = unplaced.fZSegments[0].outer;
    const auto faceNormal                = outer.GetNormal(phiIndex);
    const Precision planeDistance        = point.Dot(faceNormal) + outer.GetDistance(phiIndex);
    const Vector3D<Precision> projection = point - planeDistance * faceNormal;
    const auto &sides                    = outer.GetSideVectors();
    // A prism's radial projection preserves z; only its two vertical sides need checking.
    if (faceNormal.z() == 0. && projection.Dot(sides[1].GetNormal(phiIndex)) + sides[1].GetDistance(phiIndex) >= 0. &&
        projection.Dot(sides[3].GetNormal(phiIndex)) + sides[3].GetDistance(phiIndex) >= 0.) {
      safety = planeDistance * planeDistance;
      SafetyToEndcapsSquared(unplaced, point, safety, iz);
      normal = iz ? Vector3D<Precision>(0., 0., iz) : faceNormal;
      return true;
    }
  }

  // Right
  for (int z = zIndex; z < zMax;) {
    int iSurfCrt        = -1;
    Precision safetySeg = SafetyToZSegmentSquared(unplaced, z, phiIndex, point, true, iSurfCrt);
    if (safetySeg < safety) {
      safety = safetySeg;
      iSeg   = z;
      iSurf  = iSurfCrt;
    }
    ++z;
    dz = unplaced.fZPlanes[z] - point[2];
    if (dz * dz > safety) break;
  }
  // Left
  for (int z = zIndex - 1; z >= 0; --z) {
    int iSurfCrt        = -1;
    Precision safetySeg = SafetyToZSegmentSquared(unplaced, z, phiIndex, point, true, iSurfCrt);
    if (safetySeg < safety) {
      safety = safetySeg;
      iSeg   = z;
      iSurf  = iSurfCrt;
    }
    dz = point[2] - unplaced.fZPlanes[z];
    if (dz * dz > safety) break;
  }

  // Endcap
  SafetyToEndcapsSquared(unplaced, point, safety, iz);
  if (iz != 0) {
    normal = Vector3D<Precision>(0, 0, iz);
    return true;
  }

  // Retrieve the segment the point is closest to.
  ZSegment const &segment = unplaced.fZSegments[iSeg];
  if (iSurf >= 0 && iSurf < 2) {
    normal = segment.phi.GetNormal(iSurf);
  } else {
    if (iSurf == 2)
      normal = -1. * segment.inner.GetNormal(phiIndex);
    else
      normal = segment.outer.GetNormal(phiIndex);
  }
  return true;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::UnplacedContains(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, bool &inside)
{
  Contains(unplaced, point, inside);
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::Contains(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, bool &inside)
{
  Vector3D<Precision> localPoint(point[0], point[1], point[2]);

  // First check if in bounding tube.
  {
    bool inBounds;
    TubeImplementation<TubeTypes::UniversalTube>::Contains<>(
        unplaced.fBoundingTube,
        Vector3D<Precision>(localPoint[0], localPoint[1], localPoint[2] - unplaced.fBoundingTubeOffset), inBounds);
    if (!inBounds) {
      inside = false;
      return;
    }
  }

  // Find correct segment by checking Z-bounds.
  int zIndex = FindZSegment<Precision>(unplaced, localPoint[2]);
  if (!(zIndex >= 0 && zIndex < unplaced.fZSegments.size())) {
    inside = false;
    return;
  }

  ZSegment const &segment = unplaced.fZSegments[zIndex];

  // In case the point lies at the same Z as 2 consecutive planes, the lesser
  // index is selected. The Quadrilaterals algorithm for Contains in this case
  // does not work.
  if (unplaced.fSameZ[zIndex]) {
    int phiIndex = FindPhiSegment<Precision>(unplaced, localPoint);
    if (phiIndex < 0) {
      inside = false;
      return;
    }
    Vector3D<Precision> const &vout =
        segment.outer.size() ? segment.outer.GetSideVectors()[0].GetNormals()[phiIndex]
        : segment.inner.size()
            ? segment.inner.GetSideVectors()[0].GetNormals()[phiIndex]
            : Vector3D<Precision>(unplaced.fPhiMid[phiIndex].cosMid, unplaced.fPhiMid[phiIndex].sinMid, 0.);
    Precision rdotvout = Abs<Precision>(localPoint.Dot(vout));
    bool in1           = (rdotvout >= unplaced.fRMin[zIndex]) && (rdotvout <= unplaced.fRMax[zIndex]);
    bool in2           = (rdotvout >= unplaced.fRMin[zIndex + 1]) && (rdotvout <= unplaced.fRMax[zIndex + 1]);
    inside             = (in1 | in2);
    return;
  }

  if (!segment.outer.Contains<Precision>(localPoint)) {
    inside = false;
    return;
  }

  if (TreatInner<innerRadiiT>(segment.hasInnerRadius()) && segment.inner.Contains<Precision>(localPoint)) {
    inside = false;
    return;
  }

  // The bounding tube already handles phi in principle, but the dedicated
  // polyhedron cutout check still matters because it uses different tolerances.
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout) && !segment.phi.Contains<Precision>(localPoint)) {
    inside = false;
    return;
  }

  inside = true;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::Inside(UnplacedStruct_t const &unplaced,
                                                                                       Vector3D<Real_v> const &point,
                                                                                       Inside_t &inside)
{
  int section = -1;
  InsideSegment(unplaced, point, inside, section);
  if (inside != EInside::kSurface && section >= 0 && NearSectionPlane(unplaced, section, point[2]))
    inside = InsideAtSectionPlane(unplaced, section, inside, point[0], point[1], point[2]);
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::InsideSegment(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, Inside_t &inside, int &section)
{
  Vector3D<Precision> localPoint(point[0], point[1], point[2]);

  {
    bool inBounds;
    // The bounding tube is intentionally slightly enlarged to keep the fast
    // reject compatible with the tolerance-sensitive inside checks below. The
    // old ideal tube was too tight for early rejection because this path must
    // preserve the same tolerance envelope as the detailed segment checks.
    TubeImplementation<TubeTypes::UniversalTube>::Contains<>(
        unplaced.fBoundingTube,
        Vector3D<Precision>(localPoint[0], localPoint[1], localPoint[2] - unplaced.fBoundingTubeOffset), inBounds);
    if (!inBounds) {
      inside = EInside::kOutside;
      return;
    }
  }

  // For two consecutive planes with identical Z, FindZSegment must prefer the
  // first segment so the degenerate border segment is checked before its
  // neighbor. The enlarged bounding tube can still accept points outside the
  // actual Z range, so the explicit segment-range rejection remains necessary.
  int zIndex = FindZSegment<Precision>(unplaced, localPoint[2]);
  if (zIndex < 0 || zIndex > (unplaced.fZSegments.size() - 1)) {
    inside = EInside::kOutside;
    return;
  }

  ZSegment const &segment = unplaced.fZSegments[zIndex];

  // With a phi cutout the shell planes extend beyond the phi span: phi decides first whether the point can be on the
  // solid at all.
  bool onSurface = false;
  if (TreatPhi<phiCutoutT>(unplaced.fHasPhiCutout)) {
    Inside_t insidePhi = unplaced.fSameZ[zIndex] ? unplaced.fPhiWedge.Inside<Precision>(localPoint)
                                                 : segment.phi.Inside<Precision, Inside_t>(localPoint);
    if (insidePhi == EInside::kOutside) {
      inside = EInside::kOutside;
      return;
    }
    onSurface = insidePhi == EInside::kSurface;
  }

  section = zIndex;
  if (unplaced.fSameZ[zIndex]) {
    inside = InsideSegBorder(unplaced, localPoint, zIndex);
    if (onSurface && inside == EInside::kInside) inside = EInside::kSurface;
    return;
  }

  {
    Inside_t insideOuter = segment.outer.Inside<Precision, Inside_t>(localPoint);
    if (insideOuter != EInside::kInside) {
      inside = insideOuter;
      return;
    }
  }

  if (TreatInner<innerRadiiT>(segment.hasInnerRadius())) {
    Inside_t insideInner = segment.inner.Inside<Precision, Inside_t>(localPoint);
    if (insideInner == EInside::kInside) {
      inside = EInside::kOutside;
      return;
    }
    if (insideInner == EInside::kSurface) {
      inside = EInside::kSurface;
      return;
    }
  }

  if (onSurface) {
    inside = EInside::kSurface;
    return;
  }

  // After the radial and phi checks, the point can still be on the global Z
  // endcap boundary. Classify that tolerance band as surface rather than inside.
  Precision dz = Abs(Abs(localPoint[2] - unplaced.fBoundingTubeOffset) -
                     0.5 * (unplaced.fZPlanes[unplaced.fZSegments.size()] - unplaced.fZPlanes[0]));
  inside       = dz < kTolerance ? EInside::kSurface : EInside::kInside;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::DistanceToIn(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction,
    Real_v const &stepMax, Real_v &distance)
{
  Vector3D<Precision> localPoint(point[0], point[1], point[2]);
  Vector3D<Precision> localDirection(direction[0], direction[1], direction[2]);
  Precision localStepMax = stepMax;

  if (localPoint[2] <= unplaced.fZPlanes[0] && localDirection[2] < 0) {
    distance = InfinityLength<Real_v>();
    return;
  }
  if (localPoint[2] >= unplaced.fZPlanes[unplaced.fZSegments.size()] && localDirection[2] > 0) {
    distance = InfinityLength<Real_v>();
    return;
  }

  // Explicitly detect wrong-side points. Without this guard, a point already
  // inside the solid could be reported as having a normal entry distance.
  Inside_t insideState;
  Inside(unplaced, localPoint, insideState);
  if (insideState == kInside) {
    distance = Real_v(-1.);
    return;
  }
  // A surface start moving along a cap in its band never enters. Over a hole the ray can reach the ring.
  if (insideState == kSurface &&
      ((localPoint[2] < unplaced.fZPlanes[0] + kTolerance && localDirection[2] <= 0) ||
       (localPoint[2] > unplaced.fZPlanes[unplaced.fZSegments.size()] - kTolerance && localDirection[2] >= 0))) {
    distance = InfinityLength<Real_v>();
    return;
  }

  bool inBounds;
  Precision tubeDistance = 0.;
  {
    Vector3D<Precision> boundsPoint(localPoint[0], localPoint[1], localPoint[2] - unplaced.fBoundingTubeOffset);
    TubeImplementation<TubeTypes::UniversalTube>::Contains<>(unplaced.fBoundingTube, boundsPoint, inBounds);
    // If the point is inside the bounding tube, its DistanceToIn value is not
    // reliable for rejecting the ray; the tube can report a forward boundary
    // even though the polyhedron entry must be decided by the detailed segments.
    if (!inBounds) {
      // When the point is outside the bounding tube, a missed tube entry is a
      // valid early rejection for the whole polyhedron.
      TubeImplementation<TubeTypes::UniversalTube>::DistanceToIn<>(unplaced.fBoundingTube, boundsPoint, localDirection,
                                                                   localStepMax, tubeDistance);
      if (tubeDistance == InfinityLength<Precision>()) {
        distance = InfinityLength<Real_v>();
        return;
      }
    }
  }

  int zIndex     = FindZSegment<Precision>(unplaced, localPoint[2]);
  const int zMax = unplaced.fZSegments.size();
  // Clamp only after FindZSegment: the first or last Z segment still has to be
  // checked even when the start point is outside the nominal Z range.
  zIndex = zIndex < 0 ? 0 : (zIndex >= zMax ? zMax - 1 : zIndex);

  bool goingRight = localDirection[2] >= 0;
  // In the band of a same-z step the ray can enter either side, also the one the walk leaves behind.
  Precision besideStep = InfinityLength<Precision>();
  if (unplaced.fSameZ[zIndex]) {
    const int behind = zIndex + (goingRight ? -1 : 1);
    if (behind >= 0 && behind < zMax)
      besideStep = DistanceToInZSegment<Precision>(unplaced, behind, localPoint, localDirection);
  }
  constexpr Precision boundsTolerance = 1E-6;
  if (zMax > 2 && tubeDistance > boundsTolerance) {
    // No accepted hit precedes the bounding-tube entry beyond the final check's tolerance.
    // Keep the neighboring segment as well to preserve section-boundary ownership.
    const Precision boundsZ = localPoint[2] + (tubeDistance - boundsTolerance) * localDirection[2];
    const int initialIndex  = zIndex;
    if (goingRight) {
      while (zIndex + 1 < zMax && unplaced.fZPlanes[zIndex + 1] < boundsZ - kTolerance)
        ++zIndex;
      if (zIndex > initialIndex) --zIndex;
    } else {
      while (zIndex > 0 && unplaced.fZPlanes[zIndex] > boundsZ + kTolerance)
        --zIndex;
      if (zIndex < initialIndex) ++zIndex;
    }
  }

  Precision result = InfinityLength<Precision>();
  if (goingRight) {
    for (int zSegCount = unplaced.fZSegments.size(); zIndex < zSegCount; ++zIndex) {
      result = DistanceToInZSegment<Precision>(unplaced, zIndex, localPoint, localDirection);
      // Once a valid segment hit is found, farther Z segments cannot provide a
      // shorter entry; only the endcaps still need to be minimized.
      if (result >= 0 && result < InfinityLength<Precision>()) break;
    }
  } else {
    for (; zIndex >= 0; --zIndex) {
      result = DistanceToInZSegment<Precision>(unplaced, zIndex, localPoint, localDirection);
      // Once a valid segment hit is found, farther Z segments cannot provide a
      // shorter entry; only the endcaps still need to be minimized.
      if (result >= 0 && result < InfinityLength<Precision>()) break;
    }
  }

  if (besideStep >= 0 && besideStep < result) result = besideStep;

  // Endcaps are not part of the Z-segment side traversal, so minimize them
  // explicitly. The final tube comparison is only a sanity check against the
  // coarse bounding volume, not the geometry algorithm that finds the entry.
  DistanceToEndcaps<false>(unplaced, goingRight, localPoint, localDirection, result);
  // A zero entry in a blade: the wall decides, as for the exit.
  if (result < kTolerance && unplaced.fHasThinWall) {
    Precision next = InfinityLength<Precision>();
    int segment    = -1;
    if (Blade(unplaced, FindZSegment<Precision>(unplaced, localPoint[2]), localPoint, localDirection, next, segment) ==
        0)
      result = next;
  }
  result   = (result >= tubeDistance - boundsTolerance) ? result : vecgeom::InfinityLength<Precision>();
  distance = result;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v, bool RecordHitInfo>
VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::DistanceToOutImpl(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction,
    Real_v const &stepMax, Real_v &distance, SurfaceHitView<Real_v> *hitInfo)
{
  if constexpr (RecordHitInfo) hitInfo->Clear();

  // Keep stepMax ignored until the finite-limit DistanceToOut convention is
  // revised; clamping an error-like infinity to stepMax would hide missed exits.
  (void)stepMax;
  Vector3D<Precision> localPoint(point[0], point[1], point[2]);
  Vector3D<Precision> localDirection(direction[0], direction[1], direction[2]);

  const int zMax = unplaced.fZSegments.size();
  if ((localPoint[2] < unplaced.fZPlanes[0] - kTolerance) || (localPoint[2] > unplaced.fZPlanes[zMax] + kTolerance)) {
    distance = Real_v(-1.);
    return;
  }

  Inside_t insideState;
  Inside(unplaced, localPoint, insideState);
  if (insideState == kOutside) {
    distance = Real_v(-1.);
    return;
  }

  int zIndex = FindZSegment<Precision>(unplaced, localPoint[2]);
  zIndex     = zIndex < 0 ? 0 : (zIndex >= zMax ? zMax - 1 : zIndex);

  bool goingRight = localDirection[2] >= 0;
  // Only material beside the connector has its walls ahead.
  if (unplaced.fSameZ[zIndex]) {
    const int beside     = SegmentBesideConnector(unplaced, zIndex, localPoint[2], goingRight);
    ZSegment const &side = unplaced.fZSegments[beside];
    if (side.outer.template Contains<Precision>(localPoint) &&
        !(side.hasInnerRadius() && side.inner.template Contains<Precision>(localPoint)))
      zIndex = beside;
  }

  // In a blade the wall decides: a ray not entering its material is out, an entering one is not out past the cap.
  Precision bladeExit = InfinityLength<Precision>();
  int bladeSegment    = -1;
  const int blade     = insideState == kSurface && unplaced.fHasThinWall
                            ? Blade(unplaced, zIndex, localPoint, localDirection, bladeExit, bladeSegment)
                            : -1;
  if (blade == 0) {
    distance = Real_v(0.);
    if constexpr (RecordHitInfo) {
      int segment       = -1;
      const ExitHit hit = BladeExitFace(unplaced, bladeSegment, localPoint, localDirection, segment);
      SetExitHit(unplaced, segment, hit, hitInfo);
    }
    return;
  }

  // Past a cap in its band, with no way back through it, the ray is out.
  const Precision pastCap = Max(unplaced.fZPlanes[0] - localPoint[2], localPoint[2] - unplaced.fZPlanes[zMax]);
  if (pastCap > kPastPlane && blade < 0) {
    Precision back = InfinityLength<Precision>();
    if (!DistanceToEndcaps<false>(unplaced, goingRight, localPoint, localDirection, back) ||
        CapOwnsBandStart(unplaced, localPoint, localDirection, back)) {
      distance = Real_v(0.);
      if constexpr (RecordHitInfo) {
        ExitHit capHit;
        capHit.surface = localPoint[2] < unplaced.fZPlanes[0] ? ExitSurface::kZMin : ExitSurface::kZMax;
        SetExitHit(unplaced, -1, capHit, hitInfo);
      }
      return;
    }
  }

  Precision result = InfinityLength<Precision>();
  ExitHit finalHit;
  int finalSegment = -1;
  if (goingRight) {
    for (; zIndex < zMax; ++zIndex) {
      ExitHit segmentHit;
      result =
          DistanceToOutZSegment<Precision>(unplaced, zIndex, unplaced.fZPlanes[zIndex], unplaced.fZPlanes[zIndex + 1],
                                           localPoint, localDirection, RecordHitInfo ? &segmentHit : nullptr);
      if (result >= 0 && result < InfinityLength<Precision>()) {
        if constexpr (RecordHitInfo) {
          finalHit     = segmentHit;
          finalSegment = zIndex;
        }
        break;
      }
      if (unplaced.fZPlanes[zIndex] - localPoint[2] > result) break;
    }
  } else {
    for (; zIndex >= 0; --zIndex) {
      ExitHit segmentHit;
      result =
          DistanceToOutZSegment<Precision>(unplaced, zIndex, unplaced.fZPlanes[zIndex], unplaced.fZPlanes[zIndex + 1],
                                           localPoint, localDirection, RecordHitInfo ? &segmentHit : nullptr);
      if (result >= 0 && result < InfinityLength<Precision>()) {
        if constexpr (RecordHitInfo) {
          finalHit     = segmentHit;
          finalSegment = zIndex;
        }
        break;
      }
      if (localPoint[2] - unplaced.fZPlanes[zIndex] > result) break;
    }
  }

  if (localDirection[2] != 0.) {
    bool const endcapHit = DistanceToEndcaps<true>(unplaced, goingRight, localPoint, localDirection, result);
    if constexpr (RecordHitInfo) {
      if (endcapHit) {
        finalHit.surface = localDirection[2] < 0. ? ExitSurface::kZMin : ExitSurface::kZMax;
        finalHit.face    = -1;
        finalSegment     = -1;
      }
    }
  }

  if (result >= InfinityLength<Precision>()) result = 0.;
  // An entering blade start does not leave at once: its zero face exits are band ones. Its exit face is the one at
  // the clip exit.
  if (blade == 1 && result < kTolerance) {
    result = bladeExit;
    if constexpr (RecordHitInfo) {
      const Vector3D<Precision> exitPoint = localPoint + bladeExit * localDirection;
      int segment                         = FindZSegment<Precision>(unplaced, exitPoint.z());
      segment                             = segment < 0 ? 0 : (segment >= zMax ? zMax - 1 : segment);
      finalHit                            = BladeExitFace(unplaced, segment, exitPoint, localDirection, finalSegment);
    }
  }
  distance = result;
  if constexpr (RecordHitInfo) {
    if (finalHit.surface != ExitSurface::kNone) SetExitHit(unplaced, finalSegment, finalHit, hitInfo);
  }
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::DistanceToOut(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, Vector3D<Real_v> const &direction,
    Real_v const &stepMax, Real_v &distance, SurfaceHitView<Real_v> *hitInfo)
{
  if (hitInfo)
    DistanceToOutImpl<Real_v, true>(unplaced, point, direction, stepMax, distance, hitInfo);
  else
    DistanceToOutImpl<Real_v, false>(unplaced, point, direction, stepMax, distance, nullptr);
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Precision
PolyhedronImplementation<innerRadiiT, phiCutoutT>::SafetyToRZOutlineSquared(UnplacedStruct_t const &unplaced,
                                                                            Vector3D<Precision> const &point,
                                                                            Precision normSign, bool &wrongSide)
{
  // The largest panel-normal projection selects the nearest facet without
  // unpredictable per-point branches. For long facet lists, the bracketing
  // search can stop early; both give the same radius inside the phi region.
  const int phiIndex = unplaced.fSideCount > 64 ? FindPhiSegment<Precision>(unplaced, point) : -1;
  Precision rzRadius = 0.;
  if (phiIndex >= 0) {
    const PhiMidTrig trig = unplaced.fPhiMid[phiIndex];
    rzRadius              = Max(Precision(0.), point.x() * trig.cosMid + point.y() * trig.sinMid);
  } else {
    for (int i = 0; i < unplaced.fSideCount; ++i) {
      const PhiMidTrig trig = unplaced.fPhiMid[i];
      rzRadius              = Max(rzRadius, point.x() * trig.cosMid + point.y() * trig.sinMid);
    }
  }
  const Precision z = point.z();

  // Outline corners and edge length/tangent are precomputed in
  // PolyhedronStruct::Initialize and colocated per entry (one memory access
  // per corner instead of five); this loop only looks them up. All points
  // walk the same corner sequence, so entry1 of this iteration becomes
  // entry0 of the next -- each entry is read once per pass.
  const int numCorners = int(unplaced.fRZOutline.size());

  Precision best = InfinityLength<Precision>();
  // Exact point-in-polygon parity (ray-casting), folded into the same loop.
  // Needed because the per-edge normSign reject below only reflects the
  // nearest edge, not a reliable containment test for a non-convex outline.
  bool contains         = false;
  RZOutlineEntry entry0 = unplaced.fRZOutline[0];
  for (int k = 0; k < numCorners; ++k) {
    const int k1                = (k + 1 == numCorners) ? 0 : k + 1;
    const RZOutlineEntry entry1 = unplaced.fRZOutline[k1];
    const Precision r0 = entry0.r, z0 = entry0.z;
    const Precision r1 = entry1.r, z1 = entry1.z;

    if ((z0 > z) != (z1 > z)) {
      const Precision rIntercept = r0 + (z - z0) / (z1 - z0) * (r1 - r0);
      if (rzRadius < rIntercept) contains = !contains;
    }

    // Cheap reject before the distance work below: an edge entirely above
    // or below the point by more than the current best safety cannot
    // improve it, matching native's dzBound pre-filter.
    const Precision zEdgeMin = Min(z0, z1), zEdgeMax = Max(z0, z1);
    Precision dzBound = Precision(0.);
    if (z < zEdgeMin) {
      dzBound = zEdgeMin - z;
    } else if (z > zEdgeMax) {
      dzBound = z - zEdgeMax;
    }
    if (dzBound * dzBound > best) {
      entry0 = entry1;
      continue;
    }

    const Precision length = entry0.edgeLength;
    // The r=0 closure is not a surface of a full-phi solid.
    if (length > Precision(0.) && (r0 > Precision(0.) || r1 > Precision(0.))) {
      const Precision rS = entry0.edgeRS, zS = entry0.edgeZS;
      const Precision rNorm = zS, zNorm = -rS;
      const Precision drp = rzRadius - r0, dzp = z - z0;
      const Precision norm = drp * rNorm + dzp * zNorm;
      if (normSign * norm > -Precision(0.5) * kTolerance) {
        const Precision q  = drp * rS + dzp * zS;
        Precision distOut2 = Precision(0.);
        if (q < Precision(0.)) {
          distOut2 = q * q;
        } else if (q > length) {
          distOut2 = (q - length) * (q - length);
        }
        const Precision d2 = norm * norm + distOut2;
        if (d2 < best) best = d2;
      }
    }
    entry0 = entry1;
  }
  // normSign>0 (SafetyToIn): contained is wrong-side. normSign<0
  // (SafetyToOut): not-contained is wrong-side. Near-surface points (best
  // ~0) are excluded so their correct ~0 safety isn't overridden.
  wrongSide = ((normSign > Precision(0.)) ? contains : !contains) && best > kTolerance * kTolerance;
  return best;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Precision
PolyhedronImplementation<innerRadiiT, phiCutoutT>::SafetyToFiniteFacesSquared(UnplacedStruct_t const &unplaced,
                                                                              Vector3D<Precision> const &point,
                                                                              int phiIndex, bool pointInside)
{
  // In the cutout, independent radial/phi bounds can vanish far from the
  // finite solid. Use the cut faces and their neighboring inner facets.
  // For a wide facet, use its finite inner/outer faces instead. The helper
  // also includes same-z edges; cap interiors matter only outside the cutout.
  Precision result = InfinityLength<Precision>();
  const int nz     = unplaced.fZSegments.size();
  const int start  = Max(0, Min(nz - 1, FindZSegment(unplaced, point.z())));
  // Visit the nearest z segment first, then stop each sweep when its axial
  // gap exceeds the best finite-face distance already found.
  for (int iz = start; iz < nz; ++iz) {
    // The helper writes the closest facet index. Each new z segment must
    // retain the original angular classification, including cutout queries.
    int segmentPhi     = phiIndex, surface;
    result             = Min(result, SafetyToZSegmentSquared(unplaced, iz, segmentPhi, point, pointInside, surface));
    const Precision dz = unplaced.fZPlanes[iz + 1] - point.z();
    if (dz * dz > result) break;
  }
  for (int iz = start - 1; iz >= 0; --iz) {
    int segmentPhi     = phiIndex, surface;
    result             = Min(result, SafetyToZSegmentSquared(unplaced, iz, segmentPhi, point, pointInside, surface));
    const Precision dz = point.z() - unplaced.fZPlanes[iz];
    if (dz * dz > result) break;
  }
  if (phiIndex >= 0) {
    int cap;
    SafetyToEndcapsSquared(unplaced, point, result, cap);
  }
  return result;
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::SafetyToIn(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, Real_v &safety)
{
  Vector3D<Precision> localPoint(point[0], point[1], point[2]);

  // At fixed phi, lifting an RZ distance back to the solid stretches its
  // radial component by at most sec(halfSideAngle). Limit that factor to
  // sqrt(2); wider facets use finite-face distances below.
  const bool useOutline = unplaced.fPhiDelta <= Precision(unplaced.fSideCount) * kHalfPi;
  if (!unplaced.fHasPhiCutout && useOutline) {
    bool wrongSide;
    const Precision result = SafetyToRZOutlineSquared(unplaced, localPoint, Precision(1.), wrongSide);
    safety                 = wrongSide ? Real_v(-1.) : Sqrt(result);
    return;
  }

  const int phiIndex = FindPhiSegment<Precision>(unplaced, localPoint);
  if (phiIndex >= 0) {
    // Phi is inside the wedge: the same-phi RZ-outline projection is a
    // valid conservative bound here too (see SafetyToRZOutlineSquared's
    // own doc comment) -- exact away from a facet's own angular edge, and
    // never an overestimate near one, confirmed both analytically and by
    // the same large-scale differential testing as the no-cutout path.
    bool wrongSide;
    const Precision result = SafetyToRZOutlineSquared(unplaced, localPoint, Precision(1.), wrongSide);
    if (wrongSide || useOutline) {
      safety = wrongSide ? Real_v(-1.) : Sqrt(result);
      return;
    }
  }

  safety = Sqrt(SafetyToFiniteFacesSquared(unplaced, localPoint, phiIndex, false));
}

template <Polyhedron::EInnerRadii innerRadiiT, Polyhedron::EPhiCutout phiCutoutT>
template <typename Real_v>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE void PolyhedronImplementation<innerRadiiT, phiCutoutT>::SafetyToOut(
    UnplacedStruct_t const &unplaced, Vector3D<Real_v> const &point, Real_v &safety)
{
  Vector3D<Precision> localPoint(point[0], point[1], point[2]);

  const bool useOutline = unplaced.fPhiDelta <= Precision(unplaced.fSideCount) * kHalfPi;
  if (!unplaced.fHasPhiCutout) {
    bool wrongSide;
    Precision result = SafetyToRZOutlineSquared(unplaced, localPoint, Precision(-1.), wrongSide);
    if (!wrongSide && !useOutline)
      result = SafetyToFiniteFacesSquared(unplaced, localPoint, FindPhiSegment(unplaced, localPoint), true);
    safety = wrongSide ? Real_v(-1.) : Sqrt(result);
    return;
  }

  // C = F (the phi-closed profile) intersected with the phi wedge W. A point
  // actually inside C always has phi inside W, so leaving C happens at the
  // first moment of leaving either F or W: SafetyToOut(C,p) exactly equals
  // min(SafetyToOut(F,p), SafetyToOut(W,p)). The F term uses the same
  // same-phi RZ-outline projection as SafetyToIn above -- a valid
  // conservative bound (never an overestimate here, i.e. never reports more
  // than the true remaining distance to the boundary), confirmed by the
  // same large-scale differential testing as the no-cutout path.
  //
  // Signed wedge safety also rejects the wrong phi region. The outline
  // projection below needs no facet index; only the finite-face fallback does.
  const Precision phiSafety = unplaced.fPhiWedge.SafetyToOut(localPoint);
  if (phiSafety < Precision(0.)) {
    safety = Real_v(-1.);
    return;
  }
  bool rzWrongSide;
  const Precision rzResult = SafetyToRZOutlineSquared(unplaced, localPoint, Precision(-1.), rzWrongSide);
  if (rzWrongSide) {
    safety = Real_v(-1.);
    return;
  }
  if (!useOutline) {
    const int phiIndex = FindPhiSegment<Precision>(unplaced, localPoint);
    if (phiIndex < 0) {
      safety = Real_v(-1.);
      return;
    }
    safety = Sqrt(SafetyToFiniteFacesSquared(unplaced, localPoint, phiIndex, true));
    return;
  }
  Precision phiSquared = phiSafety * phiSafety;
  // A reflex wedge has rays, not complete planes, as its boundary. Behind
  // both rays the closest boundary is the axis; plane distances can vanish
  // there as the excluded angle shrinks, despite a finite radial distance.
  if (unplaced.fPhiDelta > kPi && localPoint.Dot(unplaced.fPhiWedge.GetAlong1()) < 0. &&
      localPoint.Dot(unplaced.fPhiWedge.GetAlong2()) < 0.)
    phiSquared = localPoint.Perp2();
  safety = Sqrt(Min(rzResult, phiSquared));
}

VECGEOM_FLAVORLESS(PolyhedronImplementation)
} // namespace vecgeom

#endif // VECGEOM_VOLUMES_KERNEL_POLYHEDRONIMPLEMENTATION_H_
