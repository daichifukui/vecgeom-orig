#ifndef VECGEOM_TORUS_IMPL_H
#define VECGEOM_TORUS_IMPL_H

#include <VecGeom/surfaces/surf/SurfaceHelper.h>
#include <VecGeom/surfaces/base/Equations.h>

namespace vgbrep {

template <typename Real_t>
struct SurfaceHelper<kTorus, Real_t> {
  TorusData<Real_t> const *fTorusData{nullptr};

  VECGEOM_FORCE_INLINE
  VECCORE_ATT_HOST_DEVICE
  SurfaceHelper(TorusData<Real_t> const &torusdata) { fTorusData = &torusdata; }

  VECGEOM_FORCE_INLINE
  VECCORE_ATT_HOST_DEVICE
  /// @brief Inside half-space function
  /// @param point Point in local surface coordinates
  /// @return True if the point is behind the normal within kTolerance (surface is included)
  bool Inside(Vector3D<Real_t> const &point)
  {
    if (!fTorusData->InsidePhi(point)) return false;

    if (!SurfaceHelper<kCylindrical, Real_t>(fTorusData->GetCylData()).Inside(point)) return false;

    int flipped = fTorusData->IsFlipped() ? 1 : 0;
    Real_t rho = Sqrt(point.x()*point.x() + point.y()*point.y());
    Real_t rTor = fTorusData->Radius();
    Real_t rZ = fTorusData->RadiusZ();

    bool check1 = (rho - (rTor - rZ)) > - vecgeom::kTolerance;
    bool check2 = (rho - (rTor + rZ)) < vecgeom::kTolerance;
    bool check3 = Sqrt(point.z() * point.z() + (rho - rTor)*(rho - rTor)) - rZ < vecgeom::kTolerance;

    if (!flipped) {
      return check1 && check2 && check3;
    } else {
      return !check1 || !check2 || !check3;
    }
  }

  VECGEOM_FORCE_INLINE
  VECCORE_ATT_HOST_DEVICE
  /// @brief Find signed distance to next intersection from local point.
  /// @param point Point in local surface coordinates
  /// @param dir Direction in the local surface coordinates
  /// @param left_side Flag specifying if the surface is intersected from the left-side that defines the normal
  /// @param distance Computed distance to surface
  /// @return Validity of the intersection
  bool Intersect(Vector3D<Real_t> const &point, Vector3D<Real_t> const &dir, bool left_side, Real_t &distance)
  {
    QuarticCoef<Real_t> coef;
    Real_t roots[4] = {vecgeom::kInfLength, vecgeom::kInfLength, vecgeom::kInfLength, vecgeom::kInfLength};
    int numroots      = 0;
    Real_t s                 = vecgeom::kInfLength;
    VECGEOM_CONST Real_t tol = 100. * vecgeom::kTolerance;


    bool flip_exiting = left_side ^ fTorusData->IsFlipped();
    TorusEq<Real_t>(point, dir, fTorusData->Radius(), fTorusData->RadiusZ(), coef);

    // MISSING: handlung of special case, see ToBoundary() in TorusImplementation2.h

    // special condition
    if (Abs(dir[2]) < 1E-3 && Abs(point[2]) < 0.1 * fTorusData->RadiusZ()) {
      Real_t r0        = fTorusData->Radius() - Sqrt((fTorusData->RadiusZ() - point[2]) * (fTorusData->RadiusZ() + point[2]));
      Real_t invdirxy2 = 1. / (1 - dir.z() * dir.z());
      Real_t b0        = (point[0] * dir[0] + point[1] * dir[1]) * invdirxy2;
      Real_t c0        = (point[0] * point[0] + (point[1] - r0) * (point[1] + r0)) * invdirxy2;
      Real_t delta     = b0 * b0 - c0;
      if (delta > 0) {
        roots[numroots] = -b0 - Sqrt(delta);
        if (roots[numroots] > -tol) numroots++;
        roots[numroots] = -b0 + Sqrt(delta);
        if (roots[numroots] > -tol) numroots++;
      }
      r0    = fTorusData->Radius() + Sqrt((fTorusData->RadiusZ() - point[2]) * (fTorusData->RadiusZ() + point[2]));
      c0    = (point[0] * point[0] + (point[1] - r0) * (point[1] + r0)) * invdirxy2;
      delta = b0 * b0 - c0;
      if (delta > 0) {
        roots[numroots] = -b0 - Sqrt(delta);
        if (roots[numroots] > -tol) numroots++;
        roots[numroots] = -b0 + Sqrt(delta);
        if (roots[numroots] > -tol) numroots++;
      }
      if (numroots) {
        Sort4(roots);
      }
    } else {
      QuarticSolver(coef, roots, numroots);
    }
    // QuadraticSolver(coef, roots, numroots);
    for (auto i = 0; i < numroots; ++i) {
      distance                = roots[i];
      s = roots[i];
      // refine solution with Newton iterations
      Real_t eps   = vecgeom::kInfLength;
      Real_t delta = s * s * s * s + coef.a * s * s * s + coef.b * s * s + coef.c * s + coef.d;
      Real_t eps0  = -delta / (4. * s * s * s + 3. * coef.a * s * s + 2. * coef.b * s + coef.c);
      int ntry     = 0;
      while (Abs(eps) > vecgeom::kTolerance) {
        if (Abs(eps0) > 100) break;
        s += eps0;
        if (Abs(s + eps0) < vecgeom::kTolerance) break;
        delta = s * s * s * s + coef.a * s * s * s + coef.b * s * s + coef.c * s + coef.d;
        eps   = -delta / (4. * s * s * s + 3. * coef.a * s * s + 2. * coef.b * s + coef.c);
        if (Abs(eps) >= Abs(eps0)) break;
        ntry++;
        // Avoid infinite recursion
        if (ntry > 100) break;
        eps0 = eps;
      }
      // discard this solution
      if (s < -tol) continue;
      // use more accurate solution
      distance = Max(Real_t(0.), s); // used to be return

      if (distance < -vecgeom::kTolerance) continue; // discard incorrect solutions. FIXME use -10 instead of kTolerance when refining algorithm is added

      Vector3D<Real_t> onsurf = point + distance * dir;

      if (!fTorusData->InsidePhi(onsurf)) continue;

      // calculate normal
      Vector3D<Real_t> normal = onsurf;
      onsurf.z() = 0.;
      onsurf.Normalize();
      onsurf *= fTorusData->Radius();
      normal -= onsurf;

      // MISSING: handlung of wedge, refining with Newton iterations

      bool hit = flip_exiting ^ (dir.Dot(normal) < 0);
      // First solution giving a valid hit wins
      if (hit) {
        return true;
      } else {
        if (distance < vecgeom::kTolerance) continue; // don't break if first point is closer than tolerance as it could be considered falsely inside.
        break; // if the first hit comes from the wrong side, the other one won't be legal either.
      }
    }
    return false;
  }

  VECGEOM_FORCE_INLINE
  VECCORE_ATT_HOST_DEVICE
  /// @brief Computes the isotropic safe distance to unplaced surfaces
  /// @param point Point in local surface coordinates
  /// @param left_side Flag specifying if the surface is intersected from the left-side that defines the normal
  /// @param distance Computed isotropic safety
  /// @param compute_onsurf Instructs to compute the projection of the point on surface
  /// @param onsurf Projection of the point on surface
  /// @return Validity of the calculation
  bool Safety(Vector3D<Real_t> const &point, bool left_side, Real_t &distance, bool compute_onsurf,
              Vector3D<Real_t> &onsurf) const
  {
    Real_t rho = Sqrt(point.x()*point.x() + point.y()*point.y());
    Real_t rTor = fTorusData->Radius();
    Real_t rZ = fTorusData->RadiusZ();

    distance = left_side ? rZ - Sqrt(point.z() * point.z() + (rho - rTor)*(rho - rTor))
                           : Sqrt(point.z() * point.z() + (rho - rTor)*(rho - rTor)) - rZ;

    // Todo: take care of phi cut, this can be an underestimation

    return true;
  }
};

} // namespace vgbrep

#endif
