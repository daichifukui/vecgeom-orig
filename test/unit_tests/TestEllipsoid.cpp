// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// Unit test for the Ellipsoid shape
/// @file test/unit_teststest/TestEllipsoid.cpp
/// @author Evgueni Tcherniaev

// ensure asserts are compiled in
#undef NDEBUG

#include <iomanip>
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/volumes/EllipticUtilities.h"
#include "VecGeom/volumes/Ellipsoid.h"
#include "ApproxEqual.h"
#include "../VecGeomTest/EllipticalSurfaceBandTest.h"

bool testvecgeom = false;

using namespace vecgeom;

template <class Ellipsoid_t>
bool TestEllipsoidOffBandExit()
{
  using Vec = Vector3D<Precision>;
  for (Precision scale : {Precision(.1), Precision(1.), Precision(100.)}) {
    Ellipsoid_t solid("off-band", 3. * scale, 4. * scale, 5. * scale, -4.5 * scale, 3.5 * scale);
    auto check = [&](Vec const &point, Vec const &direction, bool immediate) {
      Vec normal(123., 456., 789.);
      SurfaceHitView<Precision> hit{&normal}, flag;
      const Precision distance = solid.DistanceToOut(point, direction);
      VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &hit) == distance);
      VECGEOM_ASSERT(solid.DistanceToOut(point, direction, kInfLength, &flag) == distance);
      VECGEOM_ASSERT(solid.Inside(point) == kSurface);
      VECGEOM_ASSERT(std::isfinite(distance) && distance >= 0. && distance < kInfLength);
      VECGEOM_ASSERT(immediate ? distance == 0. : distance > 0.);
      VECGEOM_ASSERT(hit.fLeftBehind && flag.fLeftBehind);
      VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
      VECGEOM_ASSERT(normal.Dot(direction) >= 0.);
    };
    const Vec side(3. * scale + kTolerance / 4., 0., 0.);
    for (Precision tilt : {Precision(1.e-8), Precision(1.e-4), Precision(1.)}) {
      check(side, Vec(tilt, std::sqrt(1. - tilt * tilt), 0.), true);
      if (tilt >= 1.e-4) check(side, Vec(-tilt, std::sqrt(1. - tilt * tilt), 0.), false);
    }
    for (Precision sign : {Precision(-1.), Precision(1.)}) {
      const Precision cut = sign > 0. ? 3.5 * scale : -4.5 * scale;
      const Vec cap(0., 0., cut + sign * kTolerance / 4.);
      const Vec outward(1., 0., sign * 1.e-8);
      check(cap, outward.Unit(), true);
      check(cap, Vec(1., 0., -sign * 1.e-8).Unit(), false);
    }
    Vec normal(123., 456., 789.);
    SurfaceHitView<Precision> hit{&normal};
    hit.fLeftBehind = true;
    const Vec outside(3. * scale + 2. * kTolerance, 0., 0.);
    VECGEOM_ASSERT(solid.DistanceToOut(outside, Vec(1., 0., 0.), kInfLength, &hit) == -1.);
    VECGEOM_ASSERT(!hit.fLeftBehind && normal == Vec(123., 456., 789.));
  }
  // First failing sampled ray: a tolerated curved-surface start moving outward.
  Ellipsoid_t solid("replay", 3., 4., 5., -4.5, 3.5);
  const Vec point(1.6530099799889959, -3.2619485504042118, -0.88566447585825425);
  const Vec direction(6.6382407188888475e-06, -0.17121071105435726, 0.98523443523670817);
  VECGEOM_ASSERT(solid.Inside(point) == kSurface);
  VECGEOM_ASSERT(solid.DistanceToOut(point, direction) == 0.);
  // A cut through the equator also exercises the unresolved curved-root path.
  Ellipsoid_t rim("rim", 3., 4., 5., -4.5, 0.);
  Vec normal;
  SurfaceHitView<Precision> hit{&normal};
  VECGEOM_ASSERT(rim.DistanceToOut(Vec(3., 0., kTolerance / 4.), Vec(-1.e-9, 0., 1.).Unit(), kInfLength, &hit) == 0.);
  VECGEOM_ASSERT(hit.fLeftBehind && normal == Vec(0., 0., 1.));
  return true;
}

///////////////////////////////////////////////////////////////////////////////
//
// Estimate normal to the surface at given z and phi
//
// The estimate is accurate to about 2e-7. Compare vectors: a relative check fails on components near zero.
bool NearEstimate(Vector3D<Precision> const &normal, Vector3D<Precision> const &estimate)
{
  return (normal - estimate).Mag() < 1.e-6;
}

Vector3D<Precision> EstimateNormal(Precision a, Precision b, Precision c, Precision z, Precision phi)
{
  Precision delta = 0.001;
  Precision z1    = z - delta;
  Precision z2    = z + delta;
  Precision phi1  = phi - delta;
  Precision phi2  = phi + delta;
  Precision rho1  = std::sqrt((1. + z1 / c) * (1. - z1 / c));
  Precision rho2  = std::sqrt((1. + z2 / c) * (1. - z2 / c));

  Vector3D<Precision> p1(rho1 * std::cos(phi1) * a, rho1 * std::sin(phi1) * b, z1);
  Vector3D<Precision> p2(rho1 * std::cos(phi2) * a, rho1 * std::sin(phi2) * b, z1);
  Vector3D<Precision> p3(rho2 * std::cos(phi1) * a, rho2 * std::sin(phi1) * b, z2);
  Vector3D<Precision> p4(rho2 * std::cos(phi2) * a, rho2 * std::sin(phi2) * b, z2);

  return ((p4 - p1).Cross(p3 - p2)).Unit();
}

///////////////////////////////////////////////////////////////////////////////
//
// Unit test for Ellipsoid
//
template <class Ellipsoid_t, class Vec_t = Vector3D<Precision>>
bool TestEllipsoid()
{
  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check surface area, volume and other basic methods
  //
  std::cout << "=== Check Set()/Get()" << std::endl;

  Precision a, b, c, zbottom, ztop;

  Ellipsoid_t solid("Test_Ellipsoid", a = 3., b = 4., c = 5., zbottom = -4.5, ztop = 3.5);
  VECGEOM_ASSERT(solid.GetDx() == a);
  VECGEOM_ASSERT(solid.GetDy() == b);
  VECGEOM_ASSERT(solid.GetDz() == c);
  VECGEOM_ASSERT(solid.GetZBottomCut() == zbottom);
  VECGEOM_ASSERT(solid.GetZTopCut() == ztop);

  solid.SetZCuts(-c - 1., c + 1);
  VECGEOM_ASSERT(solid.GetZBottomCut() == -c);
  VECGEOM_ASSERT(solid.GetZTopCut() == c);

  solid.SetZCuts(-4., 2);
  VECGEOM_ASSERT(solid.GetZBottomCut() == -4.);
  VECGEOM_ASSERT(solid.GetZTopCut() == 2.);

  solid.SetZCuts(0., 0.);
  VECGEOM_ASSERT(solid.GetZBottomCut() == -c);
  VECGEOM_ASSERT(solid.GetZTopCut() == c);

  solid.SetZCuts(zbottom, ztop);
  VECGEOM_ASSERT(solid.GetZBottomCut() == zbottom);
  VECGEOM_ASSERT(solid.GetZTopCut() == ztop);

  solid.SetSemiAxes(2., 3., 4.);
  VECGEOM_ASSERT(solid.GetDx() == 2.);
  VECGEOM_ASSERT(solid.GetDy() == 3.);
  VECGEOM_ASSERT(solid.GetDz() == 4.);
  VECGEOM_ASSERT(solid.GetZBottomCut() == -4.);
  VECGEOM_ASSERT(solid.GetZTopCut() == 3.5);

  solid.SetSemiAxes(a, b, c);
  solid.SetZCuts(zbottom, ztop);
  VECGEOM_ASSERT(solid.GetDx() == a);
  VECGEOM_ASSERT(solid.GetDy() == b);
  VECGEOM_ASSERT(solid.GetDz() == c);
  VECGEOM_ASSERT(solid.GetZBottomCut() == zbottom);
  VECGEOM_ASSERT(solid.GetZTopCut() == ztop);

  std::cout << "=== Check Print()" << std::endl;
  solid.Print();
  std::cout << "Ellipsoid (" << a << ", " << b << ", " << c << ", " << zbottom << ", " << ztop << ")" << std::endl;

  // Check Surface area
  int Npoints = 1000000;
  std::cout << "=== Check SurfaceArea()" << std::endl;

  // check sphere
  solid.SetSemiAxes(5., 5., 5.);
  solid.SetZCuts(0., 0.);
  Precision area      = solid.SurfaceArea();
  Precision areaMath  = 4. * vecgeom::kPi * 25.;
  Precision areaCheck = solid.GetUnplacedVolume()->EstimateSurfaceArea(Npoints);
  std::cout << " sphere(5) = " << area << "   exact = " << areaMath << "   mc_estimated = " << areaCheck << " ("
            << Npoints / 1000000. << " million points)" << std::endl;
  VECGEOM_ASSERT(std::abs(area - areaMath) < 0.01 * area);

  // check prolate spheroid
  solid.SetSemiAxes(3., 3., 5.);
  solid.SetZCuts(0., 0.);
  area        = solid.SurfaceArea();
  Precision e = 4. / 5.;
  areaMath    = vecgeom::kTwoPi * 3. * (3. + 5. * std::asin(e) / e);
  areaCheck   = solid.GetUnplacedVolume()->EstimateSurfaceArea(Npoints);
  std::cout << " spheroid(3,3,5) = " << area << "   exact = " << areaMath << "   mc_estimated = " << areaCheck << " ("
            << Npoints / 1000000. << " million points)" << std::endl;
  VECGEOM_ASSERT(std::abs(area - areaMath) < 0.01 * area);

  // check oblate spheroid
  solid.SetSemiAxes(5., 5., 3.);
  solid.SetZCuts(0., 0.);
  area      = solid.SurfaceArea();
  areaMath  = vecgeom::kTwoPi * 25. + vecgeom::kPi * 9. * std::log((1. + e) / (1 - e)) / e;
  areaCheck = solid.GetUnplacedVolume()->EstimateSurfaceArea(Npoints);
  std::cout << " spheroid(5,5,3) = " << area << "   exact = " << areaMath << "   mc_estimated = " << areaCheck << " ("
            << Npoints / 1000000. << " million points)" << std::endl;
  VECGEOM_ASSERT(std::abs(area - areaMath) < 0.01 * area);

  // check ellipsoid under test
  solid.SetSemiAxes(a, b, c);
  solid.SetZCuts(zbottom, ztop);
  area      = solid.SurfaceArea();
  areaCheck = solid.GetUnplacedVolume()->EstimateSurfaceArea(Npoints);
  std::cout << " ellipsoid(3,4,5, -4.5,3.5) = " << area << "   mc_estimated = " << areaCheck << " ("
            << Npoints / 1000000. << " million points)" << std::endl;
  VECGEOM_ASSERT(std::abs(area - areaCheck) < 0.01 * area);

  // Check Cubic volume
  std::cout << "=== Check Capacity()" << std::endl;
  solid.SetSemiAxes(a, b, c);
  solid.SetZCuts(zbottom, ztop);
  Precision vol      = solid.Capacity();
  Precision volCheck = solid.GetUnplacedVolume()->EstimateCapacity(Npoints);
  std::cout << " volume = " << vol << "   mc_estimated = " << volCheck << " (" << Npoints / 1000000.
            << " million points)" << std::endl;
  VECGEOM_ASSERT(std::abs(vol - volCheck) < 0.01 * vol);

  // Check Extent
  std::cout << "=== Check Extent()" << std::endl;
  Vec_t minCheck(kInfLength, kInfLength, kInfLength);
  Vec_t maxCheck(-kInfLength, -kInfLength, -kInfLength);
  for (int i = 0; i < Npoints; ++i) {
    Vec_t p = solid.GetUnplacedVolume()->SamplePointOnSurface();
    minCheck.Set(std::min(p.x(), minCheck.x()), std::min(p.y(), minCheck.y()), std::min(p.z(), minCheck.z()));
    maxCheck.Set(std::max(p.x(), maxCheck.x()), std::max(p.y(), maxCheck.y()), std::max(p.z(), maxCheck.z()));
  }
  Vec_t minExtent, maxExtent;
  solid.Extent(minExtent, maxExtent);
  std::cout << " calculated:    min = " << minExtent << " max = " << maxExtent << std::endl;
  std::cout << " mc_estimated:  min = " << minCheck << " max = " << maxCheck << " (" << Npoints / 1000000.
            << " million points)" << std::endl;

  VECGEOM_ASSERT(std::abs(minExtent.x() - minCheck.x()) < 0.001 * std::abs(minExtent.x()));
  VECGEOM_ASSERT(std::abs(minExtent.y() - minCheck.y()) < 0.001 * std::abs(minExtent.y()));
  VECGEOM_ASSERT(minExtent.z() == minCheck.z());
  VECGEOM_ASSERT(std::abs(maxExtent.x() - maxCheck.x()) < 0.001 * std::abs(maxExtent.x()));
  VECGEOM_ASSERT(std::abs(maxExtent.y() - maxCheck.y()) < 0.001 * std::abs(maxExtent.y()));
  VECGEOM_ASSERT(maxExtent.z() == maxCheck.z());

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check Inside()
  //
  std::cout << "=== Check Inside()" << std::endl;
  solid.SetSemiAxes(a, b, c);
  solid.SetZCuts(zbottom, ztop);
  int NZ         = 30;
  int NPHI       = 30;
  Precision DZ   = 2. * c / NZ;
  Precision DPHI = kTwoPi / NPHI;
  for (int iz = 0; iz < NZ; ++iz) {
    Precision z = -c + iz * DZ;
    for (int iphi = 0; iphi < NPHI; ++iphi) {
      Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
      Precision phi = iphi * DPHI;
      Precision rho = std::sqrt((1. + z / c) * (1. - z / c));
      Precision px  = rho * std::cos(phi) * a + eps;
      Precision py  = rho * std::sin(phi) * b + eps;
      Precision pz  = z + eps;
      if (z < zbottom) pz = zbottom;
      if (z > ztop) pz = ztop;
      Vec_t p(px, py, pz);
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kSurface);
      VECGEOM_ASSERT(solid.Inside(p * 0.999) == vecgeom::kInside);
      VECGEOM_ASSERT(solid.Inside(p * 1.001) == vecgeom::kOutside);
    }
  }
  // Probe 0.5 and 2 kTolerance from the surface: exactly kTolerance is the band edge, decided by rounding.
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., zbottom)) == vecgeom::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., zbottom - 2. * kTolerance)) == vecgeom::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., zbottom + 2. * kTolerance)) == vecgeom::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., ztop)) == vecgeom::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., ztop - 2. * kTolerance)) == vecgeom::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., ztop + 2. * kTolerance)) == vecgeom::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., 0.)) == vecgeom::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., -c)) == vecgeom::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., 0., +c)) == vecgeom::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(-a, 0., 0.)) == vecgeom::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(-a - 0.5 * kTolerance, 0., 0.)) == vecgeom::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(-a - 2. * kTolerance, 0., 0.)) == vecgeom::kOutside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(-a + 2. * kTolerance, 0., 0.)) == vecgeom::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., b, 0.)) == vecgeom::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., b + 0.5 * kTolerance, 0.)) == vecgeom::kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., b - 2. * kTolerance, 0.)) == vecgeom::kInside);
  VECGEOM_ASSERT(solid.Inside(Vec_t(0., b + 2. * kTolerance, 0.)) == vecgeom::kOutside);

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check Normal()
  //
  std::cout << "=== Check Normal()" << std::endl;
  solid.SetSemiAxes(a, b, c);
  solid.SetZCuts(zbottom, ztop);
  Vec_t normal(0.);
  bool valid;

  // Check normals on lateral surface
  NZ   = 30;
  NPHI = 30;
  DZ   = (ztop - zbottom) / NZ;
  DPHI = kTwoPi / NPHI;
  for (int iz = 1; iz < NZ - 1; ++iz) {
    Precision z = zbottom + iz * DZ;
    for (int iphi = 0; iphi < NPHI; ++iphi) {
      Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
      Precision phi = iphi * DPHI;
      Precision rho = std::sqrt((1. + z / c) * (1. - z / c));
      Precision px  = rho * std::cos(phi) * a + eps;
      Precision py  = rho * std::sin(phi) * b + eps;
      Precision pz  = z + eps;
      valid         = solid.Normal(Vec_t(px, py, pz), normal);
      VECGEOM_ASSERT(valid);
      VECGEOM_ASSERT(NearEstimate(normal, EstimateNormal(a, b, c, pz, phi)));
    }
  }

  // Check normals at zbottom edge
  for (int iphi = 0; iphi < NPHI; ++iphi) {
    Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
    Precision phi = iphi * DPHI;
    Precision rho = std::sqrt((1. + zbottom / c) * (1. - zbottom / c));
    Precision px  = rho * std::cos(phi) * a + eps;
    Precision py  = rho * std::sin(phi) * b + eps;
    Precision pz  = zbottom + eps;
    valid         = solid.Normal(Vec_t(px, py, pz), normal);
    VECGEOM_ASSERT(valid);
    VECGEOM_ASSERT(NearEstimate(normal, (EstimateNormal(a, b, c, pz, phi) + Vec_t(0., 0., -1.)).Unit()));
  }

  // Check normals at ztop edge
  for (int iphi = 0; iphi < NPHI; ++iphi) {
    Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
    Precision phi = iphi * DPHI;
    Precision rho = std::sqrt((1. + ztop / c) * (1. - ztop / c));
    Precision px  = rho * std::cos(phi) * a + eps;
    Precision py  = rho * std::sin(phi) * b + eps;
    Precision pz  = ztop + eps;
    valid         = solid.Normal(Vec_t(px, py, pz), normal);
    VECGEOM_ASSERT(valid);
    VECGEOM_ASSERT(NearEstimate(normal, (EstimateNormal(a, b, c, pz, phi) + Vec_t(0., 0., 1.)).Unit()));
  }

  // Check normals on zbottom cut
  VECGEOM_ASSERT(solid.Normal(Vec_t(0., 0., zbottom), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(0.5, 0., zbottom), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(0, -0.5, zbottom), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(-0.5, 0.5, zbottom), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(-0.6, -0.6, zbottom), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));

  // Check normals on ztop cut
  VECGEOM_ASSERT(solid.Normal(Vec_t(0., 0., ztop), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(0.5, 0., ztop), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(0, -0.5, ztop), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(-0.5, 0.5, ztop), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));
  VECGEOM_ASSERT(solid.Normal(Vec_t(-0.6, -0.6, ztop), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));

  // Check points not on surface
  VECGEOM_ASSERT(!solid.Normal(Vec_t(0., 0., 0.), normal));
  VECGEOM_ASSERT(normal.Mag() == 1.);

  VECGEOM_ASSERT(!solid.Normal(Vec_t(0., 0., zbottom + 1.), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));
  VECGEOM_ASSERT(!solid.Normal(Vec_t(0.1, 0.1, zbottom + 1.), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., -1.));

  VECGEOM_ASSERT(!solid.Normal(Vec_t(0., 0., ztop - 1.), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));
  VECGEOM_ASSERT(!solid.Normal(Vec_t(-0.2, -0.3, ztop - 1.), normal));
  VECGEOM_ASSERT(normal == Vec_t(0., 0., 1.));

  for (int iz = 1; iz < NZ - 1; ++iz) {
    Precision z = zbottom + iz * DZ;
    for (int iphi = 0; iphi < NPHI; ++iphi) {
      Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
      Precision phi = iphi * DPHI;
      Precision rho = std::sqrt((1. + z / c) * (1. - z / c));
      Precision px  = rho * std::cos(phi) * a + eps;
      Precision py  = rho * std::sin(phi) * b + eps;
      Precision pz  = z + eps;
      valid         = solid.Normal(Vec_t(px, py, pz) * 1.2, normal);
      VECGEOM_ASSERT(!valid);
      VECGEOM_ASSERT(NearEstimate(normal, EstimateNormal(a, b, c, pz, phi)));
      valid = solid.Normal(Vec_t(px, py, pz) * 0.8, normal);
      VECGEOM_ASSERT(!valid);
      VECGEOM_ASSERT(NearEstimate(normal, EstimateNormal(a, b, c, pz, phi)));
    }
  }

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check SafetyToIn()
  //
  std::cout << "=== Check SafetyToIn()" << std::endl;
  solid.SetSemiAxes(a = 3, b = 4, c = 5);
  solid.SetZCuts(zbottom = -4.5, ztop = 3.5);

  // Check consistence with the convention
  NZ   = 30;
  NPHI = 30;
  DZ   = 2. * c / NZ;
  DPHI = kTwoPi / NPHI;
  for (int iz = 0; iz < NZ; ++iz) {
    Precision z = -c + iz * DZ;
    for (int iphi = 0; iphi < NPHI; ++iphi) {
      Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
      Precision phi = iphi * DPHI;
      Precision rho = std::sqrt((1. + z / c) * (1. - z / c));
      Precision px  = rho * std::cos(phi) * a + eps;
      Precision py  = rho * std::sin(phi) * b + eps;
      Precision pz  = z + eps;
      if (z < zbottom) pz = zbottom;
      if (z > ztop) pz = ztop;
      Vec_t p(px, py, pz);
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kSurface);
      VECGEOM_ASSERT(solid.SafetyToIn(p) == 0.);
      p = Vec_t(px, py, pz) * 2.;
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kOutside);
      VECGEOM_ASSERT(solid.SafetyToIn(p) > 0.);
      p = Vec_t(px, py, pz) * 0.5;
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kInside);
      VECGEOM_ASSERT(solid.SafetyToIn(p) < 0.);
    }
  }

  // Check particular points to verify that the algorithm works as expected
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(+10, 0, 0)) == 10. - a);
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(-10, 0, 0)) == 10. - a);
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(0, +10, 0)) == 10. - b);
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(0, -10, 0)) == 10. - b);
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(0, 0, +10)) == 10. - ztop);
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(0, 0, -10)) == 10. + zbottom);
  VECGEOM_ASSERT(solid.SafetyToIn(Vec_t(a, b, ztop)) > 0.);
  VECGEOM_ASSERT(ApproxEqual<Precision>(solid.SafetyToIn(Vec_t(a, b, c)), (std::sqrt(3.) - 1.) * a));

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check SafetyToOut()
  //
  std::cout << "=== Check SafetyToOut()" << std::endl;
  solid.SetSemiAxes(a = 3, b = 4, c = 5);
  solid.SetZCuts(zbottom = -4.5, ztop = 3.5);

  // Check consistence with the convention
  NZ   = 30;
  NPHI = 30;
  DZ   = 2. * c / NZ;
  DPHI = kTwoPi / NPHI;
  for (int iz = 0; iz < NZ; ++iz) {
    Precision z = -c + iz * DZ;
    for (int iphi = 0; iphi < NPHI; ++iphi) {
      Precision eps = 0.5 * kHalfTolerance * (2. * RNG::Instance().uniform() - 1.);
      Precision phi = iphi * DPHI;
      Precision rho = std::sqrt((1. + z / c) * (1. - z / c));
      Precision px  = rho * std::cos(phi) * a + eps;
      Precision py  = rho * std::sin(phi) * b + eps;
      Precision pz  = z + eps;
      if (z < zbottom) pz = zbottom;
      if (z > ztop) pz = ztop;
      Vec_t p(px, py, pz);
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kSurface);
      VECGEOM_ASSERT(solid.SafetyToOut(p) == 0.);
      p = Vec_t(px, py, pz) * 2.;
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kOutside);
      VECGEOM_ASSERT(solid.SafetyToOut(p) < 0.);
      p = Vec_t(px, py, pz) * 0.5;
      VECGEOM_ASSERT(solid.Inside(p) == vecgeom::kInside);
      VECGEOM_ASSERT(solid.SafetyToOut(p) > 0.);
    }
  }

  // Check particular points to verify that the algorithm works as expected
  VECGEOM_ASSERT(solid.SafetyToOut(Vec_t(0, 0, 0)) == a);
  VECGEOM_ASSERT(solid.SafetyToOut(Vec_t(0, 0, 2.5)) == ztop - 2.5);

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check DistanceToIn()
  //
  std::cout << "=== Check DistanceToIn()" << std::endl;
  solid.SetSemiAxes(a = 3, b = 4, c = 5);
  solid.SetZCuts(zbottom = -4.5, ztop = 3.5);
  Precision sctop = std::sqrt((c - ztop) * (2. - c + ztop));
  Precision scbot = std::sqrt((c + zbottom) * (2. - c - zbottom));
  Precision del   = kTolerance / 3.;

  // set coordinates for points in grid
  static const int np = 11;

  Precision xxx[np] = {-a - 1, -a - del, -a, -a + del, -1, 0, 1, a - del, a, a + del, a + 1};
  Precision yyy[np] = {-b - 1, -b - del, -b, -b + del, -1, 0, 1, b - del, b, b + del, b + 1};
  Precision zzz[np] = {-4.5 - 1, -4.5f - del, -4.5, -4.5f + del, -1, 0, 1, 3.5f - del, 3.5, 3.5f + del, 3.5 + 1};

  // check directions parallel to +Z
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToIn(p, Vec_t(0, 0, 1));
        // Check inside points ("wrong" side)
        if (solid.Inside(p) == vecgeom::kInside) VECGEOM_ASSERT(dist < 0);
        // Check points on surface
        if (solid.Inside(p) == vecgeom::kSurface) {
          if (p.z() > zbottom + 1) {
            VECGEOM_ASSERT(dist == kInfLength);
          } else {
            VECGEOM_ASSERT(ApproxEqual<Precision>(dist, zbottom - p.z()));
          }
        }
        // Check outside points
        if (solid.Inside(p) == vecgeom::kOutside) {
          if (p.z() >= 0 || (p.x() * p.x() / (a * a) + p.y() * p.y() / (b * b)) >= 1.) {
            VECGEOM_ASSERT(dist == kInfLength);
          } else {
            if (p.x() * p.x() / (a * a * scbot * scbot) + p.y() * p.y() / (b * b * scbot * scbot) <= 1.) {
              VECGEOM_ASSERT(ApproxEqual<Precision>(dist, zbottom - p.z()));
            } else {
              Precision z = c * std::sqrt(1. - p.x() * p.x() / (a * a) - p.y() * p.y() / (b * b));
              VECGEOM_ASSERT(ApproxEqual<Precision>(dist, -z - p.z()));
            }
          }
        }
      }
    }
  }

  // check directions parallel to -Z
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToIn(p, Vec_t(0, 0, -1));
        // Check inside points ("wrong" side)
        if (solid.Inside(p) == vecgeom::kInside) VECGEOM_ASSERT(dist < 0);
        // Check points on surface
        if (solid.Inside(p) == vecgeom::kSurface) {
          if (p.z() < ztop - 1) {
            VECGEOM_ASSERT(dist == kInfLength);
          } else {
            VECGEOM_ASSERT(ApproxEqual<Precision>(dist, p.z() - ztop));
          }
        }
        // Check outside points
        if (solid.Inside(p) == vecgeom::kOutside) {
          if (p.z() <= 0 || (p.x() * p.x() / (a * a) + p.y() * p.y() / (b * b)) >= 1.) {
            VECGEOM_ASSERT(dist == kInfLength);
          } else {
            if (p.x() * p.x() / (a * a * sctop * sctop) + p.y() * p.y() / (b * b * sctop * sctop) <= 1.) {
              VECGEOM_ASSERT(ApproxEqual<Precision>(dist, p.z() - ztop));
            } else {
              Precision z = c * std::sqrt(1. - p.x() * p.x() / (a * a) - p.y() * p.y() / (b * b));
              VECGEOM_ASSERT(ApproxEqual<Precision>(dist, p.z() - z));
            }
          }
        }
      }
    }
  }

  // check directions parallel to +Y
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToIn(p, Vec_t(0, 1, 0));
        if (solid.Inside(p) == vecgeom::kInside) {
          VECGEOM_ASSERT(dist < 0);
        } else {
          if (p.y() >= 0 || p.z() < zbottom + kHalfTolerance || p.z() > ztop - kHalfTolerance ||
              (p.x() * p.x() / (a * a) + p.z() * p.z() / (c * c)) >= 1.) {
            VECGEOM_ASSERT(dist == kInfLength);
          } else {
            Precision y = b * std::sqrt(1. - p.x() * p.x() / (a * a) - p.z() * p.z() / (c * c));
            VECGEOM_ASSERT(ApproxEqual<Precision>(dist, -y - p.y()));
          }
        }
      }
    }
  }

  // check directions parallel to -X
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToIn(p, Vec_t(-1, 0, 0));
        if (solid.Inside(p) == vecgeom::kInside) {
          VECGEOM_ASSERT(dist < 0);
        } else {
          if (p.x() <= 0 || p.z() < zbottom + kHalfTolerance || p.z() > ztop - kHalfTolerance ||
              (p.y() * p.y() / (b * b) + p.z() * p.z() / (c * c)) >= 1.) {
            VECGEOM_ASSERT(dist == kInfLength);
          } else {
            Precision x = a * std::sqrt(1. - p.y() * p.y() / (b * b) - p.z() * p.z() / (c * c));
            VECGEOM_ASSERT(ApproxEqual<Precision>(dist, p.x() - x));
          }
        }
      }
    }
  }

  // check far points
  Precision Kfar = 1.e+5;
  int nz         = 40;
  int nphi       = 36;
  for (int iz = 0; iz < nz + 1; ++iz) {
    for (int iphi = 0; iphi < nphi; ++iphi) {
      Precision z   = -1. + iz * (2. / nz);
      Precision phi = iphi * (kTwoPi / nphi);
      Precision rho = std::sqrt(1. - z * z);
      Precision x   = rho * std::cos(phi);
      Precision y   = rho * std::sin(phi);
      if (z < zbottom / c) {
        x = a * x * zbottom / (c * z);
        y = b * y * zbottom / (c * z);
        z = zbottom;
      } else if (z > ztop / c) {
        x = a * x * ztop / (c * z);
        y = b * y * ztop / (c * z);
        z = ztop;
      } else {
        x *= a;
        y *= b;
        z *= c;
      }
      Vec_t p(x, y, z);
      Vec_t v        = -p.Unit();
      Precision dist = solid.DistanceToIn(Kfar * p, v);
      VECGEOM_ASSERT(std::abs(dist - (Kfar - 1.) * p.Mag()) < kHalfTolerance);
    }
  }

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check DistanceToOut()
  //
  std::cout << "=== Check DistanceToOut()" << std::endl;
  solid.SetSemiAxes(a = 3, b = 4, c = 5);
  solid.SetZCuts(zbottom = -4.5, ztop = 3.5);

  // check directions parallel to +Z
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToOut(p, Vec_t(0, 0, 1));
        // Check if point is outside ("wrong" side)
        if (solid.Inside(p) == vecgeom::kOutside) {
          VECGEOM_ASSERT(dist < 0);
        } else {
          if ((p.x() * p.x() / (a * a) + p.y() * p.y() / (b * b)) >= 1.) {
            VECGEOM_ASSERT(dist == 0.);
          } else if (solid.Inside(Vec_t(p.x(), p.y(), ztop)) == vecgeom::kSurface) {
            VECGEOM_ASSERT(std::abs(dist - std::max(Precision(0.), ztop - p.z())) < 0.01 * kHalfTolerance);
          } else {
            Precision z = c * std::sqrt(1. - p.x() * p.x() / (a * a) - p.y() * p.y() / (b * b));
            VECGEOM_ASSERT(std::abs(dist - std::max(Precision(0.), z - p.z())) < 0.01 * kHalfTolerance);
          }
        }
      }
    }
  }

  // check directions parallel to -Z
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToOut(p, Vec_t(0, 0, -1));
        // Check if point is outside ("wrong" side)
        if (solid.Inside(p) == vecgeom::kOutside) {
          VECGEOM_ASSERT(dist < 0);
        } else {
          if ((p.x() * p.x() / (a * a) + p.y() * p.y() / (b * b)) >= 1.) {
            VECGEOM_ASSERT(dist == 0.);
          } else if (solid.Inside(Vec_t(p.x(), p.y(), zbottom)) == vecgeom::kSurface) {
            VECGEOM_ASSERT(std::abs(dist - std::max(Precision(0.), p.z() - zbottom)) < 0.01 * kHalfTolerance);
          } else {
            Precision z = c * std::sqrt(1. - p.x() * p.x() / (a * a) - p.y() * p.y() / (b * b));
            VECGEOM_ASSERT(std::abs(dist - std::max(Precision(0.), p.z() + z)) < 0.01 * kHalfTolerance);
          }
        }
      }
    }
  }

  // check directions parallel to -Y
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToOut(p, Vec_t(0, -1, 0));
        // Check if point is outside ("wrong" side)
        if (solid.Inside(p) == vecgeom::kOutside) {
          VECGEOM_ASSERT(dist < 0);
        } else {
          if ((p.x() * p.x() / (a * a) + p.z() * p.z() / (c * c)) >= 1.) {
            VECGEOM_ASSERT(dist == 0.);
          } else {
            Precision y = b * std::sqrt(1. - p.x() * p.x() / (a * a) - p.z() * p.z() / (c * c));
            VECGEOM_ASSERT(std::abs(dist - std::max(Precision(0.), p.y() + y)) < 0.01 * kHalfTolerance);
          }
        }
      }
    }
  }

  // check directions parallel to +X
  for (int ix = 0; ix < np; ++ix) {
    for (int iy = 0; iy < np; ++iy) {
      for (int iz = 0; iz < np; ++iz) {
        Vec_t p(xxx[ix], yyy[iy], zzz[iz]);
        Precision dist = solid.DistanceToOut(p, Vec_t(1, 0, 0));
        // Check if point is outside ("wrong" side)
        if (solid.Inside(p) == vecgeom::kOutside) {
          VECGEOM_ASSERT(dist < 0);
        } else {
          if ((p.y() * p.y() / (b * b) + p.z() * p.z() / (c * c)) >= 1.) {
            VECGEOM_ASSERT(dist == 0.);
          } else {
            Precision x = a * std::sqrt(1. - p.y() * p.y() / (b * b) - p.z() * p.z() / (c * c));
            VECGEOM_ASSERT(std::abs(dist - std::max(Precision(0.), x - p.x())) < 0.01 * kHalfTolerance);
          }
        }
      }
    }
  }

  ///////////////////////////////////////////////////////////////////////////////
  //
  // Check SamplePointOnSurface()
  //
  std::cout << "=== Check SamplePointOnSurface()" << std::endl;
  solid.SetSemiAxes(a = 3, b = 4, c = 5);
  solid.SetZCuts(zbottom = -4.5, ztop = 3.5);
  area            = solid.SurfaceArea();
  Precision hbot  = 1. + zbottom / c;
  Precision htop  = 1. - ztop / c;
  Precision szneg = kPi * a * b * hbot * (2. - hbot);
  Precision szpos = kPi * a * b * htop * (2. - htop);
  Precision sside = area - szneg - szpos;

  Stopwatch timer;
  timer.Start();
  int nzneg = 0, nzpos = 0, nside = 0, nfactor = 100000, ntot = area * nfactor;
  for (int i = 0; i < ntot; i++) {
    Vec_t rndPoint = solid.GetUnplacedVolume()->SamplePointOnSurface();
    VECGEOM_ASSERT(solid.Inside(rndPoint) == vecgeom::kSurface);
    if (rndPoint.z() == zbottom)
      ++nzneg;
    else if (rndPoint.z() == ztop)
      ++nzpos;
    else
      ++nside;
  }
  timer.Stop();
  std::cout << "szneg,sside,szpos = " << szneg << ", \t" << sside << ", \t" << szpos << std::endl;
  std::cout << "nzneg,nside,nzpos = " << nzneg << ", \t" << nside << ", \t" << nzpos << std::endl;
  VECGEOM_ASSERT(std::abs(nzneg - szneg * nfactor) < 2. * std::sqrt(ntot));
  VECGEOM_ASSERT(std::abs(nside - sside * nfactor) < 2. * std::sqrt(ntot));
  VECGEOM_ASSERT(std::abs(nzpos - szpos * nfactor) < 2. * std::sqrt(ntot));
  std::cout << "Time : " << timer.Elapsed() << " sec   " << ntot / 1000000. << " million points" << std::endl;
  std::cout << "Time per million points : " << timer.Elapsed() * 1000000. / ntot << " sec" << std::endl;

  return true;
}

int main(int argc, char *argv[])
{
  for (Precision scale : {.1, 1., 100.}) {
    for (Precision aspect : {1., 10., 100.}) {
      const Precision a = 3. * scale, b = 4. * scale * aspect, c = 5. * scale;
      SimpleEllipsoid band("band", a, b, c, -.8 * c, .6 * c);
      for (Precision height : {-.4, 0., .4}) {
        const Precision rho = std::sqrt(1. - height * height);
        for (int i = 0; i < 16; ++i) {
          const Precision phi = i * kTwoPi / 16.;
          const Vector3D<Precision> p(a * rho * std::cos(phi), b * rho * std::sin(phi), c * height);
          test::CheckEllipticalSurfaceBand(
              band, p, Vector3D<Precision>(p.x() / (a * a), p.y() / (b * b), p.z() / (c * c)).Unit());
        }
      }
      test::CheckEllipticalSurfaceBand(band, Vector3D<Precision>(0., 0., -.8 * c), Vector3D<Precision>(0., 0., -1.));
      test::CheckEllipticalSurfaceBand(band, Vector3D<Precision>(0., 0., .6 * c), Vector3D<Precision>(0., 0., 1.));
    }
  }
  VECGEOM_ASSERT(TestEllipsoidOffBandExit<vecgeom::SimpleEllipsoid>());
  VECGEOM_ASSERT(TestEllipsoid<vecgeom::SimpleEllipsoid>());
  std::cout << "VecGeom Ellipsoid passed\n";

  return 0;
}
