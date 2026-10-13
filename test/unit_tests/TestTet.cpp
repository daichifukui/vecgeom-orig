// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// Unit test for Tetrahedron
/// @file test/unit_tests/TestTet.cpp
/// @author Evgueni Tcherniaev

// ensure asserts are compiled in
#undef NDEBUG
#include "VecGeomTest/SurfaceBandTest.h"
#include "VecGeom/base/FpeEnable.h"

#include <iomanip>
#include <assert.h>
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Tet.h"
#include "ApproxEqual.h"

#include <cmath>

using vecgeom::Precision;
bool testvecgeom = false;

template <class Tet_t, class Vec_t = vecgeom::Vector3D<Precision>>
bool TestTet()
{
  // int verbose = 0;

  Vec_t p0(0., 0., 2.), p1(0., 0., 0.), p2(2., 0., 0.), p3(0., 2., 0.);
  Tet_t tet("TestTet", p0, p1, p2, p3);

  // Check surface area and volume
  //
  std::cout << "=== Check Getters, SurfaceArea(), Capacity(), Extent()" << std::endl;

  Vec_t v0, v1, v2, v3;
  tet.GetVertices(v0, v1, v2, v3);
  VECGEOM_ASSERT(v0 == p0);
  VECGEOM_ASSERT(v1 == p1);
  VECGEOM_ASSERT(v2 == p2);
  VECGEOM_ASSERT(v3 == p3);

  Precision sqrt2 = std::sqrt(2.), sqrt3 = std::sqrt(3.);
  Precision sx = 2., sy = 2., sz = 2., sxyz = 2. * sqrt3;
  Precision area = tet.SurfaceArea();
  std::cout << "Area : " << area << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(area, sx + sy + sz + sxyz));

  Precision vol = tet.Capacity();
  std::cout << "Volume : " << vol << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, 4. / 3.));

  Vec_t bmin, bmax;
  Vec_t minBBox, maxBBox;
  tet.Extent(bmin, bmax);
  tet.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  std::cout << "Extent : " << bmin << ", " << bmax << std::endl;
  VECGEOM_ASSERT(bmin == Vec_t(0., 0., 0.));
  VECGEOM_ASSERT(bmax == Vec_t(2., 2., 2.));
  VECGEOM_ASSERT(ApproxEqual(bmin, minBBox));
  VECGEOM_ASSERT(ApproxEqual(bmax, maxBBox));

  // Check Inside()
  //
  std::cout << "=== Check Inside()" << std::endl;
  Precision kin  = 0.99;
  Precision kout = 1.01;

  Vec_t pc = (p0 + p1 + p2 + p3) / 4.; // center of tetrahedron

  Vec_t pf0 = (p0 + p1 + p2) / 3.; // centers of faces
  Vec_t pf1 = (p1 + p2 + p3) / 3.;
  Vec_t pf2 = (p2 + p3 + p0) / 3.;
  Vec_t pf3 = (p3 + p0 + p1) / 3.;

  Vec_t pe01 = (p0 + p1) / 2.; // centers of edges
  Vec_t pe02 = (p0 + p2) / 2.;
  Vec_t pe03 = (p0 + p3) / 2.;
  Vec_t pe12 = (p1 + p2) / 2.;
  Vec_t pe13 = (p1 + p3) / 2.;
  Vec_t pe23 = (p2 + p3) / 2.;

  VECGEOM_ASSERT(tet.Inside(p0) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(p1) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(p2) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(p3) == vecgeom::kSurface);

  VECGEOM_ASSERT(tet.Inside(pf0) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pf1) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pf2) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pf3) == vecgeom::kSurface);

  VECGEOM_ASSERT(tet.Inside(pe01) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pe02) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pe03) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pe12) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pe13) == vecgeom::kSurface);
  VECGEOM_ASSERT(tet.Inside(pe23) == vecgeom::kSurface);

  VECGEOM_ASSERT(tet.Inside(pc) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (p0 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (p0 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (p1 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (p2 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (p3 - pc) * kin) == vecgeom::kInside);

  VECGEOM_ASSERT(tet.Inside(pc + (pf0 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pf1 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pf2 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pf3 - pc) * kin) == vecgeom::kInside);

  VECGEOM_ASSERT(tet.Inside(pc + (pe01 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe02 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe03 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe12 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe13 - pc) * kin) == vecgeom::kInside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe23 - pc) * kin) == vecgeom::kInside);

  VECGEOM_ASSERT(tet.Inside(pc + (p0 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (p0 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (p1 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (p2 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (p3 - pc) * kout) == vecgeom::kOutside);

  VECGEOM_ASSERT(tet.Inside(pc + (pf0 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pf1 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pf2 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pf3 - pc) * kout) == vecgeom::kOutside);

  VECGEOM_ASSERT(tet.Inside(pc + (pe01 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe02 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe03 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe12 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe13 - pc) * kout) == vecgeom::kOutside);
  VECGEOM_ASSERT(tet.Inside(pc + (pe23 - pc) * kout) == vecgeom::kOutside);

  // Check Normal()
  //
  std::cout << "=== Check Normal()" << std::endl;
  Vec_t norm;
  bool validity = false;
  validity      = tet.Normal(pf0, norm);
  VECGEOM_ASSERT(norm == Vec_t(0., -1., 0.) && validity);
  validity = tet.Normal(pf1, norm);
  VECGEOM_ASSERT(norm == Vec_t(0., 0., -1.) && validity);
  validity = tet.Normal(pf2, norm);
  VECGEOM_ASSERT(norm == Vec_t(1., 1., 1.) / sqrt3 && validity);
  validity = tet.Normal(pf3, norm);
  VECGEOM_ASSERT(norm == Vec_t(-1., 0., 0.) && validity);

  validity = tet.Normal(pe01, norm);
  VECGEOM_ASSERT(norm == Vec_t(-1., -1., 0.) / sqrt2 && validity);
  validity = tet.Normal(pe12, norm);
  VECGEOM_ASSERT(norm == Vec_t(0., -1., -1.) / sqrt2 && validity);
  validity = tet.Normal(pe13, norm);
  VECGEOM_ASSERT(norm == Vec_t(-1., 0., -1.) / sqrt2 && validity);
  validity = tet.Normal(p1, norm);
  VECGEOM_ASSERT(norm == Vec_t(-1., -1., -1.) / sqrt3 && validity);

  // Check ApproxSurfaceNormal()
  //
  std::cout << "=== Check ApproxSurfaceNormal()" << std::endl;
  validity = true;
  validity = tet.Normal(pf0 + Vec_t(0., -1., 0.), norm);
  VECGEOM_ASSERT(norm == Vec_t(0., -1., 0.) && !validity);
  validity = tet.Normal(pf1 + Vec_t(0., 0., -1.), norm);
  VECGEOM_ASSERT(norm == Vec_t(0., 0., -1.) && !validity);
  validity = tet.Normal(pf2 + Vec_t(1., 1., 1.), norm);
  VECGEOM_ASSERT(norm == Vec_t(1., 1., 1.) / sqrt3 && !validity);
  validity = tet.Normal(pf3 + Vec_t(-1., 0., 0.), norm);
  VECGEOM_ASSERT(norm == Vec_t(-1., 0., 0.) && !validity);

  validity = tet.Normal(pf0 + Vec_t(.0, .1, .0), norm);
  VECGEOM_ASSERT(norm == Vec_t(0., -1., 0.) && !validity);
  validity = tet.Normal(pf1 + Vec_t(.0, .0, .1), norm);
  VECGEOM_ASSERT(norm == Vec_t(0., 0., -1.) && !validity);
  validity = tet.Normal(pf2 + Vec_t(-.1, -.1, -.1), norm);
  VECGEOM_ASSERT(norm == Vec_t(1., 1., 1.) / sqrt3 && !validity);
  validity = tet.Normal(pf3 + Vec_t(.1, .0, .0), norm);
  VECGEOM_ASSERT(norm == Vec_t(-1., 0., 0.) && !validity);

  // Check SafetyToIn()
  //
  std::cout << "=== Check SafetyToIn()" << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf0 + Vec_t(0., -1., 0.)), 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf1 + Vec_t(0., 0., -1.)), 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf2 + Vec_t(1., 1., 1.) / sqrt3), 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf3 + Vec_t(-1., 0., 0.)), 1.));

  VECGEOM_ASSERT(tet.SafetyToIn(pf0) == 0.);
  VECGEOM_ASSERT(tet.SafetyToIn(pf1) == 0.);
  VECGEOM_ASSERT(tet.SafetyToIn(pf2) == 0.);
  VECGEOM_ASSERT(tet.SafetyToIn(pf3) == 0.);

  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf0 + Vec_t(.0, .1, .0)), -0.1));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf1 + Vec_t(.0, .0, .1)), -0.1));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf2 + Vec_t(-.1, -.1, -.1) / sqrt3), -0.1));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToIn(pf3 + Vec_t(.1, .0, .0)), -0.1));

  // Check SafetyToOut()
  //
  std::cout << "=== Check SafetyToOut()" << std::endl;
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf0 + Vec_t(0., -1., 0.)), -1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf1 + Vec_t(0., 0., -1.)), -1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf2 + Vec_t(1., 1., 1.) / sqrt3), -1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf3 + Vec_t(-1., 0., 0.)), -1.));

  VECGEOM_ASSERT(tet.SafetyToOut(pf0) == 0.);
  VECGEOM_ASSERT(tet.SafetyToOut(pf1) == 0.);
  VECGEOM_ASSERT(tet.SafetyToOut(pf2) == 0.);
  VECGEOM_ASSERT(tet.SafetyToOut(pf3) == 0.);

  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf0 + Vec_t(.0, .1, .0)), 0.1));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf1 + Vec_t(.0, .0, .1)), 0.1));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf2 + Vec_t(-.1, -.1, -.1) / sqrt3), 0.1));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.SafetyToOut(pf3 + Vec_t(.1, .0, .0)), 0.1));

  // Check DistanceToIn()
  //
  std::cout << "=== Check DistanceToIn()" << std::endl;
  Vec_t pnt(0.5, 0.5, -0.5), dir(0., 0., 1.);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, dir) == 0.5);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, -dir) == vecgeom::kInfLength);

  pnt = Vec_t(0.5, 0.5, -0.5 * vecgeom::kHalfTolerance);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, dir) == 0.0);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, -dir) == vecgeom::kInfLength);

  pnt = Vec_t(0.5, 0.5, 0.0);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, dir) == 0.0);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, -dir) == vecgeom::kInfLength);

  pnt = Vec_t(0.5, 0.5, 0.5 * vecgeom::kHalfTolerance);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, dir) == 0.0);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, -dir) == vecgeom::kInfLength);

  pnt = Vec_t(0.5, 0.5, 0.5);
  VECGEOM_ASSERT(tet.DistanceToIn(pnt, dir) == -0.5);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToIn(pnt, -dir), -0.5));

  Vec_t pntIn, pntTolIn, pntOut, pntTolOut;
  pnt = Vec_t(0.4, 0.4, 0.0);
  pntIn.Set(pnt.x(), pnt.y(), 0.5 * vecgeom::kHalfTolerance);
  pntTolIn.Set(pnt.x(), pnt.y(), vecgeom::kHalfTolerance);
  pntOut.Set(pnt.x(), pnt.y(), -0.5 * vecgeom::kHalfTolerance);
  pntTolOut.Set(pnt.x(), pnt.y(), -vecgeom::kHalfTolerance);

  Vec_t dirIn, dirOut;
  dir = Vec_t(1., 0., 0.);
  dir.Normalize();
  dirIn = Vec_t(0.89 - pnt.x(), 0.0, 0.5 * vecgeom::kHalfTolerance);
  dirIn.Normalize();
  dirOut = Vec_t(0.89 - pnt.x(), 0.0, -0.5 * vecgeom::kHalfTolerance);
  dirOut.Normalize();

  std::cout << std::setprecision(16) << std::endl;
  std::cout << "   distToIn(pntTolOut,dirOut) = " << tet.DistanceToIn(pntTolOut, dirOut) << std::endl;
  std::cout << "   distToIn(pntTolOut,dir) = " << tet.DistanceToIn(pntTolOut, dir) << std::endl;
  std::cout << "   distToIn(pntTolOut,dirIn) = " << tet.DistanceToIn(pntTolOut, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToIn(pntOut,dirOut) = " << tet.DistanceToIn(pntOut, dirOut) << std::endl;
  std::cout << "   distToIn(pntOut,dir) = " << tet.DistanceToIn(pntOut, dir) << std::endl;
  std::cout << "   distToIn(pntOut,dirIn) = " << tet.DistanceToIn(pntOut, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToIn(pnt,dirOut) = " << tet.DistanceToIn(pnt, dirOut) << std::endl;
  std::cout << "   distToIn(pnt,dir) = " << tet.DistanceToIn(pnt, dir) << std::endl;
  std::cout << "   distToIn(pnt,dirIn) = " << tet.DistanceToIn(pnt, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToIn(pntIn,dirOut) = " << tet.DistanceToIn(pntIn, dirOut) << std::endl;
  std::cout << "   distToIn(pntIn,dir) = " << tet.DistanceToIn(pntIn, dir) << std::endl;
  std::cout << "   distToIn(pntIn,dirIn) = " << tet.DistanceToIn(pntIn, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToIn(pntTolIn,dirOut) = " << tet.DistanceToIn(pntTolIn, dirOut) << std::endl;
  std::cout << "   distToIn(pntTolIn,dir) = " << tet.DistanceToIn(pntTolIn, dir) << std::endl;
  std::cout << "   distToIn(pntTolIn,dirIn) = " << tet.DistanceToIn(pntTolIn, dirIn) << std::endl;
  std::cout << std::endl;

  // Check DistanceToOut()
  //
  std::cout << "=== Check DistanceToOut()" << std::endl;
  pnt = Vec_t(0.5, 0.5, -0.5);
  dir = Vec_t(0., 0., 1.);
  VECGEOM_ASSERT(tet.DistanceToOut(pnt, dir) == -1);
  VECGEOM_ASSERT(tet.DistanceToOut(pnt, -dir) == -1);

  Tet_t sliver("TestTetSliver", Vec_t(0., 0., .05), Vec_t(0., 0., 0.), Vec_t(100., 0., 0.), Vec_t(.1, 100., 0.));
  for (Tet_t *solid : {&tet, &sliver}) {
    const auto &data = solid->GetUnplacedVolume()->GetStruct();
    for (int face = 0; face < 4; ++face) {
      const Vec_t faceNormal = data.fPlane[face].n;
      const Vec_t center     = (data.fVertex[face] + data.fVertex[(face + 1) % 4] + data.fVertex[(face + 2) % 4]) / 3.;
      const Vec_t tangent    = (data.fVertex[(face + 1) % 4] - data.fVertex[face]).Unit();
      const Vec_t outward    = (tangent + 1.e-8 * faceNormal).Unit();
      const Vec_t point      = center + .25 * vecgeom::kTolerance * faceNormal;
      Vec_t exitNormal(2., 3., 4.);
      vecgeom::SurfaceHitView<Precision> hit{&exitNormal}, flag;
      VECGEOM_ASSERT(solid->Inside(point) == vecgeom::kSurface);
      VECGEOM_ASSERT(solid->DistanceToIn(point, outward) == vecgeom::kInfLength);
      VECGEOM_ASSERT(solid->DistanceToOut(point, outward) == 0.);
      VECGEOM_ASSERT(solid->DistanceToOut(point, outward, vecgeom::kInfLength, &hit) == 0.);
      VECGEOM_ASSERT(solid->DistanceToOut(point, outward, vecgeom::kInfLength, &flag) == 0.);
      VECGEOM_ASSERT(hit.fLeftBehind && flag.fLeftBehind && ApproxEqual(exitNormal, faceNormal));
      const Vec_t inside       = center - 2. * vecgeom::kTolerance * faceNormal;
      const Precision realExit = solid->DistanceToOut(inside, outward);
      VECGEOM_ASSERT(realExit > vecgeom::kTolerance);
      VECGEOM_ASSERT(solid->Inside(inside + realExit * outward) == vecgeom::kSurface);
      const Vec_t inward       = (tangent - 1.e-8 * faceNormal).Unit();
      const Precision nextExit = solid->DistanceToOut(point, inward);
      VECGEOM_ASSERT(nextExit > vecgeom::kTolerance);
      VECGEOM_ASSERT(solid->Inside(point + nextExit * inward) == vecgeom::kSurface);
      exitNormal = Vec_t(2., 3., 4.);
      hit.SetLeftBehind(true);
      VECGEOM_ASSERT(solid->DistanceToOut(center + 32. * vecgeom::kTolerance * faceNormal, outward, vecgeom::kInfLength,
                                          &hit) == -1.);
      VECGEOM_ASSERT(!hit.fLeftBehind && exitNormal == Vec_t(2., 3., 4.));
    }
  }
  const Vec_t replayPoint(-2.5e-10, .4301648928475017, .62248137301306006);
  VECGEOM_ASSERT(tet.DistanceToOut(replayPoint, Vec_t(-1.e-8, 0., -1.)) == 0.);
  VECGEOM_ASSERT(std::abs(tet.DistanceToOut(Vec_t(2. * vecgeom::kTolerance, replayPoint.y(), replayPoint.z()),
                                            Vec_t(-1.e-8, 0., -1.)) -
                          .2) < 1.e-12);
  VECGEOM_ASSERT(
      sliver.DistanceToOut(Vec_t(37.518782335502827, 55.321346210218536, -2.5e-10), Vec_t(0., -1., -1.e-8)) == 0.);

  Precision eps = 0.5 * vecgeom::kHalfTolerance;
  pnt           = Vec_t(0.5, 0.5, -eps);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, dir), 1. + eps));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, -dir), 0.0));

  pnt = Vec_t(0.5, 0.5, 0.0);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, dir), 1.));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, -dir), 0.0));

  pnt = Vec_t(0.5, 0.5, eps);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, dir), 1. - eps));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, -dir), 0.0));

  pnt = Vec_t(0.5, 0.5, 0.5);
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, dir), 0.5));
  VECGEOM_ASSERT(ApproxEqual<Precision>(tet.DistanceToOut(pnt, -dir), 0.5));

  pnt = Vec_t(0.4, 0.4, 0.0);
  pntIn.Set(pnt.x(), pnt.y(), 0.5 * vecgeom::kHalfTolerance);
  pntOut.Set(pnt.x(), pnt.y(), -0.5 * vecgeom::kHalfTolerance);

  dir = Vec_t(1., 0., 0.);
  dir.Normalize();
  dirIn = Vec_t(0.9 - pnt.x(), 0.0, 0.5 * vecgeom::kHalfTolerance);
  dirIn.Normalize();
  dirOut = Vec_t(0.9 - pnt.x(), 0.0, -0.5 * vecgeom::kHalfTolerance);
  dirOut.Normalize();

  std::cout << "   distToOut(pntTolOut,dirOut) = " << tet.DistanceToOut(pntTolOut, dirOut) << std::endl;
  std::cout << "   distToOut(pntTolOut,dir) = " << tet.DistanceToOut(pntTolOut, dir) << std::endl;
  std::cout << "   distToOut(pntTolOut,dirIn) = " << tet.DistanceToOut(pntTolOut, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToOut(pntOut,dirOut) = " << tet.DistanceToOut(pntOut, dirOut) << std::endl;
  std::cout << "   distToOut(pntOut,dir) = " << tet.DistanceToOut(pntOut, dir) << std::endl;
  std::cout << "   distToOut(pntOut,dirIn) = " << tet.DistanceToOut(pntOut, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToOut(pnt,dirOut) = " << tet.DistanceToOut(pnt, dirOut) << std::endl;
  std::cout << "   distToOut(pnt,dir) = " << tet.DistanceToOut(pnt, dir) << std::endl;
  std::cout << "   distToOut(pnt,dirIn) = " << tet.DistanceToOut(pnt, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToOut(pntIn,dirOut) = " << tet.DistanceToOut(pntIn, dirOut) << std::endl;
  std::cout << "   distToOut(pntIn,dir) = " << tet.DistanceToOut(pntIn, dir) << std::endl;
  std::cout << "   distToOut(pntIn,dirIn) = " << tet.DistanceToOut(pntIn, dirIn) << std::endl;
  std::cout << std::endl;

  std::cout << "   distToOut(pntTolIn,dirOut) = " << tet.DistanceToOut(pntTolIn, dirOut) << std::endl;
  std::cout << "   distToOut(pntTolIn,dir) = " << tet.DistanceToOut(pntTolIn, dir) << std::endl;
  std::cout << "   distToOut(pntTolIn,dirIn) = " << tet.DistanceToOut(pntTolIn, dirIn) << std::endl;
  std::cout << std::endl;

  // Check SamplePointOnSurface()
  //
  std::cout << "=== SamplePointOnSurface()" << std::endl;
  int nx = 0, ny = 0, nz = 0, nxyz = 0, nfactor = 10000, ntot = area * nfactor;
  for (int i = 0; i < ntot; i++) {
    Vec_t rndPoint = tet.GetUnplacedVolume()->SamplePointOnSurface();
    VECGEOM_ASSERT(tet.Inside(rndPoint) == vecgeom::EInside::kSurface);
    if (rndPoint.x() == 0.)
      ++nx;
    else if (rndPoint.y() == 0.)
      ++ny;
    else if (rndPoint.z() == 0.)
      ++nz;
    else
      ++nxyz;
  }
  std::cout << "sx,sy,sz,sxyz = " << sx << ", \t" << sy << ", \t" << sz << ", \t" << sxyz << std::endl;
  std::cout << "nx,ny,nz,nxyz = " << nx << ", \t" << ny << ", \t" << nz << ", \t" << nxyz << std::endl;
  VECGEOM_ASSERT(std::abs(nx - sx * nfactor) < 2. * std::sqrt(ntot));
  VECGEOM_ASSERT(std::abs(ny - sy * nfactor) < 2. * std::sqrt(ntot));
  VECGEOM_ASSERT(std::abs(nz - sz * nfactor) < 2. * std::sqrt(ntot));
  VECGEOM_ASSERT(std::abs(nxyz - sxyz * nfactor) < 2. * std::sqrt(ntot));

  return true;
}

// Starts inside the surface band of a face: leaving through it, the ray cannot re-enter the convex solid; entering
// through it, the crossing is at zero distance; outside starts keep their positive entry distance.
void TestBandCrossings()
{
  using Vec_t = vecgeom::Vector3D<Precision>;
  vecgeom::SimpleTet tet("TestTetBand", Vec_t(0., 0., 0.), Vec_t(10., 0., 0.), Vec_t(0., 12., 0.), Vec_t(0., 0., 14.));
  for (Precision tilt : {Precision(1.), Precision(.3), Precision(.01), Precision(.001)}) {
    const Precision along = std::sqrt(1. - tilt * tilt);
    const Vec_t out(along, 0., -tilt), in(along, 0., tilt);
    for (Precision depth : {Precision(.2), Precision(.45)}) {
      const Vec_t inside(2., 3., depth * vecgeom::kTolerance), outside(2., 3., -depth * vecgeom::kTolerance);
      VECGEOM_ASSERT(tet.DistanceToIn(inside, out) == vecgeom::kInfLength);
      VECGEOM_ASSERT(tet.DistanceToIn(inside, in) == 0.);
      const Precision entry = tet.DistanceToIn(outside, in);
      VECGEOM_ASSERT(entry >= 0. && entry <= vecgeom::kTolerance / tilt);
    }
  }
}

void TestFullSurfaceBand()
{
  using namespace vecgeom;
  using Vec = Vector3D<Precision>;
  for (Precision scale : {.01, 1., 100.}) {
    SimpleTet solid("band tet", Vec(0., 0., 0.), Vec(10. * scale, 0., 0.), Vec(0., 12. * scale, 0.),
                    Vec(0., 0., 14. * scale));
    const auto &tet = static_cast<const UnplacedTet *>(solid.GetUnplacedVolume())->GetStruct();
    for (int i = 0; i < 4; ++i) {
      const Vec center = (tet.fVertex[i] + tet.fVertex[(i + 1) % 4] + tet.fVertex[(i + 2) % 4]) / 3.;
      test::CheckSurfaceBand(solid, center, tet.fPlane[i].n);
    }
  }
}

int main(int argc, char *argv[])
{
  TestFullSurfaceBand();

  TestBandCrossings();
  VECGEOM_ASSERT(TestTet<vecgeom::SimpleTet>());
  std::cout << "VecGeomTet passed\n";

  return 0;
}
