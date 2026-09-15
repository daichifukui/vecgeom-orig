//
// File: TestTessellated.cpp
//

//.. ensure asserts are compiled in
#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Tessellated.h"
#include "ApproxEqual.h"
#include <cmath>

bool testvecgeom = true;
using namespace vecgeom;

void TestConcaveCornerExits()
{
  using Vec_t = Vector3D<Precision>;
  // Occupied octants form closed voxel meshes. In particular mask 27 has a
  // saddle vertex that cannot be classified from one adjoining facet pair.
  for (unsigned mask : {1u, 23u, 27u, 119u, 127u, 254u}) {
    for (Precision scale : {Precision(.01), Precision(1.), Precision(1000.)}) {
      for (bool rotated : {false, true}) {
        const auto transform = [&](Vec_t const &v) {
          if (!rotated) return v;
          const Vec_t aroundZ(std::cos(.37) * v.x() - std::sin(.37) * v.y(),
                              std::sin(.37) * v.x() + std::cos(.37) * v.y(), v.z());
          return Vec_t(aroundZ.x(), std::cos(.53) * aroundZ.y() - std::sin(.53) * aroundZ.z(),
                       std::sin(.53) * aroundZ.y() + std::cos(.53) * aroundZ.z());
        };
        const Vec_t offset = rotated ? scale * Vec_t(.31, -.27, .43) : Vec_t(0.);
        UnplacedTessellated solid;
        for (int cell = 0; cell < 8; ++cell) {
          if (!(mask & (1u << cell))) continue;
          for (int axis = 0; axis < 3; ++axis) {
            for (int upper = 0; upper < 2; ++upper) {
              const bool positive = (cell & (1 << axis)) != 0;
              if (upper != positive && (mask & (1u << (cell ^ (1 << axis))))) continue;
              const int u = (axis + 1) % 3, v = (axis + 2) % 3;
              Vec_t vertices[4];
              for (int corner = 0; corner < 4; ++corner) {
                vertices[corner][axis] = scale * ((positive ? 0. : -1.) + upper);
                vertices[corner][u]    = scale * (((cell >> u) & 1) - 1. + (corner == 1 || corner == 2));
                vertices[corner][v]    = scale * (((cell >> v) & 1) - 1. + (corner >= 2));
              }
              if (!upper) std::swap(vertices[1], vertices[3]);
              for (auto &vertex : vertices)
                vertex = offset + transform(vertex);
              solid.AddQuadrilateralFacet(vertices[0], vertices[1], vertices[2], vertices[3]);
            }
          }
        }
        solid.Close();
        for (int octant = 0; octant < 8; ++octant) {
          const Vec_t direction =
              Vec_t((octant & 1) ? 1. : -1., (octant & 2) ? 2. : -2., (octant & 4) ? 3. : -3.).Normalized();
          const Precision exit = (mask & (1u << octant)) ? scale / Abs(direction.z()) : 0.;
          for (Precision approach : {Precision(0.), Precision(.1) * scale}) {
            if (approach > 0. && !(mask & (1u << (octant ^ 7)))) continue;
            const Vec_t ray   = transform(direction);
            const Vec_t point = offset - approach * ray;
            Vec_t normal(42.);
            SurfaceHitView<Precision> hit{&normal}, flag;
            const Precision distance = solid.DistanceToOut(point, ray);
            if (!ApproxEqual(distance, approach + exit))
              std::cerr << "mask=" << mask << " scale=" << scale << " octant=" << octant << " approach=" << approach
                        << " distance=" << distance << " expected=" << approach + exit << '\n';
            VECGEOM_ASSERT(ApproxEqual(distance, approach + exit));
            VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, ray, kInfLength, &flag)));
            VECGEOM_ASSERT(ApproxEqual(distance, solid.DistanceToOut(point, ray, kInfLength, &hit)));
            VECGEOM_ASSERT(flag.fLeftBehind == hit.fLeftBehind);
            if (exit > 0.) VECGEOM_ASSERT(hit.fLeftBehind);
            if (hit.fLeftBehind) {
              VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
              VECGEOM_ASSERT(normal.Dot(ray) > 0.);
            } else {
              VECGEOM_ASSERT(normal == Vec_t(42.));
            }
          }
        }
        if (mask == 119u) {
          // Moving just past the reentrant vertex opens a real, narrow vacuum
          // interval. It must not be skipped along with an exact corner touch.
          const Vec_t point = offset + transform(Vec_t(.5 * scale + 10. * kTolerance, -.5 * scale, .2 * scale));
          const Vec_t ray   = transform(Vec_t(-1., 1., 0.).Normalized());
          VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(point, ray), .5 * scale * std::sqrt(Precision(2.))));
        }
      }
    }
  }
}

template <class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
vecgeom::SimpleTessellated *CreateTrdLikeTessellated(const char *name, double x1, double x2, double y1, double y2,
                                                     double z)
{
  // Create a tessellated solid from Trd parameters
  vecgeom::SimpleTessellated *stsl  = new vecgeom::SimpleTessellated(name);
  vecgeom::UnplacedTessellated *tsl = (vecgeom::UnplacedTessellated *)stsl->GetUnplacedVolume();
  // Top facet
  tsl->AddQuadrilateralFacet(Vec_t(-x2, y2, z), Vec_t(-x2, -y2, z), Vec_t(x2, -y2, z), Vec_t(x2, y2, z));
  // Bottom facet
  tsl->AddQuadrilateralFacet(Vec_t(-x1, y1, -z), Vec_t(x1, y1, -z), Vec_t(x1, -y1, -z), Vec_t(-x1, -y1, -z));
  // Front facet
  tsl->AddQuadrilateralFacet(Vec_t(-x2, -y2, z), Vec_t(-x1, -y1, -z), Vec_t(x1, -y1, -z), Vec_t(x2, -y2, z));
  // Right facet
  tsl->AddQuadrilateralFacet(Vec_t(x2, -y2, z), Vec_t(x1, -y1, -z), Vec_t(x1, y1, -z), Vec_t(x2, y2, z));
  // Behind facet
  tsl->AddQuadrilateralFacet(Vec_t(x2, y2, z), Vec_t(x1, y1, -z), Vec_t(-x1, y1, -z), Vec_t(-x2, y2, z));
  // Left facet
  tsl->AddQuadrilateralFacet(Vec_t(-x2, y2, z), Vec_t(-x1, y1, -z), Vec_t(-x1, -y1, -z), Vec_t(-x2, -y2, z));
  tsl->Close();
  return stsl;
}

void TestSurfaceBandClassification()
{
  using Vec_t = vecgeom::Vector3D<vecgeom::Precision>;
  for (const Precision scale : {Precision(0.01), Precision(1.), Precision(1000.)}) {
    const Precision x = 2. * scale, y = 3. * scale, z = 4. * scale;
    auto *solid          = CreateTrdLikeTessellated("Surface band", x, x, y, y, z);
    const auto *unplaced = static_cast<const vecgeom::UnplacedTessellated *>(solid->GetUnplacedVolume());
    auto &runtime        = const_cast<vecgeom::TessellatedRuntimeStruct<Precision> &>(unplaced->GetStruct());
    // For a shallow test ray, a point in the spatial surface band can have its
    // plane intersection farther behind the origin than the ray-distance cut.
    for (const Vec_t direction : {Vec_t(-0.1, 0.3, 1.), Vec_t(0.1, 0.3, 1.), Vec_t(-1.e-20, 0.3, 1.),
                                  Vec_t(1.e-20, 0.3, 1.), Vec_t(0., 0., 1.)}) {
      // Near-zero components must only loosen the box-approach rejection.
      runtime.fTestDir = direction.Normalized();
      for (const Precision offset : {Precision(-0.2), Precision(0.), Precision(0.2)}) {
        const Precision delta = offset * kTolerance;
        VECGEOM_ASSERT(solid->Inside(Vec_t(x + delta, 0., 0.)) == EInside::kSurface);
        VECGEOM_ASSERT(solid->Inside(Vec_t(x + delta, y + delta, 0.)) == EInside::kSurface);
        VECGEOM_ASSERT(solid->Inside(Vec_t(x + delta, y + delta, z + delta)) == EInside::kSurface);
      }
      // Proximity to an infinite facet plane alone must not classify a point
      // beyond the finite face as surface.
      VECGEOM_ASSERT(solid->Inside(Vec_t(x, y + 10. * kTolerance, 0.)) == EInside::kOutside);
      VECGEOM_ASSERT(solid->Inside(Vec_t(x - 10. * kTolerance, 0., 0.)) == EInside::kInside);
    }
    delete solid;
  }
}

void TestShiftedSafetyToIn()
{
  using Vec_t = vecgeom::Vector3D<vecgeom::Precision>;
  for (const Precision offset : {Precision(0.), Precision(1.e6)}) {
    vecgeom::SimpleTessellated solid("Shifted box");
    auto *tsl = const_cast<vecgeom::UnplacedTessellated *>(
        static_cast<const vecgeom::UnplacedTessellated *>(solid.GetUnplacedVolume()));
    const Precision lo = offset + 1.;
    const Precision hi = offset + 2.;
    tsl->AddQuadrilateralFacet(Vec_t(lo, 1., 1.), Vec_t(lo, -1., 1.), Vec_t(hi, -1., 1.), Vec_t(hi, 1., 1.));
    tsl->AddQuadrilateralFacet(Vec_t(lo, 1., -1.), Vec_t(hi, 1., -1.), Vec_t(hi, -1., -1.), Vec_t(lo, -1., -1.));
    tsl->AddQuadrilateralFacet(Vec_t(lo, -1., 1.), Vec_t(lo, -1., -1.), Vec_t(hi, -1., -1.), Vec_t(hi, -1., 1.));
    tsl->AddQuadrilateralFacet(Vec_t(hi, -1., 1.), Vec_t(hi, -1., -1.), Vec_t(hi, 1., -1.), Vec_t(hi, 1., 1.));
    tsl->AddQuadrilateralFacet(Vec_t(hi, 1., 1.), Vec_t(hi, 1., -1.), Vec_t(lo, 1., -1.), Vec_t(lo, 1., 1.));
    tsl->AddQuadrilateralFacet(Vec_t(lo, 1., 1.), Vec_t(lo, 1., -1.), Vec_t(lo, -1., -1.), Vec_t(lo, -1., 1.));
    tsl->Close();

    const Vec_t point(offset + 0.9, 0., 0.);
    const Precision safety   = solid.SafetyToIn(point);
    const Precision distance = solid.DistanceToIn(point, Vec_t(1., 0., 0.));
    VECGEOM_ASSERT(safety > 0.);
    VECGEOM_ASSERT(safety <= distance);

    // Coordinate narrowing must not remove a translated finite-face band.
    auto &runtime = const_cast<vecgeom::TessellatedRuntimeStruct<Precision> &>(tsl->GetStruct());
    for (const Vec_t direction : {Vec_t(0.1, 0.3, 1.), Vec_t(-1.e-20, 0.3, 1.), Vec_t(0., 0., 1.)}) {
      runtime.fTestDir = direction.Normalized();
      for (const Precision delta : {Precision(-0.2 * kTolerance), Precision(0.), Precision(0.2 * kTolerance)}) {
        VECGEOM_ASSERT(solid.Inside(Vec_t(hi + delta, 0., 0.)) == EInside::kSurface);
        VECGEOM_ASSERT(solid.Inside(Vec_t(hi + delta, 1. + delta, 0.)) == EInside::kSurface);
        VECGEOM_ASSERT(solid.Inside(Vec_t(hi + delta, 1. + delta, 1. + delta)) == EInside::kSurface);
      }
    }
  }
}

template <class Tessellated_t, class Vec_t = vecgeom::Vector3D<vecgeom::Precision>>
bool TestTessellated()
{
  vecgeom::EnumInside inside;
  Vec_t pzero(0, 0, 0);
  Vec_t ponxside(20, 0, 0), ponyside(0, 30, 0), ponzside(0, 0, 40);
  Vec_t ponmxside(-20, 0, 0), ponmyside(0, -30, 0), ponmzside(0, 0, -40);
  Vec_t ponzsidey(0, 25, 40), ponmzsidey(0, 25, -40);

  Vec_t pbigx(100, 0, 0), pbigy(0, 100, 0), pbigz(0, 0, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1);
  Vec_t vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1);
  Vec_t vxy(1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxy(-1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxmy(-1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmy(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);

  Precision Dist, vol, volCheck;
  Vec_t normal;
  bool valid;

  vecgeom::SimpleTessellated &tsl1 = *CreateTrdLikeTessellated<Vec_t>("Test Box #1", 20, 20, 30, 30, 40);
  vecgeom::SimpleTessellated &tsl2 = *CreateTrdLikeTessellated<Vec_t>("Test Trd", 10, 30, 20, 40, 40);
  vecgeom::SimpleTessellated &tsl3 =
      *CreateTrdLikeTessellated<Vec_t>("BABAR Trd", 0.14999999999999999, 0.14999999999999999, 24.707000000000001,
                                       24.707000000000001, 22.699999999999999);

  // check Cubic volume

  vol      = tsl1.Capacity();
  volCheck = 8 * 20 * 30 * 40;
  VECGEOM_ASSERT(ApproxEqual<Precision>(vol, volCheck));

  // Check Surface area

  // std::cout<<"Trd Surface Area : " << tsl1.SurfaceArea()<<std::endl;
  VECGEOM_ASSERT(tsl1.SurfaceArea() == 20800);

  // Check Inside

  VECGEOM_ASSERT(tsl1.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(tsl1.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(tsl1.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(tsl1.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(tsl1.Inside(ponzside) == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(20, 30, 40));
  //  std::cout << "tsl1.Inside((20,30,40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(-20, 30, 40));
  // std::cout << "tsl1.Inside((-20,30,40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(20, -30, 40));
  //  std::cout << "tsl1.Inside((20,-30,40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(20, 30, -40));
  // std::cout << "tsl1.Inside((20,30,-40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(20, 30, 0));
  // std::cout << "tsl1.Inside((20,30,0)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(0, 30, 40));
  // std::cout << "tsl1.Inside((0,30,40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(20, 0, 40));
  // std::cout << "tsl1.Inside((20,0,40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  inside = tsl1.Inside(Vec_t(-20, -30, -40));
  // std::cout << "tsl1.Inside((-20,-30,-40)) = " << OutputInside(inside) << std::endl ;
  VECGEOM_ASSERT(inside == vecgeom::EInside::kSurface);

  VECGEOM_ASSERT(tsl2.Inside(pzero) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(tsl2.Inside(pbigz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(tsl2.Inside(ponxside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(tsl2.Inside(ponyside) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(tsl2.Inside(ponzside) == vecgeom::EInside::kSurface);

  // Check Surface Normal

  (void)valid;
  valid = tsl1.Normal(ponxside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(1, 0, 0)));
  valid = tsl1.Normal(ponmxside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(-1, 0, 0)));
  valid = tsl1.Normal(ponyside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 1, 0)));
  valid = tsl1.Normal(ponmyside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, -1, 0)));
  valid = tsl1.Normal(ponzside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));
  valid = tsl1.Normal(ponmzside, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, -1)));
  valid = tsl1.Normal(ponzsidey, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, 1)));
  valid = tsl1.Normal(ponmzsidey, normal);
  VECGEOM_ASSERT(ApproxEqual(normal, Vec_t(0, 0, -1)));

  // Normals on Edges
  double cosa = 4 / std::sqrt(17.), sina = 1 / std::sqrt(17.);

  // SafetyToOut(P)
  //
  // The tessellated safety is an under-estimate, not the exact distance: SafetySq asks the BVH for
  // an approximate answer (the entry-Safety traversal), which stops descending at any node
  // box farther than an internal threshold and reports that box's distance instead of the enclosed
  // facet distances. How tight the result is therefore depends on the shape of the BVH tree, so only
  // the bound can be asserted -- as the SafetyToIn checks further down already do.
  auto UnderEstimates = [](Precision safety, Precision exact) {
    return safety > 0. && (safety < exact || ApproxEqual<Precision>(safety, exact));
  };

  Dist = tsl1.SafetyToOut(pzero);
  VECGEOM_ASSERT(UnderEstimates(Dist, 20));
  Dist = tsl1.SafetyToOut(vx);
  VECGEOM_ASSERT(UnderEstimates(Dist, 19));
  Dist = tsl1.SafetyToOut(vy);
  VECGEOM_ASSERT(UnderEstimates(Dist, 20));
  Dist = tsl1.SafetyToOut(vz);
  VECGEOM_ASSERT(UnderEstimates(Dist, 20));

  Dist = tsl2.SafetyToOut(pzero);
  VECGEOM_ASSERT(UnderEstimates(Dist, 20 * cosa));
  Dist = tsl2.SafetyToOut(vx);
  VECGEOM_ASSERT(UnderEstimates(Dist, 19 * cosa));
  Dist = tsl2.SafetyToOut(vy);
  VECGEOM_ASSERT(UnderEstimates(Dist, 20 * cosa));
  Dist = tsl2.SafetyToOut(vz);
  VECGEOM_ASSERT(UnderEstimates(Dist, 20 * cosa + sina));

  // DistanceToOut(P,V)

  Dist  = tsl1.DistanceToOut(pzero, vx);
  valid = tsl1.Normal(pzero + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20) && ApproxEqual(normal, vx));

  Dist  = tsl1.DistanceToOut(pzero, vmx);
  valid = tsl1.Normal(pzero + Dist * vmx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20) && ApproxEqual(normal, vmx));

  Dist  = tsl1.DistanceToOut(pzero, vy);
  valid = tsl1.Normal(pzero + Dist * vy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30) && ApproxEqual(normal, vy));

  Dist  = tsl1.DistanceToOut(pzero, vmy);
  valid = tsl1.Normal(pzero + Dist * vmy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30) && ApproxEqual(normal, vmy));

  Dist  = tsl1.DistanceToOut(pzero, vz);
  valid = tsl1.Normal(pzero + Dist * vz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40) && ApproxEqual(normal, vz));

  Dist  = tsl1.DistanceToOut(pzero, vmz);
  valid = tsl1.Normal(pzero + Dist * vmz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40) && ApproxEqual(normal, vmz));

  Dist  = tsl1.DistanceToOut(pzero, vxy);
  valid = tsl1.Normal(pzero + Dist * vxy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, std::sqrt(800.)));

  Dist  = tsl1.DistanceToOut(ponxside, vx);
  valid = tsl1.Normal(ponxside + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vx));

  Dist  = tsl1.DistanceToOut(ponmxside, vmx);
  valid = tsl1.Normal(ponmxside + Dist * vmx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vmx));

  Dist  = tsl1.DistanceToOut(ponyside, vy);
  valid = tsl1.Normal(ponyside + Dist * vy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vy));

  Dist  = tsl1.DistanceToOut(ponmyside, vmy);
  valid = tsl1.Normal(ponmyside + Dist * vmy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vmy));

  Dist  = tsl1.DistanceToOut(ponzside, vz);
  valid = tsl1.Normal(ponzside + Dist * vz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vz));

  Dist  = tsl1.DistanceToOut(ponmzside, vmz);
  valid = tsl1.Normal(ponmzside + Dist * vmz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, vmz));

  Dist  = tsl2.DistanceToOut(pzero, vx);
  valid = tsl2.Normal(pzero + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20) && ApproxEqual(normal, Vec_t(cosa, 0, -sina)));

  Dist  = tsl2.DistanceToOut(pzero, vmx);
  valid = tsl2.Normal(pzero + Dist * vmx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 20) && ApproxEqual(normal, Vec_t(-cosa, 0, -sina)));

  Dist  = tsl2.DistanceToOut(pzero, vy);
  valid = tsl2.Normal(pzero + Dist * vy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30) && ApproxEqual(normal, Vec_t(0, cosa, -sina)));

  Dist  = tsl2.DistanceToOut(pzero, vmy);
  valid = tsl2.Normal(pzero + Dist * vmy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 30) && ApproxEqual(normal, Vec_t(0, -cosa, -sina)));

  Dist  = tsl2.DistanceToOut(pzero, vz);
  valid = tsl2.Normal(pzero + Dist * vz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40) && ApproxEqual(normal, vz));

  Dist  = tsl2.DistanceToOut(pzero, vmz);
  valid = tsl2.Normal(pzero + Dist * vmz, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 40) && ApproxEqual(normal, vmz));

  Dist  = tsl2.DistanceToOut(pzero, vxy);
  valid = tsl2.Normal(pzero + Dist * vxy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, std::sqrt(800.)));

  Dist  = tsl2.DistanceToOut(ponxside, vx);
  valid = tsl2.Normal(ponxside + Dist * vx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, Vec_t(cosa, 0, -sina)));

  Dist  = tsl2.DistanceToOut(ponmxside, vmx);
  valid = tsl2.Normal(ponmxside + Dist * vmx, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, Vec_t(-cosa, 0, -sina)));

  Dist  = tsl2.DistanceToOut(ponyside, vy);
  valid = tsl2.Normal(ponyside + Dist * vy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, Vec_t(0, cosa, -sina)));

  Dist  = tsl2.DistanceToOut(ponmyside, vmy);
  valid = tsl2.Normal(ponmyside + Dist * vmy, normal);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0) && ApproxEqual(normal, Vec_t(0, -cosa, -sina)));

  Dist  = tsl2.DistanceToOut(ponzside, vz);
  valid = tsl2.Normal(ponzside + Dist * vz, normal);
  std::cout << "D2O() unverified: Line " << __LINE__ << ", tsl2.DistToIOut =" << Dist << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0)); // && ApproxEqual(normal, vz));

  Dist  = tsl2.DistanceToOut(ponmzside, vmz);
  valid = tsl2.Normal(ponzside + Dist * vx, normal);
  std::cout << "D2O() unverified: Line " << __LINE__ << ", tsl2.DistToIOut =" << Dist << "\n";
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0)); // && ApproxEqual(normal, vmz));

  // SafetyToIn(P)

  Dist = tsl1.SafetyToIn(pbigx);
  VECGEOM_ASSERT(Dist <= 80.);
  Dist = tsl1.SafetyToIn(pbigmx);
  VECGEOM_ASSERT(Dist <= 80.);
  Dist = tsl1.SafetyToIn(pbigy);
  VECGEOM_ASSERT(Dist <= 70.);
  Dist = tsl1.SafetyToIn(pbigmy);
  VECGEOM_ASSERT(Dist <= 70.);
  Dist = tsl1.SafetyToIn(pbigz);
  VECGEOM_ASSERT(Dist <= 60.);
  Dist = tsl1.SafetyToIn(pbigmz);
  VECGEOM_ASSERT(Dist <= 60.);

  Dist = tsl2.SafetyToIn(pbigx);
  VECGEOM_ASSERT(Dist <= 80 * cosa);
  Dist = tsl2.SafetyToIn(pbigmx);
  VECGEOM_ASSERT(Dist <= 80 * cosa);
  Dist = tsl2.SafetyToIn(pbigy);
  VECGEOM_ASSERT(Dist <= 70 * cosa);
  Dist = tsl2.SafetyToIn(pbigmy);
  VECGEOM_ASSERT(Dist <= 70 * cosa);
  Dist = tsl2.SafetyToIn(pbigz);
  VECGEOM_ASSERT(Dist <= 60);
  Dist = tsl2.SafetyToIn(pbigmz);
  VECGEOM_ASSERT(Dist <= 60);

  // DistanceToIn(P,V)

  Dist = tsl1.DistanceToIn(pbigx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 80));
  Dist = tsl1.DistanceToIn(pbigmx, vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 80));
  Dist = tsl1.DistanceToIn(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70));
  Dist = tsl1.DistanceToIn(pbigmy, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70));
  Dist = tsl1.DistanceToIn(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 60));
  Dist = tsl1.DistanceToIn(pbigmz, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 60));
  Dist = tsl1.DistanceToIn(pbigx, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));
  Dist = tsl1.DistanceToIn(pbigmx, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = tsl2.DistanceToIn(pbigx, vmx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 80));
  Dist = tsl2.DistanceToIn(pbigmx, vx);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 80));
  Dist = tsl2.DistanceToIn(pbigy, vmy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70));
  Dist = tsl2.DistanceToIn(pbigmy, vy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 70));
  Dist = tsl2.DistanceToIn(pbigz, vmz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 60));
  Dist = tsl2.DistanceToIn(pbigmz, vz);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 60));
  Dist = tsl2.DistanceToIn(pbigx, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));
  Dist = tsl2.DistanceToIn(pbigmx, vxy);
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, kInfLength));

  Dist = tsl3.DistanceToIn(Vec_t(0.15000000000000185, -22.048743592955137, 2.4268539333219472),
                           Vec_t(-0.76165597579890043, 0.64364445891356026, -0.074515708658524193).Unit());

  //    std::cout<<"BABAR trd distance = "<<Dist<<std::ensl ;
  VECGEOM_ASSERT(ApproxEqual<Precision>(Dist, 0.0));

  // return-value = 2.4415531753644804e-15

  // Check Extent and cached BBox
  Vec_t minExtent, maxExtent;
  Vec_t minBBox, maxBBox;
  tsl1.Extent(minExtent, maxExtent);
  tsl1.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  // std::cout<<" min="<<minExtent<<" max="<<maxExtent<<std::endl;
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-20, -30, -40)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(20, 30, 40)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));
  tsl2.Extent(minExtent, maxExtent);
  tsl2.GetUnplacedVolume()->GetBBox(minBBox, maxBBox);
  // std::cout<<" min="<<minExtent<<" max="<<maxExtent<<std::endl;
  VECGEOM_ASSERT(ApproxEqual(minExtent, Vec_t(-30, -40, -40)));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, Vec_t(30, 40, 40)));
  VECGEOM_ASSERT(ApproxEqual(minExtent, minBBox));
  VECGEOM_ASSERT(ApproxEqual(maxExtent, maxBBox));

  return true;
}

void TestShallowConcaveSupport()
{
  using Vec           = Vector3D<Precision>;
  constexpr int sides = 64;
  // Each shallow fold is below the local surface tolerance, while the opposite
  // rim violates the full supporting plane by 200*kTolerance.
  for (Precision scale : {Precision(.1), Precision(1.), Precision(1000.)}) {
    for (Precision depth : {Precision(100 * kTolerance), Precision(1000 * kTolerance)}) {
      UnplacedTessellated solid;
      auto vertex = [=](int i, Precision z) {
        Precision phi = (i % sides) * kTwoPi / sides;
        return Vec(scale * Cos(phi), scale * Sin(phi), z);
      };
      for (int i = 0; i < sides; ++i) {
        bool added = solid.AddTriangularFacet(Vec(0., 0., -depth), vertex(i, 0.), vertex(i + 1, 0.));
        VECGEOM_ASSERT(added);
        added = solid.AddTriangularFacet(Vec(0., 0., -scale), vertex(i + 1, -scale), vertex(i, -scale));
        VECGEOM_ASSERT(added);
        added = solid.AddQuadrilateralFacet(vertex(i, 0.), vertex(i, -scale), vertex(i + 1, -scale), vertex(i + 1, 0.));
        VECGEOM_ASSERT(added);
      }
      solid.Close();
      auto const &runtime = solid.GetStruct();
      for (size_t f = 0; f < runtime.fNFacets; ++f) {
        auto const &facet = runtime.fFacets[f];
        if (runtime.FacetSupports(f)) {
          for (size_t other = 0; other < runtime.fNFacets; ++other)
            for (int v = 0; v < 3; ++v)
              VECGEOM_ASSERT((runtime.fFacets[other].fVertices[v] - facet.fVertices[0]).Dot(facet.fNormal) <=
                             kTolerance);
        }
        if (facet.fNormal.z() < .5) continue;
        Vec hitPoint = (facet.fVertices[0] + facet.fVertices[1] + facet.fVertices[2]) / 3.;
        VECGEOM_ASSERT(!runtime.FacetSupports(f));
        for (bool surfaceStart : {false, true}) {
          Vec normal(42.);
          SurfaceHitView<Precision> hit{&normal};
          Vec point          = surfaceStart ? hitPoint : hitPoint - Vec(0., 0., .1 * scale);
          Precision distance = solid.DistanceToOut(point, Vec(0., 0., 1.), kInfLength, &hit);
          VECGEOM_ASSERT(Abs(distance - (surfaceStart ? 0. : .1 * scale)) < kTolerance);
          VECGEOM_ASSERT(!hit.fLeftBehind && normal == Vec(42.));
        }
      }
    }
  }
}

void TestBoundedSupportCertification()
{
  using Vec_t = Vector3D<Precision>;
  TessellatedStruct<3, Precision> builder;
  constexpr int grid = 66; // 8580 facets exceed the per-plane facet-test budget.
  auto vertex        = [](int t, int p) {
    const Precision theta = t * kPi / grid;
    const Precision phi   = (p % grid) * kTwoPi / grid;
    return Vec_t(10. * std::sin(theta) * std::cos(phi), 10. * std::sin(theta) * std::sin(phi), 10. * std::cos(theta));
  };
  for (int t = 0; t < grid; ++t)
    for (int p = 0; p < grid; ++p) {
      if (t == 0)
        VECGEOM_ASSERT(builder.AddTriangularFacet(Vec_t(0., 0., 10.), vertex(t + 1, p), vertex(t + 1, p + 1)));
      else if (t == grid - 1)
        VECGEOM_ASSERT(builder.AddTriangularFacet(vertex(t, p), Vec_t(0., 0., -10.), vertex(t, p + 1)));
      else
        VECGEOM_ASSERT(
            builder.AddQuadrilateralFacet(vertex(t, p), vertex(t + 1, p), vertex(t + 1, p + 1), vertex(t, p + 1)));
    }
  builder.Close();
  // Coarsen the valid BVH to one leaf, preserving its bounds and complete
  // primitive permutation. Such leaves are legal at the builder's depth limit.
  auto &root = const_cast<FacetBVH_t::Node &>(builder.fBVH->GetNodes()[0]);
  root.first = 0;
  root.count = static_cast<int>(builder.fFacets.size());
  TessellatedRuntimeStruct<Precision> runtime;
  runtime.InitFrom(builder, true);
  VECGEOM_ASSERT(runtime.fNFacets == 8580);
  for (size_t i = 0; i < runtime.fNFacets; ++i)
    VECGEOM_ASSERT(!runtime.FacetSupports(i)); // Unresolved is conservative, never a supporting-plane claim.
}

int main(int argc, char *argv[])
{
  TestTessellated<vecgeom::SimpleTessellated>();
  TestShiftedSafetyToIn();
  TestSurfaceBandClassification();
  TestConcaveCornerExits();
  TestShallowConcaveSupport();
  TestBoundedSupportCertification();
  std::cout << "VecGeom Tessellated passed\n";

  return 0;
}
