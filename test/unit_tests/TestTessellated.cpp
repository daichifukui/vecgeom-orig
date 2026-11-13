//
// File: TestTessellated.cpp
//

//.. ensure asserts are compiled in
#undef NDEBUG
#include "VecGeomTest/SurfaceBandTest.h"
#include "VecGeomTest/TestCaseExtruded.h"
#include "VecGeomTest/TestCaseTessellated.h"
#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Tessellated.h"
#include "ApproxEqual.h"
#include <cmath>

bool testvecgeom = true;
using namespace vecgeom;

void TestParityUncertaintyMargins()
{
  using Vec_t    = Vector3D<Precision>;
  size_t checked = 0, certainHits = 0, certainMisses = 0, uncertainEdges = 0, uncertainParallel = 0;
  size_t roundedProducts = 0;
  // Independent analytic oracle: (0,0), (s,0), (s/2,h) in the z=0 plane.
  // All coordinates, shears and ray parameters are dyadic and fit exactly in
  // Precision. Check that the stored ray still reaches the intended target;
  // this avoids relying on a second floating-point triangle intersection.
  // The parameter is well away from rayEPS: this tests barycentric uncertainty,
  // not the separate distance-bound or surface-band conventions.
  for (int scalePower : {-10, 0, 10}) {
    const Precision scale = std::ldexp(Precision(1), scalePower);
    for (int aspectPower : {0, 6, 12}) {
      const Precision height = std::ldexp(scale, -aspectPower);
      for (int translation : {-64, 0, 64}) {
        for (bool shear : {false, true}) {
          for (int axis = 0; axis < 3; ++axis) {
            const Vec_t shift = translation * scale * Vec_t(1, -2, 1);
            const auto rotate = [axis](Vec_t const &p) { return Vec_t(p[axis], p[(axis + 1) % 3], p[(axis + 2) % 3]); };
            const auto transform = [&](Vec_t const &p) {
              return rotate(shear ? Vec_t(p.x() + p.y(), p.y() + p.z(), p.z() + p.x() + p.y()) : p);
            };
            const auto inverse = [&](Vec_t const &p) {
              Vec_t q;
              for (int i = 0; i < 3; ++i)
                q[(axis + i) % 3] = p[i];
              if (!shear) return q;
              const Precision z = q.z() - q.x(), y = q.y() - z;
              return Vec_t(q.x() - y, y, z);
            };
            for (bool reversed : {false, true}) {
              Vec_t vertices[3] = {shift, shift + transform(Vec_t(scale, 0, 0)),
                                   shift + transform(Vec_t(scale / 2, height, 0))};
              if (reversed) std::swap(vertices[1], vertices[2]);
              TriangularTile<Precision> facet(vertices[0], vertices[1], vertices[2]);
              for (int grazingPower : {0, 12, 24}) {
                const Vec_t localDir(Precision(.25), Precision(-.125), std::ldexp(Precision(1), -grazingPower));
                const Vec_t direction = transform(localDir);
                for (int sign : {-1, 1}) {
                  const Precision parameter = sign * scale;
                  for (Vec_t bary : {Vec_t(0, 0, 0), Vec_t(1, 0, 0), Vec_t(0, 1, 0), Vec_t(.5, 0, 0), Vec_t(0, .5, 0),
                                     Vec_t(.5, .5, 0), Vec_t(.25, .25, 0)}) {
                    // Approach every edge/vertex from both sides, including
                    // float-margin-sized offsets and much smaller offsets.
                    const Precision small = std::ldexp(Precision(1), -46 + aspectPower + (translation ? 8 : 0));
                    for (Precision delta : {Precision(0), -small, small, -Precision(0x1p-24), Precision(0x1p-24),
                                            -Precision(0x1p-16), Precision(0x1p-16)}) {
                      for (int perturb = 0; perturb < 3; ++perturb) {
                        const Precision u = bary.x() + (perturb != 1 ? delta : 0);
                        const Precision v = bary.y() + (perturb != 0 ? delta : 0);
                        const Vec_t target(scale * (u + v / 2), height * v, 0);
                        const Vec_t origin          = shift + transform(target - parameter * localDir);
                        const Vec_t localOrigin     = inverse(origin - shift);
                        const Vec_t recoveredDir    = inverse(direction);
                        const Vec_t recoveredTarget = localOrigin + parameter * localDir;
                        for (int i = 0; i < 3; ++i) {
                          VECGEOM_ASSERT(recoveredDir[i] == localDir[i]);
                          VECGEOM_ASSERT(recoveredTarget[i] == target[i]);
                        }
                        const bool inTriangle = u >= 0 && v >= 0 && u + v <= 1;
                        const bool onEdge     = inTriangle && (u == 0 || v == 0 || u + v == 1);
                        // Model a root enclosing both the facet and the query,
                        // as required by Contains/Inside before parity traversal.
                        Vec_t lo = origin, hi = origin;
                        for (auto const &vertex : vertices)
                          for (int i = 0; i < 3; ++i) {
                            lo[i] = Min(lo[i], vertex[i]);
                            hi[i] = Max(hi[i], vertex[i]);
                          }
                        IndexedBVHNode<float> root;
                        root.SetBounds(AABB<float>(Vector3D<float>(lo), Vector3D<float>(hi)));
                        auto const &b      = root.bounds;
                        const float extent = Max(b[1] - b[0], Max(b[3] - b[2], b[5] - b[4])) + float(kTolerance);
                        const float error  = 256.f * float(kEpsilonT<Precision>) * extent * extent *
                                             Vector3D<float>(direction).Abs().Max();
                        // Verify the triple-product budget against exact dyadic
                        // values, independently of the filter's hit decision.
                        const Vec_t e1 = vertices[1] - vertices[0], e2 = vertices[2] - vertices[0];
                        const Vec_t offset = origin - vertices[0], p = direction.Cross(e2), q = offset.Cross(e1);
                        const Precision exactDet  = (reversed ? 1 : -1) * scale * height * localDir.z();
                        const Precision actual[3] = {e1.Dot(p), offset.Dot(p), direction.Dot(q)};
                        const Precision exact[3]  = {exactDet, (reversed ? v : u) * exactDet,
                                                     (reversed ? u : v) * exactDet};
                        for (int i = 0; i < 3; ++i) {
                          VECGEOM_ASSERT(Abs(actual[i] - exact[i]) <= error);
                          roundedProducts += actual[i] != exact[i];
                        }
                        const bool parallel = scale * height * localDir.z() <= kToleranceDist<Precision>;
                        for (Precision rayEPS : {Precision(1.e-8), Precision(-kHalfTolerance)}) {
                          bool ambiguous = false;
                          const bool hit = facet.ParityCrossing(origin, direction, rayEPS, ambiguous, error);
                          Precision recordedDistance = -kInfLength;
                          bool distanceAmbiguous     = false;
                          const bool distanceHit     = facet.ParityCrossing<true>(
                              origin, direction, rayEPS, distanceAmbiguous, error, &recordedDistance);
                          VECGEOM_ASSERT(distanceHit == hit && distanceAmbiguous == ambiguous);
                          if (hit && !ambiguous) VECGEOM_ASSERT(ApproxEqual(recordedDistance, parameter));
                          if (!hit) VECGEOM_ASSERT(recordedDistance == -kInfLength);
                          ++checked;
                          if (parallel || onEdge) VECGEOM_ASSERT(ambiguous);
                          uncertainEdges += onEdge && ambiguous;
                          uncertainParallel += parallel && ambiguous;
                          if (!ambiguous) {
                            VECGEOM_ASSERT(hit == (inTriangle && parameter > rayEPS));
                            certainHits += hit;
                            certainMisses += !hit;
                          }
                          const auto distance = facet.Distance(origin, direction, rayEPS, Precision(error));
                          if (localDir.z() == 0. || parameter <= rayEPS) {
                            VECGEOM_ASSERT(distance == kInfLength);
                          } else if (!ambiguous && inTriangle) {
                            // Check unambiguous individual triangles here.
                            // Shared features are checked on closed meshes below:
                            // roundoff may assign a crossing to either neighbour,
                            // but it must not disappear from all incident facets.
                            VECGEOM_ASSERT(ApproxEqual(distance, parameter));
                          } else if (!inTriangle && delta != 0. && Abs(delta) >= Precision(0x1p-16)) {
                            VECGEOM_ASSERT(distance == kInfLength);
                          }
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }
  VECGEOM_ASSERT(certainHits && certainMisses && uncertainEdges && uncertainParallel && roundedProducts);
  std::cout << "Parity uncertainty: " << checked << " analytic queries, " << certainHits << " certain hits, "
            << certainMisses << " certain misses, " << uncertainEdges << " edge and " << uncertainParallel
            << " parallel flags, " << roundedProducts << " rounded triple products\n";
}

void TestSharedFeatureParity()
{
  using Vec_t = Vector3D<Precision>;
  // Occupied octants form closed voxel meshes. In particular mask 27 has a
  // saddle vertex that cannot be classified from one adjoining facet pair.
  for (unsigned mask : {1u, 23u, 27u, 119u, 127u, 204u, 254u}) {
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
        // Transform each shared vertex once. Separate evaluations per face
        // can contract differently with FMA and open roundoff-sized cracks;
        // half-open parity ownership requires identical shared endpoints.
        Vec_t grid[3][3][3];
        for (int x = 0; x < 3; ++x)
          for (int y = 0; y < 3; ++y)
            for (int z = 0; z < 3; ++z)
              grid[x][y][z] = offset + transform(scale * Vec_t(x - 1, y - 1, z - 1));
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
                int index[3];
                index[axis]      = (positive ? 1 : 0) + upper;
                index[u]         = ((cell >> u) & 1) + (corner == 1 || corner == 2);
                index[v]         = ((cell >> v) & 1) + (corner >= 2);
                vertices[corner] = grid[index[0]][index[1]][index[2]];
              }
              if (!upper) std::swap(vertices[1], vertices[3]);
              solid.AddQuadrilateralFacet(vertices[0], vertices[1], vertices[2], vertices[3]);
            }
          }
        }
        solid.Close();
        if (mask == 204u) {
          // This is a subdivided half-box (y >= 0). A shallow exit through
          // its central shared vertex used to miss every incident triangle:
          // independently evaluated barycentric coordinates rounded outside.
          // Keep the reproduced world direction independent of random draws.
          const Vec_t ray = rotated ? Vec_t(.7071078047770476, .56487526278731048, -.42534044001758398)
                                    : Vec_t(.7577435678907842, -.0017774558787332917, -.6525500179838661);
          for (Precision fraction : {Precision(.01), Precision(.1), Precision(.5)}) {
            const Precision expected = fraction * scale;
            const Vec_t point        = offset - expected * ray;
            VECGEOM_ASSERT(solid.Inside(point) == kInside);
            VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(point, ray), expected));
            const Vec_t outside = offset + expected * ray;
            VECGEOM_ASSERT(solid.Inside(outside) == kOutside);
            VECGEOM_ASSERT(ApproxEqual(solid.DistanceToIn(outside, -ray), expected));
          }
        }
        // Aim parity rays through the common vertex. Express the cached
        // direction in the voxel frame so rotated fixtures remain aligned.
        const auto testDir = solid.GetStruct().fTestDir;
        const Vec_t localTestDir(testDir.Dot(transform(Vec_t(1., 0., 0.))), testDir.Dot(transform(Vec_t(0., 1., 0.))),
                                 testDir.Dot(transform(Vec_t(0., 0., 1.))));
        for (bool aligned : {false, true}) {
          for (int octant = 0; octant < 8; ++octant) {
            const Vec_t magnitudes = aligned ? localTestDir.Abs() : Vec_t(1., 2., 3.);
            const Vec_t direction =
                (magnitudes * Vec_t((octant & 1) ? 1. : -1., (octant & 2) ? 1. : -1., (octant & 4) ? 1. : -1.))
                    .Normalized();
            const Precision outer = scale / direction.Abs().Max();
            const bool occupied   = (mask & (1u << octant)) != 0;
            // A non-supporting outward facet at this feature can be a touch,
            // not an exit. Check both a surface start and an inside approach.
            for (Precision approach : {Precision(0.), Precision(.1) * scale}) {
              if (approach > 0. && !(mask & (1u << (octant ^ 7)))) continue;
              const Vec_t ray = transform(direction), point = offset - approach * ray;
              const Precision expected = approach + (occupied ? outer : 0.);
              Vec_t normal(42.);
              SurfaceHitView<Precision> hit{&normal}, flag;
              const auto distance = solid.DistanceToOut(point, ray);
              if (!ApproxEqual(distance, expected))
                std::cerr << "corner mask=" << mask << " scale=" << scale << " rotated=" << rotated
                          << " aligned=" << aligned << " octant=" << octant << " approach=" << approach
                          << " distance=" << distance << " expected=" << expected << '\n';
              VECGEOM_ASSERT(ApproxEqual(distance, expected));
              VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(point, ray, kInfLength, &flag), expected));
              VECGEOM_ASSERT(ApproxEqual(solid.DistanceToOut(point, ray, kInfLength, &hit), expected));
              VECGEOM_ASSERT(flag.fLeftBehind == hit.fLeftBehind);
              if (occupied) VECGEOM_ASSERT(hit.fLeftBehind);
              VECGEOM_ASSERT(ApproxEqual(normal.Mag2(), Precision(1.)));
              VECGEOM_ASSERT(normal.Dot(ray) > (hit.fLeftBehind ? 0. : -vecgeom::kTolerance));
            }
            for (Precision fraction : {Precision(.25), Precision(.5), Precision(.75)}) {
              const Vec_t point = offset + transform((fraction * outer) * direction);
              VECGEOM_ASSERT(solid.Inside(point) == (occupied ? kInside : kOutside));
              VECGEOM_ASSERT(solid.Contains(point) == occupied);
            }
          }
        }
        // Query points are away from the surface, but their cached parity ray
        // hits a triangle vertex or edge. Analytic voxel membership remains
        // unambiguous on both sides of small roundoff-scale ray perturbations.
        const Vec_t basis[3] = {transform(Vec_t(1., 0., 0.)), transform(Vec_t(0., 1., 0.)),
                                transform(Vec_t(0., 0., 1.))};
        auto const &runtime  = solid.GetStruct();
        for (size_t i = 0; i < runtime.fNFacets; ++i) {
          auto const &facet = runtime.fFacets[i];
          for (int feature = 0; feature < 6; ++feature) {
            const Vec_t target = feature < 3 ? facet.fVertices[feature]
                                             : .5 * (facet.fVertices[feature - 3] + facet.fVertices[(feature - 2) % 3]);
            for (Precision t : {Precision(.137), Precision(.413), Precision(.817), Precision(1.731)}) {
              for (int jitter : {-64, -8, 0, 8, 64}) {
                const Vec_t point =
                    target - t * scale * testDir + jitter * kEpsilonT<Precision> * scale * Vec_t(.3, -.7, .2);
                const Vec_t relative = point - offset;
                const Vec_t local(relative.Dot(basis[0]), relative.Dot(basis[1]), relative.Dot(basis[2]));
                bool nearGridPlane = false;
                for (int axis = 0; axis < 3; ++axis)
                  for (int plane = -1; plane <= 1; ++plane)
                    nearGridPlane |= Abs(local[axis] - plane * scale) < 32 * kTolerance;
                if (nearGridPlane) continue; // This regression does not prescribe surface-band conventions.
                const int cell      = (local.x() > 0 ? 1 : 0) + (local.y() > 0 ? 2 : 0) + (local.z() > 0 ? 4 : 0);
                const bool occupied = local.Abs().Max() < scale && (mask & (1u << cell));
                VECGEOM_ASSERT(solid.Inside(point) == (occupied ? kInside : kOutside));
                VECGEOM_ASSERT(solid.Contains(point) == occupied);
              }
            }
          }
        }
        if (mask == 119u) {
          // A nearby real vacuum interval must not be skipped as a corner touch.
          const Vec_t point = offset + transform(Vec_t(.5 * scale + 10. * kTolerance, -.5 * scale, .2 * scale));
          const Vec_t ray   = transform(Vec_t(-1., 1., 0.).Normalized());
          VECGEOM_ASSERT(
              ApproxEqual<Precision>(solid.DistanceToOut(point, ray), .5 * scale * std::sqrt(Precision(2.))));
        }
      }
    }
  }
}

void TestContainsSurfaceBand()
{
  using Vec = Vector3D<Precision>;
  UnplacedTessellated solid;
  for (int axis = 0; axis < 3; ++axis) {
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    for (int sign : {-1, 1}) {
      Vec vertices[4];
      for (int corner = 0; corner < 4; ++corner) {
        vertices[corner][axis] = sign;
        vertices[corner][u]    = (corner == 1 || corner == 2) ? 1. : -1.;
        vertices[corner][v]    = corner >= 2 ? 1. : -1.;
      }
      if (sign < 0) std::swap(vertices[1], vertices[3]);
      VECGEOM_ASSERT(solid.AddQuadrilateralFacet(vertices[0], vertices[1], vertices[2], vertices[3]));
    }
  }
  solid.Close();
  auto &runtime = const_cast<TessellatedRuntimeStruct<Precision> &>(solid.GetStruct());
  for (int sign : {-1, 1}) {
    runtime.fTestDir = (sign * Vec(1, 2, 3)).Normalized();
    for (int axis = 0; axis < 3; ++axis) {
      Vec point(.2, .2, .3);
      point[axis] = -sign * (1. - .25 * kTolerance);
      // Contains keeps the inward side even when Inside resolves the surface band.
      VECGEOM_ASSERT(solid.Inside(point) == kSurface);
      VECGEOM_ASSERT(solid.Contains(point));
      point[axis] = -sign * (1. + .25 * kTolerance);
      VECGEOM_ASSERT(!solid.Contains(point));
      // Preserve the legacy positive crossing cutoff on an outgoing face too.
      point[axis] = sign * (1. - .25 * kTolerance);
      VECGEOM_ASSERT(solid.Inside(point) == kSurface);
      VECGEOM_ASSERT(!solid.Contains(point));
    }
  }
  runtime.fTestDir = Vec(1, 1, 1).Normalized();
  VECGEOM_ASSERT(solid.Contains(Vec(0))); // Shared-vertex parity fallback.
}

void TestAcuteFacetSurfaceBand()
{
  using Vec             = Vector3D<Precision>;
  const Vec vertices[4] = {Vec(0, 0, 0), Vec(1, -1.e-4, 0), Vec(1, 1.e-4, 0), Vec(-1, 0, 1)};
  UnplacedTessellated solid;
  for (int opposite = 0; opposite < 4; ++opposite) {
    int face[3], count = 0;
    for (int i = 0; i < 4; ++i)
      if (i != opposite) face[count++] = i;
    if ((vertices[face[1]] - vertices[face[0]])
            .Cross(vertices[face[2]] - vertices[face[0]])
            .Dot(vertices[opposite] - vertices[face[0]]) > 0.)
      std::swap(face[1], face[2]);
    VECGEOM_ASSERT(solid.AddTriangularFacet(vertices[face[0]], vertices[face[1]], vertices[face[2]]));
  }
  solid.Close();
  // A legal coarse leaf, as at the BVH depth limit, must not let an expanded
  // acute corner claim points far beyond the finite triangle's surface band.
  auto &root = const_cast<FacetBVH_t::Node &>(solid.GetStruct().fBVH->GetNodes()[0]);
  root.first = 0;
  root.count = 4;
  for (Precision displacement : {Precision(1.e-8), Precision(1.e-7), Precision(1.e-6)}) {
    const Vec point(-displacement, 0, 0);
    VECGEOM_ASSERT(solid.Inside(point) == kOutside);
  }
  for (Precision offset : {.25, .75, .9})
    VECGEOM_ASSERT(solid.Inside(Vec(-offset * kTolerance, 0, 0)) == kSurface);
  VECGEOM_ASSERT(solid.Inside(Vec(1.e-6, 0, 0)) == kSurface);
}

// An analytic material oracle for first-crossing orientation: an inner shell
// bounds a cavity, while separated boxes require crossing empty gaps correctly.
void TestMultipleShellClassification()
{
  using Vec = Vector3D<Precision>;
  for (bool cavity : {false, true}) {
    for (Precision scale : {Precision(0x1p-6), Precision(1), Precision(0x1p10)}) {
      const Vec shift = scale * Vec(123, -45, 67);
      UnplacedTessellated solid;
      auto addBox = [&](Vec const &center, Precision half, bool inward) {
        for (int axis = 0; axis < 3; ++axis) {
          for (int upper = 0; upper < 2; ++upper) {
            const int u = (axis + 1) % 3, v = (axis + 2) % 3;
            Vec vertices[4];
            for (int corner = 0; corner < 4; ++corner) {
              Vec point;
              point[axis]      = upper ? half : -half;
              point[u]         = (corner == 1 || corner == 2) ? half : -half;
              point[v]         = corner >= 2 ? half : -half;
              vertices[corner] = shift + scale * (center + point);
            }
            if ((!upper) != inward) std::swap(vertices[1], vertices[3]);
            VECGEOM_ASSERT(solid.AddQuadrilateralFacet(vertices[0], vertices[1], vertices[2], vertices[3]));
          }
        }
      };
      if (cavity) {
        addBox(Vec(0), 3., false);
        addBox(Vec(0), 1., true);
      } else {
        addBox(Vec(-2, 0, 0), 1., false);
        addBox(Vec(2, 0, 0), 1., false);
      }
      solid.Close();
      auto &runtime = const_cast<TessellatedRuntimeStruct<Precision> &>(solid.GetStruct());
      for (Vec direction : {Vec(1, 2, 3), Vec(-2, 3, -1), Vec(1, 1, 1)}) {
        runtime.fTestDir = direction.Normalized();
        for (int x = -8; x <= 8; ++x)
          for (int y = -6; y <= 6; ++y)
            for (int z = -6; z <= 6; ++z) {
              const Vec p(.5 * x, .5 * y, .5 * z);
              const Precision radius      = p.Abs().Max();
              const Precision boxDistance = Min((p - Vec(-2, 0, 0)).Abs().Max(), (p - Vec(2, 0, 0)).Abs().Max());
              const bool surface          = cavity ? (radius == 1. || radius == 3.) : boxDistance == 1.;
              const bool material         = cavity ? (radius > 1. && radius < 3.) : boxDistance < 1.;
              VECGEOM_ASSERT(solid.Inside(shift + scale * p) == (surface ? kSurface : (material ? kInside : kOutside)));
            }
      }
    }
  }
}

void TestNonParallelTestDirection()
{
  using Vec_t = Vector3D<Precision>;
  TessellatedStruct<3, Precision> builder;
  // Arrange a box edge along the first seeded draw. Four of its face normals
  // are then perpendicular to that direction, so Close must draw again.
  RNG::Instance().seed(66051);
  Vec_t first;
  builder.RandomDirection(first);
  const Vec_t second   = first.Cross(Vec_t(0., 0., 1.)).Normalized();
  const Vec_t third    = first.Cross(second).Normalized();
  const auto transform = [&](Vec_t const &v) { return v.x() * first + v.y() * second + v.z() * third; };
  for (int axis = 0; axis < 3; ++axis) {
    for (int upper = 0; upper < 2; ++upper) {
      const int u = (axis + 1) % 3, v = (axis + 2) % 3;
      Vec_t vertices[4];
      for (int corner = 0; corner < 4; ++corner) {
        vertices[corner][axis] = upper ? 1. : -1.;
        vertices[corner][u]    = (corner == 1 || corner == 2) ? 1. : -1.;
        vertices[corner][v]    = corner >= 2 ? 1. : -1.;
        vertices[corner]       = transform(vertices[corner]);
      }
      if (!upper) std::swap(vertices[1], vertices[3]);
      builder.AddQuadrilateralFacet(vertices[0], vertices[1], vertices[2], vertices[3]);
    }
  }
  bool firstIsDegenerate = false;
  for (auto facet : builder.fFacets)
    firstIsDegenerate |= Abs(facet->fNormal.Dot(first)) < 1.e-8;
  VECGEOM_ASSERT(firstIsDegenerate);
  RNG::Instance().seed(66051);
  builder.Close();
  for (auto facet : builder.fFacets)
    VECGEOM_ASSERT(Abs(facet->fNormal.Dot(builder.fTestDir)) >= 1.e-8);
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
      for (const Precision offset : {Precision(-.9), Precision(-.6), Precision(-.2), Precision(0.), Precision(.2),
                                     Precision(.6), Precision(.9)}) {
        const Precision delta = offset * kTolerance;
        VECGEOM_ASSERT(solid->Inside(Vec_t(x + delta, 0., 0.)) == EInside::kSurface);
        VECGEOM_ASSERT(solid->Inside(Vec_t(x + delta / std::sqrt(2.), y + delta / std::sqrt(2.), 0.)) ==
                       EInside::kSurface);
        VECGEOM_ASSERT(solid->Inside(Vec_t(x + delta / std::sqrt(3.), y + delta / std::sqrt(3.),
                                           z + delta / std::sqrt(3.))) == EInside::kSurface);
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
          VECGEOM_ASSERT(!hit.fLeftBehind && ApproxEqual(normal, facet.fNormal));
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

void TestFlatReentrantPatch()
{
  using Vec = Vector3D<Precision>;
  UnplacedTessellated mesh;
  const Precision z = 16384., h = std::ldexp(Precision(1), -36);
  const Precision x[] = {-1., 0., 1., 1001.}, roof[] = {z, z, z + h, z + 501 * h};
  auto top    = [&](int i, Precision y) { return Vec(x[i], y, roof[i]); };
  auto bottom = [&](int i, Precision y) { return Vec(x[i], y, z - 2); };
  auto quad   = [&](Vec a, Vec b, Vec c, Vec d) {
    assert(mesh.AddTriangularFacet(a, b, c));
    assert(mesh.AddTriangularFacet(a, c, d));
  };
  for (int i = 0; i < 3; ++i) {
    quad(top(i, -1), top(i + 1, -1), top(i + 1, 1), top(i, 1));
    quad(bottom(i, 1), bottom(i + 1, 1), bottom(i + 1, -1), bottom(i, -1));
    quad(bottom(i, -1), bottom(i + 1, -1), top(i + 1, -1), top(i, -1));
    quad(bottom(i + 1, 1), bottom(i, 1), top(i, 1), top(i + 1, 1));
  }
  quad(bottom(0, 1), bottom(0, -1), top(0, -1), top(0, 1));
  quad(bottom(3, -1), bottom(3, 1), top(3, 1), top(3, -1));
  mesh.Close();
  assert(mesh.IsClosed() && mesh.GetStruct().fNFacets == 28);
  const Vec point(-.75, 0., z);
  assert(mesh.Inside(point) == kSurface);
  // The shallow reentrant roof fold is numerically flat. Outward and tangent
  // rays must share the walk's ownership instead of accepting both zero roots.
  for (Precision slope : {h / 4, Precision(0)}) {
    Vec direction(1., 0., slope);
    direction.Normalize();
    const Precision entry = mesh.DistanceToIn(point, direction), exit = mesh.DistanceToOut(point, direction);
    assert(!(entry == 0. && exit == 0.));
    assert(entry == 0. && exit > 0.);
    assert(ApproxEqual(exit, Precision(1001.75)));
  }
}

void TestExitOnReachedEdge()
{
  auto placed = test::MakeTessellatedIndentedTetrahedronTestSolid();
  const Vector3D<Precision> point(0x1.18aa316afd752p-1, 0x1p+0, 0x1.18aa316afd752p-1);
  const Vector3D<Precision> direction(-0x1.279a74590331dp-1, 0x1.279a74590331dp-1, 0x1.279a74590331dp-1);
  // The inward face's plane limit is zero, but the outward neighbour at the
  // reached edge still owns the exit. Entry retains its shared-edge decision.
  assert(placed->Inside(point) == kSurface);
  assert(placed->DistanceToIn(point, direction) == 0.);
  assert(placed->DistanceToOut(point, direction) == 0.);
}

// Numerically tangent band starts must resolve the finite face even with a bounded search.
void TestTangentBandExit()
{
  auto placed                          = test::MakeExtrudedMultiLayerTestSolid();
  const Vector3D<Precision> rays[2][2] = {{{0x1.27f47ee7bbe9ap+1, 0x1.d46995d2ca71ap+1, 0x1.7fef5ed48794ap+1},
                                           {-0x1.b099050a1b447p-1, -0x1.8ad3304ebe3ffp-2, -0x1.7ba3ae731964dp-2}},
                                          {{0x1.125ffb64e56c1p+2, 0x1.7a40a11daa747p+1, 0x1.cd2ebc10cce37p+1},
                                           {-0x1.9c5186e448e28p-2, -0x1.a8ac4f09cd4b9p-1, -0x1.8c75c6a06d773p-2}}};
  const Precision folds[]              = {0x1.02da5546e93b8p+2, 0x1.5ba1513fe6f4cp+2};
  int index                            = 0;
  for (auto const &ray : rays) {
    assert(placed->Inside(ray[0]) == kSurface);
    for (Precision limit : {Precision(1.), Precision(10.), Precision(kInfLength)}) {
      const auto exit = placed->DistanceToOut(ray[0], ray[1], limit);
      assert(exit == 0. || Abs(exit - folds[index]) < kTolerance);
      assert(placed->Inside(ray[0] + exit * ray[1]) != kOutside);
    }
    ++index;
    Vector3D<Precision> normal;
    assert(placed->Normal(ray[0], normal));
    for (Precision slope : {Precision(1.e-9), Precision(2.e-9)}) {
      const auto inward = (ray[1] - slope * normal).Unit();
      assert(placed->DistanceToOut(ray[0], inward) > Precision(0.01));
      assert(placed->DistanceToOut(ray[0], inward, Precision(0.01)) == Precision(0.01));
    }
  }
  // A numerically tangent inward start on/below the plane still has a real exit.
  const Vector3D<Precision> point(-0x1.0ecce1d8c4b38p+2, 0x1.81b2fe654ad6p+0, -0x1.bb33876312cep+0);
  const Vector3D<Precision> direction(0x1.6a09e667f3bcep-1, -0x0p+0, 0x1.6a09e667f3bccp-1);
  Vector3D<Precision> normal;
  assert(placed->Normal(point, normal));
  for (Precision depth : {Precision(0.), Precision(0.75 * kTolerance)}) {
    const auto start = point - depth * normal;
    const auto exit  = placed->DistanceToOut(start, direction);
    assert(exit > Precision(1.) && exit < kInfLength);
    assert(placed->DistanceToOut(start, direction, Precision(1.)) >= Precision(1.));
  }
}

void TestFullSurfaceBand()
{
  for (auto make : {test::MakeTessellatedOrbTestSolid, test::MakeTessellatedIndentedTetrahedronTestSolid}) {
    auto placed         = make();
    const auto &solid   = *static_cast<const UnplacedTessellated *>(placed->GetUnplacedVolume());
    const auto &runtime = solid.GetStruct();
    for (size_t i = 0; i < runtime.fNFacets; ++i) {
      const auto &facet = runtime.fFacets[i];
      test::CheckSurfaceBand(solid, (facet.fVertices[0] + facet.fVertices[1] + facet.fVertices[2]) / 3., facet.fNormal);
    }
  }
}

int main(int argc, char *argv[])
{
  TestExitOnReachedEdge();
  TestTangentBandExit();
  TestFlatReentrantPatch();
  TestFullSurfaceBand();

  TestTessellated<vecgeom::SimpleTessellated>();
  TestShiftedSafetyToIn();
  TestSharedFeatureParity();
  TestParityUncertaintyMargins();
  TestSurfaceBandClassification();
  TestShallowConcaveSupport();
  TestBoundedSupportCertification();
  TestNonParallelTestDirection();
  TestMultipleShellClassification();
  TestContainsSurfaceBand();
  TestAcuteFacetSurfaceBand();
  std::cout << "VecGeom Tessellated passed\n";

  return 0;
}
