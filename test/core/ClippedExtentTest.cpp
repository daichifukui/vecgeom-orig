// Purpose: Unit tests for clipped extent utility helpers and default fallback.

#undef NDEBUG

#include "VecGeom/base/FpeEnable.h"

#include "VecGeom/base/Assert.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBooleanVolume.h"
#include "VecGeom/volumes/UnplacedCone.h"
#include "VecGeom/volumes/UnplacedCutTube.h"
#include "VecGeom/volumes/UnplacedEllipsoid.h"
#include "VecGeom/volumes/UnplacedEllipticalCone.h"
#include "VecGeom/volumes/UnplacedEllipticalTube.h"
#include "VecGeom/volumes/UnplacedExtruded.h"
#include "VecGeom/volumes/UnplacedGenTrap.h"
#include "VecGeom/volumes/UnplacedHype.h"
#include "VecGeom/volumes/UnplacedHalfSpace.h"
#include "VecGeom/volumes/UnplacedOrb.h"
#include "VecGeom/volumes/UnplacedParaboloid.h"
#include "VecGeom/volumes/UnplacedParallelepiped.h"
#include "VecGeom/volumes/UnplacedPolyhedron.h"
#include "VecGeom/volumes/UnplacedGenericPolycone.h"
#include "VecGeom/volumes/UnplacedPolycone.h"
#include "VecGeom/volumes/UnplacedSExtruVolume.h"
#include "VecGeom/volumes/UnplacedSphere.h"
#include "VecGeom/volumes/UnplacedTessellated.h"
#include "VecGeom/volumes/UnplacedTet.h"
#include "VecGeom/volumes/UnplacedTorus2.h"
#include "VecGeom/volumes/UnplacedTrapezoid.h"
#include "VecGeom/volumes/UnplacedTube.h"
#include "VecGeom/volumes/UnplacedTrd.h"
#include "VecGeom/volumes/utilities/BoundingEnvelope.h"
#include "VecGeomTest/ApproxEqual.h"
#include "VecGeomTest/ShapeContractChecks.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using vecgeom::Axis;
using vecgeom::Precision;
using Vec_t = vecgeom::Vector3D<Precision>;

struct ClippedExtentQuery {
  Axis axis;
  vecgeom::VoxelLimits limits;
  vecgeom::Transformation3D transform;
};

struct ClippedExtentResult {
  bool exists   = false;
  Precision min = 0.;
  Precision max = 0.;
};

template <typename SolidT>
class FallbackSolid : public SolidT {
public:
  using SolidT::SolidT;

  bool CalculateClippedExtent(Axis axis, vecgeom::VoxelLimits const &limits, vecgeom::Transformation3D const &transform,
                              Precision &min, Precision &max) const override
  {
    return vecgeom::VUnplacedVolume::CalculateClippedExtent(axis, limits, transform, min, max);
  }
};

using FallbackBox = FallbackSolid<vecgeom::UnplacedBox>;

class UnderCoveredBox : public vecgeom::UnplacedBox {
public:
  using vecgeom::UnplacedBox::UnplacedBox;

  bool CalculateClippedExtent(Axis axis, vecgeom::VoxelLimits const &limits, vecgeom::Transformation3D const &transform,
                              Precision &min, Precision &max) const override
  {
    const bool result = vecgeom::VUnplacedVolume::CalculateClippedExtent(axis, limits, transform, min, max);
    if (result && axis == Axis::kX && max > 0.) max = 0.;
    return result;
  }
};

class UnclippedBox : public vecgeom::UnplacedBox {
public:
  using vecgeom::UnplacedBox::UnplacedBox;

  bool CalculateClippedExtent(Axis axis, vecgeom::VoxelLimits const &, vecgeom::Transformation3D const &transform,
                              Precision &min, Precision &max) const override
  {
    Vec_t local_min, local_max;
    Extent(local_min, local_max);
    const auto box  = vecgeom::TransformLocalAABBToMother(local_min, local_max, transform);
    const int index = vecgeom::AxisIndex(axis);
    min             = box.min[index];
    max             = box.max[index];
    return true;
  }
};

bool NearlyEqual(Precision lhs, Precision rhs, Precision tolerance = static_cast<Precision>(1.e-12))
{
  return vecgeom::Abs(lhs - rhs) <= tolerance;
}

ClippedExtentResult QueryClippedExtent(vecgeom::VUnplacedVolume const &unplaced, ClippedExtentQuery const &query)
{
  ClippedExtentResult result;
  result.exists = unplaced.CalculateClippedExtent(query.axis, query.limits, query.transform, result.min, result.max);
  return result;
}

bool MatchesReference(ClippedExtentResult const &reference, ClippedExtentResult const &actual)
{
  if (reference.exists != actual.exists) return false;
  if (!reference.exists) return true;
  return NearlyEqual(reference.min, actual.min) && NearlyEqual(reference.max, actual.max);
}

std::vector<ClippedExtentQuery> MakeConcurrentExtentQueries()
{
  std::vector<vecgeom::VoxelLimits> limits;
  limits.emplace_back();

  vecgeom::VoxelLimits centered;
  centered.AddLimit(Axis::kX, -2., 2.);
  centered.AddLimit(Axis::kY, -2.5, 2.5);
  limits.push_back(centered);

  vecgeom::VoxelLimits x_slab;
  x_slab.AddLimit(Axis::kX, 0.2, 1.8);
  limits.push_back(x_slab);

  vecgeom::VoxelLimits corner;
  corner.AddLimit(Axis::kX, 3.5, 4.5);
  corner.AddLimit(Axis::kY, 3.5, 4.5);
  corner.AddLimit(Axis::kZ, -0.25, 0.25);
  limits.push_back(corner);

  vecgeom::VoxelLimits far_voxel;
  far_voxel.AddLimit(Axis::kX, 18., 19.);
  far_voxel.AddLimit(Axis::kY, -19., -18.);
  far_voxel.AddLimit(Axis::kZ, 4., 5.);
  limits.push_back(far_voxel);

  std::vector<vecgeom::Transformation3D> transforms;
  transforms.push_back(vecgeom::Transformation3D::kIdentity);
  transforms.emplace_back(0.3, -0.4, 0.7);
  transforms.emplace_back(0.5, -0.25, 1., 15., 20., 35.);

  std::vector<ClippedExtentQuery> queries;
  queries.reserve(limits.size() * transforms.size() * 3);
  for (auto const &limits_entry : limits) {
    for (auto const &transform : transforms) {
      for (int axis = 0; axis < 3; ++axis) {
        queries.push_back({vecgeom::AxisFromIndex(axis), limits_entry, transform});
      }
    }
  }
  return queries;
}

void CheckConcurrentClippedExtent(char const *name, vecgeom::VUnplacedVolume const &reference,
                                  vecgeom::VUnplacedVolume const &parallel)
{
  auto queries = MakeConcurrentExtentQueries();
  std::vector<ClippedExtentResult> references;
  references.reserve(queries.size());
  for (auto const &query : queries) {
    references.push_back(QueryClippedExtent(reference, query));
  }

  constexpr size_t repetitions    = 128;
  const unsigned hardware_threads = std::thread::hardware_concurrency();
  const size_t worker_threads     = hardware_threads == 0 ? 2 : hardware_threads;
  const size_t thread_count       = std::min<size_t>(8, std::max<size_t>(2, worker_threads));
  const size_t total_jobs         = queries.size() * repetitions;

  // The parallel BVH builder calls CalculateClippedExtent concurrently on
  // shared solid instances. This check compares against a serial reference on
  // an equivalent instance so any lazy mutable state or data race becomes a
  // deterministic result mismatch in this test.
  std::atomic<size_t> next_job{0};
  std::atomic<bool> failed{false};
  std::mutex failure_mutex;
  std::string failure;

  auto worker = [&]() {
    while (!failed.load(std::memory_order_relaxed)) {
      const size_t job = next_job.fetch_add(1, std::memory_order_relaxed);
      if (job >= total_jobs) break;

      const size_t query_index = job % queries.size();
      const auto actual        = QueryClippedExtent(parallel, queries[query_index]);
      if (!MatchesReference(references[query_index], actual)) {
        if (!failed.exchange(true, std::memory_order_relaxed)) {
          std::lock_guard<std::mutex> lock(failure_mutex);
          std::ostringstream os;
          os << "Concurrent CalculateClippedExtent mismatch for " << name << ", query " << query_index << ", axis "
             << vecgeom::AxisIndex(queries[query_index].axis) << ": expected exists=" << references[query_index].exists
             << " min=" << references[query_index].min << " max=" << references[query_index].max
             << ", got exists=" << actual.exists << " min=" << actual.min << " max=" << actual.max;
          failure = os.str();
        }
        break;
      }
    }
  };

  std::vector<std::thread> threads;
  threads.reserve(thread_count);
  for (size_t i = 0; i < thread_count; ++i) {
    threads.emplace_back(worker);
  }
  for (auto &thread : threads) {
    thread.join();
  }

  if (!failure.empty()) std::cerr << failure << '\n';
  VECGEOM_ASSERT(failure.empty());
}

vecgeom::ClippedBox QueryClippedBox(vecgeom::VUnplacedVolume const &unplaced, vecgeom::VoxelLimits const &limits,
                                    vecgeom::Transformation3D const &transform)
{
  Precision min_values[3] = {0., 0., 0.};
  Precision max_values[3] = {0., 0., 0.};
  for (int axis = 0; axis < 3; ++axis) {
    if (!unplaced.CalculateClippedExtent(vecgeom::AxisFromIndex(axis), limits, transform, min_values[axis],
                                         max_values[axis]))
      return {};
  }
  return vecgeom::ClippedBox(Vec_t(min_values[0], min_values[1], min_values[2]),
                             Vec_t(max_values[0], max_values[1], max_values[2]));
}

void CheckVoxelLimits()
{
  vecgeom::VoxelLimits unlimited;
  VECGEOM_ASSERT(!unlimited.IsLimited());
  VECGEOM_ASSERT(unlimited.Inside(Vec_t(-100., 20., 3.)));

  vecgeom::VoxelLimits limits;
  limits.AddLimit(Axis::kX, -1., 2.);
  limits.AddLimit(Axis::kY, 0., 4.);
  limits.AddLimit(Axis::kX, 0., 1.);
  VECGEOM_ASSERT(limits.IsLimited(Axis::kX));
  VECGEOM_ASSERT(limits.IsLimited());
  VECGEOM_ASSERT(NearlyEqual(limits.Min(Axis::kX), 0.));
  VECGEOM_ASSERT(NearlyEqual(limits.Max(Axis::kX), 1.));
  VECGEOM_ASSERT(limits.Inside(Vec_t(0., 2., -100.)));
  VECGEOM_ASSERT(limits.Inside(Vec_t(1., 4., 100.)));
  VECGEOM_ASSERT(!limits.Inside(Vec_t(-0.1, 2., 0.)));
  VECGEOM_ASSERT(!limits.Inside(Vec_t(0.5, 5., 0.)));

  Vec_t start(-2., 2., 0.);
  Vec_t end(2., 2., 0.);
  VECGEOM_ASSERT(limits.ClipSegment(start, end));
  VECGEOM_ASSERT(NearlyEqual(start.x(), 0.));
  VECGEOM_ASSERT(NearlyEqual(end.x(), 1.));
  VECGEOM_ASSERT(NearlyEqual(start.y(), 2.));
  VECGEOM_ASSERT(NearlyEqual(end.y(), 2.));

  Vec_t miss_start(-2., 5., 0.);
  Vec_t miss_end(2., 5., 0.);
  VECGEOM_ASSERT(!limits.ClipSegment(miss_start, miss_end));

  vecgeom::VoxelLimits empty;
  empty.AddLimit(Axis::kZ, 5., 4.);
  VECGEOM_ASSERT(empty.IsEmpty());
  VECGEOM_ASSERT(!empty.Inside(Vec_t(0., 0., 4.5)));
}

void CheckEnvelopeAABB()
{
  const vecgeom::BoundingEnvelope envelope(Vec_t(-1., -2., -3.), Vec_t(1., 2., 3.));
  vecgeom::VoxelLimits limits;
  limits.AddLimit(Axis::kX, 0., 0.5);
  limits.AddLimit(Axis::kY, -1., 1.);

  const auto box = envelope.CalculateClippedBox(limits, vecgeom::Transformation3D::kIdentity, 0.);
  VECGEOM_ASSERT(box.exists);
  VECGEOM_ASSERT(NearlyEqual(box.min.x(), 0.));
  VECGEOM_ASSERT(NearlyEqual(box.max.x(), 0.5));
  VECGEOM_ASSERT(NearlyEqual(box.min.y(), -1.));
  VECGEOM_ASSERT(NearlyEqual(box.max.y(), 1.));
  VECGEOM_ASSERT(NearlyEqual(box.min.z(), -3.));
  VECGEOM_ASSERT(NearlyEqual(box.max.z(), 3.));

  vecgeom::VoxelLimits outside;
  outside.AddLimit(Axis::kZ, 4., 5.);
  Precision min = 0., max = 0.;
  VECGEOM_ASSERT(!envelope.CalculateExtent(Axis::kZ, outside, vecgeom::Transformation3D::kIdentity, min, max, 0.));
}

void CheckEnvelopePrism()
{
  const Vec_t lower[] = {Vec_t(0., 0., 0.), Vec_t(2., 0., 0.), Vec_t(0., 2., 0.)};
  const Vec_t upper[] = {Vec_t(0., 0., 2.), Vec_t(2., 0., 2.), Vec_t(0., 2., 2.)};
  vecgeom::BoundingEnvelope envelope;
  envelope.AddLocalPrism(lower, 3, upper, 3);

  vecgeom::VoxelLimits limits;
  limits.AddLimit(Axis::kX, 0.5, 1.);
  limits.AddLimit(Axis::kY, 0.25, 0.75);

  const auto box = envelope.CalculateClippedBox(limits, vecgeom::Transformation3D::kIdentity, 0.);
  VECGEOM_ASSERT(box.exists);
  VECGEOM_ASSERT(NearlyEqual(box.min.x(), 0.5));
  VECGEOM_ASSERT(NearlyEqual(box.max.x(), 1.));
  VECGEOM_ASSERT(NearlyEqual(box.min.y(), 0.25));
  VECGEOM_ASSERT(NearlyEqual(box.max.y(), 0.75));
  VECGEOM_ASSERT(NearlyEqual(box.min.z(), 0.));
  VECGEOM_ASSERT(NearlyEqual(box.max.z(), 2.));
}

void CheckEnvelopeConvexPolyhedron()
{
  const Vec_t vertices[]         = {Vec_t(0., 0., 0.), Vec_t(2., 0., 0.), Vec_t(0., 2., 0.), Vec_t(0., 0., 2.)};
  constexpr int face_counts[]    = {3, 3, 3, 3};
  constexpr int face_indices[]   = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2};
  constexpr int face_index_count = sizeof(face_indices) / sizeof(face_indices[0]);
  vecgeom::BoundingEnvelope envelope;
  envelope.AddLocalConvexPolyhedron(vertices, 4, face_indices, face_index_count, face_counts, 4);

  vecgeom::VoxelLimits limits;
  limits.AddLimit(Axis::kX, 0.5, 1.);
  limits.AddLimit(Axis::kY, 0.25, 0.75);

  const auto box = envelope.CalculateClippedBox(limits, vecgeom::Transformation3D::kIdentity, 0.);
  VECGEOM_ASSERT(box.exists);
  VECGEOM_ASSERT(NearlyEqual(box.min.x(), 0.5));
  VECGEOM_ASSERT(NearlyEqual(box.max.x(), 1.));
  VECGEOM_ASSERT(NearlyEqual(box.min.y(), 0.25));
  VECGEOM_ASSERT(NearlyEqual(box.max.y(), 0.75));
  VECGEOM_ASSERT(NearlyEqual(box.min.z(), 0.));
  VECGEOM_ASSERT(NearlyEqual(box.max.z(), 1.25));
}

void CheckFallbackMatchesABBoxManager()
{
  FallbackBox unplaced(2., 3., 4.);
  vecgeom::LogicalVolume logical("fallback-box", &unplaced);
  vecgeom::Transformation3D transform(10., -20., 30., 15., 25., 35.);
  vecgeom::VPlacedVolume const *placed = logical.Place(&transform);

  Vec_t bbox_min, bbox_max;
  vecgeom::ABBoxManager<Precision>::ComputeABBox(placed, &bbox_min, &bbox_max);

  vecgeom::VoxelLimits unlimited;
  for (int axis = 0; axis < 3; ++axis) {
    Precision min = 0., max = 0.;
    VECGEOM_ASSERT(unplaced.CalculateClippedExtent(vecgeom::AxisFromIndex(axis), unlimited, transform, min, max));
    VECGEOM_ASSERT(NearlyEqual(min, bbox_min[axis]));
    VECGEOM_ASSERT(NearlyEqual(max, bbox_max[axis]));
  }

  vecgeom::VoxelLimits slab;
  slab.AddLimit(Axis::kX, bbox_min.x() + 0.25 * (bbox_max.x() - bbox_min.x()),
                bbox_min.x() + 0.5 * (bbox_max.x() - bbox_min.x()));
  Precision min = 0., max = 0.;
  VECGEOM_ASSERT(unplaced.CalculateClippedExtent(Axis::kX, slab, transform, min, max));
  VECGEOM_ASSERT(NearlyEqual(min, slab.Min(Axis::kX)));
  VECGEOM_ASSERT(NearlyEqual(max, slab.Max(Axis::kX)));

  vecgeom::VoxelLimits outside;
  outside.AddLimit(Axis::kX, bbox_max.x() + 1., bbox_max.x() + 2.);
  VECGEOM_ASSERT(!unplaced.CalculateClippedExtent(Axis::kX, outside, transform, min, max));
}

template <typename ExactSolidT, typename FallbackSolidT>
void CheckExactExtentTighterThanFallback(ExactSolidT &exact, FallbackSolidT &fallback)
{
  vecgeom::Transformation3D transform(0., 0., 0., 0., 0., 35.);

  Vec_t local_min, local_max;
  exact.Extent(local_min, local_max);
  const auto fallback_aabb = vecgeom::TransformLocalAABBToMother(local_min, local_max, transform);
  const Precision width    = static_cast<Precision>(0.05) * (fallback_aabb.max.x() - fallback_aabb.min.x());
  const Precision center   = static_cast<Precision>(0.5) * (fallback_aabb.min.x() + fallback_aabb.max.x());

  vecgeom::VoxelLimits slab;
  slab.AddLimit(Axis::kX, center - width, center + width);

  const auto exact_box    = QueryClippedBox(exact, slab, transform);
  const auto fallback_box = QueryClippedBox(fallback, slab, transform);
  VECGEOM_ASSERT(exact_box.exists);
  VECGEOM_ASSERT(fallback_box.exists);

  const Precision exact_y_width    = exact_box.max.y() - exact_box.min.y();
  const Precision fallback_y_width = fallback_box.max.y() - fallback_box.min.y();
  VECGEOM_ASSERT(exact_y_width < fallback_y_width - static_cast<Precision>(0.1));
}

void CheckBoxExactExtentTighterThanFallback()
{
  vecgeom::UnplacedBox exact(1., 2., 3.);
  FallbackBox fallback(1., 2., 3.);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckTrdExactExtentTighterThanFallback()
{
  vecgeom::GenericUnplacedTrd exact(2., 1., 1.5, 2.5, 3.);
  FallbackSolid<vecgeom::GenericUnplacedTrd> fallback(2., 1., 1.5, 2.5, 3.);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckTrapezoidExactExtentTighterThanFallback()
{
  vecgeom::UnplacedTrapezoid exact(3., 0.15, 0.4, 1.5, 1., 1.4, 0.1, 2., 1.2, 1.8, 0.2);
  FallbackSolid<vecgeom::UnplacedTrapezoid> fallback(3., 0.15, 0.4, 1.5, 1., 1.4, 0.1, 2., 1.2, 1.8, 0.2);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckParallelepipedExactExtentTighterThanFallback()
{
  vecgeom::UnplacedParallelepiped exact(1.5, 2., 3., 0.3, 0.2, 0.4);
  FallbackSolid<vecgeom::UnplacedParallelepiped> fallback(1.5, 2., 3., 0.3, 0.2, 0.4);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckTetExactExtentTighterThanFallback()
{
  const Vec_t p0(-1.5, -1., -2.);
  const Vec_t p1(2., -0.5, -1.);
  const Vec_t p2(-0.5, 2., 0.5);
  const Vec_t p3(0.25, -0.25, 3.);
  vecgeom::UnplacedTet exact(p0, p1, p2, p3);
  FallbackSolid<vecgeom::UnplacedTet> fallback(p0, p1, p2, p3);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckSExtruConcaveExtentTighterThanFallback()
{
  constexpr int nvertices = 6;
  Precision x[nvertices]  = {-4., 4., 4., 1., 1., -4.};
  Precision y[nvertices]  = {-4., -4., -1., -1., 4., 4.};
  vecgeom::UnplacedSExtruVolume exact(nvertices, x, y, -5., 10.);
  FallbackSolid<vecgeom::UnplacedSExtruVolume> fallback(nvertices, x, y, -5., 10.);

  vecgeom::VoxelLimits slab;
  slab.AddLimit(Axis::kX, 2., 3.);
  const auto exact_box    = QueryClippedBox(exact, slab, vecgeom::Transformation3D::kIdentity);
  const auto fallback_box = QueryClippedBox(fallback, slab, vecgeom::Transformation3D::kIdentity);
  VECGEOM_ASSERT(exact_box.exists);
  VECGEOM_ASSERT(fallback_box.exists);
  VECGEOM_ASSERT(exact_box.max.y() < 0.);
  VECGEOM_ASSERT(fallback_box.max.y() > 3.);
}

void CheckExtrudedConcaveExtentTighterThanFallback()
{
  constexpr int nvertices                  = 6;
  constexpr int nsections                  = 3;
  vecgeom::XtruVertex2 vertices[nvertices] = {{-4., -4.}, {4., -4.}, {4., -1.}, {1., -1.}, {1., 4.}, {-4., 4.}};
  vecgeom::XtruSection sections[nsections];
  sections[0].fOrigin.Set(0., 0., -5.);
  sections[0].fScale = 1.;
  sections[1].fOrigin.Set(0., 0., 0.);
  sections[1].fScale = 0.8;
  sections[2].fOrigin.Set(0., 0., 5.);
  sections[2].fScale = 1.5;

  vecgeom::UnplacedExtruded exact(nvertices, vertices, nsections, sections);
  FallbackSolid<vecgeom::UnplacedExtruded> fallback(nvertices, vertices, nsections, sections);

  vecgeom::VoxelLimits slab;
  slab.AddLimit(Axis::kX, 2.5, 3.);
  const auto exact_box    = QueryClippedBox(exact, slab, vecgeom::Transformation3D::kIdentity);
  const auto fallback_box = QueryClippedBox(fallback, slab, vecgeom::Transformation3D::kIdentity);
  VECGEOM_ASSERT(exact_box.exists);
  VECGEOM_ASSERT(fallback_box.exists);
  VECGEOM_ASSERT(exact_box.max.y() < 0.);
  VECGEOM_ASSERT(fallback_box.max.y() > 5.);
}

void CheckGenTrapPlanarExactExtentTighterThanFallback()
{
  Precision vx[8] = {-2., -1.5, 2.5, 1., -1., -2.5, 1.5, 2.};
  Precision vy[8] = {-1.5, 2., 1., -2., -1., 1.5, 2., -1.5};
  vecgeom::UnplacedGenTrap exact(vx, vy, 3.);
  FallbackSolid<vecgeom::UnplacedGenTrap> fallback(vx, vy, 3.);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckGenTrapTwistedEnvelopeTighterThanFallback()
{
  Precision vx[8] = {-3., -2.5, 3., 2.5, -2., -2., 2., 2.};
  Precision vy[8] = {-2.5, 3., 2.5, -3., -2., 2., 2., -2.};
  vecgeom::UnplacedGenTrap exact(vx, vy, 5.);
  FallbackSolid<vecgeom::UnplacedGenTrap> fallback(vx, vy, 5.);
  CheckExactExtentTighterThanFallback(exact, fallback);
}

void CheckPolyhedronPhiCutExtentRejectsFallbackVoxel()
{
  constexpr int nplanes        = 5;
  Precision zplanes[nplanes]   = {-4., -1., 0., 1., 4.};
  Precision rinner[nplanes]    = {1., 0.75, 0.5, 0.75, 1.};
  Precision router[nplanes]    = {1.5, 1.5, 1.5, 1.5, 1.5};
  constexpr Precision phistart = 15. * vecgeom::kDegToRad;
  constexpr Precision phidelta = 340. * vecgeom::kDegToRad;

  vecgeom::UnplacedPolyhedron exact(phistart, phidelta, 5, nplanes, zplanes, rinner, router);
  FallbackSolid<vecgeom::UnplacedPolyhedron> fallback(phistart, phidelta, 5, nplanes, zplanes, rinner, router);

  // The native phi-cut envelope rejects this missing-wedge voxel; the local
  // AABB fallback still overlaps it.
  vecgeom::VoxelLimits missing_phi_voxel;
  missing_phi_voxel.AddLimit(Axis::kX, 1.2, 1.4);
  missing_phi_voxel.AddLimit(Axis::kY, -0.02, 0.02);
  missing_phi_voxel.AddLimit(Axis::kZ, -0.5, 0.5);

  VECGEOM_ASSERT(!QueryClippedBox(exact, missing_phi_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, missing_phi_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckConeCircularExtentRejectsFallbackVoxel()
{
  using Cone = vecgeom::SUnplacedCone<vecgeom::ConeTypes::UniversalCone>;
  Cone exact(0., 5., 0., 3., 2., 0., vecgeom::kTwoPi);
  FallbackSolid<Cone> fallback(0., 5., 0., 3., 2., 0., vecgeom::kTwoPi);

  // This corner voxel is outside the circular cone section but inside the local
  // AABB fallback.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -1.8, -1.5);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckCutTubeCircularExtentRejectsFallbackVoxel()
{
  const Vec_t bottom_normal(0.2, 0., -1.);
  const Vec_t top_normal(-0.2, 0., 1.);
  vecgeom::UnplacedCutTube exact(0., 5., 2., 0., vecgeom::kTwoPi, bottom_normal, top_normal);
  FallbackSolid<vecgeom::UnplacedCutTube> fallback(0., 5., 2., 0., vecgeom::kTwoPi, bottom_normal, top_normal);

  // This corner voxel is outside the circular cut-tube section but inside the
  // slanted-plane local AABB fallback.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckOrbSphericalExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedOrb exact(5.);
  FallbackSolid<vecgeom::UnplacedOrb> fallback(5.);

  // This corner voxel is outside the spherical orb but inside the local AABB
  // fallback.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckSphereSphericalExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedSphere exact(1., 5., 0., vecgeom::kTwoPi, 0., vecgeom::kPi);
  FallbackSolid<vecgeom::UnplacedSphere> fallback(1., 5., 0., vecgeom::kTwoPi, 0., vecgeom::kPi);

  // The full-angular spherical shell uses the outer spherical envelope; the
  // transformed local AABB fallback still covers this corner voxel.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckEllipsoidEllipticExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedEllipsoid exact(3., 4., 5., -4.5, 3.5);
  FallbackSolid<vecgeom::UnplacedEllipsoid> fallback(3., 4., 5., -4.5, 3.5);

  // The elliptical envelope rejects this x/y corner voxel; the transformed
  // local AABB fallback still covers it.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 2.8, 2.95);
  corner_voxel.AddLimit(Axis::kY, 3.7, 3.9);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckEllipticalTubeExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedEllipticalTube exact(5., 4., 1.);
  FallbackSolid<vecgeom::UnplacedEllipticalTube> fallback(5., 4., 1.);

  // The elliptical cylinder envelope rejects this x/y corner voxel; the
  // transformed local AABB fallback still covers it.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.8, 4.95);
  corner_voxel.AddLimit(Axis::kY, 3.7, 3.9);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckEllipticalConeExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedEllipticalCone exact(0.5, 0.4, 10., 5.);
  FallbackSolid<vecgeom::UnplacedEllipticalCone> fallback(0.5, 0.4, 10., 5.);

  // The elliptical frustum envelope rejects this lower-end x/y corner voxel;
  // the transformed local AABB fallback still covers it.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 7.1, 7.3);
  corner_voxel.AddLimit(Axis::kY, 5.4, 5.7);
  corner_voxel.AddLimit(Axis::kZ, -4.8, -4.6);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckParaboloidCircularExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedParaboloid exact(6., 10., 10.);
  FallbackSolid<vecgeom::UnplacedParaboloid> fallback(6., 10., 10.);

  // The conservative circular envelope rejects this x/y corner voxel; the
  // transformed local AABB fallback still covers it.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 8.8, 9.2);
  corner_voxel.AddLimit(Axis::kY, 8.8, 9.2);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckHypeCircularExtentRejectsFallbackVoxel()
{
  using Hype = vecgeom::GenericUnplacedHype;
  Hype exact(5., 20., vecgeom::kPi / 6., vecgeom::kPi / 3., 50.);
  FallbackSolid<Hype> fallback(5., 20., vecgeom::kPi / 6., vecgeom::kPi / 3., 50.);

  // The conservative circular envelope rejects this x/y corner voxel; the
  // transformed local AABB fallback still covers it.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 78., 80.);
  corner_voxel.AddLimit(Axis::kY, 78., 80.);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckTorusBoundingTubeExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedTorus2 exact(0., 10., 30., 0., vecgeom::kTwoPi);
  FallbackSolid<vecgeom::UnplacedTorus2> fallback(0., 10., 30., 0., vecgeom::kTwoPi);

  // The annular bounding-tube envelope rejects this central-hole voxel; the
  // transformed local AABB fallback still covers it.
  vecgeom::VoxelLimits central_hole_voxel;
  central_hole_voxel.AddLimit(Axis::kX, -2., 2.);
  central_hole_voxel.AddLimit(Axis::kY, -2., 2.);
  central_hole_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, central_hole_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, central_hole_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckTubeCircularExtentRejectsFallbackVoxel()
{
  using Tube = vecgeom::SUnplacedTube<vecgeom::TubeTypes::UniversalTube>;
  Tube exact(0., 5., 2., 0., vecgeom::kTwoPi);
  FallbackSolid<Tube> fallback(0., 5., 2., 0., vecgeom::kTwoPi);

  // This corner voxel is outside the circular tube section but inside the local
  // AABB fallback.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckPolyconeCircularExtentRejectsFallbackVoxel()
{
  constexpr int nplanes   = 3;
  Precision z[nplanes]    = {-2., 0., 2.};
  Precision rmin[nplanes] = {0., 0., 0.};
  Precision rmax[nplanes] = {5., 5., 5.};
  using Polycone          = vecgeom::SUnplacedPolycone<vecgeom::ConeTypes::UniversalCone>;
  Polycone exact(0., vecgeom::kTwoPi, nplanes, z, rmin, rmax);
  FallbackSolid<Polycone> fallback(0., vecgeom::kTwoPi, nplanes, z, rmin, rmax);

  // This corner voxel is outside the circular section but inside the local
  // AABB fallback.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckGenericPolyconeCircularExtentRejectsFallbackVoxel()
{
  constexpr int num_rz = 10;
  Precision r[num_rz]  = {1., 5., 3., 4., 9., 9., 3., 3., 2., 1.};
  Precision z[num_rz]  = {0., 1., 2., 3., 0., 5., 4., 3., 2., 1.};
  vecgeom::UnplacedGenericPolycone exact(0., vecgeom::kTwoPi, num_rz, r, z);
  FallbackSolid<vecgeom::UnplacedGenericPolycone> fallback(0., vecgeom::kTwoPi, num_rz, r, z);

  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 8., 8.5);
  corner_voxel.AddLimit(Axis::kY, 8., 8.5);
  corner_voxel.AddLimit(Axis::kZ, 2., 3.);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckTessellatedUsesGeant4BoundingBoxPolicy()
{
  vecgeom::UnplacedTessellated tessellated;
  constexpr Precision radius = 5.;
  const Vec_t px(radius, 0., 0.);
  const Vec_t nx(-radius, 0., 0.);
  const Vec_t py(0., radius, 0.);
  const Vec_t ny(0., -radius, 0.);
  const Vec_t pz(0., 0., radius);
  const Vec_t nz(0., 0., -radius);

  tessellated.AddTriangularFacet(px, py, pz);
  tessellated.AddTriangularFacet(py, nx, pz);
  tessellated.AddTriangularFacet(nx, ny, pz);
  tessellated.AddTriangularFacet(ny, px, pz);
  tessellated.AddTriangularFacet(py, px, nz);
  tessellated.AddTriangularFacet(nx, py, nz);
  tessellated.AddTriangularFacet(ny, nx, nz);
  tessellated.AddTriangularFacet(px, ny, nz);
  tessellated.Close();

  // Geant4's active Tessellated extent clips the full mesh bounding box, not
  // the disabled facet-pyramid envelope. This AABB corner voxel is outside the
  // octahedron but must still be reported by the conservative policy.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  const auto box = QueryClippedBox(tessellated, corner_voxel, vecgeom::Transformation3D::kIdentity);
  VECGEOM_ASSERT(box.exists);
  VECGEOM_ASSERT(NearlyEqual(box.min.x(), 4.4));
  VECGEOM_ASSERT(NearlyEqual(box.max.x(), 4.7));
  VECGEOM_ASSERT(NearlyEqual(box.min.y(), 4.4));
  VECGEOM_ASSERT(NearlyEqual(box.max.y(), 4.7));
}

void CheckHalfSpaceExtentClipsLimitsWithoutTransformingUnboundedBox()
{
  vecgeom::UnplacedHalfSpace halfspace(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));
  vecgeom::VoxelLimits limits;
  limits.AddLimit(Axis::kX, 1., 2.);
  limits.AddLimit(Axis::kY, -2., -1.);
  limits.AddLimit(Axis::kZ, 3., 4.);

  const auto box = QueryClippedBox(halfspace, limits, vecgeom::Transformation3D(1., 2., 3., 15., 25., 35.));
  VECGEOM_ASSERT(box.exists);
  VECGEOM_ASSERT(NearlyEqual(box.min.x(), 1.));
  VECGEOM_ASSERT(NearlyEqual(box.max.x(), 2.));
  VECGEOM_ASSERT(NearlyEqual(box.min.y(), -2.));
  VECGEOM_ASSERT(NearlyEqual(box.max.y(), -1.));
  VECGEOM_ASSERT(NearlyEqual(box.min.z(), 3.));
  VECGEOM_ASSERT(NearlyEqual(box.max.z(), 4.));
}

void CheckHalfSpaceExtentHandlesEmptyAndPartialLimits()
{
  vecgeom::UnplacedHalfSpace halfspace(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));

  vecgeom::VoxelLimits empty;
  empty.AddLimit(Axis::kY, 2., 1.);
  Precision min = 0.;
  Precision max = 0.;
  VECGEOM_ASSERT(!halfspace.CalculateClippedExtent(Axis::kX, empty, vecgeom::Transformation3D::kIdentity, min, max));

  vecgeom::VoxelLimits x_slab;
  x_slab.AddLimit(Axis::kX, -3., -2.);
  VECGEOM_ASSERT(halfspace.CalculateClippedExtent(Axis::kX, x_slab, vecgeom::Transformation3D(1., 2., 3.), min, max));
  VECGEOM_ASSERT(NearlyEqual(min, -3.));
  VECGEOM_ASSERT(NearlyEqual(max, -2.));
  VECGEOM_ASSERT(halfspace.CalculateClippedExtent(Axis::kY, x_slab, vecgeom::Transformation3D(1., 2., 3.), min, max));
  VECGEOM_ASSERT(min == -vecgeom::kInfLength);
  VECGEOM_ASSERT(max == vecgeom::kInfLength);
}

void CheckBooleanUnionHalfSpaceExtentClipsFiniteVoxel()
{
  vecgeom::UnplacedBox box(5., 5., 5.);
  vecgeom::UnplacedHalfSpace halfspace(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));
  vecgeom::LogicalVolume box_logical("boolean_union_halfspace_box", &box);
  vecgeom::LogicalVolume halfspace_logical("boolean_union_halfspace_cutter", &halfspace);
  auto *box_placed       = box_logical.Place();
  auto *halfspace_placed = halfspace_logical.Place();

  vecgeom::UnplacedBooleanVolume<vecgeom::kUnion> union_volume(vecgeom::kUnion, box_placed, halfspace_placed);
  vecgeom::VoxelLimits finite_voxel;
  finite_voxel.AddLimit(Axis::kX, -1.5, -1.);
  finite_voxel.AddLimit(Axis::kY, 0.5, 1.);
  finite_voxel.AddLimit(Axis::kZ, -2., -1.5);

  const auto clipped = QueryClippedBox(union_volume, finite_voxel, vecgeom::Transformation3D::kIdentity);
  VECGEOM_ASSERT(clipped.exists);
  VECGEOM_ASSERT(std::isfinite(clipped.min.x()) && std::isfinite(clipped.max.x()));
  VECGEOM_ASSERT(std::isfinite(clipped.min.y()) && std::isfinite(clipped.max.y()));
  VECGEOM_ASSERT(std::isfinite(clipped.min.z()) && std::isfinite(clipped.max.z()));
  VECGEOM_ASSERT(NearlyEqual(clipped.min.x(), -1.5));
  VECGEOM_ASSERT(NearlyEqual(clipped.max.x(), -1.));
  VECGEOM_ASSERT(NearlyEqual(clipped.min.y(), 0.5));
  VECGEOM_ASSERT(NearlyEqual(clipped.max.y(), 1.));
  VECGEOM_ASSERT(NearlyEqual(clipped.min.z(), -2.));
  VECGEOM_ASSERT(NearlyEqual(clipped.max.z(), -1.5));
}

void CheckBooleanIntersectionHalfSpaceExtentCoversRealVoxel()
{
  vecgeom::UnplacedBox box(5., 5., 5.);
  vecgeom::UnplacedHalfSpace halfspace(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));
  vecgeom::LogicalVolume box_logical("boolean_intersection_halfspace_box", &box);
  vecgeom::LogicalVolume halfspace_logical("boolean_intersection_halfspace_cutter", &halfspace);
  auto *box_placed       = box_logical.Place();
  auto *halfspace_placed = halfspace_logical.Place();

  vecgeom::UnplacedBooleanVolume<vecgeom::kIntersection> intersection(vecgeom::kIntersection, box_placed,
                                                                      halfspace_placed);
  vecgeom::VoxelLimits real_voxel;
  real_voxel.AddLimit(Axis::kX, -0.25, 0.25);
  real_voxel.AddLimit(Axis::kY, -0.25, 0.25);
  real_voxel.AddLimit(Axis::kZ, -1., -0.5);

  // The half-space is unbounded, so its clipped extent must over-cover the
  // voxel instead of using the overflowing transformed-AABB fallback.
  const auto clipped = QueryClippedBox(intersection, real_voxel, vecgeom::Transformation3D::kIdentity);
  VECGEOM_ASSERT(clipped.exists);
  VECGEOM_ASSERT(NearlyEqual(clipped.min.z(), -1.));
  VECGEOM_ASSERT(NearlyEqual(clipped.max.z(), -0.5));
}

void CheckBooleanIntersectionTransformedHalfSpaceOperand()
{
  vecgeom::UnplacedBox box(5., 5., 5.);
  vecgeom::UnplacedHalfSpace halfspace(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));
  vecgeom::LogicalVolume box_logical("boolean_intersection_transformed_halfspace_box", &box);
  vecgeom::LogicalVolume halfspace_logical("boolean_intersection_transformed_halfspace_cutter", &halfspace);
  vecgeom::Transformation3D halfspace_transform(1., 2., 3., 15., 25., 35.);
  auto *halfspace_placed = halfspace_logical.Place(&halfspace_transform);
  auto *box_placed       = box_logical.Place();

  vecgeom::UnplacedBooleanVolume<vecgeom::kIntersection> intersection(vecgeom::kIntersection, halfspace_placed,
                                                                      box_placed);
  vecgeom::VoxelLimits real_voxel;
  real_voxel.AddLimit(Axis::kX, -0.25, 0.25);
  real_voxel.AddLimit(Axis::kY, -0.25, 0.25);
  real_voxel.AddLimit(Axis::kZ, -1., -0.5);

  const auto clipped = QueryClippedBox(intersection, real_voxel, vecgeom::Transformation3D::kIdentity);
  VECGEOM_ASSERT(clipped.exists);
  VECGEOM_ASSERT(NearlyEqual(clipped.min.z(), -1.));
  VECGEOM_ASSERT(NearlyEqual(clipped.max.z(), -0.5));
}

void CheckBooleanSubtractionLeftExtentRejectsFallbackVoxel()
{
  vecgeom::UnplacedOrb left(5.);
  vecgeom::UnplacedBox right(1., 1., 1.);
  vecgeom::LogicalVolume left_logical("boolean_subtraction_left", &left);
  vecgeom::LogicalVolume right_logical("boolean_subtraction_right", &right);
  auto *left_placed  = left_logical.Place();
  auto *right_placed = right_logical.Place();

  using BooleanSubtraction = vecgeom::UnplacedBooleanVolume<vecgeom::kSubtraction>;
  BooleanSubtraction exact(vecgeom::kSubtraction, left_placed, right_placed);
  FallbackSolid<BooleanSubtraction> fallback(vecgeom::kSubtraction, left_placed, right_placed);

  // Subtraction cannot extend beyond the left operand. The native Boolean
  // clipped extent rejects this spherical-corner voxel; the Boolean AABB
  // fallback still sees the left operand box.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckBooleanUnionCombinesOperandExtents()
{
  vecgeom::UnplacedOrb left(5.);
  vecgeom::UnplacedOrb right(5.);
  vecgeom::LogicalVolume left_logical("boolean_union_left", &left);
  vecgeom::LogicalVolume right_logical("boolean_union_right", &right);
  vecgeom::Transformation3D left_transform(-8., 0., 0.);
  vecgeom::Transformation3D right_transform(8., 0., 0.);
  auto *left_placed  = left_logical.Place(&left_transform);
  auto *right_placed = right_logical.Place(&right_transform);

  using BooleanUnion = vecgeom::UnplacedBooleanVolume<vecgeom::kUnion>;
  BooleanUnion exact(vecgeom::kUnion, left_placed, right_placed);
  FallbackSolid<BooleanUnion> fallback(vecgeom::kUnion, left_placed, right_placed);

  // The voxel lies inside the union AABB but outside both spherical operands.
  vecgeom::VoxelLimits gap_voxel;
  gap_voxel.AddLimit(Axis::kX, -1., 1.);
  gap_voxel.AddLimit(Axis::kY, 4.4, 4.7);
  gap_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, gap_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, gap_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckBooleanIntersectionIntersectsOperandExtents()
{
  vecgeom::UnplacedOrb left(5.);
  vecgeom::UnplacedOrb right(5.);
  vecgeom::LogicalVolume left_logical("boolean_intersection_left", &left);
  vecgeom::LogicalVolume right_logical("boolean_intersection_right", &right);
  vecgeom::Transformation3D left_transform(-2., 0., 0.);
  vecgeom::Transformation3D right_transform(2., 0., 0.);
  auto *left_placed  = left_logical.Place(&left_transform);
  auto *right_placed = right_logical.Place(&right_transform);

  using BooleanIntersection = vecgeom::UnplacedBooleanVolume<vecgeom::kIntersection>;
  BooleanIntersection exact(vecgeom::kIntersection, left_placed, right_placed);
  FallbackSolid<BooleanIntersection> fallback(vecgeom::kIntersection, left_placed, right_placed);

  // The intersected operand AABBs overlap this voxel, but both spherical
  // operands reject it after their placements are composed into the query frame.
  vecgeom::VoxelLimits corner_voxel;
  corner_voxel.AddLimit(Axis::kX, -0.2, 0.2);
  corner_voxel.AddLimit(Axis::kY, 4.7, 4.9);
  corner_voxel.AddLimit(Axis::kZ, -0.2, 0.2);

  VECGEOM_ASSERT(!QueryClippedBox(exact, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
  VECGEOM_ASSERT(QueryClippedBox(fallback, corner_voxel, vecgeom::Transformation3D::kIdentity).exists);
}

void CheckBooleanIntersectionDegeneratePlaneExtent()
{
  vecgeom::UnplacedBox left(1., 0.5, 0.5);
  vecgeom::UnplacedBox right(1., 0.5, 0.5);
  vecgeom::LogicalVolume left_logical("boolean_intersection_degenerate_left", &left);
  vecgeom::LogicalVolume right_logical("boolean_intersection_degenerate_right", &right);
  vecgeom::Transformation3D right_transform(2., 0., 0.);
  auto *left_placed  = left_logical.Place();
  auto *right_placed = right_logical.Place(&right_transform);

  vecgeom::UnplacedBooleanVolume<vecgeom::kIntersection> intersection(vecgeom::kIntersection, left_placed,
                                                                      right_placed);
  vecgeom::VoxelLimits plane_voxel;
  plane_voxel.AddLimit(Axis::kX, 1., 1.);
  plane_voxel.AddLimit(Axis::kY, -0.5, 0.5);
  plane_voxel.AddLimit(Axis::kZ, -0.5, 0.5);

  Precision min_values[3] = {0., 0., 0.};
  Precision max_values[3] = {0., 0., 0.};
  bool axis_result[3]     = {false, false, false};
  for (int axis = 0; axis < 3; ++axis) {
    axis_result[axis] =
        intersection.CalculateClippedExtent(vecgeom::AxisFromIndex(axis), plane_voxel,
                                            vecgeom::Transformation3D::kIdentity, min_values[axis], max_values[axis]);
  }
  VECGEOM_ASSERT(axis_result[0] && axis_result[1] && axis_result[2]);
  VECGEOM_ASSERT(NearlyEqual(min_values[0], 1.));
  VECGEOM_ASSERT(NearlyEqual(max_values[0], 1.));
  VECGEOM_ASSERT(NearlyEqual(min_values[1], -0.5));
  VECGEOM_ASSERT(NearlyEqual(max_values[1], 0.5));
  VECGEOM_ASSERT(NearlyEqual(min_values[2], -0.5));
  VECGEOM_ASSERT(NearlyEqual(max_values[2], 0.5));
}

vecgeom::test::ShapeSampleSet MakeBoxSamples()
{
  vecgeom::test::ShapeSampleSet samples;
  samples.max_points_inside  = 2;
  samples.max_points_surface = 1;
  samples.max_points_edge    = 0;
  samples.max_points_outside = 0;
  samples.offset_inside      = 0;
  samples.offset_surface     = 2;
  samples.offset_edge        = 3;
  samples.offset_outside     = 3;
  samples.points             = {Vec_t(0., 0., 0.), Vec_t(0.8, 0., 0.), Vec_t(1., 0., 0.)};
  samples.directions         = {Vec_t(1., 0., 0.), Vec_t(0., 1., 0.), Vec_t(0., 0., 1.)};
  return samples;
}

template <typename BoxT>
bool RunClippedExtentValidator(BoxT &unplaced)
{
  vecgeom::LogicalVolume logical("validator-box", &unplaced);
  vecgeom::Transformation3D transform;
  vecgeom::VPlacedVolume const *placed = logical.Place(&transform);
  auto samples                         = MakeBoxSamples();
  auto view                            = vecgeom::test::MakeShapeContractSampleView(samples);
  vecgeom::test::ShapeCheckResult result;
  vecgeom::test::ShapeContractViolationSink sink(result, 4);
  auto summary = vecgeom::test::RunShapeClippedExtentChecks(placed, view, vecgeom::kTolerance, sink);
  return summary.Passed() && result.CountErrors() == 0;
}

void FillThreadSafetyTessellated(vecgeom::UnplacedTessellated &tessellated)
{
  constexpr Precision radius = 5.;
  const Vec_t px(radius, 0., 0.);
  const Vec_t nx(-radius, 0., 0.);
  const Vec_t py(0., radius, 0.);
  const Vec_t ny(0., -radius, 0.);
  const Vec_t pz(0., 0., radius);
  const Vec_t nz(0., 0., -radius);

  tessellated.AddTriangularFacet(px, py, pz);
  tessellated.AddTriangularFacet(py, nx, pz);
  tessellated.AddTriangularFacet(nx, ny, pz);
  tessellated.AddTriangularFacet(ny, px, pz);
  tessellated.AddTriangularFacet(py, px, nz);
  tessellated.AddTriangularFacet(nx, py, nz);
  tessellated.AddTriangularFacet(ny, nx, nz);
  tessellated.AddTriangularFacet(px, ny, nz);
  tessellated.Close();
}

void CheckConcurrentClippedExtentThreadSafety()
{
  // Keep this list aligned with the current CalculateClippedExtent overrides in
  // Unplaced*.h. Boolean operations are covered separately because their
  // implementation composes operand placements.
  {
    vecgeom::UnplacedBox reference(1., 2., 3.);
    vecgeom::UnplacedBox parallel(1., 2., 3.);
    CheckConcurrentClippedExtent("box", reference, parallel);
  }

  {
    vecgeom::UnplacedOrb reference(5.);
    vecgeom::UnplacedOrb parallel(5.);
    CheckConcurrentClippedExtent("orb", reference, parallel);
  }

  {
    FallbackBox reference(1., 2., 3.);
    FallbackBox parallel(1., 2., 3.);
    CheckConcurrentClippedExtent("fallback-box", reference, parallel);
  }

  {
    using Tube = vecgeom::SUnplacedTube<vecgeom::TubeTypes::UniversalTube>;
    Tube reference(0., 5., 2., 0., vecgeom::kTwoPi);
    Tube parallel(0., 5., 2., 0., vecgeom::kTwoPi);
    CheckConcurrentClippedExtent("tube", reference, parallel);
  }

  {
    using Cone = vecgeom::SUnplacedCone<vecgeom::ConeTypes::UniversalCone>;
    Cone reference(0., 5., 0., 3., 2., 0., vecgeom::kTwoPi);
    Cone parallel(0., 5., 0., 3., 2., 0., vecgeom::kTwoPi);
    CheckConcurrentClippedExtent("cone", reference, parallel);
  }

  {
    vecgeom::GenericUnplacedTrd reference(2., 1., 1.5, 2.5, 3.);
    vecgeom::GenericUnplacedTrd parallel(2., 1., 1.5, 2.5, 3.);
    CheckConcurrentClippedExtent("trd", reference, parallel);
  }

  {
    vecgeom::UnplacedTrapezoid reference(3., 0.15, 0.4, 1.5, 1., 1.4, 0.1, 2., 1.2, 1.8, 0.2);
    vecgeom::UnplacedTrapezoid parallel(3., 0.15, 0.4, 1.5, 1., 1.4, 0.1, 2., 1.2, 1.8, 0.2);
    CheckConcurrentClippedExtent("trapezoid", reference, parallel);
  }

  {
    vecgeom::UnplacedParallelepiped reference(1.5, 2., 3., 0.3, 0.2, 0.4);
    vecgeom::UnplacedParallelepiped parallel(1.5, 2., 3., 0.3, 0.2, 0.4);
    CheckConcurrentClippedExtent("parallelepiped", reference, parallel);
  }

  {
    const Vec_t p0(-1.5, -1., -2.);
    const Vec_t p1(2., -0.5, -1.);
    const Vec_t p2(-0.5, 2., 0.5);
    const Vec_t p3(0.25, -0.25, 3.);
    vecgeom::UnplacedTet reference(p0, p1, p2, p3);
    vecgeom::UnplacedTet parallel(p0, p1, p2, p3);
    CheckConcurrentClippedExtent("tet", reference, parallel);
  }

  {
    constexpr int nvertices = 6;
    Precision x[nvertices]  = {-4., 4., 4., 1., 1., -4.};
    Precision y[nvertices]  = {-4., -4., -1., -1., 4., 4.};
    vecgeom::UnplacedSExtruVolume reference(nvertices, x, y, -5., 10.);
    vecgeom::UnplacedSExtruVolume parallel(nvertices, x, y, -5., 10.);
    CheckConcurrentClippedExtent("sextru", reference, parallel);
  }

  {
    constexpr int nvertices                  = 6;
    constexpr int nsections                  = 3;
    vecgeom::XtruVertex2 vertices[nvertices] = {{-4., -4.}, {4., -4.}, {4., -1.}, {1., -1.}, {1., 4.}, {-4., 4.}};
    vecgeom::XtruSection sections[nsections];
    sections[0].fOrigin.Set(0., 0., -5.);
    sections[0].fScale = 1.;
    sections[1].fOrigin.Set(0., 0., 0.);
    sections[1].fScale = 0.8;
    sections[2].fOrigin.Set(0., 0., 5.);
    sections[2].fScale = 1.5;

    vecgeom::UnplacedExtruded reference(nvertices, vertices, nsections, sections);
    vecgeom::UnplacedExtruded parallel(nvertices, vertices, nsections, sections);
    CheckConcurrentClippedExtent("extruded", reference, parallel);
  }

  {
    Precision vx[8] = {-3., -2.5, 3., 2.5, -2., -2., 2., 2.};
    Precision vy[8] = {-2.5, 3., 2.5, -3., -2., 2., 2., -2.};
    vecgeom::UnplacedGenTrap reference(vx, vy, 5.);
    vecgeom::UnplacedGenTrap parallel(vx, vy, 5.);
    CheckConcurrentClippedExtent("gen-trap", reference, parallel);
  }

  {
    constexpr int nplanes        = 5;
    Precision zplanes[nplanes]   = {-4., -1., 0., 1., 4.};
    Precision rinner[nplanes]    = {1., 0.75, 0.5, 0.75, 1.};
    Precision router[nplanes]    = {1.5, 1.5, 1.5, 1.5, 1.5};
    constexpr Precision phistart = 15. * vecgeom::kDegToRad;
    constexpr Precision phidelta = 340. * vecgeom::kDegToRad;
    vecgeom::UnplacedPolyhedron reference(phistart, phidelta, 5, nplanes, zplanes, rinner, router);
    vecgeom::UnplacedPolyhedron parallel(phistart, phidelta, 5, nplanes, zplanes, rinner, router);
    CheckConcurrentClippedExtent("polyhedron", reference, parallel);
  }

  {
    constexpr int nplanes   = 3;
    Precision z[nplanes]    = {-2., 0., 2.};
    Precision rmin[nplanes] = {0., 0., 0.};
    Precision rmax[nplanes] = {5., 5., 5.};
    using Polycone          = vecgeom::SUnplacedPolycone<vecgeom::ConeTypes::UniversalCone>;
    Polycone reference(0., vecgeom::kTwoPi, nplanes, z, rmin, rmax);
    Polycone parallel(0., vecgeom::kTwoPi, nplanes, z, rmin, rmax);
    CheckConcurrentClippedExtent("polycone", reference, parallel);
  }

  {
    constexpr int num_rz = 10;
    Precision r[num_rz]  = {1., 5., 3., 4., 9., 9., 3., 3., 2., 1.};
    Precision z[num_rz]  = {0., 1., 2., 3., 0., 5., 4., 3., 2., 1.};
    vecgeom::UnplacedGenericPolycone reference(0., vecgeom::kTwoPi, num_rz, r, z);
    vecgeom::UnplacedGenericPolycone parallel(0., vecgeom::kTwoPi, num_rz, r, z);
    CheckConcurrentClippedExtent("generic-polycone", reference, parallel);
  }

  {
    const Vec_t bottom_normal(0.2, 0., -1.);
    const Vec_t top_normal(-0.2, 0., 1.);
    vecgeom::UnplacedCutTube reference(0., 5., 2., 0., vecgeom::kTwoPi, bottom_normal, top_normal);
    vecgeom::UnplacedCutTube parallel(0., 5., 2., 0., vecgeom::kTwoPi, bottom_normal, top_normal);
    CheckConcurrentClippedExtent("cut-tube", reference, parallel);
  }

  {
    vecgeom::UnplacedSphere reference(1., 5., 0., vecgeom::kTwoPi, 0., vecgeom::kPi);
    vecgeom::UnplacedSphere parallel(1., 5., 0., vecgeom::kTwoPi, 0., vecgeom::kPi);
    CheckConcurrentClippedExtent("sphere", reference, parallel);
  }

  {
    vecgeom::UnplacedEllipsoid reference(3., 4., 5., -4.5, 3.5);
    vecgeom::UnplacedEllipsoid parallel(3., 4., 5., -4.5, 3.5);
    CheckConcurrentClippedExtent("ellipsoid", reference, parallel);
  }

  {
    vecgeom::UnplacedEllipticalTube reference(5., 4., 1.);
    vecgeom::UnplacedEllipticalTube parallel(5., 4., 1.);
    CheckConcurrentClippedExtent("elliptical-tube", reference, parallel);
  }

  {
    vecgeom::UnplacedEllipticalCone reference(0.5, 0.4, 10., 5.);
    vecgeom::UnplacedEllipticalCone parallel(0.5, 0.4, 10., 5.);
    CheckConcurrentClippedExtent("elliptical-cone", reference, parallel);
  }

  {
    vecgeom::UnplacedParaboloid reference(6., 10., 10.);
    vecgeom::UnplacedParaboloid parallel(6., 10., 10.);
    CheckConcurrentClippedExtent("paraboloid", reference, parallel);
  }

  {
    vecgeom::GenericUnplacedHype reference(5., 20., vecgeom::kPi / 6., vecgeom::kPi / 3., 50.);
    vecgeom::GenericUnplacedHype parallel(5., 20., vecgeom::kPi / 6., vecgeom::kPi / 3., 50.);
    CheckConcurrentClippedExtent("hype", reference, parallel);
  }

  {
    vecgeom::UnplacedTorus2 reference(0., 10., 30., 0., vecgeom::kTwoPi);
    vecgeom::UnplacedTorus2 parallel(0., 10., 30., 0., vecgeom::kTwoPi);
    CheckConcurrentClippedExtent("torus", reference, parallel);
  }

  {
    vecgeom::UnplacedTessellated reference;
    vecgeom::UnplacedTessellated parallel;
    FillThreadSafetyTessellated(reference);
    FillThreadSafetyTessellated(parallel);
    CheckConcurrentClippedExtent("tessellated", reference, parallel);
  }

  {
    vecgeom::UnplacedHalfSpace reference(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));
    vecgeom::UnplacedHalfSpace parallel(Vec_t(0., 0., 0.), Vec_t(0., 0., 1.));
    CheckConcurrentClippedExtent("half-space", reference, parallel);
  }

  {
    vecgeom::UnplacedOrb reference_left(5.);
    vecgeom::UnplacedOrb reference_right(5.);
    vecgeom::LogicalVolume reference_left_logical("concurrent_boolean_left_ref", &reference_left);
    vecgeom::LogicalVolume reference_right_logical("concurrent_boolean_right_ref", &reference_right);
    vecgeom::Transformation3D reference_left_transform(-2., 0., 0.);
    vecgeom::Transformation3D reference_right_transform(2., 0., 0.);
    auto *reference_left_placed  = reference_left_logical.Place(&reference_left_transform);
    auto *reference_right_placed = reference_right_logical.Place(&reference_right_transform);

    vecgeom::UnplacedOrb parallel_left(5.);
    vecgeom::UnplacedOrb parallel_right(5.);
    vecgeom::LogicalVolume parallel_left_logical("concurrent_boolean_left_parallel", &parallel_left);
    vecgeom::LogicalVolume parallel_right_logical("concurrent_boolean_right_parallel", &parallel_right);
    vecgeom::Transformation3D parallel_left_transform(-2., 0., 0.);
    vecgeom::Transformation3D parallel_right_transform(2., 0., 0.);
    auto *parallel_left_placed  = parallel_left_logical.Place(&parallel_left_transform);
    auto *parallel_right_placed = parallel_right_logical.Place(&parallel_right_transform);

    using BooleanIntersection = vecgeom::UnplacedBooleanVolume<vecgeom::kIntersection>;
    BooleanIntersection reference(vecgeom::kIntersection, reference_left_placed, reference_right_placed);
    BooleanIntersection parallel(vecgeom::kIntersection, parallel_left_placed, parallel_right_placed);
    CheckConcurrentClippedExtent("boolean-intersection", reference, parallel);
  }

  {
    vecgeom::UnplacedOrb reference_left(5.);
    vecgeom::UnplacedOrb reference_right(5.);
    vecgeom::LogicalVolume reference_left_logical("concurrent_boolean_union_left_ref", &reference_left);
    vecgeom::LogicalVolume reference_right_logical("concurrent_boolean_union_right_ref", &reference_right);
    vecgeom::Transformation3D reference_left_transform(-8., 0., 0.);
    vecgeom::Transformation3D reference_right_transform(8., 0., 0.);
    auto *reference_left_placed  = reference_left_logical.Place(&reference_left_transform);
    auto *reference_right_placed = reference_right_logical.Place(&reference_right_transform);

    vecgeom::UnplacedOrb parallel_left(5.);
    vecgeom::UnplacedOrb parallel_right(5.);
    vecgeom::LogicalVolume parallel_left_logical("concurrent_boolean_union_left_parallel", &parallel_left);
    vecgeom::LogicalVolume parallel_right_logical("concurrent_boolean_union_right_parallel", &parallel_right);
    vecgeom::Transformation3D parallel_left_transform(-8., 0., 0.);
    vecgeom::Transformation3D parallel_right_transform(8., 0., 0.);
    auto *parallel_left_placed  = parallel_left_logical.Place(&parallel_left_transform);
    auto *parallel_right_placed = parallel_right_logical.Place(&parallel_right_transform);

    using BooleanUnion = vecgeom::UnplacedBooleanVolume<vecgeom::kUnion>;
    BooleanUnion reference(vecgeom::kUnion, reference_left_placed, reference_right_placed);
    BooleanUnion parallel(vecgeom::kUnion, parallel_left_placed, parallel_right_placed);
    CheckConcurrentClippedExtent("boolean-union", reference, parallel);
  }

  {
    vecgeom::UnplacedOrb reference_left(5.);
    vecgeom::UnplacedBox reference_right(1., 1., 1.);
    vecgeom::LogicalVolume reference_left_logical("concurrent_boolean_subtraction_left_ref", &reference_left);
    vecgeom::LogicalVolume reference_right_logical("concurrent_boolean_subtraction_right_ref", &reference_right);
    auto *reference_left_placed  = reference_left_logical.Place();
    auto *reference_right_placed = reference_right_logical.Place();

    vecgeom::UnplacedOrb parallel_left(5.);
    vecgeom::UnplacedBox parallel_right(1., 1., 1.);
    vecgeom::LogicalVolume parallel_left_logical("concurrent_boolean_subtraction_left_parallel", &parallel_left);
    vecgeom::LogicalVolume parallel_right_logical("concurrent_boolean_subtraction_right_parallel", &parallel_right);
    auto *parallel_left_placed  = parallel_left_logical.Place();
    auto *parallel_right_placed = parallel_right_logical.Place();

    using BooleanSubtraction = vecgeom::UnplacedBooleanVolume<vecgeom::kSubtraction>;
    BooleanSubtraction reference(vecgeom::kSubtraction, reference_left_placed, reference_right_placed);
    BooleanSubtraction parallel(vecgeom::kSubtraction, parallel_left_placed, parallel_right_placed);
    CheckConcurrentClippedExtent("boolean-subtraction", reference, parallel);
  }
}

void CheckValidatorMocks()
{
  vecgeom::UnplacedBox valid(1., 1., 1.);
  VECGEOM_ASSERT(RunClippedExtentValidator(valid));

  UnderCoveredBox under_covered(1., 1., 1.);
  VECGEOM_ASSERT(!RunClippedExtentValidator(under_covered));

  UnclippedBox unclipped(1., 1., 1.);
  VECGEOM_ASSERT(!RunClippedExtentValidator(unclipped));
}

int main()
{
  CheckVoxelLimits();
  CheckEnvelopeAABB();
  CheckEnvelopePrism();
  CheckEnvelopeConvexPolyhedron();
  CheckFallbackMatchesABBoxManager();
  CheckBoxExactExtentTighterThanFallback();
  CheckTrdExactExtentTighterThanFallback();
  CheckTrapezoidExactExtentTighterThanFallback();
  CheckParallelepipedExactExtentTighterThanFallback();
  CheckTetExactExtentTighterThanFallback();
  CheckSExtruConcaveExtentTighterThanFallback();
  CheckExtrudedConcaveExtentTighterThanFallback();
  CheckGenTrapPlanarExactExtentTighterThanFallback();
  CheckGenTrapTwistedEnvelopeTighterThanFallback();
  CheckPolyhedronPhiCutExtentRejectsFallbackVoxel();
  CheckConeCircularExtentRejectsFallbackVoxel();
  CheckCutTubeCircularExtentRejectsFallbackVoxel();
  CheckOrbSphericalExtentRejectsFallbackVoxel();
  CheckSphereSphericalExtentRejectsFallbackVoxel();
  CheckEllipsoidEllipticExtentRejectsFallbackVoxel();
  CheckEllipticalConeExtentRejectsFallbackVoxel();
  CheckEllipticalTubeExtentRejectsFallbackVoxel();
  CheckParaboloidCircularExtentRejectsFallbackVoxel();
  CheckHypeCircularExtentRejectsFallbackVoxel();
  CheckTorusBoundingTubeExtentRejectsFallbackVoxel();
  CheckTubeCircularExtentRejectsFallbackVoxel();
  CheckPolyconeCircularExtentRejectsFallbackVoxel();
  CheckGenericPolyconeCircularExtentRejectsFallbackVoxel();
  CheckTessellatedUsesGeant4BoundingBoxPolicy();
  CheckHalfSpaceExtentClipsLimitsWithoutTransformingUnboundedBox();
  CheckHalfSpaceExtentHandlesEmptyAndPartialLimits();
  CheckBooleanUnionHalfSpaceExtentClipsFiniteVoxel();
  CheckBooleanIntersectionHalfSpaceExtentCoversRealVoxel();
  CheckBooleanIntersectionTransformedHalfSpaceOperand();
  CheckBooleanSubtractionLeftExtentRejectsFallbackVoxel();
  CheckBooleanUnionCombinesOperandExtents();
  CheckBooleanIntersectionIntersectsOperandExtents();
  CheckBooleanIntersectionDegeneratePlaneExtent();
  CheckConcurrentClippedExtentThreadSafety();
  CheckValidatorMocks();
  return 0;
}
