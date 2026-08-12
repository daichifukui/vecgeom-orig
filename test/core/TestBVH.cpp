#include "VecGeom/base/BVH.h"
#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/base/PriorityQueue.h"
#include "VecGeom/management/ABBoxManager.h"
#include <algorithm>
#include <array>
#include <memory>
#include <vector>
#undef NDEBUG
#include "VecGeom/base/Assert.h"
#include <iostream>

using namespace vecgeom;

using Boxes_t     = ABBoxManager<Precision>::ABBoxContainer_t;
using BoxCorner_t = ABBoxManager<Precision>::ABBox_s;

// make a vector of aligned bounding boxes
// boxes are just arranged linearly
Boxes_t MakeABBoxes_linear(int N)
{
  // N boxes ... so 2*N corners
  double boxhalflength{4}; // half length of an aligned box
  BoxCorner_t *boxcorners = new BoxCorner_t[2 * N];
  for (int i = 0; i < N; ++i) {
    double xoffset            = i * (2.5 * boxhalflength);
    boxcorners[2 * i].x()     = xoffset - boxhalflength;
    boxcorners[2 * i].y()     = -boxhalflength;
    boxcorners[2 * i].z()     = -boxhalflength;
    boxcorners[2 * i + 1].x() = xoffset + boxhalflength;
    boxcorners[2 * i + 1].y() = boxhalflength;
    boxcorners[2 * i + 1].z() = boxhalflength;
  }
  return &boxcorners[0];
}

BVH<float> const *CreateBVHStructure(Boxes_t boxes, size_t N) { return new BVH<float>(0, boxes, N); }

struct SignedSafetyNavigator {
  static Precision CandidateSafetyToIn(int, int index, Vector3D<Precision>)
  {
    return index == 0 ? Precision(-2.) : Precision(3.);
  }
};

namespace {

std::vector<int> gVisitedPrimitives;
std::array<bool, 10> gNearPrimitive;
std::array<Precision, 10> gApproachDistance;

struct TraversalOrderNavigator {
  static Precision CandidateSafetyToIn(int, int index, Vector3D<Precision>)
  {
    gVisitedPrimitives.push_back(index);
    return gNearPrimitive[index] ? gApproachDistance[index] : Precision(1000.);
  }

  static Precision CandidateApproachSolid(int, int index, Vector3D<Precision>, Vector3D<Precision>)
  {
    gVisitedPrimitives.push_back(index);
    return gApproachDistance[index];
  }

  static bool SkipItem(int, int, long) { return false; }
};

struct InfiniteSafetyNavigator {
  static Precision CandidateSafetyToIn(int, int, Vector3D<Precision>) { return InfinityLength<Precision>(); }
};

template <typename Real_t>
int IndexedTreeDepth(IndexedBVH<Real_t> const &bvh, int nodeId = 0)
{
  auto const &node = bvh.GetNodes()[nodeId];
  if (node.IsLeaf()) return 0;
  return 1 + std::max(IndexedTreeDepth(bvh, node.first), IndexedTreeDepth(bvh, node.first + 1));
}

std::unique_ptr<BVH<float>> MakeTraversalOrderBVH()
{
  constexpr int kPrimitiveCount = 10;
  auto *corners                 = new BoxCorner_t[2 * kPrimitiveCount];
  for (int prim = 0; prim < kPrimitiveCount; ++prim) {
    const Precision xmin    = prim < 5 ? Precision(10 + 2 * prim) : Precision(100 + 2 * (prim - 5));
    corners[2 * prim]       = {xmin, -1., -1.};
    corners[2 * prim + 1]   = {xmin + 1., 1., 1.};
    gApproachDistance[prim] = xmin;
    gNearPrimitive[prim]    = false;
  }

  // Ten primitives force the root to be internal. Depth one makes its two
  // children leaves, which keeps this ordering test independent of deeper
  // construction details.
  auto structure = std::make_unique<BVH<float>>(0, corners, kPrimitiveCount, 1);
  delete[] corners;

  Vector3D<Precision> point(0., 0., 0.);
  const auto *nodes  = structure->GetNodes();
  const auto *counts = structure->GetNChild();
  const auto *offset = structure->GetOffset();
  const auto *ids    = structure->GetPrimId();
  const int nearNode = nodes[1].SafetySqr(point) < nodes[2].SafetySqr(point) ? 1 : 2;
  VECGEOM_ASSERT(counts[0] < 0);
  VECGEOM_ASSERT(counts[nearNode] > 0);
  for (int i = 0; i < counts[nearNode]; ++i)
    gNearPrimitive[ids[offset[nearNode] + i]] = true;

  return structure;
}

std::unique_ptr<IndexedBVH<float>> MakeTraversalOrderIndexedBVH()
{
  constexpr int kPrimitiveCount = 10;
  BoxCorner_t corners[2 * kPrimitiveCount];
  for (int prim = 0; prim < kPrimitiveCount; ++prim) {
    const Precision xmin    = prim < 5 ? Precision(10 + 2 * prim) : Precision(100 + 2 * (prim - 5));
    corners[2 * prim]       = {xmin, -1., -1.};
    corners[2 * prim + 1]   = {xmin + 1., 1., 1.};
    gApproachDistance[prim] = xmin;
    gNearPrimitive[prim]    = prim < 5;
  }
  return std::make_unique<IndexedBVH<float>>(0, corners, kPrimitiveCount);
}

void AssertOnlyNearPrimitivesVisited()
{
  VECGEOM_ASSERT(!gVisitedPrimitives.empty());
  VECGEOM_ASSERT(gNearPrimitive[gVisitedPrimitives.front()]);
  VECGEOM_ASSERT(
      std::all_of(gVisitedPrimitives.begin(), gVisitedPrimitives.end(), [](int prim) { return gNearPrimitive[prim]; }));
}

void TestSafetyTraversalOrder()
{
  auto structure = MakeTraversalOrderBVH();
  Vector3D<Precision> point(0., 0., 0.);

  gVisitedPrimitives.clear();
  auto safety = structure->ComputeSafety<TraversalOrderNavigator>(point, Precision(2000.));
  VECGEOM_ASSERT(std::abs(safety - Precision(10.)) < Precision(1.e-6));
  AssertOnlyNearPrimitivesVisited();

  gVisitedPrimitives.clear();
  safety = structure->ComputeSplitSafety<TraversalOrderNavigator>(point, Precision(2000.));
  VECGEOM_ASSERT(std::abs(safety - Precision(10.)) < Precision(1.e-6));
  AssertOnlyNearPrimitivesVisited();

  long visitedNodes = 0, visitedLeaves = 0, primitiveBoxTests = 0, relevantBoxes = 0, limitShortcuts = 0,
       candidateCalls = 0, cutNodes = 0;
  gVisitedPrimitives.clear();
  safety = structure->ComputeSafetyBenchmark<TraversalOrderNavigator>(
      point, Precision(2000.), vecgeom::InfinityLength<Precision>(), -vecgeom::InfinityLength<Precision>(),
      visitedNodes, visitedLeaves, primitiveBoxTests, relevantBoxes, limitShortcuts, candidateCalls, cutNodes);
  VECGEOM_ASSERT(std::abs(safety - Precision(10.)) < Precision(1.e-6));
  VECGEOM_ASSERT(candidateCalls == static_cast<long>(gVisitedPrimitives.size()));
  VECGEOM_ASSERT(cutNodes > 0);
  AssertOnlyNearPrimitivesVisited();
}

void TestPointQueryTraversalOrder()
{
  Vector3D<Precision> point(0., 0., 0.);
  auto hook = [](BVHPointQueryContext<float> &ctx) {
    gVisitedPrimitives.push_back(ctx.primID);
    const auto distance = static_cast<float>(gApproachDistance[ctx.primID]);
    if (gNearPrimitive[ctx.primID]) ctx.safetySqr = distance * distance;
  };

  auto check = [&](auto const &structure) {
    gVisitedPrimitives.clear();
    const auto safetySqr = structure.template PointQuery<false>(point, hook);
    VECGEOM_ASSERT(std::abs(safetySqr - Precision(100.)) < Precision(1.e-3));
    AssertOnlyNearPrimitivesVisited();
  };

  check(*MakeTraversalOrderBVH());
  check(*MakeTraversalOrderIndexedBVH());
}

void TestIndexedPointQueryRoundingSafety()
{
  constexpr int kPrimitiveCount = 10;
  BoxCorner_t corners[2 * kPrimitiveCount];
  for (int prim = 0; prim < 5; ++prim) {
    corners[2 * prim]     = {0.79, -1., -1.};
    corners[2 * prim + 1] = {0.80000005, 1., 1.};
  }
  for (int prim = 5; prim < kPrimitiveCount; ++prim) {
    corners[2 * prim]     = {1., -1., -1.};
    corners[2 * prim + 1] = {1.01, 1., 1.};
  }

  IndexedBVH<float> structure(0, corners, kPrimitiveCount);
  Vector3D<Precision> point(0.9, 0., 0.);
  Precision result    = 10.;
  bool visitedTrueMin = false;
  structure.PointQuery<false>(point, [&](BVHPointQueryContext<float> &ctx) {
    const Precision exactSafety = ctx.primID < 5 ? Precision(0.10000001) : Precision(0.1);
    visitedTrueMin |= ctx.primID >= 5;
    result        = std::min(result, exactSafety);
    ctx.safetySqr = std::min(ctx.safetySqr, static_cast<float>(exactSafety * exactSafety));
  });

  VECGEOM_ASSERT(visitedTrueMin);
  VECGEOM_ASSERT(std::abs(result - Precision(0.1)) < Precision(1.e-15));
}

template <typename BVH_t>
void CheckPointQueryEstimateSafety()
{
  for (const Precision offset : {Precision(0.), Precision(1.e6)}) {
    BoxCorner_t corners[2] = {{offset + 1., -1., -1.}, {offset + 2., 1., 1.}};
    BVH_t structure(0, corners, 1);
    const Vector3D<Precision> point(offset + Precision(0.9), 0., 0.);
    const Precision exactSafetySqr = (corners[0].x() - point.x()) * (corners[0].x() - point.x());
    const Precision estimate =
        structure.template PointQuery<true>(point, [](BVHPointQueryContext<float> &ctx) { ctx.safetySqr = 0.; });
    VECGEOM_ASSERT(estimate > Precision(0.));
    VECGEOM_ASSERT(estimate <= exactSafetySqr);
  }
}

void TestPointQueryEstimateSafety()
{
  CheckPointQueryEstimateSafety<BVH<float>>();
  CheckPointQueryEstimateSafety<IndexedBVH<float>>();
}

void TestIndexedEqualSAHKeys()
{
  constexpr int kPrimitiveCount = 5;
  BoxCorner_t corners[2 * kPrimitiveCount];
  for (int prim = 0; prim < kPrimitiveCount; ++prim) {
    const Precision half   = prim < 4 ? Precision(100.) : Precision(200.);
    const Precision center = prim < 4 ? Precision(-1.) : Precision(-2.);
    corners[2 * prim]      = {center - half, center - half, center - half};
    corners[2 * prim + 1]  = {center + half, center + half, center + half};
  }

  IndexedBVH<float> structure(0, corners, kPrimitiveCount);
  int visited = 0;
  structure.PointQuery<false>(Vector3D<Precision>(0., 0., 0.), [&](BVHPointQueryContext<float> &) { ++visited; });
  VECGEOM_ASSERT(visited == kPrimitiveCount);
}

void TestIndexedMaximumDepthTraversal()
{
  constexpr int kPrimitiveCount = 500;
  std::vector<BoxCorner_t> corners(2 * kPrimitiveCount);
  for (int prim = 0; prim < kPrimitiveCount; ++prim) {
    const Precision center = std::pow(Precision(0.9), prim);
    const Precision half   = Precision(0.1) * center;
    corners[2 * prim]      = {center - half, -half, -half};
    corners[2 * prim + 1]  = {center + half, half, half};
  }

  IndexedBVH<Precision> structure(0, corners.data(), kPrimitiveCount);
  VECGEOM_ASSERT(IndexedTreeDepth(structure) == IndexedBVH<Precision>::BVH_MAX_DEPTH);

  const Vector3D<Precision> point(0., 0., 0.);
  const Precision safety = structure.ComputeSafety<InfiniteSafetyNavigator>(point, InfinityLength<Precision>());
  VECGEOM_ASSERT(safety == InfinityLength<Precision>());

  long visitedNodes = 0, visitedLeaves = 0, boxTests = 0, relevantBoxes = 0;
  long limitShortcuts = 0, safetyCalls = 0, cutNodes = 0;
  const Precision benchmarkSafety = structure.ComputeSafetyBenchmark<InfiniteSafetyNavigator>(
      point, InfinityLength<Precision>(), InfinityLength<Precision>(), -InfinityLength<Precision>(), visitedNodes,
      visitedLeaves, boxTests, relevantBoxes, limitShortcuts, safetyCalls, cutNodes);
  VECGEOM_ASSERT(benchmarkSafety == InfinityLength<Precision>() && visitedNodes > 0 && safetyCalls > 0);

  const Precision safetySqr = structure.PointQuery<false>(point, [](BVHPointQueryContext<Precision> &) {});
  VECGEOM_ASSERT(safetySqr > Precision(0.));

  double nodeVisits = 0., primitiveBoxTests = 0., candidateCalls = 0.;
  structure.EstimateTraversalWork(nodeVisits, primitiveBoxTests, candidateCalls);
  VECGEOM_ASSERT(nodeVisits > 0. && primitiveBoxTests > 0. && candidateCalls > 0.);
  structure.EstimateSafetyWork(nodeVisits, primitiveBoxTests, candidateCalls);
  VECGEOM_ASSERT(nodeVisits > 0. && primitiveBoxTests > 0. && candidateCalls > 0.);
}

void TestApproachTraversalOrder()
{
  auto structure = MakeTraversalOrderBVH();
  Vector3D<Precision> point(0., 0., 0.);
  Vector3D<Precision> direction(1., 0., 0.);
  Precision step = vecgeom::InfinityLength<Precision>();

  gVisitedPrimitives.clear();
  structure->ApproachNextDaughter<TraversalOrderNavigator>(point, direction, step, -1);
  VECGEOM_ASSERT(std::abs(step - Precision(10.)) < Precision(1.e-6));
  AssertOnlyNearPrimitivesVisited();
}

} // namespace

// Exercises BVH::Intersect with both code paths, selected by the check_leaf_bb template parameter:
//  - check_leaf_bb == true  : the BVH rejects leaf primitives whose bounding box is not crossed
//                             before calling the hook.
//  - check_leaf_bb == false : the BVH skips that test and calls the hook for *every* primitive of
//                             every visited leaf node (this is how e.g. tessellated solids use it).
// In both modes the hook is responsible for the precise per-primitive intersection, so it always
// performs that test itself. The result is therefore identical for both modes, and a single set of
// expectations applies. (Here the "primitive" is the axis-aligned box itself, so its precise
// intersection is just the AABB distance.)
template <bool check_leaf_bb = true, typename BVH_t>
void QueryStructure(BVH_t const &bvh)
{
  // testing the looper + correct intersection by calculating
  // the sum of all box ids intersected
  int checkhitsum    = 0;
  float min_distance = 1.E20;

  // The ray currently being queried, needed by the hook to do the precise primitive intersection.
  Vector3D<Precision> qpos, qdir;

  auto userhook = [&](BVHIntersectContext<float> &ctx) {
    // Always do the precise primitive test. Independent of check_leaf_bb: with it, the BVH has
    // already discarded primitives whose bounding box is missed; without it, this is the only test.
    const auto &box = bvh.GetAABBs()[ctx.primID];
    const float tnear =
        box.Distance(Vector3D<float>(qpos[0], qpos[1], qpos[2]), Vector3D<float>(qdir[0], qdir[1], qdir[2]));
    if (!(tnear < ctx.step_max)) return false; // primitive not actually crossed within the current step
    checkhitsum += (ctx.primID + 1);           // +1 just to detect also hit with the first box (whose id is 0)
    if (tnear < min_distance) {
      min_distance = tnear;
    }
    return false; // do not stop after here
  };

  const auto nChildren = bvh.GetRootNChild();

  int c = 0;
  for (int i = 0; i < (int)nChildren; ++i) {
    c += (i + 1);
  }

  {
    // for a ray passing all boxes left to right
    qpos = {-1000, 0, 0};
    qdir = {1., 0., 0};

    checkhitsum = 0;
    // intersect ray with the BVH structure and use hook
    bvh.template Intersect<check_leaf_bb>(qpos, qdir, 1E20, userhook);
    VECGEOM_ASSERT(c == checkhitsum); // checks that all boxes have been hit
  }

  { // for a ray passing all boxes right to left
    // define the ray
    qpos = {10000, 0, 0};
    qdir = {-1., 0., 0};

    checkhitsum  = 0;
    min_distance = 1.E20;
    // intersect ray with the BVH structure and use hook
    bvh.template Intersect<check_leaf_bb>(qpos, qdir, 1E20, userhook);
    VECGEOM_ASSERT(c == checkhitsum); // checks that all boxes have been hit
  }

  {
    // for a ray passing none of the boxes
    // define the ray
    qpos = {1000., 1000., 0.};
    qdir = {-1., 0., 0};

    float check  = 1.E20;
    checkhitsum  = 0;
    min_distance = check;
    // intersect ray with the BVH structure and use hook
    bvh.template Intersect<check_leaf_bb>(qpos, qdir, 1E20, userhook);
    VECGEOM_ASSERT(0 == checkhitsum);
    VECGEOM_ASSERT(std::abs(check - min_distance) < 1.E-4);
  }

  {
    // for a ray passing exactly one of the boxes
    // define the ray
    qpos = {0., -100., 0.};
    qdir = {0., 1., 0.};

    checkhitsum          = 0;
    min_distance         = 1.E20;
    float check_distance = 100.f - 4.f; // 4 is the half length of a box
    // intersect ray with the BVH structure and use hook
    bvh.template Intersect<check_leaf_bb>(qpos, qdir, 1E20, userhook);
    VECGEOM_ASSERT(1 == checkhitsum); // should hit exactly the first box (index 0 + 1)
    VECGEOM_ASSERT(std::abs(check_distance - min_distance) < 1E-2);
  }

  {
    // special test to check early pruning
    // after the first hit, we modify the step_max to 0 ... which should prune away
    // tree traversal

    // for a ray passing all boxes right to left
    // define the ray
    qpos = {10000, 0, 0};
    qdir = {-1., 0., 0};

    auto pruning_userhook = [&](BVHIntersectContext<float> &ctx) {
      checkhitsum += (ctx.primID + 1); // +1 just to detect also hit with the first box (whose id is 0)
      ctx.step_max = 0.;               // enable pruning after this hit
      return false;                    // do not stop after here
    };

    checkhitsum = 0;
    bvh.template Intersect<check_leaf_bb>(qpos, qdir, 1E20, pruning_userhook);
    VECGEOM_ASSERT(checkhitsum <= c); // should hit less leafes
  }

  {
    // special step_max test

    // for a ray passing all boxes right to left
    // define the ray
    qpos = {10000, 0, 0};
    qdir = {-1., 0., 0};

    auto pruning_userhook = [&](BVHIntersectContext<float> &ctx) {
      checkhitsum += (ctx.primID + 1); // +1 just to detect also hit with the first box (whose id is 0)
      ctx.step_max = 0.;               // enable pruning after this hit
      return false;                    // do not stop after here
    };

    checkhitsum = 0;
    bvh.template Intersect<check_leaf_bb>(qpos, qdir, 1., pruning_userhook);
    VECGEOM_ASSERT(checkhitsum == 0); // should not have hit anything because step_max bound
  }
}

// PointQuery is the nearest-primitive query the tessellated solid uses for its safeties. Ground
// truth from the known layout: box i spans [i*10-4, i*10+4] x [-4,4] x [-4,4].
void QueryPointSafety(IndexedBVH<float> const &bvh, int N)
{
  auto axisGap   = [](double lo, double hi, double v) { return std::max(0., std::max(lo - v, v - hi)); };
  auto safetySqr = [&](Vector3D<Precision> p) {
    return bvh.PointQuery<false>(p, [&](BVHPointQueryContext<float> &ctx) {
      const double dx = axisGap(ctx.primID * 10.0 - 4.0, ctx.primID * 10.0 + 4.0, p.x());
      const double dy = axisGap(-4.0, 4.0, p.y());
      const double dz = axisGap(-4.0, 4.0, p.z());
      ctx.safetySqr   = std::min(ctx.safetySqr, static_cast<float>(dx * dx + dy * dy + dz * dz));
    });
  };
  for (int k = 0; k < N; k += N / 4 + 1) {
    VECGEOM_ASSERT(safetySqr(Vector3D<Precision>(k * 10.0, 0., 0.)) == Precision(0)); // inside box k
    // 100 units above the centre of box k in y: gap = 100 - 4 = 96, squared 9216.
    VECGEOM_ASSERT(std::abs(safetySqr(Vector3D<Precision>(k * 10.0, 100., 0.)) - Precision(9216)) < 1E-2);
  }
}

void TestSafetyContracts()
{
  auto structure = CreateBVHStructure(MakeABBoxes_linear(2), 2);
  Vector3D<Precision> point(0., 0., 0.);

  auto solidSafety = structure->ComputeSafety<SignedSafetyNavigator>(point, Precision(10.), Precision(10.));
  VECGEOM_ASSERT(std::abs(solidSafety + Precision(2.)) < Precision(1.e-6));

  auto surfaceSafety = structure->ComputeSafety<SignedSafetyNavigator>(point, Precision(10.), Precision(10.),
                                                                       -vecgeom::kToleranceDist<Precision>);
  VECGEOM_ASSERT(std::abs(surfaceSafety - Precision(3.)) < Precision(1.e-6));

  delete structure;
}

void TestApproachStepLimit()
{
  // A forward box outside the current best step must not reach a primitive
  // query with a zero approach.
  AABB<float> box({10.f, -1.f, -1.f}, {20.f, 1.f, 1.f});
  Vector3D<float> point(0.f, 0.f, 0.f);
  Vector3D<float> invDirection(1.f, 1.f / vecgeom::NonZero(0.f), 1.f / vecgeom::NonZero(0.f));
  float approach = 0.f;

  VECGEOM_ASSERT(!box.IntersectInvDirApproach(point, invDirection, 5.f, approach));
  VECGEOM_ASSERT(box.IntersectInvDirApproach(point, invDirection, 11.f, approach));
  VECGEOM_ASSERT(approach > 9.f && approach < 10.f);
}

void TestPriorityQueue()
{
  vecgeom::PriorityQueue<int, float> pq;
  pq.push(20, 0.5f);
  pq.push(30, 0.7f);
  pq.push(40, 0.4f);
  VECGEOM_ASSERT(pq.empty() == false);
  VECGEOM_ASSERT(pq.peek_priority() == 0.4f);
  VECGEOM_ASSERT(pq.peek() == 40);
  auto i = pq.pop();
  VECGEOM_ASSERT(i == 40);
  VECGEOM_ASSERT(pq.peek_priority() == 0.5f);
  VECGEOM_ASSERT(pq.peek() == 20);

  i = pq.pop();
  VECGEOM_ASSERT(i == 20);
  VECGEOM_ASSERT(pq.peek_priority() == 0.7f);
  VECGEOM_ASSERT(pq.peek() == 30);

  pq.pop();
  VECGEOM_ASSERT(pq.empty() == true);
}

int main()
{
  // test for various numbers of aligned boxes
  for (int i = 4; i < 1000; i += 6) {
    auto boxes     = MakeABBoxes_linear(i);
    auto structure = CreateBVHStructure(boxes, i);
    QueryStructure<true>(*structure);  // BVH checks leaf bounding boxes, fills ctx.tnear
    QueryStructure<false>(*structure); // BVH skips leaf bb test; hook does the precise test itself
    // The same expectations must hold for IndexedBVH, which only differs in tree layout.
    IndexedBVH<float> indexed(0, boxes, i);
    QueryStructure<true>(indexed);
    QueryStructure<false>(indexed);
    QueryPointSafety(indexed, i);
    delete structure;
  }

  TestPriorityQueue();
  TestSafetyContracts();
  TestApproachStepLimit();
  TestSafetyTraversalOrder();
  TestPointQueryTraversalOrder();
  TestIndexedPointQueryRoundingSafety();
  TestPointQueryEstimateSafety();
  TestIndexedEqualSAHKeys();
  TestIndexedMaximumDepthTraversal();
  TestApproachTraversalOrder();

  std::cout << "test passed\n";
  return 0;
}
