#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/base/PriorityQueue.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/navigation/BVHNavigator.h"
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

struct BVHNavigatorTestAccess : BVHNavigator {
  using BVHNavigator::ApproachNextDaughter;
  using BVHNavigator::ComputeBVHSafety;
  using BVHNavigator::ComputeSafetyBenchmark;
};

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
  auto structure = MakeTraversalOrderIndexedBVH();
  Vector3D<Precision> point(0., 0., 0.);

  gVisitedPrimitives.clear();
  auto safety = BVHNavigatorTestAccess::ComputeBVHSafety<TraversalOrderNavigator>(*structure, point, Precision(2000.));
  VECGEOM_ASSERT(std::abs(safety - Precision(10.)) < Precision(1.e-6));
  AssertOnlyNearPrimitivesVisited();

  long visitedNodes = 0, visitedLeaves = 0, primitiveBoxTests = 0, relevantBoxes = 0, limitShortcuts = 0,
       candidateCalls = 0, cutNodes = 0;
  gVisitedPrimitives.clear();
  safety = BVHNavigatorTestAccess::ComputeSafetyBenchmark<TraversalOrderNavigator>(
      *structure, point, Precision(2000.), vecgeom::InfinityLength<Precision>(), -vecgeom::InfinityLength<Precision>(),
      visitedNodes, visitedLeaves, primitiveBoxTests, relevantBoxes, limitShortcuts, candidateCalls, cutNodes);
  VECGEOM_ASSERT(std::abs(safety - Precision(10.)) < Precision(1.e-6));
  VECGEOM_ASSERT(candidateCalls == static_cast<long>(gVisitedPrimitives.size()));
  VECGEOM_ASSERT(cutNodes > 0);
  AssertOnlyNearPrimitivesVisited();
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
  std::array<bool, kPrimitiveCount> present{};
  for (int slot = 0; slot < kPrimitiveCount; ++slot)
    present[structure.GetPrimId()[slot]] = true;
  VECGEOM_ASSERT(std::all_of(present.begin(), present.end(), [](bool value) { return value; }));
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
  const Precision safety =
      BVHNavigatorTestAccess::ComputeBVHSafety<InfiniteSafetyNavigator>(structure, point, InfinityLength<Precision>());
  VECGEOM_ASSERT(safety == InfinityLength<Precision>());

  long visitedNodes = 0, visitedLeaves = 0, boxTests = 0, relevantBoxes = 0;
  long limitShortcuts = 0, safetyCalls = 0, cutNodes = 0;
  const Precision benchmarkSafety = BVHNavigatorTestAccess::ComputeSafetyBenchmark<InfiniteSafetyNavigator>(
      structure, point, InfinityLength<Precision>(), InfinityLength<Precision>(), -InfinityLength<Precision>(),
      visitedNodes, visitedLeaves, boxTests, relevantBoxes, limitShortcuts, safetyCalls, cutNodes);
  VECGEOM_ASSERT(benchmarkSafety == InfinityLength<Precision>() && visitedNodes > 0 && safetyCalls > 0);

  double nodeVisits = 0., primitiveBoxTests = 0., candidateCalls = 0.;
  structure.EstimateTraversalWork(nodeVisits, primitiveBoxTests, candidateCalls);
  VECGEOM_ASSERT(nodeVisits > 0. && primitiveBoxTests > 0. && candidateCalls > 0.);
  structure.EstimateSafetyWork(nodeVisits, primitiveBoxTests, candidateCalls);
  VECGEOM_ASSERT(nodeVisits > 0. && primitiveBoxTests > 0. && candidateCalls > 0.);
}

void TestApproachTraversalOrder()
{
  auto structure = MakeTraversalOrderIndexedBVH();
  Vector3D<Precision> point(0., 0., 0.);
  Vector3D<Precision> direction(1., 0., 0.);
  Precision step = vecgeom::InfinityLength<Precision>();

  gVisitedPrimitives.clear();
  BVHNavigatorTestAccess::ApproachNextDaughter<TraversalOrderNavigator>(*structure, point, direction, step, -1);
  VECGEOM_ASSERT(std::abs(step - Precision(10.)) < Precision(1.e-6));
  AssertOnlyNearPrimitivesVisited();
}

} // namespace

// Exercise the low-level node and primitive AABB predicates with and without the
// optional primitive-box pretest used by navigation traversal.
template <bool check_leaf_bb, typename BVH_t, typename Visitor>
void TraverseRayBoxesForTest(BVH_t const &bvh, Vector3D<Precision> const &position,
                             Vector3D<Precision> const &direction, Precision step, Visitor &&visit)
{
  unsigned int stack[BVH_t::kTraversalStackSize];
  int stackSize = 0;
  const Vector3D<float> point(position);
  const Vector3D<float> inverseDirection(1.f / vecgeom::NonZero(direction[0]), 1.f / vecgeom::NonZero(direction[1]),
                                         1.f / vecgeom::NonZero(direction[2]));
  const unsigned int octant = (inverseDirection[0] < 0.f ? 1u : 0u) | (inverseDirection[1] < 0.f ? 2u : 0u) |
                              (inverseDirection[2] < 0.f ? 4u : 0u);
  float traversalBound      = static_cast<float>(step);
  float approach;
  if (!bvh.IntersectNode(0, point, inverseDirection, octant, traversalBound, approach)) return;

  auto const *nodes  = bvh.GetNodes();
  auto const *primId = bvh.GetPrimId();
  unsigned int top   = 0;
  for (;;) {
    while (!nodes[top].IsLeaf()) {
      const unsigned int childL = nodes[top].first;
      const unsigned int childR = childL + 1;
      float approachL, approachR;
      const bool hitL = bvh.IntersectNode(childL, point, inverseDirection, octant, traversalBound, approachL);
      const bool hitR = bvh.IntersectNode(childR, point, inverseDirection, octant, traversalBound, approachR);
      if (hitL) {
        unsigned int near = childL;
        if (hitR) {
          unsigned int far = childR;
          if (approachR < approachL) {
            near = childR;
            far  = childL;
          }
          stack[stackSize++] = far;
        }
        top = near;
      } else if (hitR) {
        top = childR;
      } else {
        goto pop;
      }
    }

    for (int i = 0; i < nodes[top].count; ++i) {
      const int boxId = primId[nodes[top].first + i];
      if (check_leaf_bb && !bvh.IntersectBox(boxId, point, inverseDirection, traversalBound, approach)) continue;
      if (visit(boxId, traversalBound)) break;
    }

  pop:
    if (stackSize == 0) return;
    top = stack[--stackSize];
  }
}

template <bool check_leaf_bb = true, typename BVH_t>
void QueryStructure(BVH_t const &bvh)
{
  // testing the looper + correct intersection by calculating
  // the sum of all box ids intersected
  int checkhitsum    = 0;
  float min_distance = 1.E20;

  // The ray currently being queried, needed by the hook to do the precise primitive intersection.
  Vector3D<Precision> qpos, qdir;

  auto runQuery = [&](Precision step, bool pruneAfterFirst = false) {
    TraverseRayBoxesForTest<check_leaf_bb>(bvh, qpos, qdir, step, [&](int primID, float &traversalBound) {
      // Always do the precise primitive test. With leaf-box checking disabled, this is the only test.
      const auto &box = bvh.GetAABBs()[primID];
      const float tnear =
          box.Distance(Vector3D<float>(qpos[0], qpos[1], qpos[2]), Vector3D<float>(qdir[0], qdir[1], qdir[2]));
      if (!(tnear < traversalBound)) return false;
      checkhitsum += primID + 1;
      min_distance = std::min(min_distance, tnear);
      if (pruneAfterFirst) traversalBound = 0.f;
      return false;
    });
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
    runQuery(1E20);
    VECGEOM_ASSERT(c == checkhitsum); // checks that all boxes have been hit
  }

  { // for a ray passing all boxes right to left
    // define the ray
    qpos = {10000, 0, 0};
    qdir = {-1., 0., 0};

    checkhitsum  = 0;
    min_distance = 1.E20;
    runQuery(1E20);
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
    runQuery(1E20);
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
    runQuery(1E20);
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

    checkhitsum = 0;
    runQuery(1E20, true);
    VECGEOM_ASSERT(checkhitsum <= c); // should hit less leafes
  }

  {
    // special step_max test

    // for a ray passing all boxes right to left
    // define the ray
    qpos = {10000, 0, 0};
    qdir = {-1., 0., 0};

    checkhitsum = 0;
    runQuery(1., true);
    VECGEOM_ASSERT(checkhitsum == 0); // should not have hit anything because step_max bound
  }
}

void TestSafetyContracts()
{
  auto boxes = MakeABBoxes_linear(2);
  IndexedBVH<float> structure(0, boxes, 2);
  delete[] boxes;
  Vector3D<Precision> point(0., 0., 0.);

  auto solidSafety =
      BVHNavigatorTestAccess::ComputeBVHSafety<SignedSafetyNavigator>(structure, point, Precision(10.), Precision(10.));
  VECGEOM_ASSERT(std::abs(solidSafety + Precision(2.)) < Precision(1.e-6));

  auto surfaceSafety = BVHNavigatorTestAccess::ComputeBVHSafety<SignedSafetyNavigator>(
      structure, point, Precision(10.), Precision(10.), -vecgeom::kToleranceDist<Precision>);
  VECGEOM_ASSERT(std::abs(surfaceSafety - Precision(3.)) < Precision(1.e-6));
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

void TestPrimitiveBoundsCoverNarrowedRay()
{
  // The source ray hits near an edge of a planar box. Its y coordinate
  // narrows onto the upper bound while z remains above the plane, turning
  // a real crossing into a miss unless primitive bounds have a stored-ULP margin.
  Vector3D<double> const corners[2] = {{-1., -1., -4.}, {1., 5.5, -4.}};
  Vector3D<double> const point(0., 5.5 - 1.2e-7, -4. + 1.4e-7);
  Vector3D<double> const direction(0., 0.01, -0.625);
  Vector3D<double> const inverseDirection(1. / NonZero(direction.x()), 1. / NonZero(direction.y()),
                                          1. / NonZero(direction.z()));
  double exactApproach;
  VECGEOM_ASSERT(
      AABB<double>(corners[0], corners[1]).IntersectInvDirApproach(point, inverseDirection, 1., exactApproach));

  IndexedBVH<float> structure(0, corners, 1);
  Vector3D<float> const pointf(point);
  Vector3D<float> const inverseDirectionf(inverseDirection);
  float approach;
  VECGEOM_ASSERT(structure.IntersectNode(0, pointf, inverseDirectionf, 4u, 1.f, approach));
  VECGEOM_ASSERT(structure.IntersectBox(0, pointf, inverseDirectionf, 1.f, approach));
  // The margin must not admit a clearly separated ray going away from the box.
  VECGEOM_ASSERT(!structure.IntersectBox(0, {0.f, 6.f, -3.f}, inverseDirectionf, 1.f, approach));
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
    auto boxes = MakeABBoxes_linear(i);
    IndexedBVH<float> structure(0, boxes, i);
    delete[] boxes;
    QueryStructure<true>(structure);  // Retest each primitive AABB before the exact box test.
    QueryStructure<false>(structure); // Let the exact box test perform the only primitive test.
  }

  TestPriorityQueue();
  TestSafetyContracts();
  TestApproachStepLimit();
  TestPrimitiveBoundsCoverNarrowedRay();
  TestSafetyTraversalOrder();
  TestIndexedEqualSAHKeys();
  TestIndexedMaximumDepthTraversal();
  TestApproachTraversalOrder();

  std::cout << "test passed\n";
  return 0;
}
