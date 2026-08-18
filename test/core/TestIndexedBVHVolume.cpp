#include "VecGeom/base/Assert.h"
#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/navigation/BVHNavigator.h"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace vecgeom;

struct BVHNavigatorTestAccess : BVHNavigator {
  using BVHNavigator::ComputeBVHSafety;
  using BVHNavigator::ComputeSafetyBenchmark;
};

namespace {

using Corner = Vector3D<Precision>;

constexpr int kFragments = 6;
constexpr int kDaughters = 3;

template <typename Real_t>
struct IndexedBVHObjectLayoutContract {
  int rootId, primitiveCount, daughterCount, nodeCount, nodeCapacity;
  typename IndexedBVH<Real_t>::Node *nodes;
  int *primitiveIds;
  AABB<Real_t> *aabbs;
  int *boxToDaughter;
};

// Host and CUDA compilation must agree on the object stride used by packed BVH arrays.
static_assert(sizeof(IndexedBVH<float>) == sizeof(IndexedBVHObjectLayoutContract<float>));
static_assert(sizeof(IndexedBVH<double>) == sizeof(IndexedBVHObjectLayoutContract<double>));

void TestVolumeNavigationBuildPolicy()
{
  constexpr int fineLimit    = IndexedBVH<float>::kVolumeWideLeafThreshold;
  constexpr auto largestFine = IndexedBVH<float>::VolumeNavigationBuildConfig(fineLimit);
  constexpr auto firstWide   = IndexedBVH<float>::VolumeNavigationBuildConfig(fineLimit + 1);

  static_assert(fineLimit == 8, "fine volume trees must fit within two four-entry leaves");
  static_assert(largestFine.traversalCost == 1.0 && largestFine.primitiveCost == 2.0 && largestFine.maxLeafSize == 4,
                "small volume trees must retain the fine-leaf policy");
  static_assert(firstWide.traversalCost == 2.0 && firstWide.primitiveCost == 1.0 && firstWide.maxLeafSize == 12,
                "large volume trees must use the wider-leaf policy");
}

std::array<Corner, 2 * kFragments> FragmentBoxes()
{
  return {{{-6., -1., -1.},
           {-4., 1., 1.},
           {-4., -1., -1.},
           {-2., 1., 1.},
           {0., -1., -1.},
           {2., 1., 1.},
           {2., -1., -1.},
           {4., 1., 1.},
           {6., -1., -1.},
           {8., 1., 1.},
           {8., -1., -1.},
           {10., 1., 1.}}};
}

std::array<int, kDaughters> gSafetyCalls{};

struct MappedSafetyNavigator {
  static Precision CandidateSafetyToIn(int rootId, int daughterId, Vector3D<Precision>)
  {
    VECGEOM_ASSERT(rootId == 23);
    VECGEOM_ASSERT(daughterId >= 0 && daughterId < kDaughters);
    ++gSafetyCalls[daughterId];
    constexpr Precision safety[kDaughters] = {5., 0.5, 3.};
    return safety[daughterId];
  }
};

struct BoxSafetyNavigator {
  static Precision CandidateSafetyToIn(int, int boxId, Vector3D<Precision>)
  {
    return boxId < 5 ? Precision(10 + 2 * boxId) : Precision(100 + 2 * (boxId - 5));
  }
};

void TestMappedQueries()
{
  auto boxes                    = FragmentBoxes();
  int const mapping[kFragments] = {0, 0, 1, 1, 2, 2};
  IndexedBVH<float> bvh(17, boxes.data(), kFragments, mapping, kDaughters);

  VECGEOM_ASSERT(bvh.GetRootId() == 17);
  VECGEOM_ASSERT(bvh.GetRootNChild() == kFragments);
  VECGEOM_ASSERT(bvh.GetRootNDaughter() == kDaughters);
  VECGEOM_ASSERT(bvh.GetBoxToDaughter() != nullptr);
  for (int boxId = 0; boxId < kFragments; ++boxId)
    VECGEOM_ASSERT(bvh.GetDaughterId(boxId) == mapping[boxId]);

  int locatedBox = -1;
  const Vector3D<float> insidePoint(3.f, 0.f, 0.f);
  for (int boxId = 0; boxId < kFragments; ++boxId)
    if (bvh.BoxContains(boxId, insidePoint)) {
      locatedBox = boxId;
      break;
    }
  const bool found = locatedBox >= 0;
  VECGEOM_ASSERT(found);
  VECGEOM_ASSERT(locatedBox == 3);
  VECGEOM_ASSERT(bvh.GetDaughterId(locatedBox) == 1);

  const Vector3D<float> outsidePoint(20.f, 0.f, 0.f);
  bool outsideFound = false;
  for (int boxId = 0; boxId < kFragments; ++boxId)
    outsideFound |= bvh.BoxContains(boxId, outsidePoint);
  VECGEOM_ASSERT(!outsideFound);

  std::array<bool, kDaughters> rayHit{};
  const Vector3D<float> rayPoint(-20.f, 0.f, 0.f);
  const Vector3D<float> inverseDirection(1.f, InfinityLength<float>(), InfinityLength<float>());
  float approach;
  for (int boxId = 0; boxId < kFragments; ++boxId)
    if (bvh.IntersectBox(boxId, rayPoint, inverseDirection, 100.f, approach)) rayHit[bvh.GetDaughterId(boxId)] = true;
  for (bool hit : rayHit)
    VECGEOM_ASSERT(hit);
}

void TestMappedSafetyHierarchy()
{
  auto fragmentBoxes            = FragmentBoxes();
  int const mapping[kFragments] = {0, 0, 1, 1, 2, 2};
  IndexedBVH<float> split(23, fragmentBoxes.data(), kFragments, mapping, kDaughters);

  VECGEOM_ASSERT(split.HasDaughterMap());
  VECGEOM_ASSERT(split.GetRootNDaughter() == kDaughters);
  VECGEOM_ASSERT(split.GetAllocatedSize() == split.GetDeviceAllocatedSize());

  gSafetyCalls.fill(0);
  const Vector3D<Precision> point(3., 0., 0.);
  const auto safety = BVHNavigatorTestAccess::ComputeBVHSafety<MappedSafetyNavigator>(split, point, Precision(100.));
  VECGEOM_ASSERT(std::abs(safety - Precision(0.5)) < Precision(1.e-12));
  VECGEOM_ASSERT(gSafetyCalls[1] > 0);

  double nodes = 0., boxTests = 0., candidates = 0.;
  split.EstimateTraversalWork(nodes, boxTests, candidates);
  VECGEOM_ASSERT(nodes > 0. && boxTests > 0. && candidates > 0.);
  split.EstimateSafetyWork(nodes, boxTests, candidates);
  VECGEOM_ASSERT(nodes > 0. && boxTests > 0. && candidates > 0.);
}

void TestSafetyTraversalPruning()
{
  constexpr int primitiveCount = 10;
  std::array<Corner, 2 * primitiveCount> boxes;
  for (int prim = 0; prim < primitiveCount; ++prim) {
    const Precision xmin = prim < 5 ? Precision(10 + 2 * prim) : Precision(100 + 2 * (prim - 5));
    boxes[2 * prim]      = Corner(xmin, -1., -1.);
    boxes[2 * prim + 1]  = Corner(xmin + 1., 1., 1.);
  }
  IndexedBVH<float> bvh(0, boxes.data(), primitiveCount);

  const Vector3D<Precision> point(0., 0., 0.);
  const auto safety = BVHNavigatorTestAccess::ComputeBVHSafety<BoxSafetyNavigator>(bvh, point, Precision(2000.));
  VECGEOM_ASSERT(std::abs(safety - Precision(10.)) < Precision(1.e-6));

  long visitedNodes = 0, visitedLeaves = 0, boxTests = 0, relevantBoxes = 0, limitShortcuts = 0, candidateCalls = 0,
       cutNodes                 = 0;
  const auto instrumentedSafety = BVHNavigatorTestAccess::ComputeSafetyBenchmark<BoxSafetyNavigator>(
      bvh, point, Precision(2000.), InfinityLength<Precision>(), -InfinityLength<Precision>(), visitedNodes,
      visitedLeaves, boxTests, relevantBoxes, limitShortcuts, candidateCalls, cutNodes);
  VECGEOM_ASSERT(std::abs(instrumentedSafety - safety) < Precision(1.e-6));
  VECGEOM_ASSERT(visitedNodes > 0 && visitedLeaves > 0 && candidateCalls > 0 && cutNodes > 0);
}

void TestMappedInputValidation()
{
  std::array<Corner, 4> boxes{{{-2., -1., -1.}, {0., 1., 1.}, {0., -1., -1.}, {2., 1., 1.}}};
  int const sparseMap[2] = {0, 2};
  bool threw             = false;
  try {
    IndexedBVH<float> invalid(0, boxes.data(), 2, sparseMap, 3);
  } catch (std::runtime_error const &) {
    threw = true;
  }
  VECGEOM_ASSERT(threw);
}

} // namespace

int main()
{
  TestVolumeNavigationBuildPolicy();
  TestMappedQueries();
  TestMappedSafetyHierarchy();
  TestSafetyTraversalPruning();
  TestMappedInputValidation();
  std::cout << "TestIndexedBVHVolume passed\n";
  return 0;
}
