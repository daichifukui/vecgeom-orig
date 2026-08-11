#include "VecGeom/base/Assert.h"
#include "VecGeom/base/IndexedBVH.h"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace vecgeom;

namespace {

using Corner = Vector3D<Precision>;

constexpr int kFragments = 6;
constexpr int kDaughters = 3;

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

std::array<Corner, 2 * kDaughters> DaughterBoxes()
{
  return {{{-6., -1., -1.}, {-2., 1., 1.}, {0., -1., -1.}, {4., 1., 1.}, {6., -1., -1.}, {10., 1., 1.}}};
}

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

  int locatedBox   = -1;
  const bool found = bvh.LocatePoint(Vector3D<Precision>(3., 0., 0.), [&](int boxId) {
    locatedBox = boxId;
    return true;
  });
  VECGEOM_ASSERT(found);
  VECGEOM_ASSERT(locatedBox == 3);
  VECGEOM_ASSERT(bvh.GetDaughterId(locatedBox) == 1);

  bool outsideHookCalled = false;
  VECGEOM_ASSERT(!bvh.LocatePoint(Vector3D<Precision>(20., 0., 0.), [&](int) {
    outsideHookCalled = true;
    return true;
  }));
  VECGEOM_ASSERT(!outsideHookCalled);

  std::array<bool, kDaughters> rayHit{};
  bvh.Intersect<true>(Vector3D<Precision>(-20., 0., 0.), Vector3D<Precision>(1., 0., 0.), Precision(100.),
                      [&](BVHIntersectContext<float> &ctx) {
                        rayHit[bvh.GetDaughterId(ctx.primID)] = true;
                        return false;
                      });
  for (bool hit : rayHit)
    VECGEOM_ASSERT(hit);
}

void TestOriginalSafetyHierarchy()
{
  auto fragmentBoxes            = FragmentBoxes();
  auto daughterBoxes            = DaughterBoxes();
  int const mapping[kFragments] = {0, 0, 1, 1, 2, 2};
  IndexedBVH<float> split(23, fragmentBoxes.data(), kFragments, mapping, kDaughters);
  IndexedBVH<float> original(23, daughterBoxes.data(), kDaughters);

  VECGEOM_ASSERT(split.HasDaughterMap());
  VECGEOM_ASSERT(split.GetRootNDaughter() == kDaughters);
  VECGEOM_ASSERT(!original.HasDaughterMap());
  VECGEOM_ASSERT(original.GetRootNDaughter() == 0);
  VECGEOM_ASSERT(split.GetAllocatedSize() == split.GetDeviceAllocatedSize());
  VECGEOM_ASSERT(original.GetAllocatedSize() == original.GetDeviceAllocatedSize());

  int primaryCalls = 0;
  split.SafetyPointQuery<false>(Vector3D<Precision>(5., 0., 0.), [&](BVHPointQueryContext<float> &ctx) {
    ++primaryCalls;
    VECGEOM_ASSERT(split.GetSafetyDaughterId(ctx.primID) == mapping[ctx.primID]);
  });
  VECGEOM_ASSERT(primaryCalls == kFragments);

  const std::size_t splitBytes    = split.GetAllocatedSize();
  const std::size_t originalBytes = original.GetAllocatedSize();
  split.AdoptOriginalSafetyHierarchy(original);

  VECGEOM_ASSERT(split.UsesOriginalSafetyHierarchy());
  VECGEOM_ASSERT(split.GetDaughterAABBs() != nullptr);
  VECGEOM_ASSERT(split.GetSafetyAABBs() == split.GetDaughterAABBs());
  VECGEOM_ASSERT(split.GetAllocatedSize() == splitBytes + originalBytes);
  VECGEOM_ASSERT(split.GetAllocatedSize() == split.GetDeviceAllocatedSize());
  VECGEOM_ASSERT(original.GetRootNChild() == 0);
  VECGEOM_ASSERT(original.GetAllocatedSize() == 0);

  int safetyCalls = 0;
  split.SafetyPointQuery<false>(Vector3D<Precision>(5., 0., 0.), [&](BVHPointQueryContext<float> &ctx) {
    ++safetyCalls;
    VECGEOM_ASSERT(ctx.primID >= 0 && ctx.primID < kDaughters);
    VECGEOM_ASSERT(split.GetSafetyDaughterId(ctx.primID) == ctx.primID);
  });
  VECGEOM_ASSERT(safetyCalls == kDaughters);

  int stillPrimaryCalls = 0;
  split.PointQuery<false>(Vector3D<Precision>(5., 0., 0.), [&](BVHPointQueryContext<float> &) { ++stillPrimaryCalls; });
  VECGEOM_ASSERT(stillPrimaryCalls == kFragments);

  double nodes = 0., boxTests = 0., candidates = 0.;
  split.EstimateTraversalWork(nodes, boxTests, candidates);
  VECGEOM_ASSERT(nodes > 0. && boxTests > 0. && candidates > 0.);
  split.EstimateSafetyWork(nodes, boxTests, candidates);
  VECGEOM_ASSERT(nodes > 0. && boxTests > 0. && candidates > 0.);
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
  TestOriginalSafetyHierarchy();
  TestMappedInputValidation();
  std::cout << "TestIndexedBVHVolume passed\n";
  return 0;
}
