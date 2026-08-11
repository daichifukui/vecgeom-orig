#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"

#include <cmath>
#include <chrono>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

using namespace vecgeom;

namespace {

#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
constexpr std::size_t kManagerConstructionPasses = 2;
#else
constexpr std::size_t kManagerConstructionPasses = 1;
#endif

// Test executor that deliberately changes the scheduler chunking while still
// invoking the VecGeom callback synchronously. This lets the test verify that
// BVH build jobs do not depend on a particular range partition.
class RecordingExecutor final : public BVHBuildExecutor {
public:
  std::size_t parallelForCalls{0};
  std::size_t taskCalls{0};
  std::size_t coveredJobs{0};
  std::size_t lastBegin{0};
  std::size_t lastEnd{0};
  std::size_t lastMinGrainSize{0};
  std::vector<std::size_t> jobCounts;

  void ParallelFor(std::size_t begin, std::size_t end, std::size_t minGrainSize, BVHBuildRangeTask task,
                   void *context) override
  {
    ++parallelForCalls;
    lastBegin        = begin;
    lastEnd          = end;
    lastMinGrainSize = minGrainSize;
    jobCounts.push_back(end - begin);

    if (begin == end) return;

    const std::size_t mid = begin + (end - begin) / 2;
    if (mid == begin || mid == end) {
      ++taskCalls;
      coveredJobs += end - begin;
      task(begin, end, context);
      return;
    }

    // Deliberately split the VecGeom range into two callbacks to verify that
    // the build context is independent of scheduler chunking.
    ++taskCalls;
    coveredJobs += mid - begin;
    task(begin, mid, context);

    ++taskCalls;
    coveredJobs += end - mid;
    task(mid, end, context);
  }
};

// Run one assigned job before failing. This exercises cleanup of completed
// constructor results without publishing a partially rebuilt hBVH entry.
class ThrowingExecutor final : public BVHBuildExecutor {
public:
  void ParallelFor(std::size_t begin, std::size_t end, std::size_t minGrainSize, BVHBuildRangeTask task,
                   void *context) override
  {
    (void)minGrainSize;
    if (begin < end) task(begin, begin + 1, context);
    throw std::runtime_error("intentional BVH executor failure");
  }
};

// Host-side structural snapshot of one BVH. The determinism test compares this
// instead of only checking navigation output, because a scheduler bug can keep
// tracks working while still changing primitive-box order, daughter mappings, or
// node arrays.
struct BVHSnapshot {
  int depth{0};
  int rootNChild{0};
  int rootNDaughter{0};
  std::vector<int> primId;
  std::vector<int> boxToDaughter;
  std::vector<int> offset;
  std::vector<int> nChild;
  std::vector<Vector3D<Precision>> aabbMin;
  std::vector<Vector3D<Precision>> aabbMax;
  std::vector<Vector3D<Precision>> daughterAABBMin;
  std::vector<Vector3D<Precision>> daughterAABBMax;
  std::vector<Vector3D<Precision>> nodeMin;
  std::vector<Vector3D<Precision>> nodeMax;
};

void TestSubdivisionMLimit()
{
  BVHManager::SetAABBSubdivisionMaxM(kMaximumAABBSubdivisionM + 1);
  VECGEOM_ASSERT(BVHManager::GetAABBSubdivisionMaxM() == kMaximumAABBSubdivisionM);
  auto config = BVHManager::GetAABBSubdivisionConfig();
  VECGEOM_ASSERT(config.fastMaxM == kMaximumAABBSubdivisionM);
  VECGEOM_ASSERT(config.balancedMaxM == kMaximumAABBSubdivisionM);
  VECGEOM_ASSERT(config.autoMaxM == kMaximumAABBSubdivisionM);

  BVHManager::SetAABBSubdivisionMaxM(-7);
  VECGEOM_ASSERT(BVHManager::GetAABBSubdivisionMaxM() == 0);

  config.fastMaxM     = kMaximumAABBSubdivisionM + 1;
  config.balancedMaxM = kMaximumAABBSubdivisionM + 1;
  config.autoMaxM     = kMaximumAABBSubdivisionM + 1;
  BVHManager::SetAABBSubdivisionConfig(config);
  config = BVHManager::GetAABBSubdivisionConfig();
  VECGEOM_ASSERT(config.fastMaxM == kMaximumAABBSubdivisionM);
  VECGEOM_ASSERT(config.balancedMaxM == kMaximumAABBSubdivisionM);
  VECGEOM_ASSERT(config.autoMaxM == kMaximumAABBSubdivisionM);

  BVHManager::SetAABBSubdivisionConfig(AABBSubdividerConfig{});
  BVHManager::SetAABBSubdivisionMaxM(0);
}

int NodeCount(int depth) { return (2 << depth) - 1; }

bool CloseVector(Vector3D<Precision> const &lhs, Vector3D<Precision> const &rhs)
{
  constexpr Precision tolerance = 1.e-12;
  return std::abs(lhs[0] - rhs[0]) < tolerance && std::abs(lhs[1] - rhs[1]) < tolerance &&
         std::abs(lhs[2] - rhs[2]) < tolerance;
}

template <typename Real_t>
BVHSnapshot SnapshotBVH(BVH<Real_t> const &bvh)
{
  BVHSnapshot snapshot;
  snapshot.depth         = bvh.GetDepth();
  snapshot.rootNChild    = bvh.GetRootNChild();
  snapshot.rootNDaughter = bvh.GetRootNDaughter();

  const int nodeCount = NodeCount(snapshot.depth);
  snapshot.primId.assign(bvh.GetPrimId(), bvh.GetPrimId() + snapshot.rootNChild);
  snapshot.offset.assign(bvh.GetOffset(), bvh.GetOffset() + nodeCount);
  snapshot.nChild.assign(bvh.GetNChild(), bvh.GetNChild() + nodeCount);

  if (bvh.GetBoxToDaughter())
    snapshot.boxToDaughter.assign(bvh.GetBoxToDaughter(), bvh.GetBoxToDaughter() + snapshot.rootNChild);

  for (int i = 0; i < snapshot.rootNChild; ++i) {
    snapshot.aabbMin.push_back(Vector3D<Precision>(bvh.GetAABBs()[i].Min()));
    snapshot.aabbMax.push_back(Vector3D<Precision>(bvh.GetAABBs()[i].Max()));
  }
  if (bvh.GetDaughterAABBs()) {
    for (int i = 0; i < snapshot.rootNDaughter; ++i) {
      snapshot.daughterAABBMin.push_back(Vector3D<Precision>(bvh.GetDaughterAABBs()[i].Min()));
      snapshot.daughterAABBMax.push_back(Vector3D<Precision>(bvh.GetDaughterAABBs()[i].Max()));
    }
  }
  for (int i = 0; i < nodeCount; ++i) {
    snapshot.nodeMin.push_back(Vector3D<Precision>(bvh.GetNodes()[i].Min()));
    snapshot.nodeMax.push_back(Vector3D<Precision>(bvh.GetNodes()[i].Max()));
  }
  return snapshot;
}

template <typename Real_t>
BVHSnapshot SnapshotBVH(IndexedBVH<Real_t> const &bvh)
{
  BVHSnapshot snapshot;
  snapshot.rootNChild    = bvh.GetRootNChild();
  snapshot.rootNDaughter = bvh.GetRootNDaughter();

  snapshot.primId.assign(bvh.GetPrimId(), bvh.GetPrimId() + snapshot.rootNChild);
  if (bvh.GetBoxToDaughter())
    snapshot.boxToDaughter.assign(bvh.GetBoxToDaughter(), bvh.GetBoxToDaughter() + snapshot.rootNChild);

  std::vector<std::pair<int, int>> pending{{0, 0}};
  while (!pending.empty()) {
    auto const [nodeId, depth] = pending.back();
    pending.pop_back();
    snapshot.depth   = std::max(snapshot.depth, depth);
    auto const &node = bvh.GetNodes()[nodeId];
    snapshot.offset.push_back(node.first);
    snapshot.nChild.push_back(node.count);
    auto const bounds = node.Bounds();
    snapshot.nodeMin.emplace_back(bounds.Min());
    snapshot.nodeMax.emplace_back(bounds.Max());
    if (!node.IsLeaf()) {
      pending.emplace_back(node.first + 1, depth + 1);
      pending.emplace_back(node.first, depth + 1);
    }
  }

  for (int i = 0; i < snapshot.rootNChild; ++i) {
    snapshot.aabbMin.emplace_back(bvh.GetAABBs()[i].Min());
    snapshot.aabbMax.emplace_back(bvh.GetAABBs()[i].Max());
  }
  if (bvh.GetDaughterAABBs()) {
    for (int i = 0; i < snapshot.rootNDaughter; ++i) {
      snapshot.daughterAABBMin.emplace_back(bvh.GetDaughterAABBs()[i].Min());
      snapshot.daughterAABBMax.emplace_back(bvh.GetDaughterAABBs()[i].Max());
    }
  }
  return snapshot;
}

void AssertVectorsEqual(std::vector<Vector3D<Precision>> const &lhs, std::vector<Vector3D<Precision>> const &rhs)
{
  VECGEOM_ASSERT(lhs.size() == rhs.size());
  for (std::size_t i = 0; i < lhs.size(); ++i)
    VECGEOM_ASSERT(CloseVector(lhs[i], rhs[i]));
}

void AssertEqual(BVHSnapshot const &lhs, BVHSnapshot const &rhs)
{
  VECGEOM_ASSERT(lhs.depth == rhs.depth);
  VECGEOM_ASSERT(lhs.rootNChild == rhs.rootNChild);
  VECGEOM_ASSERT(lhs.rootNDaughter == rhs.rootNDaughter);
  VECGEOM_ASSERT(lhs.primId == rhs.primId);
  VECGEOM_ASSERT(lhs.boxToDaughter == rhs.boxToDaughter);
  VECGEOM_ASSERT(lhs.offset == rhs.offset);
  VECGEOM_ASSERT(lhs.nChild == rhs.nChild);
  AssertVectorsEqual(lhs.aabbMin, rhs.aabbMin);
  AssertVectorsEqual(lhs.aabbMax, rhs.aabbMax);
  AssertVectorsEqual(lhs.daughterAABBMin, rhs.daughterAABBMin);
  AssertVectorsEqual(lhs.daughterAABBMax, rhs.daughterAABBMax);
  AssertVectorsEqual(lhs.nodeMin, rhs.nodeMin);
  AssertVectorsEqual(lhs.nodeMax, rhs.nodeMax);
}

#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
template <typename Real_t>
void AssertEquivalentInputs(BVH<Real_t> const &legacy, IndexedBVH<Real_t> const &indexed)
{
  VECGEOM_ASSERT(indexed.GetRootId() == static_cast<int>(legacy.GetRootId()));
  VECGEOM_ASSERT(indexed.GetRootNChild() == legacy.GetRootNChild());
  VECGEOM_ASSERT(indexed.GetRootNDaughter() == legacy.GetRootNDaughter());
  VECGEOM_ASSERT(indexed.HasDaughterMap() == (legacy.GetBoxToDaughter() != nullptr));
  VECGEOM_ASSERT(indexed.UsesOriginalSafetyHierarchy() == legacy.UsesOriginalSafetyHierarchy());
  VECGEOM_ASSERT((indexed.GetDaughterAABBs() != nullptr) == (legacy.GetDaughterAABBs() != nullptr));
  VECGEOM_ASSERT(indexed.GetDeviceAllocatedSize() <= indexed.GetAllocatedSize());

  for (int boxId = 0; boxId < legacy.GetRootNChild(); ++boxId) {
    VECGEOM_ASSERT(indexed.GetDaughterId(boxId) == legacy.GetDaughterId(boxId));
    VECGEOM_ASSERT(CloseVector(Vector3D<Precision>(indexed.GetAABBs()[boxId].Min()),
                               Vector3D<Precision>(legacy.GetAABBs()[boxId].Min())));
    VECGEOM_ASSERT(CloseVector(Vector3D<Precision>(indexed.GetAABBs()[boxId].Max()),
                               Vector3D<Precision>(legacy.GetAABBs()[boxId].Max())));
  }

  if (legacy.GetDaughterAABBs()) {
    for (int daughterId = 0; daughterId < legacy.GetRootNDaughter(); ++daughterId) {
      VECGEOM_ASSERT(indexed.GetSafetyDaughterId(daughterId) == daughterId);
      VECGEOM_ASSERT(CloseVector(Vector3D<Precision>(indexed.GetDaughterAABBs()[daughterId].Min()),
                                 Vector3D<Precision>(legacy.GetDaughterAABBs()[daughterId].Min())));
      VECGEOM_ASSERT(CloseVector(Vector3D<Precision>(indexed.GetDaughterAABBs()[daughterId].Max()),
                                 Vector3D<Precision>(legacy.GetDaughterAABBs()[daughterId].Max())));
    }
  }
}

void AssertManagerInputsEquivalent(LogicalVolume const &volume)
{
  auto const *legacy  = BVHManager::GetLegacyBVH(&volume);
  auto const *indexed = BVHManager::GetBVH(&volume);
  VECGEOM_ASSERT(legacy != nullptr);
  VECGEOM_ASSERT(indexed != nullptr);
  AssertEquivalentInputs(*legacy, *indexed);
}
#endif

// Verify the executor contract and the supported build-job meanings: one
// constructor job per non-empty logical volume, plus prefilter and subdivision
// jobs for split-capable builds.
void TestExecutorScheduling()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox(10., 10., 10.);
  UnplacedBox daughterBox(1., 1., 1.);
  LogicalVolume world("executor_world", &worldBox);
  LogicalVolume daughter("executor_daughter", &daughterBox);

  Transformation3D left(-2., 0., 0.);
  Transformation3D right(2., 0., 0.);
  world.PlaceDaughter("left", &daughter, &left);
  world.PlaceDaughter("right", &daughter, &right);

  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  auto *worldPlaced = world.Place();
  GeoManager::Instance().SetWorld(worldPlaced);
  GeoManager::Instance().CloseGeometry();

  VECGEOM_ASSERT(BVHManager::GetBuildThreadCount() == BVHManager::kCPUCount);
  BVHManager::SetBuildThreadCount(2);
  VECGEOM_ASSERT(BVHManager::GetBuildThreadCount() == 2);
  BVHManager::Init();
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id()) != nullptr);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif

  RecordingExecutor executor;
  BVHManager::SetBuildExecutor(&executor);
  BVHManager::Init();
  BVHManager::SetBuildExecutor(nullptr);

  VECGEOM_ASSERT(executor.parallelForCalls == kManagerConstructionPasses);
  VECGEOM_ASSERT(executor.lastBegin == 0);
  VECGEOM_ASSERT(executor.lastEnd == 1);
  VECGEOM_ASSERT(executor.coveredJobs == kManagerConstructionPasses * executor.lastEnd);
  VECGEOM_ASSERT(executor.lastMinGrainSize >= 1);
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id()) != nullptr);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif

  const auto stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.logicalVolumes == GeoManager::Instance().GetRegisteredVolumesCount());
  VECGEOM_ASSERT(stats.originalBoxes == world.GetDaughters().size());
  VECGEOM_ASSERT(stats.finalBoxes >= stats.originalBoxes);

  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kFast);
  RecordingExecutor splitExecutor;
  BVHManager::SetBuildExecutor(&splitExecutor);
  BVHManager::Init();
  BVHManager::SetBuildExecutor(nullptr);
  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);

  VECGEOM_ASSERT(splitExecutor.parallelForCalls == 2 + kManagerConstructionPasses);
  VECGEOM_ASSERT(splitExecutor.jobCounts.size() == 2 + kManagerConstructionPasses);
  VECGEOM_ASSERT(splitExecutor.jobCounts[0] == world.GetDaughters().size());
  VECGEOM_ASSERT(splitExecutor.jobCounts[1] == 0);
  VECGEOM_ASSERT(splitExecutor.jobCounts[2] == 1);
  if (kManagerConstructionPasses == 2) VECGEOM_ASSERT(splitExecutor.jobCounts[3] == 1);
  VECGEOM_ASSERT(splitExecutor.coveredJobs == world.GetDaughters().size() + kManagerConstructionPasses);
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id()) != nullptr);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif

  GeoManager::Instance().Clear();
}

// Independent logical-volume BVHs must remain byte-for-byte deterministic when
// their constructors run concurrently through the built-in executor.
void TestParallelBVHConstruction()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox(100., 100., 100.);
  UnplacedBox motherBox(20., 20., 20.);
  UnplacedBox leafBox(1., 1., 1.);
  LogicalVolume world("parallel_bvh_world", &worldBox);
  LogicalVolume motherA("parallel_bvh_mother_a", &motherBox);
  LogicalVolume motherB("parallel_bvh_mother_b", &motherBox);
  LogicalVolume leaf("parallel_bvh_leaf", &leafBox);

  Transformation3D leafA1(-8., -3., 0.);
  Transformation3D leafA2(0., 4., -2.);
  Transformation3D leafA3(9., -1., 3.);
  Transformation3D leafB1(-7., 5., 1.);
  Transformation3D leafB2(1., -5., -3.);
  Transformation3D leafB3(8., 2., 4.);
  motherA.PlaceDaughter("leaf_a1", &leaf, &leafA1);
  motherA.PlaceDaughter("leaf_a2", &leaf, &leafA2);
  motherA.PlaceDaughter("leaf_a3", &leaf, &leafA3);
  motherB.PlaceDaughter("leaf_b1", &leaf, &leafB1);
  motherB.PlaceDaughter("leaf_b2", &leaf, &leafB2);
  motherB.PlaceDaughter("leaf_b3", &leaf, &leafB3);

  Transformation3D leftMother(-40., 0., 0.);
  Transformation3D rightMother(40., 0., 0.);
  world.PlaceDaughter("mother_a", &motherA, &leftMother);
  world.PlaceDaughter("mother_b", &motherB, &rightMother);

  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  BVHManager::SetBuildThreadCount(1);
  auto *worldPlaced = world.Place();
  GeoManager::Instance().SetWorld(worldPlaced);
  GeoManager::Instance().CloseGeometry();
  BVHManager::Init();

  auto const serialWorld   = SnapshotBVH(*BVHManager::GetBVH(world.id()));
  auto const serialMotherA = SnapshotBVH(*BVHManager::GetBVH(motherA.id()));
  auto const serialMotherB = SnapshotBVH(*BVHManager::GetBVH(motherB.id()));
  auto const serialStats   = BVHManager::GetBuildStatistics();

  BVHManager::SetBuildThreadCount(3);
  BVHManager::Init();
  auto const parallelStats = BVHManager::GetBuildStatistics();

  AssertEqual(serialWorld, SnapshotBVH(*BVHManager::GetBVH(world.id())));
  AssertEqual(serialMotherA, SnapshotBVH(*BVHManager::GetBVH(motherA.id())));
  AssertEqual(serialMotherB, SnapshotBVH(*BVHManager::GetBVH(motherB.id())));
  VECGEOM_ASSERT(parallelStats.finalBoxes == serialStats.finalBoxes);
  VECGEOM_ASSERT(parallelStats.indexedHostAllocatedBytes == serialStats.indexedHostAllocatedBytes);
  VECGEOM_ASSERT(parallelStats.hostAllocatedBytes == parallelStats.indexedHostAllocatedBytes);
  VECGEOM_ASSERT(parallelStats.indexedBVHConstructionElapsed > 0.);
  VECGEOM_ASSERT(parallelStats.indexedBVHConstructionWorkerElapsed > 0.);
  VECGEOM_ASSERT(parallelStats.bvhConstructionElapsed == parallelStats.indexedBVHConstructionElapsed);
  VECGEOM_ASSERT(parallelStats.bvhConstructionWorkerElapsed == parallelStats.indexedBVHConstructionWorkerElapsed);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  VECGEOM_ASSERT(parallelStats.legacyHostAllocatedBytes == serialStats.legacyHostAllocatedBytes);
  VECGEOM_ASSERT(parallelStats.legacyBVHConstructionElapsed > 0.);
  VECGEOM_ASSERT(parallelStats.legacyBVHConstructionWorkerElapsed > 0.);
  AssertManagerInputsEquivalent(world);
  AssertManagerInputsEquivalent(motherA);
  AssertManagerInputsEquivalent(motherB);
#endif

  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  GeoManager::Instance().Clear();
}

// Construction results remain privately owned until every executor job
// succeeds, so a failed rebuild must preserve the previously published BVH.
void TestConstructionFailurePreservesPublishedBVH()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox(10., 10., 10.);
  UnplacedBox daughterBox(1., 1., 1.);
  LogicalVolume world("construction_failure_world", &worldBox);
  LogicalVolume daughter("construction_failure_daughter", &daughterBox);
  Transformation3D daughterTransform(2., 0., 0.);
  world.PlaceDaughter("daughter", &daughter, &daughterTransform);

  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  BVHManager::SetBuildThreadCount(1);
  auto *worldPlaced = world.Place();
  GeoManager::Instance().SetWorld(worldPlaced);
  GeoManager::Instance().CloseGeometry();
  BVHManager::Init();
  auto const *publishedBVH     = BVHManager::GetBVH(world.id());
  auto const publishedSnapshot = SnapshotBVH(*publishedBVH);
  auto const publishedStats    = BVHManager::GetBuildStatistics();
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  auto const *publishedLegacyBVH = BVHManager::GetLegacyBVH(world.id());
  AssertManagerInputsEquivalent(world);
#endif
  auto const recipePath = std::filesystem::temp_directory_path() /
                          ("vecgeom-bvh-failed-rebuild-" +
                           std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".vgbvh");
  std::string recipeError;
  VECGEOM_ASSERT(BVHManager::WriteAABBSubdivisionRecipe(recipePath.string(), &recipeError));
  std::filesystem::remove(recipePath);

  ThrowingExecutor executor;
  BVHManager::SetBuildExecutor(&executor);
  bool caught = false;
  try {
    BVHManager::Init();
  } catch (std::runtime_error const &) {
    caught = true;
  }
  BVHManager::SetBuildExecutor(nullptr);

  VECGEOM_ASSERT(caught);
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id()) == publishedBVH);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  VECGEOM_ASSERT(BVHManager::GetLegacyBVH(world.id()) == publishedLegacyBVH);
  AssertManagerInputsEquivalent(world);
#endif
  AssertEqual(publishedSnapshot, SnapshotBVH(*BVHManager::GetBVH(world.id())));
  auto const retainedStats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(retainedStats.logicalVolumes == publishedStats.logicalVolumes);
  VECGEOM_ASSERT(retainedStats.originalBoxes == publishedStats.originalBoxes);
  VECGEOM_ASSERT(retainedStats.finalBoxes == publishedStats.finalBoxes);
  VECGEOM_ASSERT(BVHManager::WriteAABBSubdivisionRecipe(recipePath.string(), &recipeError));
  std::filesystem::remove(recipePath);

  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  GeoManager::Instance().Clear();
}

// Build the same split-capable geometry twice: once with forced serial
// scheduling and once through a chunking executor. The accepted split boxes,
// box-to-daughter map, optional original-Safety hierarchy, and final BVH node
// arrays must be identical.
void TestSplitBuildDeterminism()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox(500., 500., 50.);
  UnplacedBox skinnyBox(120., 0.25, 0.25);
  LogicalVolume world("split_determinism_world", &worldBox);
  LogicalVolume skinny("split_determinism_skinny", &skinnyBox);

  Transformation3D left(-180., 0., 0., 0., 0., 45.);
  Transformation3D center(0., 0., 0., 0., 0., 45.);
  Transformation3D right(180., 0., 0., 0., 0., 45.);
  world.PlaceDaughter("left_skinny", &skinny, &left);
  world.PlaceDaughter("center_skinny", &skinny, &center);
  world.PlaceDaughter("right_skinny", &skinny, &right);

  auto splitConfig                     = BVHManager::GetAABBSubdivisionConfig();
  splitConfig.mode                     = AABBSubdivisionMode::kBalanced;
  splitConfig.balancedMaxM             = 4;
  splitConfig.balancedMinCostReduction = -1.;
  splitConfig.minSafetyCostReduction   = -1.;
  BVHManager::SetAABBSubdivisionConfig(splitConfig);
  BVHManager::SetBuildThreadCount(1);
  auto *worldPlaced = world.Place();
  GeoManager::Instance().SetWorld(worldPlaced);
  GeoManager::Instance().CloseGeometry();
  BVHManager::Init();

  auto const *serialBVH = BVHManager::GetBVH(world.id());
  VECGEOM_ASSERT(serialBVH != nullptr);
  auto const serialSnapshot = SnapshotBVH(*serialBVH);
  auto const serialStats    = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(serialStats.acceptedSplits > 0);
  VECGEOM_ASSERT(serialStats.finalBoxes > serialStats.originalBoxes);
  VECGEOM_ASSERT(serialSnapshot.rootNChild > static_cast<int>(world.GetDaughters().size()));
  VECGEOM_ASSERT(serialSnapshot.rootNDaughter == static_cast<int>(world.GetDaughters().size()));
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif

  RecordingExecutor executor;
  BVHManager::SetBuildExecutor(&executor);
  BVHManager::Init();
  BVHManager::SetBuildExecutor(nullptr);
  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
  BVHManager::SetAABBSubdivisionMaxM(0);

  auto const *parallelBVH = BVHManager::GetBVH(world.id());
  VECGEOM_ASSERT(parallelBVH != nullptr);
  auto const parallelSnapshot = SnapshotBVH(*parallelBVH);
  auto const parallelStats    = BVHManager::GetBuildStatistics();

  VECGEOM_ASSERT(executor.parallelForCalls == 2 + kManagerConstructionPasses);
  VECGEOM_ASSERT(executor.jobCounts.size() == 2 + kManagerConstructionPasses);
  VECGEOM_ASSERT(executor.jobCounts[0] == world.GetDaughters().size());
  VECGEOM_ASSERT(executor.jobCounts[1] == world.GetDaughters().size());
  VECGEOM_ASSERT(executor.jobCounts[2] == 1);
  if (kManagerConstructionPasses == 2) VECGEOM_ASSERT(executor.jobCounts[3] == 1);
  VECGEOM_ASSERT(parallelStats.acceptedSplits == serialStats.acceptedSplits);
  VECGEOM_ASSERT(parallelStats.finalBoxes == serialStats.finalBoxes);
  AssertEqual(serialSnapshot, parallelSnapshot);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif

  GeoManager::Instance().Clear();
}

// The post-build gate must discard a split tree whose complete BVH cost does
// not improve, while a negative threshold preserves the raw split product for
// tests and expert studies that need to bypass the performance policy.
void TestPostBuildCostGate()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox(500., 500., 50.);
  UnplacedBox skinnyBox(120., 0.25, 0.25);
  LogicalVolume world("cost_gate_world", &worldBox);
  LogicalVolume skinny("cost_gate_skinny", &skinnyBox);

  Transformation3D left(-180., 0., 0., 0., 0., 45.);
  Transformation3D center(0., 0., 0., 0., 0., 45.);
  Transformation3D right(180., 0., 0., 0., 0., 45.);
  world.PlaceDaughter("left_skinny", &skinny, &left);
  world.PlaceDaughter("center_skinny", &skinny, &center);
  world.PlaceDaughter("right_skinny", &skinny, &right);

  auto *worldPlaced = world.Place();
  GeoManager::Instance().SetWorld(worldPlaced);
  GeoManager::Instance().CloseGeometry();

  AABBSubdividerConfig config;
  config.mode                     = AABBSubdivisionMode::kBalanced;
  config.balancedMaxM             = 4;
  config.balancedMinCostReduction = 1.;
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::Init();

  auto stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.costEvaluatedLogicalVolumes == 1);
  VECGEOM_ASSERT(stats.costRejectedLogicalVolumes == 1);
  VECGEOM_ASSERT(stats.distanceCostRejectedLogicalVolumes == 1);
  VECGEOM_ASSERT(stats.originalSafetyBVHLogicalVolumes == 0);
  VECGEOM_ASSERT(stats.costRejectedSplits == world.GetDaughters().size());
  VECGEOM_ASSERT(stats.acceptedSplits == 0);
  VECGEOM_ASSERT(stats.finalBoxes == stats.originalBoxes);
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id())->GetRootNChild() == static_cast<int>(world.GetDaughters().size()));
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif

  config.balancedMinCostReduction = -1.;
  config.minSafetyCostReduction   = 1.;
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::Init();
  stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.costEvaluatedLogicalVolumes == 1);
  VECGEOM_ASSERT(stats.costRejectedLogicalVolumes == 0);
  VECGEOM_ASSERT(stats.distanceCostRejectedLogicalVolumes == 0);
  VECGEOM_ASSERT(stats.originalSafetyBVHLogicalVolumes == 1);
  VECGEOM_ASSERT(stats.acceptedSplits == world.GetDaughters().size());
  VECGEOM_ASSERT(stats.finalBoxes > stats.originalBoxes);
  auto const *originalSafetyBVH = BVHManager::GetBVH(world.id());
  VECGEOM_ASSERT(originalSafetyBVH->GetRootNChild() > static_cast<int>(world.GetDaughters().size()));
  VECGEOM_ASSERT(originalSafetyBVH->UsesOriginalSafetyHierarchy());
  VECGEOM_ASSERT(originalSafetyBVH->GetDaughterAABBs() != nullptr);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif
  auto const originalSafetyBytes = originalSafetyBVH->GetAllocatedSize();

  config.minSafetyCostReduction = -1.;
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::Init();
  stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.costEvaluatedLogicalVolumes == 1);
  VECGEOM_ASSERT(stats.costRejectedLogicalVolumes == 0);
  VECGEOM_ASSERT(stats.originalSafetyBVHLogicalVolumes == 0);
  VECGEOM_ASSERT(stats.acceptedSplits == world.GetDaughters().size());
  auto const *splitSafetyBVH = BVHManager::GetBVH(world.id());
  VECGEOM_ASSERT(splitSafetyBVH->GetRootNChild() > static_cast<int>(world.GetDaughters().size()));
  VECGEOM_ASSERT(!splitSafetyBVH->UsesOriginalSafetyHierarchy());
  VECGEOM_ASSERT(splitSafetyBVH->GetDaughterAABBs() == nullptr);
#ifdef VECGEOM_NAVIGATION_LEGACY_BVH
  AssertManagerInputsEquivalent(world);
#endif
  VECGEOM_ASSERT(splitSafetyBVH->GetAllocatedSize() < originalSafetyBytes);

  BVHManager::SetAABBSubdivisionConfig(AABBSubdividerConfig{});
  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  GeoManager::Instance().Clear();
}

// Fast mode must keep identity BVH storage when a mother is too large or only
// a sparse fraction of its daughters would benefit from subdivision.
void TestFastMotherPolicy()
{
  GeoManager::Instance().Clear();

  UnplacedBox worldBox(500., 500., 50.);
  UnplacedBox regularBox(1., 1., 1.);
  UnplacedBox skinnyBox(120., 0.25, 0.25);
  LogicalVolume world("fast_policy_world", &worldBox);
  LogicalVolume regular("fast_policy_regular", &regularBox);
  LogicalVolume skinny("fast_policy_skinny", &skinnyBox);

  Transformation3D skinnyTransform(-180., 0., 0., 0., 0., 45.);
  Transformation3D regular1(-40., 0., 0.);
  Transformation3D regular2(40., 0., 0.);
  Transformation3D regular3(180., 0., 0.);
  world.PlaceDaughter("skinny", &skinny, &skinnyTransform);
  world.PlaceDaughter("regular1", &regular, &regular1);
  world.PlaceDaughter("regular2", &regular, &regular2);
  world.PlaceDaughter("regular3", &regular, &regular3);

  auto *worldPlaced = world.Place();
  GeoManager::Instance().SetWorld(worldPlaced);
  GeoManager::Instance().CloseGeometry();

  AABBSubdividerConfig config;
  config.mode                              = AABBSubdivisionMode::kFast;
  config.fastMinCostReduction              = -1.;
  config.minSafetyCostReduction            = -1.;
  config.fastMaxDaughtersPerMother         = 3;
  config.fastMinCandidateFractionPerMother = 0.;
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::Init();
  auto stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.fastMotherSkippedDaughters == world.GetDaughters().size());
  VECGEOM_ASSERT(stats.acceptedSplits == 0);
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id())->GetRootNChild() == static_cast<int>(world.GetDaughters().size()));

  config.fastMaxDaughtersPerMother         = 10;
  config.fastMinCandidateFractionPerMother = Precision(0.5);
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::Init();
  stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.fastMotherSkippedDaughters == world.GetDaughters().size());
  VECGEOM_ASSERT(stats.acceptedSplits == 0);

  config.fastMinCandidateFractionPerMother = Precision(0.2);
  BVHManager::SetAABBSubdivisionConfig(config);
  BVHManager::Init();
  stats = BVHManager::GetBuildStatistics();
  VECGEOM_ASSERT(stats.fastMotherSkippedDaughters == 0);
  VECGEOM_ASSERT(stats.acceptedSplits == 1);
  VECGEOM_ASSERT(BVHManager::GetBVH(world.id())->GetRootNChild() > static_cast<int>(world.GetDaughters().size()));

  BVHManager::SetAABBSubdivisionConfig(AABBSubdividerConfig{});
  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  GeoManager::Instance().Clear();
}

} // namespace

int main()
{
  TestSubdivisionMLimit();
  TestExecutorScheduling();
  TestParallelBVHConstruction();
  TestConstructionFailurePreservesPublishedBVH();
  TestSplitBuildDeterminism();
  TestPostBuildCostGate();
  TestFastMotherPolicy();

  return EXIT_SUCCESS;
}
