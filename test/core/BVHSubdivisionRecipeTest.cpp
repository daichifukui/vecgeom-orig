#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/Environment.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "source/BVHSubdivisionRecipe.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

using namespace vecgeom;

namespace {

constexpr char const *kRecipeEnvironment = "VECGEOM_BVH_AABB_SUBDIVISION_RECIPE";

void SetRecipeEnvironment(char const *value)
{
#ifdef _WIN32
  _putenv_s(kRecipeEnvironment, value ? value : "");
#else
  if (value)
    setenv(kRecipeEnvironment, value, 1);
  else
    unsetenv(kRecipeEnvironment);
#endif
  // VecGeom snapshots process variables on first access. Refresh that setup
  // cache so this test can exercise both environment states in one process.
  vecgeom::environment().clear();
}

struct TestGeometry {
  UnplacedBox worldBox{500., 500., 50.};
  UnplacedBox skinnyBox{120., 0.25, 0.25};
  LogicalVolume world{"recipe_world", &worldBox};
  LogicalVolume skinny{"recipe_skinny", &skinnyBox};
  Transformation3D left;
  Transformation3D center;
  Transformation3D right;

  explicit TestGeometry(Precision angle)
      : left(-180., 0., 0., 0., 0., angle), center(0., 0., 0., 0., 0., angle), right(180., 0., 0., 0., 0., angle)
  {
    world.PlaceDaughter("left_skinny", &skinny, &left);
    world.PlaceDaughter("center_skinny", &skinny, &center);
    world.PlaceDaughter("right_skinny", &skinny, &right);
    GeoManager::Instance().SetWorld(world.Place());
    GeoManager::Instance().CloseGeometry();
  }
};

struct BVHSnapshot {
  int depth{0};
  int primitiveCount{0};
  int daughterCount{0};
  std::vector<int> primitiveIds;
  std::vector<int> boxToDaughter;
  std::vector<int> offsets;
  std::vector<int> childCounts;
  std::vector<Vector3D<Precision>> boxMin;
  std::vector<Vector3D<Precision>> boxMax;
  std::vector<Vector3D<Precision>> nodeMin;
  std::vector<Vector3D<Precision>> nodeMax;
};

int NodeCount(int depth) { return (2 << depth) - 1; }

template <typename Real_t>
BVHSnapshot Snapshot(BVH<Real_t> const &bvh)
{
  BVHSnapshot snapshot;
  snapshot.depth          = bvh.GetDepth();
  snapshot.primitiveCount = bvh.GetRootNChild();
  snapshot.daughterCount  = bvh.GetRootNDaughter();
  int const nodeCount     = NodeCount(snapshot.depth);

  snapshot.primitiveIds.assign(bvh.GetPrimId(), bvh.GetPrimId() + snapshot.primitiveCount);
  snapshot.offsets.assign(bvh.GetOffset(), bvh.GetOffset() + nodeCount);
  snapshot.childCounts.assign(bvh.GetNChild(), bvh.GetNChild() + nodeCount);
  if (bvh.GetBoxToDaughter())
    snapshot.boxToDaughter.assign(bvh.GetBoxToDaughter(), bvh.GetBoxToDaughter() + snapshot.primitiveCount);

  for (int boxId = 0; boxId < snapshot.primitiveCount; ++boxId) {
    snapshot.boxMin.emplace_back(bvh.GetAABBs()[boxId].Min());
    snapshot.boxMax.emplace_back(bvh.GetAABBs()[boxId].Max());
  }
  for (int nodeId = 0; nodeId < nodeCount; ++nodeId) {
    snapshot.nodeMin.emplace_back(bvh.GetNodes()[nodeId].Min());
    snapshot.nodeMax.emplace_back(bvh.GetNodes()[nodeId].Max());
  }
  return snapshot;
}

template <typename Real_t>
BVHSnapshot Snapshot(IndexedBVH<Real_t> const &bvh)
{
  BVHSnapshot snapshot;
  snapshot.primitiveCount = bvh.GetRootNChild();
  snapshot.daughterCount  = bvh.GetRootNDaughter();
  snapshot.primitiveIds.assign(bvh.GetPrimId(), bvh.GetPrimId() + snapshot.primitiveCount);
  if (bvh.GetBoxToDaughter())
    snapshot.boxToDaughter.assign(bvh.GetBoxToDaughter(), bvh.GetBoxToDaughter() + snapshot.primitiveCount);

  std::vector<std::pair<int, int>> pending{{0, 0}};
  while (!pending.empty()) {
    auto const [nodeId, depth] = pending.back();
    pending.pop_back();
    snapshot.depth   = std::max(snapshot.depth, depth);
    auto const &node = bvh.GetNodes()[nodeId];
    snapshot.offsets.push_back(node.first);
    snapshot.childCounts.push_back(node.count);
    auto const bounds = node.Bounds();
    snapshot.nodeMin.emplace_back(bounds.Min());
    snapshot.nodeMax.emplace_back(bounds.Max());
    if (!node.IsLeaf()) {
      pending.emplace_back(node.first + 1, depth + 1);
      pending.emplace_back(node.first, depth + 1);
    }
  }

  for (int boxId = 0; boxId < snapshot.primitiveCount; ++boxId) {
    snapshot.boxMin.emplace_back(bvh.GetAABBs()[boxId].Min());
    snapshot.boxMax.emplace_back(bvh.GetAABBs()[boxId].Max());
  }
  return snapshot;
}

void AssertEqual(BVHSnapshot const &lhs, BVHSnapshot const &rhs)
{
  VECGEOM_ASSERT(lhs.depth == rhs.depth);
  VECGEOM_ASSERT(lhs.primitiveCount == rhs.primitiveCount);
  VECGEOM_ASSERT(lhs.daughterCount == rhs.daughterCount);
  VECGEOM_ASSERT(lhs.primitiveIds == rhs.primitiveIds);
  VECGEOM_ASSERT(lhs.boxToDaughter == rhs.boxToDaughter);
  VECGEOM_ASSERT(lhs.offsets == rhs.offsets);
  VECGEOM_ASSERT(lhs.childCounts == rhs.childCounts);
  VECGEOM_ASSERT(lhs.boxMin == rhs.boxMin);
  VECGEOM_ASSERT(lhs.boxMax == rhs.boxMax);
  VECGEOM_ASSERT(lhs.nodeMin == rhs.nodeMin);
  VECGEOM_ASSERT(lhs.nodeMax == rhs.nodeMax);
}

AABBSubdividerConfig BalancedConfig()
{
  AABBSubdividerConfig config;
  config.mode                       = AABBSubdivisionMode::kBalanced;
  config.balancedMaxM               = 4;
  config.balancedMinCostReduction   = -1.;
  config.navigationMinCostReduction = -1.;
  config.minSafetyCostReduction     = -1.;
  return config;
}

std::filesystem::path TemporaryPath(char const *suffix)
{
  auto const unique = std::chrono::high_resolution_clock::now().time_since_epoch().count();
  return std::filesystem::temp_directory_path() /
         (std::string("vecgeom-bvh-recipe-") + std::to_string(unique) + suffix);
}

void ReplaceLastDecisionM(std::filesystem::path const &path, std::uint32_t M)
{
  std::ifstream input(path, std::ios::binary | std::ios::ate);
  VECGEOM_ASSERT(input);
  auto const end = input.tellg();
  VECGEOM_ASSERT(end >= 12);
  std::vector<unsigned char> bytes(static_cast<std::size_t>(end));
  input.seekg(0);
  input.read(reinterpret_cast<char *>(bytes.data()), bytes.size());
  VECGEOM_ASSERT(input);

  // The test recipe has one split decision, so its M is the final U32 before
  // the trailing checksum. Recompute the checksum to exercise structural M
  // validation rather than the corruption check.
  auto const mOffset = bytes.size() - sizeof(std::uint64_t) - sizeof(std::uint32_t);
  for (int byte = 0; byte < 4; ++byte) {
    bytes[mOffset + byte] = static_cast<unsigned char>(M & UINT32_C(0xff));
    M >>= 8;
  }

  std::uint64_t checksum = UINT64_C(14695981039346656037);
  for (std::size_t index = 0; index < bytes.size() - sizeof(checksum); ++index) {
    checksum ^= bytes[index];
    checksum *= UINT64_C(1099511628211);
  }
  for (int byte = 0; byte < 8; ++byte) {
    bytes[bytes.size() - sizeof(checksum) + byte] = static_cast<unsigned char>(checksum & UINT64_C(0xff));
    checksum >>= 8;
  }

  std::ofstream output(path, std::ios::binary | std::ios::trunc);
  output.write(reinterpret_cast<char const *>(bytes.data()), bytes.size());
  output.close();
  VECGEOM_ASSERT(output);
}

} // namespace

int main()
{
  auto const recipePath        = TemporaryPath(".vgbvh");
  auto const autoPath          = TemporaryPath("-auto.vgbvh");
  auto const concurrentPath    = TemporaryPath("-concurrent.vgbvh");
  auto const otherVersionPath  = TemporaryPath("-other-version.vgbvh");
  auto const missingParentPath = TemporaryPath("-missing-parent") / "recipe.vgbvh";
  auto const malformedPath     = TemporaryPath("-malformed.vgbvh");
  auto const corruptPath       = TemporaryPath("-corrupt.vgbvh");
  auto const limitPath         = TemporaryPath("-limit.vgbvh");
  auto const rejectedPath      = TemporaryPath("-rejected.vgbvh");
  SetRecipeEnvironment(nullptr);
  BVHManager::SetBuildThreadCount(1);

  {
    GeoManager::Instance().Clear();
    TestGeometry geometry(45.);
    auto const config = BalancedConfig();
    BVHManager::SetAABBSubdivisionConfig(config);
    BVHManager::Init();

    auto const liveStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(liveStats.acceptedSplits == geometry.world.GetDaughters().size());
    VECGEOM_ASSERT(liveStats.recipeEntriesLoaded == 0);
    VECGEOM_ASSERT(liveStats.recipeDecisionBytesRetained > 0);
    auto const liveSnapshot = Snapshot(*BVHManager::GetBVH(geometry.world.id()));

    std::string error;
    VECGEOM_ASSERT(BVHManager::WriteAABBSubdivisionRecipe(recipePath.string(), &error));
    VECGEOM_ASSERT(error.empty());
    VECGEOM_ASSERT(std::filesystem::file_size(recipePath) < 1024);

    // Non-overwriting publication allows concurrent initializers to race
    // safely: one complete recipe file wins and every other publisher observes it.
    bvhrecipe::Recipe parsedRecipe;
    VECGEOM_ASSERT(bvhrecipe::Read(recipePath.string(), parsedRecipe, error));

    // Both writer and reader enforce the same practical per-daughter slab
    // bound. The second read has a valid checksum, so rejection is specifically
    // due to the oversized M rather than generic file corruption.
    bvhrecipe::Recipe limitRecipe;
    limitRecipe.vecgeomVersion      = "test";
    limitRecipe.precisionBytes      = sizeof(Precision);
    limitRecipe.bvhRealBytes        = sizeof(Precision);
    limitRecipe.worldLabel          = "limit_world";
    limitRecipe.geometryFingerprint = 1;
    bvhrecipe::Volume limitVolume;
    limitVolume.logicalId     = 0;
    limitVolume.label         = "limit_volume";
    limitVolume.fingerprint   = 2;
    limitVolume.daughterCount = 1;
    limitVolume.splitDaughters.push_back({0, 0, kMaximumAABBSubdivisionM});
    limitRecipe.volumes.push_back(std::move(limitVolume));
    VECGEOM_ASSERT(bvhrecipe::Write(limitPath.string(), limitRecipe, error));
    bvhrecipe::Recipe checkedLimitRecipe;
    VECGEOM_ASSERT(bvhrecipe::Read(limitPath.string(), checkedLimitRecipe, error));
    limitRecipe.volumes[0].splitDaughters[0].M = kMaximumAABBSubdivisionM + 1;
    VECGEOM_ASSERT(!bvhrecipe::Write(rejectedPath.string(), limitRecipe, error));
    ReplaceLastDecisionM(limitPath, kMaximumAABBSubdivisionM + 1);
    VECGEOM_ASSERT(!bvhrecipe::Read(limitPath.string(), checkedLimitRecipe, error));
    VECGEOM_ASSERT(error.find("split decision") != std::string::npos);

    auto otherVersionRecipe           = parsedRecipe;
    otherVersionRecipe.vecgeomVersion = "different-producer-version";
    VECGEOM_ASSERT(bvhrecipe::Write(otherVersionPath.string(), otherVersionRecipe, error));
    std::array<bvhrecipe::PublishResult, 2> publishResults;
    std::array<std::string, 2> publishErrors;
    std::array<std::thread, 2> publishers;
    for (std::size_t index = 0; index < publishers.size(); ++index) {
      publishers[index] = std::thread([&, index]() {
        publishResults[index] = bvhrecipe::WriteIfAbsent(concurrentPath.string(), parsedRecipe, publishErrors[index]);
      });
    }
    for (auto &publisher : publishers)
      publisher.join();
    auto const created = std::count(publishResults.begin(), publishResults.end(), bvhrecipe::PublishResult::kCreated);
    auto const exists  = std::count(publishResults.begin(), publishResults.end(), bvhrecipe::PublishResult::kExists);
    VECGEOM_ASSERT(created == 1);
    VECGEOM_ASSERT(exists == 1);
    VECGEOM_ASSERT(publishErrors[0].empty());
    VECGEOM_ASSERT(publishErrors[1].empty());
    bvhrecipe::Recipe concurrentRecipe;
    VECGEOM_ASSERT(bvhrecipe::Read(concurrentPath.string(), concurrentRecipe, error));
    VECGEOM_ASSERT(concurrentRecipe.geometryFingerprint == parsedRecipe.geometryFingerprint);
    VECGEOM_ASSERT(concurrentRecipe.volumes.size() == parsedRecipe.volumes.size());

    // Cache publication is optional to navigation. An unwritable destination
    // is diagnosed without invalidating the already constructed host BVHs.
    SetRecipeEnvironment(missingParentPath.string().c_str());
    BVHManager::Init();
    auto const failedWriteStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(failedWriteStats.recipeAutoWriteCreated == 0);
    VECGEOM_ASSERT(failedWriteStats.recipeAutoWriteFailed == 1);
    VECGEOM_ASSERT(!std::filesystem::exists(missingParentPath));
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // A missing environment-selected recipe file is a cache miss: build with the
    // live mode, then publish the complete recipe only after Init() succeeds.
    SetRecipeEnvironment(autoPath.string().c_str());
    BVHManager::Init();
    auto autoWriteStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(autoWriteStats.splitCandidates > 0);
    VECGEOM_ASSERT(autoWriteStats.recipeAutoWriteCreated == 1);
    VECGEOM_ASSERT(autoWriteStats.recipeAutoWriteSkipped == 0);
    VECGEOM_ASSERT(autoWriteStats.recipeAutoWriteFailed == 0);
    VECGEOM_ASSERT(std::filesystem::exists(autoPath));
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // The next build observes the newly published cache and bypasses live
    // heuristic evaluation instead of rewriting the recipe file.
    BVHManager::Init();
    auto const autoReadStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(autoReadStats.recipeEntriesUsed == 1);
    VECGEOM_ASSERT(autoReadStats.recipeAutoWriteCreated == 0);
    VECGEOM_ASSERT(autoReadStats.splitCandidates == 0);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // An existing invalid file is diagnosed and never treated as a cache miss
    // or overwritten by automatic publication.
    std::ofstream malformed(malformedPath);
    malformed << "not a VecGeom recipe\n";
    malformed.close();
    auto const malformedSize = std::filesystem::file_size(malformedPath);
    SetRecipeEnvironment(malformedPath.string().c_str());
    BVHManager::Init();
    auto const invalidEnvironmentStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(invalidEnvironmentStats.recipeAutoWriteCreated == 0);
    VECGEOM_ASSERT(invalidEnvironmentStats.recipeAutoWriteFailed == 0);
    VECGEOM_ASSERT(std::filesystem::file_size(malformedPath) == malformedSize);

    // A failed environment load is not cached by pathname. Repairing the file
    // in place must make the next Init() consume it without changing the
    // environment variable.
    VECGEOM_ASSERT(bvhrecipe::Write(malformedPath.string(), parsedRecipe, error));
    BVHManager::Init();
    auto const repairedEnvironmentStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(repairedEnvironmentStats.recipeEntriesUsed == 1);
    VECGEOM_ASSERT(repairedEnvironmentStats.splitCandidates == 0);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // Producer version is diagnostic metadata for an axis/M decision recipe.
    // Current clipped extents rebuild the boxes, while format, precision, and
    // geometry fingerprints remain the compatibility gates.
    SetRecipeEnvironment(otherVersionPath.string().c_str());
    BVHManager::Init();
    auto const otherVersionStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(otherVersionStats.recipeEntriesUsed == 1);
    VECGEOM_ASSERT(otherVersionStats.recipeEntriesRejected == 0);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // The recipe fixes only the accepted axis and M. It therefore restores the
    // same boxes with live subdivision off by rebuilding each selected slab
    // once, without evaluating candidates or alternative split scenarios.
    AABBSubdividerConfig offConfig;
    offConfig.fastMinCostReduction   = 1.;
    offConfig.minSafetyCostReduction = -1.;
    BVHManager::SetAABBSubdivisionConfig(offConfig);
    SetRecipeEnvironment(recipePath.string().c_str());
    BVHManager::Init();
    auto persistedStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(persistedStats.recipeEntriesLoaded == 1);
    VECGEOM_ASSERT(persistedStats.recipeEntriesUsed == 1);
    VECGEOM_ASSERT(persistedStats.recipeEntriesRejected == 0);
    VECGEOM_ASSERT(persistedStats.recipeEntriesMissing == 0);
    VECGEOM_ASSERT(persistedStats.recipeEntriesLiveBuilt == 0);
    VECGEOM_ASSERT(persistedStats.recipeSplitDecisionsUsed == geometry.world.GetDaughters().size());
    VECGEOM_ASSERT(persistedStats.recipeSplitBoxesBuilt == liveStats.splitBoxes);
    VECGEOM_ASSERT(persistedStats.acceptedSplits == liveStats.acceptedSplits);
    VECGEOM_ASSERT(persistedStats.finalBoxes == liveStats.finalBoxes);
    VECGEOM_ASSERT(persistedStats.splitCandidates == 0);
    VECGEOM_ASSERT(persistedStats.subdivisionElapsed == 0.);
    VECGEOM_ASSERT(persistedStats.costEvaluatedLogicalVolumes == 0);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // Environment selection reloads the one-shot recipe for an explicit later
    // rebuild instead of retaining the parsed decision payload in host memory.
    BVHManager::Init();
    VECGEOM_ASSERT(BVHManager::GetBuildStatistics().recipeEntriesUsed == 1);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // Removing the environment default restores the configured unsplit build.
    SetRecipeEnvironment(nullptr);
    BVHManager::Init();
    VECGEOM_ASSERT(BVHManager::GetBuildStatistics().recipeEntriesLoaded == 0);
    VECGEOM_ASSERT(BVHManager::GetBuildStatistics().acceptedSplits == 0);

    // The explicit API takes precedence over the environment and reuses the
    // same fixed split decisions.
    VECGEOM_ASSERT(BVHManager::ReadAABBSubdivisionRecipe(recipePath.string(), &error));
    VECGEOM_ASSERT(error.empty());
    BVHManager::Init();
    persistedStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(persistedStats.recipeEntriesUsed == 1);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));

    // A recipe persists the expensive split selection, not the Safety
    // hierarchy policy. Re-evaluate that cheap post-build gate and retain the
    // split boxes for Distance while selecting original AABBs for Safety.
    auto safetyFallbackConfig                   = config;
    safetyFallbackConfig.minSafetyCostReduction = 1.;
    BVHManager::SetAABBSubdivisionConfig(safetyFallbackConfig);
    VECGEOM_ASSERT(BVHManager::ReadAABBSubdivisionRecipe(recipePath.string(), &error));
    BVHManager::Init();
    auto const safetyFallbackStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(safetyFallbackStats.recipeEntriesUsed == 1);
    VECGEOM_ASSERT(safetyFallbackStats.costEvaluatedLogicalVolumes == 1);
    VECGEOM_ASSERT(safetyFallbackStats.distanceCostRejectedLogicalVolumes == 0);
    VECGEOM_ASSERT(safetyFallbackStats.originalSafetyBVHLogicalVolumes == 1);
    VECGEOM_ASSERT(safetyFallbackStats.acceptedSplits == liveStats.acceptedSplits);
    VECGEOM_ASSERT(safetyFallbackStats.finalBoxes == liveStats.finalBoxes);
    VECGEOM_ASSERT(BVHManager::GetBVH(geometry.world.id())->UsesOriginalSafetyHierarchy());
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));
    BVHManager::SetAABBSubdivisionConfig(config);

    // Changing the live heuristic does not invalidate fixed decisions. It only
    // controls fallback for missing or stale mother entries.
    auto alternateConfig                       = config;
    alternateConfig.mode                       = AABBSubdivisionMode::kNavigation;
    alternateConfig.navigationMinCostReduction = 1.;
    BVHManager::SetAABBSubdivisionConfig(alternateConfig);
    VECGEOM_ASSERT(BVHManager::ReadAABBSubdivisionRecipe(recipePath.string(), &error));
    BVHManager::Init();
    auto const alternateStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(alternateStats.costEvaluatedLogicalVolumes == 0);
    VECGEOM_ASSERT(alternateStats.recipeEntriesUsed == 1);
    VECGEOM_ASSERT(alternateStats.recipeEntriesRejected == 0);
    VECGEOM_ASSERT(alternateStats.recipeEntriesLiveBuilt == 0);
    VECGEOM_ASSERT(alternateStats.splitCandidates == 0);
    AssertEqual(liveSnapshot, Snapshot(*BVHManager::GetBVH(geometry.world.id())));
    BVHManager::SetAABBSubdivisionConfig(config);

    // Keep one explicit one-shot input for the changed-geometry validation.
    VECGEOM_ASSERT(BVHManager::ReadAABBSubdivisionRecipe(recipePath.string(), &error));
    GeoManager::Instance().Clear();
  }

  {
    // Changing a placement changes both its transform and baseline AABB
    // fingerprints. The stale mother is rejected while live construction
    // remains available for the current geometry.
    GeoManager::Instance().Clear();
    TestGeometry changedGeometry(30.);
    BVHManager::Init();
    auto const staleStats = BVHManager::GetBuildStatistics();
    VECGEOM_ASSERT(staleStats.recipeEntriesLoaded == 1);
    VECGEOM_ASSERT(staleStats.recipeEntriesUsed == 0);
    VECGEOM_ASSERT(staleStats.recipeEntriesRejected == 1);
    VECGEOM_ASSERT(staleStats.recipeEntriesMissing == 1);
    VECGEOM_ASSERT(staleStats.recipeEntriesLiveBuilt == 1);
    VECGEOM_ASSERT(staleStats.splitCandidates > 0);
    GeoManager::Instance().Clear();
  }

  {
    std::filesystem::copy_file(recipePath, corruptPath, std::filesystem::copy_options::overwrite_existing);
    std::fstream corrupt(corruptPath, std::ios::in | std::ios::out | std::ios::binary);
    corrupt.seekg(-1, std::ios::end);
    char lastByte = 0;
    corrupt.read(&lastByte, 1);
    lastByte ^= 1;
    corrupt.seekp(-1, std::ios::end);
    corrupt.write(&lastByte, 1);
    corrupt.close();

    std::string error;
    VECGEOM_ASSERT(!BVHManager::ReadAABBSubdivisionRecipe(corruptPath.string(), &error));
    VECGEOM_ASSERT(error.find("checksum") != std::string::npos);

    std::ofstream malformed(malformedPath, std::ios::trunc);
    malformed << "not a VecGeom recipe\n";
    malformed.close();
    VECGEOM_ASSERT(BVHManager::ReadAABBSubdivisionRecipe(recipePath.string(), &error));
    VECGEOM_ASSERT(!BVHManager::ReadAABBSubdivisionRecipe(malformedPath.string(), &error));
    VECGEOM_ASSERT(!error.empty());

    // Failed explicit loads clear the previous recipe instead of silently
    // retaining stale process-global state.
    TestGeometry geometry(45.);
    BVHManager::Init();
    VECGEOM_ASSERT(BVHManager::GetBuildStatistics().recipeEntriesLoaded == 0);
    GeoManager::Instance().Clear();
  }

  BVHManager::ClearAABBSubdivisionRecipe();
  BVHManager::SetAABBSubdivisionConfig(AABBSubdividerConfig{});
  BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);
  SetRecipeEnvironment(nullptr);
  std::remove(recipePath.string().c_str());
  std::remove(autoPath.string().c_str());
  std::remove(concurrentPath.string().c_str());
  std::remove(otherVersionPath.string().c_str());
  std::remove(malformedPath.string().c_str());
  std::remove(corruptPath.string().c_str());
  std::remove(limitPath.string().c_str());
  std::remove(rejectedPath.string().c_str());
  return EXIT_SUCCESS;
}
