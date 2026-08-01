//===-- source/BVHManagerBuild.cpp -------------------------------*- C++ -*-===//
//
/// @file BVHManagerBuild.cpp
/// @brief Host transaction that prepares and constructs logical-volume BVHs.
//
//===----------------------------------------------------------------------===//

#include "BVHManagerBuild.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/Logger.h"
#include "VecGeom/base/Version.h"
#include "VecGeom/volumes/utilities/AABBSubdivider.h"

#include <algorithm>
#include <cassert>
#include <atomic>
#include <chrono>
#include <cstring>
#include <cstddef>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {
namespace bvhbuild {
namespace {

using BVHBuildReal_t = Real_t;
using BVHOwnerTable  = OwnerTable;

using Clock = std::chrono::steady_clock;

double ElapsedSeconds(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

//===----------------------------------------------------------------------===//
// Build products and executor callback state
//===----------------------------------------------------------------------===//

/// Immutable baseline daughter boxes for one logical volume.
struct BVHBuildInput {
  LogicalVolume const *logicalVolume{nullptr};
  Vector3D<Precision> *aabbs{nullptr};
  int nDaughters{0};
};

/// Complete primitive-box product for one mother before BVH construction.
///
/// Unsplit products borrow @p originalAABBs and leave the mapped arrays empty.
/// Split products own a stable daughter-ordered box array and the corresponding
/// primitive-to-daughter mapping consumed by the mapped BVH constructor.
struct BVHBoxProduct {
  LogicalVolume const *logicalVolume{nullptr};
  Vector3D<Precision> *originalAABBs{nullptr};
  int nDaughters{0};
  std::vector<Vector3D<Precision>> boxes;
  std::vector<int> boxToDaughter;
  std::vector<bvhrecipe::Daughter> splitDecisions;
  bool hasSubdivision{false};
  bool fromRecipe{false};
  // Product-local counters are merged after all compute tasks finish. This
  // keeps the split-build phase free of writes to global diagnostics.
  BVHBuildStatistics stats;
};

/// Independent live or persisted subdivision result for one daughter.
///
/// Workers write one product each; mother assembly consumes these products in
/// daughter order after the executor has completed.
struct BVHDaughterProduct {
  std::vector<Vector3D<Precision>> boxes;
  int splitAxis{-1};
  int splitM{1};
  bool hasSubdivision{false};
  BVHBuildStatistics stats;
};

struct SubdivisionPrefilterDecision {
  bool trySubdivision{false};
  bool hasFastInflation{false};
  Precision fastInflation{0.};
};

struct BVHDaughterPrefilterProduct {
  SubdivisionPrefilterDecision decision;
  double elapsed{0.};
};

struct RecipeIdentity {
  std::uint64_t fingerprint{0};
};

struct RecipeIdentitySet {
  std::vector<RecipeIdentity> volumes;
  std::uint64_t geometryFingerprint{0};
};

// One independently owned BVH result per logical volume. Workers only write
// their assigned slot; ownership moves into the transaction result afterward.
struct BVHConstructionProduct {
  std::unique_ptr<BVH<BVHBuildReal_t>> bvh;
  double elapsed{0.};
  std::size_t allocatedBytes{0};
};

// One executor job for split-capable modes. The index represents a daughter in
// a mother volume, not the full mother product.
struct BVHDaughterBuildJob {
  std::size_t inputIndex{0};
  int daughterId{0};
};

// One persisted fixed split. Unlike a live daughter job, this carries the
// already selected axis and M and performs no heuristic search.
struct BVHRecipeBuildJob {
  std::size_t inputIndex{0};
  int daughterId{0};
  int axis{0};
  int M{1};
};

// Serial implementation of the same executor contract used by framework and
// std::thread scheduling paths. It keeps the default path behaviorally simple
// and gives Init() one build orchestration flow.
class SerialBVHBuildExecutor final : public BVHBuildExecutor {
public:
  void ParallelFor(std::size_t begin, std::size_t end, std::size_t minGrainSize, BVHBuildRangeTask task,
                   void *context) override
  {
    (void)minGrainSize;
    task(begin, end, context);
  }
};

// Minimal VecGeom-owned scheduler used when no external framework executor is
// installed. It owns worker threads only for the duration of ParallelFor().
class StdThreadBVHBuildExecutor final : public BVHBuildExecutor {
private:
  unsigned fThreadCount;

public:
  explicit StdThreadBVHBuildExecutor(unsigned threadCount) : fThreadCount(threadCount) {}

  void ParallelFor(std::size_t begin, std::size_t end, std::size_t minGrainSize, BVHBuildRangeTask task,
                   void *context) override;
};

struct BVHDaughterBuildContext {
  std::vector<BVHBuildInput> const *inputs{nullptr};
  std::vector<BVHDaughterBuildJob> const *jobs{nullptr};
  AABBSubdividerConfig subdivisionConfig;
  // One result slot per job. Workers never append to a shared mother product.
  std::vector<BVHDaughterProduct> *daughterProducts{nullptr};
};

struct BVHDaughterPrefilterContext {
  std::vector<BVHBuildInput> const *inputs{nullptr};
  std::vector<BVHDaughterBuildJob> const *jobs{nullptr};
  AABBSubdividerConfig subdivisionConfig;
  std::vector<std::vector<BVHDaughterPrefilterProduct>> *prefilterProducts{nullptr};
};

struct BVHRecipeBuildContext {
  std::vector<BVHBuildInput> const *inputs{nullptr};
  std::vector<BVHRecipeBuildJob> const *jobs{nullptr};
  std::vector<BVHDaughterProduct> *daughterProducts{nullptr};
};

struct BVHConstructionContext {
  std::vector<BVHBoxProduct> *boxProducts{nullptr};
  std::vector<std::size_t> const *jobs{nullptr};
  std::vector<BVHConstructionProduct> *constructionProducts{nullptr};
  AABBSubdividerConfig subdivisionConfig;
};

//===----------------------------------------------------------------------===//
// Persisted-recipe geometry identity
//===----------------------------------------------------------------------===//

// Stable FNV-1a hashing with explicit byte order. Persisted identities must not
// depend on host endianness or pointer values.
class RecipeHash {
private:
  std::uint64_t fValue = UINT64_C(14695981039346656037);

  void AddByte(unsigned char value)
  {
    fValue ^= value;
    fValue *= UINT64_C(1099511628211);
  }

public:
  void AddUnsigned(std::uint64_t value, std::size_t bytes = sizeof(value))
  {
    for (std::size_t i = 0; i < bytes; ++i) {
      AddByte(static_cast<unsigned char>(value & UINT64_C(0xff)));
      value >>= 8;
    }
  }

  void AddString(std::string const &value)
  {
    AddUnsigned(value.size());
    for (unsigned char c : value)
      AddByte(c);
  }

  void AddPrecision(Precision value)
  {
    static_assert(sizeof(Precision) <= sizeof(std::uint64_t), "unsupported Precision size");
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof(value));
    AddUnsigned(bits, sizeof(value));
  }

  std::uint64_t Value() const { return fValue; }
};

std::uint64_t ShapeFingerprint(VUnplacedVolume const *unplaced)
{
  // The file stores axis/M, not box coordinates. All slice boxes are calculated
  // again from the current solid, even when a saved split choice is reused.
  RecipeHash hash;
  hash.AddUnsigned(static_cast<unsigned char>(unplaced->GetType()), sizeof(unsigned char));
  hash.AddUnsigned(static_cast<unsigned>(unplaced->MemorySize()), sizeof(unsigned));
  return hash.Value();
}

std::uint64_t DaughterFingerprint(VPlacedVolume const *daughter, Vector3D<Precision> const &aabbLower,
                                  Vector3D<Precision> const &aabbUpper, std::uint64_t shapeFingerprint)
{
  RecipeHash hash;
  hash.AddString(daughter->GetLabel());
  hash.AddString(daughter->GetLogicalVolume()->GetLabel());
  hash.AddUnsigned(shapeFingerprint);

  auto const *transform = daughter->GetTransformation();
  for (int axis = 0; axis < 3; ++axis)
    hash.AddPrecision(transform->Translation(axis));
  for (int element = 0; element < 9; ++element)
    hash.AddPrecision(transform->Rotation(element));
  for (int axis = 0; axis < 3; ++axis) {
    hash.AddPrecision(aabbLower[axis]);
    hash.AddPrecision(aabbUpper[axis]);
  }
  return hash.Value();
}

/// Compute per-mother and whole-geometry identities from stable geometry data.
RecipeIdentitySet ComputeRecipeIdentities(std::vector<BVHBuildInput> const &inputs)
{
  RecipeIdentitySet identities;
  identities.volumes.resize(inputs.size());
  std::unordered_map<VUnplacedVolume const *, std::uint64_t> shapeFingerprints;
  std::vector<std::pair<std::string, std::uint64_t>> geometryEntries;

  auto getShapeFingerprint = [&shapeFingerprints](VUnplacedVolume const *unplaced) {
    auto inserted = shapeFingerprints.emplace(unplaced, 0);
    if (inserted.second) inserted.first->second = ShapeFingerprint(unplaced);
    return inserted.first->second;
  };

  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    auto const &input = inputs[inputIndex];
    auto &identity    = identities.volumes[inputIndex];
    RecipeHash volumeHash;
    volumeHash.AddString(input.logicalVolume->GetLabel());
    volumeHash.AddUnsigned(getShapeFingerprint(input.logicalVolume->GetUnplacedVolume()));
    volumeHash.AddUnsigned(static_cast<unsigned>(input.nDaughters), sizeof(unsigned));
    for (int daughterId = 0; daughterId < input.nDaughters; ++daughterId) {
      auto const *daughter = input.logicalVolume->GetDaughters()[daughterId];
      auto const fingerprint =
          DaughterFingerprint(daughter, input.aabbs[2 * daughterId], input.aabbs[2 * daughterId + 1],
                              getShapeFingerprint(daughter->GetUnplacedVolume()));
      volumeHash.AddUnsigned(fingerprint);
    }
    identity.fingerprint = volumeHash.Value();
    if (input.nDaughters > 0) geometryEntries.emplace_back(input.logicalVolume->GetLabel(), identity.fingerprint);
  }

  std::sort(geometryEntries.begin(), geometryEntries.end());
  RecipeHash geometryHash;
  for (auto const &entry : geometryEntries) {
    geometryHash.AddString(entry.first);
    geometryHash.AddUnsigned(entry.second);
  }
  identities.geometryFingerprint = geometryHash.Value();
  return identities;
}

//===----------------------------------------------------------------------===//
// Candidate policy and build scheduling
//===----------------------------------------------------------------------===//

Precision SurfaceArea(Vector3D<Precision> const &lower, Vector3D<Precision> const &upper)
{
  auto extent = upper - lower;
  if (extent[0] <= 0 || extent[1] <= 0 || extent[2] <= 0) return 0;
  return 2 * (extent[0] * extent[1] + extent[1] * extent[2] + extent[2] * extent[0]);
}

/// Apply the cheap mode-specific gate before any clipped-extent calculation.
SubdivisionPrefilterDecision EvaluateSubdivisionPrefilter(VPlacedVolume const *daughter,
                                                          Vector3D<Precision> const &aabbLower,
                                                          Vector3D<Precision> const &aabbUpper,
                                                          AABBSubdividerConfig const &cfg)
{
  SubdivisionPrefilterDecision decision;
  if (cfg.mode == AABBSubdivisionMode::kOff) return decision;
  if (!daughter || daughter->IsAssembly()) return decision;
  const Precision globalAABBSA = SurfaceArea(aabbLower, aabbUpper);
  if (globalAABBSA <= 0.) return decision;

  if (cfg.mode == AABBSubdivisionMode::kNavigation) {
    decision.trySubdivision = true;
    return decision;
  }

  Vector3D<Precision> extentLower, extentUpper;
  daughter->GetUnplacedVolume()->Extent(extentLower, extentUpper);

  const Precision localExtentSA = SurfaceArea(extentLower, extentUpper);
  if (localExtentSA <= 0.) return decision;
  decision.hasFastInflation = true;
  decision.fastInflation    = globalAABBSA / localExtentSA;
  const Precision minInflation =
      cfg.mode == AABBSubdivisionMode::kBalanced ? cfg.balancedMinAABBInflation : cfg.fastMinAABBInflation;
  decision.trySubdivision = decision.fastInflation > minInflation;
  return decision;
}

bool AcceptSubdivision(AABBSubdivisionResult const &result)
{
  return result.chosenM > 1 && !result.slabs.empty() && result.globalSA > 0 && result.finalSA < result.globalSA;
}

/// Resolve the built-in worker count without creating more workers than chunks.
std::size_t ResolveBuildThreadCount(unsigned requested, std::size_t jobs, std::size_t minGrainSize)
{
  if (jobs == 0) return 1;

  if (requested == BVHManager::kCPUCount) {
    requested = std::thread::hardware_concurrency();
    if (requested == 0) requested = 1;
  }

  const std::size_t grain      = std::max<std::size_t>(1, minGrainSize);
  const std::size_t usefulJobs = (jobs + grain - 1) / grain;
  // Never spawn more workers than useful chunks. This keeps small geometries
  // and explicit large caps from paying avoidable thread overhead.
  return std::max<std::size_t>(1, std::min<std::size_t>(requested, usefulJobs));
}

void StdThreadBVHBuildExecutor::ParallelFor(std::size_t begin, std::size_t end, std::size_t minGrainSize,
                                            BVHBuildRangeTask task, void *context)
{
  if (begin >= end) return;

  const std::size_t threadCount = ResolveBuildThreadCount(fThreadCount, end - begin, minGrainSize);
  if (threadCount <= 1) {
    task(begin, end, context);
    return;
  }

  // Workers claim fixed-size ranges atomically. The VecGeom task owns the
  // meaning of range indices and writes to disjoint product slots.
  const std::size_t grain = std::max<std::size_t>(1, minGrainSize);
  std::atomic<std::size_t> next{begin};
  std::atomic<bool> failed{false};
  std::exception_ptr firstException;
  std::mutex exceptionMutex;

  auto worker = [&]() {
    while (!failed.load(std::memory_order_relaxed)) {
      const std::size_t rangeBegin = next.fetch_add(grain, std::memory_order_relaxed);
      if (rangeBegin >= end) break;
      const std::size_t rangeEnd = std::min(end, rangeBegin + grain);
      try {
        task(rangeBegin, rangeEnd, context);
      } catch (...) {
        if (!failed.exchange(true, std::memory_order_relaxed)) {
          std::lock_guard<std::mutex> lock(exceptionMutex);
          firstException = std::current_exception();
        }
        break;
      }
    }
  };

  std::vector<std::thread> threads;
  threads.reserve(threadCount);
  try {
    for (std::size_t i = 0; i < threadCount; ++i) {
      threads.emplace_back(worker);
    }
  } catch (...) {
    // Destroying a joinable std::thread terminates the process. Stop range
    // assignment and join workers that started before creation failed.
    failed.store(true, std::memory_order_relaxed);
    for (auto &thread : threads)
      thread.join();
    throw;
  }
  for (auto &thread : threads) {
    thread.join();
  }

  // Re-throw the first worker failure after all threads have joined so Init()
  // has the same synchronous failure semantics for every executor.
  if (firstException) std::rethrow_exception(firstException);
}

//===----------------------------------------------------------------------===//
// Product statistics and assembly policy
//===----------------------------------------------------------------------===//

void AccumulateProductStats(BVHBuildStatistics &stats, BVHBuildStatistics const &productStats)
{
  stats.candidateSelectionElapsed += productStats.candidateSelectionElapsed;
  stats.subdivisionElapsed += productStats.subdivisionElapsed;
  stats.splitCandidates += productStats.splitCandidates;
  stats.balancedSingleAxisCandidates += productStats.balancedSingleAxisCandidates;
  stats.balancedMultiAxisCandidates += productStats.balancedMultiAxisCandidates;
  stats.acceptedSplits += productStats.acceptedSplits;
  stats.splitBoxes += productStats.splitBoxes;
  stats.extraBoxes += productStats.extraBoxes;
  stats.costEvaluatedLogicalVolumes += productStats.costEvaluatedLogicalVolumes;
  stats.costRejectedLogicalVolumes += productStats.costRejectedLogicalVolumes;
  stats.distanceCostRejectedLogicalVolumes += productStats.distanceCostRejectedLogicalVolumes;
  stats.originalSafetyBVHLogicalVolumes += productStats.originalSafetyBVHLogicalVolumes;
  stats.costRejectedSplits += productStats.costRejectedSplits;
  stats.costRejectedExtraBoxes += productStats.costRejectedExtraBoxes;
  stats.fastMotherSkippedDaughters += productStats.fastMotherSkippedDaughters;
  stats.fastInflationSamples += productStats.fastInflationSamples;
  stats.fastInflationSum += productStats.fastInflationSum;
  stats.fastInflationMax = std::max(stats.fastInflationMax, productStats.fastInflationMax);
  stats.fastInflationAbove1p5 += productStats.fastInflationAbove1p5;
  stats.fastInflationAbove2 += productStats.fastInflationAbove2;
  stats.fastInflationAbove3 += productStats.fastInflationAbove3;
  stats.fastInflationAbove5 += productStats.fastInflationAbove5;
  stats.fastInflationAbove8 += productStats.fastInflationAbove8;
  stats.fastInflationAbove13 += productStats.fastInflationAbove13;
}

bool FastMotherWithinSizeLimit(BVHBuildInput const &input, AABBSubdividerConfig const &config)
{
  return config.mode != AABBSubdivisionMode::kFast || config.fastMaxDaughtersPerMother <= 0 ||
         input.nDaughters <= config.fastMaxDaughtersPerMother;
}

bool FastMotherHasEnoughCandidates(std::size_t candidates, int nDaughters, AABBSubdividerConfig const &config)
{
  return config.mode != AABBSubdivisionMode::kFast || config.fastMinCandidateFractionPerMother <= 0. ||
         Precision(candidates) >= config.fastMinCandidateFractionPerMother * Precision(nDaughters);
}

void RecordFastInflation(BVHBuildStatistics &stats, Precision ratio)
{
  ++stats.fastInflationSamples;
  stats.fastInflationSum += ratio;
  stats.fastInflationMax = std::max(stats.fastInflationMax, double(ratio));
  if (ratio > Precision(1.5)) ++stats.fastInflationAbove1p5;
  if (ratio > Precision(2.0)) ++stats.fastInflationAbove2;
  if (ratio > Precision(3.0)) ++stats.fastInflationAbove3;
  if (ratio > Precision(5.0)) ++stats.fastInflationAbove5;
  if (ratio > Precision(8.0)) ++stats.fastInflationAbove8;
  if (ratio > Precision(13.0)) ++stats.fastInflationAbove13;
}

void InitializeProduct(BVHBoxProduct &product, BVHBuildInput const &input)
{
  product.logicalVolume = input.logicalVolume;
  product.originalAABBs = input.aabbs;
  product.nDaughters    = input.nDaughters;
}

void AppendOriginalDaughterBox(BVHBoxProduct &product, int daughterId);
void AppendDaughterProduct(BVHBoxProduct &product, int daughterId, BVHDaughterProduct const &daughterProduct);

//===----------------------------------------------------------------------===//
// Persisted-recipe matching and slab reconstruction
//===----------------------------------------------------------------------===//

bool RecipeMetadataCompatible(bvhrecipe::Recipe const &recipe, std::string &reason)
{
  if (recipe.precisionBytes != static_cast<int>(sizeof(Precision))) {
    reason = "Precision size differs";
    return false;
  }
  if (recipe.bvhRealBytes != static_cast<int>(sizeof(BVHBuildReal_t))) {
    reason = "BVH real size differs";
    return false;
  }
  return true;
}

bool RecipeVolumeMatches(bvhrecipe::Volume const &recipeVolume, BVHBuildInput const &input,
                         RecipeIdentity const &identity)
{
  return recipeVolume.label == input.logicalVolume->GetLabel() && recipeVolume.fingerprint == identity.fingerprint &&
         recipeVolume.daughterCount == static_cast<std::size_t>(input.nDaughters);
}

BVHDaughterProduct ReconstructRecipeSubdivision(BVHBuildInput const &input, BVHRecipeBuildJob const &job)
{
  BVHDaughterProduct product;
  auto const *daughter = input.logicalVolume->GetDaughters()[job.daughterId];
  SlabBox baseline;
  baseline.min                     = input.aabbs[2 * job.daughterId];
  baseline.max                     = input.aabbs[2 * job.daughterId + 1];
  auto const start                 = Clock::now();
  auto slabs                       = AABBSubdivider::Instance().SubdivideAlongAxis(daughter, job.axis, job.M, baseline);
  product.stats.subdivisionElapsed = ElapsedSeconds(start);
  if (slabs.empty()) return product;

  product.boxes.reserve(2 * slabs.size());
  for (auto const &slab : slabs) {
    product.boxes.push_back(slab.min);
    product.boxes.push_back(slab.max);
  }
  product.splitAxis      = job.axis;
  product.splitM         = job.M;
  product.hasSubdivision = true;
  ++product.stats.acceptedSplits;
  product.stats.splitBoxes += slabs.size();
  product.stats.extraBoxes += slabs.size() - 1;
  return product;
}

void ReconstructRecipeSubdivisionRange(std::size_t begin, std::size_t end, void *context)
{
  auto &buildContext = *static_cast<BVHRecipeBuildContext *>(context);
  for (std::size_t index = begin; index < end; ++index) {
    auto const &job                         = (*buildContext.jobs)[index];
    (*buildContext.daughterProducts)[index] = ReconstructRecipeSubdivision((*buildContext.inputs)[job.inputIndex], job);
  }
}

/// Assemble one persisted mother, failing atomically if any selected split failed.
bool AssembleRecipeVolume(BVHBoxProduct &product, BVHBuildInput const &input,
                          std::vector<BVHRecipeBuildJob> const &jobs,
                          std::vector<BVHDaughterProduct> const &daughterProducts, std::size_t first, std::size_t last,
                          BVHBuildStatistics &buildStats)
{
  for (std::size_t jobIndex = first; jobIndex < last; ++jobIndex) {
    if (!daughterProducts[jobIndex].hasSubdivision) return false;
  }
  if (first == last) return true;

  std::size_t primitiveCount = input.nDaughters;
  for (std::size_t jobIndex = first; jobIndex < last; ++jobIndex)
    primitiveCount += daughterProducts[jobIndex].stats.extraBoxes;
  product.boxes.reserve(2 * primitiveCount);
  product.boxToDaughter.reserve(primitiveCount);
  product.splitDecisions.reserve(last - first);

  std::size_t jobIndex = first;
  for (int daughterId = 0; daughterId < input.nDaughters; ++daughterId) {
    if (jobIndex < last && jobs[jobIndex].daughterId == daughterId) {
      auto const boxCount = daughterProducts[jobIndex].boxes.size() / 2;
      ++buildStats.recipeSplitDecisionsUsed;
      buildStats.recipeSplitBoxesBuilt += boxCount;
      AppendDaughterProduct(product, daughterId, daughterProducts[jobIndex]);
      ++jobIndex;
    } else {
      AppendOriginalDaughterBox(product, daughterId);
    }
  }
  return true;
}

/// Match one persisted recipe transactionally and rebuild only selected slabs.
///
/// Matched mothers bypass live heuristic evaluation even when they contain no
/// split daughters. A malformed reconstructed mother is reset completely and
/// returned to the live path; no partial recipe product survives.
std::vector<bool> ApplyLoadedRecipe(std::vector<BVHBuildInput> const &inputs, std::vector<BVHBoxProduct> &products,
                                    std::unique_ptr<bvhrecipe::Recipe> recipe, BVHBuildExecutor &executor,
                                    BVHBuildStatistics &buildStats)
{
  std::vector<bool> liveBuild(inputs.size(), true);
  if (!recipe) return liveBuild;

  auto const validationStart     = Clock::now();
  buildStats.recipeEntriesLoaded = recipe->volumes.size();
  auto countLiveMothers          = [&]() {
    return std::count_if(inputs.begin(), inputs.end(), [](BVHBuildInput const &input) { return input.nDaughters > 0; });
  };

  std::string incompatibility;
  if (!RecipeMetadataCompatible(*recipe, incompatibility)) {
    buildStats.recipeEntriesRejected   = recipe->volumes.size();
    buildStats.recipeEntriesLiveBuilt  = countLiveMothers();
    buildStats.recipeValidationElapsed = ElapsedSeconds(validationStart);
    VECGEOM_LOG(warning) << "Ignoring BVH AABB subdivision recipe: " << incompatibility;
    return liveBuild;
  }
  if (recipe->vecgeomVersion != vecgeom_version) {
    VECGEOM_LOG(info) << "Reusing BVH AABB split decisions produced by VecGeom " << recipe->vecgeomVersion << " with "
                      << vecgeom_version << "; slab boxes are rebuilt by the current implementation";
  }

  auto const identities        = ComputeRecipeIdentities(inputs);
  auto const *world            = GeoManager::Instance().GetWorld();
  std::string const worldLabel = world ? world->GetLabel() : std::string{};
  if (recipe->worldLabel != worldLabel || recipe->geometryFingerprint != identities.geometryFingerprint) {
    VECGEOM_LOG(warning) << "BVH AABB subdivision recipe geometry identity differs; validating entries individually";
  }

  std::vector<bool> used(recipe->volumes.size(), false);
  std::vector<std::size_t> matchedRecipe(inputs.size(), recipe->volumes.size());
  std::unordered_map<int, std::size_t> recipeByLogicalId;
  std::unordered_multimap<std::uint64_t, std::size_t> recipeByFingerprint;
  for (std::size_t recipeIndex = 0; recipeIndex < recipe->volumes.size(); ++recipeIndex) {
    auto const &volume = recipe->volumes[recipeIndex];
    recipeByLogicalId.emplace(volume.logicalId, recipeIndex);
    recipeByFingerprint.emplace(volume.fingerprint, recipeIndex);
  }

  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    auto const &input = inputs[inputIndex];
    if (input.nDaughters == 0) {
      liveBuild[inputIndex] = false;
      continue;
    }

    std::size_t match  = recipe->volumes.size();
    auto const idMatch = recipeByLogicalId.find(static_cast<int>(input.logicalVolume->id()));
    if (idMatch != recipeByLogicalId.end() && !used[idMatch->second] &&
        RecipeVolumeMatches(recipe->volumes[idMatch->second], input, identities.volumes[inputIndex])) {
      match = idMatch->second;
    }
    if (match == recipe->volumes.size()) {
      auto const candidates = recipeByFingerprint.equal_range(identities.volumes[inputIndex].fingerprint);
      for (auto candidate = candidates.first; candidate != candidates.second; ++candidate) {
        if (!used[candidate->second] &&
            RecipeVolumeMatches(recipe->volumes[candidate->second], input, identities.volumes[inputIndex])) {
          match = candidate->second;
          break;
        }
      }
    }

    if (match == recipe->volumes.size()) {
      ++buildStats.recipeEntriesMissing;
      continue;
    }

    used[match]               = true;
    matchedRecipe[inputIndex] = match;
    liveBuild[inputIndex]     = false;
  }

  const double matchingElapsed = ElapsedSeconds(validationStart);

  // Recipe records are canonicalized by daughter id, so jobs are already
  // grouped by mother and can be assembled without an additional sort.
  std::vector<std::size_t> firstRecipeJob(inputs.size() + 1, 0);
  std::vector<BVHRecipeBuildJob> recipeJobs;
  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    firstRecipeJob[inputIndex] = recipeJobs.size();
    auto const recipeIndex     = matchedRecipe[inputIndex];
    if (recipeIndex == recipe->volumes.size()) continue;
    for (auto const &decision : recipe->volumes[recipeIndex].splitDaughters)
      recipeJobs.push_back({inputIndex, decision.daughterId, decision.axis, decision.M});
  }
  firstRecipeJob[inputs.size()] = recipeJobs.size();

  std::vector<BVHDaughterProduct> recipeProducts(recipeJobs.size());
  BVHRecipeBuildContext recipeContext{&inputs, &recipeJobs, &recipeProducts};
  auto const reconstructionStart = Clock::now();
  executor.ParallelFor(0, recipeJobs.size(), 1, &ReconstructRecipeSubdivisionRange, &recipeContext);
  buildStats.recipeRebuildWallElapsed = ElapsedSeconds(reconstructionStart);
  for (auto &product : recipeProducts) {
    buildStats.recipeRebuildElapsed += product.stats.subdivisionElapsed;
    product.stats.subdivisionElapsed = 0.;
  }

  auto const assemblyStart = Clock::now();
  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    auto const recipeIndex = matchedRecipe[inputIndex];
    if (recipeIndex == recipe->volumes.size()) continue;

    bool const reconstructed =
        AssembleRecipeVolume(products[inputIndex], inputs[inputIndex], recipeJobs, recipeProducts,
                             firstRecipeJob[inputIndex], firstRecipeJob[inputIndex + 1], buildStats);
    if (reconstructed) {
      products[inputIndex].fromRecipe = true;
      ++buildStats.recipeEntriesUsed;
      continue;
    }

    used[recipeIndex]                   = false;
    liveBuild[inputIndex]               = true;
    matchedRecipe[inputIndex]           = recipe->volumes.size();
    products[inputIndex].boxes          = {};
    products[inputIndex].boxToDaughter  = {};
    products[inputIndex].splitDecisions = {};
    products[inputIndex].hasSubdivision = false;
    products[inputIndex].fromRecipe     = false;
    products[inputIndex].stats          = {};
    VECGEOM_LOG(warning) << "Cannot reconstruct persisted BVH AABB subdivision for logical volume '"
                         << inputs[inputIndex].logicalVolume->GetLabel() << "'; using the live fallback mode";
  }

  buildStats.recipeEntriesRejected = std::count(used.begin(), used.end(), false);
  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    if (liveBuild[inputIndex] && inputs[inputIndex].nDaughters > 0) ++buildStats.recipeEntriesLiveBuilt;
  }
  buildStats.recipeValidationElapsed = matchingElapsed + ElapsedSeconds(assemblyStart);
  return liveBuild;
}

//===----------------------------------------------------------------------===//
// Live subdivision and deterministic mother-product assembly
//===----------------------------------------------------------------------===//

/// Borrow immutable baseline AABB arrays for the duration of one host build.
std::vector<BVHBuildInput> SnapshotBuildInputs(std::vector<LogicalVolume const *> const &logicalVolumes,
                                               BVHBuildStatistics &stats)
{
  std::vector<BVHBuildInput> inputs;
  inputs.reserve(logicalVolumes.size());
  for (auto logicalVolume : logicalVolumes) {
    ++stats.logicalVolumes;

    int nDaughters{0};
    auto *aabbs = ABBoxManager<Precision>::Instance().GetABBoxes(logicalVolume, nDaughters);
    if (nDaughters > 0) {
      ++stats.logicalVolumesWithBoxes;
      stats.originalBoxes += static_cast<std::size_t>(nDaughters);
    }
    inputs.push_back({logicalVolume, aabbs, nDaughters});
  }
  return inputs;
}

/// Run live heuristic search for one admitted daughter and retain an improving split.
BVHDaughterProduct ComputeSubdivisionProduct(BVHBuildInput const &input, int daughterId,
                                             AABBSubdividerConfig const &subdivisionConfig)
{
  BVHDaughterProduct product;
  auto &subdivider = AABBSubdivider::Instance();

  VPlacedVolume const *daughter = input.logicalVolume->GetDaughters()[daughterId];
  ++product.stats.splitCandidates;
  auto subdivisionStart = Clock::now();
  auto result           = subdivider.SubdivideAuto(daughter, subdivisionConfig);
  product.stats.subdivisionElapsed += ElapsedSeconds(subdivisionStart);
  if (subdivisionConfig.mode == AABBSubdivisionMode::kBalanced) {
    if (result.usedSingleAxisSearch)
      ++product.stats.balancedSingleAxisCandidates;
    else
      ++product.stats.balancedMultiAxisCandidates;
  }
  if (AcceptSubdivision(result)) {
    product.boxes.reserve(2 * result.slabs.size());
    for (auto const &slab : result.slabs) {
      product.boxes.push_back(slab.min);
      product.boxes.push_back(slab.max);
    }
    product.splitAxis      = result.chosenAxis;
    product.splitM         = result.chosenM;
    product.hasSubdivision = true;
    ++product.stats.acceptedSplits;
    product.stats.splitBoxes += result.slabs.size();
    product.stats.extraBoxes += result.slabs.size() > 0 ? result.slabs.size() - 1 : 0;
  }
  return product;
}

void AppendOriginalDaughterBox(BVHBoxProduct &product, int daughterId)
{
  product.boxes.push_back(product.originalAABBs[2 * daughterId]);
  product.boxes.push_back(product.originalAABBs[2 * daughterId + 1]);
  product.boxToDaughter.push_back(daughterId);
}

void AppendDaughterProduct(BVHBoxProduct &product, int daughterId, BVHDaughterProduct const &daughterProduct)
{
  AccumulateProductStats(product.stats, daughterProduct.stats);
  product.hasSubdivision = product.hasSubdivision || daughterProduct.hasSubdivision;

  if (!daughterProduct.hasSubdivision) {
    AppendOriginalDaughterBox(product, daughterId);
    return;
  }
  const auto nBoxes = daughterProduct.boxes.size() / 2;
  product.boxes.insert(product.boxes.end(), daughterProduct.boxes.begin(), daughterProduct.boxes.end());
  for (std::size_t i = 0; i < nBoxes; ++i)
    product.boxToDaughter.push_back(daughterId);

  bvhrecipe::Daughter decision;
  decision.daughterId = daughterId;
  decision.axis       = daughterProduct.splitAxis;
  decision.M          = daughterProduct.splitM;
  product.splitDecisions.push_back(decision);
}

void ComputeDaughterProductRange(std::size_t begin, std::size_t end, void *context)
{
  auto &buildContext = *static_cast<BVHDaughterBuildContext *>(context);
  for (std::size_t index = begin; index < end; ++index) {
    auto const &job                         = (*buildContext.jobs)[index];
    (*buildContext.daughterProducts)[index] = ComputeSubdivisionProduct((*buildContext.inputs)[job.inputIndex],
                                                                        job.daughterId, buildContext.subdivisionConfig);
  }
}

void ComputeDaughterPrefilterRange(std::size_t begin, std::size_t end, void *context)
{
  auto &buildContext = *static_cast<BVHDaughterPrefilterContext *>(context);
  for (std::size_t index = begin; index < end; ++index) {
    auto const &job      = (*buildContext.jobs)[index];
    auto const &input    = (*buildContext.inputs)[job.inputIndex];
    auto const *daughter = input.logicalVolume->GetDaughters()[job.daughterId];
    auto &product        = (*buildContext.prefilterProducts)[job.inputIndex][job.daughterId];
    auto start           = Clock::now();
    product.decision     = EvaluateSubdivisionPrefilter(
        daughter, input.aabbs[2 * job.daughterId], input.aabbs[2 * job.daughterId + 1], buildContext.subdivisionConfig);
    product.elapsed = ElapsedSeconds(start);
  }
}

/// Produce stable primitive-box arrays for every mother volume.
///
/// Workers evaluate daughters independently. The serial reduction preserves
/// daughter order, keeps identity products allocation-free, and records the
/// axis/M decisions needed for later recipe export.
std::vector<BVHBoxProduct> BuildBoxProducts(std::vector<BVHBuildInput> const &inputs,
                                            AABBSubdividerConfig const &subdivisionConfig,
                                            std::unique_ptr<bvhrecipe::Recipe> recipe, BVHBuildExecutor &executor,
                                            BVHBuildStatistics &buildStats)
{
  // Build in two deterministic phases. The first phase evaluates only the
  // cheap daughter prefilter and applies the fast-mode policy per mother. The
  // second creates clipped-extent jobs only for admitted candidates. Mothers
  // with no accepted split remain identity BVHs and never allocate mapped box
  // products proportional to their full daughter count.
  std::vector<BVHBoxProduct> products(inputs.size());
  for (std::size_t index = 0; index < inputs.size(); ++index)
    InitializeProduct(products[index], inputs[index]);
  auto const liveBuild = ApplyLoadedRecipe(inputs, products, std::move(recipe), executor, buildStats);
  if (subdivisionConfig.mode == AABBSubdivisionMode::kOff) return products;

  std::vector<std::vector<BVHDaughterPrefilterProduct>> prefilterProducts(inputs.size());
  std::vector<BVHDaughterBuildJob> prefilterJobs;

  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    if (!liveBuild[inputIndex]) continue;
    if (!FastMotherWithinSizeLimit(inputs[inputIndex], subdivisionConfig)) {
      products[inputIndex].stats.fastMotherSkippedDaughters += inputs[inputIndex].nDaughters;
      continue;
    }
    prefilterProducts[inputIndex].resize(inputs[inputIndex].nDaughters);
    for (int daughterId = 0; daughterId < inputs[inputIndex].nDaughters; ++daughterId)
      prefilterJobs.push_back({inputIndex, daughterId});
  }

  BVHDaughterPrefilterContext prefilterContext{&inputs, &prefilterJobs, subdivisionConfig, &prefilterProducts};
  auto candidateSelectionStart = Clock::now();
  executor.ParallelFor(0, prefilterJobs.size(), 1, &ComputeDaughterPrefilterRange, &prefilterContext);
  buildStats.candidateSelectionWallElapsed = ElapsedSeconds(candidateSelectionStart);

  auto candidatePreparationStart = Clock::now();
  std::vector<std::size_t> firstCandidateJob(inputs.size() + 1, 0);
  std::vector<BVHDaughterBuildJob> candidateJobs;
  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    firstCandidateJob[inputIndex] = candidateJobs.size();
    auto const &inputPrefilters   = prefilterProducts[inputIndex];
    if (inputPrefilters.empty()) continue;

    std::size_t candidates = 0;
    for (auto const &prefilter : inputPrefilters) {
      products[inputIndex].stats.candidateSelectionElapsed += prefilter.elapsed;
      if (prefilter.decision.hasFastInflation)
        RecordFastInflation(products[inputIndex].stats, prefilter.decision.fastInflation);
      if (prefilter.decision.trySubdivision) ++candidates;
    }
    if (!FastMotherHasEnoughCandidates(candidates, inputs[inputIndex].nDaughters, subdivisionConfig)) {
      products[inputIndex].stats.fastMotherSkippedDaughters += inputs[inputIndex].nDaughters;
      continue;
    }

    for (int daughterId = 0; daughterId < inputs[inputIndex].nDaughters; ++daughterId) {
      if (inputPrefilters[daughterId].decision.trySubdivision) candidateJobs.push_back({inputIndex, daughterId});
    }
  }
  firstCandidateJob[inputs.size()]       = candidateJobs.size();
  buildStats.candidatePreparationElapsed = ElapsedSeconds(candidatePreparationStart);

  // Each worker writes one daughter result slot. The final mother-product arrays
  // are assembled below in stable daughter order, preserving deterministic BVHs.
  std::vector<BVHDaughterProduct> daughterProducts(candidateJobs.size());
  BVHDaughterBuildContext buildContext{&inputs, &candidateJobs, subdivisionConfig, &daughterProducts};
  auto subdivisionStart = Clock::now();
  executor.ParallelFor(0, candidateJobs.size(), 1, &ComputeDaughterProductRange, &buildContext);
  buildStats.subdivisionWallElapsed = ElapsedSeconds(subdivisionStart);

  auto boxAssemblyStart = Clock::now();
  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    if (!liveBuild[inputIndex]) continue;
    const std::size_t first   = firstCandidateJob[inputIndex];
    const std::size_t last    = firstCandidateJob[inputIndex + 1];
    const bool hasSubdivision = std::any_of(daughterProducts.begin() + first, daughterProducts.begin() + last,
                                            [](BVHDaughterProduct const &product) { return product.hasSubdivision; });
    if (!hasSubdivision) {
      for (std::size_t jobIndex = first; jobIndex < last; ++jobIndex)
        AccumulateProductStats(products[inputIndex].stats, daughterProducts[jobIndex].stats);
      continue;
    }

    std::size_t primitiveCount = inputs[inputIndex].nDaughters;
    for (std::size_t jobIndex = first; jobIndex < last; ++jobIndex)
      primitiveCount += daughterProducts[jobIndex].stats.extraBoxes;
    products[inputIndex].boxes.reserve(2 * primitiveCount);
    products[inputIndex].boxToDaughter.reserve(primitiveCount);
    products[inputIndex].splitDecisions.reserve(
        std::count_if(daughterProducts.begin() + first, daughterProducts.begin() + last,
                      [](BVHDaughterProduct const &product) { return product.hasSubdivision; }));

    std::size_t jobIndex = first;
    for (int daughterId = 0; daughterId < inputs[inputIndex].nDaughters; ++daughterId) {
      if (jobIndex < last && candidateJobs[jobIndex].daughterId == daughterId) {
        AppendDaughterProduct(products[inputIndex], daughterId, daughterProducts[jobIndex]);
        ++jobIndex;
      } else {
        AppendOriginalDaughterBox(products[inputIndex], daughterId);
      }
    }
  }
  buildStats.boxAssemblyElapsed = ElapsedSeconds(boxAssemblyStart);
  return products;
}

//===----------------------------------------------------------------------===//
// BVH cost gates and independent construction
//===----------------------------------------------------------------------===//

Precision MinimumBVHCostReduction(AABBSubdividerConfig const &config)
{
  if (config.mode == AABBSubdivisionMode::kNavigation) return config.navigationMinCostReduction;
  if (config.mode == AABBSubdivisionMode::kBalanced) return config.balancedMinCostReduction;
  return config.fastMinCostReduction;
}

double EstimatedBVHCost(BVH<BVHBuildReal_t> const &bvh, AABBSubdividerConfig const &config)
{
  double nodes = 0., boxes = 0., candidates = 0.;
  bvh.EstimateTraversalWork(nodes, boxes, candidates);
  return static_cast<double>(config.nodeCost) * nodes + static_cast<double>(config.boxCost) * boxes +
         static_cast<double>(config.solidCost) * candidates;
}

double EstimatedSafetyBVHCost(BVH<BVHBuildReal_t> const &bvh, AABBSubdividerConfig const &config)
{
  double nodes = 0., boxes = 0., candidates = 0.;
  bvh.EstimateSafetyWork(nodes, boxes, candidates);
  return static_cast<double>(config.safetyNodeCost) * nodes + static_cast<double>(config.safetyBoxCost) * boxes +
         static_cast<double>(config.safetySolidCost) * candidates;
}

struct SplitBVHCostEvaluation {
  std::unique_ptr<BVH<BVHBuildReal_t>> originalBVH;
  bool distanceAccepted{true};
  bool splitSafetyAccepted{true};
};

/// Decide whether Distance and Safety retain the split hierarchy.
///
/// Distance rejection restores the original BVH entirely. A Safety-only
/// rejection retains split Distance traversal and transfers the original BVH
/// arrays into the split BVH as its optional Safety hierarchy.
SplitBVHCostEvaluation EvaluateSplitBVHCosts(BVH<BVHBuildReal_t> const &splitBVH, Vector3D<Precision> *originalAABBs,
                                             int nDaughters, AABBSubdividerConfig const &config, bool evaluateDistance)
{
  SplitBVHCostEvaluation result;
  const double minimumDistanceReduction = evaluateDistance ? static_cast<double>(MinimumBVHCostReduction(config)) : -1.;
  const double minimumSafetyReduction   = static_cast<double>(config.minSafetyCostReduction);
  if (minimumDistanceReduction < 0. && minimumSafetyReduction < 0.) return result;

  result.originalBVH = std::make_unique<BVH<BVHBuildReal_t>>(splitBVH.GetRootId(), originalAABBs, nDaughters);
  if (minimumDistanceReduction >= 0.) {
    const double originalCost = EstimatedBVHCost(*result.originalBVH, config);
    const double splitCost    = EstimatedBVHCost(splitBVH, config);
    result.distanceAccepted =
        originalCost > 0. && (originalCost - splitCost) / originalCost >= minimumDistanceReduction;
    if (!result.distanceAccepted) return result;
  }

  if (minimumSafetyReduction >= 0.) {
    const double originalCost = EstimatedSafetyBVHCost(*result.originalBVH, config);
    const double splitCost    = EstimatedSafetyBVHCost(splitBVH, config);
    result.splitSafetyAccepted =
        originalCost > 0. && (originalCost - splitCost) / originalCost >= minimumSafetyReduction;
  }
  return result;
}

void RejectSplitProduct(BVHBoxProduct &product)
{
  const std::size_t rejectedSplits = product.splitDecisions.size();
  const std::size_t rejectedExtraBoxes =
      product.boxToDaughter.size() > static_cast<std::size_t>(product.nDaughters)
          ? product.boxToDaughter.size() - static_cast<std::size_t>(product.nDaughters)
          : 0;
  product.stats.costRejectedLogicalVolumes += 1;
  product.stats.costRejectedSplits += rejectedSplits;
  product.stats.costRejectedExtraBoxes += rejectedExtraBoxes;
  assert(product.stats.acceptedSplits >= rejectedSplits);
  assert(product.stats.splitBoxes >= rejectedSplits + rejectedExtraBoxes);
  assert(product.stats.extraBoxes >= rejectedExtraBoxes);
  product.stats.acceptedSplits -= rejectedSplits;
  product.stats.splitBoxes -= rejectedSplits + rejectedExtraBoxes;
  product.stats.extraBoxes -= rejectedExtraBoxes;
  product.hasSubdivision = false;
  std::vector<Vector3D<Precision>>{}.swap(product.boxes);
  std::vector<int>{}.swap(product.boxToDaughter);
  std::vector<bvhrecipe::Daughter>{}.swap(product.splitDecisions);
}

void ConstructBVHRange(std::size_t begin, std::size_t end, void *context)
{
  auto &buildContext = *static_cast<BVHConstructionContext *>(context);
  for (std::size_t jobIndex = begin; jobIndex < end; ++jobIndex) {
    const std::size_t productIndex = (*buildContext.jobs)[jobIndex];
    auto &boxProduct               = (*buildContext.boxProducts)[productIndex];
    auto &constructionProduct      = (*buildContext.constructionProducts)[productIndex];

    auto start = Clock::now();
    auto bvh =
        boxProduct.hasSubdivision
            ? std::make_unique<BVH<BVHBuildReal_t>>(*boxProduct.logicalVolume, boxProduct.boxes.data(),
                                                    boxProduct.boxToDaughter.size(), boxProduct.boxToDaughter.data())
            : std::make_unique<BVH<BVHBuildReal_t>>(*boxProduct.logicalVolume, boxProduct.originalAABBs,
                                                    boxProduct.nDaughters);
    if (boxProduct.hasSubdivision) {
      const bool evaluateDistance = !boxProduct.fromRecipe;
      const bool evaluateSafety   = buildContext.subdivisionConfig.minSafetyCostReduction >= 0.;
      if (evaluateDistance || evaluateSafety) {
        ++boxProduct.stats.costEvaluatedLogicalVolumes;
        auto evaluation = EvaluateSplitBVHCosts(*bvh, boxProduct.originalAABBs, boxProduct.nDaughters,
                                                buildContext.subdivisionConfig, evaluateDistance);
        if (!evaluation.distanceAccepted) {
          ++boxProduct.stats.distanceCostRejectedLogicalVolumes;
          RejectSplitProduct(boxProduct);
          bvh = std::move(evaluation.originalBVH);
        } else if (!evaluation.splitSafetyAccepted) {
          ++boxProduct.stats.originalSafetyBVHLogicalVolumes;
          bvh->AdoptOriginalSafetyHierarchy(*evaluation.originalBVH);
        }
      }
    }
    constructionProduct.elapsed        = ElapsedSeconds(start);
    constructionProduct.allocatedBytes = bvh->GetAllocatedSize();
    constructionProduct.bvh            = std::move(bvh);
  }
}

/// Construct independent mother BVHs and apply the post-build Distance/Safety gates.
std::vector<BVHConstructionProduct> ConstructBVHs(std::vector<BVHBoxProduct> &boxProducts,
                                                  AABBSubdividerConfig const &subdivisionConfig,
                                                  BVHBuildExecutor &executor)
{
  std::vector<std::size_t> jobs;
  jobs.reserve(boxProducts.size());
  for (std::size_t index = 0; index < boxProducts.size(); ++index) {
    if (boxProducts[index].nDaughters > 0) jobs.push_back(index);
  }

  std::vector<BVHConstructionProduct> constructionProducts(boxProducts.size());
  BVHConstructionContext context{&boxProducts, &jobs, &constructionProducts, subdivisionConfig};
  executor.ParallelFor(0, jobs.size(), 1, &ConstructBVHRange, &context);
  return constructionProducts;
}

void CollectBVHProduct(BVHBoxProduct &boxProduct, BVHConstructionProduct &constructionProduct, BVHOwnerTable &nextBVHs,
                       BVHBuildStatistics &stats)
{
  AccumulateProductStats(stats, boxProduct.stats);

  if (boxProduct.nDaughters == 0) return;

  stats.finalBoxes += boxProduct.hasSubdivision ? boxProduct.boxToDaughter.size() : boxProduct.nDaughters;
  if (boxProduct.hasSubdivision) ++stats.splitLogicalVolumes;
  stats.bvhConstructionWorkerElapsed += constructionProduct.elapsed;
  stats.hostAllocatedBytes += constructionProduct.allocatedBytes;
  assert(constructionProduct.bvh);
  nextBVHs[boxProduct.logicalVolume->id()] = std::move(constructionProduct.bvh);
}

} // namespace

//===----------------------------------------------------------------------===//
// Host build transaction API
//===----------------------------------------------------------------------===//

Result BuildHostBVHs(std::vector<LogicalVolume const *> const &logicalVolumes,
                     AABBSubdividerConfig const &subdivisionConfig, std::unique_ptr<bvhrecipe::Recipe> recipe,
                     BVHBuildExecutor *externalExecutor, unsigned buildThreadCount)
{
  // Every phase uses the same synchronous executor contract. An application
  // executor has priority; otherwise the selected built-in executor lives for
  // the complete transaction.
  SerialBVHBuildExecutor serialExecutor;
  StdThreadBVHBuildExecutor stdThreadExecutor(buildThreadCount);
  BVHBuildExecutor &executor = externalExecutor        ? *externalExecutor
                               : buildThreadCount == 1 ? static_cast<BVHBuildExecutor &>(serialExecutor)
                                                       : static_cast<BVHBuildExecutor &>(stdThreadExecutor);

  Result result;
  auto inputs              = SnapshotBuildInputs(logicalVolumes, result.statistics);
  auto boxPreparationStart = Clock::now();
  auto products = BuildBoxProducts(inputs, subdivisionConfig, std::move(recipe), executor, result.statistics);
  result.statistics.boxPreparationElapsed = ElapsedSeconds(boxPreparationStart);

  auto bvhConstructionStart                = Clock::now();
  auto constructionProducts                = ConstructBVHs(products, subdivisionConfig, executor);
  result.statistics.bvhConstructionElapsed = ElapsedSeconds(bvhConstructionStart);

  // Logical-volume ids may contain gaps, so preserve the manager lookup size.
  result.bvhs.resize(GeoManager::Instance().GetLogicalVolumesMap().size());
  for (std::size_t index = 0; index < products.size(); ++index) {
    CollectBVHProduct(products[index], constructionProducts[index], result.bvhs, result.statistics);
  }

  result.splitDecisions.reserve(std::count_if(
      products.begin(), products.end(), [](BVHBoxProduct const &product) { return !product.splitDecisions.empty(); }));
  for (auto &product : products) {
    if (!product.splitDecisions.empty())
      result.splitDecisions.emplace(product.logicalVolume, std::move(product.splitDecisions));
  }

  result.statistics.recipeDecisionBytesRetained = result.splitDecisions.bucket_count() * sizeof(void *) +
                                                  result.splitDecisions.size() * sizeof(SplitDecisionMap::value_type);
  for (auto const &entry : result.splitDecisions)
    result.statistics.recipeDecisionBytesRetained += entry.second.capacity() * sizeof(bvhrecipe::Daughter);
  return result;
}

bool CreateSubdivisionRecipe(VPlacedVolume const *world, std::vector<LogicalVolume const *> const &logicalVolumes,
                             SplitDecisionMap const &splitDecisions, OwnerTable const &bvhs, bvhrecipe::Recipe &recipe,
                             std::string &error)
{
  if (!world) {
    error = "the successful BVH build has no world volume";
    return false;
  }

  BVHBuildStatistics ignoredStats;
  auto const inputs     = SnapshotBuildInputs(logicalVolumes, ignoredStats);
  auto const identities = ComputeRecipeIdentities(inputs);

  bvhrecipe::Recipe built;
  built.vecgeomVersion      = vecgeom_version;
  built.precisionBytes      = sizeof(Precision);
  built.bvhRealBytes        = sizeof(BVHBuildReal_t);
  built.worldLabel          = world->GetLabel();
  built.geometryFingerprint = identities.geometryFingerprint;

  for (std::size_t inputIndex = 0; inputIndex < inputs.size(); ++inputIndex) {
    auto const &input = inputs[inputIndex];
    if (input.nDaughters == 0) continue;
    if (input.logicalVolume->id() >= bvhs.size() || !bvhs[input.logicalVolume->id()]) {
      error = "missing BVH for logical volume '" + input.logicalVolume->GetLabel() + "'";
      return false;
    }
    if (input.logicalVolume->id() > static_cast<unsigned>(std::numeric_limits<int>::max())) {
      error = "logical volume id exceeds the recipe format limit";
      return false;
    }

    bvhrecipe::Volume volume;
    volume.logicalId     = static_cast<int>(input.logicalVolume->id());
    volume.label         = input.logicalVolume->GetLabel();
    volume.fingerprint   = identities.volumes[inputIndex].fingerprint;
    volume.daughterCount = input.nDaughters;
    auto const decisions = splitDecisions.find(input.logicalVolume);
    if (decisions != splitDecisions.end()) volume.splitDaughters = decisions->second;
    built.volumes.push_back(std::move(volume));
  }

  recipe = std::move(built);
  error.clear();
  return true;
}

} // namespace bvhbuild
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom
