//===-- source/BVHManager.cpp ------------------------------------*- C++ -*-===//
//
/// @file BVHManager.cpp
/// @brief BVH configuration, lifecycle, publication, and device transfer.
//
//===----------------------------------------------------------------------===//

#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/Environment.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/Logger.h"
#ifndef VECCORE_CUDA
#include "BVHManagerBuild.h"
#include "BVHSubdivisionRecipe.h"
#endif

#include <algorithm>
#include <chrono>
#include <cctype>
#include <cstdlib>
#include <cstddef>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace vecgeom {
#ifdef VECCORE_CUDA
inline
#endif
    namespace cuda {

template <typename Real_t>
BVH<Real_t> *AllocateDeviceBVHBuffer(size_t n);
template <typename Real_t>
BVH<Real_t> *GetDeviceBVHBuffer();
void FreeDeviceBVHBuffer();

} // namespace cuda

inline namespace VECGEOM_IMPL_NAMESPACE {
#ifndef VECCORE_CUDA
namespace {

// Process-wide configuration is consumed only by the next Init(). Published
// BVHs and successful-build metadata change together after a complete build.
constexpr char const *kSubdivisionModeEnv   = "VECGEOM_BVH_AABB_SUBDIVISION";
constexpr char const *kSubdivisionMaxMEnv   = "VECGEOM_BVH_AABB_SUBDIVISION_MAX_M";
constexpr char const *kSubdivisionRecipeEnv = "VECGEOM_BVH_AABB_SUBDIVISION_RECIPE";

using BVHBuildReal_t = bvhbuild::Real_t;
using BVHOwnerTable  = bvhbuild::OwnerTable;

AABBSubdividerConfig gSubdivisionConfig;
int gSubdivisionMaxM               = 0;
bool gSubdivisionModeExplicit      = false;
bool gSubdivisionMaxMExplicit      = false;
bool gSubdivisionEnvironmentLoaded = false;
bool gSubdivisionRecipeExplicit    = false;
std::string gSubdivisionRecipeEnvironmentFile;
std::string gSubdivisionRecipeCreateFile;
BVHBuildStatistics gBuildStats;
BVHBuildExecutor *gBuildExecutor = nullptr;
unsigned gBuildThreadCount       = BVHManager::kCPUCount;
std::unique_ptr<bvhrecipe::Recipe> gLoadedRecipe;
VPlacedVolume const *gLastBuildWorld = nullptr;
bool gHasSuccessfulBuild             = false;
std::vector<LogicalVolume const *> gLastBuildLogicalVolumes;
// hBVH remains the ABI-compatible raw lookup table. This parallel owner table
// makes successful rebuilds release the previous hierarchy and also cleans up
// the final hierarchy during process shutdown.
BVHOwnerTable gOwnedBVHs;
// Retain only accepted decisions so post-Init export does not keep a second
// copy of final slab coordinates or empty per-logical-volume vectors.
bvhbuild::SplitDecisionMap gLastBuildSplitDecisions;

using Clock = std::chrono::steady_clock;

double ElapsedSeconds(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

/// Return an ASCII-lowercase copy for environment option parsing.
std::string Lowercase(std::string value)
{
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return value;
}

/// Normalize the documented mode aliases accepted by the environment API.
bool ParseSubdivisionMode(std::string value, AABBSubdivisionMode &mode)
{
  value = Lowercase(value);
  if (value.empty()) return false;
  if (value == "off" || value == "none" || value == "plain" || value == "0") {
    mode = AABBSubdivisionMode::kOff;
    return true;
  }
  if (value == "fast" || value == "1") {
    mode = AABBSubdivisionMode::kFast;
    return true;
  }
  if (value == "balanced" || value == "balance" || value == "2") {
    mode = AABBSubdivisionMode::kBalanced;
    return true;
  }
  if (value == "navigation" || value == "nav" || value == "quality" || value == "aggressive" || value == "3") {
    mode = AABBSubdivisionMode::kNavigation;
    return true;
  }
  VECGEOM_LOG(warning) << "Ignoring unknown " << kSubdivisionModeEnv << " value '" << value << "'";
  return false;
}

/// Apply mode and maximum-M environment defaults once unless the API overrides them.
void LoadSubdivisionEnvironment()
{
  if (gSubdivisionEnvironmentLoaded) return;
  gSubdivisionEnvironmentLoaded = true;

  if (!gSubdivisionModeExplicit) {
    AABBSubdivisionMode mode;
    if (ParseSubdivisionMode(vecgeom::getenv(kSubdivisionModeEnv), mode)) gSubdivisionConfig.mode = mode;
  }
  if (!gSubdivisionMaxMExplicit) {
    auto const &maxM = vecgeom::getenv(kSubdivisionMaxMEnv);
    if (!maxM.empty()) gSubdivisionMaxM = std::atoi(maxM.c_str());
  }
}

/// Load an existing environment recipe or remember an absent path for publication.
void LoadSubdivisionRecipeEnvironment()
{
  if (gSubdivisionRecipeExplicit) return;

  auto const &fileName = vecgeom::getenv(kSubdivisionRecipeEnv);
  if (fileName == gSubdivisionRecipeEnvironmentFile) return;
  gSubdivisionRecipeCreateFile.clear();
  gLoadedRecipe.reset();
  if (fileName.empty()) {
    gSubdivisionRecipeEnvironmentFile.clear();
    return;
  }

  std::error_code statusError;
  bool const exists = std::filesystem::exists(fileName, statusError);
  if (statusError) {
    // Keep failed paths retryable so a transient filesystem error does not
    // disable the environment recipe for the rest of the process.
    gSubdivisionRecipeEnvironmentFile.clear();
    VECGEOM_LOG(warning) << "Cannot inspect " << kSubdivisionRecipeEnv << "='" << fileName
                         << "': " << statusError.message();
    return;
  }
  if (!exists) {
    // Defer creation until every BVH has been built and published successfully.
    gSubdivisionRecipeEnvironmentFile = fileName;
    gSubdivisionRecipeCreateFile      = fileName;
    return;
  }

  auto recipe = std::make_unique<bvhrecipe::Recipe>();
  std::string error;
  if (!bvhrecipe::Read(fileName, *recipe, error)) {
    // A repaired or atomically replaced file at the same path must be observed
    // by the next Init(), so only successful reads are cached.
    gSubdivisionRecipeEnvironmentFile.clear();
    VECGEOM_LOG(warning) << "Ignoring " << kSubdivisionRecipeEnv << "='" << fileName << "': " << error;
    return;
  }
  gSubdivisionRecipeEnvironmentFile = fileName;
  gLoadedRecipe                     = std::move(recipe);
}

/// Return clamped effective settings without changing the stored user configuration.
AABBSubdividerConfig CurrentSubdivisionConfig()
{
  LoadSubdivisionEnvironment();
  AABBSubdividerConfig cfg = gSubdivisionConfig;
  if (gSubdivisionMaxM > 0) {
    cfg.fastMaxM     = std::min(gSubdivisionMaxM, kMaximumAABBSubdivisionM);
    cfg.balancedMaxM = cfg.fastMaxM;
    cfg.autoMaxM     = cfg.fastMaxM;
  }
  cfg.fastMaxM     = std::clamp(cfg.fastMaxM, 1, kMaximumAABBSubdivisionM);
  cfg.balancedMaxM = std::clamp(cfg.balancedMaxM, 1, kMaximumAABBSubdivisionM);
  cfg.autoMaxM     = std::clamp(cfg.autoMaxM, 1, kMaximumAABBSubdivisionM);
  return cfg;
}

/// Atomically replace ownership and the ABI-compatible raw lookup table.
void ReplacePublishedBVHs(BVHOwnerTable nextBVHs)
{
  std::vector<BVH<BVHBuildReal_t> *> nextLookup(nextBVHs.size(), nullptr);
  for (std::size_t index = 0; index < nextBVHs.size(); ++index)
    nextLookup[index] = nextBVHs[index].get();

  // Both swaps are non-throwing. Old BVHs stay owned until the raw lookup table
  // refers exclusively to the new hierarchy, then die with nextBVHs.
  gOwnedBVHs.swap(nextBVHs);
  hBVH<BVHBuildReal_t>.swap(nextLookup);
}

/// Validate that the current geometry still matches the last successful build.
bool CreateCurrentRecipe(bvhrecipe::Recipe &recipe, std::string &error)
{
  auto const *world = GeoManager::Instance().GetWorld();
  if (!gHasSuccessfulBuild || !world || world != gLastBuildWorld) {
    error = "the current geometry has not completed BVHManager::Init()";
    return false;
  }
  return bvhbuild::CreateSubdivisionRecipe(world, gLastBuildLogicalVolumes, gLastBuildSplitDecisions, gOwnedBVHs,
                                           recipe, error);
}

/// Publish a missing environment-selected recipe after successful BVH publication.
void PublishMissingEnvironmentRecipe()
{
  if (gSubdivisionRecipeCreateFile.empty()) return;

  // Clear the cached environment path so a later Init() reads the file created
  // here, or retries creation after a publication failure.
  std::string const fileName = std::move(gSubdivisionRecipeCreateFile);
  gSubdivisionRecipeCreateFile.clear();
  gSubdivisionRecipeEnvironmentFile.clear();

  auto const start = Clock::now();
  bvhrecipe::Recipe recipe;
  std::string error;
  bvhrecipe::PublishResult result = bvhrecipe::PublishResult::kError;
  if (CreateCurrentRecipe(recipe, error)) result = bvhrecipe::WriteIfAbsent(fileName, recipe, error);
  gBuildStats.recipeAutoWriteElapsed = ElapsedSeconds(start);

  switch (result) {
  case bvhrecipe::PublishResult::kCreated:
    ++gBuildStats.recipeAutoWriteCreated;
    VECGEOM_LOG(info) << "Created BVH AABB subdivision recipe '" << fileName << "'";
    break;
  case bvhrecipe::PublishResult::kExists:
    ++gBuildStats.recipeAutoWriteSkipped;
    VECGEOM_LOG(info) << "Did not replace BVH AABB subdivision recipe '" << fileName
                      << "' created by another initializer";
    break;
  case bvhrecipe::PublishResult::kError:
    ++gBuildStats.recipeAutoWriteFailed;
    VECGEOM_LOG(warning) << "Cannot create BVH AABB subdivision recipe '" << fileName << "': " << error;
    break;
  }
}

} // namespace
#endif

void BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode mode)
{
#ifndef VECCORE_CUDA
  gSubdivisionConfig.mode  = mode;
  gSubdivisionModeExplicit = true;
#else
  (void)mode;
#endif
}

AABBSubdivisionMode BVHManager::GetAABBSubdivisionMode()
{
#ifndef VECCORE_CUDA
  LoadSubdivisionEnvironment();
  return gSubdivisionConfig.mode;
#else
  return AABBSubdivisionMode::kOff;
#endif
}

void BVHManager::SetAABBSubdivisionMaxM(int maxM)
{
#ifndef VECCORE_CUDA
  gSubdivisionMaxM         = maxM > 0 ? std::min(maxM, kMaximumAABBSubdivisionM) : 0;
  gSubdivisionMaxMExplicit = true;
#else
  (void)maxM;
#endif
}

int BVHManager::GetAABBSubdivisionMaxM()
{
#ifndef VECCORE_CUDA
  LoadSubdivisionEnvironment();
  return gSubdivisionMaxM > 0 ? std::min(gSubdivisionMaxM, kMaximumAABBSubdivisionM) : 0;
#else
  return 0;
#endif
}

void BVHManager::SetAABBSubdivisionConfig(AABBSubdividerConfig const &config)
{
#ifndef VECCORE_CUDA
  gSubdivisionConfig       = config;
  gSubdivisionModeExplicit = true;
  gSubdivisionMaxM         = 0;
  gSubdivisionMaxMExplicit = true;
#else
  (void)config;
#endif
}

AABBSubdividerConfig BVHManager::GetAABBSubdivisionConfig()
{
#ifndef VECCORE_CUDA
  return CurrentSubdivisionConfig();
#else
  AABBSubdividerConfig config;
  config.mode = AABBSubdivisionMode::kOff;
  return config;
#endif
}

BVHBuildStatistics BVHManager::GetBuildStatistics()
{
#ifndef VECCORE_CUDA
  return gBuildStats;
#else
  return {};
#endif
}

bool BVHManager::ReadAABBSubdivisionRecipe(std::string const &fileName, std::string *errorMessage)
{
#ifndef VECCORE_CUDA
  gSubdivisionRecipeExplicit = true;
  gSubdivisionRecipeEnvironmentFile.clear();
  gSubdivisionRecipeCreateFile.clear();
  gLoadedRecipe.reset();

  auto recipe = std::make_unique<bvhrecipe::Recipe>();
  std::string error;
  bool const success = bvhrecipe::Read(fileName, *recipe, error);
  if (success) gLoadedRecipe = std::move(recipe);
  if (errorMessage) *errorMessage = error;
  return success;
#else
  (void)fileName;
  if (errorMessage) *errorMessage = "AABB subdivision recipes are a host-only build feature";
  return false;
#endif
}

bool BVHManager::WriteAABBSubdivisionRecipe(std::string const &fileName, std::string *errorMessage)
{
#ifndef VECCORE_CUDA
  bvhrecipe::Recipe recipe;
  std::string error;
  bool success = CreateCurrentRecipe(recipe, error);
  if (success) success = bvhrecipe::Write(fileName, recipe, error);
  if (errorMessage) *errorMessage = error;
  return success;
#else
  (void)fileName;
  if (errorMessage) *errorMessage = "AABB subdivision recipes are a host-only build feature";
  return false;
#endif
}

void BVHManager::ClearAABBSubdivisionRecipe()
{
#ifndef VECCORE_CUDA
  gSubdivisionRecipeExplicit = true;
  gSubdivisionRecipeEnvironmentFile.clear();
  gSubdivisionRecipeCreateFile.clear();
  gLoadedRecipe.reset();
#endif
}

void BVHManager::SetBuildExecutor(BVHBuildExecutor *executor)
{
#ifndef VECCORE_CUDA
  gBuildExecutor = executor;
#else
  (void)executor;
#endif
}

void BVHManager::SetBuildThreadCount(unsigned nThreads)
{
#ifndef VECCORE_CUDA
  gBuildThreadCount = nThreads;
#else
  (void)nThreads;
#endif
}

unsigned BVHManager::GetBuildThreadCount()
{
#ifndef VECCORE_CUDA
  return gBuildThreadCount;
#else
  return 1;
#endif
}

void BVHManager::Init()
{
#ifndef VECCORE_CUDA
  auto initStart = Clock::now();
  LoadSubdivisionRecipeEnvironment();
#endif

  std::vector<LogicalVolume const *> lvols;
  GeoManager::Instance().GetAllLogicalVolumes(lvols);
#ifndef VECCORE_CUDA
  auto recipe = std::move(gLoadedRecipe);
  // Environment recipe inputs are one-build caches. Clear the remembered path
  // before construction so a later explicit rebuild reloads a repaired file.
  if (recipe && !gSubdivisionRecipeExplicit) gSubdivisionRecipeEnvironmentFile.clear();

  // Build into independent ownership first. No worker can expose a partial
  // hierarchy, and a thrown build leaves every published BVH unchanged.
  auto result =
      bvhbuild::BuildHostBVHs(lvols, CurrentSubdivisionConfig(), std::move(recipe), gBuildExecutor, gBuildThreadCount);

  auto nextLogicalVolumes = lvols;
  auto *nextWorld         = GeoManager::Instance().GetWorld();
  ReplacePublishedBVHs(std::move(result.bvhs));
  gLastBuildSplitDecisions.swap(result.splitDecisions);
  gLastBuildLogicalVolumes.swap(nextLogicalVolumes);
  gLastBuildWorld     = nextWorld;
  gHasSuccessfulBuild = true;
  gBuildStats         = result.statistics;
  PublishMissingEnvironmentRecipe();
#else
  // There may be volumes not used in the hierarchy, so the maximum index may be larger.
  hBVH<Real_t>.resize(GeoManager::Instance().GetLogicalVolumesMap().size());
  for (auto logical_volume : lvols) {
    int n{0};
    auto ptrAABB = ABBoxManager<Precision>::Instance().GetABBoxes(logical_volume, n);
    if (n == 0) {
      hBVH<Real_t>[logical_volume->id()] = nullptr;
      continue;
    }
    hBVH<Real_t>[logical_volume->id()] = new BVH<Real_t>(*logical_volume, ptrAABB, n);
  }
#endif

#ifndef VECCORE_CUDA
  gBuildStats.initElapsed = ElapsedSeconds(initStart);
#endif
}

cuda::BVH<BVHManager::Real_t> const *BVHManager::DeviceInit()
{
#ifdef VECGEOM_CUDA_INTERFACE
#ifndef VECCORE_CUDA
  auto deviceStart                 = Clock::now();
  gBuildStats.deviceAllocatedBytes = 0;
#endif

  int n = hBVH<Real_t>.size();

  cuda::BVH<Real_t> *ptr = vecgeom::cuda::AllocateDeviceBVHBuffer<Real_t>(n);

  for (int id = 0; id < n; ++id) {
    auto *hostBVH = hBVH<Real_t>[id];
    if (!hostBVH) continue;

    hostBVH->CopyToGpu(&reinterpret_cast<cxx::BVH<Real_t> *>(ptr)[id]);
#ifndef VECCORE_CUDA
    gBuildStats.deviceAllocatedBytes += hostBVH->GetAllocatedSize();
#endif
  }

#ifndef VECCORE_CUDA
  gBuildStats.deviceInitElapsed = ElapsedSeconds(deviceStart);
#endif
  return ptr;
#else
  VECGEOM_LOG(error) << "Cannot initialize BVH device: CUDA is not configured";
  return nullptr;
#endif
}

cuda::BVH<BVHManager::Real_t> const *BVHManager::GetDeviceBVH()
{
#ifdef VECGEOM_CUDA_INTERFACE
  return cuda::GetDeviceBVHBuffer<Real_t>();
#else
  return nullptr;
#endif
}

} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom
