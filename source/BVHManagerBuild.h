//===-- source/BVHManagerBuild.h ---------------------------------*- C++ -*-===//
//
/// @file BVHManagerBuild.h
/// @brief Private host transaction for building logical-volume BVHs.
//
//===----------------------------------------------------------------------===//

#ifndef VECGEOM_SOURCE_BVHMANAGERBUILD_H_
#define VECGEOM_SOURCE_BVHMANAGERBUILD_H_

#include "BVHSubdivisionRecipe.h"
#include "VecGeom/management/BVHManager.h"

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {
namespace bvhbuild {

#ifdef VECGEOM_BVH_SINGLE
using Real_t = float;
#else
using Real_t = double;
#endif

using OwnerTable       = std::vector<std::unique_ptr<BVH<Real_t>>>;
using SplitDecisionMap = std::unordered_map<LogicalVolume const *, std::vector<bvhrecipe::Daughter>>;

/// Unpublished products of one complete host BVH build.
///
/// Ownership stays local to this result until BVHManager publishes it. A build
/// failure therefore cannot expose a partially replaced hierarchy.
struct Result {
  OwnerTable bvhs;
  SplitDecisionMap splitDecisions;
  BVHBuildStatistics statistics;
};

/// Build all host BVHs without changing BVHManager's published state.
///
/// The transaction snapshots baseline daughter AABBs, applies matching
/// persisted decisions or live subdivision, evaluates the Distance and Safety
/// cost gates, and constructs independently owned BVHs. Executor callbacks are
/// synchronous; exceptions propagate after all built-in worker threads join.
///
/// @param logicalVolumes Logical volumes to process in stable geometry order.
/// @param subdivisionConfig Effective subdivision and cost-gate configuration.
/// @param recipe Optional one-build persisted-decision input, consumed by this call.
/// @param externalExecutor Optional non-owned framework executor.
/// @param buildThreadCount Built-in executor thread cap or BVHManager::kCPUCount.
/// @return Complete unpublished BVHs, retained decisions, and build statistics.
Result BuildHostBVHs(std::vector<LogicalVolume const *> const &logicalVolumes,
                     AABBSubdividerConfig const &subdivisionConfig, std::unique_ptr<bvhrecipe::Recipe> recipe,
                     BVHBuildExecutor *externalExecutor, unsigned buildThreadCount);

/// Materialize a geometry-checked persisted recipe from a successful build.
///
/// The function recomputes current geometry identities and verifies that every
/// mother with daughters still has a built BVH. Only accepted axis/M decisions
/// are serialized; slab coordinates are always rebuilt from the current solids.
///
/// @param world World volume associated with the successful build.
/// @param logicalVolumes Logical volumes captured by that build.
/// @param splitDecisions Accepted daughter split decisions retained by the build.
/// @param bvhs Owned BVHs produced by the build.
/// @param[out] recipe Complete recipe, replaced only on success.
/// @param[out] error Validation diagnostic, cleared on success.
/// @return True when the current build can be represented as a complete recipe.
bool CreateSubdivisionRecipe(VPlacedVolume const *world, std::vector<LogicalVolume const *> const &logicalVolumes,
                             SplitDecisionMap const &splitDecisions, OwnerTable const &bvhs, bvhrecipe::Recipe &recipe,
                             std::string &error);

} // namespace bvhbuild
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom

#endif // VECGEOM_SOURCE_BVHMANAGERBUILD_H_
