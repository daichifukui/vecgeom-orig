#ifndef VECGEOM_TEST_GDML_BVHNAVIGATIONBENCHMARK_H_
#define VECGEOM_TEST_GDML_BVHNAVIGATIONBENCHMARK_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/navigation/BVHNavigator.h"
#include "VecGeom/navigation/NavigationState.h"

namespace bvhnavbench {

/** Transport workflow selected for reference generation and replay. */
enum class TransportMode : unsigned char { Navigation, Physics };

/** Observable result and control-flow counters for one transport iteration. */
struct NavigationStepResult {
  vecgeom::Precision safety = 0.;
  vecgeom::Precision step   = 0.;
  vecgeom::Precision normal[3]{0., 0., 0.};
  vecgeom::Precision normalDotDir = 0.;
  int boundary                    = 0;
  int outside                     = 0;
  int normalValid                 = 0;
  int distanceCalled              = 0;
  int directionChanged            = 0;
  int forcedBoundary              = 0;
};

/** Flattened full-reference step consumed by CUDA replay kernels. */
struct GpuStepData {
  vecgeom::Precision point[3];
  vecgeom::Precision direction[3];
  vecgeom::Precision scatteredDirection[3];
  vecgeom::Precision limit;
  vecgeom::Precision safetyLimit;
  vecgeom::Precision refSafety;
  vecgeom::Precision refLimitedSafety;
  vecgeom::Precision refStep;
  vecgeom::Precision refNormal[3];
  vecgeom::Precision refNormalDotDir;
  int refBoundary;
  int refOutside;
  int refNormalValid;
  int refDistanceCalled;
  int refDirectionChanged;
  int refForcedBoundary;
  int nextZeroStepIndex = -1;
};

/** Contiguous range of flattened steps belonging to one reference track. */
struct GpuTrackRange {
  int firstStep;
  int stepCount;
};

/** Correctness, workload, and timing measurements returned by CUDA replay. */
struct GpuBenchmarkResult {
  int tracks                     = 0;
  int steps                      = 0;
  int repeats                    = 0;
  int transportMismatches        = 0;
  int normalMismatches           = 0;
  int safetyMismatches           = 0;
  int distanceMismatches         = 0;
  int safetyCalls                = 0;
  int safetyLimitSatisfied       = 0;
  int safetyWithinLimit          = 0;
  int safetyChanges              = 0;
  int lowerSafety                = 0;
  int higherSafety               = 0;
  int physicsSafetyPruned        = 0;
  int physicsDistanceCalls       = 0;
  int physicsSafetyDistanceCalls = 0;
  int boundaryInputDistanceCalls = 0;
  int distanceBenchmarkCalls     = 0;
  int physicsScatters            = 0;
  int forcedBoundarySteps        = 0;
  int boundarySteps              = 0;

  int firstTransportMismatchTrack = -1;
  int firstTransportMismatchStep  = -1;
  int firstTransportMismatchIndex = -1;
  int firstNormalMismatchTrack    = -1;
  int firstNormalMismatchStep     = -1;
  int firstNormalMismatchIndex    = -1;
  int firstSafetyMismatchIndex    = -1;
  int firstDistanceMismatchIndex  = -1;

  double transportElapsed     = 0.;
  double safetyElapsed        = 0.;
  double distanceElapsed      = 0.;
  double inputTransferElapsed = 0.;
  double validationElapsed    = 0.;
  double cleanupElapsed       = 0.;
  double totalElapsed         = 0.;

  double transportNsPerStep = 0.;
  double safetyNsPerCall    = 0.;
  double distanceNsPerCall  = 0.;
  double safetyMeanLimit    = 0.;
  double safetyMaxLimit     = 0.;

  double transportChecksum = 0.;
  double safetyChecksum    = 0.;
  double distanceChecksum  = 0.;
};

/** Compute the global boundary normal selected by the before/after states. */
VECCORE_ATT_HOST_DEVICE
inline bool ComputeBoundaryNormal(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                  vecgeom::Vector3D<vecgeom::Precision> const &direction,
                                  vecgeom::NavigationState const &before, vecgeom::NavigationState const &after,
                                  vecgeom::Precision normalOut[3], vecgeom::Precision &normalDotDir)
{
  auto const &normalState = (after.IsOutside() || before.IsDescendent(after.GetState())) ? before : after;
  if (normalState.IsOutside() || normalState.Top() == nullptr) return false;

  vecgeom::Transformation3D matrix;
  normalState.TopMatrix(matrix);
  vecgeom::Vector3D<vecgeom::Precision> localNormal;
  bool const valid = normalState.Top()->GetUnplacedVolume()->Normal(matrix.Transform(point), localNormal);
  if (!valid) return false;

  auto normal = matrix.InverseTransformDirection(localNormal);
  normal.Normalize();
  normalOut[0] = normal[0];
  normalOut[1] = normal[1];
  normalOut[2] = normal[2];
  normalDotDir = normal.Dot(direction);
  return true;
}

/** Call limited navigator Safety, returning zero without dispatch for boundary states. */
template <typename Navigator>
VECCORE_ATT_HOST_DEVICE inline vecgeom::Precision BenchmarkSafety(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                                                  vecgeom::NavigationState const &state,
                                                                  vecgeom::Precision stepLimit)
{
  if (state.IsOnBoundary()) return vecgeom::Precision(0.);
  return Navigator::ComputeSafety(point, state, stepLimit);
}

/** Static adapter exposing a BVH navigator to the shared transport routines. */
template <typename Navigator>
struct BVHTransportAdapter {
  VECCORE_ATT_HOST_DEVICE
  static vecgeom::Precision ComputeSafety(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                          vecgeom::NavigationState const &state, vecgeom::Precision stepLimit)
  {
    return BenchmarkSafety<Navigator>(point, state, stepLimit);
  }

  VECCORE_ATT_HOST_DEVICE
  static vecgeom::Precision ComputeStepAndStates(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                                 vecgeom::Vector3D<vecgeom::Precision> const &direction,
                                                 vecgeom::Precision stepLimit, vecgeom::NavigationState const &state,
                                                 vecgeom::NavigationState &boundaryState,
                                                 vecgeom::NavigationState &relocatedState)
  {
    auto const step = Navigator::ComputeStepAndNextVolume(point, direction, stepLimit, state, boundaryState);
    boundaryState.CopyTo(&relocatedState);
    if (boundaryState.IsOnBoundary()) {
      auto const boundaryPoint = point + step * direction;
      Navigator::RelocateToNextVolume(boundaryPoint, direction, relocatedState);
    }
    return step;
  }
};

/**
 * @brief Execute the original broad navigation workload for one iteration.
 *
 * @tparam NavigatorAdapter static navigator interface used by the benchmark
 * @param point global input point
 * @param direction normalized global input direction
 * @param stepLimit maximum transport distance
 * @param state input navigation state
 * @param checkNormal whether to evaluate the normal after a boundary hit
 * @param result navigation observables written by this call
 * @param relocatedState output state after relocation
 * @param boundaryState optional output state before relocation
 */
template <typename NavigatorAdapter>
VECCORE_ATT_HOST_DEVICE inline void AdvanceTransportStep(
    vecgeom::Vector3D<vecgeom::Precision> const &point, vecgeom::Vector3D<vecgeom::Precision> const &direction,
    vecgeom::Precision stepLimit, vecgeom::NavigationState const &state, bool checkNormal, NavigationStepResult &result,
    vecgeom::NavigationState &relocatedState, vecgeom::NavigationState *boundaryState = nullptr)
{
  result = NavigationStepResult{};
  vecgeom::NavigationState localBoundaryState;
  auto &nextState = boundaryState ? *boundaryState : localBoundaryState;
  result.safety   = NavigatorAdapter::ComputeSafety(point, state, stepLimit);
  result.step = NavigatorAdapter::ComputeStepAndStates(point, direction, stepLimit, state, nextState, relocatedState);
  result.distanceCalled = 1;
  result.boundary       = nextState.IsOnBoundary();

  if (result.boundary && checkNormal) {
    auto const boundaryPoint = point + result.step * direction;
    result.normalValid =
        ComputeBoundaryNormal(boundaryPoint, direction, state, relocatedState, result.normal, result.normalDotDir);
  }
  result.outside = relocatedState.IsOutside();
}

/**
 * @brief Execute one Safety-driven free-flight iteration.
 *
 * Safety is queried with the physics step as its limit. A conservative Safety
 * reaching that limit proves that no boundary can be crossed, so distance is
 * skipped and the supplied scattered direction is selected. Otherwise the
 * navigator computes and relocates a boundary step; non-boundary distance
 * results also scatter. Safety is never called for an on-boundary state.
 *
 * @tparam NavigatorAdapter static navigator interface used by the benchmark
 * @param point global input point
 * @param direction normalized global input direction
 * @param scatteredDirection deterministic normalized direction for a free flight
 * @param physicsStep sampled interaction distance and navigation-call limit
 * @param forceBoundary bypass Safety and propagate to the next geometry boundary
 * @param state input navigation state
 * @param checkNormal whether to evaluate the normal after a boundary hit
 * @param result navigation observables and branch decisions written by this call
 * @param relocatedState output state after relocation or unchanged free flight
 * @param nextDirection output direction selected for the next iteration
 * @param boundaryState optional output state before relocation
 */
template <typename NavigatorAdapter>
VECCORE_ATT_HOST_DEVICE inline void AdvancePhysicsTransportStep(
    vecgeom::Vector3D<vecgeom::Precision> const &point, vecgeom::Vector3D<vecgeom::Precision> const &direction,
    vecgeom::Vector3D<vecgeom::Precision> const &scatteredDirection, vecgeom::Precision physicsStep, bool forceBoundary,
    vecgeom::NavigationState const &state, bool checkNormal, NavigationStepResult &result,
    vecgeom::NavigationState &relocatedState, vecgeom::Vector3D<vecgeom::Precision> &nextDirection,
    vecgeom::NavigationState *boundaryState = nullptr)
{
  result = NavigationStepResult{};
  vecgeom::NavigationState localBoundaryState;
  auto &nextState       = boundaryState ? *boundaryState : localBoundaryState;
  result.forcedBoundary = forceBoundary;

  bool const inputBoundary = state.IsOnBoundary();
  if (!forceBoundary && !inputBoundary) result.safety = NavigatorAdapter::ComputeSafety(point, state, physicsStep);
  if (!forceBoundary && !inputBoundary && result.safety >= physicsStep) {
    state.CopyTo(&nextState);
    state.CopyTo(&relocatedState);
    result.step             = physicsStep;
    result.outside          = relocatedState.IsOutside();
    result.directionChanged = 1;
    nextDirection           = scatteredDirection;
    return;
  }

  auto const navigationLimit = forceBoundary ? vecgeom::kInfLength : physicsStep;
  result.step =
      NavigatorAdapter::ComputeStepAndStates(point, direction, navigationLimit, state, nextState, relocatedState);
  result.distanceCalled = 1;
  result.boundary       = nextState.IsOnBoundary();
  result.outside        = relocatedState.IsOutside();
  if (!result.boundary) {
    // A finite geometry should produce a boundary for an unlimited query. Keep
    // the track usable if a navigator instead reports no boundary.
    if (forceBoundary) result.step = physicsStep;
    result.directionChanged = 1;
    nextDirection           = scatteredDirection;
  } else {
    nextDirection = direction;
    if (checkNormal) {
      auto const boundaryPoint = point + result.step * direction;
      result.normalValid =
          ComputeBoundaryNormal(boundaryPoint, direction, state, relocatedState, result.normal, result.normalDotDir);
    }
  }
}

/** BVH-specific wrapper for the shared navigation workload. */
VECCORE_ATT_HOST_DEVICE
inline void AdvanceBVHTransportStep(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                    vecgeom::Vector3D<vecgeom::Precision> const &direction,
                                    vecgeom::Precision stepLimit, vecgeom::NavigationState const &state,
                                    bool checkNormal, NavigationStepResult &result,
                                    vecgeom::NavigationState &relocatedState,
                                    vecgeom::NavigationState *boundaryState = nullptr)
{
  AdvanceTransportStep<BVHTransportAdapter<vecgeom::BVHNavigator>>(point, direction, stepLimit, state, checkNormal,
                                                                   result, relocatedState, boundaryState);
}

/** BVH-specific wrapper for the shared physics workload. */
VECCORE_ATT_HOST_DEVICE
inline void AdvanceBVHPhysicsTransportStep(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                           vecgeom::Vector3D<vecgeom::Precision> const &direction,
                                           vecgeom::Vector3D<vecgeom::Precision> const &scatteredDirection,
                                           vecgeom::Precision physicsStep, bool forceBoundary,
                                           vecgeom::NavigationState const &state, bool checkNormal,
                                           NavigationStepResult &result, vecgeom::NavigationState &relocatedState,
                                           vecgeom::Vector3D<vecgeom::Precision> &nextDirection,
                                           vecgeom::NavigationState *boundaryState = nullptr)
{
  AdvancePhysicsTransportStep<BVHTransportAdapter<vecgeom::BVHNavigator>>(
      point, direction, scatteredDirection, physicsStep, forceBoundary, state, checkNormal, result, relocatedState,
      nextDirection, boundaryState);
}

#if defined(VECGEOM_CUDA_INTERFACE) || defined(VECCORE_CUDA)
int RunBVHNavigationBenchmarkOnGpu(GpuStepData const *steps, void const *initialStates, void const *inputStates,
                                   void const *nextStates, void const *outStates, GpuTrackRange const *trackRanges,
                                   int nTracks, int nSteps, int repeat, double absTol, double relTol, double normalTol,
                                   bool strictSafety, bool checkNormal, TransportMode transportMode, bool useIndexedBVH,
                                   GpuBenchmarkResult &result);
int RunBVHNavigationSingleStepStageOnGpu(GpuStepData const *step, void const *inputState, int stage, bool checkNormal,
                                         bool useIndexedBVH, double &checksum);
int RunBVHNavigationSingleStepDebugOnGpu(GpuStepData const *step, void const *inputState, bool checkNormal,
                                         TransportMode transportMode, bool useIndexedBVH, NavigationStepResult &result,
                                         void *boundaryState, void *relocatedState);
#endif

} // namespace bvhnavbench

#endif // VECGEOM_TEST_GDML_BVHNAVIGATIONBENCHMARK_H_
