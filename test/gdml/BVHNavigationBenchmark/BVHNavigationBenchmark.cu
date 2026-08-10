#include "BVHNavigationBenchmark.h"

#include "VecGeom/backend/cuda/Backend.h"
#include "VecGeom/backend/cuda/Interface.h"
#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/navigation/NavigationState.h"

#include <vector>

namespace bvhnavbench {
namespace {

using vecgeom::NavigationState;
using vecgeom::Precision;
using vecgeom::Vector3D;

VECCORE_ATT_DEVICE
double AbsValue(double value) { return value < 0. ? -value : value; }

VECCORE_ATT_DEVICE
bool CloseValue(double a, double b, double absTol, double relTol)
{
  double scale = 1.;
  if (AbsValue(a) > scale) scale = AbsValue(a);
  if (AbsValue(b) > scale) scale = AbsValue(b);
  return AbsValue(a - b) <= absTol + relTol * scale;
}

VECCORE_ATT_DEVICE
double EffectiveSafety(double value) { return value > 0. ? value : 0.; }

VECCORE_ATT_DEVICE
bool SamePath(NavigationState const &a, NavigationState const &b)
{
  if (a.IsOutside() || b.IsOutside()) return a.IsOutside() == b.IsOutside();
  return a.HasSamePathAsOther(b);
}

VECCORE_ATT_DEVICE
bool SameInputState(NavigationState const &a, NavigationState const &b)
{
  return SamePath(a, b) && a.IsOnBoundary() == b.IsOnBoundary();
}

VECCORE_ATT_DEVICE
bool IsZeroStep(Precision step) { return AbsValue(step) < 10000. * vecgeom::kToleranceStrict<Precision>; }

VECCORE_ATT_DEVICE
Vector3D<Precision> Point(GpuStepData const &step) { return {step.point[0], step.point[1], step.point[2]}; }

VECCORE_ATT_DEVICE
Vector3D<Precision> Direction(GpuStepData const &step)
{
  return {step.direction[0], step.direction[1], step.direction[2]};
}

VECCORE_ATT_DEVICE
Vector3D<Precision> ScatteredDirection(GpuStepData const &step)
{
  return {step.scatteredDirection[0], step.scatteredDirection[1], step.scatteredDirection[2]};
}

template <typename Navigator>
VECCORE_ATT_DEVICE void AdvanceSelectedTransportStep(GpuStepData const &stepData, TransportMode transportMode,
                                                     NavigationState const &state, bool checkNormal,
                                                     NavigationStepResult &result, NavigationState &relocatedState,
                                                     NavigationState *boundaryState = nullptr)
{
  auto const point = Point(stepData);
  auto const dir   = Direction(stepData);
  if (transportMode == TransportMode::Physics) {
    Vector3D<Precision> nextDirection;
    AdvancePhysicsTransportStep<BVHTransportAdapter<Navigator>>(
        point, dir, ScatteredDirection(stepData), stepData.limit, stepData.refForcedBoundary != 0, state, checkNormal,
        result, relocatedState, nextDirection, boundaryState);
    return;
  }
  AdvanceTransportStep<BVHTransportAdapter<Navigator>>(point, dir, stepData.limit, state, checkNormal, result,
                                                       relocatedState, boundaryState);
}

VECCORE_ATT_DEVICE
bool SafetyMatches(GpuStepData const &expected, Precision actual, double absTol, double relTol, bool strictSafety)
{
  return strictSafety ? CloseValue(actual, expected.refSafety, absTol, relTol) : actual == actual;
}

VECCORE_ATT_DEVICE
bool LimitedSafetyMatches(GpuStepData const &expected, Precision actual, double absTol, double relTol,
                          bool strictSafety)
{
  if (!strictSafety) return actual == actual;
  double const limit = expected.safetyLimit;
  return CloseValue(vecgeom::Min(EffectiveSafety(actual), limit),
                    vecgeom::Min(EffectiveSafety(expected.refLimitedSafety), limit), absTol, relTol);
}

VECCORE_ATT_DEVICE
bool SafetyWithinBoundaryDistance(Precision safetyValue, Precision stepValue, bool boundary, double absTol,
                                  double relTol)
{
  if (safetyValue != safetyValue) return false;
  if (!boundary) return true;
  double const safety = EffectiveSafety(safetyValue);
  double const step   = EffectiveSafety(stepValue);
  double scale        = 1.;
  if (safety > scale) scale = safety;
  if (step > scale) scale = step;
  return safety <= step + absTol + relTol * scale;
}

VECCORE_ATT_DEVICE
bool SafetyWithinBoundaryDistance(NavigationStepResult const &actual, double absTol, double relTol)
{
  return SafetyWithinBoundaryDistance(actual.safety, actual.step, actual.boundary != 0, absTol, relTol);
}

VECCORE_ATT_DEVICE
int LimitedSafetyChange(GpuStepData const &expected, Precision actual, double absTol, double relTol)
{
  double const limit             = expected.safetyLimit;
  double const actualEffective   = vecgeom::Min(EffectiveSafety(actual), limit);
  double const expectedEffective = vecgeom::Min(EffectiveSafety(expected.refLimitedSafety), limit);
  if (CloseValue(actualEffective, expectedEffective, absTol, relTol)) return 0;
  return actualEffective < expectedEffective ? -1 : 1;
}

VECCORE_ATT_DEVICE
bool TransportSafetyMatches(GpuStepData const &expected, NavigationStepResult const &actual, double absTol,
                            double relTol, bool strictSafety, TransportMode transportMode)
{
  if (transportMode == TransportMode::Physics) {
    if (!strictSafety) return true;
    return LimitedSafetyMatches(expected, actual.safety, absTol, relTol, strictSafety);
  }
  return SafetyMatches(expected, actual.safety, absTol, relTol, strictSafety);
}

VECCORE_ATT_DEVICE
int CompareStepResult(GpuStepData const &expected, NavigationStepResult const &actual, double absTol, double relTol,
                      double normalTol, bool strictSafety, bool checkNormal, TransportMode transportMode,
                      int &normalMismatch)
{
  int mismatch = 0;
  if (!TransportSafetyMatches(expected, actual, absTol, relTol, strictSafety, transportMode)) mismatch = 1;
  if (!SafetyWithinBoundaryDistance(actual, absTol, relTol)) mismatch = 1;
  if (!CloseValue(actual.step, expected.refStep, absTol, relTol)) mismatch = 1;
  if (actual.boundary != expected.refBoundary) mismatch = 1;
  if (actual.outside != expected.refOutside) mismatch = 1;

  if (checkNormal && expected.refBoundary) {
    if (actual.normalValid != expected.refNormalValid) {
      mismatch       = 1;
      normalMismatch = 1;
    } else if (expected.refNormalValid) {
      double maxDelta = AbsValue(actual.normal[0] - expected.refNormal[0]);
      if (AbsValue(actual.normal[1] - expected.refNormal[1]) > maxDelta)
        maxDelta = AbsValue(actual.normal[1] - expected.refNormal[1]);
      if (AbsValue(actual.normal[2] - expected.refNormal[2]) > maxDelta)
        maxDelta = AbsValue(actual.normal[2] - expected.refNormal[2]);
      if (AbsValue(actual.normalDotDir - expected.refNormalDotDir) > maxDelta)
        maxDelta = AbsValue(actual.normalDotDir - expected.refNormalDotDir);
      if (maxDelta > normalTol) {
        mismatch       = 1;
        normalMismatch = 1;
      }
    }
  }
  return mismatch;
}

VECCORE_ATT_DEVICE
bool StepScalarsMatch(GpuStepData const &expected, NavigationStepResult const &actual, double absTol, double relTol,
                      bool strictSafety, TransportMode transportMode)
{
  return TransportSafetyMatches(expected, actual, absTol, relTol, strictSafety, transportMode) &&
         SafetyWithinBoundaryDistance(actual, absTol, relTol) &&
         CloseValue(actual.step, expected.refStep, absTol, relTol) && actual.boundary == expected.refBoundary &&
         actual.outside == expected.refOutside;
}

template <typename Navigator>
__global__ void TransportReplayKernel(GpuStepData const *steps, NavigationState const *initialStates,
                                      NavigationState const *inputStates, NavigationState const *nextStates,
                                      NavigationState const *outStates, GpuTrackRange const *trackRanges, int nTracks,
                                      int repeat, double absTol, double relTol, double normalTol, bool strictSafety,
                                      bool checkNormal, TransportMode transportMode, bool validate, int *mismatches,
                                      int *normalMismatches, int *firstMismatchSteps, int *firstNormalMismatchSteps,
                                      int *workflowCounters, double *checksums)
{
  for (int track = blockIdx.x * blockDim.x + threadIdx.x; track < nTracks; track += blockDim.x * gridDim.x) {
    double checksum                = 0.;
    int mismatch                   = 0;
    int normalMismatch             = 0;
    int firstMismatchStep          = -1;
    int firstNormalMismatchStep    = -1;
    int safetyPrunedSteps          = 0;
    int distanceCalls              = 0;
    int safetyDistanceCalls        = 0;
    int boundaryInputDistanceCalls = 0;
    int scatters                   = 0;
    int boundarySteps              = 0;
    int forcedBoundarySteps        = 0;
    auto const range               = trackRanges[track];
    auto const firstStep           = range.firstStep;

    for (int r = 0; r < repeat; ++r) {
      NavigationState state = initialStates[track];
      for (int localStep = 0; localStep < range.stepCount; ++localStep) {
        int const stepIndex = firstStep + localStep;
        auto const stepData = steps[stepIndex];
        if (!SameInputState(state, inputStates[stepIndex])) {
          NavigationState alignBoundaryState;
          NavigationState alignRelocatedState;
          NavigationStepResult alignResult;
          AdvanceSelectedTransportStep<Navigator>(stepData, transportMode, state, checkNormal, alignResult,
                                                  alignRelocatedState, &alignBoundaryState);
          if (IsZeroStep(alignResult.step) && SameInputState(alignRelocatedState, inputStates[stepIndex])) {
            state = alignRelocatedState;
          }
        }

        NavigationState boundaryState;
        NavigationState relocatedState;
        NavigationStepResult result;
        AdvanceSelectedTransportStep<Navigator>(stepData, transportMode, state, checkNormal, result, relocatedState,
                                                &boundaryState);

        checksum += result.step + result.safety + (relocatedState.IsOutside() ? 0 : relocatedState.GetCurrentLevel());

        bool const scalarMatch = StepScalarsMatch(stepData, result, absTol, relTol, strictSafety, transportMode);
        bool const currentPathsMatch =
            SamePath(boundaryState, nextStates[stepIndex]) && SamePath(relocatedState, outStates[stepIndex]);

        int alignedLocalStep       = localStep;
        bool skipsReferenceZero    = false;
        int const zeroStepIndex    = stepData.nextZeroStepIndex;
        int const zeroStepRelative = zeroStepIndex - firstStep;
        if (!currentPathsMatch && zeroStepIndex >= 0 && zeroStepRelative > localStep &&
            zeroStepRelative < range.stepCount && scalarMatch) {
          skipsReferenceZero = SamePath(relocatedState, outStates[zeroStepIndex]) ||
                               SamePath(relocatedState, nextStates[zeroStepIndex]) ||
                               SamePath(boundaryState, outStates[zeroStepIndex]) ||
                               SamePath(boundaryState, nextStates[zeroStepIndex]);
          if (skipsReferenceZero) alignedLocalStep = zeroStepRelative;
        }

        if (validate && r == 0) {
          if (result.distanceCalled) {
            ++distanceCalls;
            if (transportMode == TransportMode::Physics) {
              if (result.forcedBoundary)
                ++forcedBoundarySteps;
              else if (inputStates[stepIndex].IsOnBoundary())
                ++boundaryInputDistanceCalls;
              else
                ++safetyDistanceCalls;
            }
          } else {
            ++safetyPrunedSteps;
          }
          if (result.directionChanged) ++scatters;
          if (result.boundary) ++boundarySteps;

          int stepMismatch       = 0;
          int stepNormalMismatch = 0;
          if (!SameInputState(state, inputStates[stepIndex])) stepMismatch = 1;
          if (skipsReferenceZero) {
            if (!scalarMatch) stepMismatch = 1;
          } else {
            if (!currentPathsMatch) stepMismatch = 1;
            if (CompareStepResult(stepData, result, absTol, relTol, normalTol, strictSafety, checkNormal, transportMode,
                                  stepNormalMismatch)) {
              stepMismatch = 1;
            }
          }
          if (stepMismatch) {
            mismatch = 1;
            if (firstMismatchStep < 0) firstMismatchStep = localStep;
          }
          if (stepNormalMismatch) {
            normalMismatch = 1;
            if (firstNormalMismatchStep < 0) firstNormalMismatchStep = localStep;
          }
        }

        state     = relocatedState;
        localStep = alignedLocalStep;
      }
    }

    checksums[track] = checksum;
    if (validate) {
      mismatches[track]               = mismatch;
      normalMismatches[track]         = normalMismatch;
      firstMismatchSteps[track]       = firstMismatchStep;
      firstNormalMismatchSteps[track] = firstNormalMismatchStep;
      atomicAdd(&workflowCounters[0], safetyPrunedSteps);
      atomicAdd(&workflowCounters[1], distanceCalls);
      atomicAdd(&workflowCounters[2], scatters);
      atomicAdd(&workflowCounters[3], boundarySteps);
      atomicAdd(&workflowCounters[4], forcedBoundarySteps);
      atomicAdd(&workflowCounters[5], safetyDistanceCalls);
      atomicAdd(&workflowCounters[6], boundaryInputDistanceCalls);
    }
  }
}

template <typename Navigator>
__global__ void SafetyCallKernel(GpuStepData const *steps, NavigationState const *inputStates, int nSteps, int repeat,
                                 double absTol, double relTol, bool strictSafety, bool compareSafety, bool validate,
                                 int *mismatches, int *safetyChanges, int *limitSatisfied, double *checksums)
{
  for (int stepIndex = blockIdx.x * blockDim.x + threadIdx.x; stepIndex < nSteps; stepIndex += blockDim.x * gridDim.x) {
    auto const stepData = steps[stepIndex];
    double checksum     = 0.;
    int mismatch        = 0;
    for (int r = 0; r < repeat; ++r) {
      auto const safety = BenchmarkSafety<Navigator>(Point(stepData), inputStates[stepIndex], stepData.safetyLimit);
      checksum += safety;
      if (validate && r == 0) {
        if (compareSafety && !LimitedSafetyMatches(stepData, safety, absTol, relTol, strictSafety)) mismatch = 1;
        if (!SafetyWithinBoundaryDistance(safety, stepData.refStep, stepData.refBoundary != 0, absTol, relTol))
          mismatch = 1;
      }
      if (validate && r == 0) {
        safetyChanges[stepIndex]  = LimitedSafetyChange(stepData, safety, absTol, relTol);
        limitSatisfied[stepIndex] = EffectiveSafety(safety) >= stepData.safetyLimit ? 1 : 0;
      }
    }
    checksums[stepIndex] = checksum;
    if (validate) mismatches[stepIndex] = mismatch;
  }
}

template <typename Navigator>
__global__ void DistanceCallKernel(GpuStepData const *steps, NavigationState const *inputStates,
                                   NavigationState const *nextStates, NavigationState const *outStates, int nSteps,
                                   int repeat, double absTol, double relTol, bool validate, int *mismatches,
                                   double *checksums)
{
  for (int stepIndex = blockIdx.x * blockDim.x + threadIdx.x; stepIndex < nSteps; stepIndex += blockDim.x * gridDim.x) {
    auto const stepData = steps[stepIndex];
    double checksum     = 0.;
    int mismatch        = 0;
    for (int r = 0; r < repeat; ++r) {
      NavigationState nextState;
      auto const navigationLimit = stepData.refForcedBoundary ? vecgeom::kInfLength : stepData.limit;
      auto const step = Navigator::ComputeStepAndNextVolume(Point(stepData), Direction(stepData), navigationLimit,
                                                            inputStates[stepIndex], nextState);
      checksum += step + (nextState.IsOutside() ? 0 : nextState.GetCurrentLevel());
      if (validate && r == 0) {
        if (!CloseValue(step, stepData.refStep, absTol, relTol)) mismatch = 1;
        if (nextState.IsOnBoundary() != (stepData.refBoundary != 0)) mismatch = 1;
        bool stateMatches       = SamePath(nextState, nextStates[stepIndex]);
        int const zeroStepIndex = stepData.nextZeroStepIndex;
        if (!stateMatches && zeroStepIndex >= 0 && zeroStepIndex < nSteps) {
          stateMatches =
              SamePath(nextState, nextStates[zeroStepIndex]) || SamePath(nextState, outStates[zeroStepIndex]);
        }
        if (!stateMatches) mismatch = 1;
      }
    }
    checksums[stepIndex] = checksum;
    if (validate) mismatches[stepIndex] = mismatch;
  }
}

template <typename Navigator>
__global__ void SingleStepStageKernel(GpuStepData const *step, NavigationState const *inputState, int stage,
                                      bool checkNormal, double *checksum)
{
  auto const stepData = step[0];
  auto const point    = Point(stepData);
  auto const dir      = Direction(stepData);

  if (stage == 0) {
    checksum[0] = BenchmarkSafety<Navigator>(point, inputState[0], stepData.limit);
    return;
  }

  if (stage == 5) {
    checksum[0] =
        stepData.safetyLimit >= 0. ? BenchmarkSafety<Navigator>(point, inputState[0], stepData.safetyLimit) : 0.;
    return;
  }

  vecgeom::Transformation3D matrix;
  inputState[0].TopMatrix(matrix);
  auto const localpoint = matrix.Transform(point);
  auto const localdir   = matrix.TransformDirection(dir);
  auto const *pvol      = inputState[0].Top();

  if (stage == 1) {
    checksum[0] = pvol->DistanceToOut(localpoint, localdir, stepData.limit);
    return;
  }

  if (stage == 2) {
    auto distance = pvol->DistanceToOut(localpoint, localdir, stepData.limit);
    if (distance == vecgeom::kInfLength) distance = 0.;
    distance          = vecgeom::Min(distance, stepData.limit);
    long hitcandidate = -1;
    if (distance >= vecgeom::kTolerance && pvol->GetDaughters().size() > 0) {
      hitcandidate =
          Navigator::TestCheckDaughterIntersections(pvol->GetLogicalVolume()->id(), localpoint, localdir, distance);
    }
    checksum[0] = distance + hitcandidate;
    return;
  }

  if (stage >= 10) {
    int const prim = stage - 10;
    if (prim < 0 || prim >= static_cast<int>(pvol->GetDaughters().size())) {
      checksum[0] = -2.;
      return;
    }
    checksum[0] =
        Navigator::CandidateDistanceToIn(pvol->GetLogicalVolume()->id(), prim, localpoint, localdir, stepData.limit);
    return;
  }

  NavigationState nextState;
  if (stage == 3) {
    auto const distance = Navigator::ComputeStepAndNextVolume(point, dir, stepData.limit, inputState[0], nextState);
    checksum[0]         = distance + (nextState.IsOutside() ? 0. : nextState.GetCurrentLevel());
    return;
  }

  NavigationState boundaryState;
  NavigationStepResult result;
  AdvanceTransportStep<BVHTransportAdapter<Navigator>>(point, dir, stepData.limit, inputState[0], checkNormal, result,
                                                       nextState, &boundaryState);
  checksum[0] = result.step + result.safety + (nextState.IsOutside() ? 0. : nextState.GetCurrentLevel());
}

template <typename Navigator>
__global__ void SingleStepDebugKernel(GpuStepData const *step, NavigationState const *inputState, bool checkNormal,
                                      TransportMode transportMode, NavigationStepResult *result,
                                      NavigationState *boundaryState, NavigationState *relocatedState)
{
  auto const stepData = step[0];
  AdvanceSelectedTransportStep<Navigator>(stepData, transportMode, inputState[0], checkNormal, result[0],
                                          relocatedState[0], &boundaryState[0]);
}

template <typename T>
T *AllocateAndCopy(T const *hostData, int count)
{
  T *deviceData = nullptr;
  VECGEOM_DEVICE_API_CALL(Malloc(&deviceData, count * sizeof(T)));
  VECGEOM_DEVICE_API_CALL(
      Memcpy(deviceData, hostData, count * sizeof(T), VECGEOM_DEVICE_API_SYMBOL(MemcpyHostToDevice)));
  return deviceData;
}

template <typename T>
T *AllocateDevice(int count)
{
  T *deviceData = nullptr;
  VECGEOM_DEVICE_API_CALL(Malloc(&deviceData, count * sizeof(T)));
  return deviceData;
}

int SumIntDevice(int const *deviceData, int count)
{
  std::vector<int> hostData(count);
  VECGEOM_DEVICE_API_CALL(
      Memcpy(hostData.data(), deviceData, count * sizeof(int), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));
  int sum = 0;
  for (auto value : hostData)
    sum += value;
  return sum;
}

std::vector<int> CopyIntDevice(int const *deviceData, int count)
{
  std::vector<int> hostData(count);
  VECGEOM_DEVICE_API_CALL(
      Memcpy(hostData.data(), deviceData, count * sizeof(int), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));
  return hostData;
}

int FirstMismatchDevice(int const *deviceData, int count)
{
  auto hostData = CopyIntDevice(deviceData, count);
  for (int index = 0; index < count; ++index) {
    if (hostData[index] != 0) return index;
  }
  return -1;
}

double SumDoubleDevice(double const *deviceData, int count)
{
  std::vector<double> hostData(count);
  VECGEOM_DEVICE_API_CALL(
      Memcpy(hostData.data(), deviceData, count * sizeof(double), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));
  double sum = 0.;
  for (auto value : hostData)
    sum += value;
  return sum;
}

} // namespace

template <typename Navigator>
int RunBVHNavigationBenchmarkOnGpuImpl(GpuStepData const *steps, void const *initialStates, void const *inputStates,
                                       void const *nextStates, void const *outStates, GpuTrackRange const *trackRanges,
                                       int nTracks, int nSteps, int repeat, double absTol, double relTol,
                                       double normalTol, bool strictSafety, bool checkNormal,
                                       TransportMode transportMode, GpuBenchmarkResult &result)
{
  result         = GpuBenchmarkResult{};
  result.tracks  = nTracks;
  result.steps   = nSteps;
  result.repeats = repeat;
  if (nTracks <= 0 || nSteps <= 0) return 0;

  auto const *inputStatesHost = reinterpret_cast<NavigationState const *>(inputStates);
  std::vector<GpuStepData> safetySteps;
  std::vector<NavigationState> safetyStates;
  std::vector<int> safetySourceIndices;
  std::vector<GpuStepData> distanceSteps;
  std::vector<NavigationState> distanceStates;
  std::vector<NavigationState> distanceNextStates;
  std::vector<NavigationState> distanceOutStates;
  std::vector<int> distanceSourceIndices;
  safetySteps.reserve(nSteps);
  safetyStates.reserve(nSteps);
  safetySourceIndices.reserve(nSteps);
  distanceSteps.reserve(nSteps);
  distanceStates.reserve(nSteps);
  distanceNextStates.reserve(nSteps);
  distanceOutStates.reserve(nSteps);
  distanceSourceIndices.reserve(nSteps);
  auto const *nextStatesHost = reinterpret_cast<NavigationState const *>(nextStates);
  auto const *outStatesHost  = reinterpret_cast<NavigationState const *>(outStates);
  for (int stepIndex = 0; stepIndex < nSteps; ++stepIndex) {
    if (steps[stepIndex].refDistanceCalled) {
      distanceSteps.push_back(steps[stepIndex]);
      distanceStates.push_back(inputStatesHost[stepIndex]);
      distanceNextStates.push_back(nextStatesHost[stepIndex]);
      distanceOutStates.push_back(outStatesHost[stepIndex]);
      distanceSourceIndices.push_back(stepIndex);
    }
    if (inputStatesHost[stepIndex].IsOnBoundary() || steps[stepIndex].safetyLimit < 0.) continue;
    safetySteps.push_back(steps[stepIndex]);
    safetyStates.push_back(inputStatesHost[stepIndex]);
    safetySourceIndices.push_back(stepIndex);
    result.safetyMeanLimit += steps[stepIndex].safetyLimit;
    result.safetyMaxLimit = std::max(result.safetyMaxLimit, static_cast<double>(steps[stepIndex].safetyLimit));
  }
  result.safetyCalls            = static_cast<int>(safetySteps.size());
  result.distanceBenchmarkCalls = static_cast<int>(distanceSteps.size());
  if (result.safetyCalls > 0) result.safetyMeanLimit /= result.safetyCalls;

  vecgeom::Stopwatch totalTimer;
  vecgeom::Stopwatch timer;
  totalTimer.Start();

  timer.Start();
  auto *stepsD                   = AllocateAndCopy(steps, nSteps);
  auto *rangesD                  = AllocateAndCopy(trackRanges, nTracks);
  auto *initialD                 = AllocateAndCopy(reinterpret_cast<NavigationState const *>(initialStates), nTracks);
  auto *inputD                   = AllocateAndCopy(reinterpret_cast<NavigationState const *>(inputStates), nSteps);
  GpuStepData *safetyStepsD      = nullptr;
  NavigationState *safetyStatesD = nullptr;
  int *safetyChangesD            = nullptr;
  int *safetyLimitSatisfiedD     = nullptr;
  if (result.safetyCalls > 0) {
    safetyStepsD          = AllocateAndCopy(safetySteps.data(), result.safetyCalls);
    safetyStatesD         = AllocateAndCopy(safetyStates.data(), result.safetyCalls);
    safetyChangesD        = AllocateDevice<int>(result.safetyCalls);
    safetyLimitSatisfiedD = AllocateDevice<int>(result.safetyCalls);
  }
  GpuStepData *distanceStepsD          = nullptr;
  NavigationState *distanceStatesD     = nullptr;
  NavigationState *distanceNextStatesD = nullptr;
  NavigationState *distanceOutStatesD  = nullptr;
  if (result.distanceBenchmarkCalls > 0) {
    distanceStepsD      = AllocateAndCopy(distanceSteps.data(), result.distanceBenchmarkCalls);
    distanceStatesD     = AllocateAndCopy(distanceStates.data(), result.distanceBenchmarkCalls);
    distanceNextStatesD = AllocateAndCopy(distanceNextStates.data(), result.distanceBenchmarkCalls);
    distanceOutStatesD  = AllocateAndCopy(distanceOutStates.data(), result.distanceBenchmarkCalls);
  }
  auto *nextD                 = AllocateAndCopy(reinterpret_cast<NavigationState const *>(nextStates), nSteps);
  auto *outD                  = AllocateAndCopy(reinterpret_cast<NavigationState const *>(outStates), nSteps);
  auto *trackErrD             = AllocateDevice<int>(nTracks);
  auto *normalErrD            = AllocateDevice<int>(nTracks);
  auto *trackFirstD           = AllocateDevice<int>(nTracks);
  auto *normalFirstD          = AllocateDevice<int>(nTracks);
  auto *stepErrD              = AllocateDevice<int>(nSteps);
  auto *trackChecksD          = AllocateDevice<double>(nTracks);
  auto *stepChecksD           = AllocateDevice<double>(nSteps);
  int workflowCounters[7]     = {};
  auto *workflowCountersD     = AllocateAndCopy(workflowCounters, 7);
  result.inputTransferElapsed = timer.Stop();

  vecgeom::cuda::LaunchParameters trackLaunch(nTracks);
  vecgeom::cuda::LaunchParameters safetyLaunch(std::max(1, result.safetyCalls));
  vecgeom::cuda::LaunchParameters distanceLaunch(std::max(1, result.distanceBenchmarkCalls));

  timer.Start();
  TransportReplayKernel<Navigator><<<trackLaunch.grid_size, trackLaunch.block_size>>>(
      stepsD, initialD, inputD, nextD, outD, rangesD, nTracks, 1, absTol, relTol, normalTol, strictSafety, checkNormal,
      transportMode, true, trackErrD, normalErrD, trackFirstD, normalFirstD, workflowCountersD, trackChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.transportMismatches        = SumIntDevice(trackErrD, nTracks);
  result.normalMismatches           = SumIntDevice(normalErrD, nTracks);
  auto const measuredWorkflow       = CopyIntDevice(workflowCountersD, 7);
  result.physicsSafetyPruned        = measuredWorkflow[0];
  result.physicsDistanceCalls       = measuredWorkflow[1];
  result.physicsScatters            = measuredWorkflow[2];
  result.boundarySteps              = measuredWorkflow[3];
  result.forcedBoundarySteps        = measuredWorkflow[4];
  result.physicsSafetyDistanceCalls = measuredWorkflow[5];
  result.boundaryInputDistanceCalls = measuredWorkflow[6];
  auto const trackErrors            = CopyIntDevice(trackErrD, nTracks);
  auto const trackFirstSteps        = CopyIntDevice(trackFirstD, nTracks);
  for (int track = 0; track < nTracks; ++track) {
    if (trackErrors[track] == 0) continue;
    result.firstTransportMismatchTrack = track;
    result.firstTransportMismatchStep  = trackFirstSteps[track];
    result.firstTransportMismatchIndex = trackRanges[track].firstStep + trackFirstSteps[track];
    break;
  }
  auto const normalErrors     = CopyIntDevice(normalErrD, nTracks);
  auto const normalFirstSteps = CopyIntDevice(normalFirstD, nTracks);
  for (int track = 0; track < nTracks; ++track) {
    if (normalErrors[track] == 0) continue;
    result.firstNormalMismatchTrack = track;
    result.firstNormalMismatchStep  = normalFirstSteps[track];
    result.firstNormalMismatchIndex = trackRanges[track].firstStep + normalFirstSteps[track];
    break;
  }
  result.validationElapsed += timer.Stop();

  timer.Start();
  TransportReplayKernel<Navigator><<<trackLaunch.grid_size, trackLaunch.block_size>>>(
      stepsD, initialD, inputD, nextD, outD, rangesD, nTracks, repeat, absTol, relTol, normalTol, strictSafety,
      checkNormal, transportMode, false, trackErrD, normalErrD, trackFirstD, normalFirstD, workflowCountersD,
      trackChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.transportElapsed   = timer.Stop();
  result.transportChecksum  = SumDoubleDevice(trackChecksD, nTracks);
  result.transportNsPerStep = 1.e9 * result.transportElapsed / (static_cast<double>(nSteps) * repeat);

  if (result.safetyCalls > 0) {
    bool const compareSafety = strictSafety;
    timer.Start();
    SafetyCallKernel<Navigator><<<safetyLaunch.grid_size, safetyLaunch.block_size>>>(
        safetyStepsD, safetyStatesD, result.safetyCalls, 1, absTol, relTol, strictSafety, compareSafety, true, stepErrD,
        safetyChangesD, safetyLimitSatisfiedD, stepChecksD);
    VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
    result.safetyMismatches        = SumIntDevice(stepErrD, result.safetyCalls);
    auto const firstSafetyMismatch = FirstMismatchDevice(stepErrD, result.safetyCalls);
    if (firstSafetyMismatch >= 0) result.firstSafetyMismatchIndex = safetySourceIndices[firstSafetyMismatch];
    result.safetyLimitSatisfied = SumIntDevice(safetyLimitSatisfiedD, result.safetyCalls);
    result.safetyWithinLimit    = result.safetyCalls - result.safetyLimitSatisfied;
    auto const safetyChanges    = CopyIntDevice(safetyChangesD, result.safetyCalls);
    for (auto change : safetyChanges) {
      if (change == 0) continue;
      ++result.safetyChanges;
      if (change < 0)
        ++result.lowerSafety;
      else
        ++result.higherSafety;
    }
    result.validationElapsed += timer.Stop();

    timer.Start();
    SafetyCallKernel<Navigator><<<safetyLaunch.grid_size, safetyLaunch.block_size>>>(
        safetyStepsD, safetyStatesD, result.safetyCalls, repeat, absTol, relTol, strictSafety, compareSafety, false,
        stepErrD, safetyChangesD, safetyLimitSatisfiedD, stepChecksD);
    VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
    result.safetyElapsed   = timer.Stop();
    result.safetyChecksum  = SumDoubleDevice(stepChecksD, result.safetyCalls);
    result.safetyNsPerCall = 1.e9 * result.safetyElapsed / (static_cast<double>(result.safetyCalls) * repeat);
  }

  if (result.distanceBenchmarkCalls > 0) {
    timer.Start();
    DistanceCallKernel<Navigator><<<distanceLaunch.grid_size, distanceLaunch.block_size>>>(
        distanceStepsD, distanceStatesD, distanceNextStatesD, distanceOutStatesD, result.distanceBenchmarkCalls, 1,
        absTol, relTol, true, stepErrD, stepChecksD);
    VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
    result.distanceMismatches        = SumIntDevice(stepErrD, result.distanceBenchmarkCalls);
    auto const firstDistanceMismatch = FirstMismatchDevice(stepErrD, result.distanceBenchmarkCalls);
    if (firstDistanceMismatch >= 0) result.firstDistanceMismatchIndex = distanceSourceIndices[firstDistanceMismatch];
    result.validationElapsed += timer.Stop();

    timer.Start();
    DistanceCallKernel<Navigator><<<distanceLaunch.grid_size, distanceLaunch.block_size>>>(
        distanceStepsD, distanceStatesD, distanceNextStatesD, distanceOutStatesD, result.distanceBenchmarkCalls, repeat,
        absTol, relTol, false, stepErrD, stepChecksD);
    VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
    result.distanceElapsed  = timer.Stop();
    result.distanceChecksum = SumDoubleDevice(stepChecksD, result.distanceBenchmarkCalls);
    result.distanceNsPerCall =
        1.e9 * result.distanceElapsed / (static_cast<double>(result.distanceBenchmarkCalls) * repeat);
  }

  timer.Start();
  VECGEOM_DEVICE_API_CALL(Free(stepsD));
  VECGEOM_DEVICE_API_CALL(Free(rangesD));
  VECGEOM_DEVICE_API_CALL(Free(initialD));
  VECGEOM_DEVICE_API_CALL(Free(inputD));
  if (safetyStepsD) VECGEOM_DEVICE_API_CALL(Free(safetyStepsD));
  if (safetyStatesD) VECGEOM_DEVICE_API_CALL(Free(safetyStatesD));
  if (safetyChangesD) VECGEOM_DEVICE_API_CALL(Free(safetyChangesD));
  if (distanceStepsD) VECGEOM_DEVICE_API_CALL(Free(distanceStepsD));
  if (distanceStatesD) VECGEOM_DEVICE_API_CALL(Free(distanceStatesD));
  if (distanceNextStatesD) VECGEOM_DEVICE_API_CALL(Free(distanceNextStatesD));
  if (distanceOutStatesD) VECGEOM_DEVICE_API_CALL(Free(distanceOutStatesD));
  VECGEOM_DEVICE_API_CALL(Free(nextD));
  VECGEOM_DEVICE_API_CALL(Free(outD));
  VECGEOM_DEVICE_API_CALL(Free(trackErrD));
  VECGEOM_DEVICE_API_CALL(Free(normalErrD));
  VECGEOM_DEVICE_API_CALL(Free(trackFirstD));
  VECGEOM_DEVICE_API_CALL(Free(normalFirstD));
  VECGEOM_DEVICE_API_CALL(Free(stepErrD));
  if (safetyLimitSatisfiedD) VECGEOM_DEVICE_API_CALL(Free(safetyLimitSatisfiedD));
  VECGEOM_DEVICE_API_CALL(Free(trackChecksD));
  VECGEOM_DEVICE_API_CALL(Free(stepChecksD));
  VECGEOM_DEVICE_API_CALL(Free(workflowCountersD));
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.cleanupElapsed = timer.Stop();
  result.totalElapsed   = totalTimer.Stop();

  return result.transportMismatches + result.normalMismatches + result.safetyMismatches + result.distanceMismatches;
}

template <typename Navigator>
int RunBVHNavigationSingleStepStageOnGpuImpl(GpuStepData const *step, void const *inputState, int stage,
                                             bool checkNormal, double &checksum)
{
  auto *stepD     = AllocateAndCopy(step, 1);
  auto *inputD    = AllocateAndCopy(reinterpret_cast<NavigationState const *>(inputState), 1);
  auto *checksumD = AllocateDevice<double>(1);

  SingleStepStageKernel<Navigator><<<1, 1>>>(stepD, inputD, stage, checkNormal, checksumD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  VECGEOM_DEVICE_API_CALL(Memcpy(&checksum, checksumD, sizeof(double), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));

  VECGEOM_DEVICE_API_CALL(Free(stepD));
  VECGEOM_DEVICE_API_CALL(Free(inputD));
  VECGEOM_DEVICE_API_CALL(Free(checksumD));
  return 0;
}

template <typename Navigator>
int RunBVHNavigationSingleStepDebugOnGpuImpl(GpuStepData const *step, void const *inputState, bool checkNormal,
                                             TransportMode transportMode, NavigationStepResult &result,
                                             void *boundaryState, void *relocatedState)
{
  auto *stepD      = AllocateAndCopy(step, 1);
  auto *inputD     = AllocateAndCopy(reinterpret_cast<NavigationState const *>(inputState), 1);
  auto *resultD    = AllocateDevice<NavigationStepResult>(1);
  auto *boundaryD  = AllocateDevice<NavigationState>(1);
  auto *relocatedD = AllocateDevice<NavigationState>(1);

  SingleStepDebugKernel<Navigator><<<1, 1>>>(stepD, inputD, checkNormal, transportMode, resultD, boundaryD, relocatedD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  VECGEOM_DEVICE_API_CALL(
      Memcpy(&result, resultD, sizeof(NavigationStepResult), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));
  VECGEOM_DEVICE_API_CALL(
      Memcpy(boundaryState, boundaryD, sizeof(NavigationState), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));
  VECGEOM_DEVICE_API_CALL(
      Memcpy(relocatedState, relocatedD, sizeof(NavigationState), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));

  VECGEOM_DEVICE_API_CALL(Free(stepD));
  VECGEOM_DEVICE_API_CALL(Free(inputD));
  VECGEOM_DEVICE_API_CALL(Free(resultD));
  VECGEOM_DEVICE_API_CALL(Free(boundaryD));
  VECGEOM_DEVICE_API_CALL(Free(relocatedD));
  return 0;
}

int RunBVHNavigationBenchmarkOnGpu(GpuStepData const *steps, void const *initialStates, void const *inputStates,
                                   void const *nextStates, void const *outStates, GpuTrackRange const *trackRanges,
                                   int nTracks, int nSteps, int repeat, double absTol, double relTol, double normalTol,
                                   bool strictSafety, bool checkNormal, TransportMode transportMode, bool useIndexedBVH,
                                   GpuBenchmarkResult &result)
{
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
  if (useIndexedBVH)
    return RunBVHNavigationBenchmarkOnGpuImpl<vecgeom::IndexedBVHNavigator>(
        steps, initialStates, inputStates, nextStates, outStates, trackRanges, nTracks, nSteps, repeat, absTol, relTol,
        normalTol, strictSafety, checkNormal, transportMode, result);
#else
  (void)useIndexedBVH;
#endif
  return RunBVHNavigationBenchmarkOnGpuImpl<vecgeom::BVHNavigator>(
      steps, initialStates, inputStates, nextStates, outStates, trackRanges, nTracks, nSteps, repeat, absTol, relTol,
      normalTol, strictSafety, checkNormal, transportMode, result);
}

int RunBVHNavigationSingleStepStageOnGpu(GpuStepData const *step, void const *inputState, int stage, bool checkNormal,
                                         bool useIndexedBVH, double &checksum)
{
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
  if (useIndexedBVH)
    return RunBVHNavigationSingleStepStageOnGpuImpl<vecgeom::IndexedBVHNavigator>(step, inputState, stage, checkNormal,
                                                                                  checksum);
#else
  (void)useIndexedBVH;
#endif
  return RunBVHNavigationSingleStepStageOnGpuImpl<vecgeom::BVHNavigator>(step, inputState, stage, checkNormal,
                                                                         checksum);
}

int RunBVHNavigationSingleStepDebugOnGpu(GpuStepData const *step, void const *inputState, bool checkNormal,
                                         TransportMode transportMode, bool useIndexedBVH, NavigationStepResult &result,
                                         void *boundaryState, void *relocatedState)
{
#ifdef VECGEOM_NAVIGATION_INDEXED_BVH
  if (useIndexedBVH)
    return RunBVHNavigationSingleStepDebugOnGpuImpl<vecgeom::IndexedBVHNavigator>(
        step, inputState, checkNormal, transportMode, result, boundaryState, relocatedState);
#else
  (void)useIndexedBVH;
#endif
  return RunBVHNavigationSingleStepDebugOnGpuImpl<vecgeom::BVHNavigator>(step, inputState, checkNormal, transportMode,
                                                                         result, boundaryState, relocatedState);
}

} // namespace bvhnavbench
