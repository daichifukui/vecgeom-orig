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
bool SafetyMatches(GpuStepData const &expected, Precision actual, double absTol, double relTol, bool strictSafety)
{
  if (strictSafety) return CloseValue(actual, expected.refSafety, absTol, relTol);

  double scale                   = 1.;
  double const actualEffective   = EffectiveSafety(actual);
  double const expectedEffective = EffectiveSafety(expected.refSafety);
  if (AbsValue(actualEffective) > scale) scale = AbsValue(actualEffective);
  if (AbsValue(expectedEffective) > scale) scale = AbsValue(expectedEffective);
  return actualEffective <= expectedEffective + absTol + relTol * scale;
}

VECCORE_ATT_DEVICE
int CompareStepResult(GpuStepData const &expected, NavigationStepResult const &actual, double absTol, double relTol,
                      double normalTol, bool strictSafety, bool checkNormal, int &normalMismatch)
{
  int mismatch = 0;
  if (!SafetyMatches(expected, actual.safety, absTol, relTol, strictSafety)) mismatch = 1;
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
                      bool strictSafety)
{
  return SafetyMatches(expected, actual.safety, absTol, relTol, strictSafety) &&
         CloseValue(actual.step, expected.refStep, absTol, relTol) && actual.boundary == expected.refBoundary &&
         actual.outside == expected.refOutside;
}

__global__ void TransportReplayKernel(GpuStepData const *steps, NavigationState const *initialStates,
                                      NavigationState const *inputStates, NavigationState const *nextStates,
                                      NavigationState const *outStates, GpuTrackRange const *trackRanges, int nTracks,
                                      int repeat, double absTol, double relTol, double normalTol, bool strictSafety,
                                      bool checkNormal, bool validate, int *mismatches, int *normalMismatches,
                                      int *firstMismatchSteps, int *firstNormalMismatchSteps, double *checksums)
{
  for (int track = blockIdx.x * blockDim.x + threadIdx.x; track < nTracks; track += blockDim.x * gridDim.x) {
    double checksum             = 0.;
    int mismatch                = 0;
    int normalMismatch          = 0;
    int firstMismatchStep       = -1;
    int firstNormalMismatchStep = -1;
    auto const range            = trackRanges[track];
    auto const firstStep        = range.firstStep;

    for (int r = 0; r < repeat; ++r) {
      NavigationState state = initialStates[track];
      for (int localStep = 0; localStep < range.stepCount; ++localStep) {
        int const stepIndex = firstStep + localStep;
        auto const stepData = steps[stepIndex];
        auto const point    = Point(stepData);
        auto const dir      = Direction(stepData);

        if (!SameInputState(state, inputStates[stepIndex])) {
          NavigationState alignBoundaryState;
          NavigationState alignRelocatedState;
          NavigationStepResult alignResult;
          AdvanceBVHTransportStep(point, dir, stepData.limit, state, checkNormal, alignResult, alignRelocatedState,
                                  &alignBoundaryState);
          if (IsZeroStep(alignResult.step) && SameInputState(alignRelocatedState, inputStates[stepIndex])) {
            state = alignRelocatedState;
          }
        }

        NavigationState boundaryState;
        NavigationState relocatedState;
        NavigationStepResult result;
        AdvanceBVHTransportStep(point, dir, stepData.limit, state, checkNormal, result, relocatedState, &boundaryState);

        checksum += result.step + result.safety + (relocatedState.IsOutside() ? 0 : relocatedState.GetCurrentLevel());

        bool const scalarMatch = StepScalarsMatch(stepData, result, absTol, relTol, strictSafety);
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
          int stepMismatch       = 0;
          int stepNormalMismatch = 0;
          if (!SameInputState(state, inputStates[stepIndex])) stepMismatch = 1;
          if (skipsReferenceZero) {
            if (!scalarMatch) stepMismatch = 1;
          } else {
            if (!currentPathsMatch) stepMismatch = 1;
            if (CompareStepResult(stepData, result, absTol, relTol, normalTol, strictSafety, checkNormal,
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
    }
  }
}

__global__ void SafetyCallKernel(GpuStepData const *steps, NavigationState const *inputStates, int nSteps, int repeat,
                                 double absTol, double relTol, bool strictSafety, bool validate, int *mismatches,
                                 double *checksums)
{
  for (int stepIndex = blockIdx.x * blockDim.x + threadIdx.x; stepIndex < nSteps; stepIndex += blockDim.x * gridDim.x) {
    auto const stepData = steps[stepIndex];
    double checksum     = 0.;
    int mismatch        = 0;
    for (int r = 0; r < repeat; ++r) {
      auto const safety = BenchmarkSafety(Point(stepData), inputStates[stepIndex], stepData.limit);
      checksum += safety;
      if (validate && r == 0 && !SafetyMatches(stepData, safety, absTol, relTol, strictSafety)) mismatch = 1;
    }
    checksums[stepIndex] = checksum;
    if (validate) mismatches[stepIndex] = mismatch;
  }
}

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
      auto const step = vecgeom::BVHNavigator::ComputeStepAndNextVolume(
          Point(stepData), Direction(stepData), stepData.limit, inputStates[stepIndex], nextState);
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

__global__ void SingleStepStageKernel(GpuStepData const *step, NavigationState const *inputState, int stage,
                                      bool checkNormal, double *checksum)
{
  auto const stepData = step[0];
  auto const point    = Point(stepData);
  auto const dir      = Direction(stepData);

  if (stage == 0) {
    checksum[0] = BenchmarkSafety(point, inputState[0], stepData.limit);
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
      auto bvh = vecgeom::BVHManager::GetBVH(pvol->GetLogicalVolume()->id());
      bvh->CheckDaughterIntersections<vecgeom::BVHNavigator, Precision>(localpoint, localdir, distance, -1,
                                                                        hitcandidate);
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
    checksum[0] = vecgeom::BVHNavigator::CandidateDistanceToIn(pvol->GetLogicalVolume()->id(), prim, localpoint,
                                                               localdir, stepData.limit);
    return;
  }

  NavigationState nextState;
  if (stage == 3) {
    auto const distance =
        vecgeom::BVHNavigator::ComputeStepAndNextVolume(point, dir, stepData.limit, inputState[0], nextState);
    checksum[0] = distance + (nextState.IsOutside() ? 0. : nextState.GetCurrentLevel());
    return;
  }

  NavigationState boundaryState;
  NavigationStepResult result;
  AdvanceBVHTransportStep(point, dir, stepData.limit, inputState[0], checkNormal, result, nextState, &boundaryState);
  checksum[0] = result.step + result.safety + (nextState.IsOutside() ? 0. : nextState.GetCurrentLevel());
}

__global__ void SingleStepDebugKernel(GpuStepData const *step, NavigationState const *inputState, bool checkNormal,
                                      NavigationStepResult *result, NavigationState *boundaryState,
                                      NavigationState *relocatedState)
{
  auto const stepData = step[0];
  AdvanceBVHTransportStep(Point(stepData), Direction(stepData), stepData.limit, inputState[0], checkNormal, result[0],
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

int RunBVHNavigationBenchmarkOnGpu(GpuStepData const *steps, void const *initialStates, void const *inputStates,
                                   void const *nextStates, void const *outStates, GpuTrackRange const *trackRanges,
                                   int nTracks, int nSteps, int repeat, double absTol, double relTol, double normalTol,
                                   bool strictSafety, bool checkNormal, GpuBenchmarkResult &result)
{
  result         = GpuBenchmarkResult{};
  result.tracks  = nTracks;
  result.steps   = nSteps;
  result.repeats = repeat;
  if (nTracks <= 0 || nSteps <= 0) return 0;

  vecgeom::Stopwatch totalTimer;
  vecgeom::Stopwatch timer;
  totalTimer.Start();

  timer.Start();
  auto *stepsD                = AllocateAndCopy(steps, nSteps);
  auto *rangesD               = AllocateAndCopy(trackRanges, nTracks);
  auto *initialD              = AllocateAndCopy(reinterpret_cast<NavigationState const *>(initialStates), nTracks);
  auto *inputD                = AllocateAndCopy(reinterpret_cast<NavigationState const *>(inputStates), nSteps);
  auto *nextD                 = AllocateAndCopy(reinterpret_cast<NavigationState const *>(nextStates), nSteps);
  auto *outD                  = AllocateAndCopy(reinterpret_cast<NavigationState const *>(outStates), nSteps);
  auto *trackErrD             = AllocateDevice<int>(nTracks);
  auto *normalErrD            = AllocateDevice<int>(nTracks);
  auto *trackFirstD           = AllocateDevice<int>(nTracks);
  auto *normalFirstD          = AllocateDevice<int>(nTracks);
  auto *stepErrD              = AllocateDevice<int>(nSteps);
  auto *trackChecksD          = AllocateDevice<double>(nTracks);
  auto *stepChecksD           = AllocateDevice<double>(nSteps);
  result.inputTransferElapsed = timer.Stop();

  vecgeom::cuda::LaunchParameters trackLaunch(nTracks);
  vecgeom::cuda::LaunchParameters stepLaunch(nSteps);

  timer.Start();
  TransportReplayKernel<<<trackLaunch.grid_size, trackLaunch.block_size>>>(
      stepsD, initialD, inputD, nextD, outD, rangesD, nTracks, 1, absTol, relTol, normalTol, strictSafety, checkNormal,
      true, trackErrD, normalErrD, trackFirstD, normalFirstD, trackChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.transportMismatches = SumIntDevice(trackErrD, nTracks);
  result.normalMismatches    = SumIntDevice(normalErrD, nTracks);
  auto const trackErrors     = CopyIntDevice(trackErrD, nTracks);
  auto const trackFirstSteps = CopyIntDevice(trackFirstD, nTracks);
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
  TransportReplayKernel<<<trackLaunch.grid_size, trackLaunch.block_size>>>(
      stepsD, initialD, inputD, nextD, outD, rangesD, nTracks, repeat, absTol, relTol, normalTol, strictSafety,
      checkNormal, false, trackErrD, normalErrD, trackFirstD, normalFirstD, trackChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.transportElapsed   = timer.Stop();
  result.transportChecksum  = SumDoubleDevice(trackChecksD, nTracks);
  result.transportNsPerStep = 1.e9 * result.transportElapsed / (static_cast<double>(nSteps) * repeat);

  timer.Start();
  SafetyCallKernel<<<stepLaunch.grid_size, stepLaunch.block_size>>>(stepsD, inputD, nSteps, 1, absTol, relTol,
                                                                    strictSafety, true, stepErrD, stepChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.safetyMismatches         = SumIntDevice(stepErrD, nSteps);
  result.firstSafetyMismatchIndex = FirstMismatchDevice(stepErrD, nSteps);
  result.validationElapsed += timer.Stop();

  timer.Start();
  SafetyCallKernel<<<stepLaunch.grid_size, stepLaunch.block_size>>>(stepsD, inputD, nSteps, repeat, absTol, relTol,
                                                                    strictSafety, false, stepErrD, stepChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.safetyElapsed   = timer.Stop();
  result.safetyChecksum  = SumDoubleDevice(stepChecksD, nSteps);
  result.safetyNsPerCall = 1.e9 * result.safetyElapsed / (static_cast<double>(nSteps) * repeat);

  timer.Start();
  DistanceCallKernel<<<stepLaunch.grid_size, stepLaunch.block_size>>>(stepsD, inputD, nextD, outD, nSteps, 1, absTol,
                                                                      relTol, true, stepErrD, stepChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.distanceMismatches         = SumIntDevice(stepErrD, nSteps);
  result.firstDistanceMismatchIndex = FirstMismatchDevice(stepErrD, nSteps);
  result.validationElapsed += timer.Stop();

  timer.Start();
  DistanceCallKernel<<<stepLaunch.grid_size, stepLaunch.block_size>>>(stepsD, inputD, nextD, outD, nSteps, repeat,
                                                                      absTol, relTol, false, stepErrD, stepChecksD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.distanceElapsed   = timer.Stop();
  result.distanceChecksum  = SumDoubleDevice(stepChecksD, nSteps);
  result.distanceNsPerCall = 1.e9 * result.distanceElapsed / (static_cast<double>(nSteps) * repeat);

  timer.Start();
  VECGEOM_DEVICE_API_CALL(Free(stepsD));
  VECGEOM_DEVICE_API_CALL(Free(rangesD));
  VECGEOM_DEVICE_API_CALL(Free(initialD));
  VECGEOM_DEVICE_API_CALL(Free(inputD));
  VECGEOM_DEVICE_API_CALL(Free(nextD));
  VECGEOM_DEVICE_API_CALL(Free(outD));
  VECGEOM_DEVICE_API_CALL(Free(trackErrD));
  VECGEOM_DEVICE_API_CALL(Free(normalErrD));
  VECGEOM_DEVICE_API_CALL(Free(trackFirstD));
  VECGEOM_DEVICE_API_CALL(Free(normalFirstD));
  VECGEOM_DEVICE_API_CALL(Free(stepErrD));
  VECGEOM_DEVICE_API_CALL(Free(trackChecksD));
  VECGEOM_DEVICE_API_CALL(Free(stepChecksD));
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  result.cleanupElapsed = timer.Stop();
  result.totalElapsed   = totalTimer.Stop();

  return result.transportMismatches + result.normalMismatches + result.safetyMismatches + result.distanceMismatches;
}

int RunBVHNavigationSingleStepStageOnGpu(GpuStepData const *step, void const *inputState, int stage, bool checkNormal,
                                         double &checksum)
{
  auto *stepD     = AllocateAndCopy(step, 1);
  auto *inputD    = AllocateAndCopy(reinterpret_cast<NavigationState const *>(inputState), 1);
  auto *checksumD = AllocateDevice<double>(1);

  SingleStepStageKernel<<<1, 1>>>(stepD, inputD, stage, checkNormal, checksumD);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
  VECGEOM_DEVICE_API_CALL(Memcpy(&checksum, checksumD, sizeof(double), VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost)));

  VECGEOM_DEVICE_API_CALL(Free(stepD));
  VECGEOM_DEVICE_API_CALL(Free(inputD));
  VECGEOM_DEVICE_API_CALL(Free(checksumD));
  return 0;
}

int RunBVHNavigationSingleStepDebugOnGpu(GpuStepData const *step, void const *inputState, bool checkNormal,
                                         NavigationStepResult &result, void *boundaryState, void *relocatedState)
{
  auto *stepD      = AllocateAndCopy(step, 1);
  auto *inputD     = AllocateAndCopy(reinterpret_cast<NavigationState const *>(inputState), 1);
  auto *resultD    = AllocateDevice<NavigationStepResult>(1);
  auto *boundaryD  = AllocateDevice<NavigationState>(1);
  auto *relocatedD = AllocateDevice<NavigationState>(1);

  SingleStepDebugKernel<<<1, 1>>>(stepD, inputD, checkNormal, resultD, boundaryD, relocatedD);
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

} // namespace bvhnavbench
