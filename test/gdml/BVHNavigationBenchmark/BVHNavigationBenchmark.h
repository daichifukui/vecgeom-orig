#ifndef VECGEOM_TEST_GDML_BVHNAVIGATIONBENCHMARK_H_
#define VECGEOM_TEST_GDML_BVHNAVIGATIONBENCHMARK_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/navigation/BVHNavigator.h"
#include "VecGeom/navigation/NavigationState.h"

namespace bvhnavbench {

struct NavigationStepResult {
  vecgeom::Precision safety = 0.;
  vecgeom::Precision step   = 0.;
  vecgeom::Precision normal[3]{0., 0., 0.};
  vecgeom::Precision normalDotDir = 0.;
  int boundary                    = 0;
  int outside                     = 0;
  int normalValid                 = 0;
};

struct GpuStepData {
  vecgeom::Precision point[3];
  vecgeom::Precision direction[3];
  vecgeom::Precision limit;
  vecgeom::Precision refSafety;
  vecgeom::Precision refStep;
  vecgeom::Precision refNormal[3];
  vecgeom::Precision refNormalDotDir;
  int refBoundary;
  int refOutside;
  int refNormalValid;
  int nextZeroStepIndex = -1;
};

struct GpuTrackRange {
  int firstStep;
  int stepCount;
};

struct GpuBenchmarkResult {
  int tracks              = 0;
  int steps               = 0;
  int repeats             = 0;
  int transportMismatches = 0;
  int normalMismatches    = 0;
  int safetyMismatches    = 0;
  int distanceMismatches  = 0;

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

  double transportChecksum = 0.;
  double safetyChecksum    = 0.;
  double distanceChecksum  = 0.;
};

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

VECCORE_ATT_HOST_DEVICE
inline vecgeom::Precision BenchmarkSafety(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                          vecgeom::NavigationState const &state, vecgeom::Precision stepLimit)
{
  if (state.IsOnBoundary()) return vecgeom::Precision(0.);
  return vecgeom::BVHNavigator::ComputeSafety(point, state, stepLimit);
}

VECCORE_ATT_HOST_DEVICE
inline void AdvanceBVHTransportStep(vecgeom::Vector3D<vecgeom::Precision> const &point,
                                    vecgeom::Vector3D<vecgeom::Precision> const &direction,
                                    vecgeom::Precision stepLimit, vecgeom::NavigationState const &state,
                                    bool checkNormal, NavigationStepResult &result,
                                    vecgeom::NavigationState &relocatedState,
                                    vecgeom::NavigationState *boundaryState = nullptr)
{
  result          = NavigationStepResult{};
  result.safety   = BenchmarkSafety(point, state, stepLimit);
  result.step     = vecgeom::BVHNavigator::ComputeStepAndNextVolume(point, direction, stepLimit, state, relocatedState);
  result.boundary = relocatedState.IsOnBoundary();
  if (boundaryState) relocatedState.CopyTo(boundaryState);

  if (result.boundary) {
    auto const boundaryPoint = point + result.step * direction;
    vecgeom::BVHNavigator::RelocateToNextVolume(boundaryPoint, direction, relocatedState);
    if (checkNormal) {
      result.normalValid =
          ComputeBoundaryNormal(boundaryPoint, direction, state, relocatedState, result.normal, result.normalDotDir);
    }
  }

  result.outside = relocatedState.IsOutside();
}

#if defined(VECGEOM_CUDA_INTERFACE) || defined(VECCORE_CUDA)
int RunBVHNavigationBenchmarkOnGpu(GpuStepData const *steps, void const *initialStates, void const *inputStates,
                                   void const *nextStates, void const *outStates, GpuTrackRange const *trackRanges,
                                   int nTracks, int nSteps, int repeat, double absTol, double relTol, double normalTol,
                                   bool strictSafety, bool checkNormal, GpuBenchmarkResult &result);
int RunBVHNavigationSingleStepStageOnGpu(GpuStepData const *step, void const *inputState, int stage, bool checkNormal,
                                         double &checksum);
int RunBVHNavigationSingleStepDebugOnGpu(GpuStepData const *step, void const *inputState, bool checkNormal,
                                         NavigationStepResult &result, void *boundaryState, void *relocatedState);
#endif

} // namespace bvhnavbench

#endif // VECGEOM_TEST_GDML_BVHNAVIGATIONBENCHMARK_H_
