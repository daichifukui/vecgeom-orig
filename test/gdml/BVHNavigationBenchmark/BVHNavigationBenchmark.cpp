#include "Frontend.h" // VecGeom/gdml/Frontend.h

#include "BVHNavigationBenchmark.h"

#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/HybridManager2.h"
#ifdef VECGEOM_DEVICE_INTERFACE
#include "VecGeom/management/DeviceManager.h"
#endif
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/navigation/BVHNavigator.h"
#include "VecGeom/navigation/GlobalLocator.h"
#include "VecGeom/navigation/HybridNavigator2.h"
#include "VecGeom/navigation/LoopNavigator.h"
#include "VecGeom/navigation/NavigationState.h"
#include "VecGeom/navigation/NewSimpleNavigator.h"
#include "VecGeom/navigation/SimpleABBoxNavigator.h"
#include "VecGeom/volumes/UnplacedBooleanVolume.h"
#include "VecGeom/volumes/PlacedVolume.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <type_traits>
#include <typeinfo>
#include <unordered_map>
#include <vector>

namespace {

constexpr char const *kBVHSubdivisionRecipeEnvironment = "VECGEOM_BVH_AABB_SUBDIVISION_RECIPE";

using bvhnavbench::TransportMode;
using vecgeom::BVHNavigator;
using vecgeom::kIntersection;
using vecgeom::kSubtraction;
using vecgeom::kUnion;
using vecgeom::LoopNavigator;
using vecgeom::NavigationState;
using vecgeom::Precision;
using vecgeom::Stopwatch;
using vecgeom::Transformation3D;
using vecgeom::UnplacedBooleanVolume;
using vecgeom::Vector3D;
using vecgeom::VPlacedVolume;

#ifdef VECGEOM_BVH_SINGLE
using BenchmarkIndexedBVH = vecgeom::IndexedBVH<float>;
#else
using BenchmarkIndexedBVH = vecgeom::IndexedBVH<double>;
#endif

using HybridNavigator_t      = vecgeom::HybridNavigator<>;
using NewSimpleNavigator_t   = vecgeom::NewSimpleNavigator<>;
using SimpleABBoxNavigator_t = vecgeom::SimpleABBoxNavigator<>;

enum class NavigatorKind { IndexedBVH, Loop, NewSimple, SimpleABBox, Hybrid };
enum class ReferenceFormat { Auto, Full, Compact };
enum class CompactDigestMode { Exact, ToleranceStable };
enum class StepLimitModel : uint8_t { Uniform, Exponential };

struct Digest128 {
  uint64_t lo = 0x9e3779b97f4a7c15ULL;
  uint64_t hi = 0x6a09e667f3bcc909ULL;

  bool operator==(Digest128 const &other) const { return lo == other.lo && hi == other.hi; }
  bool operator!=(Digest128 const &other) const { return !(*this == other); }
};

struct Options {
  std::string programName;
  std::string gdmlFile;
  std::string refOut;
  std::string refIn;
  NavigatorKind navigator                   = NavigatorKind::IndexedBVH;
  ReferenceFormat refFormat                 = ReferenceFormat::Auto;
  int nTracks                               = 1024;
  int maxSteps                              = 128;
  int physicsBoundaryInterval               = 10;
  unsigned seed                             = 12345;
  double mmUnit                             = 0.1;
  double stepMin                            = 0.0;
  double stepMax                            = -1.0;
  double stepMean                           = -1.0;
  double safetyMean                         = -1.0;
  double absTol                             = 1.e-9;
  double relTol                             = 1.e-9;
  double normalTol                          = 1.e-7;
  bool compare                              = true;
  bool strictSafety                         = false;
  bool benchCalls                           = true;
  bool bvhTraversalStats                    = false;
  bool checkNormal                          = true;
  bool validate                             = false;
  bool verbose                              = false;
  bool printChecksums                       = false;
  bool gpuScan                              = false;
  bool safetyBoundaryCheck                  = false;
  TransportMode transportMode               = TransportMode::Navigation;
  StepLimitModel stepModel                  = StepLimitModel::Uniform;
  bool bvhAABBSplitModeSet                  = false;
  bool bvhAABBFastMinReductionSet           = false;
  bool bvhAABBFastMinAABBInflationSet       = false;
  bool bvhAABBBalancedMinReductionSet       = false;
  bool bvhAABBBalancedMinAABBInflationSet   = false;
  bool bvhAABBNavigationMinReductionSet     = false;
  bool bvhAABBNonImprovingStopCountSet      = false;
  bool bvhAABBFastBoxPenaltySet             = false;
  bool bvhAABBBalancedBoxPenaltySet         = false;
  bool bvhAABBNavigationBoxPenaltySet       = false;
  bool bvhBuildThreadsSet                   = false;
  bool bvhAABBTuneSet                       = false;
  int repeat                                = 1;
  int debugTrack                            = -1;
  int debugStep                             = -1;
  int bvhAABBSplitMaxM                      = 0;
  Precision bvhAABBFastMinReduction         = 0.;
  Precision bvhAABBFastMinAABBInflation     = 0.;
  Precision bvhAABBBalancedMinReduction     = 0.;
  Precision bvhAABBBalancedMinAABBInflation = 0.;
  Precision bvhAABBNavigationMinReduction   = 0.;
  int bvhAABBNonImprovingStopCount          = 0;
  Precision bvhAABBFastBoxPenalty           = 0.;
  Precision bvhAABBBalancedBoxPenalty       = 0.;
  Precision bvhAABBNavigationBoxPenalty     = 0.;
  std::string bvhAABBTune;
  std::string bvhAABBRecipeIn;
  std::string bvhAABBRecipeOut;
  unsigned bvhBuildThreads                      = vecgeom::BVHManager::kCPUCount;
  vecgeom::AABBSubdivisionMode bvhAABBSplitMode = vecgeom::AABBSubdivisionMode::kFast;
#ifdef VECGEOM_DEVICE_INTERFACE
  bool onGpu = true;
#else
  bool onGpu = false;
#endif
};

struct StepRecord {
  int trackId = 0;
  int stepId  = 0;

  Vector3D<Precision> point{0., 0., 0.};
  Vector3D<Precision> direction{0., 0., 1.};
  double limit         = 0.;
  double safety        = 0.;
  double safetyLimit   = 0.;
  double limitedSafety = 0.;
  double step          = 0.;

  bool boundary      = false;
  bool outside       = false;
  bool inputBoundary = false;
  std::string lastExitedPath;
  std::string inPath;
  std::string nextPath;
  std::string outPath;

  bool normalValid      = false;
  bool distanceCalled   = true;
  bool directionChanged = false;
  bool forcedBoundary   = false;
  Vector3D<Precision> normal{0., 0., 0.};
  double normalDotDir = 0.;
};

struct TrackRecord {
  int id = 0;
  Vector3D<Precision> start{0., 0., 0.};
  Vector3D<Precision> direction{0., 0., 1.};
  std::string initialPath;
  std::vector<StepRecord> steps;
  int nSteps                     = 0;
  int safetyPrunedSteps          = 0;
  int distanceCalls              = 0;
  int safetyDistanceCalls        = 0;
  int boundaryInputDistanceCalls = 0;
  int scatters                   = 0;
  int boundarySteps              = 0;
  int forcedBoundarySteps        = 0;
  bool outsideAtEnd              = false;
  double checksum                = 0.;
  Digest128 digest;
};

struct ReferenceData {
  std::string gdmlFile;
  std::string navigator;
  ReferenceFormat format                    = ReferenceFormat::Full;
  TransportMode transportMode               = TransportMode::Navigation;
  StepLimitModel stepModel                  = StepLimitModel::Uniform;
  unsigned seed                             = 0;
  int maxSteps                              = 0;
  int physicsBoundaryInterval               = 0;
  double stepMin                            = 0.;
  double stepMax                            = -1.;
  double stepMean                           = -1.;
  double safetyMean                         = -1.;
  bool hasLimitedSafetyReference            = false;
  bool checkNormal                          = true;
  CompactDigestMode compactDigestMode       = CompactDigestMode::ToleranceStable;
  bool compactChecksumIncludesSafety        = false;
  bool compactDigestIncludesStepModel       = true;
  bool compactDigestIncludesTransportMode   = true;
  bool compactDigestIncludesBranchDecisions = false;
  bool compactDigestIncludesForcedBoundary  = true;
  std::vector<TrackRecord> tracks;
};

struct CheckStats {
  int tracks                     = 0;
  int steps                      = 0;
  int mismatches                 = 0;
  int safetyChanges              = 0;
  int lowerSafety                = 0;
  int higherSafety               = 0;
  int boundarySteps              = 0;
  int normalComparisons          = 0;
  int normalMismatches           = 0;
  int physicsSafetyPruned        = 0;
  int physicsDistanceCalls       = 0;
  int physicsSafetyDistanceCalls = 0;
  int boundaryInputDistanceCalls = 0;
  int physicsScatters            = 0;
  int forcedBoundarySteps        = 0;
  double maxStepDelta            = 0.;
  double maxSafetyDelta          = 0.;
  double maxNormalDelta          = 0.;
};

struct SafetyBoundaryCheckStats {
  int tracks                    = 0;
  int steps                     = 0;
  int safetyChecks              = 0;
  int boundaryInputSteps        = 0;
  int physicsSteps              = 0;
  int boundarySteps             = 0;
  int violations                = 0;
  int distanceFailures          = 0;
  int firstViolationTrack       = -1;
  int firstViolationStep        = -1;
  int firstDistanceFailureTrack = -1;
  int firstDistanceFailureStep  = -1;
  double firstSafety            = 0.;
  double firstBoundary          = 0.;
  double maxSafetyExcess        = 0.;
  bool replayTrackFound         = false;
  bool replayStepFound          = false;
  Vector3D<Precision> firstPoint{0., 0., 0.};
  Vector3D<Precision> firstDirection{0., 0., 1.};
  std::string firstPath;
};

struct CallBenchStats {
  int calls                = 0;
  int repeats              = 0;
  int mismatches           = 0;
  int safetyChanges        = 0;
  int lowerSafety          = 0;
  int higherSafety         = 0;
  int firstMismatchIndex   = -1;
  int firstMismatchTrack   = -1;
  int firstMismatchStep    = -1;
  double checksum          = 0.;
  double elapsed           = 0.;
  double validationElapsed = 0.;
  double nsPerCall         = 0.;
  int limitSatisfied       = 0;
  int withinLimit          = 0;
  double requestedMean     = 0.;
  double meanLimit         = 0.;
  double maxLimit          = 0.;
};

struct BVHVolumeWorkStats {
  int logicalVolumeId = -1;
  std::string name;
  long daughters         = 0;
  long primitiveBoxes    = 0;
  long traversals        = 0;
  long visitedNodes      = 0;
  long visitedLeaves     = 0;
  long primitiveBoxTests = 0;
  long filteredBoxes     = 0;
  long solidCalls        = 0;
  long duplicateCalls    = 0;
  long deferredNodes     = 0;
  long prunableDeferred  = 0;
  long maximumStackDepth = 0;
};

struct BVHTraversalStats {
  long distanceCalls                     = 0;
  long tracks                            = 0;
  long daughterTraversals                = 0;
  long visitedNodes                      = 0;
  long visitedLeaves                     = 0;
  long primitiveBoxTests                 = 0;
  long intersectedBoxes                  = 0;
  long solidCalls                        = 0;
  long uniqueSolidCalls                  = 0;
  long duplicateSolidCalls               = 0;
  long callsWithDuplicates               = 0;
  long cutNodes                          = 0;
  long stackedNodes                      = 0;
  long deferredNodes                     = 0;
  long prunableDeferredNodes             = 0;
  long maximumStackDepth                 = 0;
  long traversalMismatches               = 0;
  long originalVisitedNodes              = 0;
  long originalPrimitiveBoxTests         = 0;
  long originalSolidCalls                = 0;
  long originalResultDifferences         = 0;
  double estimatedNodeVisits             = 0.;
  double estimatedPrimitiveBoxTests      = 0.;
  double estimatedSolidCalls             = 0.;
  double originalEstimatedNodeVisits     = 0.;
  double originalEstimatedPrimitiveTests = 0.;
  double originalEstimatedSolidCalls     = 0.;
  std::vector<BVHVolumeWorkStats> volumes;
};

struct BVHSafetyTraversalStats {
  long safetyCalls                   = 0;
  long tracks                        = 0;
  long daughterTraversals            = 0;
  long visitedNodes                  = 0;
  long visitedLeaves                 = 0;
  long primitiveBoxTests             = 0;
  long relevantBoxes                 = 0;
  long limitShortcuts                = 0;
  long solidCalls                    = 0;
  long uniqueSolidCalls              = 0;
  long duplicateSolidCalls           = 0;
  long callsWithDuplicates           = 0;
  long cutNodes                      = 0;
  long traversalMismatches           = 0;
  long originalVisitedNodes          = 0;
  long originalPrimitiveBoxTests     = 0;
  long originalRelevantBoxes         = 0;
  long originalLimitShortcuts        = 0;
  long originalSolidCalls            = 0;
  long originalResultDifferences     = 0;
  double estimatedNodeVisits         = 0.;
  double estimatedPrimitiveBoxTests  = 0.;
  double estimatedSolidCalls         = 0.;
  double originalEstimatedNodeVisits = 0.;
  double originalEstimatedBoxTests   = 0.;
  double originalEstimatedSolidCalls = 0.;
  std::vector<BVHVolumeWorkStats> volumes;
};

struct PreparedCall {
  Vector3D<Precision> point{0., 0., 0.};
  Vector3D<Precision> direction{0., 0., 1.};
  double limit       = 0.;
  double safetyLimit = 0.;
  NavigationState state;
  StepRecord const *expected = nullptr;
};

struct BVHTraversalProbeNavigator : BVHNavigator {
  static thread_local std::vector<int> *candidateIds;

  static Precision CandidateDistanceToIn(int logicalVolumeId, int daughterId, Vector3D<Precision> localPoint,
                                         Vector3D<Precision> localDirection, Precision step)
  {
    if (candidateIds) candidateIds->push_back(daughterId);
    return BVHNavigator::CandidateDistanceToIn(logicalVolumeId, daughterId, localPoint, localDirection, step);
  }

  static Precision CandidateSafetyToIn(int logicalVolumeId, int daughterId, Vector3D<Precision> localPoint)
  {
    if (candidateIds) candidateIds->push_back(daughterId);
    return BVHNavigator::CandidateSafetyToIn(logicalVolumeId, daughterId, localPoint);
  }
};

struct BVHNavigatorTestAccess : BVHNavigator {
  using BVHNavigator::CheckDaughterIntersections;
  using BVHNavigator::CheckDaughterIntersectionsBenchmark;
  using BVHNavigator::ComputeBVHSafety;
  using BVHNavigator::ComputeSafetyBenchmark;
};

thread_local std::vector<int> *BVHTraversalProbeNavigator::candidateIds = nullptr;

struct TimingSummary {
  double totalElapsed          = 0.;
  double gdmlLoad              = 0.;
  double navigatorInit         = 0.;
  double bvhRecipeRead         = 0.;
  double bvhRecipeWrite        = 0.;
  double referenceRead         = 0.;
  double referenceGenerate     = 0.;
  double referenceWrite        = 0.;
  double navigatorCheck        = 0.;
  double hostCallPrepare       = 0.;
  double safetyBoundaryCheck   = 0.;
  double cpuSafetyValidation   = 0.;
  double cpuDistanceValidation = 0.;
  double cpuSafetyCalls        = 0.;
  double cpuDistanceCalls      = 0.;
  double gpuReplayPrepare      = 0.;
  double gpuLimits             = 0.;
  double gpuGeometryTransfer   = 0.;
  double gpuDeviceBvhInit      = 0.;
  double gpuBenchmarkTotal     = 0.;
  double gpuInputTransfer      = 0.;
  double gpuValidation         = 0.;
  double gpuEffective          = 0.;
  double gpuCleanup            = 0.;
};

bool CompareRecord(Options const &opt, ReferenceData const &reference, StepRecord const &expected,
                   StepRecord const &actual, CheckStats &stats, bool *stateCompatible = nullptr);

std::string Lowercase(std::string value)
{
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return value;
}

char const *NavigatorName(NavigatorKind navigator)
{
  switch (navigator) {
  case NavigatorKind::IndexedBVH:
    return "indexed_bvh";
  case NavigatorKind::Loop:
    return "loop";
  case NavigatorKind::NewSimple:
    return "new_simple";
  case NavigatorKind::SimpleABBox:
    return "simple_abbox";
  case NavigatorKind::Hybrid:
    return "hybrid";
  }
  return "unknown";
}

char const *ReferenceFormatName(ReferenceFormat format)
{
  if (format == ReferenceFormat::Compact) return "compact";
  if (format == ReferenceFormat::Full) return "full";
  return "auto";
}

char const *CompactDigestModeName(CompactDigestMode mode)
{
  if (mode == CompactDigestMode::Exact) return "exact";
  return "tolerance_stable";
}

char const *StepLimitModelName(StepLimitModel model)
{
  if (model == StepLimitModel::Exponential) return "exponential";
  return "uniform";
}

char const *TransportModeName(TransportMode mode) { return mode == TransportMode::Physics ? "physics" : "navigation"; }

bool ParseTransportMode(std::string const &text, TransportMode &mode)
{
  auto const name = Lowercase(text);
  if (name == "navigation" || name == "nav") {
    mode = TransportMode::Navigation;
    return true;
  }
  if (name == "physics" || name == "safety") {
    mode = TransportMode::Physics;
    return true;
  }
  return false;
}

bool ParseStepLimitModel(std::string const &text, StepLimitModel &model)
{
  auto const name = Lowercase(text);
  if (name == "uniform") {
    model = StepLimitModel::Uniform;
    return true;
  }
  if (name == "exponential" || name == "physics") {
    model = StepLimitModel::Exponential;
    return true;
  }
  return false;
}

bool ParseReferenceFormat(std::string const &text, ReferenceFormat &format)
{
  auto const name = Lowercase(text);
  if (name == "auto") {
    format = ReferenceFormat::Auto;
    return true;
  }
  if (name == "full" || name == "verbose" || name == "text") {
    format = ReferenceFormat::Full;
    return true;
  }
  if (name == "compact" || name == "track" || name == "track_digest") {
    format = ReferenceFormat::Compact;
    return true;
  }
  return false;
}

ReferenceFormat EffectiveReferenceFormat(Options const &opt)
{
  if (opt.refFormat != ReferenceFormat::Auto) return opt.refFormat;
  return opt.nTracks > 100000 ? ReferenceFormat::Compact : ReferenceFormat::Full;
}

bool ParseNavigator(std::string const &text, NavigatorKind &navigator)
{
  auto const name = Lowercase(text);
  if (name == "indexed_bvh" || name == "indexed-bvh" || name == "indexedbvh") {
    navigator = NavigatorKind::IndexedBVH;
    return true;
  }
  if (name == "loop" || name == "loopnavigator") {
    navigator = NavigatorKind::Loop;
    return true;
  }
  if (name == "new_simple" || name == "new-simple" || name == "newsimple" || name == "newsimplenavigator") {
    navigator = NavigatorKind::NewSimple;
    return true;
  }
  if (name == "simple" || name == "simple_abbox" || name == "simple-abbox" || name == "abbox" ||
      name == "simpleabboxnavigator") {
    navigator = NavigatorKind::SimpleABBox;
    return true;
  }
  if (name == "hybrid" || name == "hybridnavigator") {
    navigator = NavigatorKind::Hybrid;
    return true;
  }
  return false;
}

bool ParseAABBSubdivisionMode(std::string const &text, vecgeom::AABBSubdivisionMode &mode)
{
  auto const name = Lowercase(text);
  if (name == "off" || name == "plain" || name == "none" || name == "0") {
    mode = vecgeom::AABBSubdivisionMode::kOff;
    return true;
  }
  if (name == "fast" || name == "1") {
    mode = vecgeom::AABBSubdivisionMode::kFast;
    return true;
  }
  if (name == "balanced" || name == "balance" || name == "2") {
    mode = vecgeom::AABBSubdivisionMode::kBalanced;
    return true;
  }
  if (name == "navigation" || name == "nav" || name == "quality" || name == "aggressive" || name == "3") {
    mode = vecgeom::AABBSubdivisionMode::kNavigation;
    return true;
  }
  return false;
}

bool IsBVHNavigator(NavigatorKind navigator) { return navigator == NavigatorKind::IndexedBVH; }

bool NavigatorSupportsGpu(NavigatorKind navigator) { return IsBVHNavigator(navigator); }

void PrintTimingPhase(char const *name, double elapsed)
{
  std::cout << "timing_phase name=" << name << " elapsed_s=" << std::setprecision(17) << elapsed << "\n";
}

void PrintTimingSummary(TimingSummary const &timings)
{
  auto const hostPrepare =
      timings.referenceRead + timings.referenceWrite + timings.hostCallPrepare + timings.gpuReplayPrepare;
  auto const cpuEffective      = timings.referenceGenerate + timings.navigatorCheck + timings.safetyBoundaryCheck +
                                 timings.cpuSafetyCalls + timings.cpuDistanceCalls;
  auto const cpuValidation     = timings.cpuSafetyValidation + timings.cpuDistanceValidation;
  auto const gpuSetup          = timings.gpuLimits + timings.gpuGeometryTransfer + timings.gpuDeviceBvhInit;
  auto const gpuTransfer       = timings.gpuGeometryTransfer + timings.gpuInputTransfer;
  auto const bvhInitialization = timings.bvhRecipeRead + timings.navigatorInit;
  auto const measured = timings.gdmlLoad + bvhInitialization + timings.bvhRecipeWrite + hostPrepare + cpuEffective +
                        cpuValidation + gpuSetup + timings.gpuBenchmarkTotal;
  std::cout << "timing_summary total_elapsed_s=" << std::setprecision(17) << timings.totalElapsed
            << " measured_elapsed_s=" << measured << " gdml_load_s=" << timings.gdmlLoad
            << " navigator_init_s=" << timings.navigatorInit << " bvh_recipe_read_s=" << timings.bvhRecipeRead
            << " bvh_recipe_write_s=" << timings.bvhRecipeWrite << " bvh_initialization_s=" << bvhInitialization
            << " host_prepare_s=" << hostPrepare << " cpu_effective_s=" << cpuEffective
            << " safety_boundary_check_s=" << timings.safetyBoundaryCheck << " cpu_validation_s=" << cpuValidation
            << " gpu_setup_s=" << gpuSetup << " gpu_geometry_transfer_s=" << timings.gpuGeometryTransfer
            << " gpu_input_transfer_s=" << timings.gpuInputTransfer << " gpu_transfer_s=" << gpuTransfer
            << " gpu_device_bvh_init_s=" << timings.gpuDeviceBvhInit << " gpu_validation_s=" << timings.gpuValidation
            << " gpu_effective_s=" << timings.gpuEffective << " gpu_cleanup_s=" << timings.gpuCleanup
            << " gpu_benchmark_total_s=" << timings.gpuBenchmarkTotal << "\n";
}

void Usage(char const *prog)
{
  std::cerr
      << "Usage: " << prog << " [options] geometry.gdml\n"
      << "Options:\n"
      << "  -ntracks N          Number of generated tracks [1024]\n"
      << "  -maxSteps N         Maximum navigation steps per track [128]\n"
      << "  -seed N             Random seed [12345]\n"
      << "  -stepMin X          Minimum finite step limit [0]\n"
      << "  -stepMax X          Maximum finite step limit [auto: 5% of world diagonal]\n"
      << "  -stepModel NAME     Transport step-limit model: uniform or exponential [uniform]\n"
      << "  -transportMode NAME Transport workflow: navigation or physics [navigation]\n"
      << "  -stepMean X         Exponential mean [auto: 0.02% safety check, 0.2% physics, 1% navigation]\n"
      << "  -safetyBoundaryCheck 0|1 Validate that Safety never exceeds the next-boundary distance [0]\n"
      << "  -physicsBoundaryInterval N Force a boundary after N consecutive free flights; 0 disables [10]\n"
      << "  -safetyMean X       Mean of exponential Safety limits [auto: transport mean or 1% of stepMax]\n"
      << "  -mmunit X           GDML length scale passed to VGDML [0.1]\n"
      << "  -navigator NAME     Host navigator: indexed_bvh, loop, new_simple, simple_abbox, hybrid [indexed_bvh]\n"
      << "  -bvhAABBSplit NAME  BVH daughter AABB subdivision mode: off, fast, balanced, navigation [global default]\n"
      << "  -bvhAABBSplitMaxM N Override maximum slabs considered by the selected subdivision mode [mode default]\n"
      << "  -bvhAABBFastMinReduction X Minimum raw SA reduction accepted by fast mode [0.15]\n"
      << "  -bvhAABBFastMinAABBInflation X Minimum original/local AABB SA ratio tried by fast mode [5]\n"
      << "  -bvhAABBBalancedMinReduction X Minimum raw SA reduction accepted by balanced mode [0.15]\n"
      << "  -bvhAABBBalancedMinAABBInflation X Minimum original/local AABB SA ratio tried by balanced mode [1.5]\n"
      << "  -bvhAABBNavigationMinReduction X Minimum raw SA reduction accepted by navigation mode [0.02]\n"
      << "  -bvhAABBNonImprovingStopCount N Balanced/navigation early stop after N non-improving M values [2]\n"
      << "  -bvhAABBFastBoxPenalty X Objective penalty per extra fast-mode slab [0.030]\n"
      << "  -bvhAABBBalancedBoxPenalty X Objective penalty per extra balanced-mode slab [0.020]\n"
      << "  -bvhAABBNavigationBoxPenalty X Objective penalty per extra navigation-mode slab [0.002]\n"
      << "  -bvhAABBTune LIST   Advanced split tuning, e.g. mother.max=4096,bal.full=8\n"
      << "  -bvhBuildThreads N  BVH build threads: 0=hardware concurrency, 1=serial, N=cap [0]\n"
      << "  -bvhAABBRecipeIn FILE Load persisted BVH split decisions before navigator initialization\n"
      << "  -bvhAABBRecipeOut FILE Write BVH split decisions after navigator initialization\n"
      << "  " << kBVHSubdivisionRecipeEnvironment
      << "=FILE reads an existing recipe or creates it after a live cache miss\n"
      << "  -refout FILE        Write selected-navigator reference to FILE\n"
      << "  -refin FILE         Replay/check selected navigator against FILE\n"
      << "  -refFormat NAME     Reference output format: auto, full, or compact [auto]\n"
      << "  -compare 0|1        Replay/check selected navigator after generating [1]\n"
      << "  -benchCalls 0|1     Benchmark independent safety and distance calls [1]\n"
      << "  -bvhTraversalStats 0|1 Collect untimed BVH traversal/candidate statistics from a full reference [0]\n"
      << "  -ongpu 0|1          Run CUDA replay and benchmarks when available"
#ifdef VECGEOM_DEVICE_INTERFACE
      << " [1]\n"
#else
      << " [0]\n"
#endif
      << "  -repeat N           Repetitions for timed transport and call loops [1]\n"
      << "  -strictSafety 0|1   Require raw safety equality; otherwise report differences diagnostically [0]\n"
      << "  -normal 0|1         Check boundary normal computation [1]\n"
      << "  -validate 0|1       Enable GDML validation [0]\n"
      << "  -absTol X           Absolute distance tolerance [1e-9]\n"
      << "  -relTol X           Relative distance tolerance [1e-9]\n"
      << "  -normalTol X        Normal component tolerance [1e-7]\n"
      << "  -printChecksums 0|1 Print one checksum line per track [0]\n"
      << "  -gpuScan 0|1        Scan GPU replay one track/prefix at a time for crash isolation [0]\n"
      << "  -debugTrack N       Replay and print one reference or Safety-boundary track\n"
      << "  -debugStep N        With -debugTrack, replay only one step input\n"
      << "  -verbose 0|1        Print mismatch details [0]\n";
}

template <typename T>
bool ParseValue(char const *text, T &value)
{
  std::istringstream in(text);
  in >> value;
  return static_cast<bool>(in) && in.eof();
}

bool ParseBool(char const *text, bool &value)
{
  int tmp = 0;
  if (!ParseValue(text, tmp) || (tmp != 0 && tmp != 1)) return false;
  value = (tmp != 0);
  return true;
}

bool ParseNonNegativePrecision(char const *optionName, char const *text, Precision &value)
{
  if (!text || !ParseValue(text, value) || value < 0.) {
    std::cerr << "Invalid non-negative value for " << optionName << "\n";
    return false;
  }
  return true;
}

bool ParseNonNegativeInt(char const *optionName, char const *text, int &value)
{
  if (!text || !ParseValue(text, value) || value < 0) {
    std::cerr << "Invalid non-negative value for " << optionName << "\n";
    return false;
  }
  return true;
}

bool ApplyAABBTune(std::string const &text, vecgeom::AABBSubdividerConfig &config)
{
  std::size_t begin = 0;
  while (begin < text.size()) {
    const std::size_t end = text.find(',', begin);
    const auto token      = text.substr(begin, end == std::string::npos ? std::string::npos : end - begin);
    const auto equal      = token.find('=');
    if (equal == std::string::npos || equal == 0 || equal + 1 >= token.size()) {
      std::cerr << "Invalid -bvhAABBTune entry '" << token << "'. Expected key=value\n";
      return false;
    }

    const auto key       = Lowercase(token.substr(0, equal));
    const auto valueText = token.substr(equal + 1);

    if (key == "mother.max" || key == "mother.max_daughters" || key == "fast.mother.max") {
      if (!ParseNonNegativeInt("-bvhAABBTune", valueText.c_str(), config.fastMaxDaughtersPerMother)) return false;
    } else {
      Precision value = 0.;
      if (!ParseNonNegativePrecision("-bvhAABBTune", valueText.c_str(), value)) return false;

      if (key == "fast.inflation" || key == "fast.inflate") {
        config.fastMinAABBInflation = value;
      } else if (key == "fast.reduction" || key == "fast.reduce") {
        config.fastMinReduction = value;
      } else if (key == "fast.penalty") {
        config.fastBoxPenalty = value;
      } else if (key == "balanced.inflation" || key == "balanced.inflate" || key == "bal.inflation" ||
                 key == "bal.inflate") {
        config.balancedMinAABBInflation = value;
      } else if (key == "balanced.full" || key == "bal.full") {
        config.balancedFullSearchAABBInflation = value;
      } else if (key == "balanced.reduction" || key == "balanced.reduce" || key == "bal.reduction" ||
                 key == "bal.reduce") {
        config.balancedMinReduction = value;
      } else if (key == "balanced.penalty" || key == "bal.penalty") {
        config.balancedBoxPenalty = value;
      } else if (key == "navigation.reduction" || key == "navigation.reduce" || key == "nav.reduction" ||
                 key == "nav.reduce") {
        config.navigationMinReduction = value;
      } else if (key == "navigation.penalty" || key == "nav.penalty") {
        config.navigationBoxPenalty = value;
      } else if (key == "fast.cost") {
        config.fastMinCostReduction = value;
      } else if (key == "balanced.cost" || key == "bal.cost") {
        config.balancedMinCostReduction = value;
      } else if (key == "navigation.cost" || key == "nav.cost") {
        config.navigationMinCostReduction = value;
      } else if (key == "cost.node") {
        config.nodeCost = value;
      } else if (key == "cost.box") {
        config.boxCost = value;
      } else if (key == "cost.solid") {
        config.solidCost = value;
      } else if (key == "mother.min_fraction" || key == "mother.fraction" || key == "fast.mother.min_fraction") {
        if (value > 1.) {
          std::cerr << "Invalid -bvhAABBTune fast mother candidate fraction; expected a value in [0,1]\n";
          return false;
        }
        config.fastMinCandidateFractionPerMother = value;
      } else {
        std::cerr << "Unknown -bvhAABBTune key '" << key << "'\n";
        return false;
      }
    }

    if (end == std::string::npos) break;
    begin = end + 1;
  }
  return true;
}

bool ParseOptions(int argc, char **argv, Options &opt)
{
  opt.programName = argc > 0 ? argv[0] : "BVHNavigationBenchmark";
  for (int i = 1; i < argc; ++i) {
    std::string arg(argv[i]);
    auto requireValue = [&](char const *name) -> char const * {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << name << "\n";
        return nullptr;
      }
      return argv[++i];
    };

    if (arg == "-h" || arg == "--help") {
      Usage(argv[0]);
      std::exit(EXIT_SUCCESS);
    } else if (arg == "-ntracks") {
      auto value = requireValue("-ntracks");
      if (!value || !ParseValue(value, opt.nTracks)) return false;
    } else if (arg == "-maxSteps") {
      auto value = requireValue("-maxSteps");
      if (!value || !ParseValue(value, opt.maxSteps)) return false;
    } else if (arg == "-physicsBoundaryInterval") {
      auto value = requireValue("-physicsBoundaryInterval");
      if (!value || !ParseValue(value, opt.physicsBoundaryInterval)) return false;
    } else if (arg == "-seed") {
      auto value = requireValue("-seed");
      if (!value || !ParseValue(value, opt.seed)) return false;
    } else if (arg == "-stepMin") {
      auto value = requireValue("-stepMin");
      if (!value || !ParseValue(value, opt.stepMin)) return false;
    } else if (arg == "-stepMax") {
      auto value = requireValue("-stepMax");
      if (!value || !ParseValue(value, opt.stepMax)) return false;
    } else if (arg == "-stepModel") {
      auto value = requireValue("-stepModel");
      if (!value || !ParseStepLimitModel(value, opt.stepModel)) {
        std::cerr << "Unknown step model '" << (value ? value : "") << "'. Valid values: uniform, exponential\n";
        return false;
      }
    } else if (arg == "-transportMode") {
      auto value = requireValue("-transportMode");
      if (!value || !ParseTransportMode(value, opt.transportMode)) {
        std::cerr << "Unknown transport mode '" << (value ? value : "") << "'. Valid values: navigation, physics\n";
        return false;
      }
    } else if (arg == "-stepMean") {
      auto value = requireValue("-stepMean");
      if (!value || !ParseValue(value, opt.stepMean)) return false;
    } else if (arg == "-safetyBoundaryCheck") {
      auto value = requireValue("-safetyBoundaryCheck");
      if (!value || !ParseBool(value, opt.safetyBoundaryCheck)) return false;
    } else if (arg == "-safetyMean") {
      auto value = requireValue("-safetyMean");
      if (!value || !ParseValue(value, opt.safetyMean)) return false;
    } else if (arg == "-mmunit") {
      auto value = requireValue("-mmunit");
      if (!value || !ParseValue(value, opt.mmUnit)) return false;
    } else if (arg == "-navigator") {
      auto value = requireValue("-navigator");
      if (!value || !ParseNavigator(value, opt.navigator)) {
        std::cerr << "Unknown navigator '" << (value ? value : "")
                  << "'. Valid values: indexed_bvh, loop, new_simple, simple_abbox, hybrid\n";
        return false;
      }
    } else if (arg == "-bvhAABBSplit") {
      auto value = requireValue("-bvhAABBSplit");
      if (!value || !ParseAABBSubdivisionMode(value, opt.bvhAABBSplitMode)) {
        std::cerr << "Unknown BVH AABB split mode '" << (value ? value : "")
                  << "'. Valid values: off, fast, balanced, navigation\n";
        return false;
      }
      opt.bvhAABBSplitModeSet = true;
    } else if (arg == "-bvhAABBSplitMaxM") {
      auto value = requireValue("-bvhAABBSplitMaxM");
      if (!ParseNonNegativeInt("-bvhAABBSplitMaxM", value, opt.bvhAABBSplitMaxM)) return false;
    } else if (arg == "-bvhAABBFastMinReduction") {
      auto value = requireValue("-bvhAABBFastMinReduction");
      if (!ParseNonNegativePrecision("-bvhAABBFastMinReduction", value, opt.bvhAABBFastMinReduction)) return false;
      opt.bvhAABBFastMinReductionSet = true;
    } else if (arg == "-bvhAABBFastMinAABBInflation") {
      auto value = requireValue("-bvhAABBFastMinAABBInflation");
      if (!ParseNonNegativePrecision("-bvhAABBFastMinAABBInflation", value, opt.bvhAABBFastMinAABBInflation))
        return false;
      opt.bvhAABBFastMinAABBInflationSet = true;
    } else if (arg == "-bvhAABBBalancedMinReduction") {
      auto value = requireValue("-bvhAABBBalancedMinReduction");
      if (!ParseNonNegativePrecision("-bvhAABBBalancedMinReduction", value, opt.bvhAABBBalancedMinReduction))
        return false;
      opt.bvhAABBBalancedMinReductionSet = true;
    } else if (arg == "-bvhAABBBalancedMinAABBInflation") {
      auto value = requireValue("-bvhAABBBalancedMinAABBInflation");
      if (!ParseNonNegativePrecision("-bvhAABBBalancedMinAABBInflation", value, opt.bvhAABBBalancedMinAABBInflation))
        return false;
      opt.bvhAABBBalancedMinAABBInflationSet = true;
    } else if (arg == "-bvhAABBNavigationMinReduction") {
      auto value = requireValue("-bvhAABBNavigationMinReduction");
      if (!ParseNonNegativePrecision("-bvhAABBNavigationMinReduction", value, opt.bvhAABBNavigationMinReduction))
        return false;
      opt.bvhAABBNavigationMinReductionSet = true;
    } else if (arg == "-bvhAABBNonImprovingStopCount") {
      auto value = requireValue("-bvhAABBNonImprovingStopCount");
      if (!ParseNonNegativeInt("-bvhAABBNonImprovingStopCount", value, opt.bvhAABBNonImprovingStopCount)) return false;
      opt.bvhAABBNonImprovingStopCountSet = true;
    } else if (arg == "-bvhAABBFastBoxPenalty") {
      auto value = requireValue("-bvhAABBFastBoxPenalty");
      if (!ParseNonNegativePrecision("-bvhAABBFastBoxPenalty", value, opt.bvhAABBFastBoxPenalty)) return false;
      opt.bvhAABBFastBoxPenaltySet = true;
    } else if (arg == "-bvhAABBBalancedBoxPenalty") {
      auto value = requireValue("-bvhAABBBalancedBoxPenalty");
      if (!ParseNonNegativePrecision("-bvhAABBBalancedBoxPenalty", value, opt.bvhAABBBalancedBoxPenalty)) return false;
      opt.bvhAABBBalancedBoxPenaltySet = true;
    } else if (arg == "-bvhAABBNavigationBoxPenalty") {
      auto value = requireValue("-bvhAABBNavigationBoxPenalty");
      if (!ParseNonNegativePrecision("-bvhAABBNavigationBoxPenalty", value, opt.bvhAABBNavigationBoxPenalty))
        return false;
      opt.bvhAABBNavigationBoxPenaltySet = true;
    } else if (arg == "-bvhAABBTune") {
      auto value = requireValue("-bvhAABBTune");
      if (!value) return false;
      opt.bvhAABBTune    = value;
      opt.bvhAABBTuneSet = true;
    } else if (arg == "-bvhBuildThreads") {
      auto value = requireValue("-bvhBuildThreads");
      if (!value || !ParseValue(value, opt.bvhBuildThreads)) return false;
      opt.bvhBuildThreadsSet = true;
    } else if (arg == "-bvhAABBRecipeIn") {
      auto value = requireValue("-bvhAABBRecipeIn");
      if (!value) return false;
      opt.bvhAABBRecipeIn = value;
    } else if (arg == "-bvhAABBRecipeOut") {
      auto value = requireValue("-bvhAABBRecipeOut");
      if (!value) return false;
      opt.bvhAABBRecipeOut = value;
    } else if (arg == "-refout") {
      auto value = requireValue("-refout");
      if (!value) return false;
      opt.refOut = value;
    } else if (arg == "-refin") {
      auto value = requireValue("-refin");
      if (!value) return false;
      opt.refIn = value;
    } else if (arg == "-refFormat") {
      auto value = requireValue("-refFormat");
      if (!value || !ParseReferenceFormat(value, opt.refFormat)) {
        std::cerr << "Unknown reference format '" << (value ? value : "") << "'. Valid values: auto, full, compact\n";
        return false;
      }
    } else if (arg == "-compare") {
      auto value = requireValue("-compare");
      if (!value || !ParseBool(value, opt.compare)) return false;
    } else if (arg == "-benchCalls") {
      auto value = requireValue("-benchCalls");
      if (!value || !ParseBool(value, opt.benchCalls)) return false;
    } else if (arg == "-bvhTraversalStats") {
      auto value = requireValue("-bvhTraversalStats");
      if (!value || !ParseBool(value, opt.bvhTraversalStats)) return false;
    } else if (arg == "-ongpu") {
      auto value = requireValue("-ongpu");
      if (!value || !ParseBool(value, opt.onGpu)) return false;
    } else if (arg == "-repeat") {
      auto value = requireValue("-repeat");
      if (!value || !ParseValue(value, opt.repeat)) return false;
    } else if (arg == "-strictSafety") {
      auto value = requireValue("-strictSafety");
      if (!value || !ParseBool(value, opt.strictSafety)) return false;
    } else if (arg == "-normal") {
      auto value = requireValue("-normal");
      if (!value || !ParseBool(value, opt.checkNormal)) return false;
    } else if (arg == "-validate") {
      auto value = requireValue("-validate");
      if (!value || !ParseBool(value, opt.validate)) return false;
    } else if (arg == "-absTol") {
      auto value = requireValue("-absTol");
      if (!value || !ParseValue(value, opt.absTol)) return false;
    } else if (arg == "-relTol") {
      auto value = requireValue("-relTol");
      if (!value || !ParseValue(value, opt.relTol)) return false;
    } else if (arg == "-normalTol") {
      auto value = requireValue("-normalTol");
      if (!value || !ParseValue(value, opt.normalTol)) return false;
    } else if (arg == "-printChecksums") {
      auto value = requireValue("-printChecksums");
      if (!value || !ParseBool(value, opt.printChecksums)) return false;
    } else if (arg == "-gpuScan") {
      auto value = requireValue("-gpuScan");
      if (!value || !ParseBool(value, opt.gpuScan)) return false;
    } else if (arg == "-debugTrack") {
      auto value = requireValue("-debugTrack");
      if (!value || !ParseValue(value, opt.debugTrack)) return false;
    } else if (arg == "-debugStep") {
      auto value = requireValue("-debugStep");
      if (!value || !ParseValue(value, opt.debugStep)) return false;
    } else if (arg == "-verbose") {
      auto value = requireValue("-verbose");
      if (!value || !ParseBool(value, opt.verbose)) return false;
    } else if (!arg.empty() && arg[0] == '-') {
      std::cerr << "Unknown option " << arg << "\n";
      return false;
    } else if (opt.gdmlFile.empty()) {
      opt.gdmlFile = arg;
    } else {
      std::cerr << "Unexpected positional argument " << arg << "\n";
      return false;
    }
  }

  if (opt.gdmlFile.empty()) {
    std::cerr << "Missing GDML file\n";
    return false;
  }
  if (opt.nTracks <= 0 || opt.maxSteps <= 0) {
    std::cerr << "Track and step counts must be positive\n";
    return false;
  }
  if (opt.physicsBoundaryInterval < 0) {
    std::cerr << "-physicsBoundaryInterval must be non-negative\n";
    return false;
  }
  if (opt.stepMax >= 0. && opt.stepMax < opt.stepMin) {
    std::cerr << "-stepMax must be >= stepMin\n";
    return false;
  }
  if (opt.stepMean == 0. || opt.stepMean < -1.) {
    std::cerr << "-stepMean must be positive or -1 for the automatic value\n";
    return false;
  }
  if (opt.safetyMean == 0. || opt.safetyMean < -1.) {
    std::cerr << "-safetyMean must be positive or -1 for the automatic value\n";
    return false;
  }
  if (opt.repeat <= 0) {
    std::cerr << "-repeat must be positive\n";
    return false;
  }
  if (opt.safetyBoundaryCheck) opt.stepModel = StepLimitModel::Exponential;
  if (opt.transportMode == TransportMode::Physics) opt.stepModel = StepLimitModel::Exponential;
#ifndef VECGEOM_DEVICE_INTERFACE
  if (opt.onGpu) {
    std::cerr << "-ongpu requires a CUDA-enabled build\n";
    return false;
  }
#endif
  if (opt.onGpu && !NavigatorSupportsGpu(opt.navigator)) {
    std::cerr << "-ongpu 1 is currently supported only with -navigator " << NavigatorName(NavigatorKind::IndexedBVH)
              << "\n";
    return false;
  }
  if (opt.bvhTraversalStats && !IsBVHNavigator(opt.navigator)) {
    std::cerr << "-bvhTraversalStats requires a BVH navigator\n";
    return false;
  }
  if (opt.absTol < 0. || opt.relTol < 0. || opt.normalTol < 0.) {
    std::cerr << "Tolerances must be non-negative\n";
    return false;
  }
  if (opt.debugStep >= 0 && opt.debugTrack < 0) {
    std::cerr << "-debugStep requires -debugTrack\n";
    return false;
  }
  if (opt.safetyBoundaryCheck && opt.debugTrack >= opt.nTracks) {
    std::cerr << "-debugTrack must be smaller than -ntracks for a Safety-boundary replay\n";
    return false;
  }
  if (opt.safetyBoundaryCheck && opt.debugStep >= opt.maxSteps) {
    std::cerr << "-debugStep must be smaller than -maxSteps for a Safety-boundary replay\n";
    return false;
  }
  return true;
}

uint64_t SplitMix64(uint64_t value)
{
  value += 0x9e3779b97f4a7c15ULL;
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
  return value ^ (value >> 31);
}

double UnitFromUint64(uint64_t value) { return static_cast<double>(value >> 11) * (1.0 / 9007199254740992.0); }

double DeterministicStepLimit(ReferenceData const &reference, int trackId, int stepId)
{
  auto const key   = (static_cast<uint64_t>(reference.seed) << 32) ^ (static_cast<uint64_t>(trackId) << 16) ^
                     static_cast<uint64_t>(stepId);
  auto const unit  = UnitFromUint64(SplitMix64(key));
  auto const range = reference.stepMax - reference.stepMin;
  if (reference.stepModel == StepLimitModel::Exponential) {
    // The finite cap avoids rare outliers dominating timing while retaining a
    // physics-like free-flight distribution over the useful range.
    auto const flight = -reference.stepMean * std::log1p(-unit);
    return reference.stepMin + std::min(flight, range);
  }
  return reference.stepMin + unit * range;
}

double EffectiveStepMean(Options const &opt, ReferenceData const &reference)
{
  if (opt.stepMean > 0.) return opt.stepMean;
  auto const fraction = reference.transportMode == TransportMode::Physics ? 0.002 : 0.01;
  return std::max(fraction * (reference.stepMax - reference.stepMin), 100. * vecgeom::kTolerance);
}

double EffectiveSafetyMean(Options const &opt, ReferenceData const &reference)
{
  if (opt.safetyMean > 0.) return opt.safetyMean;
  if (reference.stepModel == StepLimitModel::Exponential && reference.stepMean > 0.) return reference.stepMean;
  return std::max(0.01 * reference.stepMax, 100. * vecgeom::kTolerance);
}

double DeterministicSafetyLimit(ReferenceData const &reference, int trackId, int stepId, double mean)
{
  // A sampled interaction length is exponential for a fixed total cross section.
  // Use a separate stream from transport limits so the two workloads are independent.
  auto const key  = (static_cast<uint64_t>(reference.seed) << 32) ^ (static_cast<uint64_t>(trackId) << 16) ^
                    static_cast<uint64_t>(stepId) ^ 0x8f3f73b5cf1c9adeULL;
  auto const unit = UnitFromUint64(SplitMix64(key));
  return -mean * std::log1p(-unit);
}

Vector3D<Precision> DeterministicScatteredDirection(ReferenceData const &reference, int trackId, int stepId)
{
  uint64_t const base = (static_cast<uint64_t>(reference.seed) << 32) ^ (static_cast<uint64_t>(trackId) << 16) ^
                        static_cast<uint64_t>(stepId) ^ 0x632be59bd9b4e019ULL;
  for (uint64_t attempt = 0;; ++attempt) {
    auto const x = 2. * UnitFromUint64(SplitMix64(base + 3 * attempt)) - 1.;
    auto const y = 2. * UnitFromUint64(SplitMix64(base + 3 * attempt + 1)) - 1.;
    auto const z = 2. * UnitFromUint64(SplitMix64(base + 3 * attempt + 2)) - 1.;
    Vector3D<Precision> direction(x, y, z);
    auto const magnitude2 = direction.Mag2();
    if (magnitude2 > 0. && magnitude2 <= 1.) {
      direction *= 1. / std::sqrt(magnitude2);
      return direction;
    }
  }
}

uint64_t DigestCombine(uint64_t state, uint64_t value)
{
  value = SplitMix64(value);
  return state ^ (value + 0x9e3779b97f4a7c15ULL + (state << 6) + (state >> 2));
}

void DigestMixUInt64(Digest128 &digest, uint64_t value)
{
  digest.lo = DigestCombine(digest.lo, value);
  digest.hi = DigestCombine(digest.hi, value ^ 0xd6e8feb86659fd93ULL);
}

void DigestMixInt64(Digest128 &digest, int64_t value) { DigestMixUInt64(digest, static_cast<uint64_t>(value)); }

void DigestMixInt(Digest128 &digest, int value) { DigestMixInt64(digest, value); }

void DigestMixBool(Digest128 &digest, bool value)
{
  DigestMixUInt64(digest, value ? 0xf00df00df00df00dULL : 0x0bad0bad0bad0badULL);
}

void DigestMixDouble(Digest128 &digest, double value)
{
  if (value == 0.) value = 0.; // Canonicalize signed zero.
  uint64_t bits = 0;
  std::memcpy(&bits, &value, sizeof(bits));
  DigestMixUInt64(digest, bits);
}

void DigestMixVector(Digest128 &digest, Vector3D<Precision> const &value)
{
  DigestMixDouble(digest, value[0]);
  DigestMixDouble(digest, value[1]);
  DigestMixDouble(digest, value[2]);
}

void DigestMixString(Digest128 &digest, std::string const &value)
{
  DigestMixUInt64(digest, value.size());
  uint64_t chunk = 0;
  int shift      = 0;
  for (unsigned char c : value) {
    chunk |= static_cast<uint64_t>(c) << shift;
    shift += 8;
    if (shift == 64) {
      DigestMixUInt64(digest, chunk);
      chunk = 0;
      shift = 0;
    }
  }
  if (shift != 0) DigestMixUInt64(digest, chunk);
}

void DigestMixStep(Digest128 &digest, ReferenceData const &reference, StepRecord const &step, CompactDigestMode mode)
{
  DigestMixInt(digest, step.trackId);
  DigestMixInt(digest, step.stepId);
  if (mode == CompactDigestMode::Exact) DigestMixVector(digest, step.point);
  if (reference.compactDigestIncludesTransportMode) DigestMixVector(digest, step.direction);
  DigestMixDouble(digest, step.limit);
  // The default compact reference is topology-stable: it is meant to flag
  // changed states, boundaries, and paths without making large references fail
  // on tolerance-scale safety/step noise. Strict safety checks can still expand
  // and replay the track from its deterministic initial conditions.
  if (mode == CompactDigestMode::Exact) {
    DigestMixDouble(digest, step.safety);
    DigestMixDouble(digest, step.step);
  }
  DigestMixBool(digest, step.boundary);
  DigestMixBool(digest, step.outside);
  DigestMixBool(digest, step.inputBoundary);
  if (reference.compactDigestIncludesForcedBoundary) DigestMixBool(digest, step.forcedBoundary);
  if (reference.compactDigestIncludesBranchDecisions) {
    DigestMixBool(digest, step.distanceCalled);
    DigestMixBool(digest, step.directionChanged);
  }
  DigestMixString(digest, step.lastExitedPath);
  DigestMixString(digest, step.inPath);
  DigestMixString(digest, step.nextPath);
  DigestMixString(digest, step.outPath);
  DigestMixBool(digest, step.normalValid);
  if (mode == CompactDigestMode::Exact) {
    DigestMixVector(digest, step.normal);
    DigestMixDouble(digest, step.normalDotDir);
  }
}

Digest128 BeginTrackDigest(ReferenceData const &reference, TrackRecord const &track)
{
  Digest128 digest;
  DigestMixString(digest, reference.compactDigestMode == CompactDigestMode::ToleranceStable
                              ? "BVHNavigationBenchmark compact reference stable digest"
                              : "BVHNavigationBenchmark compact reference exact digest");
  DigestMixString(digest, reference.navigator);
  DigestMixUInt64(digest, reference.seed);
  DigestMixInt(digest, reference.maxSteps);
  DigestMixDouble(digest, reference.stepMin);
  DigestMixDouble(digest, reference.stepMax);
  if (reference.compactDigestIncludesStepModel) {
    DigestMixString(digest, StepLimitModelName(reference.stepModel));
    DigestMixDouble(digest, reference.stepMean);
  }
  if (reference.compactDigestIncludesTransportMode) DigestMixString(digest, TransportModeName(reference.transportMode));
  if (reference.compactDigestIncludesForcedBoundary) DigestMixInt(digest, reference.physicsBoundaryInterval);
  DigestMixBool(digest, reference.checkNormal);
  DigestMixInt(digest, track.id);
  DigestMixVector(digest, track.start);
  DigestMixVector(digest, track.direction);
  DigestMixString(digest, track.initialPath);
  return digest;
}

void FinishTrackDigest(Digest128 &digest, TrackRecord const &track)
{
  DigestMixInt(digest, track.nSteps);
  DigestMixBool(digest, track.outsideAtEnd);
}

std::string DigestString(Digest128 const &digest)
{
  std::ostringstream out;
  out << std::hex << std::setfill('0') << std::setw(16) << digest.lo << std::setw(16) << digest.hi;
  return out.str();
}

int TrackStepCount(TrackRecord const &track)
{
  return track.steps.empty() ? track.nSteps : static_cast<int>(track.steps.size());
}

std::string StatePath(NavigationState const &state)
{
  if (state.IsOutside()) return "outside";

  // Child-index paths can be reconstructed on another branch for isolated
  // safety and distance call replay.
  std::list<unsigned int> indices;
  state.GetPathAsListOfIndices(indices);
  std::ostringstream out;
  for (auto index : indices) {
    out << '/' << index;
  }
  return out.str();
}

std::string LastExitedPath(NavigationState const &state)
{
  if (state.GetLastExited() == nullptr) return "none";
  NavigationState lastExited;
  lastExited.SetNavIndex(state.GetLastExitedState());
  return StatePath(lastExited);
}

bool ResetStateFromPath(VPlacedVolume const *world, std::string const &path, NavigationState &state)
{
  state.Clear();
  if (path == "outside") return false;

  std::list<unsigned int> indices;
  std::istringstream input(path);
  std::string item;
  while (std::getline(input, item, '/')) {
    if (item.empty()) continue;
    char *end        = nullptr;
    auto const value = std::strtoul(item.c_str(), &end, 10);
    if (end == item.c_str() || *end != '\0') return false;
    indices.push_back(static_cast<unsigned int>(value));
  }
  if (indices.empty() || indices.front() != 0) return false;

  state.ResetPathFromListOfIndices(world, indices);
  return StatePath(state) == path;
}

bool ResetStepInputState(VPlacedVolume const *world, StepRecord const &step, NavigationState &state)
{
  if (!ResetStateFromPath(world, step.inPath, state)) return false;
  state.SetBoundaryState(step.inputBoundary);
  if (!step.lastExitedPath.empty() && step.lastExitedPath != "none") {
    NavigationState lastExited;
    if (!ResetStateFromPath(world, step.lastExitedPath, lastExited)) return false;
    state.SetLastExited(lastExited.GetState());
  }
  return true;
}

bool Close(double a, double b, double absTol, double relTol)
{
  auto const scale = std::max({1.0, std::abs(a), std::abs(b)});
  return std::abs(a - b) <= absTol + relTol * scale;
}

double EffectiveSafety(double safety) { return std::max(0.0, safety); }

bool SafetyAccepted(double actual, double expected, double absTol, double relTol, bool strictSafety)
{
  return strictSafety ? Close(actual, expected, absTol, relTol) : !std::isnan(actual);
}

bool LimitedSafetyAccepted(double actual, double expected, double limit, double absTol, double relTol,
                           bool strictSafety)
{
  if (!strictSafety) return !std::isnan(actual);
  return Close(std::min(EffectiveSafety(actual), limit), std::min(EffectiveSafety(expected), limit), absTol, relTol);
}

bool SafetyWithinBoundaryDistance(double safety, double step, bool boundary, double absTol, double relTol)
{
  if (std::isnan(safety)) return false;
  if (!boundary) return true;
  auto const effectiveSafety = EffectiveSafety(safety);
  auto const effectiveStep   = std::max(0.0, step);
  auto const scale           = std::max({1.0, effectiveSafety, effectiveStep});
  return effectiveSafety <= effectiveStep + absTol + relTol * scale;
}

int LimitedSafetyChange(double actual, double expected, double limit, double absTol, double relTol)
{
  auto const actualEffective   = std::min(EffectiveSafety(actual), limit);
  auto const expectedEffective = std::min(EffectiveSafety(expected), limit);
  if (Close(actualEffective, expectedEffective, absTol, relTol)) return 0;
  return actualEffective < expectedEffective ? -1 : 1;
}

#ifdef VECGEOM_DEVICE_INTERFACE
bool IsZeroReferenceStep(double step) { return std::abs(step) < 10000. * vecgeom::kToleranceStrict<Precision>; }
#endif

bool Close(Vector3D<Precision> const &a, Vector3D<Precision> const &b, double absTol, double relTol)
{
  return Close(a[0], b[0], absTol, relTol) && Close(a[1], b[1], absTol, relTol) && Close(a[2], b[2], absTol, relTol);
}

char const *BoolLabel(bool value) { return value ? "true" : "false"; }

#ifdef VECGEOM_DEVICE_INTERFACE
char const *InsideLabel(vecgeom::EnumInside inside)
{
  if (inside == vecgeom::kInside) return "inside";
  if (inside == vecgeom::kSurface) return "surface";
  if (inside == vecgeom::kOutside) return "outside";
  return "unknown";
}
#endif

std::string FormatVec(Vector3D<Precision> const &value)
{
  std::ostringstream out;
  out << std::setprecision(17) << "(" << value[0] << ", " << value[1] << ", " << value[2] << ")";
  return out.str();
}

void PrintBooleanOperands(char const *prefix, VPlacedVolume const *placed);

void PrintStateDetails(char const *label, NavigationState const &state)
{
  std::cout << label << "_state path=" << StatePath(state);
  if (state.IsOutside()) {
    std::cout << " outside=true\n";
    return;
  }
  std::cout << " level=" << int(state.GetLevel()) << " current_level=" << int(state.GetCurrentLevel()) << "\n";
  for (int level = 0; level < int(state.GetCurrentLevel()); ++level) {
    auto const *placed = state.At(level);
    if (placed == nullptr) {
      std::cout << "  level=" << level << " placed=null value=" << state.ValueAt(level) << "\n";
      continue;
    }
    auto const *logical  = placed->GetLogicalVolume();
    auto const *unplaced = placed->GetUnplacedVolume();
    std::cout << "  level=" << level << " value=" << state.ValueAt(level) << " child=" << placed->GetChildId()
              << " placed_id=" << placed->id() << " placed=" << placed->GetLabel() << " logical_id=" << logical->id()
              << " logical=" << logical->GetLabel() << " daughters=" << logical->GetDaughters().size()
              << " placed_type=" << typeid(*placed).name() << " unplaced_type=" << typeid(*unplaced).name() << "\n";
    PrintBooleanOperands("level", placed);
    if (logical->GetDaughters().size() > 0 && logical->GetDaughters().size() <= 64) {
      for (std::size_t idaughter = 0; idaughter < logical->GetDaughters().size(); ++idaughter) {
        auto const *daughter         = logical->GetDaughters()[idaughter];
        auto const *daughterUnplaced = daughter->GetUnplacedVolume();
        std::cout << "    daughter=" << idaughter << " placed_id=" << daughter->id()
                  << " child=" << daughter->GetChildId() << " placed=" << daughter->GetLabel()
                  << " logical_id=" << daughter->GetLogicalVolume()->id()
                  << " logical=" << daughter->GetLogicalVolume()->GetLabel()
                  << " placed_type=" << typeid(*daughter).name()
                  << " unplaced_type=" << typeid(*daughterUnplaced).name() << "\n";
        PrintBooleanOperands("daughter", daughter);
      }
    }
  }
}

void PrintBooleanOperands(char const *prefix, VPlacedVolume const *placed)
{
  auto const *unplaced = placed->GetUnplacedVolume();
  auto printOperand    = [](char const *name, VPlacedVolume const *operand) {
    auto const *operandUnplaced = operand->GetUnplacedVolume();
    std::cout << "      " << name << "_placed_id=" << operand->id() << " " << name << "_placed=" << operand->GetLabel()
              << " " << name << "_logical_id=" << operand->GetLogicalVolume()->id() << " " << name
              << "_logical=" << operand->GetLogicalVolume()->GetLabel() << " " << name
              << "_placed_type=" << typeid(*operand).name() << " " << name
              << "_unplaced_type=" << typeid(*operandUnplaced).name() << "\n";
  };

  if (auto const *boolean = dynamic_cast<UnplacedBooleanVolume<kUnion> const *>(unplaced)) {
    std::cout << "      " << prefix << "_boolean_op=union\n";
    printOperand("left", boolean->GetLeft());
    printOperand("right", boolean->GetRight());
  } else if (auto const *boolean = dynamic_cast<UnplacedBooleanVolume<kIntersection> const *>(unplaced)) {
    std::cout << "      " << prefix << "_boolean_op=intersection\n";
    printOperand("left", boolean->GetLeft());
    printOperand("right", boolean->GetRight());
  } else if (auto const *boolean = dynamic_cast<UnplacedBooleanVolume<kSubtraction> const *>(unplaced)) {
    std::cout << "      " << prefix << "_boolean_op=subtraction\n";
    printOperand("left", boolean->GetLeft());
    printOperand("right", boolean->GetRight());
  }
}

#ifdef VECGEOM_DEVICE_INTERFACE
void PrintCandidateProbe(char const *label, NavigationState const &state, char const *sample,
                         Vector3D<Precision> const &point, Vector3D<Precision> const &direction, Precision stepLimit)
{
  std::cout << label << "_probe sample=" << sample << " path=" << StatePath(state);
  if (state.IsOutside() || state.Top() == nullptr) {
    std::cout << " outside_state=true\n";
    return;
  }

  Transformation3D matrix;
  state.TopMatrix(matrix);
  auto const localPoint = matrix.Transform(point);
  auto const localDir   = matrix.TransformDirection(direction);
  auto const *volume    = state.Top()->GetUnplacedVolume();
  auto const inside     = volume->Inside(localPoint);
  auto const d2in       = volume->DistanceToIn(localPoint, localDir, stepLimit);
  auto const d2out      = volume->DistanceToOut(localPoint, localDir, stepLimit);
  std::cout << " child=" << state.Top()->GetChildId() << " placed_id=" << state.Top()->id()
            << " placed=" << state.Top()->GetLabel() << " local_point=" << FormatVec(localPoint)
            << " local_dir=" << FormatVec(localDir) << " inside=" << InsideLabel(inside)
            << " d2in=" << std::setprecision(17) << d2in << " d2out=" << d2out << "\n";
}
#endif

// Explain a BVH Safety change by comparing the globally nearest primitive
// lower bound with the subset whose mapped AABBs are relevant to the query.
void PrintBVHSafetyProbe(NavigationState const &state, Vector3D<Precision> const &point, Precision limit)
{
  if (state.IsOutside() || state.Top() == nullptr || state.Top()->GetDaughters().size() == 0) return;

  Transformation3D matrix;
  state.TopMatrix(matrix);
  auto const localPoint = matrix.Transform(point);
  auto const *logical   = state.Top()->GetLogicalVolume();
  auto const *bvh       = vecgeom::BVHManager::GetBVH(logical->id());
  if (bvh == nullptr) return;

  Precision nearestSafety = vecgeom::kInfLength;
  int nearestDaughter     = -1;
  for (std::size_t daughterId = 0; daughterId < logical->GetDaughters().size(); ++daughterId) {
    auto const safety = logical->GetDaughters()[daughterId]->SafetyToIn(localPoint);
    if (safety < nearestSafety) {
      nearestSafety   = safety;
      nearestDaughter = static_cast<int>(daughterId);
    }
  }
  if (nearestDaughter < 0) {
    std::cout << "bvh_safety_probe logical_id=" << logical->id() << " logical=" << logical->GetLabel()
              << " local_point=" << FormatVec(localPoint) << " nearest_daughter=none\n";
    return;
  }

  Precision nearestBoxSafety  = vecgeom::kInfLength;
  int nearestBox              = -1;
  Precision daughterBoxSafety = vecgeom::kInfLength;
  std::vector<Precision> mappedBoxSafety(logical->GetDaughters().size(), vecgeom::kInfLength);
  for (int boxId = 0; boxId < bvh->GetRootNChild(); ++boxId) {
    auto const boxSafety = bvh->GetAABBs()[boxId].Safety(localPoint);
    if (boxSafety < nearestBoxSafety) {
      nearestBoxSafety = boxSafety;
      nearestBox       = boxId;
    }
    auto const daughterId       = bvh->GetDaughterId(boxId);
    mappedBoxSafety[daughterId] = std::min(mappedBoxSafety[daughterId], Precision(boxSafety));
    if (daughterId == nearestDaughter) daughterBoxSafety = std::min(daughterBoxSafety, Precision(boxSafety));
  }

  Precision nearestEligibleSafety = vecgeom::kInfLength;
  int nearestEligibleDaughter     = -1;
  for (std::size_t daughterId = 0; daughterId < logical->GetDaughters().size(); ++daughterId) {
    if (mappedBoxSafety[daughterId] > limit) continue;
    auto const safety = logical->GetDaughters()[daughterId]->SafetyToIn(localPoint);
    if (safety < nearestEligibleSafety) {
      nearestEligibleSafety   = safety;
      nearestEligibleDaughter = static_cast<int>(daughterId);
    }
  }

  int originalDaughters     = 0;
  auto const *originalBoxes = vecgeom::ABBoxManager<Precision>::Instance().GetABBoxes(logical, originalDaughters);
  VECGEOM_ASSERT(originalDaughters == static_cast<int>(logical->GetDaughters().size()));
  auto const originalBoxSafety  = originalBoxes
                                      ? Precision(vecgeom::AABB<Precision>(originalBoxes[2 * nearestDaughter],
                                                                           originalBoxes[2 * nearestDaughter + 1])
                                                      .Safety(localPoint))
                                      : vecgeom::kInfLength;
  auto const *daughter          = logical->GetDaughters()[nearestDaughter];
  auto const nearestBoxDaughter = bvh->GetDaughterId(nearestBox);
  auto const nearestBoxPrimitiveSafety = logical->GetDaughters()[nearestBoxDaughter]->SafetyToIn(localPoint);
  std::cout << "bvh_safety_probe logical_id=" << logical->id() << " logical=" << logical->GetLabel()
            << " local_point=" << FormatVec(localPoint) << " primitive_boxes=" << bvh->GetRootNChild()
            << " daughters=" << bvh->GetRootNDaughter() << " nearest_daughter=" << nearestDaughter
            << " nearest_placed=" << daughter->GetLabel() << " primitive_safety=" << std::setprecision(17)
            << nearestSafety << " nearest_mapped_box_safety=" << daughterBoxSafety << " nearest_box=" << nearestBox
            << " nearest_box_daughter=" << nearestBoxDaughter << " nearest_box_safety=" << nearestBoxSafety
            << " nearest_box_primitive_safety=" << nearestBoxPrimitiveSafety
            << " original_aabb_available=" << (originalBoxes != nullptr)
            << " original_aabb_safety=" << originalBoxSafety << " query_limit=" << limit
            << " nearest_eligible_daughter=" << nearestEligibleDaughter
            << " nearest_eligible_safety=" << nearestEligibleSafety << "\n";
  for (int boxId = 0; boxId < bvh->GetRootNChild(); ++boxId) {
    if (bvh->GetDaughterId(boxId) != nearestDaughter) continue;
    auto const &box = bvh->GetAABBs()[boxId];
    std::cout << "  mapped_box=" << boxId << " safety=" << box.Safety(localPoint) << " min=" << FormatVec(box.Min())
              << " max=" << FormatVec(box.Max()) << "\n";
  }
}

void PrintSafetyBoundaryReplayStep(int trackId, int stepId, NavigationState const &state,
                                   NavigationState const &boundaryState, NavigationState const &relocatedState,
                                   Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                                   bool safetyCalled, Precision safety, Precision boundaryDistance, bool detailed)
{
  std::cout << "safety_boundary_replay track=" << trackId << " step=" << stepId
            << " input_boundary=" << (state.IsOnBoundary() ? 1 : 0) << " safety_called=" << (safetyCalled ? 1 : 0);
  if (safetyCalled) std::cout << " safety=" << std::setprecision(17) << safety;
  std::cout << " boundary_distance=" << std::setprecision(17) << boundaryDistance << " point=" << FormatVec(point)
            << " direction=" << FormatVec(direction) << " input_path=" << StatePath(state)
            << " boundary_path=" << StatePath(boundaryState) << " relocated_path=" << StatePath(relocatedState) << "\n";
  if (!detailed) return;

  PrintStateDetails("safety_boundary_input", state);
  PrintStateDetails("safety_boundary_boundary", boundaryState);
  PrintStateDetails("safety_boundary_relocated", relocatedState);

  if (state.IsOutside() || state.Top() == nullptr || boundaryState.IsOutside() || boundaryState.Top() == nullptr ||
      boundaryState.GetCurrentLevel() != state.GetCurrentLevel() + 1 ||
      boundaryState.At(state.GetCurrentLevel() - 1) != state.Top())
    return;

  Transformation3D matrix;
  state.TopMatrix(matrix);
  auto const localPoint = matrix.Transform(point);
  auto const localDir   = matrix.TransformDirection(direction);
  auto const *candidate = boundaryState.Top();
  Vector3D<Precision> candidateLocalPoint;
  auto const contains          = candidate->Contains(localPoint, candidateLocalPoint);
  auto const candidateLocalDir = candidate->GetTransformation()->TransformDirection(localDir);
  auto const *unplaced         = candidate->GetUnplacedVolume();
  std::cout << "safety_boundary_candidate placed_id=" << candidate->id() << " child=" << candidate->GetChildId()
            << " placed=" << candidate->GetLabel() << " logical_id=" << candidate->GetLogicalVolume()->id()
            << " logical=" << candidate->GetLogicalVolume()->GetLabel() << " placed_type=" << typeid(*candidate).name()
            << " unplaced_type=" << typeid(*unplaced).name() << " mother_local_point=" << FormatVec(localPoint)
            << " mother_local_direction=" << FormatVec(localDir)
            << " placed_inside=" << static_cast<int>(candidate->Inside(localPoint)) << " contains=" << contains
            << " placed_safety_to_in=" << candidate->SafetyToIn(localPoint)
            << " placed_distance_to_in=" << candidate->DistanceToIn(localPoint, localDir, vecgeom::kInfLength)
            << " candidate_local_point=" << FormatVec(candidateLocalPoint)
            << " candidate_local_direction=" << FormatVec(candidateLocalDir)
            << " unplaced_inside=" << static_cast<int>(unplaced->Inside(candidateLocalPoint))
            << " unplaced_safety_to_in=" << unplaced->SafetyToIn(candidateLocalPoint) << " unplaced_distance_to_in="
            << unplaced->DistanceToIn(candidateLocalPoint, candidateLocalDir, vecgeom::kInfLength) << "\n";
}

double StepChecksum(StepRecord const &step)
{
  // Keep this aligned with the default full-reference contract: lower safety is
  // conservative and accepted, so compact checksums must not fail only because a
  // candidate set reports a smaller safety.
  double checksum = step.step;
  checksum += step.boundary ? 17. : 0.;
  checksum += step.outside ? 31. : 0.;
  checksum += step.normalValid ? step.normalDotDir : 0.;
  checksum += 0.125 * (step.normal[0] + 2. * step.normal[1] + 3. * step.normal[2]);
  return checksum;
}

void AddStepChecksum(double &checksum, int stepIndex, StepRecord const &step)
{
  checksum += static_cast<double>(stepIndex + 1) * StepChecksum(step);
}

double TrackChecksum(std::vector<StepRecord> const &steps)
{
  double checksum = 0.;
  for (std::size_t i = 0; i < steps.size(); ++i) {
    AddStepChecksum(checksum, static_cast<int>(i), steps[i]);
  }
  return checksum;
}

template <typename Navigator>
struct NavigatorAdapter;

template <typename Navigator>
struct StaticNavigatorAdapter {
  static bool Locate(VPlacedVolume const *world, Vector3D<Precision> const &point, NavigationState &state)
  {
    state.Clear();
    state.Push(world);
    Transformation3D matrix;
    state.TopMatrix(matrix);
    auto const localPoint = matrix.Transform(point);
    auto const *volume    = Navigator::LocatePointInNavState(localPoint, state, true);
    return volume != nullptr && !state.IsOutside();
  }

  static Precision ComputeSafety(Vector3D<Precision> const &point, NavigationState const &state, Precision stepLimit)
  {
    if (state.IsOnBoundary()) return Precision(0.);
    return Navigator::ComputeSafety(point, state, stepLimit);
  }

  static Precision ComputeStepAndStates(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                                        Precision stepLimit, NavigationState const &state,
                                        NavigationState &boundaryState, NavigationState &relocatedState)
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

template <>
struct NavigatorAdapter<BVHNavigator> : StaticNavigatorAdapter<BVHNavigator> {
  static char const *Name() { return "indexed_bvh"; }
  static void Init(VPlacedVolume const *) { vecgeom::BVHManager::Init(); }
  static bool SupportsGpu() { return true; }
};

template <>
struct NavigatorAdapter<LoopNavigator> : StaticNavigatorAdapter<LoopNavigator> {
  static char const *Name() { return "loop"; }
  static void Init(VPlacedVolume const *) {}
  static bool SupportsGpu() { return false; }
};

template <typename Navigator>
struct InstanceNavigatorAdapter {
  static vecgeom::VNavigator const *Instance() { return Navigator::Instance(); }

  static bool Locate(VPlacedVolume const *world, Vector3D<Precision> const &point, NavigationState &state)
  {
    state.Clear();
    auto const *volume = vecgeom::GlobalLocator::LocateGlobalPoint(world, point, state, true);
    return volume != nullptr && !state.IsOutside();
  }

  static Precision ComputeSafety(Vector3D<Precision> const &point, NavigationState const &state, Precision stepLimit)
  {
    (void)stepLimit;
    if (state.IsOnBoundary()) return Precision(0.);
    auto const *estimator = Instance()->GetSafetyEstimator();
    return estimator != nullptr ? estimator->ComputeSafety(point, state) : vecgeom::kInfLength;
  }

  static Precision ComputeStepAndStates(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                                        Precision stepLimit, NavigationState const &state,
                                        NavigationState &boundaryState, NavigationState &relocatedState)
  {
    auto const *navigator = Instance();
    auto const step       = navigator->ComputeStep(point, direction, stepLimit, state, boundaryState);
    boundaryState.CopyTo(&relocatedState);
    if (boundaryState.IsOnBoundary()) {
      NavigationState propagatedState;
      (void)navigator->ComputeStepAndPropagatedState(point, direction, stepLimit, state, propagatedState);
      propagatedState.CopyTo(&relocatedState);
    }
    return step;
  }

  static void Init(VPlacedVolume const *) {}
  static bool SupportsGpu() { return false; }
};

template <>
struct NavigatorAdapter<vecgeom::NewSimpleNavigator<>> : InstanceNavigatorAdapter<vecgeom::NewSimpleNavigator<>> {
  static char const *Name() { return "new_simple"; }
};

template <>
struct NavigatorAdapter<vecgeom::SimpleABBoxNavigator<>> : InstanceNavigatorAdapter<vecgeom::SimpleABBoxNavigator<>> {
  static char const *Name() { return "simple_abbox"; }
};

template <>
struct NavigatorAdapter<vecgeom::HybridNavigator<>> : InstanceNavigatorAdapter<vecgeom::HybridNavigator<>> {
  static char const *Name() { return "hybrid"; }

  static void Init(VPlacedVolume const *)
  {
    for (auto &item : vecgeom::GeoManager::Instance().GetLogicalVolumesMap()) {
      vecgeom::HybridManager2::Instance().InitStructure(item.second);
    }
  }
};

template <typename Navigator>
bool Locate(VPlacedVolume const *world, Vector3D<Precision> const &point, NavigationState &state)
{
  return NavigatorAdapter<Navigator>::Locate(world, point, state);
}

template <typename Navigator>
void AdvanceState(Vector3D<Precision> const &point, Vector3D<Precision> const &direction, double stepLimit,
                  NavigationState const &state, bool checkNormal, StepRecord &rec, NavigationState &nextState)
{
  NavigationState boundaryState;
  bvhnavbench::NavigationStepResult result;
  bvhnavbench::AdvanceTransportStep<NavigatorAdapter<Navigator>>(point, direction, stepLimit, state, checkNormal,
                                                                 result, nextState, &boundaryState);
  rec.direction        = direction;
  rec.safety           = result.safety;
  rec.step             = result.step;
  rec.boundary         = result.boundary != 0;
  rec.outside          = result.outside != 0;
  rec.normalValid      = result.normalValid != 0;
  rec.normal           = {result.normal[0], result.normal[1], result.normal[2]};
  rec.normalDotDir     = result.normalDotDir;
  rec.distanceCalled   = result.distanceCalled != 0;
  rec.directionChanged = result.directionChanged != 0;
  rec.nextPath         = StatePath(boundaryState);
  rec.outPath          = StatePath(nextState);
}

template <typename Navigator>
void AdvanceTransportState(ReferenceData const &reference, Vector3D<Precision> const &point,
                           Vector3D<Precision> &direction, double stepLimit, NavigationState const &state,
                           bool checkNormal, StepRecord &rec, NavigationState &nextState)
{
  if (reference.transportMode == TransportMode::Navigation) {
    AdvanceState<Navigator>(point, direction, stepLimit, state, checkNormal, rec, nextState);
    return;
  }

  auto const scatteredDirection = DeterministicScatteredDirection(reference, rec.trackId, rec.stepId);
  NavigationState boundaryState;
  bvhnavbench::NavigationStepResult result;
  Vector3D<Precision> nextDirection;
  bvhnavbench::AdvancePhysicsTransportStep<NavigatorAdapter<Navigator>>(point, direction, scatteredDirection, stepLimit,
                                                                        rec.forcedBoundary, state, checkNormal, result,
                                                                        nextState, nextDirection, &boundaryState);
  rec.direction        = direction;
  rec.safety           = result.safety;
  rec.step             = result.step;
  rec.boundary         = result.boundary != 0;
  rec.outside          = result.outside != 0;
  rec.normalValid      = result.normalValid != 0;
  rec.normal           = {result.normal[0], result.normal[1], result.normal[2]};
  rec.normalDotDir     = result.normalDotDir;
  rec.distanceCalled   = result.distanceCalled != 0;
  rec.directionChanged = result.directionChanged != 0;
  rec.nextPath         = StatePath(boundaryState);
  rec.outPath          = StatePath(nextState);
  direction            = nextDirection;
}

Vector3D<Precision> RandomUnit(std::mt19937_64 &rng)
{
  std::uniform_real_distribution<double> unit(-1., 1.);
  for (;;) {
    Vector3D<Precision> direction(unit(rng), unit(rng), unit(rng));
    auto const mag2 = direction.Mag2();
    if (mag2 > 0. && mag2 <= 1.) {
      direction *= 1. / std::sqrt(mag2);
      return direction;
    }
  }
}

double WorldDiagonal(VPlacedVolume const *world)
{
  Vector3D<Precision> lower, upper;
  world->GetUnplacedVolume()->Extent(lower, upper);
  return (upper - lower).Mag();
}

double EffectiveSafetyBoundaryStepMean(Options const &opt, double stepMin, double stepMax)
{
  if (opt.stepMean > 0.) return opt.stepMean;
  // Dense free flights probe Safety from many nearby points before the next
  // boundary crossing. This is ten times shorter than physics mode.
  return std::max(0.0002 * (stepMax - stepMin), 100. * vecgeom::kTolerance);
}

template <typename Navigator>
SafetyBoundaryCheckStats RunSafetyBoundaryCheck(VPlacedVolume const *world, Options const &opt, double &stepMean)
{
  SafetyBoundaryCheckStats stats;
  Vector3D<Precision> lower, upper;
  world->GetUnplacedVolume()->Extent(lower, upper);

  ReferenceData sampling;
  sampling.seed    = opt.seed;
  sampling.stepMin = std::min(opt.stepMin, opt.stepMax >= 0. ? opt.stepMax : std::max(WorldDiagonal(world) * 0.05, 1.));
  sampling.stepMax = opt.stepMax >= 0. ? opt.stepMax : std::max(WorldDiagonal(world) * 0.05, 1.);
  sampling.stepMean  = EffectiveSafetyBoundaryStepMean(opt, sampling.stepMin, sampling.stepMax);
  sampling.stepModel = StepLimitModel::Exponential;
  stepMean           = sampling.stepMean;

  std::mt19937_64 rng(opt.seed);
  std::uniform_real_distribution<double> unit(0., 1.);
  auto const maxTrials = std::max(1000, opt.nTracks * 200);

  int trials = 0;
  while (stats.tracks < opt.nTracks && trials++ < maxTrials) {
    Vector3D<Precision> const localPoint(lower[0] + unit(rng) * (upper[0] - lower[0]),
                                         lower[1] + unit(rng) * (upper[1] - lower[1]),
                                         lower[2] + unit(rng) * (upper[2] - lower[2]));
    Vector3D<Precision> currentPoint = world->GetTransformation()->InverseTransform(localPoint);

    NavigationState state;
    if (!Locate<Navigator>(world, currentPoint, state)) continue;

    int const trackId = stats.tracks++;
    auto direction    = world->GetTransformation()->InverseTransformDirection(RandomUnit(rng));
    direction.Normalize();

    // Recreate the accepted-track sampling stream, but propagate only the
    // requested replay track.
    if (opt.debugTrack >= 0 && trackId != opt.debugTrack) continue;
    if (opt.debugTrack >= 0) stats.replayTrackFound = true;

    for (int stepId = 0; stepId < opt.maxSteps && !state.IsOutside(); ++stepId) {
      ++stats.steps;
      bool const replayThisStep = trackId == opt.debugTrack && (opt.debugStep < 0 || stepId == opt.debugStep);

      if (state.IsOnBoundary()) {
        // The first step after relocation must not query Safety.
        double const physicsStep = DeterministicStepLimit(sampling, trackId, stepId);
        NavigationState boundaryState;
        NavigationState relocatedState;
        auto const step = NavigatorAdapter<Navigator>::ComputeStepAndStates(currentPoint, direction, physicsStep, state,
                                                                            boundaryState, relocatedState);
        ++stats.boundaryInputSteps;
        if (replayThisStep) {
          stats.replayStepFound = true;
          PrintSafetyBoundaryReplayStep(trackId, stepId, state, boundaryState, relocatedState, currentPoint, direction,
                                        false, 0., step, opt.debugStep >= 0);
        }
        currentPoint += step * direction;
        state = relocatedState;
        if (boundaryState.IsOnBoundary()) {
          ++stats.boundarySteps;
        } else {
          ++stats.physicsSteps;
          direction = DeterministicScatteredDirection(sampling, trackId, stepId);
        }
        if (replayThisStep && opt.debugStep >= 0) break;
        continue;
      }

      auto const safety = NavigatorAdapter<Navigator>::ComputeSafety(currentPoint, state, vecgeom::kInfLength);
      NavigationState boundaryState;
      NavigationState relocatedState;
      auto const boundaryDistance = NavigatorAdapter<Navigator>::ComputeStepAndStates(
          currentPoint, direction, vecgeom::kInfLength, state, boundaryState, relocatedState);
      ++stats.safetyChecks;
      if (replayThisStep) {
        stats.replayStepFound = true;
        PrintSafetyBoundaryReplayStep(trackId, stepId, state, boundaryState, relocatedState, currentPoint, direction,
                                      true, safety, boundaryDistance, opt.debugStep >= 0);
        if constexpr (std::is_same_v<Navigator, BVHNavigator>) {
          if (opt.debugStep >= 0) PrintBVHSafetyProbe(state, currentPoint, vecgeom::kInfLength);
        }
      }

      if (!boundaryState.IsOnBoundary() || !std::isfinite(boundaryDistance) || boundaryDistance < 0.) {
        ++stats.distanceFailures;
        if (stats.firstDistanceFailureTrack < 0) {
          stats.firstDistanceFailureTrack = trackId;
          stats.firstDistanceFailureStep  = stepId;
        }
        if (replayThisStep) std::cout.flush();
        std::cerr << "Safety boundary check could not find a finite boundary for track " << trackId << " step "
                  << stepId << " point " << FormatVec(currentPoint) << " path " << StatePath(state) << "\n";
        break;
      }

      if (!SafetyWithinBoundaryDistance(safety, boundaryDistance, true, opt.absTol, opt.relTol)) {
        ++stats.violations;
        auto const excess = EffectiveSafety(safety) - std::max(0., static_cast<double>(boundaryDistance));
        if (std::isfinite(excess)) stats.maxSafetyExcess = std::max(stats.maxSafetyExcess, excess);
        if (stats.firstViolationTrack < 0) {
          stats.firstViolationTrack = trackId;
          stats.firstViolationStep  = stepId;
          stats.firstSafety         = safety;
          stats.firstBoundary       = boundaryDistance;
          stats.firstPoint          = currentPoint;
          stats.firstDirection      = direction;
          stats.firstPath           = StatePath(state);
        }
        if (replayThisStep) std::cout.flush();
        // The state cannot be propagated reliably after Safety has crossed the
        // independently computed boundary. Continue with a fresh track.
        break;
      }

      // Sample physics only after validating Safety and the linear boundary
      // distance from the same point, direction, and navigation state.
      double const physicsStep = DeterministicStepLimit(sampling, trackId, stepId);
      if (physicsStep < safety) {
        currentPoint += physicsStep * direction;
        direction = DeterministicScatteredDirection(sampling, trackId, stepId);
        ++stats.physicsSteps;
      } else {
        currentPoint += boundaryDistance * direction;
        state = relocatedState;
        ++stats.boundarySteps;
      }
      if (replayThisStep && opt.debugStep >= 0) break;
    }
    if (opt.debugTrack >= 0) break;
  }

  if (opt.debugTrack >= 0 && !stats.replayTrackFound) {
    ++stats.distanceFailures;
    std::cerr << "Safety boundary replay could not generate track " << opt.debugTrack << " after " << trials
              << " trials\n";
  } else if (opt.debugStep >= 0 && !stats.replayStepFound) {
    ++stats.distanceFailures;
    std::cerr << "Safety boundary replay track " << opt.debugTrack << " did not reach step " << opt.debugStep << "\n";
  } else if (opt.debugTrack < 0 && stats.tracks != opt.nTracks) {
    ++stats.distanceFailures;
    std::cerr << "Safety boundary check generated only " << stats.tracks << " tracks after " << trials << " trials\n";
  }
  return stats;
}

template <typename Navigator>
bool GenerateReference(VPlacedVolume const *world, Options const &opt, ReferenceData &reference)
{
  reference.gdmlFile                = opt.gdmlFile;
  reference.navigator               = NavigatorAdapter<Navigator>::Name();
  reference.format                  = EffectiveReferenceFormat(opt);
  reference.transportMode           = opt.transportMode;
  reference.seed                    = opt.seed;
  reference.maxSteps                = opt.maxSteps;
  reference.physicsBoundaryInterval = opt.transportMode == TransportMode::Physics ? opt.physicsBoundaryInterval : 0;
  reference.checkNormal             = opt.checkNormal;
  reference.stepModel               = opt.stepModel;
  reference.compactDigestIncludesStepModel = true;
  reference.tracks.clear();

  Vector3D<Precision> lower, upper;
  world->GetUnplacedVolume()->Extent(lower, upper);

  std::mt19937_64 rng(opt.seed);
  std::uniform_real_distribution<double> unit(0., 1.);
  auto const diag      = WorldDiagonal(world);
  auto const stepMax   = opt.stepMax >= 0. ? opt.stepMax : std::max(diag * 0.05, 1.0);
  auto const stepMin   = std::min(opt.stepMin, stepMax);
  reference.stepMin    = stepMin;
  reference.stepMax    = stepMax;
  reference.stepMean   = reference.stepModel == StepLimitModel::Exponential ? EffectiveStepMean(opt, reference) : -1.;
  reference.safetyMean = EffectiveSafetyMean(opt, reference);
  reference.hasLimitedSafetyReference = reference.format == ReferenceFormat::Full;
  auto const maxTrials                = std::max(1000, opt.nTracks * 200);

  int trials = 0;
  while (static_cast<int>(reference.tracks.size()) < opt.nTracks && trials++ < maxTrials) {
    Vector3D<Precision> localPoint(lower[0] + unit(rng) * (upper[0] - lower[0]),
                                   lower[1] + unit(rng) * (upper[1] - lower[1]),
                                   lower[2] + unit(rng) * (upper[2] - lower[2]));
    auto const point = world->GetTransformation()->InverseTransform(localPoint);

    NavigationState state;
    if (!Locate<Navigator>(world, point, state)) continue;

    TrackRecord track;
    track.id        = static_cast<int>(reference.tracks.size());
    track.start     = point;
    track.direction = world->GetTransformation()->InverseTransformDirection(RandomUnit(rng));
    track.direction.Normalize();
    track.initialPath = StatePath(state);
    track.digest      = BeginTrackDigest(reference, track);

    Vector3D<Precision> currentPoint     = track.start;
    Vector3D<Precision> currentDirection = track.direction;
    int stepsWithoutBoundary             = 0;
    for (int stepId = 0; stepId < opt.maxSteps && !state.IsOutside(); ++stepId) {
      double const limit = DeterministicStepLimit(reference, track.id, stepId);

      StepRecord rec;
      rec.trackId       = track.id;
      rec.stepId        = stepId;
      rec.point         = currentPoint;
      rec.limit         = limit;
      rec.inPath        = StatePath(state);
      rec.inputBoundary = state.IsOnBoundary();
      rec.forcedBoundary =
          reference.physicsBoundaryInterval > 0 && stepsWithoutBoundary + 1 >= reference.physicsBoundaryInterval;
      rec.lastExitedPath = LastExitedPath(state);
      if (reference.transportMode == TransportMode::Navigation && !rec.inputBoundary &&
          reference.hasLimitedSafetyReference) {
        rec.safetyLimit   = DeterministicSafetyLimit(reference, track.id, stepId, reference.safetyMean);
        rec.limitedSafety = NavigatorAdapter<Navigator>::ComputeSafety(currentPoint, state, rec.safetyLimit);
      }

      NavigationState nextState;
      AdvanceTransportState<Navigator>(reference, currentPoint, currentDirection, limit, state, opt.checkNormal, rec,
                                       nextState);
      if (rec.forcedBoundary && !rec.boundary) {
        std::cerr << "Forced boundary query failed for track " << track.id << " step " << stepId << "\n";
        return false;
      }
      if (reference.transportMode == TransportMode::Physics && !rec.inputBoundary && !rec.forcedBoundary) {
        rec.safetyLimit   = limit;
        rec.limitedSafety = rec.safety;
      } else if (reference.transportMode == TransportMode::Physics) {
        rec.safetyLimit = -1.;
      }
      DigestMixStep(track.digest, reference, rec, reference.compactDigestMode);
      AddStepChecksum(track.checksum, track.nSteps, rec);
      ++track.nSteps;
      if (rec.forcedBoundary) ++track.forcedBoundarySteps;
      if (reference.format == ReferenceFormat::Full) track.steps.push_back(rec);

      currentPoint += rec.step * rec.direction;
      state                = nextState;
      stepsWithoutBoundary = rec.boundary ? 0 : stepsWithoutBoundary + 1;
    }

    track.outsideAtEnd = state.IsOutside();
    FinishTrackDigest(track.digest, track);
    reference.tracks.push_back(track);
  }

  if (static_cast<int>(reference.tracks.size()) != opt.nTracks) {
    std::cerr << "Generated only " << reference.tracks.size() << " tracks after " << trials << " trials\n";
    return false;
  }
  return true;
}

template <typename Navigator>
bool TraceStoredTrack(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference,
                      TrackRecord const &stored, bool storeSteps, TrackRecord &actual)
{
  actual           = TrackRecord{};
  actual.id        = stored.id;
  actual.start     = stored.start;
  actual.direction = stored.direction;

  NavigationState state;
  if (!Locate<Navigator>(world, actual.start, state)) {
    actual.initialPath  = "unlocated";
    actual.outsideAtEnd = true;
    actual.digest       = BeginTrackDigest(reference, actual);
    FinishTrackDigest(actual.digest, actual);
    return false;
  }

  actual.initialPath = StatePath(state);
  actual.digest      = BeginTrackDigest(reference, actual);

  Vector3D<Precision> currentPoint     = actual.start;
  Vector3D<Precision> currentDirection = actual.direction;
  int stepsWithoutBoundary             = 0;
  for (int stepId = 0; stepId < reference.maxSteps && !state.IsOutside(); ++stepId) {
    double const limit = DeterministicStepLimit(reference, actual.id, stepId);

    StepRecord rec;
    rec.trackId       = actual.id;
    rec.stepId        = stepId;
    rec.point         = currentPoint;
    rec.limit         = limit;
    rec.inPath        = StatePath(state);
    rec.inputBoundary = state.IsOnBoundary();
    rec.forcedBoundary =
        reference.physicsBoundaryInterval > 0 && stepsWithoutBoundary + 1 >= reference.physicsBoundaryInterval;
    rec.lastExitedPath = LastExitedPath(state);

    NavigationState nextState;
    AdvanceTransportState<Navigator>(reference, currentPoint, currentDirection, limit, state, reference.checkNormal,
                                     rec, nextState);
    if (reference.transportMode == TransportMode::Physics && !rec.inputBoundary && !rec.forcedBoundary) {
      rec.safetyLimit   = limit;
      rec.limitedSafety = rec.safety;
    } else if (reference.transportMode == TransportMode::Physics) {
      rec.safetyLimit = -1.;
    }
    DigestMixStep(actual.digest, reference, rec, reference.compactDigestMode);
    AddStepChecksum(actual.checksum, actual.nSteps, rec);
    ++actual.nSteps;
    if (rec.distanceCalled) {
      ++actual.distanceCalls;
      if (reference.transportMode == TransportMode::Physics) {
        if (rec.forcedBoundary)
          ++actual.forcedBoundarySteps;
        else if (rec.inputBoundary)
          ++actual.boundaryInputDistanceCalls;
        else
          ++actual.safetyDistanceCalls;
      }
    } else {
      ++actual.safetyPrunedSteps;
    }
    if (rec.directionChanged) ++actual.scatters;
    if (rec.boundary) ++actual.boundarySteps;
    if (storeSteps) actual.steps.push_back(rec);

    currentPoint += rec.step * rec.direction;
    state                = nextState;
    stepsWithoutBoundary = rec.boundary ? 0 : stepsWithoutBoundary + 1;
  }

  actual.outsideAtEnd = state.IsOutside();
  FinishTrackDigest(actual.digest, actual);
  (void)opt;
  return true;
}

void WriteVector(std::ostream &out, Vector3D<Precision> const &value)
{
  out << value[0] << ' ' << value[1] << ' ' << value[2];
}

constexpr char kCompactReferenceMagicV1[8] = {'V', 'G', 'N', 'B', 'C', 'R', '1', '\0'};
constexpr char kCompactReferenceMagicV2[8] = {'V', 'G', 'N', 'B', 'C', 'R', '2', '\0'};
constexpr char kCompactReferenceMagicV3[8] = {'V', 'G', 'N', 'B', 'C', 'R', '3', '\0'};
constexpr char kCompactReferenceMagicV4[8] = {'V', 'G', 'N', 'B', 'C', 'R', '4', '\0'};
constexpr char kCompactReferenceMagicV5[8] = {'V', 'G', 'N', 'B', 'C', 'R', '5', '\0'};
constexpr char kCompactReferenceMagicV6[8] = {'V', 'G', 'N', 'B', 'C', 'R', '6', '\0'};

template <typename T>
bool WritePod(std::ostream &out, T const &value)
{
  out.write(reinterpret_cast<char const *>(&value), sizeof(T));
  return static_cast<bool>(out);
}

template <typename T>
bool ReadPod(std::istream &in, T &value)
{
  in.read(reinterpret_cast<char *>(&value), sizeof(T));
  return static_cast<bool>(in);
}

bool WriteStringBinary(std::ostream &out, std::string const &value)
{
  auto const size = static_cast<uint32_t>(value.size());
  if (value.size() != size) return false;
  if (!WritePod(out, size)) return false;
  out.write(value.data(), size);
  return static_cast<bool>(out);
}

bool ReadStringBinary(std::istream &in, std::string &value)
{
  uint32_t size = 0;
  if (!ReadPod(in, size)) return false;
  if (size > 16U * 1024U * 1024U) return false;
  value.assign(size, '\0');
  if (size == 0) return true;
  in.read(&value[0], size);
  return static_cast<bool>(in);
}

bool WriteCompactReference(std::string const &fileName, ReferenceData const &reference)
{
  std::ofstream out(fileName.c_str(), std::ios::binary);
  if (!out) {
    std::cerr << "Cannot open " << fileName << " for writing\n";
    return false;
  }

  out.write(kCompactReferenceMagicV6, sizeof(kCompactReferenceMagicV6));
  uint32_t const nTracks = static_cast<uint32_t>(reference.tracks.size());
  if (reference.tracks.size() != nTracks) return false;
  if (!WriteStringBinary(out, reference.gdmlFile) || !WriteStringBinary(out, reference.navigator) ||
      !WritePod(out, reference.seed) || !WritePod(out, reference.maxSteps) || !WritePod(out, reference.stepMin) ||
      !WritePod(out, reference.stepMax)) {
    return false;
  }
  auto const stepModel               = static_cast<uint8_t>(reference.stepModel);
  auto const transportMode           = static_cast<uint8_t>(reference.transportMode);
  auto const physicsBoundaryInterval = static_cast<int32_t>(reference.physicsBoundaryInterval);
  uint8_t const checkNormal          = reference.checkNormal ? 1 : 0;
  if (!WritePod(out, stepModel) || !WritePod(out, reference.stepMean) || !WritePod(out, transportMode) ||
      !WritePod(out, physicsBoundaryInterval) || !WritePod(out, checkNormal) || !WritePod(out, nTracks)) {
    return false;
  }

  for (auto const &track : reference.tracks) {
    auto const id         = static_cast<int32_t>(track.id);
    auto const nSteps     = static_cast<int32_t>(track.nSteps);
    uint8_t const outside = track.outsideAtEnd ? 1 : 0;
    double const start[3] = {track.start[0], track.start[1], track.start[2]};
    double const dir[3]   = {track.direction[0], track.direction[1], track.direction[2]};
    if (!WritePod(out, id) || !WritePod(out, nSteps) || !WritePod(out, outside) || !WritePod(out, track.digest.lo) ||
        !WritePod(out, track.digest.hi) || !WritePod(out, track.checksum)) {
      return false;
    }
    out.write(reinterpret_cast<char const *>(start), sizeof(start));
    out.write(reinterpret_cast<char const *>(dir), sizeof(dir));
    if (!out || !WriteStringBinary(out, track.initialPath)) return false;
  }
  return static_cast<bool>(out);
}

bool WriteReference(std::string const &fileName, ReferenceData const &reference)
{
  if (reference.format == ReferenceFormat::Compact) return WriteCompactReference(fileName, reference);

  std::ofstream out(fileName.c_str());
  if (!out) {
    std::cerr << "Cannot open " << fileName << " for writing\n";
    return false;
  }

  out << std::setprecision(17);
  out << "# VecGeom BVHNavigationBenchmark reference v7\n";
  out << "# gdml " << reference.gdmlFile << "\n";
  out << "# navigator " << reference.navigator << "\n";
  out << "# reference_format " << ReferenceFormatName(reference.format) << "\n";
  out << "# seed " << reference.seed << "\n";
  out << "# max_steps " << reference.maxSteps << "\n";
  out << "# step_min " << reference.stepMin << "\n";
  out << "# step_max " << reference.stepMax << "\n";
  out << "# step_model " << StepLimitModelName(reference.stepModel) << "\n";
  out << "# transport_mode " << TransportModeName(reference.transportMode) << "\n";
  out << "# physics_boundary_interval " << reference.physicsBoundaryInterval << "\n";
  out << "# step_mean " << reference.stepMean << "\n";
  out << "# safety_mean " << reference.safetyMean << "\n";
  out << "# check_normal " << static_cast<int>(reference.checkNormal) << "\n";
  out << "# ntracks " << reference.tracks.size() << "\n";

  for (auto const &track : reference.tracks) {
    out << "track " << track.id << " start ";
    WriteVector(out, track.start);
    out << " dir ";
    WriteVector(out, track.direction);
    out << " initial_path " << track.initialPath << "\n";

    for (auto const &step : track.steps) {
      out << "step " << step.trackId << ' ' << step.stepId << " point ";
      WriteVector(out, step.point);
      out << " direction ";
      WriteVector(out, step.direction);
      out << " limit " << step.limit << " safety_limit " << step.safetyLimit << " limited_safety " << step.limitedSafety
          << " safety " << step.safety << " step " << step.step << " boundary " << static_cast<int>(step.boundary)
          << " outside " << static_cast<int>(step.outside) << " distance_called "
          << static_cast<int>(step.distanceCalled) << " direction_changed " << static_cast<int>(step.directionChanged)
          << " forced_boundary " << static_cast<int>(step.forcedBoundary) << " input_boundary "
          << static_cast<int>(step.inputBoundary) << " last_exited "
          << (step.lastExitedPath.empty() ? "none" : step.lastExitedPath) << " inpath " << step.inPath << " nextpath "
          << step.nextPath << " outpath " << step.outPath << " normal_valid " << static_cast<int>(step.normalValid)
          << " normal ";
      WriteVector(out, step.normal);
      out << " normal_dot_dir " << step.normalDotDir << "\n";
    }
    out << "endtrack " << track.id << " nsteps " << track.steps.size() << " outside "
        << static_cast<int>(track.outsideAtEnd) << " checksum " << TrackChecksum(track.steps) << " digest "
        << DigestString(track.digest) << "\n";
  }
  return true;
}

bool ReadExpected(std::istream &in, char const *token)
{
  std::string value;
  in >> value;
  return value == token;
}

bool ReadVector(std::istream &in, Vector3D<Precision> &value)
{
  return static_cast<bool>(in >> value[0] >> value[1] >> value[2]);
}

bool ReadCompactReferencePayload(std::istream &input, ReferenceData &reference, CompactDigestMode digestMode,
                                 bool checksumIncludesSafety, bool includesStepModel, bool includesTransportMode,
                                 bool includesPhysicsBoundaryInterval, bool includesBranchDecisions)
{
  reference.format                               = ReferenceFormat::Compact;
  reference.stepModel                            = StepLimitModel::Uniform;
  reference.stepMean                             = -1.;
  reference.transportMode                        = TransportMode::Navigation;
  reference.physicsBoundaryInterval              = 0;
  reference.hasLimitedSafetyReference            = false;
  reference.safetyMean                           = -1.;
  reference.compactDigestMode                    = digestMode;
  reference.compactChecksumIncludesSafety        = checksumIncludesSafety;
  reference.compactDigestIncludesStepModel       = includesStepModel;
  reference.compactDigestIncludesTransportMode   = includesTransportMode;
  reference.compactDigestIncludesBranchDecisions = includesBranchDecisions;
  reference.compactDigestIncludesForcedBoundary  = includesPhysicsBoundaryInterval;
  reference.tracks.clear();
  if (!ReadStringBinary(input, reference.gdmlFile) || !ReadStringBinary(input, reference.navigator) ||
      !ReadPod(input, reference.seed) || !ReadPod(input, reference.maxSteps) || !ReadPod(input, reference.stepMin) ||
      !ReadPod(input, reference.stepMax)) {
    return false;
  }
  if (includesStepModel) {
    uint8_t stepModel = 0;
    if (!ReadPod(input, stepModel) || stepModel > static_cast<uint8_t>(StepLimitModel::Exponential) ||
        !ReadPod(input, reference.stepMean)) {
      return false;
    }
    reference.stepModel = static_cast<StepLimitModel>(stepModel);
    if (reference.stepModel == StepLimitModel::Exponential && !(reference.stepMean > 0.)) return false;
  }
  if (includesTransportMode) {
    uint8_t transportMode = 0;
    if (!ReadPod(input, transportMode) || transportMode > static_cast<uint8_t>(TransportMode::Physics)) return false;
    reference.transportMode = static_cast<TransportMode>(transportMode);
  }
  if (includesPhysicsBoundaryInterval) {
    int32_t interval = 0;
    if (!ReadPod(input, interval) || interval < 0) return false;
    reference.physicsBoundaryInterval = interval;
  }
  uint8_t checkNormal = 1;
  if (!ReadPod(input, checkNormal)) return false;
  reference.checkNormal = checkNormal != 0;
  uint32_t nTracks      = 0;
  if (!ReadPod(input, nTracks)) return false;
  reference.tracks.reserve(nTracks);

  for (uint32_t itrack = 0; itrack < nTracks; ++itrack) {
    TrackRecord track;
    int32_t id      = 0;
    int32_t nSteps  = 0;
    uint8_t outside = 0;
    double start[3] = {0., 0., 0.};
    double dir[3]   = {0., 0., 1.};
    if (!ReadPod(input, id) || !ReadPod(input, nSteps) || !ReadPod(input, outside) ||
        !ReadPod(input, track.digest.lo) || !ReadPod(input, track.digest.hi)) {
      return false;
    }
    if (digestMode == CompactDigestMode::ToleranceStable && !ReadPod(input, track.checksum)) return false;
    input.read(reinterpret_cast<char *>(start), sizeof(start));
    input.read(reinterpret_cast<char *>(dir), sizeof(dir));
    if (!input || !ReadStringBinary(input, track.initialPath)) return false;
    track.id           = id;
    track.nSteps       = nSteps;
    track.outsideAtEnd = outside != 0;
    track.start        = {start[0], start[1], start[2]};
    track.direction    = {dir[0], dir[1], dir[2]};
    reference.tracks.push_back(track);
  }
  if (reference.stepMax < reference.stepMin) return false;
  if (reference.physicsBoundaryInterval < 0) return false;
  if (reference.transportMode == TransportMode::Physics && reference.stepModel != StepLimitModel::Exponential)
    return false;
  return !reference.tracks.empty();
}

bool ReadReference(std::string const &fileName, ReferenceData &reference)
{
  {
    std::ifstream binaryInput(fileName.c_str(), std::ios::binary);
    if (!binaryInput) {
      std::cerr << "Cannot open " << fileName << " for reading\n";
      return false;
    }
    char magic[sizeof(kCompactReferenceMagicV6)] = {};
    binaryInput.read(magic, sizeof(magic));
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagicV6, sizeof(magic)) == 0) {
      return ReadCompactReferencePayload(binaryInput, reference, CompactDigestMode::ToleranceStable,
                                         /*checksumIncludesSafety=*/false, /*includesStepModel=*/true,
                                         /*includesTransportMode=*/true, /*includesPhysicsBoundaryInterval=*/true,
                                         /*includesBranchDecisions=*/false);
    }
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagicV5, sizeof(magic)) == 0) {
      return ReadCompactReferencePayload(binaryInput, reference, CompactDigestMode::ToleranceStable,
                                         /*checksumIncludesSafety=*/false, /*includesStepModel=*/true,
                                         /*includesTransportMode=*/true, /*includesPhysicsBoundaryInterval=*/false,
                                         /*includesBranchDecisions=*/true);
    }
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagicV4, sizeof(magic)) == 0) {
      return ReadCompactReferencePayload(binaryInput, reference, CompactDigestMode::ToleranceStable,
                                         /*checksumIncludesSafety=*/false, /*includesStepModel=*/true,
                                         /*includesTransportMode=*/false, /*includesPhysicsBoundaryInterval=*/false,
                                         /*includesBranchDecisions=*/false);
    }
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagicV3, sizeof(magic)) == 0) {
      // v3 compact references use the topology-stable digest by default and do
      // not include safety in the legacy checksum.
      return ReadCompactReferencePayload(binaryInput, reference, CompactDigestMode::ToleranceStable,
                                         /*checksumIncludesSafety=*/false, /*includesStepModel=*/false,
                                         /*includesTransportMode=*/false, /*includesPhysicsBoundaryInterval=*/false,
                                         /*includesBranchDecisions=*/false);
    }
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagicV2, sizeof(magic)) == 0) {
      // v2 files kept safety in the checksum. Preserve that policy so old
      // references remain stricter when requested through strict safety mode.
      return ReadCompactReferencePayload(binaryInput, reference, CompactDigestMode::ToleranceStable,
                                         /*checksumIncludesSafety=*/true, /*includesStepModel=*/false,
                                         /*includesTransportMode=*/false, /*includesPhysicsBoundaryInterval=*/false,
                                         /*includesBranchDecisions=*/false);
    }
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagicV1, sizeof(magic)) == 0) {
      return ReadCompactReferencePayload(binaryInput, reference, CompactDigestMode::Exact,
                                         /*checksumIncludesSafety=*/false, /*includesStepModel=*/false,
                                         /*includesTransportMode=*/false, /*includesPhysicsBoundaryInterval=*/false,
                                         /*includesBranchDecisions=*/false);
    }
  }

  std::ifstream input(fileName.c_str());
  if (!input) {
    std::cerr << "Cannot open " << fileName << " for reading\n";
    return false;
  }

  reference.tracks.clear();
  reference.gdmlFile.clear();
  reference.navigator.clear();
  reference.format                              = ReferenceFormat::Full;
  reference.transportMode                       = TransportMode::Navigation;
  reference.stepModel                           = StepLimitModel::Uniform;
  reference.seed                                = 0;
  reference.maxSteps                            = 0;
  reference.physicsBoundaryInterval             = 0;
  reference.stepMin                             = 0.;
  reference.stepMax                             = -1.;
  reference.stepMean                            = -1.;
  reference.safetyMean                          = -1.;
  reference.hasLimitedSafetyReference           = false;
  reference.checkNormal                         = true;
  reference.compactDigestMode                   = CompactDigestMode::ToleranceStable;
  reference.compactDigestIncludesStepModel      = true;
  reference.compactDigestIncludesTransportMode  = false;
  reference.compactDigestIncludesForcedBoundary = false;
  std::string line;
  TrackRecord *currentTrack = nullptr;
  while (std::getline(input, line)) {
    if (line.empty()) continue;
    if (line[0] == '#') {
      std::istringstream meta(line.substr(1));
      std::string key;
      meta >> key;
      if (key == "gdml") {
        std::getline(meta, reference.gdmlFile);
        auto const first   = reference.gdmlFile.find_first_not_of(" \t");
        reference.gdmlFile = first == std::string::npos ? "" : reference.gdmlFile.substr(first);
      } else if (key == "navigator") {
        meta >> reference.navigator;
      } else if (key == "reference_format") {
        std::string format;
        meta >> format;
        ParseReferenceFormat(format, reference.format);
      } else if (key == "seed") {
        meta >> reference.seed;
      } else if (key == "max_steps") {
        meta >> reference.maxSteps;
      } else if (key == "step_min") {
        meta >> reference.stepMin;
      } else if (key == "step_max") {
        meta >> reference.stepMax;
      } else if (key == "step_model") {
        std::string model;
        meta >> model;
        if (!ParseStepLimitModel(model, reference.stepModel)) return false;
      } else if (key == "transport_mode") {
        std::string mode;
        meta >> mode;
        if (!ParseTransportMode(mode, reference.transportMode)) return false;
        reference.compactDigestIncludesTransportMode = true;
      } else if (key == "physics_boundary_interval") {
        meta >> reference.physicsBoundaryInterval;
        reference.compactDigestIncludesForcedBoundary = true;
      } else if (key == "step_mean") {
        meta >> reference.stepMean;
      } else if (key == "safety_mean") {
        meta >> reference.safetyMean;
      } else if (key == "check_normal") {
        int checkNormal = 1;
        meta >> checkNormal;
        reference.checkNormal = checkNormal != 0;
      }
      continue;
    }

    std::istringstream in(line);
    std::string record;
    in >> record;
    if (record == "track") {
      TrackRecord track;
      std::string startToken, dirToken, pathToken;
      in >> track.id >> startToken;
      if (startToken != "start" || !ReadVector(in, track.start)) return false;
      in >> dirToken;
      if (dirToken != "dir" || !ReadVector(in, track.direction)) return false;
      in >> pathToken >> track.initialPath;
      if (pathToken != "initial_path") return false;
      track.digest = BeginTrackDigest(reference, track);
      reference.tracks.push_back(track);
      currentTrack = &reference.tracks.back();
    } else if (record == "step") {
      if (currentTrack == nullptr) return false;
      StepRecord step;
      in >> step.trackId >> step.stepId;
      if (!ReadExpected(in, "point") || !ReadVector(in, step.point)) return false;
      step.direction = currentTrack->direction;
      std::string limitToken;
      if (!(in >> limitToken)) return false;
      if (limitToken == "direction") {
        if (!ReadVector(in, step.direction) || !(in >> limitToken)) return false;
      }
      if (limitToken != "limit" || !(in >> step.limit)) return false;
      std::string safetyToken;
      if (!(in >> safetyToken)) return false;
      if (safetyToken == "safety_limit") {
        if (!(in >> step.safetyLimit) || !ReadExpected(in, "limited_safety") || !(in >> step.limitedSafety))
          return false;
        reference.hasLimitedSafetyReference = true;
        if (!(in >> safetyToken)) return false;
      }
      if (safetyToken != "safety" || !(in >> step.safety)) return false;
      if (!ReadExpected(in, "step") || !(in >> step.step)) return false;
      int boundary       = 0;
      int outside        = 0;
      int forcedBoundary = 0;
      int inputBoundary  = 0;
      int normalValid    = 0;
      if (!ReadExpected(in, "boundary") || !(in >> boundary)) return false;
      if (!ReadExpected(in, "outside") || !(in >> outside)) return false;
      std::string pathToken;
      in >> pathToken;
      if (pathToken == "distance_called") {
        int distanceCalled   = 0;
        int directionChanged = 0;
        if (!(in >> distanceCalled) || !ReadExpected(in, "direction_changed") || !(in >> directionChanged))
          return false;
        step.distanceCalled   = distanceCalled != 0;
        step.directionChanged = directionChanged != 0;
        in >> pathToken;
      }
      if (pathToken == "forced_boundary") {
        if (!(in >> forcedBoundary)) return false;
        step.forcedBoundary = forcedBoundary != 0;
        in >> pathToken;
      }
      if (pathToken == "input_boundary") {
        if (!(in >> inputBoundary)) return false;
        in >> pathToken;
      }
      if (pathToken == "last_exited") {
        if (!(in >> step.lastExitedPath)) return false;
        in >> pathToken;
      }
      if (pathToken != "inpath" || !(in >> step.inPath)) return false;
      if (!ReadExpected(in, "nextpath") || !(in >> step.nextPath)) return false;
      if (!ReadExpected(in, "outpath") || !(in >> step.outPath)) return false;
      if (!ReadExpected(in, "normal_valid") || !(in >> normalValid)) return false;
      if (!ReadExpected(in, "normal") || !ReadVector(in, step.normal)) return false;
      if (!ReadExpected(in, "normal_dot_dir") || !(in >> step.normalDotDir)) return false;
      step.boundary      = boundary != 0;
      step.outside       = outside != 0;
      step.inputBoundary = inputBoundary != 0;
      step.normalValid   = normalValid != 0;
      currentTrack->steps.push_back(step);
      DigestMixStep(currentTrack->digest, reference, step, reference.compactDigestMode);
    } else if (record == "endtrack") {
      int id      = 0;
      int nSteps  = 0;
      int outside = 0;
      std::string nstepsToken, outsideToken;
      in >> id >> nstepsToken >> nSteps >> outsideToken >> outside;
      if (currentTrack == nullptr || id != currentTrack->id || nstepsToken != "nsteps" || outsideToken != "outside" ||
          nSteps != static_cast<int>(currentTrack->steps.size())) {
        return false;
      }
      currentTrack->outsideAtEnd = outside != 0;
      currentTrack->nSteps       = nSteps;
      FinishTrackDigest(currentTrack->digest, *currentTrack);
      currentTrack->checksum = TrackChecksum(currentTrack->steps);
      std::string checksumToken;
      if (in >> checksumToken) {
        if (checksumToken != "checksum" || !(in >> currentTrack->checksum)) return false;
        std::string maybeDigestToken;
        if (in >> maybeDigestToken && maybeDigestToken != "digest") return false;
      }
      currentTrack = nullptr;
    } else {
      std::cerr << "Unknown reference record: " << record << "\n";
      return false;
    }
  }
  if (reference.stepMax < reference.stepMin) return false;
  if (reference.physicsBoundaryInterval < 0) return false;
  if (reference.stepModel == StepLimitModel::Exponential && !(reference.stepMean > 0.)) return false;
  if (reference.transportMode == TransportMode::Physics && reference.stepModel != StepLimitModel::Exponential)
    return false;
  return !reference.tracks.empty();
}

TrackRecord const *FindTrack(ReferenceData const &reference, int trackId)
{
  for (auto const &track : reference.tracks) {
    if (track.id == trackId) return &track;
  }
  return nullptr;
}

void PrintStepRecord(char const *prefix, StepRecord const &step)
{
  std::cout << prefix << ":\n";
  std::cout << "  track_step=" << step.trackId << "/" << step.stepId << "\n";
  std::cout << "  point=" << FormatVec(step.point) << "\n";
  std::cout << "  direction=" << FormatVec(step.direction) << "\n";
  std::cout << "  step_limit=" << std::setprecision(17) << step.limit << "\n";
  std::cout << "  safety_limit=" << step.safetyLimit << "\n";
  std::cout << "  limited_ComputeSafety=" << step.limitedSafety << "\n";
  std::cout << "  ComputeSafety=" << step.safety << "\n";
  std::cout << "  ComputeStepAndNextVolume=" << step.step << "\n";
  std::cout << "  boundary=" << BoolLabel(step.boundary) << "\n";
  std::cout << "  outside=" << BoolLabel(step.outside) << "\n";
  std::cout << "  distance_called=" << BoolLabel(step.distanceCalled) << "\n";
  std::cout << "  direction_changed=" << BoolLabel(step.directionChanged) << "\n";
  std::cout << "  forced_boundary=" << BoolLabel(step.forcedBoundary) << "\n";
  std::cout << "  input_boundary=" << BoolLabel(step.inputBoundary) << "\n";
  std::cout << "  last_exited_path=" << (step.lastExitedPath.empty() ? "unknown" : step.lastExitedPath) << "\n";
  std::cout << "  in_path=" << step.inPath << "\n";
  std::cout << "  next_path=" << step.nextPath << "\n";
  std::cout << "  out_path=" << step.outPath << "\n";
  std::cout << "  normal_valid=" << BoolLabel(step.normalValid) << "\n";
  std::cout << "  normal=" << FormatVec(step.normal) << "\n";
  std::cout << "  dot(direction, normal)=" << step.normalDotDir << "\n";
  std::cout << "  step_checksum=" << StepChecksum(step) << "\n";
}

std::string ReplayCommand(Options const &opt, int trackId, int stepId, bool onGpu = false)
{
  std::ostringstream out;
  out << std::setprecision(17) << opt.programName;
  if (opt.safetyBoundaryCheck) {
    out << " -ntracks " << std::max(trackId + 1, 1) << " -maxSteps " << std::max(stepId + 1, 1) << " -seed " << opt.seed
        << " -safetyBoundaryCheck 1";
    if (opt.stepMin != 0.) out << " -stepMin " << opt.stepMin;
    if (opt.stepMax >= 0.) out << " -stepMax " << opt.stepMax;
    if (opt.stepMean > 0.) out << " -stepMean " << opt.stepMean;
    out << " -mmunit " << opt.mmUnit << " -absTol " << opt.absTol << " -relTol " << opt.relTol;
    if (opt.validate) out << " -validate 1";
    out << " -ongpu 0";
  } else {
    std::string const refFile = !opt.refIn.empty() ? opt.refIn : opt.refOut;
    if (!refFile.empty()) {
      out << " -refin " << refFile;
    } else {
      out << " -ntracks " << opt.nTracks << " -maxSteps " << opt.maxSteps << " -seed " << opt.seed;
      if (opt.stepMin != 0.) out << " -stepMin " << opt.stepMin;
      if (opt.stepMax >= 0.) out << " -stepMax " << opt.stepMax;
      if (opt.transportMode != TransportMode::Navigation)
        out << " -transportMode " << TransportModeName(opt.transportMode);
      if (opt.stepModel != StepLimitModel::Uniform) out << " -stepModel " << StepLimitModelName(opt.stepModel);
      if (opt.stepMean > 0.) out << " -stepMean " << opt.stepMean;
      out << " -benchCalls 0 -compare 0";
    }
  }
  out << " -navigator " << NavigatorName(opt.navigator);
  if (opt.bvhAABBSplitModeSet) out << " -bvhAABBSplit " << vecgeom::AABBSubdivisionModeName(opt.bvhAABBSplitMode);
  if (opt.bvhAABBSplitMaxM != 0) out << " -bvhAABBSplitMaxM " << opt.bvhAABBSplitMaxM;
  if (opt.bvhAABBFastMinReductionSet) out << " -bvhAABBFastMinReduction " << opt.bvhAABBFastMinReduction;
  if (opt.bvhAABBFastMinAABBInflationSet) out << " -bvhAABBFastMinAABBInflation " << opt.bvhAABBFastMinAABBInflation;
  if (opt.bvhAABBBalancedMinReductionSet) out << " -bvhAABBBalancedMinReduction " << opt.bvhAABBBalancedMinReduction;
  if (opt.bvhAABBBalancedMinAABBInflationSet)
    out << " -bvhAABBBalancedMinAABBInflation " << opt.bvhAABBBalancedMinAABBInflation;
  if (opt.bvhAABBNavigationMinReductionSet)
    out << " -bvhAABBNavigationMinReduction " << opt.bvhAABBNavigationMinReduction;
  if (opt.bvhAABBNonImprovingStopCountSet) out << " -bvhAABBNonImprovingStopCount " << opt.bvhAABBNonImprovingStopCount;
  if (opt.bvhAABBFastBoxPenaltySet) out << " -bvhAABBFastBoxPenalty " << opt.bvhAABBFastBoxPenalty;
  if (opt.bvhAABBBalancedBoxPenaltySet) out << " -bvhAABBBalancedBoxPenalty " << opt.bvhAABBBalancedBoxPenalty;
  if (opt.bvhAABBNavigationBoxPenaltySet) out << " -bvhAABBNavigationBoxPenalty " << opt.bvhAABBNavigationBoxPenalty;
  if (opt.bvhAABBTuneSet) out << " -bvhAABBTune " << opt.bvhAABBTune;
  if (opt.bvhBuildThreadsSet) out << " -bvhBuildThreads " << opt.bvhBuildThreads;
  if (!opt.bvhAABBRecipeIn.empty()) out << " -bvhAABBRecipeIn " << opt.bvhAABBRecipeIn;
  if (opt.safetyMean > 0.) out << " -safetyMean " << opt.safetyMean;
  out << " -debugTrack " << trackId;
  if (stepId >= 0) out << " -debugStep " << stepId;
  if (onGpu) out << " -ongpu 1";
  out << " " << opt.gdmlFile;
  return out.str();
}

void PrintReplayHint(Options const &opt, int trackId, int stepId, char const *category = nullptr, bool onGpu = false)
{
  std::cout << "\ndebug_hint: replay=BVHNavigationBenchmark navigator=" << NavigatorName(opt.navigator)
            << " track=" << trackId;
  if (stepId >= 0) std::cout << " step=" << stepId;
  if (category) std::cout << " category=" << category;
  if (onGpu) std::cout << " backend=gpu";
  std::cout << "\nREPLAY: " << ReplayCommand(opt, trackId, stepId, onGpu) << "\n";
}

template <typename Navigator>
bool ReplaySingleStep(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference,
                      TrackRecord const &track, int stepId)
{
  if (stepId < 0 || stepId >= static_cast<int>(track.steps.size())) {
    std::cerr << "Track " << track.id << " has no step " << stepId << "\n";
    return false;
  }

  auto const &expected = track.steps[stepId];
  NavigationState state;
  if (!ResetStepInputState(world, expected, state)) {
    std::cerr << "Cannot reconstruct step input state " << expected.inPath << "\n";
    return false;
  }

  StepRecord actual;
  actual.trackId        = expected.trackId;
  actual.stepId         = expected.stepId;
  actual.point          = expected.point;
  actual.limit          = expected.limit;
  actual.inPath         = StatePath(state);
  actual.inputBoundary  = state.IsOnBoundary();
  actual.forcedBoundary = expected.forcedBoundary;
  actual.lastExitedPath = LastExitedPath(state);
  actual.safetyLimit    = expected.safetyLimit;
  if (reference.transportMode == TransportMode::Navigation && !actual.inputBoundary && expected.safetyLimit > 0.) {
    actual.limitedSafety = NavigatorAdapter<Navigator>::ComputeSafety(expected.point, state, expected.safetyLimit);
  }

  NavigationState nextState;
  auto direction = expected.direction;
  AdvanceTransportState<Navigator>(reference, expected.point, direction, expected.limit, state, opt.checkNormal, actual,
                                   nextState);
  if (reference.transportMode == TransportMode::Physics && !actual.inputBoundary && !actual.forcedBoundary) {
    actual.safetyLimit   = expected.limit;
    actual.limitedSafety = actual.safety;
  } else if (reference.transportMode == TransportMode::Physics) {
    actual.safetyLimit = -1.;
  }

  CheckStats stats;
  Options verboseOpt = opt;
  verboseOpt.verbose = true;
  bool const ok      = CompareRecord(verboseOpt, reference, expected, actual, stats);

  std::cout << "Replaying BVHNavigationBenchmark track=" << track.id << " step=" << stepId << "\n";
  std::cout << "start=" << FormatVec(track.start) << "\n";
  std::cout << "direction=" << FormatVec(track.direction) << "\n";
  std::cout << "initial_path=" << track.initialPath << "\n";
  std::cout << "reference_checksum=" << std::setprecision(17) << track.checksum << "\n";
  PrintStepRecord("expected", expected);
  PrintStepRecord("actual", actual);
  PrintStateDetails("input", state);
  if constexpr (std::is_same_v<Navigator, BVHNavigator>)
    PrintBVHSafetyProbe(state, expected.point, expected.safetyLimit);
  NavigationState expectedNext;
  if (ResetStateFromPath(world, expected.nextPath, expectedNext)) PrintStateDetails("expected_next", expectedNext);
  NavigationState expectedOut;
  if (ResetStateFromPath(world, expected.outPath, expectedOut)) PrintStateDetails("expected_out", expectedOut);
  if (stepId + 1 < static_cast<int>(track.steps.size())) {
    auto const &nextExpected = track.steps[stepId + 1];
    StepRecord followup;
    followup.trackId        = expected.trackId;
    followup.stepId         = nextExpected.stepId;
    followup.point          = expected.point + actual.step * actual.direction;
    followup.limit          = nextExpected.limit;
    followup.inPath         = StatePath(nextState);
    followup.inputBoundary  = nextState.IsOnBoundary();
    followup.forcedBoundary = nextExpected.forcedBoundary;
    followup.lastExitedPath = LastExitedPath(nextState);

    NavigationState followupState;
    auto followupDirection = direction;
    AdvanceTransportState<Navigator>(reference, followup.point, followupDirection, followup.limit, nextState,
                                     opt.checkNormal, followup, followupState);
    PrintStepRecord("cpu_followup_reference", nextExpected);
    PrintStepRecord("cpu_followup_from_actual_entry", followup);
    PrintStateDetails("cpu_followup_input", nextState);
    PrintStateDetails("cpu_followup_output", followupState);
  }
  if (ok) {
    std::cout << "failing_contracts=none\n";
  } else {
    std::cout << "failing_contracts:\n";
    std::cout << "- selected navigator step differs from reference\n";
    std::cout << "  debug_hint: replay=BVHNavigationBenchmark\n";
    std::cout << "  message: saved reference and current selected navigator output differ\n";
    PrintReplayHint(opt, track.id, stepId);
  }
  return ok;
}

template <typename Navigator>
bool ReplayTrack(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference,
                 TrackRecord const &track)
{
  NavigationState state;
  if (!Locate<Navigator>(world, track.start, state)) {
    std::cerr << "Cannot locate start point for track " << track.id << "\n";
    return false;
  }

  bool allOk = true;
  std::vector<StepRecord> actualSteps;
  Vector3D<Precision> currentPoint     = track.start;
  Vector3D<Precision> currentDirection = track.direction;
  Options verboseOpt                   = opt;
  verboseOpt.verbose                   = true;

  std::cout << "Replaying BVHNavigationBenchmark track=" << track.id << "\n";
  std::cout << "start=" << FormatVec(track.start) << "\n";
  std::cout << "direction=" << FormatVec(track.direction) << "\n";
  std::cout << "initial_path=" << track.initialPath << "\n";
  std::cout << "reference_checksum=" << std::setprecision(17) << track.checksum << "\n";

  for (auto const &expected : track.steps) {
    StepRecord actual;
    actual.trackId        = expected.trackId;
    actual.stepId         = expected.stepId;
    actual.point          = currentPoint;
    actual.limit          = expected.limit;
    actual.inPath         = StatePath(state);
    actual.inputBoundary  = state.IsOnBoundary();
    actual.forcedBoundary = expected.forcedBoundary;
    actual.lastExitedPath = LastExitedPath(state);
    actual.safetyLimit    = expected.safetyLimit;
    if (reference.transportMode == TransportMode::Navigation && !actual.inputBoundary && expected.safetyLimit > 0.) {
      actual.limitedSafety = NavigatorAdapter<Navigator>::ComputeSafety(currentPoint, state, expected.safetyLimit);
    }

    NavigationState nextState;
    AdvanceTransportState<Navigator>(reference, currentPoint, currentDirection, expected.limit, state, opt.checkNormal,
                                     actual, nextState);
    if (reference.transportMode == TransportMode::Physics && !actual.inputBoundary && !actual.forcedBoundary) {
      actual.safetyLimit   = expected.limit;
      actual.limitedSafety = actual.safety;
    } else if (reference.transportMode == TransportMode::Physics) {
      actual.safetyLimit = -1.;
    }

    CheckStats stats;
    bool const stepOk = CompareRecord(verboseOpt, reference, expected, actual, stats);
    allOk             = stepOk && allOk;
    std::cout << "step[" << expected.stepId << "]=" << (stepOk ? "ok" : "mismatch") << "\n";
    PrintStepRecord("actual", actual);
    if (!stepOk) {
      PrintStepRecord("expected", expected);
      PrintReplayHint(opt, track.id, expected.stepId);
    }

    actualSteps.push_back(actual);
    currentPoint = expected.point + expected.step * expected.direction;
    state        = nextState;
  }

  auto const actualChecksum = TrackChecksum(actualSteps);
  std::cout << "replay_result=" << (allOk ? "pass" : "fail") << "\n";
  std::cout << "actual_checksum=" << std::setprecision(17) << actualChecksum << "\n";
  std::cout << "checksum_delta=" << (actualChecksum - track.checksum) << "\n";
  if (allOk) std::cout << "failing_contracts=none\n";
  return allOk;
}

template <typename Navigator>
bool ReplayDebugSelection(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference)
{
  auto const *track = FindTrack(reference, opt.debugTrack);
  if (track == nullptr) {
    std::cerr << "No track " << opt.debugTrack << " in reference\n";
    return false;
  }
  if (reference.format == ReferenceFormat::Compact) {
    TrackRecord expanded;
    if (!TraceStoredTrack<Navigator>(world, opt, reference, *track, /* storeSteps */ true, expanded)) {
      std::cerr << "Cannot expand compact reference track " << opt.debugTrack << "\n";
      return false;
    }
    std::cout << "compact_reference_replay track=" << track->id << " stored_steps=" << track->nSteps
              << " replay_steps=" << expanded.nSteps << " stored_digest=" << DigestString(track->digest)
              << " replay_digest=" << DigestString(expanded.digest)
              << " digest_match=" << (track->digest == expanded.digest ? 1 : 0)
              << " stored_checksum=" << std::setprecision(17) << track->checksum
              << " replay_checksum=" << expanded.checksum << "\n";
    if (opt.debugStep >= 0) return ReplaySingleStep<Navigator>(world, opt, reference, expanded, opt.debugStep);
    return ReplayTrack<Navigator>(world, opt, reference, expanded);
  }
  if (opt.debugStep >= 0) return ReplaySingleStep<Navigator>(world, opt, reference, *track, opt.debugStep);
  return ReplayTrack<Navigator>(world, opt, reference, *track);
}

void PrintReferenceChecksums(ReferenceData const &reference)
{
  for (auto const &track : reference.tracks) {
    std::cout << "reference_checksum track=" << track.id << " steps=" << TrackStepCount(track)
              << " outside=" << track.outsideAtEnd << " checksum=" << std::setprecision(17) << track.checksum
              << " digest=" << DigestString(track.digest) << "\n";
  }
}

void ReportMismatch(Options const &opt, StepRecord const &expected, std::string const &what, std::string const &detail)
{
  if (!opt.verbose) return;
  std::cerr << "Mismatch track " << expected.trackId << " step " << expected.stepId << " " << what << ": " << detail
            << "\n";
}

bool CompareRecord(Options const &opt, ReferenceData const &reference, StepRecord const &expected,
                   StepRecord const &actual, CheckStats &stats, bool *stateCompatible)
{
  bool ok              = true;
  bool compatible      = true;
  stats.maxStepDelta   = std::max(stats.maxStepDelta, std::abs(actual.step - expected.step));
  stats.maxSafetyDelta = std::max(stats.maxSafetyDelta, std::abs(actual.safety - expected.safety));

  if (actual.inPath != expected.inPath) {
    ReportMismatch(opt, expected, "input path", actual.inPath + " != " + expected.inPath);
    ok         = false;
    compatible = false;
  }
  if (actual.inputBoundary != expected.inputBoundary) {
    ReportMismatch(opt, expected, "input boundary",
                   std::to_string(actual.inputBoundary) + " != " + std::to_string(expected.inputBoundary));
    ok         = false;
    compatible = false;
  }
  if (!Close(actual.direction, expected.direction, opt.absTol, opt.relTol)) {
    ReportMismatch(opt, expected, "direction", FormatVec(actual.direction) + " != " + FormatVec(expected.direction));
    ok         = false;
    compatible = false;
  }
  if (!expected.lastExitedPath.empty() && actual.lastExitedPath != expected.lastExitedPath) {
    ReportMismatch(opt, expected, "last exited path", actual.lastExitedPath + " != " + expected.lastExitedPath);
    ok         = false;
    compatible = false;
  }
  if (!Close(actual.step, expected.step, opt.absTol, opt.relTol)) {
    std::ostringstream detail;
    detail << actual.step << " != " << expected.step;
    ReportMismatch(opt, expected, "step", detail.str());
    ok         = false;
    compatible = false;
  }

  bool const diagnosticSafety = reference.transportMode == TransportMode::Physics && !opt.strictSafety;
  bool const safetyAccepted =
      diagnosticSafety ||
      (reference.transportMode == TransportMode::Physics
           ? LimitedSafetyAccepted(actual.safety, expected.safety, expected.limit, opt.absTol, opt.relTol,
                                   opt.strictSafety)
           : SafetyAccepted(actual.safety, expected.safety, opt.absTol, opt.relTol, opt.strictSafety));
  if (!safetyAccepted) {
    std::ostringstream detail;
    detail << actual.safety << " != " << expected.safety;
    ReportMismatch(opt, expected, "safety", detail.str());
    ok = false;
  }
  if (!SafetyWithinBoundaryDistance(actual.safety, actual.step, actual.boundary, opt.absTol, opt.relTol)) {
    std::ostringstream detail;
    detail << actual.safety << " > boundary distance " << actual.step;
    ReportMismatch(opt, expected, "unsafe safety", detail.str());
    ok = false;
  }
  int const safetyChange =
      reference.transportMode == TransportMode::Physics
          ? LimitedSafetyChange(actual.safety, expected.safety, expected.limit, opt.absTol, opt.relTol)
          : (!Close(actual.safety, expected.safety, opt.absTol, opt.relTol)
                 ? (EffectiveSafety(actual.safety) < EffectiveSafety(expected.safety) ? -1 : 1)
                 : 0);
  if (safetyChange != 0) {
    ++stats.safetyChanges;
    if (safetyChange < 0)
      ++stats.lowerSafety;
    else
      ++stats.higherSafety;
  }

  if (actual.boundary != expected.boundary) {
    ReportMismatch(opt, expected, "boundary flag",
                   std::to_string(actual.boundary) + " != " + std::to_string(expected.boundary));
    ok         = false;
    compatible = false;
  }
  if (actual.outside != expected.outside) {
    ReportMismatch(opt, expected, "outside flag",
                   std::to_string(actual.outside) + " != " + std::to_string(expected.outside));
    ok         = false;
    compatible = false;
  }
  if (actual.nextPath != expected.nextPath) {
    ReportMismatch(opt, expected, "next path", actual.nextPath + " != " + expected.nextPath);
    ok         = false;
    compatible = false;
  }
  if (actual.outPath != expected.outPath) {
    ReportMismatch(opt, expected, "output path", actual.outPath + " != " + expected.outPath);
    ok         = false;
    compatible = false;
  }

  if (actual.boundary) ++stats.boundarySteps;
  if (actual.distanceCalled) {
    ++stats.physicsDistanceCalls;
    if (reference.transportMode == TransportMode::Physics) {
      if (actual.forcedBoundary)
        ++stats.forcedBoundarySteps;
      else if (actual.inputBoundary)
        ++stats.boundaryInputDistanceCalls;
      else
        ++stats.physicsSafetyDistanceCalls;
    }
  } else {
    ++stats.physicsSafetyPruned;
  }
  if (actual.directionChanged) ++stats.physicsScatters;
  if (opt.checkNormal && expected.boundary) {
    if (actual.normalValid != expected.normalValid) {
      ReportMismatch(opt, expected, "normal valid",
                     std::to_string(actual.normalValid) + " != " + std::to_string(expected.normalValid));
      ++stats.normalMismatches;
      ok = false;
    } else if (expected.normalValid) {
      ++stats.normalComparisons;
      auto const maxDelta = std::max(
          {std::abs(actual.normal[0] - expected.normal[0]), std::abs(actual.normal[1] - expected.normal[1]),
           std::abs(actual.normal[2] - expected.normal[2]), std::abs(actual.normalDotDir - expected.normalDotDir)});
      stats.maxNormalDelta = std::max(stats.maxNormalDelta, maxDelta);
      if (maxDelta > opt.normalTol) {
        ReportMismatch(opt, expected, "normal", "component delta " + std::to_string(maxDelta));
        ++stats.normalMismatches;
        ok = false;
      }
    }
  }

  if (!ok) ++stats.mismatches;
  if (stateCompatible) *stateCompatible = compatible;
  return ok;
}

template <typename Navigator>
bool CheckCompactReference(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference,
                           CheckStats &stats)
{
  bool allOk  = true;
  bool hinted = false;
  stats       = CheckStats{};

  for (auto const &track : reference.tracks) {
    ++stats.tracks;
    TrackRecord actual;
    bool const located = TraceStoredTrack<Navigator>(world, opt, reference, track, /* storeSteps */ false, actual);
    stats.steps += actual.nSteps;
    stats.physicsSafetyPruned += actual.safetyPrunedSteps;
    stats.physicsDistanceCalls += actual.distanceCalls;
    stats.physicsSafetyDistanceCalls += actual.safetyDistanceCalls;
    stats.boundaryInputDistanceCalls += actual.boundaryInputDistanceCalls;
    stats.physicsScatters += actual.scatters;
    stats.forcedBoundarySteps += actual.forcedBoundarySteps;
    stats.boundarySteps += actual.boundarySteps;

    bool const digestOk = actual.digest == track.digest;
    // v3 stable compact references compare topology through the digest and use
    // the checksum as a numeric smoke check. Safety-sensitive checksum replay is
    // only required for legacy safety-including references or strict mode.
    bool const compareChecksum = reference.compactDigestMode != CompactDigestMode::Exact &&
                                 (!reference.compactChecksumIncludesSafety || opt.strictSafety);
    bool const checksumOk      = !compareChecksum || Close(actual.checksum, track.checksum, opt.absTol, opt.relTol);
    bool const sameTopology    = actual.initialPath == track.initialPath && actual.nSteps == track.nSteps &&
                                 actual.outsideAtEnd == track.outsideAtEnd;
    bool const ok              = located && sameTopology && digestOk && checksumOk;
    if (ok) continue;

    ++stats.mismatches;
    allOk = false;
    if (opt.verbose || !hinted) {
      std::cerr << "Compact reference mismatch track " << track.id << ":" << " located=" << located
                << " initial_path=" << actual.initialPath << " != " << track.initialPath << " nsteps=" << actual.nSteps
                << " != " << track.nSteps << " outside=" << actual.outsideAtEnd << " != " << track.outsideAtEnd
                << " digest=" << DigestString(actual.digest) << " != " << DigestString(track.digest)
                << " checksum=" << std::setprecision(17) << actual.checksum << " != " << track.checksum << "\n";
    }
    if (!hinted) {
      PrintReplayHint(opt, track.id, -1, "compact_digest");
      hinted = true;
    }
  }
  return allOk;
}

bool PrepareCalls(VPlacedVolume const *world, ReferenceData const &reference, std::vector<PreparedCall> &distanceCalls,
                  std::vector<PreparedCall> &safetyCalls)
{
  // Reconstruct states before timing so standalone call benchmarks measure the
  // navigation calls, not reference parsing or state setup.
  distanceCalls.clear();
  safetyCalls.clear();
  for (auto const &track : reference.tracks) {
    for (auto const &step : track.steps) {
      PreparedCall call;
      call.point     = step.point;
      call.direction = step.direction;
      call.limit     = step.forcedBoundary ? vecgeom::kInfLength : step.limit;
      call.expected  = &step;
      if (!ResetStepInputState(world, step, call.state)) {
        std::cerr << "Cannot reconstruct input state " << step.inPath << " for track " << step.trackId << " step "
                  << step.stepId << "\n";
        return false;
      }
      if (step.distanceCalled) distanceCalls.push_back(call);
      if (!call.state.IsOnBoundary() && step.safetyLimit >= 0. && reference.hasLimitedSafetyReference) {
        call.safetyLimit = step.safetyLimit;
        safetyCalls.push_back(call);
      }
    }
  }
  return true;
}

template <typename BVH_t, typename Navigator, typename BVHGetter>
BVHTraversalStats CollectBVHTraversalStatsImpl(Options const &opt, std::vector<PreparedCall> const &calls,
                                               BVHGetter getBVH)
{
  struct WorkEstimate {
    double nodes              = 0.;
    double boxes              = 0.;
    double candidates         = 0.;
    double originalNodes      = 0.;
    double originalBoxes      = 0.;
    double originalCandidates = 0.;
  };

  BVHTraversalStats stats;
  int previousTrack = -1;
  std::vector<int> candidateIds;
  std::unordered_map<int, WorkEstimate> workEstimates;
  std::unordered_map<int, std::unique_ptr<BVH_t>> originalBVHs;
  std::unordered_map<int, std::size_t> volumeIndices;

  for (auto const &call : calls) {
    ++stats.distanceCalls;
    if (call.expected && call.expected->trackId != previousTrack) {
      previousTrack = call.expected->trackId;
      ++stats.tracks;
    }
    if (call.state.IsOutside() || call.state.Top() == nullptr) continue;

    auto const *placed = call.state.Top();
    if (placed->GetDaughters().size() == 0) continue;

    Transformation3D matrix;
    call.state.TopMatrix(matrix);
    auto const localPoint     = matrix.Transform(call.point);
    auto const localDirection = matrix.TransformDirection(call.direction);

    Precision initialStep = placed->DistanceToOut(localPoint, localDirection, call.limit);
    if (initialStep == vecgeom::kInfLength) initialStep = 0.;
    initialStep = vecgeom::Min(initialStep, Precision(call.limit));
    if (initialStep < vecgeom::kTolerance) continue;

    const int logicalVolumeId = placed->GetLogicalVolume()->id();
    auto const *bvh           = getBVH(logicalVolumeId);
    if (!bvh) continue;
    ++stats.daughterTraversals;

    auto [volumeIt, volumeInserted] = volumeIndices.emplace(logicalVolumeId, stats.volumes.size());
    if (volumeInserted) {
      auto const *logical = placed->GetLogicalVolume();
      stats.volumes.push_back(BVHVolumeWorkStats{logicalVolumeId, logical->GetName(),
                                                 static_cast<long>(logical->GetDaughters().size()),
                                                 bvh->GetRootNChild()});
    }
    auto &volume = stats.volumes[volumeIt->second];
    ++volume.traversals;

    auto [estimateIt, inserted] = workEstimates.emplace(logicalVolumeId, WorkEstimate{});
    if (inserted) {
      int nOriginalDaughters = 0;
      auto *originalDaughterAABBs =
          vecgeom::ABBoxManager<Precision>::Instance().GetABBoxes(placed->GetLogicalVolume(), nOriginalDaughters);
      auto originalBVH = std::make_unique<BVH_t>(logicalVolumeId, originalDaughterAABBs, nOriginalDaughters,
                                                 BVH_t::VolumeNavigationBuildConfig(nOriginalDaughters));
      bvh->EstimateTraversalWork(estimateIt->second.nodes, estimateIt->second.boxes, estimateIt->second.candidates);
      originalBVH->EstimateTraversalWork(estimateIt->second.originalNodes, estimateIt->second.originalBoxes,
                                         estimateIt->second.originalCandidates);
      originalBVHs.emplace(logicalVolumeId, std::move(originalBVH));
    }
    stats.estimatedNodeVisits += estimateIt->second.nodes;
    stats.estimatedPrimitiveBoxTests += estimateIt->second.boxes;
    stats.estimatedSolidCalls += estimateIt->second.candidates;
    stats.originalEstimatedNodeVisits += estimateIt->second.originalNodes;
    stats.originalEstimatedPrimitiveTests += estimateIt->second.originalBoxes;
    stats.originalEstimatedSolidCalls += estimateIt->second.originalCandidates;

    Precision selectedStep = initialStep;
    long selectedCandidate = -1;
    BVHNavigatorTestAccess::CheckDaughterIntersections<Navigator>(*bvh, localPoint, localDirection, selectedStep, -1,
                                                                  selectedCandidate);

    Precision benchmarkStep = initialStep;
    long benchmarkCandidate = -1;
    long primitiveBoxTests  = 0;
    long visitedLeaves      = 0;
    long cutNodes           = 0;
    long stackedNodes       = 0;
    long intersectedBoxes   = 0;
    long solidCalls         = 0;
    long deferredNodes      = 0;
    long prunableDeferred   = 0;
    long maximumStackDepth  = 0;
    candidateIds.clear();
    BVHTraversalProbeNavigator::candidateIds = &candidateIds;
    BVHNavigatorTestAccess::CheckDaughterIntersectionsBenchmark<BVHTraversalProbeNavigator>(
        *bvh, localPoint, localDirection, benchmarkStep, -1, benchmarkCandidate, primitiveBoxTests, visitedLeaves,
        cutNodes, stackedNodes, &intersectedBoxes, &solidCalls, &deferredNodes, &prunableDeferred, &maximumStackDepth);
    BVHTraversalProbeNavigator::candidateIds = nullptr;

    if (selectedCandidate != benchmarkCandidate || !Close(selectedStep, benchmarkStep, opt.absTol, opt.relTol) ||
        solidCalls != long(candidateIds.size())) {
      ++stats.traversalMismatches;
    }

    stats.visitedNodes += 1 + stackedNodes;
    stats.visitedLeaves += visitedLeaves;
    stats.primitiveBoxTests += primitiveBoxTests;
    stats.intersectedBoxes += intersectedBoxes;
    stats.solidCalls += solidCalls;
    stats.cutNodes += cutNodes;
    stats.stackedNodes += stackedNodes;
    stats.deferredNodes += deferredNodes;
    stats.prunableDeferredNodes += prunableDeferred;
    stats.maximumStackDepth = std::max(stats.maximumStackDepth, maximumStackDepth);

    volume.visitedNodes += 1 + stackedNodes;
    volume.visitedLeaves += visitedLeaves;
    volume.primitiveBoxTests += primitiveBoxTests;
    volume.filteredBoxes += intersectedBoxes;
    volume.solidCalls += solidCalls;
    volume.deferredNodes += deferredNodes;
    volume.prunableDeferred += prunableDeferred;
    volume.maximumStackDepth = std::max(volume.maximumStackDepth, maximumStackDepth);

    std::sort(candidateIds.begin(), candidateIds.end());
    auto const uniqueEnd      = std::unique(candidateIds.begin(), candidateIds.end());
    auto const uniqueCalls    = long(std::distance(candidateIds.begin(), uniqueEnd));
    auto const duplicateCalls = solidCalls - uniqueCalls;
    stats.uniqueSolidCalls += uniqueCalls;
    stats.duplicateSolidCalls += duplicateCalls;
    if (duplicateCalls > 0) ++stats.callsWithDuplicates;
    volume.duplicateCalls += duplicateCalls;

    Precision originalStep  = initialStep;
    long originalCandidate  = -1;
    long originalBoxTests   = 0;
    long originalLeaves     = 0;
    long originalCutNodes   = 0;
    long originalStacked    = 0;
    long originalSolidCalls = 0;
    candidateIds.clear();
    BVHTraversalProbeNavigator::candidateIds = &candidateIds;
    BVHNavigatorTestAccess::CheckDaughterIntersectionsBenchmark<BVHTraversalProbeNavigator>(
        *originalBVHs.at(logicalVolumeId), localPoint, localDirection, originalStep, -1, originalCandidate,
        originalBoxTests, originalLeaves, originalCutNodes, originalStacked, nullptr, &originalSolidCalls);
    BVHTraversalProbeNavigator::candidateIds = nullptr;

    stats.originalVisitedNodes += 1 + originalStacked;
    stats.originalPrimitiveBoxTests += originalBoxTests;
    stats.originalSolidCalls += originalSolidCalls;
    if (originalSolidCalls != long(candidateIds.size()) || originalCandidate != benchmarkCandidate ||
        !Close(originalStep, benchmarkStep, opt.absTol, opt.relTol)) {
      ++stats.originalResultDifferences;
    }
  }

  std::sort(stats.volumes.begin(), stats.volumes.end(), [](auto const &left, auto const &right) {
    if (left.visitedNodes != right.visitedNodes) return left.visitedNodes > right.visitedNodes;
    if (left.solidCalls != right.solidCalls) return left.solidCalls > right.solidCalls;
    return left.logicalVolumeId < right.logicalVolumeId;
  });

  return stats;
}

BVHTraversalStats CollectBVHTraversalStats(Options const &opt, std::vector<PreparedCall> const &calls)
{
  return CollectBVHTraversalStatsImpl<BenchmarkIndexedBVH, BVHNavigator>(
      opt, calls, [](int id) { return vecgeom::BVHManager::GetBVH(id); });
}

void PrintBVHVolumeHotspots(std::vector<BVHVolumeWorkStats> const &volumes, char const *query)
{
  constexpr std::size_t maxHotspots = 10;
  long totalNodes                   = 0;
  for (auto const &volume : volumes) {
    if (volume.daughters > 1) totalNodes += volume.visitedNodes;
  }

  std::size_t rank = 0;
  for (auto const &volume : volumes) {
    if (volume.daughters <= 1) continue;
    auto const perTraversal = [&](long value) {
      return volume.traversals > 0 ? double(value) / double(volume.traversals) : 0.;
    };
    auto const leafOccupancy =
        volume.visitedLeaves > 0 ? double(volume.primitiveBoxTests) / double(volume.visitedLeaves) : 0.;
    auto const nodeShare = totalNodes > 0 ? double(volume.visitedNodes) / double(totalNodes) : 0.;

    std::cout << "bvh_volume_hotspot" << " query=" << query << " backend=indexed_bvh" << " rank=" << ++rank
              << " logical_volume_id=" << volume.logicalVolumeId << " name=" << std::quoted(volume.name)
              << " daughters=" << volume.daughters << " primitive_boxes=" << volume.primitiveBoxes
              << " traversals=" << volume.traversals << " visited_nodes=" << volume.visitedNodes
              << " nontrivial_node_share=" << nodeShare << " visited_leaves=" << volume.visitedLeaves
              << " primitive_box_tests=" << volume.primitiveBoxTests << " qualified_boxes=" << volume.filteredBoxes
              << " solid_calls=" << volume.solidCalls << " duplicate_calls=" << volume.duplicateCalls
              << " deferred_nodes=" << volume.deferredNodes << " prunable_deferred_nodes=" << volume.prunableDeferred
              << " maximum_stack_depth=" << volume.maximumStackDepth
              << " nodes_per_traversal=" << perTraversal(volume.visitedNodes)
              << " boxes_per_traversal=" << perTraversal(volume.primitiveBoxTests)
              << " solid_calls_per_traversal=" << perTraversal(volume.solidCalls)
              << " observed_leaf_occupancy=" << leafOccupancy << "\n";
    if (rank == maxHotspots) break;
  }
}

void PrintBVHTraversalStats(BVHTraversalStats const &stats)
{
  auto const perDistanceCall = [&](long value) {
    return stats.distanceCalls > 0 ? double(value) / double(stats.distanceCalls) : 0.;
  };
  auto const perTraversal = [&](long value) {
    return stats.daughterTraversals > 0 ? double(value) / double(stats.daughterTraversals) : 0.;
  };
  auto const perTrack  = [&](long value) { return stats.tracks > 0 ? double(value) / double(stats.tracks) : 0.; };
  auto const reduction = [](double original, double split) {
    return original > 0. ? (original - split) / original : 0.;
  };

  std::cout << "bvh_traversal_stats backend=indexed_bvh" << " distance_calls=" << stats.distanceCalls
            << " tracks=" << stats.tracks << " daughter_traversals=" << stats.daughterTraversals
            << " visited_nodes=" << stats.visitedNodes << " visited_leaves=" << stats.visitedLeaves
            << " primitive_box_tests=" << stats.primitiveBoxTests << " intersected_boxes=" << stats.intersectedBoxes
            << " solid_calls=" << stats.solidCalls << " unique_solid_calls=" << stats.uniqueSolidCalls
            << " duplicate_solid_calls=" << stats.duplicateSolidCalls
            << " calls_with_duplicates=" << stats.callsWithDuplicates << " cut_nodes=" << stats.cutNodes
            << " stacked_nodes=" << stats.stackedNodes << " traversal_mismatches=" << stats.traversalMismatches
            << " deferred_nodes=" << stats.deferredNodes << " prunable_deferred_nodes=" << stats.prunableDeferredNodes
            << " maximum_stack_depth=" << stats.maximumStackDepth
            << " original_visited_nodes=" << stats.originalVisitedNodes
            << " original_primitive_box_tests=" << stats.originalPrimitiveBoxTests
            << " original_solid_calls=" << stats.originalSolidCalls
            << " original_result_differences=" << stats.originalResultDifferences
            << " node_reduction=" << reduction(stats.originalVisitedNodes, stats.visitedNodes)
            << " primitive_box_reduction=" << reduction(stats.originalPrimitiveBoxTests, stats.primitiveBoxTests)
            << " solid_call_reduction=" << reduction(stats.originalSolidCalls, stats.solidCalls)
            << " estimated_node_visits=" << stats.estimatedNodeVisits
            << " estimated_primitive_box_tests=" << stats.estimatedPrimitiveBoxTests
            << " estimated_solid_calls=" << stats.estimatedSolidCalls
            << " original_estimated_node_visits=" << stats.originalEstimatedNodeVisits
            << " original_estimated_primitive_box_tests=" << stats.originalEstimatedPrimitiveTests
            << " original_estimated_solid_calls=" << stats.originalEstimatedSolidCalls
            << " estimated_node_reduction=" << reduction(stats.originalEstimatedNodeVisits, stats.estimatedNodeVisits)
            << " estimated_primitive_box_reduction="
            << reduction(stats.originalEstimatedPrimitiveTests, stats.estimatedPrimitiveBoxTests)
            << " estimated_solid_call_reduction="
            << reduction(stats.originalEstimatedSolidCalls, stats.estimatedSolidCalls)
            << " nodes_per_distance_call=" << perDistanceCall(stats.visitedNodes)
            << " boxes_per_distance_call=" << perDistanceCall(stats.primitiveBoxTests)
            << " solid_calls_per_distance_call=" << perDistanceCall(stats.solidCalls)
            << " duplicate_calls_per_distance_call=" << perDistanceCall(stats.duplicateSolidCalls)
            << " boxes_per_daughter_traversal=" << perTraversal(stats.primitiveBoxTests)
            << " solid_calls_per_daughter_traversal=" << perTraversal(stats.solidCalls)
            << " duplicate_calls_per_daughter_traversal=" << perTraversal(stats.duplicateSolidCalls)
            << " duplicate_calls_per_track=" << perTrack(stats.duplicateSolidCalls) << "\n";
  PrintBVHVolumeHotspots(stats.volumes, "distance");
}

template <typename BVH_t, typename Navigator, typename BVHGetter>
BVHSafetyTraversalStats CollectBVHSafetyTraversalStatsImpl(Options const &opt, std::vector<PreparedCall> const &calls,
                                                           BVHGetter getBVH)
{
  struct WorkEstimate {
    double nodes              = 0.;
    double boxes              = 0.;
    double candidates         = 0.;
    double originalNodes      = 0.;
    double originalBoxes      = 0.;
    double originalCandidates = 0.;
  };

  BVHSafetyTraversalStats stats;
  int previousTrack = -1;
  std::vector<int> candidateIds;
  std::unordered_map<int, WorkEstimate> workEstimates;
  std::unordered_map<int, std::unique_ptr<BVH_t>> originalBVHs;
  std::unordered_map<int, std::size_t> volumeIndices;

  for (auto const &call : calls) {
    ++stats.safetyCalls;
    if (call.expected && call.expected->trackId != previousTrack) {
      previousTrack = call.expected->trackId;
      ++stats.tracks;
    }
    if (call.state.IsOutside() || call.state.Top() == nullptr) continue;

    auto const *placed = call.state.Top();
    if (placed->GetDaughters().size() == 0) continue;

    Transformation3D matrix;
    call.state.TopMatrix(matrix);
    auto const localPoint   = matrix.Transform(call.point);
    Precision initialSafety = placed->SafetyToOut(localPoint);
    if (!(initialSafety > 0.)) continue;
    const Precision limit = vecgeom::Min(initialSafety, Precision(call.safetyLimit));

    const int logicalVolumeId = placed->GetLogicalVolume()->id();
    auto const *bvh           = getBVH(logicalVolumeId);
    if (!bvh) continue;
    ++stats.daughterTraversals;

    auto [volumeIt, volumeInserted] = volumeIndices.emplace(logicalVolumeId, stats.volumes.size());
    if (volumeInserted) {
      auto const *logical = placed->GetLogicalVolume();
      stats.volumes.push_back(BVHVolumeWorkStats{logicalVolumeId, logical->GetName(),
                                                 static_cast<long>(logical->GetDaughters().size()),
                                                 bvh->GetRootNChild()});
    }
    auto &volume = stats.volumes[volumeIt->second];
    ++volume.traversals;

    auto [estimateIt, inserted] = workEstimates.emplace(logicalVolumeId, WorkEstimate{});
    if (inserted) {
      int nOriginalDaughters = 0;
      auto *originalDaughterAABBs =
          vecgeom::ABBoxManager<Precision>::Instance().GetABBoxes(placed->GetLogicalVolume(), nOriginalDaughters);
      auto originalBVH = std::make_unique<BVH_t>(logicalVolumeId, originalDaughterAABBs, nOriginalDaughters,
                                                 BVH_t::VolumeNavigationBuildConfig(nOriginalDaughters));
      bvh->EstimateSafetyWork(estimateIt->second.nodes, estimateIt->second.boxes, estimateIt->second.candidates);
      originalBVH->EstimateSafetyWork(estimateIt->second.originalNodes, estimateIt->second.originalBoxes,
                                      estimateIt->second.originalCandidates);
      originalBVHs.emplace(logicalVolumeId, std::move(originalBVH));
    }
    stats.estimatedNodeVisits += estimateIt->second.nodes;
    stats.estimatedPrimitiveBoxTests += estimateIt->second.boxes;
    stats.estimatedSolidCalls += estimateIt->second.candidates;
    stats.originalEstimatedNodeVisits += estimateIt->second.originalNodes;
    stats.originalEstimatedBoxTests += estimateIt->second.originalBoxes;
    stats.originalEstimatedSolidCalls += estimateIt->second.originalCandidates;

    const Precision selectedSafety =
        BVHNavigatorTestAccess::ComputeBVHSafety<Navigator>(*bvh, localPoint, initialSafety, limit);

    long visitedNodes = 0, visitedLeaves = 0, primitiveBoxTests = 0, relevantBoxes = 0, limitShortcuts = 0;
    long solidCalls = 0, cutNodes = 0;
    candidateIds.clear();
    BVHTraversalProbeNavigator::candidateIds = &candidateIds;
    const Precision benchmarkSafety = BVHNavigatorTestAccess::ComputeSafetyBenchmark<BVHTraversalProbeNavigator>(
        *bvh, localPoint, initialSafety, limit, -vecgeom::kInfLength, visitedNodes, visitedLeaves, primitiveBoxTests,
        relevantBoxes, limitShortcuts, solidCalls, cutNodes);
    BVHTraversalProbeNavigator::candidateIds = nullptr;

    if (!Close(selectedSafety, benchmarkSafety, opt.absTol, opt.relTol) || solidCalls != long(candidateIds.size()))
      ++stats.traversalMismatches;

    stats.visitedNodes += visitedNodes;
    stats.visitedLeaves += visitedLeaves;
    stats.primitiveBoxTests += primitiveBoxTests;
    stats.relevantBoxes += relevantBoxes;
    stats.limitShortcuts += limitShortcuts;
    stats.solidCalls += solidCalls;
    stats.cutNodes += cutNodes;

    volume.visitedNodes += visitedNodes;
    volume.visitedLeaves += visitedLeaves;
    volume.primitiveBoxTests += primitiveBoxTests;
    volume.filteredBoxes += relevantBoxes;
    volume.solidCalls += solidCalls;

    std::sort(candidateIds.begin(), candidateIds.end());
    auto const uniqueEnd      = std::unique(candidateIds.begin(), candidateIds.end());
    auto const uniqueCalls    = long(std::distance(candidateIds.begin(), uniqueEnd));
    auto const duplicateCalls = solidCalls - uniqueCalls;
    stats.uniqueSolidCalls += uniqueCalls;
    stats.duplicateSolidCalls += duplicateCalls;
    if (duplicateCalls > 0) ++stats.callsWithDuplicates;
    volume.duplicateCalls += duplicateCalls;

    long originalVisitedNodes = 0, originalVisitedLeaves = 0, originalBoxTests = 0, originalRelevantBoxes = 0;
    long originalLimitShortcuts = 0, originalSolidCalls = 0, originalCutNodes = 0;
    candidateIds.clear();
    BVHTraversalProbeNavigator::candidateIds = &candidateIds;
    Precision originalSafety;
    originalSafety = BVHNavigatorTestAccess::ComputeSafetyBenchmark<BVHTraversalProbeNavigator>(
        *originalBVHs.at(logicalVolumeId), localPoint, initialSafety, limit, -vecgeom::kInfLength, originalVisitedNodes,
        originalVisitedLeaves, originalBoxTests, originalRelevantBoxes, originalLimitShortcuts, originalSolidCalls,
        originalCutNodes);
    BVHTraversalProbeNavigator::candidateIds = nullptr;

    stats.originalVisitedNodes += originalVisitedNodes;
    stats.originalPrimitiveBoxTests += originalBoxTests;
    stats.originalRelevantBoxes += originalRelevantBoxes;
    stats.originalLimitShortcuts += originalLimitShortcuts;
    stats.originalSolidCalls += originalSolidCalls;
    if (originalSolidCalls != long(candidateIds.size()) ||
        !Close(originalSafety, benchmarkSafety, opt.absTol, opt.relTol))
      ++stats.originalResultDifferences;
  }

  std::sort(stats.volumes.begin(), stats.volumes.end(), [](auto const &left, auto const &right) {
    if (left.visitedNodes != right.visitedNodes) return left.visitedNodes > right.visitedNodes;
    if (left.solidCalls != right.solidCalls) return left.solidCalls > right.solidCalls;
    return left.logicalVolumeId < right.logicalVolumeId;
  });

  return stats;
}

BVHSafetyTraversalStats CollectBVHSafetyTraversalStats(Options const &opt, std::vector<PreparedCall> const &calls)
{
  return CollectBVHSafetyTraversalStatsImpl<BenchmarkIndexedBVH, BVHNavigator>(
      opt, calls, [](int id) { return vecgeom::BVHManager::GetBVH(id); });
}

void PrintBVHSafetyTraversalStats(BVHSafetyTraversalStats const &stats)
{
  auto const perCall = [&](long value) {
    return stats.safetyCalls > 0 ? double(value) / double(stats.safetyCalls) : 0.;
  };
  auto const reduction = [](double original, double split) {
    return original > 0. ? (original - split) / original : 0.;
  };

  std::cout << "bvh_safety_traversal_stats backend=indexed_bvh" << " safety_calls=" << stats.safetyCalls
            << " tracks=" << stats.tracks << " daughter_traversals=" << stats.daughterTraversals
            << " visited_nodes=" << stats.visitedNodes << " visited_leaves=" << stats.visitedLeaves
            << " primitive_box_tests=" << stats.primitiveBoxTests << " relevant_boxes=" << stats.relevantBoxes
            << " limit_shortcuts=" << stats.limitShortcuts << " solid_calls=" << stats.solidCalls
            << " unique_solid_calls=" << stats.uniqueSolidCalls
            << " duplicate_solid_calls=" << stats.duplicateSolidCalls
            << " calls_with_duplicates=" << stats.callsWithDuplicates << " cut_nodes=" << stats.cutNodes
            << " traversal_mismatches=" << stats.traversalMismatches
            << " original_visited_nodes=" << stats.originalVisitedNodes
            << " original_primitive_box_tests=" << stats.originalPrimitiveBoxTests
            << " original_relevant_boxes=" << stats.originalRelevantBoxes
            << " original_limit_shortcuts=" << stats.originalLimitShortcuts
            << " original_solid_calls=" << stats.originalSolidCalls
            << " original_result_differences=" << stats.originalResultDifferences
            << " node_reduction=" << reduction(stats.originalVisitedNodes, stats.visitedNodes)
            << " primitive_box_reduction=" << reduction(stats.originalPrimitiveBoxTests, stats.primitiveBoxTests)
            << " solid_call_reduction=" << reduction(stats.originalSolidCalls, stats.solidCalls)
            << " estimated_node_visits=" << stats.estimatedNodeVisits
            << " estimated_primitive_box_tests=" << stats.estimatedPrimitiveBoxTests
            << " estimated_solid_calls=" << stats.estimatedSolidCalls
            << " original_estimated_node_visits=" << stats.originalEstimatedNodeVisits
            << " original_estimated_primitive_box_tests=" << stats.originalEstimatedBoxTests
            << " original_estimated_solid_calls=" << stats.originalEstimatedSolidCalls
            << " estimated_node_reduction=" << reduction(stats.originalEstimatedNodeVisits, stats.estimatedNodeVisits)
            << " estimated_primitive_box_reduction="
            << reduction(stats.originalEstimatedBoxTests, stats.estimatedPrimitiveBoxTests)
            << " estimated_solid_call_reduction="
            << reduction(stats.originalEstimatedSolidCalls, stats.estimatedSolidCalls)
            << " nodes_per_safety_call=" << perCall(stats.visitedNodes)
            << " boxes_per_safety_call=" << perCall(stats.primitiveBoxTests)
            << " solid_calls_per_safety_call=" << perCall(stats.solidCalls)
            << " duplicate_calls_per_safety_call=" << perCall(stats.duplicateSolidCalls) << "\n";
  PrintBVHVolumeHotspots(stats.volumes, "safety");
}

#ifdef VECGEOM_DEVICE_INTERFACE
bool ResetExpectedStateFromPath(VPlacedVolume const *world, std::string const &path, NavigationState &state)
{
  if (path == "outside") {
    state.Clear();
    return true;
  }
  return ResetStateFromPath(world, path, state);
}

bool PrepareGpuReplay(VPlacedVolume const *world, ReferenceData const &reference,
                      std::vector<bvhnavbench::GpuStepData> &steps, std::vector<NavigationState> &initialStates,
                      std::vector<NavigationState> &inputStates, std::vector<NavigationState> &nextStates,
                      std::vector<NavigationState> &outStates, std::vector<bvhnavbench::GpuTrackRange> &trackRanges)
{
  steps.clear();
  initialStates.clear();
  inputStates.clear();
  nextStates.clear();
  outStates.clear();
  trackRanges.clear();

  for (auto const &track : reference.tracks) {
    NavigationState initial;
    if (!ResetExpectedStateFromPath(world, track.initialPath, initial)) {
      std::cerr << "Cannot reconstruct initial state " << track.initialPath << " for track " << track.id << "\n";
      return false;
    }
    initialStates.push_back(initial);

    bvhnavbench::GpuTrackRange range;
    range.firstStep = static_cast<int>(steps.size());
    range.stepCount = static_cast<int>(track.steps.size());
    trackRanges.push_back(range);

    for (std::size_t stepIndex = 0; stepIndex < track.steps.size(); ++stepIndex) {
      auto const &step = track.steps[stepIndex];
      NavigationState input, next, output;
      if (!ResetStepInputState(world, step, input) || !ResetExpectedStateFromPath(world, step.nextPath, next) ||
          !ResetExpectedStateFromPath(world, step.outPath, output)) {
        std::cerr << "Cannot reconstruct reference states for track " << step.trackId << " step " << step.stepId
                  << "\n";
        return false;
      }
      inputStates.push_back(input);
      nextStates.push_back(next);
      outStates.push_back(output);

      bvhnavbench::GpuStepData gpuStep;
      auto const scatteredDirection = DeterministicScatteredDirection(reference, step.trackId, step.stepId);
      for (int axis = 0; axis < 3; ++axis) {
        gpuStep.point[axis]              = step.point[axis];
        gpuStep.direction[axis]          = step.direction[axis];
        gpuStep.scatteredDirection[axis] = scatteredDirection[axis];
        gpuStep.refNormal[axis]          = step.normal[axis];
      }
      gpuStep.limit               = step.limit;
      gpuStep.safetyLimit         = reference.hasLimitedSafetyReference ? step.safetyLimit : -1.;
      gpuStep.refSafety           = step.safety;
      gpuStep.refLimitedSafety    = step.limitedSafety;
      gpuStep.refStep             = step.step;
      gpuStep.refNormalDotDir     = step.normalDotDir;
      gpuStep.refBoundary         = step.boundary ? 1 : 0;
      gpuStep.refOutside          = step.outside ? 1 : 0;
      gpuStep.refNormalValid      = step.normalValid ? 1 : 0;
      gpuStep.refDistanceCalled   = step.distanceCalled ? 1 : 0;
      gpuStep.refDirectionChanged = step.directionChanged ? 1 : 0;
      gpuStep.refForcedBoundary   = step.forcedBoundary ? 1 : 0;
      for (std::size_t nextStep = stepIndex + 1;
           nextStep < track.steps.size() && IsZeroReferenceStep(track.steps[nextStep].step); ++nextStep) {
        gpuStep.nextZeroStepIndex = range.firstStep + static_cast<int>(nextStep);
      }
      steps.push_back(gpuStep);
    }
  }
  return true;
}

bool SliceGpuReplayTrack(std::vector<bvhnavbench::GpuStepData> const &steps,
                         std::vector<NavigationState> const &initialStates,
                         std::vector<NavigationState> const &inputStates,
                         std::vector<NavigationState> const &nextStates, std::vector<NavigationState> const &outStates,
                         std::vector<bvhnavbench::GpuTrackRange> const &trackRanges, int trackId, int prefixSteps,
                         std::vector<bvhnavbench::GpuStepData> &slicedSteps,
                         std::vector<NavigationState> &slicedInitialStates,
                         std::vector<NavigationState> &slicedInputStates,
                         std::vector<NavigationState> &slicedNextStates, std::vector<NavigationState> &slicedOutStates,
                         std::vector<bvhnavbench::GpuTrackRange> &slicedTrackRanges)
{
  if (trackId < 0 || trackId >= static_cast<int>(trackRanges.size())) return false;
  auto const range = trackRanges[trackId];
  auto const count = std::min(prefixSteps, range.stepCount);
  if (count <= 0) return false;

  slicedSteps.assign(steps.begin() + range.firstStep, steps.begin() + range.firstStep + count);
  for (auto &step : slicedSteps) {
    if (step.nextZeroStepIndex < range.firstStep || step.nextZeroStepIndex >= range.firstStep + count) {
      step.nextZeroStepIndex = -1;
    } else {
      step.nextZeroStepIndex -= range.firstStep;
    }
  }
  slicedInitialStates.assign(1, initialStates[trackId]);
  slicedInputStates.assign(inputStates.begin() + range.firstStep, inputStates.begin() + range.firstStep + count);
  slicedNextStates.assign(nextStates.begin() + range.firstStep, nextStates.begin() + range.firstStep + count);
  slicedOutStates.assign(outStates.begin() + range.firstStep, outStates.begin() + range.firstStep + count);
  slicedTrackRanges.assign(1, bvhnavbench::GpuTrackRange{0, count});
  return true;
}

int ScanGpuReplay(Options const &opt, TransportMode transportMode, std::vector<bvhnavbench::GpuStepData> const &steps,
                  std::vector<NavigationState> const &initialStates, std::vector<NavigationState> const &inputStates,
                  std::vector<NavigationState> const &nextStates, std::vector<NavigationState> const &outStates,
                  std::vector<bvhnavbench::GpuTrackRange> const &trackRanges)
{
  std::vector<bvhnavbench::GpuStepData> slicedSteps;
  std::vector<NavigationState> slicedInitialStates;
  std::vector<NavigationState> slicedInputStates;
  std::vector<NavigationState> slicedNextStates;
  std::vector<NavigationState> slicedOutStates;
  std::vector<bvhnavbench::GpuTrackRange> slicedTrackRanges;

  std::cout << "gpu_scan tracks=" << trackRanges.size() << "\n";
  for (int track = 0; track < static_cast<int>(trackRanges.size()); ++track) {
    auto const range = trackRanges[track];
    for (int prefix = 1; prefix <= range.stepCount; ++prefix) {
      if (!SliceGpuReplayTrack(steps, initialStates, inputStates, nextStates, outStates, trackRanges, track, prefix,
                               slicedSteps, slicedInitialStates, slicedInputStates, slicedNextStates, slicedOutStates,
                               slicedTrackRanges)) {
        std::cerr << "gpu_scan cannot slice track=" << track << " prefix_steps=" << prefix << "\n";
        return 1;
      }

      std::cout << "gpu_scan_try track=" << track << " prefix_steps=" << prefix << " first_step=" << range.firstStep
                << " last_step=" << (range.firstStep + prefix - 1) << std::endl;
      int const stepIndex      = range.firstStep + prefix - 1;
      char const *stageNames[] = {"transport_safety", "distance_to_out", "daughter_intersections",
                                  "distance_full",    "transport",       "limited_safety"};
      for (int stage = 0; stage < 6; ++stage) {
        double checksum = 0.;
        std::cout << "gpu_stage_try track=" << track << " local_step=" << (prefix - 1) << " step_index=" << stepIndex
                  << " stage=" << stageNames[stage] << std::endl;
        try {
          bvhnavbench::RunBVHNavigationSingleStepStageOnGpu(&steps[stepIndex], &inputStates[stepIndex], stage,
                                                            opt.checkNormal, checksum);
        } catch (std::exception const &err) {
          std::cerr << "gpu_stage_crash track=" << track << " local_step=" << (prefix - 1)
                    << " step_index=" << stepIndex << " stage=" << stageNames[stage] << " what=" << err.what() << "\n";
          return 1;
        }

        if (stage == 1) {
          auto const *top       = inputStates[stepIndex].Top();
          auto const nDaughters = top ? top->GetDaughters().size() : 0;
          constexpr auto kLimit = std::size_t{64};
          if (nDaughters <= kLimit) {
            for (std::size_t prim = 0; prim < nDaughters; ++prim) {
              double candidateChecksum = 0.;
              std::cout << "gpu_candidate_try track=" << track << " local_step=" << (prefix - 1)
                        << " step_index=" << stepIndex << " prim=" << prim << std::endl;
              try {
                bvhnavbench::RunBVHNavigationSingleStepStageOnGpu(&steps[stepIndex], &inputStates[stepIndex],
                                                                  int(10 + prim), opt.checkNormal, candidateChecksum);
              } catch (std::exception const &err) {
                std::cerr << "gpu_candidate_crash track=" << track << " local_step=" << (prefix - 1)
                          << " step_index=" << stepIndex << " prim=" << prim << " what=" << err.what() << "\n";
                return 1;
              }
            }
          } else {
            std::cout << "gpu_candidate_scan_skipped track=" << track << " local_step=" << (prefix - 1)
                      << " step_index=" << stepIndex << " daughters=" << nDaughters << " limit=" << kLimit << "\n";
          }
        }
      }

      bvhnavbench::GpuBenchmarkResult stats;
      try {
        int const errors = bvhnavbench::RunBVHNavigationBenchmarkOnGpu(
            slicedSteps.data(), slicedInitialStates.data(), slicedInputStates.data(), slicedNextStates.data(),
            slicedOutStates.data(), slicedTrackRanges.data(), 1, static_cast<int>(slicedSteps.size()), opt.repeat,
            opt.absTol, opt.relTol, opt.normalTol, opt.strictSafety, opt.checkNormal, transportMode, stats);
        if (errors != 0) {
          std::cerr << "gpu_scan_mismatch track=" << track << " prefix_steps=" << prefix
                    << " transport_mismatches=" << stats.transportMismatches
                    << " normal_mismatches=" << stats.normalMismatches
                    << " safety_mismatches=" << stats.safetyMismatches
                    << " distance_mismatches=" << stats.distanceMismatches << "\n";
          return 1;
        }
      } catch (std::exception const &err) {
        std::cerr << "gpu_scan_crash track=" << track << " prefix_steps=" << prefix << " local_step=" << (prefix - 1)
                  << " first_step=" << range.firstStep << " step_index=" << (range.firstStep + prefix - 1)
                  << " what=" << err.what() << "\n";
        return 1;
      }
    }
  }
  std::cout << "gpu_scan status=pass\n";
  return 0;
}

int FindStepIndex(std::vector<bvhnavbench::GpuTrackRange> const &trackRanges, int trackId, int stepId)
{
  if (trackId < 0 || trackId >= static_cast<int>(trackRanges.size())) return -1;
  auto const range = trackRanges[trackId];
  if (stepId < 0 || stepId >= range.stepCount) return -1;
  return range.firstStep + stepId;
}

bool PrintGpuDebugStep(Options const &opt, TransportMode transportMode,
                       std::vector<bvhnavbench::GpuStepData> const &steps,
                       std::vector<NavigationState> const &inputStates, std::vector<NavigationState> const &nextStates,
                       std::vector<bvhnavbench::GpuTrackRange> const &trackRanges)
{
  int const stepIndex = FindStepIndex(trackRanges, opt.debugTrack, opt.debugStep);
  if (stepIndex < 0) {
    std::cerr << "Cannot find GPU replay step for track=" << opt.debugTrack << " step=" << opt.debugStep << "\n";
    return false;
  }

  auto const &step = steps[stepIndex];
  std::cout << "gpu_debug track=" << opt.debugTrack << " step=" << opt.debugStep << " step_index=" << stepIndex
            << " step_limit=" << std::setprecision(17) << step.limit << " safety_limit=" << step.safetyLimit
            << " expected_safety=" << step.refSafety << " expected_limited_safety=" << step.refLimitedSafety
            << " expected_step=" << step.refStep << " expected_boundary=" << step.refBoundary
            << " expected_outside=" << step.refOutside << "\n";

  char const *stageNames[] = {"transport_safety", "distance_to_out", "daughter_intersections",
                              "distance_full",    "transport",       "limited_safety"};
  for (int stage = 0; stage < 6; ++stage) {
    double checksum = 0.;
    bvhnavbench::RunBVHNavigationSingleStepStageOnGpu(&steps[stepIndex], &inputStates[stepIndex], stage,
                                                      opt.checkNormal, checksum);
    std::cout << "gpu_debug_stage name=" << stageNames[stage] << " checksum=" << std::setprecision(17) << checksum
              << "\n";
  }

  bvhnavbench::NavigationStepResult result;
  NavigationState boundaryState;
  NavigationState relocatedState;
  bvhnavbench::RunBVHNavigationSingleStepDebugOnGpu(&steps[stepIndex], &inputStates[stepIndex], opt.checkNormal,
                                                    transportMode, result, &boundaryState, &relocatedState);
  std::cout << "gpu_debug_result safety=" << std::setprecision(17) << result.safety << " step=" << result.step
            << " boundary=" << result.boundary << " outside=" << result.outside
            << " normal_valid=" << result.normalValid << " boundary_path=" << StatePath(boundaryState)
            << " relocated_path=" << StatePath(relocatedState) << "\n";
  PrintStateDetails("gpu_boundary", boundaryState);
  PrintStateDetails("gpu_relocated", relocatedState);
  auto const range = trackRanges[opt.debugTrack];
  if (opt.debugStep + 1 < range.stepCount) {
    auto followupStep = steps[stepIndex + 1];
    Vector3D<Precision> point(step.point[0], step.point[1], step.point[2]);
    Vector3D<Precision> direction(step.direction[0], step.direction[1], step.direction[2]);
    auto const followupPoint = point + result.step * direction;
    for (int axis = 0; axis < 3; ++axis)
      followupStep.point[axis] = followupPoint[axis];

    bvhnavbench::NavigationStepResult followupResult;
    NavigationState followupBoundaryState;
    NavigationState followupRelocatedState;
    bvhnavbench::RunBVHNavigationSingleStepDebugOnGpu(&followupStep, &relocatedState, opt.checkNormal, transportMode,
                                                      followupResult, &followupBoundaryState, &followupRelocatedState);
    auto const refEntryPoint = point + step.refStep * direction;
    auto const gpuEntryPoint = followupPoint;
    auto const tolPoint      = gpuEntryPoint + Precision(10. * vecgeom::kTolerance) * direction;
    auto const midPoint      = gpuEntryPoint + Precision(0.5 * followupResult.step) * direction;
    std::cout << "candidate_overlap_probe tolerance=" << std::setprecision(17) << vecgeom::kTolerance
              << " ref_entry_point=" << FormatVec(refEntryPoint) << " gpu_entry_point=" << FormatVec(gpuEntryPoint)
              << " mid_point=" << FormatVec(midPoint) << "\n";
    PrintCandidateProbe("reference_entry", nextStates[stepIndex], "ref_entry", refEntryPoint, direction,
                        followupStep.limit);
    PrintCandidateProbe("gpu_entry", relocatedState, "ref_entry", refEntryPoint, direction, followupStep.limit);
    PrintCandidateProbe("reference_entry", nextStates[stepIndex], "gpu_entry", gpuEntryPoint, direction,
                        followupStep.limit);
    PrintCandidateProbe("gpu_entry", relocatedState, "gpu_entry", gpuEntryPoint, direction, followupStep.limit);
    PrintCandidateProbe("reference_entry", nextStates[stepIndex], "gpu_entry_plus_10tol", tolPoint, direction,
                        followupStep.limit);
    PrintCandidateProbe("gpu_entry", relocatedState, "gpu_entry_plus_10tol", tolPoint, direction, followupStep.limit);
    PrintCandidateProbe("reference_entry", nextStates[stepIndex], "mid_to_next_boundary", midPoint, direction,
                        followupStep.limit);
    PrintCandidateProbe("gpu_entry", relocatedState, "mid_to_next_boundary", midPoint, direction, followupStep.limit);
    std::cout << "gpu_followup_from_relocated_entry point=" << FormatVec(followupPoint)
              << " limit=" << std::setprecision(17) << followupStep.limit << " input_path=" << StatePath(relocatedState)
              << " input_boundary=" << BoolLabel(relocatedState.IsOnBoundary()) << "\n";
    std::cout << "gpu_followup_result safety=" << std::setprecision(17) << followupResult.safety
              << " step=" << followupResult.step << " boundary=" << followupResult.boundary
              << " outside=" << followupResult.outside << " normal_valid=" << followupResult.normalValid
              << " boundary_path=" << StatePath(followupBoundaryState)
              << " relocated_path=" << StatePath(followupRelocatedState) << "\n";
    PrintStateDetails("gpu_followup_boundary", followupBoundaryState);
    PrintStateDetails("gpu_followup_relocated", followupRelocatedState);
  }
  return true;
}

void PrintGpuStats(bvhnavbench::GpuBenchmarkResult const &stats, double requestedSafetyMean)
{
  auto const effectiveElapsed = stats.transportElapsed + stats.safetyElapsed + stats.distanceElapsed;
  std::cout << "gpu_runtime input_transfer_elapsed_s=" << std::setprecision(17) << stats.inputTransferElapsed
            << " validation_elapsed_s=" << stats.validationElapsed << " effective_elapsed_s=" << effectiveElapsed
            << " cleanup_elapsed_s=" << stats.cleanupElapsed << " total_elapsed_s=" << stats.totalElapsed << "\n";
  std::cout << "gpu_transport" << " tracks=" << stats.tracks << " steps=" << stats.steps << " repeats=" << stats.repeats
            << " mismatches=" << stats.transportMismatches << " normal_mismatches=" << stats.normalMismatches
            << " safety_pruned_steps=" << stats.physicsSafetyPruned << " distance_calls=" << stats.physicsDistanceCalls
            << " safety_distance_calls=" << stats.physicsSafetyDistanceCalls
            << " boundary_input_distance_calls=" << stats.boundaryInputDistanceCalls
            << " scatters=" << stats.physicsScatters << " forced_boundary_steps=" << stats.forcedBoundarySteps
            << " boundary_steps=" << stats.boundarySteps
            << " first_mismatch_track=" << stats.firstTransportMismatchTrack
            << " first_mismatch_step=" << stats.firstTransportMismatchStep
            << " first_mismatch_index=" << stats.firstTransportMismatchIndex
            << " first_normal_mismatch_track=" << stats.firstNormalMismatchTrack
            << " first_normal_mismatch_step=" << stats.firstNormalMismatchStep
            << " first_normal_mismatch_index=" << stats.firstNormalMismatchIndex
            << " elapsed_s=" << stats.transportElapsed << " ns_per_step=" << stats.transportNsPerStep
            << " checksum=" << std::setprecision(17) << stats.transportChecksum << "\n";
  std::cout << "gpu_safety_calls" << " calls=" << stats.safetyCalls << " repeats=" << stats.repeats
            << " mismatches=" << stats.safetyMismatches << " first_mismatch_index=" << stats.firstSafetyMismatchIndex
            << " elapsed_s=" << stats.safetyElapsed << " ns_per_call=" << stats.safetyNsPerCall
            << " limit_model=exponential requested_mean=" << requestedSafetyMean
            << " mean_limit=" << stats.safetyMeanLimit << " max_limit=" << stats.safetyMaxLimit
            << " limit_satisfied=" << stats.safetyLimitSatisfied << " within_limit=" << stats.safetyWithinLimit
            << " safety_changes=" << stats.safetyChanges << " lower_safety=" << stats.lowerSafety
            << " higher_safety=" << stats.higherSafety << " checksum=" << std::setprecision(17) << stats.safetyChecksum
            << "\n";
  std::cout << "gpu_distance_calls" << " calls=" << stats.distanceBenchmarkCalls << " repeats=" << stats.repeats
            << " mismatches=" << stats.distanceMismatches
            << " first_mismatch_index=" << stats.firstDistanceMismatchIndex << " elapsed_s=" << stats.distanceElapsed
            << " ns_per_call=" << stats.distanceNsPerCall << " checksum=" << std::setprecision(17)
            << stats.distanceChecksum << "\n";
}

bool TrackStepFromGlobalIndex(std::vector<bvhnavbench::GpuTrackRange> const &trackRanges, int stepIndex, int &trackId,
                              int &stepId)
{
  for (int track = 0; track < static_cast<int>(trackRanges.size()); ++track) {
    auto const range = trackRanges[track];
    if (stepIndex < range.firstStep || stepIndex >= range.firstStep + range.stepCount) continue;
    trackId = track;
    stepId  = stepIndex - range.firstStep;
    return true;
  }
  return false;
}

void PrintGpuReplayHints(Options const &opt, bvhnavbench::GpuBenchmarkResult const &stats,
                         std::vector<bvhnavbench::GpuTrackRange> const &trackRanges)
{
  if (stats.transportMismatches > 0 && stats.firstTransportMismatchTrack >= 0) {
    PrintReplayHint(opt, stats.firstTransportMismatchTrack, stats.firstTransportMismatchStep, "gpu_transport", true);
  }
  if (stats.normalMismatches > 0 && stats.firstNormalMismatchTrack >= 0) {
    PrintReplayHint(opt, stats.firstNormalMismatchTrack, stats.firstNormalMismatchStep, "gpu_normal", true);
  }
  if (stats.safetyMismatches > 0 && stats.firstSafetyMismatchIndex >= 0) {
    int track = -1;
    int step  = -1;
    if (TrackStepFromGlobalIndex(trackRanges, stats.firstSafetyMismatchIndex, track, step)) {
      PrintReplayHint(opt, track, step, "gpu_safety", true);
    }
  }
  if (stats.distanceMismatches > 0 && stats.firstDistanceMismatchIndex >= 0) {
    int track = -1;
    int step  = -1;
    if (TrackStepFromGlobalIndex(trackRanges, stats.firstDistanceMismatchIndex, track, step)) {
      PrintReplayHint(opt, track, step, "gpu_distance", true);
    }
  }
}
#endif

template <typename Navigator>
bool CheckDistanceCall(Options const &opt, PreparedCall const &call)
{
  NavigationState nextState;
  NavigationState relocatedState;
  auto const step      = NavigatorAdapter<Navigator>::ComputeStepAndStates(call.point, call.direction, call.limit,
                                                                           call.state, nextState, relocatedState);
  auto const *expected = call.expected;
  bool ok              = true;
  if (!Close(step, expected->step, opt.absTol, opt.relTol)) ok = false;
  if (nextState.IsOnBoundary() != expected->boundary) ok = false;
  if (StatePath(nextState) != expected->nextPath) ok = false;
  return ok;
}

template <typename Navigator>
CallBenchStats BenchmarkSafetyCalls(Options const &opt, std::vector<PreparedCall> const &calls, double requestedMean,
                                    TransportMode transportMode)
{
  CallBenchStats stats;
  stats.calls         = static_cast<int>(calls.size());
  stats.repeats       = opt.repeat;
  stats.requestedMean = requestedMean;
  Stopwatch timer;
  timer.Start();
  for (std::size_t i = 0; i < calls.size(); ++i) {
    auto const &call  = calls[i];
    auto const safety = NavigatorAdapter<Navigator>::ComputeSafety(call.point, call.state, call.safetyLimit);
    stats.meanLimit += call.safetyLimit;
    stats.maxLimit = std::max(stats.maxLimit, call.safetyLimit);
    if (EffectiveSafety(safety) >= call.safetyLimit) {
      ++stats.limitSatisfied;
    } else {
      ++stats.withinLimit;
    }
    auto const safetyChange =
        LimitedSafetyChange(safety, call.expected->limitedSafety, call.safetyLimit, opt.absTol, opt.relTol);
    if (safetyChange != 0) {
      ++stats.safetyChanges;
      if (safetyChange < 0)
        ++stats.lowerSafety;
      else
        ++stats.higherSafety;
    }
    bool const diagnosticSafety = transportMode == TransportMode::Physics && !opt.strictSafety;
    bool const estimateAccepted =
        diagnosticSafety || LimitedSafetyAccepted(safety, call.expected->limitedSafety, call.safetyLimit, opt.absTol,
                                                  opt.relTol, opt.strictSafety);
    bool const contractAccepted =
        SafetyWithinBoundaryDistance(safety, call.expected->step, call.expected->boundary, opt.absTol, opt.relTol);
    if (!estimateAccepted || !contractAccepted) {
      ++stats.mismatches;
      if (opt.verbose) {
        std::cerr << "Safety call mismatch track=" << call.expected->trackId << " step=" << call.expected->stepId
                  << " limit=" << std::setprecision(17) << call.safetyLimit << " actual=" << safety
                  << " reference=" << call.expected->limitedSafety << "\n";
      }
      if (stats.firstMismatchIndex < 0 && call.expected) {
        stats.firstMismatchIndex = static_cast<int>(i);
        stats.firstMismatchTrack = call.expected->trackId;
        stats.firstMismatchStep  = call.expected->stepId;
      }
    }
  }
  stats.validationElapsed = timer.Stop();
  if (stats.calls > 0) stats.meanLimit /= stats.calls;

  timer.Start();
  for (int repeat = 0; repeat < opt.repeat; ++repeat) {
    for (auto const &call : calls) {
      stats.checksum += NavigatorAdapter<Navigator>::ComputeSafety(call.point, call.state, call.safetyLimit);
    }
  }
  stats.elapsed         = timer.Stop();
  auto const totalCalls = static_cast<double>(stats.calls) * stats.repeats;
  stats.nsPerCall       = totalCalls > 0. ? 1.e9 * stats.elapsed / totalCalls : 0.;
  return stats;
}

template <typename Navigator>
CallBenchStats BenchmarkDistanceCalls(Options const &opt, std::vector<PreparedCall> const &calls)
{
  CallBenchStats stats;
  stats.calls   = static_cast<int>(calls.size());
  stats.repeats = opt.repeat;
  Stopwatch timer;
  timer.Start();
  for (std::size_t i = 0; i < calls.size(); ++i) {
    auto const &call = calls[i];
    if (!CheckDistanceCall<Navigator>(opt, call)) {
      ++stats.mismatches;
      if (stats.firstMismatchIndex < 0 && call.expected) {
        stats.firstMismatchIndex = static_cast<int>(i);
        stats.firstMismatchTrack = call.expected->trackId;
        stats.firstMismatchStep  = call.expected->stepId;
      }
    }
  }
  stats.validationElapsed = timer.Stop();

  timer.Start();
  for (int repeat = 0; repeat < opt.repeat; ++repeat) {
    for (auto const &call : calls) {
      NavigationState nextState;
      NavigationState relocatedState;
      auto const step = NavigatorAdapter<Navigator>::ComputeStepAndStates(call.point, call.direction, call.limit,
                                                                          call.state, nextState, relocatedState);
      stats.checksum += step + (nextState.IsOutside() ? 0 : nextState.GetCurrentLevel());
    }
  }
  stats.elapsed         = timer.Stop();
  auto const totalCalls = static_cast<double>(stats.calls) * stats.repeats;
  stats.nsPerCall       = totalCalls > 0. ? 1.e9 * stats.elapsed / totalCalls : 0.;
  return stats;
}

template <typename Navigator>
bool CheckReference(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference, CheckStats &stats)
{
  bool allOk               = true;
  bool hinted              = false;
  stats                    = CheckStats{};
  auto printReplayHintOnce = [&](int trackId, int stepId) {
    if (hinted) return;
    PrintReplayHint(opt, trackId, stepId);
    hinted = true;
  };

  for (auto const &track : reference.tracks) {
    ++stats.tracks;
    NavigationState state;
    if (!Locate<Navigator>(world, track.start, state)) {
      std::cerr << "Cannot locate start point for track " << track.id << "\n";
      return false;
    }
    if (StatePath(state) != track.initialPath) {
      std::cerr << "Initial path mismatch for track " << track.id << ": " << StatePath(state)
                << " != " << track.initialPath << "\n";
      printReplayHintOnce(track.id, -1);
      allOk = false;
      ++stats.mismatches;
      continue;
    }

    std::vector<StepRecord> actualSteps;
    actualSteps.reserve(track.steps.size());
    Vector3D<Precision> currentPoint     = track.start;
    Vector3D<Precision> currentDirection = track.direction;
    bool trackDiverged                   = false;
    for (auto const &expected : track.steps) {
      ++stats.steps;
      if (!Close(currentPoint, expected.point, opt.absTol, opt.relTol)) {
        if (opt.verbose) {
          std::cerr << "Start point drift before track " << track.id << " step " << expected.stepId << "\n";
        }
        currentPoint = expected.point;
      }

      StepRecord actual;
      actual.trackId        = expected.trackId;
      actual.stepId         = expected.stepId;
      actual.point          = currentPoint;
      actual.limit          = expected.limit;
      actual.inPath         = StatePath(state);
      actual.inputBoundary  = state.IsOnBoundary();
      actual.forcedBoundary = expected.forcedBoundary;
      actual.lastExitedPath = LastExitedPath(state);
      actual.safetyLimit    = expected.safetyLimit;
      if (reference.transportMode == TransportMode::Navigation && !actual.inputBoundary && expected.safetyLimit > 0.) {
        actual.limitedSafety = NavigatorAdapter<Navigator>::ComputeSafety(currentPoint, state, expected.safetyLimit);
      }

      NavigationState nextState;
      AdvanceTransportState<Navigator>(reference, currentPoint, currentDirection, expected.limit, state,
                                       opt.checkNormal, actual, nextState);
      if (reference.transportMode == TransportMode::Physics && !actual.inputBoundary && !actual.forcedBoundary) {
        actual.safetyLimit   = expected.limit;
        actual.limitedSafety = actual.safety;
      } else if (reference.transportMode == TransportMode::Physics) {
        actual.safetyLimit = -1.;
      }
      bool stateCompatible = true;
      bool const stepOk    = CompareRecord(opt, reference, expected, actual, stats, &stateCompatible);
      if (!stepOk) printReplayHintOnce(track.id, expected.stepId);
      allOk = stepOk && allOk;

      actualSteps.push_back(actual);
      if (!stateCompatible) {
        trackDiverged = true;
        break;
      }

      currentPoint = expected.point + expected.step * expected.direction;
      state        = nextState;
    }
    if (trackDiverged) continue;

    auto const actualChecksum = TrackChecksum(actualSteps);
    if (opt.printChecksums) {
      std::cout << "check_checksum track=" << track.id << " steps=" << actualSteps.size()
                << " reference_checksum=" << std::setprecision(17) << track.checksum
                << " actual_checksum=" << actualChecksum << " checksum_delta=" << (actualChecksum - track.checksum)
                << "\n";
    }
    if (!Close(actualChecksum, track.checksum, opt.absTol, opt.relTol)) {
      printReplayHintOnce(track.id, -1);
      ++stats.mismatches;
      allOk = false;
    }
    if (state.IsOutside() != track.outsideAtEnd) {
      std::cerr << "End outside mismatch for track " << track.id << ": " << state.IsOutside()
                << " != " << track.outsideAtEnd << "\n";
      printReplayHintOnce(track.id, -1);
      ++stats.mismatches;
      allOk = false;
    }
  }
  return allOk;
}

void PrintStats(char const *prefix, CheckStats const &stats, double elapsed)
{
  auto const nsPerStep = stats.steps > 0 ? 1.e9 * elapsed / stats.steps : 0.;
  std::cout << prefix << " tracks=" << stats.tracks << " steps=" << stats.steps
            << " boundary_steps=" << stats.boundarySteps << " mismatches=" << stats.mismatches
            << " safety_pruned_steps=" << stats.physicsSafetyPruned << " distance_calls=" << stats.physicsDistanceCalls
            << " safety_distance_calls=" << stats.physicsSafetyDistanceCalls
            << " boundary_input_distance_calls=" << stats.boundaryInputDistanceCalls
            << " scatters=" << stats.physicsScatters << " forced_boundary_steps=" << stats.forcedBoundarySteps
            << " safety_changes=" << stats.safetyChanges << " lower_safety=" << stats.lowerSafety
            << " higher_safety=" << stats.higherSafety << " normal_checks=" << stats.normalComparisons
            << " normal_mismatches=" << stats.normalMismatches << " max_step_delta=" << stats.maxStepDelta
            << " max_safety_delta=" << stats.maxSafetyDelta << " max_normal_delta=" << stats.maxNormalDelta
            << " elapsed_s=" << elapsed << " ns_per_step=" << nsPerStep << "\n";
}

void PrintCallBench(char const *prefix, CallBenchStats const &stats, bool printSafetyWorkload = false)
{
  std::cout << prefix << " calls=" << stats.calls << " repeats=" << stats.repeats << " mismatches=" << stats.mismatches
            << " first_mismatch_index=" << stats.firstMismatchIndex
            << " first_mismatch_track=" << stats.firstMismatchTrack
            << " first_mismatch_step=" << stats.firstMismatchStep << " validation_elapsed_s=" << stats.validationElapsed
            << " elapsed_s=" << stats.elapsed << " ns_per_call=" << stats.nsPerCall;
  if (printSafetyWorkload) {
    std::cout << " limit_model=exponential requested_mean=" << stats.requestedMean << " mean_limit=" << stats.meanLimit
              << " max_limit=" << stats.maxLimit << " limit_satisfied=" << stats.limitSatisfied
              << " within_limit=" << stats.withinLimit << " safety_changes=" << stats.safetyChanges
              << " lower_safety=" << stats.lowerSafety << " higher_safety=" << stats.higherSafety;
  }
  std::cout << " checksum=" << std::setprecision(17) << stats.checksum << "\n";
}

void InitSelectedNavigator(Options const &opt, VPlacedVolume const *world)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    NavigatorAdapter<BVHNavigator>::Init(world);
    return;
  case NavigatorKind::Loop:
    NavigatorAdapter<LoopNavigator>::Init(world);
    return;
  case NavigatorKind::NewSimple:
    NavigatorAdapter<NewSimpleNavigator_t>::Init(world);
    return;
  case NavigatorKind::SimpleABBox:
    NavigatorAdapter<SimpleABBoxNavigator_t>::Init(world);
    return;
  case NavigatorKind::Hybrid:
    NavigatorAdapter<HybridNavigator_t>::Init(world);
    return;
  }
}

SafetyBoundaryCheckStats RunSelectedSafetyBoundaryCheck(VPlacedVolume const *world, Options const &opt,
                                                        double &stepMean)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    return RunSafetyBoundaryCheck<BVHNavigator>(world, opt, stepMean);
  case NavigatorKind::Loop:
    return RunSafetyBoundaryCheck<LoopNavigator>(world, opt, stepMean);
  case NavigatorKind::NewSimple:
    return RunSafetyBoundaryCheck<NewSimpleNavigator_t>(world, opt, stepMean);
  case NavigatorKind::SimpleABBox:
    return RunSafetyBoundaryCheck<SimpleABBoxNavigator_t>(world, opt, stepMean);
  case NavigatorKind::Hybrid:
    return RunSafetyBoundaryCheck<HybridNavigator_t>(world, opt, stepMean);
  }
  return {};
}

void PrintSafetyBoundaryCheck(Options const &opt, SafetyBoundaryCheckStats const &stats, double stepMean,
                              double elapsed)
{
  std::cout << "safety_boundary_check backend=cpu navigator=" << NavigatorName(opt.navigator)
            << " tracks=" << stats.tracks << " steps=" << stats.steps << " safety_checks=" << stats.safetyChecks
            << " boundary_input_steps=" << stats.boundaryInputSteps << " physics_steps=" << stats.physicsSteps
            << " boundary_steps=" << stats.boundarySteps << " violations=" << stats.violations
            << " distance_failures=" << stats.distanceFailures << " max_safety_excess=" << stats.maxSafetyExcess
            << " step_model=exponential step_mean=" << stepMean;
  if (opt.debugTrack >= 0) {
    std::cout << " replay_track=" << opt.debugTrack << " replay_step=" << opt.debugStep
              << " replay_track_found=" << (stats.replayTrackFound ? 1 : 0)
              << " replay_step_found=" << (stats.replayStepFound ? 1 : 0);
  }
  std::cout << " elapsed_s=" << elapsed << "\n";
  if (stats.firstViolationTrack >= 0) {
    std::cerr << "Safety crosses boundary at track " << stats.firstViolationTrack << " step "
              << stats.firstViolationStep << ": safety=" << std::setprecision(17) << stats.firstSafety
              << " boundary_distance=" << stats.firstBoundary << " point=" << FormatVec(stats.firstPoint)
              << " direction=" << FormatVec(stats.firstDirection) << " path=" << stats.firstPath << "\n";
    PrintReplayHint(opt, stats.firstViolationTrack, stats.firstViolationStep, "safety_boundary");
  } else if (stats.firstDistanceFailureTrack >= 0) {
    PrintReplayHint(opt, stats.firstDistanceFailureTrack, stats.firstDistanceFailureStep, "safety_boundary_distance");
  }
}

bool GenerateSelectedReference(VPlacedVolume const *world, Options const &opt, ReferenceData &reference)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    return GenerateReference<BVHNavigator>(world, opt, reference);
  case NavigatorKind::Loop:
    return GenerateReference<LoopNavigator>(world, opt, reference);
  case NavigatorKind::NewSimple:
    return GenerateReference<NewSimpleNavigator_t>(world, opt, reference);
  case NavigatorKind::SimpleABBox:
    return GenerateReference<SimpleABBoxNavigator_t>(world, opt, reference);
  case NavigatorKind::Hybrid:
    return GenerateReference<HybridNavigator_t>(world, opt, reference);
  }
  return false;
}

bool ReplaySelectedDebug(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    return ReplayDebugSelection<BVHNavigator>(world, opt, reference);
  case NavigatorKind::Loop:
    return ReplayDebugSelection<LoopNavigator>(world, opt, reference);
  case NavigatorKind::NewSimple:
    return ReplayDebugSelection<NewSimpleNavigator_t>(world, opt, reference);
  case NavigatorKind::SimpleABBox:
    return ReplayDebugSelection<SimpleABBoxNavigator_t>(world, opt, reference);
  case NavigatorKind::Hybrid:
    return ReplayDebugSelection<HybridNavigator_t>(world, opt, reference);
  }
  return false;
}

template <typename Navigator>
bool CheckReferenceByFormat(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference,
                            CheckStats &stats)
{
  if (reference.format == ReferenceFormat::Compact)
    return CheckCompactReference<Navigator>(world, opt, reference, stats);
  return CheckReference<Navigator>(world, opt, reference, stats);
}

bool CheckSelectedReference(VPlacedVolume const *world, Options const &opt, ReferenceData const &reference,
                            CheckStats &stats)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    return CheckReferenceByFormat<BVHNavigator>(world, opt, reference, stats);
  case NavigatorKind::Loop:
    return CheckReferenceByFormat<LoopNavigator>(world, opt, reference, stats);
  case NavigatorKind::NewSimple:
    return CheckReferenceByFormat<NewSimpleNavigator_t>(world, opt, reference, stats);
  case NavigatorKind::SimpleABBox:
    return CheckReferenceByFormat<SimpleABBoxNavigator_t>(world, opt, reference, stats);
  case NavigatorKind::Hybrid:
    return CheckReferenceByFormat<HybridNavigator_t>(world, opt, reference, stats);
  }
  return false;
}

CallBenchStats BenchmarkSelectedSafetyCalls(Options const &opt, std::vector<PreparedCall> const &calls,
                                            double requestedMean, TransportMode transportMode)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    return BenchmarkSafetyCalls<BVHNavigator>(opt, calls, requestedMean, transportMode);
  case NavigatorKind::Loop:
    return BenchmarkSafetyCalls<LoopNavigator>(opt, calls, requestedMean, transportMode);
  case NavigatorKind::NewSimple:
    return BenchmarkSafetyCalls<NewSimpleNavigator_t>(opt, calls, requestedMean, transportMode);
  case NavigatorKind::SimpleABBox:
    return BenchmarkSafetyCalls<SimpleABBoxNavigator_t>(opt, calls, requestedMean, transportMode);
  case NavigatorKind::Hybrid:
    return BenchmarkSafetyCalls<HybridNavigator_t>(opt, calls, requestedMean, transportMode);
  }
  return {};
}

CallBenchStats BenchmarkSelectedDistanceCalls(Options const &opt, std::vector<PreparedCall> const &calls)
{
  switch (opt.navigator) {
  case NavigatorKind::IndexedBVH:
    return BenchmarkDistanceCalls<BVHNavigator>(opt, calls);
  case NavigatorKind::Loop:
    return BenchmarkDistanceCalls<LoopNavigator>(opt, calls);
  case NavigatorKind::NewSimple:
    return BenchmarkDistanceCalls<NewSimpleNavigator_t>(opt, calls);
  case NavigatorKind::SimpleABBox:
    return BenchmarkDistanceCalls<SimpleABBoxNavigator_t>(opt, calls);
  case NavigatorKind::Hybrid:
    return BenchmarkDistanceCalls<HybridNavigator_t>(opt, calls);
  }
  return {};
}

void PrintNavigationStateConfig()
{
  std::cout << "navigation_state";
#ifdef VECGEOM_USE_NAVTUPLE
  std::cout << " mode=tuple tuple_depth=" << vecgeom::NavTuple_t::GetMaxDepth();
#elif defined(VECGEOM_USE_NAVINDEX)
  std::cout << " mode=index tuple_depth=0";
#else
  std::cout << " mode=unknown tuple_depth=0";
#endif
  std::cout << " sizeof_bytes=" << sizeof(NavigationState) << "\n";
}

void PrintNavigatorConfig(Options const &opt, ReferenceData const *reference = nullptr)
{
  auto const subdivisionConfig  = vecgeom::BVHManager::GetAABBSubdivisionConfig();
  auto const *recipeEnvironment = std::getenv(kBVHSubdivisionRecipeEnvironment);
  char const *recipeSource      = !opt.bvhAABBRecipeIn.empty()
                                      ? "api"
                                      : (recipeEnvironment && recipeEnvironment[0] != '\0' ? "environment" : "none");
  std::cout << "navigator_config selected=" << NavigatorName(opt.navigator)
            << " gpu_supported=" << (NavigatorSupportsGpu(opt.navigator) ? 1 : 0)
            << " bvh_aabb_split=" << vecgeom::AABBSubdivisionModeName(subdivisionConfig.mode)
            << " bvh_aabb_split_max_m=" << vecgeom::BVHManager::GetAABBSubdivisionMaxM()
            << " bvh_aabb_fast_max_m=" << subdivisionConfig.fastMaxM
            << " bvh_aabb_balanced_max_m=" << subdivisionConfig.balancedMaxM
            << " bvh_aabb_navigation_max_m=" << subdivisionConfig.autoMaxM
            << " bvh_aabb_fast_min_reduction=" << subdivisionConfig.fastMinReduction
            << " bvh_aabb_fast_min_inflation=" << subdivisionConfig.fastMinAABBInflation
            << " bvh_aabb_balanced_min_reduction=" << subdivisionConfig.balancedMinReduction
            << " bvh_aabb_balanced_min_inflation=" << subdivisionConfig.balancedMinAABBInflation
            << " bvh_aabb_balanced_full_inflation=" << subdivisionConfig.balancedFullSearchAABBInflation
            << " bvh_aabb_navigation_min_reduction=" << subdivisionConfig.navigationMinReduction
            << " bvh_aabb_non_improving_stop_count=" << subdivisionConfig.nonImprovingStopCount
            << " bvh_aabb_fast_box_penalty=" << subdivisionConfig.fastBoxPenalty
            << " bvh_aabb_balanced_box_penalty=" << subdivisionConfig.balancedBoxPenalty
            << " bvh_aabb_navigation_box_penalty=" << subdivisionConfig.navigationBoxPenalty
            << " bvh_aabb_fast_min_cost_reduction=" << subdivisionConfig.fastMinCostReduction
            << " bvh_aabb_balanced_min_cost_reduction=" << subdivisionConfig.balancedMinCostReduction
            << " bvh_aabb_navigation_min_cost_reduction=" << subdivisionConfig.navigationMinCostReduction
            << " bvh_aabb_node_cost=" << subdivisionConfig.nodeCost
            << " bvh_aabb_box_cost=" << subdivisionConfig.boxCost
            << " bvh_aabb_solid_cost=" << subdivisionConfig.solidCost
            << " bvh_aabb_fast_mother_max_daughters=" << subdivisionConfig.fastMaxDaughtersPerMother
            << " bvh_aabb_fast_mother_min_candidate_fraction=" << subdivisionConfig.fastMinCandidateFractionPerMother
            << " bvh_build_threads=" << vecgeom::BVHManager::GetBuildThreadCount()
            << " bvh_hardware_concurrency=" << std::thread::hardware_concurrency()
            << " requested_transport_mode=" << TransportModeName(opt.transportMode)
            << " requested_step_model=" << StepLimitModelName(opt.stepModel) << " requested_step_mean=" << opt.stepMean
            << " requested_safety_boundary_check=" << (opt.safetyBoundaryCheck ? 1 : 0)
            << " requested_physics_boundary_interval=" << opt.physicsBoundaryInterval
            << " bvh_recipe_input=" << (std::strcmp(recipeSource, "none") == 0 ? 0 : 1)
            << " bvh_recipe_source=" << recipeSource << " bvh_recipe_output=" << (opt.bvhAABBRecipeOut.empty() ? 0 : 1);
  if (reference) {
    std::cout << " reference=" << (reference->navigator.empty() ? "unknown" : reference->navigator);
    std::cout << " reference_format=" << ReferenceFormatName(reference->format);
    std::cout << " reference_transport_mode=" << TransportModeName(reference->transportMode)
              << " reference_step_model=" << StepLimitModelName(reference->stepModel)
              << " reference_step_min=" << reference->stepMin << " reference_step_max=" << reference->stepMax
              << " reference_step_mean=" << reference->stepMean << " reference_safety_mean=" << reference->safetyMean
              << " reference_physics_boundary_interval=" << reference->physicsBoundaryInterval;
    if (reference->format == ReferenceFormat::Compact)
      std::cout << " compact_digest=" << CompactDigestModeName(reference->compactDigestMode);
  }
  std::cout << "\n";
}

void PrintBVHBuildStatistics(bool reportSplitVolumes)
{
  auto const stats = vecgeom::BVHManager::GetBuildStatistics();
  const double fastInflationMean =
      stats.fastInflationSamples > 0 ? stats.fastInflationSum / double(stats.fastInflationSamples) : 0.;
  std::cout
      << "bvh_build_stats" << " init_s=" << std::setprecision(17) << stats.initElapsed
      << " box_prepare_s=" << stats.boxPreparationElapsed << " prefilter_s=" << stats.candidateSelectionWallElapsed
      << " prefilter_worker_s=" << stats.candidateSelectionElapsed
      << " candidate_prepare_s=" << stats.candidatePreparationElapsed
      << " subdivision_s=" << stats.subdivisionWallElapsed << " subdivision_worker_s=" << stats.subdivisionElapsed
      << " box_assemble_s=" << stats.boxAssemblyElapsed << " recipe_validate_s=" << stats.recipeValidationElapsed
      << " recipe_rebuild_s=" << stats.recipeRebuildWallElapsed
      << " recipe_rebuild_worker_s=" << stats.recipeRebuildElapsed
      << " recipe_auto_write_s=" << stats.recipeAutoWriteElapsed << " bvh_construct_s=" << stats.bvhConstructionElapsed
      << " bvh_construct_worker_s=" << stats.bvhConstructionWorkerElapsed
      << " indexed_bvh_construct_s=" << stats.indexedBVHConstructionElapsed
      << " indexed_bvh_construct_worker_s=" << stats.indexedBVHConstructionWorkerElapsed
      << " logical_volumes=" << stats.logicalVolumes << " logical_volumes_with_boxes=" << stats.logicalVolumesWithBoxes
      << " split_logical_volumes=" << stats.splitLogicalVolumes << " original_boxes=" << stats.originalBoxes
      << " final_boxes=" << stats.finalBoxes << " extra_boxes=" << stats.extraBoxes
      << " split_candidates=" << stats.splitCandidates << " accepted_splits=" << stats.acceptedSplits
      << " split_boxes=" << stats.splitBoxes << " cost_evaluated_lvs=" << stats.costEvaluatedLogicalVolumes
      << " cost_rejected_lvs=" << stats.costRejectedLogicalVolumes
      << " distance_cost_rejected_lvs=" << stats.distanceCostRejectedLogicalVolumes
      << " cost_rejected_splits=" << stats.costRejectedSplits
      << " cost_rejected_extra_boxes=" << stats.costRejectedExtraBoxes
      << " fast_mother_skipped_daughters=" << stats.fastMotherSkippedDaughters
      << " balanced_single_axis_candidates=" << stats.balancedSingleAxisCandidates
      << " balanced_multi_axis_candidates=" << stats.balancedMultiAxisCandidates
      << " fast_inflation_samples=" << stats.fastInflationSamples << " fast_inflation_mean=" << fastInflationMean
      << " fast_inflation_max=" << stats.fastInflationMax << " fast_inflation_gt_1p5=" << stats.fastInflationAbove1p5
      << " fast_inflation_gt_2=" << stats.fastInflationAbove2 << " fast_inflation_gt_3=" << stats.fastInflationAbove3
      << " fast_inflation_gt_5=" << stats.fastInflationAbove5 << " fast_inflation_gt_8=" << stats.fastInflationAbove8
      << " fast_inflation_gt_13=" << stats.fastInflationAbove13 << " host_bvh_bytes=" << stats.hostAllocatedBytes
      << " indexed_host_bvh_bytes=" << stats.indexedHostAllocatedBytes
      << " recipe_entries_loaded=" << stats.recipeEntriesLoaded << " recipe_entries_used=" << stats.recipeEntriesUsed
      << " recipe_entries_rejected=" << stats.recipeEntriesRejected
      << " recipe_entries_missing=" << stats.recipeEntriesMissing
      << " recipe_entries_live_built=" << stats.recipeEntriesLiveBuilt
      << " recipe_split_decisions_used=" << stats.recipeSplitDecisionsUsed
      << " recipe_split_boxes_built=" << stats.recipeSplitBoxesBuilt
      << " recipe_decision_bytes_retained=" << stats.recipeDecisionBytesRetained
      << " recipe_auto_write_created=" << stats.recipeAutoWriteCreated
      << " recipe_auto_write_skipped=" << stats.recipeAutoWriteSkipped
      << " recipe_auto_write_failed=" << stats.recipeAutoWriteFailed << "\n";

  if (!reportSplitVolumes) return;

  struct SplitVolumeInfo {
    vecgeom::LogicalVolume const *logicalVolume;
    int daughterCount;
    int primitiveCount;
  };
  std::vector<SplitVolumeInfo> splitVolumes;
  for (auto const &entry : vecgeom::GeoManager::Instance().GetLogicalVolumesMap()) {
    auto const *logicalVolume = entry.second;
    auto const *bvh           = vecgeom::BVHManager::GetBVH(logicalVolume);
    if (!bvh) continue;
    auto const daughterCount  = static_cast<int>(logicalVolume->GetDaughters().size());
    auto const primitiveCount = bvh->GetRootNChild();
    if (primitiveCount > daughterCount) splitVolumes.push_back({logicalVolume, daughterCount, primitiveCount});
  }
  std::sort(splitVolumes.begin(), splitVolumes.end(), [](SplitVolumeInfo const &left, SplitVolumeInfo const &right) {
    auto const leftExtra  = left.primitiveCount - left.daughterCount;
    auto const rightExtra = right.primitiveCount - right.daughterCount;
    if (leftExtra != rightExtra) return leftExtra > rightExtra;
    return left.daughterCount > right.daughterCount;
  });

  constexpr std::size_t kReportLimit = 20;
  for (std::size_t rank = 0; rank < std::min(kReportLimit, splitVolumes.size()); ++rank) {
    auto const &volume = splitVolumes[rank];
    std::cout << "bvh_split_volume rank=" << rank << " logical_id=" << volume.logicalVolume->id()
              << " logical=" << volume.logicalVolume->GetLabel() << " daughters=" << volume.daughterCount
              << " primitives=" << volume.primitiveCount
              << " extra_boxes=" << (volume.primitiveCount - volume.daughterCount) << "\n";
  }
}

#ifdef VECGEOM_DEVICE_INTERFACE
void PrintBVHDeviceBuildStatistics()
{
  auto const stats = vecgeom::BVHManager::GetBuildStatistics();
  std::cout << "bvh_device_build_stats" << " device_init_s=" << std::setprecision(17) << stats.deviceInitElapsed
            << " device_bvh_bytes=" << stats.deviceAllocatedBytes
            << " indexed_device_init_s=" << stats.indexedDeviceInitElapsed
            << " indexed_device_bvh_bytes=" << stats.indexedDeviceAllocatedBytes << "\n";
}
#endif

void PrintBenchmarkResult(int navigatorCheckErrors, int safetyErrors, int distanceErrors, int traversalErrors,
                          int gpuErrors, int safetyBoundaryErrors = 0)
{
  int const totalErrors =
      navigatorCheckErrors + safetyErrors + distanceErrors + traversalErrors + gpuErrors + safetyBoundaryErrors;
  std::cout << "benchmark_result" << " total_errors=" << totalErrors
            << " navigator_check_errors=" << navigatorCheckErrors << " safety_errors=" << safetyErrors
            << " distance_errors=" << distanceErrors << " traversal_errors=" << traversalErrors
            << " gpu_errors=" << gpuErrors << " safety_boundary_errors=" << safetyBoundaryErrors << "\n";
}

} // namespace

int main(int argc, char **argv)
{
  Options opt;
  if (!ParseOptions(argc, argv, opt)) return EXIT_FAILURE;
  if (!IsBVHNavigator(opt.navigator) && (!opt.bvhAABBRecipeIn.empty() || !opt.bvhAABBRecipeOut.empty())) {
    std::cerr << "BVH split recipes require a BVH navigator\n";
    return EXIT_FAILURE;
  }
  const bool hasSubdivisionConfigOverride =
      opt.bvhAABBSplitModeSet || opt.bvhAABBSplitMaxM != 0 || opt.bvhAABBFastMinReductionSet ||
      opt.bvhAABBFastMinAABBInflationSet || opt.bvhAABBBalancedMinReductionSet ||
      opt.bvhAABBBalancedMinAABBInflationSet || opt.bvhAABBNavigationMinReductionSet ||
      opt.bvhAABBNonImprovingStopCountSet || opt.bvhAABBFastBoxPenaltySet || opt.bvhAABBBalancedBoxPenaltySet ||
      opt.bvhAABBNavigationBoxPenaltySet || opt.bvhAABBTuneSet;
  if (hasSubdivisionConfigOverride) {
    auto subdivisionConfig = vecgeom::BVHManager::GetAABBSubdivisionConfig();
    if (opt.bvhAABBSplitModeSet) subdivisionConfig.mode = opt.bvhAABBSplitMode;
    if (opt.bvhAABBSplitMaxM > 0) {
      subdivisionConfig.fastMaxM     = opt.bvhAABBSplitMaxM;
      subdivisionConfig.balancedMaxM = opt.bvhAABBSplitMaxM;
      subdivisionConfig.autoMaxM     = opt.bvhAABBSplitMaxM;
    }
    if (opt.bvhAABBFastMinReductionSet) subdivisionConfig.fastMinReduction = opt.bvhAABBFastMinReduction;
    if (opt.bvhAABBFastMinAABBInflationSet) subdivisionConfig.fastMinAABBInflation = opt.bvhAABBFastMinAABBInflation;
    if (opt.bvhAABBBalancedMinReductionSet) subdivisionConfig.balancedMinReduction = opt.bvhAABBBalancedMinReduction;
    if (opt.bvhAABBBalancedMinAABBInflationSet)
      subdivisionConfig.balancedMinAABBInflation = opt.bvhAABBBalancedMinAABBInflation;
    if (opt.bvhAABBNavigationMinReductionSet)
      subdivisionConfig.navigationMinReduction = opt.bvhAABBNavigationMinReduction;
    if (opt.bvhAABBNonImprovingStopCountSet) subdivisionConfig.nonImprovingStopCount = opt.bvhAABBNonImprovingStopCount;
    if (opt.bvhAABBFastBoxPenaltySet) subdivisionConfig.fastBoxPenalty = opt.bvhAABBFastBoxPenalty;
    if (opt.bvhAABBBalancedBoxPenaltySet) subdivisionConfig.balancedBoxPenalty = opt.bvhAABBBalancedBoxPenalty;
    if (opt.bvhAABBNavigationBoxPenaltySet) subdivisionConfig.navigationBoxPenalty = opt.bvhAABBNavigationBoxPenalty;
    if (opt.bvhAABBTuneSet && !ApplyAABBTune(opt.bvhAABBTune, subdivisionConfig)) return EXIT_FAILURE;
    vecgeom::BVHManager::SetAABBSubdivisionConfig(subdivisionConfig);
    if (opt.bvhAABBSplitMaxM > 0) vecgeom::BVHManager::SetAABBSubdivisionMaxM(opt.bvhAABBSplitMaxM);
  }
  if (opt.bvhBuildThreadsSet) vecgeom::BVHManager::SetBuildThreadCount(opt.bvhBuildThreads);

  TimingSummary timings;
  Stopwatch totalTimer;
  Stopwatch timer;
  totalTimer.Start();

  timer.Start();
  bool const loaded = vgdml::Frontend::Load(opt.gdmlFile.c_str(), opt.validate, opt.mmUnit, /* verbose */ false);
  timings.gdmlLoad  = timer.Stop();
  PrintTimingPhase("gdml_load", timings.gdmlLoad);
  if (!loaded) {
    std::cerr << "Cannot load GDML file " << opt.gdmlFile << "\n";
    return EXIT_FAILURE;
  }

  auto *world = vecgeom::GeoManager::Instance().GetWorld();
  if (world == nullptr) {
    std::cerr << "No world volume loaded from " << opt.gdmlFile << "\n";
    return EXIT_FAILURE;
  }
  if (!vecgeom::GeoManager::Instance().IsClosed()) {
    std::cerr << "Geometry is not closed after GDML load\n";
    return EXIT_FAILURE;
  }
  if (!opt.bvhAABBRecipeIn.empty()) {
    timer.Start();
    std::string error;
    bool const recipeLoaded = vecgeom::BVHManager::ReadAABBSubdivisionRecipe(opt.bvhAABBRecipeIn, &error);
    timings.bvhRecipeRead   = timer.Stop();
    PrintTimingPhase("bvh_recipe_read", timings.bvhRecipeRead);
    if (!recipeLoaded) {
      std::cerr << "Cannot load BVH AABB subdivision recipe " << opt.bvhAABBRecipeIn << ": " << error << "\n";
      return EXIT_FAILURE;
    }
  }
  PrintNavigationStateConfig();
  PrintNavigatorConfig(opt);
  timer.Start();
  InitSelectedNavigator(opt, world);
  timings.navigatorInit = timer.Stop();
  PrintTimingPhase("navigator_init", timings.navigatorInit);
  if (IsBVHNavigator(opt.navigator)) {
    PrintBVHBuildStatistics(opt.verbose);
    if (!opt.bvhAABBRecipeOut.empty()) {
      timer.Start();
      std::string error;
      bool const recipeWritten = vecgeom::BVHManager::WriteAABBSubdivisionRecipe(opt.bvhAABBRecipeOut, &error);
      timings.bvhRecipeWrite   = timer.Stop();
      PrintTimingPhase("bvh_recipe_write", timings.bvhRecipeWrite);
      if (!recipeWritten) {
        std::cerr << "Cannot write BVH AABB subdivision recipe " << opt.bvhAABBRecipeOut << ": " << error << "\n";
        return EXIT_FAILURE;
      }
    }
  }

  if (opt.safetyBoundaryCheck) {
    timer.Start();
    double stepMean                  = 0.;
    auto const stats                 = RunSelectedSafetyBoundaryCheck(world, opt, stepMean);
    auto const safetyBoundaryElapsed = timer.Stop();
    timings.safetyBoundaryCheck      = safetyBoundaryElapsed;
    PrintSafetyBoundaryCheck(opt, stats, stepMean, safetyBoundaryElapsed);
    timings.totalElapsed = totalTimer.Stop();
    PrintTimingSummary(timings);
    int const errors = stats.violations + stats.distanceFailures;
    PrintBenchmarkResult(0, 0, 0, 0, 0, errors);
    return errors == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
  }

  ReferenceData reference;
  if (!opt.refIn.empty()) {
    timer.Start();
    if (!ReadReference(opt.refIn, reference)) return EXIT_FAILURE;
    timings.referenceRead = timer.Stop();
    PrintTimingPhase("reference_read", timings.referenceRead);
  } else {
    timer.Start();
    if (!GenerateSelectedReference(world, opt, reference)) return EXIT_FAILURE;
    timings.referenceGenerate = timer.Stop();
    std::cout << "navigator_reference navigator=" << NavigatorName(opt.navigator)
              << " format=" << ReferenceFormatName(reference.format) << " tracks=" << reference.tracks.size()
              << " transport_mode=" << TransportModeName(reference.transportMode)
              << " step_model=" << StepLimitModelName(reference.stepModel) << " step_min=" << reference.stepMin
              << " step_max=" << reference.stepMax << " step_mean=" << reference.stepMean
              << " safety_mean=" << reference.safetyMean
              << " physics_boundary_interval=" << reference.physicsBoundaryInterval
              << " elapsed_s=" << timings.referenceGenerate << "\n";
    if (!opt.refOut.empty()) {
      timer.Start();
      if (!WriteReference(opt.refOut, reference)) return EXIT_FAILURE;
      timings.referenceWrite = timer.Stop();
      PrintTimingPhase("reference_write", timings.referenceWrite);
    }
  }
  PrintNavigatorConfig(opt, &reference);

  if (opt.printChecksums) PrintReferenceChecksums(reference);
  if (opt.debugTrack >= 0) {
    if (!ReplaySelectedDebug(world, opt, reference)) return EXIT_FAILURE;
#ifndef VECGEOM_DEVICE_INTERFACE
    return EXIT_SUCCESS;
#else
    if (!opt.onGpu) return EXIT_SUCCESS;
#endif
  }

  int navigatorCheckErrors = 0;
  int safetyErrors         = 0;
  int distanceErrors       = 0;
  int traversalErrors      = 0;
  int gpuErrors            = 0;

  if (opt.debugTrack < 0 && (opt.compare || !opt.refIn.empty())) {
    CheckStats stats;
    timer.Start();
    bool const ok          = CheckSelectedReference(world, opt, reference, stats);
    timings.navigatorCheck = timer.Stop();
    PrintStats("navigator_check", stats, timings.navigatorCheck);
    navigatorCheckErrors = stats.mismatches;
    if (!ok && navigatorCheckErrors == 0) navigatorCheckErrors = 1;
  }

  if (opt.debugTrack < 0 && (opt.benchCalls || opt.bvhTraversalStats) && reference.format == ReferenceFormat::Compact) {
    if (opt.benchCalls)
      std::cout << "compact_reference_skip section=host_call_benchmarks reason=no_per_step_reference\n";
    if (opt.bvhTraversalStats)
      std::cout << "compact_reference_skip section=bvh_traversal_stats reason=no_per_step_reference\n";
  } else if (opt.debugTrack < 0 && (opt.benchCalls || opt.bvhTraversalStats)) {
    std::vector<PreparedCall> distanceCalls;
    std::vector<PreparedCall> safetyCalls;
    timer.Start();
    if (!PrepareCalls(world, reference, distanceCalls, safetyCalls)) return EXIT_FAILURE;
    timings.hostCallPrepare = timer.Stop();
    PrintTimingPhase("host_call_prepare", timings.hostCallPrepare);

    if (opt.benchCalls && reference.hasLimitedSafetyReference) {
      auto const safetyStats =
          BenchmarkSelectedSafetyCalls(opt, safetyCalls, reference.safetyMean, reference.transportMode);
      timings.cpuSafetyValidation = safetyStats.validationElapsed;
      timings.cpuSafetyCalls      = safetyStats.elapsed;
      auto const safetyLabel      = std::string(NavigatorName(opt.navigator)) + "_safety_calls";
      PrintCallBench(safetyLabel.c_str(), safetyStats, true);
      if (safetyStats.mismatches > 0 && safetyStats.firstMismatchTrack >= 0) {
        PrintReplayHint(opt, safetyStats.firstMismatchTrack, safetyStats.firstMismatchStep, "cpu_safety");
      }
      safetyErrors = safetyStats.mismatches;
    } else if (opt.benchCalls) {
      std::cout << "limited_safety_reference_skip section=host_safety_calls reason=reference_has_no_limited_safety\n";
    }

    if (opt.benchCalls) {
      auto const distanceStats      = BenchmarkSelectedDistanceCalls(opt, distanceCalls);
      timings.cpuDistanceValidation = distanceStats.validationElapsed;
      timings.cpuDistanceCalls      = distanceStats.elapsed;
      auto const distanceLabel      = std::string(NavigatorName(opt.navigator)) + "_distance_calls";
      PrintCallBench(distanceLabel.c_str(), distanceStats);
      if (distanceStats.mismatches > 0 && distanceStats.firstMismatchTrack >= 0) {
        PrintReplayHint(opt, distanceStats.firstMismatchTrack, distanceStats.firstMismatchStep, "cpu_distance");
      }
      distanceErrors = distanceStats.mismatches;
    }

    if (opt.bvhTraversalStats) {
      auto const traversalStats = CollectBVHTraversalStats(opt, distanceCalls);
      PrintBVHTraversalStats(traversalStats);
      traversalErrors = static_cast<int>(traversalStats.traversalMismatches);
      if (reference.hasLimitedSafetyReference) {
        auto const safetyTraversalStats = CollectBVHSafetyTraversalStats(opt, safetyCalls);
        PrintBVHSafetyTraversalStats(safetyTraversalStats);
        traversalErrors += static_cast<int>(safetyTraversalStats.traversalMismatches);
      } else {
        std::cout << "limited_safety_reference_skip section=bvh_safety_traversal_stats "
                     "reason=reference_has_no_limited_safety\n";
      }
    }
  }

#ifdef VECGEOM_DEVICE_INTERFACE
  if (opt.onGpu && reference.format == ReferenceFormat::Compact) {
    std::cout << "compact_reference_skip section=gpu_replay reason=no_per_step_reference\n";
  } else if (opt.onGpu) {
    std::vector<bvhnavbench::GpuStepData> gpuSteps;
    std::vector<NavigationState> initialStates;
    std::vector<NavigationState> inputStates;
    std::vector<NavigationState> nextStates;
    std::vector<NavigationState> outStates;
    std::vector<bvhnavbench::GpuTrackRange> trackRanges;
    timer.Start();
    if (!PrepareGpuReplay(world, reference, gpuSteps, initialStates, inputStates, nextStates, outStates, trackRanges)) {
      return EXIT_FAILURE;
    }
    timings.gpuReplayPrepare = timer.Stop();
    PrintTimingPhase("gpu_replay_prepare", timings.gpuReplayPrepare);

    timer.Start();
    auto &cudaManager = vecgeom::DeviceManager::Instance();
    cudaManager.set_verbose(0);
    VECGEOM_DEVICE_API_CALL(DeviceSetLimit(VECGEOM_DEVICE_API_SYMBOL(LimitStackSize), 64 * 1024));
    VECGEOM_DEVICE_API_CALL(DeviceSetLimit(VECGEOM_DEVICE_API_SYMBOL(LimitMallocHeapSize), 512 * 1024 * 1024));
    timings.gpuLimits = timer.Stop();
    PrintTimingPhase("gpu_limits", timings.gpuLimits);

    timer.Start();
    cudaManager.LoadGeometry(world);
    cudaManager.Synchronize();
    timings.gpuGeometryTransfer = timer.Stop();
    PrintTimingPhase("gpu_geometry_transfer", timings.gpuGeometryTransfer);

    timer.Start();
    vecgeom::BVHManager::DeviceInit();
    cudaManager.Synchronize();
    timings.gpuDeviceBvhInit = timer.Stop();
    PrintTimingPhase("gpu_device_bvh_init", timings.gpuDeviceBvhInit);
    PrintBVHDeviceBuildStatistics();

    auto const gpuSetupElapsed = timings.gpuLimits + timings.gpuGeometryTransfer + timings.gpuDeviceBvhInit;
    std::cout << "gpu_setup elapsed_s=" << gpuSetupElapsed << " limits_s=" << timings.gpuLimits
              << " geometry_transfer_s=" << timings.gpuGeometryTransfer
              << " device_bvh_init_s=" << timings.gpuDeviceBvhInit << "\n";

    if (opt.debugTrack >= 0) {
      return PrintGpuDebugStep(opt, reference.transportMode, gpuSteps, inputStates, nextStates, trackRanges)
                 ? EXIT_SUCCESS
                 : EXIT_FAILURE;
    }

    if (opt.gpuScan) {
      return ScanGpuReplay(opt, reference.transportMode, gpuSteps, initialStates, inputStates, nextStates, outStates,
                           trackRanges) == 0
                 ? EXIT_SUCCESS
                 : EXIT_FAILURE;
    }

    bvhnavbench::GpuBenchmarkResult gpuStats;
    timer.Start();
    int const gpuErrorCount = bvhnavbench::RunBVHNavigationBenchmarkOnGpu(
        gpuSteps.data(), initialStates.data(), inputStates.data(), nextStates.data(), outStates.data(),
        trackRanges.data(), static_cast<int>(trackRanges.size()), static_cast<int>(gpuSteps.size()), opt.repeat,
        opt.absTol, opt.relTol, opt.normalTol, opt.strictSafety, opt.checkNormal, reference.transportMode, gpuStats);
    timings.gpuBenchmarkTotal = timer.Stop();
    timings.gpuInputTransfer  = gpuStats.inputTransferElapsed;
    timings.gpuValidation     = gpuStats.validationElapsed;
    timings.gpuEffective      = gpuStats.transportElapsed + gpuStats.safetyElapsed + gpuStats.distanceElapsed;
    timings.gpuCleanup        = gpuStats.cleanupElapsed;
    PrintTimingPhase("gpu_benchmark_total", timings.gpuBenchmarkTotal);
    PrintGpuStats(gpuStats, reference.safetyMean);
    PrintGpuReplayHints(opt, gpuStats, trackRanges);
    gpuErrors = gpuErrorCount;
  }
#endif

  timings.totalElapsed = totalTimer.Stop();
  PrintTimingSummary(timings);
  PrintBenchmarkResult(navigatorCheckErrors, safetyErrors, distanceErrors, traversalErrors, gpuErrors);
  return (navigatorCheckErrors + safetyErrors + distanceErrors + traversalErrors + gpuErrors) == 0 ? EXIT_SUCCESS
                                                                                                   : EXIT_FAILURE;
}
