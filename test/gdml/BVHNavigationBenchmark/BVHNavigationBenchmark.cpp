#include "Frontend.h" // VecGeom/gdml/Frontend.h

#include "BVHNavigationBenchmark.h"

#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/HybridManager2.h"
#ifdef VECGEOM_CUDA_INTERFACE
#include "VecGeom/management/CudaManager.h"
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
#include <random>
#include <sstream>
#include <string>
#include <typeinfo>
#include <vector>

namespace {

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

using HybridNavigator_t      = vecgeom::HybridNavigator<>;
using NewSimpleNavigator_t   = vecgeom::NewSimpleNavigator<>;
using SimpleABBoxNavigator_t = vecgeom::SimpleABBoxNavigator<>;

enum class NavigatorKind { BVH, Loop, NewSimple, SimpleABBox, Hybrid };
enum class ReferenceFormat { Auto, Full, Compact };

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
  NavigatorKind navigator   = NavigatorKind::BVH;
  ReferenceFormat refFormat = ReferenceFormat::Auto;
  int nTracks               = 1024;
  int maxSteps              = 128;
  unsigned seed             = 12345;
  double mmUnit             = 0.1;
  double stepMin            = 0.0;
  double stepMax            = -1.0;
  double absTol             = 1.e-9;
  double relTol             = 1.e-9;
  double normalTol          = 1.e-7;
  bool compare              = true;
  bool strictSafety         = false;
  bool benchCalls           = true;
  bool checkNormal          = true;
  bool validate             = false;
  bool verbose              = false;
  bool printChecksums       = false;
  bool gpuScan              = false;
  int repeat                = 1;
  int debugTrack            = -1;
  int debugStep             = -1;
#ifdef VECGEOM_CUDA_INTERFACE
  bool onGpu = true;
#else
  bool onGpu = false;
#endif
};

struct StepRecord {
  int trackId = 0;
  int stepId  = 0;

  Vector3D<Precision> point{0., 0., 0.};
  double limit  = 0.;
  double safety = 0.;
  double step   = 0.;

  bool boundary      = false;
  bool outside       = false;
  bool inputBoundary = false;
  std::string lastExitedPath;
  std::string inPath;
  std::string nextPath;
  std::string outPath;

  bool normalValid = false;
  Vector3D<Precision> normal{0., 0., 0.};
  double normalDotDir = 0.;
};

struct TrackRecord {
  int id = 0;
  Vector3D<Precision> start{0., 0., 0.};
  Vector3D<Precision> direction{0., 0., 1.};
  std::string initialPath;
  std::vector<StepRecord> steps;
  int nSteps        = 0;
  bool outsideAtEnd = false;
  double checksum   = 0.;
  Digest128 digest;
};

struct ReferenceData {
  std::string gdmlFile;
  std::string navigator;
  ReferenceFormat format = ReferenceFormat::Full;
  unsigned seed          = 0;
  int maxSteps           = 0;
  double stepMin         = 0.;
  double stepMax         = -1.;
  bool checkNormal       = true;
  std::vector<TrackRecord> tracks;
};

struct CheckStats {
  int tracks            = 0;
  int steps             = 0;
  int mismatches        = 0;
  int lowerSafety       = 0;
  int boundarySteps     = 0;
  int normalComparisons = 0;
  int normalMismatches  = 0;
  double maxStepDelta   = 0.;
  double maxSafetyDelta = 0.;
  double maxNormalDelta = 0.;
};

struct CallBenchStats {
  int calls                = 0;
  int repeats              = 0;
  int mismatches           = 0;
  int firstMismatchIndex   = -1;
  int firstMismatchTrack   = -1;
  int firstMismatchStep    = -1;
  double checksum          = 0.;
  double elapsed           = 0.;
  double validationElapsed = 0.;
  double nsPerCall         = 0.;
};

struct PreparedCall {
  Vector3D<Precision> point{0., 0., 0.};
  Vector3D<Precision> direction{0., 0., 1.};
  double limit = 0.;
  NavigationState state;
  StepRecord const *expected = nullptr;
};

struct TimingSummary {
  double totalElapsed          = 0.;
  double gdmlLoad              = 0.;
  double navigatorInit         = 0.;
  double referenceRead         = 0.;
  double referenceGenerate     = 0.;
  double referenceWrite        = 0.;
  double navigatorCheck        = 0.;
  double hostCallPrepare       = 0.;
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

bool CompareRecord(Options const &opt, StepRecord const &expected, StepRecord const &actual, CheckStats &stats);

std::string Lowercase(std::string value)
{
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return value;
}

char const *NavigatorName(NavigatorKind navigator)
{
  switch (navigator) {
  case NavigatorKind::BVH:
    return "bvh";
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
  if (name == "bvh" || name == "bvhnavigator") {
    navigator = NavigatorKind::BVH;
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

bool NavigatorSupportsGpu(NavigatorKind navigator) { return navigator == NavigatorKind::BVH; }

void PrintTimingPhase(char const *name, double elapsed)
{
  std::cout << "timing_phase name=" << name << " elapsed_s=" << std::setprecision(17) << elapsed << "\n";
}

void PrintTimingSummary(TimingSummary const &timings)
{
  auto const hostPrepare =
      timings.referenceRead + timings.referenceWrite + timings.hostCallPrepare + timings.gpuReplayPrepare;
  auto const cpuEffective =
      timings.referenceGenerate + timings.navigatorCheck + timings.cpuSafetyCalls + timings.cpuDistanceCalls;
  auto const cpuValidation = timings.cpuSafetyValidation + timings.cpuDistanceValidation;
  auto const gpuSetup      = timings.gpuLimits + timings.gpuGeometryTransfer + timings.gpuDeviceBvhInit;
  auto const gpuTransfer   = timings.gpuGeometryTransfer + timings.gpuInputTransfer;
  auto const measured      = timings.gdmlLoad + timings.navigatorInit + hostPrepare + cpuEffective + cpuValidation +
                             gpuSetup + timings.gpuBenchmarkTotal;
  std::cout << "timing_summary total_elapsed_s=" << std::setprecision(17) << timings.totalElapsed
            << " measured_elapsed_s=" << measured << " gdml_load_s=" << timings.gdmlLoad
            << " navigator_init_s=" << timings.navigatorInit << " host_prepare_s=" << hostPrepare
            << " cpu_effective_s=" << cpuEffective << " cpu_validation_s=" << cpuValidation
            << " gpu_setup_s=" << gpuSetup << " gpu_geometry_transfer_s=" << timings.gpuGeometryTransfer
            << " gpu_input_transfer_s=" << timings.gpuInputTransfer << " gpu_transfer_s=" << gpuTransfer
            << " gpu_device_bvh_init_s=" << timings.gpuDeviceBvhInit << " gpu_validation_s=" << timings.gpuValidation
            << " gpu_effective_s=" << timings.gpuEffective << " gpu_cleanup_s=" << timings.gpuCleanup
            << " gpu_benchmark_total_s=" << timings.gpuBenchmarkTotal << "\n";
}

void Usage(char const *prog)
{
  std::cerr << "Usage: " << prog << " [options] geometry.gdml\n"
            << "Options:\n"
            << "  -ntracks N          Number of generated tracks [1024]\n"
            << "  -maxSteps N         Maximum navigation steps per track [128]\n"
            << "  -seed N             Random seed [12345]\n"
            << "  -stepMin X          Minimum finite step limit [0]\n"
            << "  -stepMax X          Maximum finite step limit [auto: 5% of world diagonal]\n"
            << "  -mmunit X           GDML length scale passed to VGDML [0.1]\n"
            << "  -navigator NAME     Host navigator: bvh, loop, new_simple, simple_abbox, hybrid [bvh]\n"
            << "  -refout FILE        Write selected-navigator reference to FILE\n"
            << "  -refin FILE         Replay/check selected navigator against FILE\n"
            << "  -refFormat NAME     Reference output format: auto, full, or compact [auto]\n"
            << "  -compare 0|1        Replay/check selected navigator after generating [1]\n"
            << "  -benchCalls 0|1     Benchmark independent safety and distance calls [1]\n"
            << "  -ongpu 0|1          Run CUDA replay and benchmarks when available"
#ifdef VECGEOM_CUDA_INTERFACE
            << " [1]\n"
#else
            << " [0]\n"
#endif
            << "  -repeat N           Repetitions for timed transport and call loops [1]\n"
            << "  -strictSafety 0|1   Require raw safety equality instead of conservative effective <= [0]\n"
            << "  -normal 0|1         Check boundary normal computation [1]\n"
            << "  -validate 0|1       Enable GDML validation [0]\n"
            << "  -absTol X           Absolute distance tolerance [1e-9]\n"
            << "  -relTol X           Relative distance tolerance [1e-9]\n"
            << "  -normalTol X        Normal component tolerance [1e-7]\n"
            << "  -printChecksums 0|1 Print one checksum line per track [0]\n"
            << "  -gpuScan 0|1        Scan GPU replay one track/prefix at a time for crash isolation [0]\n"
            << "  -debugTrack N       Replay and print a single track from the reference\n"
            << "  -debugStep N        With -debugTrack, replay only one stored step input\n"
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
    } else if (arg == "-seed") {
      auto value = requireValue("-seed");
      if (!value || !ParseValue(value, opt.seed)) return false;
    } else if (arg == "-stepMin") {
      auto value = requireValue("-stepMin");
      if (!value || !ParseValue(value, opt.stepMin)) return false;
    } else if (arg == "-stepMax") {
      auto value = requireValue("-stepMax");
      if (!value || !ParseValue(value, opt.stepMax)) return false;
    } else if (arg == "-mmunit") {
      auto value = requireValue("-mmunit");
      if (!value || !ParseValue(value, opt.mmUnit)) return false;
    } else if (arg == "-navigator") {
      auto value = requireValue("-navigator");
      if (!value || !ParseNavigator(value, opt.navigator)) {
        std::cerr << "Unknown navigator '" << (value ? value : "") << "'. Valid values: bvh, loop, new_simple, "
                  << "simple_abbox, hybrid\n";
        return false;
      }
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
  if (opt.stepMax >= 0. && opt.stepMax < opt.stepMin) {
    std::cerr << "-stepMax must be >= -stepMin\n";
    return false;
  }
  if (opt.repeat <= 0) {
    std::cerr << "-repeat must be positive\n";
    return false;
  }
#ifndef VECGEOM_CUDA_INTERFACE
  if (opt.onGpu) {
    std::cerr << "-ongpu requires a CUDA-enabled build\n";
    return false;
  }
#endif
  if (opt.onGpu && !NavigatorSupportsGpu(opt.navigator)) {
    std::cerr << "-ongpu 1 is currently supported only with -navigator bvh\n";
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
  auto const key = (static_cast<uint64_t>(reference.seed) << 32) ^ (static_cast<uint64_t>(trackId) << 16) ^
                   static_cast<uint64_t>(stepId);
  return reference.stepMin + UnitFromUint64(SplitMix64(key)) * (reference.stepMax - reference.stepMin);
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

void DigestMixInt(Digest128 &digest, int value)
{
  DigestMixUInt64(digest, static_cast<uint64_t>(static_cast<int64_t>(value)));
}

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

void DigestMixStep(Digest128 &digest, StepRecord const &step)
{
  DigestMixInt(digest, step.trackId);
  DigestMixInt(digest, step.stepId);
  DigestMixVector(digest, step.point);
  DigestMixDouble(digest, step.limit);
  DigestMixDouble(digest, step.safety);
  DigestMixDouble(digest, step.step);
  DigestMixBool(digest, step.boundary);
  DigestMixBool(digest, step.outside);
  DigestMixBool(digest, step.inputBoundary);
  DigestMixString(digest, step.lastExitedPath);
  DigestMixString(digest, step.inPath);
  DigestMixString(digest, step.nextPath);
  DigestMixString(digest, step.outPath);
  DigestMixBool(digest, step.normalValid);
  DigestMixVector(digest, step.normal);
  DigestMixDouble(digest, step.normalDotDir);
}

Digest128 BeginTrackDigest(ReferenceData const &reference, TrackRecord const &track)
{
  Digest128 digest;
  DigestMixString(digest, "BVHNavigationBenchmark compact reference");
  DigestMixString(digest, reference.navigator);
  DigestMixUInt64(digest, reference.seed);
  DigestMixInt(digest, reference.maxSteps);
  DigestMixDouble(digest, reference.stepMin);
  DigestMixDouble(digest, reference.stepMax);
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
  if (strictSafety) return Close(actual, expected, absTol, relTol);

  auto const actualEffective   = EffectiveSafety(actual);
  auto const expectedEffective = EffectiveSafety(expected);
  auto const scale             = std::max({1.0, std::abs(actualEffective), std::abs(expectedEffective)});
  return actualEffective <= expectedEffective + absTol + relTol * scale;
}

#ifdef VECGEOM_CUDA_INTERFACE
bool IsZeroReferenceStep(double step) { return std::abs(step) < 10000. * vecgeom::kToleranceStrict<Precision>; }
#endif

bool Close(Vector3D<Precision> const &a, Vector3D<Precision> const &b, double absTol, double relTol)
{
  return Close(a[0], b[0], absTol, relTol) && Close(a[1], b[1], absTol, relTol) && Close(a[2], b[2], absTol, relTol);
}

char const *BoolLabel(bool value) { return value ? "true" : "false"; }

#ifdef VECGEOM_CUDA_INTERFACE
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

#ifdef VECGEOM_CUDA_INTERFACE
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

double StepChecksum(StepRecord const &step)
{
  // Diagnostic digest only: this deliberately compact floating-point value is
  // useful for per-track replay hints, but it is not a correctness oracle.
  // Pass/fail decisions must stay on the explicit field checks in CompareRecord.
  double checksum = step.step + 0.25 * step.safety;
  checksum += step.boundary ? 17. : 0.;
  checksum += step.outside ? 31. : 0.;
  checksum += step.normalValid ? step.normalDotDir : 0.;
  checksum += 0.125 * (step.normal[0] + 2. * step.normal[1] + 3. * step.normal[2]);
  return checksum;
}

double TrackChecksum(std::vector<StepRecord> const &steps)
{
  double checksum = 0.;
  for (std::size_t i = 0; i < steps.size(); ++i) {
    checksum += static_cast<double>(i + 1) * StepChecksum(steps[i]);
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
  static char const *Name() { return "bvh"; }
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
  rec.safety = NavigatorAdapter<Navigator>::ComputeSafety(point, state, stepLimit);
  rec.step =
      NavigatorAdapter<Navigator>::ComputeStepAndStates(point, direction, stepLimit, state, boundaryState, nextState);
  rec.boundary     = boundaryState.IsOnBoundary();
  rec.outside      = nextState.IsOutside();
  rec.normalValid  = false;
  rec.normal       = {0., 0., 0.};
  rec.normalDotDir = 0.;
  if (checkNormal && rec.boundary) {
    auto const boundaryPoint = point + rec.step * direction;
    Precision normal[3]{0., 0., 0.};
    Precision normalDotDir = 0.;
    rec.normalValid =
        bvhnavbench::ComputeBoundaryNormal(boundaryPoint, direction, state, nextState, normal, normalDotDir);
    rec.normal       = {normal[0], normal[1], normal[2]};
    rec.normalDotDir = normalDotDir;
  }
  rec.nextPath = StatePath(boundaryState);
  rec.outPath  = StatePath(nextState);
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

template <typename Navigator>
bool GenerateReference(VPlacedVolume const *world, Options const &opt, ReferenceData &reference)
{
  reference.gdmlFile    = opt.gdmlFile;
  reference.navigator   = NavigatorAdapter<Navigator>::Name();
  reference.format      = EffectiveReferenceFormat(opt);
  reference.seed        = opt.seed;
  reference.maxSteps    = opt.maxSteps;
  reference.checkNormal = opt.checkNormal;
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
  auto const maxTrials = std::max(1000, opt.nTracks * 200);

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

    Vector3D<Precision> currentPoint = track.start;
    for (int stepId = 0; stepId < opt.maxSteps && !state.IsOutside(); ++stepId) {
      double const limit = DeterministicStepLimit(reference, track.id, stepId);

      StepRecord rec;
      rec.trackId        = track.id;
      rec.stepId         = stepId;
      rec.point          = currentPoint;
      rec.limit          = limit;
      rec.inPath         = StatePath(state);
      rec.inputBoundary  = state.IsOnBoundary();
      rec.lastExitedPath = LastExitedPath(state);

      NavigationState nextState;
      AdvanceState<Navigator>(currentPoint, track.direction, limit, state, opt.checkNormal, rec, nextState);
      DigestMixStep(track.digest, rec);
      ++track.nSteps;
      if (reference.format == ReferenceFormat::Full) track.steps.push_back(rec);

      currentPoint += rec.step * track.direction;
      state = nextState;
    }

    track.outsideAtEnd = state.IsOutside();
    FinishTrackDigest(track.digest, track);
    track.checksum = reference.format == ReferenceFormat::Full ? TrackChecksum(track.steps) : 0.;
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

  Vector3D<Precision> currentPoint = actual.start;
  for (int stepId = 0; stepId < reference.maxSteps && !state.IsOutside(); ++stepId) {
    double const limit = DeterministicStepLimit(reference, actual.id, stepId);

    StepRecord rec;
    rec.trackId        = actual.id;
    rec.stepId         = stepId;
    rec.point          = currentPoint;
    rec.limit          = limit;
    rec.inPath         = StatePath(state);
    rec.inputBoundary  = state.IsOnBoundary();
    rec.lastExitedPath = LastExitedPath(state);

    NavigationState nextState;
    AdvanceState<Navigator>(currentPoint, actual.direction, limit, state, reference.checkNormal, rec, nextState);
    DigestMixStep(actual.digest, rec);
    ++actual.nSteps;
    if (storeSteps) actual.steps.push_back(rec);

    currentPoint += rec.step * actual.direction;
    state = nextState;
  }

  actual.outsideAtEnd = state.IsOutside();
  FinishTrackDigest(actual.digest, actual);
  actual.checksum = storeSteps ? TrackChecksum(actual.steps) : 0.;
  (void)opt;
  return true;
}

void WriteVector(std::ostream &out, Vector3D<Precision> const &value)
{
  out << value[0] << ' ' << value[1] << ' ' << value[2];
}

constexpr char kCompactReferenceMagic[8] = {'V', 'G', 'N', 'B', 'C', 'R', '1', '\0'};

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

  out.write(kCompactReferenceMagic, sizeof(kCompactReferenceMagic));
  uint32_t const nTracks = static_cast<uint32_t>(reference.tracks.size());
  if (reference.tracks.size() != nTracks) return false;
  if (!WriteStringBinary(out, reference.gdmlFile) || !WriteStringBinary(out, reference.navigator) ||
      !WritePod(out, reference.seed) || !WritePod(out, reference.maxSteps) || !WritePod(out, reference.stepMin) ||
      !WritePod(out, reference.stepMax)) {
    return false;
  }
  uint8_t const checkNormal = reference.checkNormal ? 1 : 0;
  if (!WritePod(out, checkNormal) || !WritePod(out, nTracks)) {
    return false;
  }

  for (auto const &track : reference.tracks) {
    auto const id         = static_cast<int32_t>(track.id);
    auto const nSteps     = static_cast<int32_t>(track.nSteps);
    uint8_t const outside = track.outsideAtEnd ? 1 : 0;
    double const start[3] = {track.start[0], track.start[1], track.start[2]};
    double const dir[3]   = {track.direction[0], track.direction[1], track.direction[2]};
    if (!WritePod(out, id) || !WritePod(out, nSteps) || !WritePod(out, outside) || !WritePod(out, track.digest.lo) ||
        !WritePod(out, track.digest.hi)) {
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
  out << "# VecGeom BVHNavigationBenchmark reference v3\n";
  out << "# gdml " << reference.gdmlFile << "\n";
  out << "# navigator " << reference.navigator << "\n";
  out << "# reference_format " << ReferenceFormatName(reference.format) << "\n";
  out << "# seed " << reference.seed << "\n";
  out << "# max_steps " << reference.maxSteps << "\n";
  out << "# step_min " << reference.stepMin << "\n";
  out << "# step_max " << reference.stepMax << "\n";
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
      out << " limit " << step.limit << " safety " << step.safety << " step " << step.step << " boundary "
          << static_cast<int>(step.boundary) << " outside " << static_cast<int>(step.outside) << " input_boundary "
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

bool ReadCompactReferencePayload(std::istream &input, ReferenceData &reference)
{
  reference.format = ReferenceFormat::Compact;
  reference.tracks.clear();
  if (!ReadStringBinary(input, reference.gdmlFile) || !ReadStringBinary(input, reference.navigator) ||
      !ReadPod(input, reference.seed) || !ReadPod(input, reference.maxSteps) || !ReadPod(input, reference.stepMin) ||
      !ReadPod(input, reference.stepMax)) {
    return false;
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
    char magic[sizeof(kCompactReferenceMagic)] = {};
    binaryInput.read(magic, sizeof(magic));
    if (binaryInput && std::memcmp(magic, kCompactReferenceMagic, sizeof(magic)) == 0) {
      return ReadCompactReferencePayload(binaryInput, reference);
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
  reference.format      = ReferenceFormat::Full;
  reference.seed        = 0;
  reference.maxSteps    = 0;
  reference.stepMin     = 0.;
  reference.stepMax     = -1.;
  reference.checkNormal = true;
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
      if (!ReadExpected(in, "limit") || !(in >> step.limit)) return false;
      if (!ReadExpected(in, "safety") || !(in >> step.safety)) return false;
      if (!ReadExpected(in, "step") || !(in >> step.step)) return false;
      int boundary      = 0;
      int outside       = 0;
      int inputBoundary = 0;
      int normalValid   = 0;
      if (!ReadExpected(in, "boundary") || !(in >> boundary)) return false;
      if (!ReadExpected(in, "outside") || !(in >> outside)) return false;
      std::string pathToken;
      in >> pathToken;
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
      DigestMixStep(currentTrack->digest, step);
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
  std::cout << "  step_limit=" << std::setprecision(17) << step.limit << "\n";
  std::cout << "  ComputeSafety=" << step.safety << "\n";
  std::cout << "  ComputeStepAndNextVolume=" << step.step << "\n";
  std::cout << "  boundary=" << BoolLabel(step.boundary) << "\n";
  std::cout << "  outside=" << BoolLabel(step.outside) << "\n";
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
  out << opt.programName;
  std::string const refFile = !opt.refIn.empty() ? opt.refIn : opt.refOut;
  if (!refFile.empty()) {
    out << " -refin " << refFile;
  } else {
    out << " -ntracks " << opt.nTracks << " -maxSteps " << opt.maxSteps << " -seed " << opt.seed;
    out << " -benchCalls 0 -compare 0";
  }
  out << " -navigator " << NavigatorName(opt.navigator);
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
bool ReplaySingleStep(VPlacedVolume const *world, Options const &opt, TrackRecord const &track, int stepId)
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
  actual.lastExitedPath = LastExitedPath(state);

  NavigationState nextState;
  AdvanceState<Navigator>(expected.point, track.direction, expected.limit, state, opt.checkNormal, actual, nextState);

  CheckStats stats;
  Options verboseOpt = opt;
  verboseOpt.verbose = true;
  bool const ok      = CompareRecord(verboseOpt, expected, actual, stats);

  std::cout << "Replaying BVHNavigationBenchmark track=" << track.id << " step=" << stepId << "\n";
  std::cout << "start=" << FormatVec(track.start) << "\n";
  std::cout << "direction=" << FormatVec(track.direction) << "\n";
  std::cout << "initial_path=" << track.initialPath << "\n";
  std::cout << "reference_checksum=" << std::setprecision(17) << track.checksum << "\n";
  PrintStepRecord("expected", expected);
  PrintStepRecord("actual", actual);
  PrintStateDetails("input", state);
  NavigationState expectedNext;
  if (ResetStateFromPath(world, expected.nextPath, expectedNext)) PrintStateDetails("expected_next", expectedNext);
  NavigationState expectedOut;
  if (ResetStateFromPath(world, expected.outPath, expectedOut)) PrintStateDetails("expected_out", expectedOut);
  if (stepId + 1 < static_cast<int>(track.steps.size())) {
    auto const &nextExpected = track.steps[stepId + 1];
    StepRecord followup;
    followup.trackId        = expected.trackId;
    followup.stepId         = nextExpected.stepId;
    followup.point          = expected.point + actual.step * track.direction;
    followup.limit          = nextExpected.limit;
    followup.inPath         = StatePath(nextState);
    followup.inputBoundary  = nextState.IsOnBoundary();
    followup.lastExitedPath = LastExitedPath(nextState);

    NavigationState followupState;
    AdvanceState<Navigator>(followup.point, track.direction, followup.limit, nextState, opt.checkNormal, followup,
                            followupState);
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
bool ReplayTrack(VPlacedVolume const *world, Options const &opt, TrackRecord const &track)
{
  NavigationState state;
  if (!Locate<Navigator>(world, track.start, state)) {
    std::cerr << "Cannot locate start point for track " << track.id << "\n";
    return false;
  }

  bool allOk = true;
  std::vector<StepRecord> actualSteps;
  Vector3D<Precision> currentPoint = track.start;
  Options verboseOpt               = opt;
  verboseOpt.verbose               = true;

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
    actual.lastExitedPath = LastExitedPath(state);

    NavigationState nextState;
    AdvanceState<Navigator>(currentPoint, track.direction, expected.limit, state, opt.checkNormal, actual, nextState);

    CheckStats stats;
    bool const stepOk = CompareRecord(verboseOpt, expected, actual, stats);
    allOk             = stepOk && allOk;
    std::cout << "step[" << expected.stepId << "]=" << (stepOk ? "ok" : "mismatch") << "\n";
    PrintStepRecord("actual", actual);
    if (!stepOk) {
      PrintStepRecord("expected", expected);
      PrintReplayHint(opt, track.id, expected.stepId);
    }

    actualSteps.push_back(actual);
    currentPoint = expected.point + expected.step * track.direction;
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
              << " digest_match=" << (track->digest == expanded.digest ? 1 : 0) << "\n";
    if (opt.debugStep >= 0) return ReplaySingleStep<Navigator>(world, opt, expanded, opt.debugStep);
    return ReplayTrack<Navigator>(world, opt, expanded);
  }
  if (opt.debugStep >= 0) return ReplaySingleStep<Navigator>(world, opt, *track, opt.debugStep);
  return ReplayTrack<Navigator>(world, opt, *track);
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

bool CompareRecord(Options const &opt, StepRecord const &expected, StepRecord const &actual, CheckStats &stats)
{
  bool ok              = true;
  stats.maxStepDelta   = std::max(stats.maxStepDelta, std::abs(actual.step - expected.step));
  stats.maxSafetyDelta = std::max(stats.maxSafetyDelta, std::abs(actual.safety - expected.safety));

  if (actual.inPath != expected.inPath) {
    ReportMismatch(opt, expected, "input path", actual.inPath + " != " + expected.inPath);
    ok = false;
  }
  if (actual.inputBoundary != expected.inputBoundary) {
    ReportMismatch(opt, expected, "input boundary",
                   std::to_string(actual.inputBoundary) + " != " + std::to_string(expected.inputBoundary));
    ok = false;
  }
  if (!expected.lastExitedPath.empty() && actual.lastExitedPath != expected.lastExitedPath) {
    ReportMismatch(opt, expected, "last exited path", actual.lastExitedPath + " != " + expected.lastExitedPath);
    ok = false;
  }
  if (!Close(actual.step, expected.step, opt.absTol, opt.relTol)) {
    std::ostringstream detail;
    detail << actual.step << " != " << expected.step;
    ReportMismatch(opt, expected, "step", detail.str());
    ok = false;
  }

  if (!SafetyAccepted(actual.safety, expected.safety, opt.absTol, opt.relTol, opt.strictSafety)) {
    std::ostringstream detail;
    detail << actual.safety << " != " << expected.safety;
    ReportMismatch(opt, expected, "safety", detail.str());
    ok = false;
  } else if (!Close(actual.safety, expected.safety, opt.absTol, opt.relTol)) {
    ++stats.lowerSafety;
  }

  if (actual.boundary != expected.boundary) {
    ReportMismatch(opt, expected, "boundary flag",
                   std::to_string(actual.boundary) + " != " + std::to_string(expected.boundary));
    ok = false;
  }
  if (actual.outside != expected.outside) {
    ReportMismatch(opt, expected, "outside flag",
                   std::to_string(actual.outside) + " != " + std::to_string(expected.outside));
    ok = false;
  }
  if (actual.nextPath != expected.nextPath) {
    ReportMismatch(opt, expected, "next path", actual.nextPath + " != " + expected.nextPath);
    ok = false;
  }
  if (actual.outPath != expected.outPath) {
    ReportMismatch(opt, expected, "output path", actual.outPath + " != " + expected.outPath);
    ok = false;
  }

  if (expected.boundary) ++stats.boundarySteps;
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

    bool const ok = located && actual.initialPath == track.initialPath && actual.nSteps == track.nSteps &&
                    actual.outsideAtEnd == track.outsideAtEnd && actual.digest == track.digest;
    if (ok) continue;

    ++stats.mismatches;
    allOk = false;
    if (opt.verbose || !hinted) {
      std::cerr << "Compact reference mismatch track " << track.id << ":" << " located=" << located
                << " initial_path=" << actual.initialPath << " != " << track.initialPath << " nsteps=" << actual.nSteps
                << " != " << track.nSteps << " outside=" << actual.outsideAtEnd << " != " << track.outsideAtEnd
                << " digest=" << DigestString(actual.digest) << " != " << DigestString(track.digest) << "\n";
    }
    if (!hinted) {
      PrintReplayHint(opt, track.id, -1, "compact_digest");
      hinted = true;
    }
  }
  return allOk;
}

bool PrepareCalls(VPlacedVolume const *world, ReferenceData const &reference, std::vector<PreparedCall> &calls)
{
  // Reconstruct states before timing so standalone call benchmarks measure the
  // navigation calls, not reference parsing or state setup.
  calls.clear();
  for (auto const &track : reference.tracks) {
    for (auto const &step : track.steps) {
      PreparedCall call;
      call.point     = step.point;
      call.direction = track.direction;
      call.limit     = step.limit;
      call.expected  = &step;
      if (!ResetStepInputState(world, step, call.state)) {
        std::cerr << "Cannot reconstruct input state " << step.inPath << " for track " << step.trackId << " step "
                  << step.stepId << "\n";
        return false;
      }
      calls.push_back(call);
    }
  }
  return true;
}

#ifdef VECGEOM_CUDA_INTERFACE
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
      for (int axis = 0; axis < 3; ++axis) {
        gpuStep.point[axis]     = step.point[axis];
        gpuStep.direction[axis] = track.direction[axis];
        gpuStep.refNormal[axis] = step.normal[axis];
      }
      gpuStep.limit           = step.limit;
      gpuStep.refSafety       = step.safety;
      gpuStep.refStep         = step.step;
      gpuStep.refNormalDotDir = step.normalDotDir;
      gpuStep.refBoundary     = step.boundary ? 1 : 0;
      gpuStep.refOutside      = step.outside ? 1 : 0;
      gpuStep.refNormalValid  = step.normalValid ? 1 : 0;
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

int ScanGpuReplay(Options const &opt, std::vector<bvhnavbench::GpuStepData> const &steps,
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
      char const *stageNames[] = {"safety", "distance_to_out", "daughter_intersections", "distance_full", "transport"};
      for (int stage = 0; stage < 5; ++stage) {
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
            opt.absTol, opt.relTol, opt.normalTol, opt.strictSafety, opt.checkNormal, stats);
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

bool PrintGpuDebugStep(Options const &opt, std::vector<bvhnavbench::GpuStepData> const &steps,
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
            << " expected_safety=" << std::setprecision(17) << step.refSafety << " expected_step=" << step.refStep
            << " expected_boundary=" << step.refBoundary << " expected_outside=" << step.refOutside << "\n";

  char const *stageNames[] = {"safety", "distance_to_out", "daughter_intersections", "distance_full", "transport"};
  for (int stage = 0; stage < 5; ++stage) {
    double checksum = 0.;
    bvhnavbench::RunBVHNavigationSingleStepStageOnGpu(&steps[stepIndex], &inputStates[stepIndex], stage,
                                                      opt.checkNormal, checksum);
    std::cout << "gpu_debug_stage name=" << stageNames[stage] << " checksum=" << std::setprecision(17) << checksum
              << "\n";
  }

  bvhnavbench::NavigationStepResult result;
  NavigationState boundaryState;
  NavigationState relocatedState;
  bvhnavbench::RunBVHNavigationSingleStepDebugOnGpu(&steps[stepIndex], &inputStates[stepIndex], opt.checkNormal, result,
                                                    &boundaryState, &relocatedState);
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
    bvhnavbench::RunBVHNavigationSingleStepDebugOnGpu(&followupStep, &relocatedState, opt.checkNormal, followupResult,
                                                      &followupBoundaryState, &followupRelocatedState);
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

void PrintGpuStats(bvhnavbench::GpuBenchmarkResult const &stats)
{
  auto const effectiveElapsed = stats.transportElapsed + stats.safetyElapsed + stats.distanceElapsed;
  std::cout << "gpu_runtime input_transfer_elapsed_s=" << std::setprecision(17) << stats.inputTransferElapsed
            << " validation_elapsed_s=" << stats.validationElapsed << " effective_elapsed_s=" << effectiveElapsed
            << " cleanup_elapsed_s=" << stats.cleanupElapsed << " total_elapsed_s=" << stats.totalElapsed << "\n";
  std::cout << "gpu_transport" << " tracks=" << stats.tracks << " steps=" << stats.steps << " repeats=" << stats.repeats
            << " mismatches=" << stats.transportMismatches << " normal_mismatches=" << stats.normalMismatches
            << " first_mismatch_track=" << stats.firstTransportMismatchTrack
            << " first_mismatch_step=" << stats.firstTransportMismatchStep
            << " first_mismatch_index=" << stats.firstTransportMismatchIndex
            << " first_normal_mismatch_track=" << stats.firstNormalMismatchTrack
            << " first_normal_mismatch_step=" << stats.firstNormalMismatchStep
            << " first_normal_mismatch_index=" << stats.firstNormalMismatchIndex
            << " elapsed_s=" << stats.transportElapsed << " ns_per_step=" << stats.transportNsPerStep
            << " checksum=" << std::setprecision(17) << stats.transportChecksum << "\n";
  std::cout << "gpu_safety_calls" << " calls=" << stats.steps << " repeats=" << stats.repeats
            << " mismatches=" << stats.safetyMismatches << " first_mismatch_index=" << stats.firstSafetyMismatchIndex
            << " elapsed_s=" << stats.safetyElapsed << " ns_per_call=" << stats.safetyNsPerCall
            << " checksum=" << std::setprecision(17) << stats.safetyChecksum << "\n";
  std::cout << "gpu_distance_calls" << " calls=" << stats.steps << " repeats=" << stats.repeats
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
bool CheckSafetyCall(Options const &opt, PreparedCall const &call)
{
  auto const safety   = NavigatorAdapter<Navigator>::ComputeSafety(call.point, call.state, call.limit);
  auto const expected = call.expected->safety;
  return SafetyAccepted(safety, expected, opt.absTol, opt.relTol, opt.strictSafety);
}

template <typename Navigator>
CallBenchStats BenchmarkSafetyCalls(Options const &opt, std::vector<PreparedCall> const &calls)
{
  CallBenchStats stats;
  stats.calls   = static_cast<int>(calls.size());
  stats.repeats = opt.repeat;
  Stopwatch timer;
  timer.Start();
  for (std::size_t i = 0; i < calls.size(); ++i) {
    auto const &call = calls[i];
    if (!CheckSafetyCall<Navigator>(opt, call)) {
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
      stats.checksum += NavigatorAdapter<Navigator>::ComputeSafety(call.point, call.state, call.limit);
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
  bool allOk = true;
  stats      = CheckStats{};

  for (auto const &track : reference.tracks) {
    ++stats.tracks;
    bool hinted = false;
    NavigationState state;
    if (!Locate<Navigator>(world, track.start, state)) {
      std::cerr << "Cannot locate start point for track " << track.id << "\n";
      return false;
    }
    if (StatePath(state) != track.initialPath) {
      std::cerr << "Initial path mismatch for track " << track.id << ": " << StatePath(state)
                << " != " << track.initialPath << "\n";
      PrintReplayHint(opt, track.id, -1);
      allOk = false;
      ++stats.mismatches;
      continue;
    }

    std::vector<StepRecord> actualSteps;
    actualSteps.reserve(track.steps.size());
    Vector3D<Precision> currentPoint = track.start;
    bool trackDiverged               = false;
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
      actual.lastExitedPath = LastExitedPath(state);

      NavigationState nextState;
      AdvanceState<Navigator>(currentPoint, track.direction, expected.limit, state, opt.checkNormal, actual, nextState);
      bool const stepOk = CompareRecord(opt, expected, actual, stats);
      if (!stepOk && !hinted) {
        PrintReplayHint(opt, track.id, expected.stepId);
        hinted = true;
      }
      allOk = stepOk && allOk;

      actualSteps.push_back(actual);
      if (!stepOk) {
        trackDiverged = true;
        break;
      }

      currentPoint = expected.point + expected.step * track.direction;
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
      if (!hinted) PrintReplayHint(opt, track.id, -1);
      ++stats.mismatches;
      allOk = false;
    }
    if (state.IsOutside() != track.outsideAtEnd) {
      std::cerr << "End outside mismatch for track " << track.id << ": " << state.IsOutside()
                << " != " << track.outsideAtEnd << "\n";
      if (!hinted) PrintReplayHint(opt, track.id, -1);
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
            << " lower_safety=" << stats.lowerSafety << " normal_checks=" << stats.normalComparisons
            << " normal_mismatches=" << stats.normalMismatches << " max_step_delta=" << stats.maxStepDelta
            << " max_safety_delta=" << stats.maxSafetyDelta << " max_normal_delta=" << stats.maxNormalDelta
            << " elapsed_s=" << elapsed << " ns_per_step=" << nsPerStep << "\n";
}

void PrintCallBench(char const *prefix, CallBenchStats const &stats)
{
  std::cout << prefix << " calls=" << stats.calls << " repeats=" << stats.repeats << " mismatches=" << stats.mismatches
            << " first_mismatch_index=" << stats.firstMismatchIndex
            << " first_mismatch_track=" << stats.firstMismatchTrack
            << " first_mismatch_step=" << stats.firstMismatchStep << " validation_elapsed_s=" << stats.validationElapsed
            << " elapsed_s=" << stats.elapsed << " ns_per_call=" << stats.nsPerCall
            << " checksum=" << std::setprecision(17) << stats.checksum << "\n";
}

void InitSelectedNavigator(Options const &opt, VPlacedVolume const *world)
{
  switch (opt.navigator) {
  case NavigatorKind::BVH:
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

bool GenerateSelectedReference(VPlacedVolume const *world, Options const &opt, ReferenceData &reference)
{
  switch (opt.navigator) {
  case NavigatorKind::BVH:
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
  case NavigatorKind::BVH:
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
  case NavigatorKind::BVH:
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

CallBenchStats BenchmarkSelectedSafetyCalls(Options const &opt, std::vector<PreparedCall> const &calls)
{
  switch (opt.navigator) {
  case NavigatorKind::BVH:
    return BenchmarkSafetyCalls<BVHNavigator>(opt, calls);
  case NavigatorKind::Loop:
    return BenchmarkSafetyCalls<LoopNavigator>(opt, calls);
  case NavigatorKind::NewSimple:
    return BenchmarkSafetyCalls<NewSimpleNavigator_t>(opt, calls);
  case NavigatorKind::SimpleABBox:
    return BenchmarkSafetyCalls<SimpleABBoxNavigator_t>(opt, calls);
  case NavigatorKind::Hybrid:
    return BenchmarkSafetyCalls<HybridNavigator_t>(opt, calls);
  }
  return {};
}

CallBenchStats BenchmarkSelectedDistanceCalls(Options const &opt, std::vector<PreparedCall> const &calls)
{
  switch (opt.navigator) {
  case NavigatorKind::BVH:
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
  std::cout << "navigator_config selected=" << NavigatorName(opt.navigator)
            << " gpu_supported=" << (NavigatorSupportsGpu(opt.navigator) ? 1 : 0);
  if (reference) {
    std::cout << " reference=" << (reference->navigator.empty() ? "unknown" : reference->navigator);
    std::cout << " reference_format=" << ReferenceFormatName(reference->format);
  }
  std::cout << "\n";
}

void PrintBenchmarkResult(int navigatorCheckErrors, int safetyErrors, int distanceErrors, int gpuErrors)
{
  int const totalErrors = navigatorCheckErrors + safetyErrors + distanceErrors + gpuErrors;
  std::cout << "benchmark_result" << " total_errors=" << totalErrors
            << " navigator_check_errors=" << navigatorCheckErrors << " safety_errors=" << safetyErrors
            << " distance_errors=" << distanceErrors << " gpu_errors=" << gpuErrors << "\n";
}

} // namespace

int main(int argc, char **argv)
{
  Options opt;
  if (!ParseOptions(argc, argv, opt)) return EXIT_FAILURE;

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
  PrintNavigationStateConfig();
  PrintNavigatorConfig(opt);
  timer.Start();
  InitSelectedNavigator(opt, world);
  timings.navigatorInit = timer.Stop();
  PrintTimingPhase("navigator_init", timings.navigatorInit);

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
#ifndef VECGEOM_CUDA_INTERFACE
    return EXIT_SUCCESS;
#else
    if (!opt.onGpu) return EXIT_SUCCESS;
#endif
  }

  int navigatorCheckErrors = 0;
  int safetyErrors         = 0;
  int distanceErrors       = 0;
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

  if (opt.debugTrack < 0 && opt.benchCalls && reference.format == ReferenceFormat::Compact) {
    std::cout << "compact_reference_skip section=host_call_benchmarks reason=no_per_step_reference\n";
  } else if (opt.debugTrack < 0 && opt.benchCalls) {
    std::vector<PreparedCall> calls;
    timer.Start();
    if (!PrepareCalls(world, reference, calls)) return EXIT_FAILURE;
    timings.hostCallPrepare = timer.Stop();
    PrintTimingPhase("host_call_prepare", timings.hostCallPrepare);

    auto const safetyStats      = BenchmarkSelectedSafetyCalls(opt, calls);
    timings.cpuSafetyValidation = safetyStats.validationElapsed;
    timings.cpuSafetyCalls      = safetyStats.elapsed;
    auto const safetyLabel      = std::string(NavigatorName(opt.navigator)) + "_safety_calls";
    PrintCallBench(safetyLabel.c_str(), safetyStats);
    if (safetyStats.mismatches > 0 && safetyStats.firstMismatchTrack >= 0) {
      PrintReplayHint(opt, safetyStats.firstMismatchTrack, safetyStats.firstMismatchStep, "cpu_safety");
    }
    safetyErrors = safetyStats.mismatches;

    auto const distanceStats      = BenchmarkSelectedDistanceCalls(opt, calls);
    timings.cpuDistanceValidation = distanceStats.validationElapsed;
    timings.cpuDistanceCalls      = distanceStats.elapsed;
    auto const distanceLabel      = std::string(NavigatorName(opt.navigator)) + "_distance_calls";
    PrintCallBench(distanceLabel.c_str(), distanceStats);
    if (distanceStats.mismatches > 0 && distanceStats.firstMismatchTrack >= 0) {
      PrintReplayHint(opt, distanceStats.firstMismatchTrack, distanceStats.firstMismatchStep, "cpu_distance");
    }
    distanceErrors = distanceStats.mismatches;
  }

#ifdef VECGEOM_CUDA_INTERFACE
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
    auto &cudaManager = vecgeom::CudaManager::Instance();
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

    auto const gpuSetupElapsed = timings.gpuLimits + timings.gpuGeometryTransfer + timings.gpuDeviceBvhInit;
    std::cout << "gpu_setup elapsed_s=" << gpuSetupElapsed << " limits_s=" << timings.gpuLimits
              << " geometry_transfer_s=" << timings.gpuGeometryTransfer
              << " device_bvh_init_s=" << timings.gpuDeviceBvhInit << "\n";

    if (opt.debugTrack >= 0) {
      return PrintGpuDebugStep(opt, gpuSteps, inputStates, nextStates, trackRanges) ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    if (opt.gpuScan) {
      return ScanGpuReplay(opt, gpuSteps, initialStates, inputStates, nextStates, outStates, trackRanges) == 0
                 ? EXIT_SUCCESS
                 : EXIT_FAILURE;
    }

    bvhnavbench::GpuBenchmarkResult gpuStats;
    timer.Start();
    int const gpuErrorCount = bvhnavbench::RunBVHNavigationBenchmarkOnGpu(
        gpuSteps.data(), initialStates.data(), inputStates.data(), nextStates.data(), outStates.data(),
        trackRanges.data(), static_cast<int>(trackRanges.size()), static_cast<int>(gpuSteps.size()), opt.repeat,
        opt.absTol, opt.relTol, opt.normalTol, opt.strictSafety, opt.checkNormal, gpuStats);
    timings.gpuBenchmarkTotal = timer.Stop();
    timings.gpuInputTransfer  = gpuStats.inputTransferElapsed;
    timings.gpuValidation     = gpuStats.validationElapsed;
    timings.gpuEffective      = gpuStats.transportElapsed + gpuStats.safetyElapsed + gpuStats.distanceElapsed;
    timings.gpuCleanup        = gpuStats.cleanupElapsed;
    PrintTimingPhase("gpu_benchmark_total", timings.gpuBenchmarkTotal);
    PrintGpuStats(gpuStats);
    PrintGpuReplayHints(opt, gpuStats, trackRanges);
    gpuErrors = gpuErrorCount;
  }
#endif

  timings.totalElapsed = totalTimer.Stop();
  PrintTimingSummary(timings);
  PrintBenchmarkResult(navigatorCheckErrors, safetyErrors, distanceErrors, gpuErrors);
  return (navigatorCheckErrors + safetyErrors + distanceErrors + gpuErrors) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
