#include <iostream>
#include <string>

#include "test/benchmark/ArgParser.h"
#include <VecGeom/volumes/LogicalVolume.h>
#include <VecGeom/management/GeoManager.h>
#include <VecGeom/management/CudaManager.h>
#include <VecGeom/management/BVHManager.h>
#include <VecGeom/base/RNG.h>
#include <VecGeom/navigation/GlobalLocator.h>
#include <VecGeom/navigation/NewSimpleNavigator.h>
#include <VecGeom/navigation/BVHNavigator.h>
#include <VecGeom/navigation/SimpleSafetyEstimator.h>
#include <VecGeom/navigation/BVHSafetyEstimator.h>
#include <VecGeom/volumes/utilities/VolumeUtilities.h>
#include <VecGeom/navigation/NavStatePool.h>
#include <VecGeom/base/Stopwatch.h>

#ifdef VECGEOM_GDML
#include <Frontend.h>
#endif

#include <VecGeom/surfaces/Model.h>
#include <VecGeom/surfaces/BrepHelper.h>
#include <VecGeom/surfaces/Navigator.h>

using namespace vecgeom;
// Forwards
int LoadGDML(const char *name);
bool CheckSafety(Vector3D<Precision> const &, NavStateIndex const &, double, int);
double PropagateRay(Vector3D<Precision> const &, Vector3D<Precision> const &, NavStateIndex const &, bool, bool);
double PropagateRay(Vector3D<Precision> const &, Vector3D<Precision> const &, NavStateIndex const &,
                    vgbrep::SurfData<Precision> const &, bool);

int main(int argc, char *argv[])
{
  using BrepHelper = vgbrep::BrepHelper<Precision>;
  using vecCore::math::Abs;

  OPTION_STRING(gdml_name, "default.gdml");
  OPTION_INT(nrays, 10000);
  OPTION_INT(debug, 0);

  Stopwatch timer;
  // Load the geometry
  timer.Start();
  bool load = LoadGDML(gdml_name.c_str());
  if (load > 0) return load;
  auto time_load = timer.Stop();
  std::cout << "Geometry loading: " << time_load << " [s]\n";

  auto world = GeoManager::Instance().GetWorld();
  // BrepHelper::Instance().SetVerbosity(false);

  timer.Start();
  // Prepare the model: create the surfaces corresponding to the loaded geometry
  if (!BrepHelper::Instance().Convert()) return 1;
  auto time_surf_dist = timer.Stop();
  BrepHelper::Instance().PrintSurfData();
  std::cout << "Conversion time: " << time_surf_dist << " [s]\n";

  auto const &surfdata = BrepHelper::Instance().GetSurfData();

  // Generate random points and directions inside the setup
  SOA3D<Precision> points(nrays);
  SOA3D<Precision> dirs(nrays);

  Vector3D<Precision> amin, amax;
  world->GetLogicalVolume()->GetUnplacedVolume()->Extent(amin, amax);

  Vector3D<Precision> samplingVolume = 0.5 * (amax - amin);
  volumeUtilities::FillRandomPoints(samplingVolume, points);
  volumeUtilities::FillRandomDirections(dirs);

  // now setup all the navigation states
  int ndeep = GeoManager::Instance().getMaxDepth();
  NavStatePool origStates(nrays, ndeep);
  NavStatePool outputStates(nrays, ndeep);

  Precision *refSteps = new Precision[nrays];
  memset(refSteps, 0, sizeof(Precision) * nrays);

  Precision *refSafeties = new Precision[nrays];
  memset(refSafeties, 0, sizeof(Precision) * nrays);

  Precision *refLength_over_crossings = new Precision[nrays];
  memset(refLength_over_crossings, 0, sizeof(Precision) * nrays);

  int num_errors          = 0;
  int num_errors_bvh      = 0;
  int num_errors_safe     = 0;
  int num_errors_dist     = 0;
  int num_errors_dist_bvh = 0;
  int num_better_safety   = 0;
  int num_worse_safety    = 0;

  // Locating the global points
  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    // Locate with solid-based model
    GlobalLocator::LocateGlobalPoint(GeoManager::Instance().GetWorld(), pos, *origStates[i], true);
  }
  auto time_locate_solids = timer.Stop();

  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    // Locate with surface-based model
    NavStateIndex locate_state;
    vgbrep::protonav::LocatePointIn(GeoManager::Instance().GetWorld(), pos, locate_state, surfdata, true);
    // errors
    if (locate_state.GetNavIndex() != origStates[i]->GetNavIndex()) {
      num_errors++;
      if (debug) {
        printf("%d: input state:  ", i);
        origStates[i]->Print();
        printf("   model input state:  ");
        locate_state.Print();
        locate_state.Clear();
        // This just replays the failing locate query for debugging
        vgbrep::protonav::LocatePointIn(GeoManager::Instance().GetWorld(), pos, locate_state, surfdata, true);
        return 3;
      }
    }
  }
  auto time_locate_surf = timer.Stop();
  if (!debug) {
    std::cout << "locate_solids: " << time_locate_solids << "  locate_surf: " << time_locate_surf
              << "  num_errors = " << num_errors << "\n";
  }

  // Safety computation
  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    // Compute safety using the solid-based model
    refSafeties[i] = SimpleSafetyEstimator::Instance()->ComputeSafety(pos, *origStates[i]);
  }
  auto time_safety_solids = timer.Stop();

  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    // Compute safety using the solid-based model
    refSafeties[i] = BVHSafetyEstimator::Instance()->ComputeSafety(pos, *origStates[i]);
  }
  auto time_safety_solids_bvh = timer.Stop();

  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    // Compute safety using the surface-based model
    int exit_surf;
    auto safety = vgbrep::protonav::ComputeSafety(pos, *origStates[i], surfdata, exit_surf);
    num_better_safety += (safety > refSafeties[i] + kTolerance);
    num_worse_safety += (safety < refSafeties[i] - kTolerance);
    if (debug && safety > refSafeties[i] + kTolerance) {
      bool safesafe = CheckSafety(pos, *origStates[i], safety, 1000);
      if (!safesafe) {
        num_errors_safe++;
        // Replay before exiting for debugging
        safety = vgbrep::protonav::ComputeSafety(pos, *origStates[i], surfdata, exit_surf);
        return 4;
      }
    }
  }
  auto time_safety_surf = timer.Stop();
  num_errors += num_errors_safe;
  if (!debug) {
    std::cout << "safety_solids: " << time_safety_solids << "safety_solids_BVH: " << time_safety_solids_bvh
              << "  safety_surf: " << time_safety_surf << "  num_errors = " << num_errors_safe << "\n";
    if (num_better_safety > 0) printf("    Number of better safety values: %d\n", num_better_safety);
    if (num_worse_safety > 0) printf("    Number of worse safety values: %d\n", num_worse_safety);
  }

  // Distance computation + relocation
  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    Vector3D<Precision> const &dir = dirs[i];

    // Traverse solid model till exit
    refLength_over_crossings[i] = PropagateRay(pos, dir, *origStates[i], false, false);
  }
  auto time_traverse_solids = timer.Stop();

  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    Vector3D<Precision> const &dir = dirs[i];

    // Traverse solid model till exit
    auto length_over_crossings_bvh = PropagateRay(pos, dir, *origStates[i], true, false);
    bool error_dist_bvh            = Abs(length_over_crossings_bvh - refLength_over_crossings[i]) > kTolerance;
    num_errors_dist_bvh += error_dist_bvh;
  }
  auto time_traverse_solids_bvh = timer.Stop();

  timer.Start();
  for (auto i = 0; i < nrays; ++i) {
    Vector3D<Precision> const &pos = points[i];
    Vector3D<Precision> const &dir = dirs[i];

    // Traverse surface model till exit
    auto length_over_crossings = PropagateRay(pos, dir, *origStates[i], surfdata, false);
    bool error_dist            = Abs(length_over_crossings - refLength_over_crossings[i]) > kTolerance;
    num_errors_dist += error_dist;
    if (debug && error_dist) {
      // replay
      printf("point %d: dist_ref = %g  dist = %g\n", i, refLength_over_crossings[i], length_over_crossings);
      PropagateRay(pos, dir, *origStates[i], false, true);
      PropagateRay(pos, dir, *origStates[i], surfdata, true);
    }
  }
  auto time_traverse_surf = timer.Stop();
  num_errors += num_errors_dist;
  if (num_errors_bvh > 0) std::cout << "traverse errors BVH: " << num_errors_bvh << "\n";
  if (num_errors_dist > 0) std::cout << "traverse errors surf: " << num_errors_dist << "\n";
  if (!debug) {
    std::cout << "traverse_solids: " << time_traverse_solids << " traverse_solids_bvh: " << time_traverse_solids_bvh
              << "  traverse_surf: " << time_traverse_surf << "  num_errors = " << num_errors_dist << "\n";
  }

  printf("=== testRaytracing: num_erros = %d / %d\n", num_errors, nrays);

  // Clear surface data
  BrepHelper::Instance().ClearData();
  delete[] refSteps;
  delete[] refSafeties;
  delete[] refLength_over_crossings;
  return num_errors;
}

bool CheckSafety(Vector3D<Precision> const &point, NavStateIndex const &in_state, double safety, int nsamples)
{
  // Generate nsamples random points in a sphere with the safety radius and check if
  // all of them are located in in_state
  auto &rng         = RNG::Instance();
  auto const navind = in_state.GetNavIndex();
  NavStateIndex new_state;
  bool is_safe = true;
  for (int i = 0; i < nsamples; ++i) {
    new_state.Clear();
    Vector3D<Precision> safepoint(point);
    double phi = rng.uniform(0, kTwoPi);
    double the = std::acos(2 * rng.uniform() - 1);
    Vector3D<Precision> ranpoint(std::sin(the) * std::cos(phi), std::sin(the) * std::sin(phi), std::cos(the));
    safepoint += safety * ranpoint;
    GlobalLocator::LocateGlobalPoint(GeoManager::Instance().GetWorld(), point, new_state, true);

    is_safe = new_state.GetNavIndex() == navind;
    if (!is_safe) break;
  }
  return is_safe;
}

double PropagateRay(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                    NavStateIndex const &in_state, vgbrep::SurfData<Precision> const &surfdata, bool debug)
{
  NavStateIndex start_state = in_state;
  NavStateIndex out_state;
  int num_cross   = 0;
  int exit_surf   = 0;
  double dist_tot = 0;
  auto pt         = point;
  if (debug) {
    std::cout << "start surf: " << pt << "  dir: " << direction << " in: ";
    start_state.Print();
  }
  do {
    exit_surf     = 0; // need to reset because the same inner tube surface can be crossed twice in a row
    auto distance = vgbrep::protonav::ComputeStepAndHit(pt, direction, start_state, out_state, surfdata, exit_surf);
    if (debug) {
      std::cout << "  " << num_cross << ": dist = " << distance << " isurf = " << exit_surf << " -> ";
      out_state.Print();
    }
    dist_tot += (num_cross + 1) * distance;
    pt += distance * direction;
    start_state = out_state;
    num_cross++;
  } while (!out_state.IsOutside());

  return num_cross ? dist_tot / (num_cross + 1) : 0;
}

double PropagateRay(Vector3D<Precision> const &point, Vector3D<Precision> const &direction,
                    NavStateIndex const &in_state, bool bvh, bool debug)
{
  auto *nav                 = NewSimpleNavigator<>::Instance();
  auto *navbvh              = BVHNavigator<>::Instance();
  NavStateIndex start_state = in_state;
  NavStateIndex out_state;
  int num_cross   = 0;
  double dist_tot = 0;
  auto pt         = point + kTolerance * direction; // push the start and subsequent crossing points
  if (debug) {
    std::cout << "start vecgeom: " << pt << "  dir: " << direction << " in: ";
    start_state.Print();
  }
  do {
    double distance;
    if (bvh)
      navbvh->FindNextBoundaryAndStep(pt, direction, start_state, out_state, kInfLength, distance);
    else
      nav->FindNextBoundaryAndStep(pt, direction, start_state, out_state, kInfLength, distance);
    distance += kTolerance; // compensate for the push
    if (debug) {
      std::cout << "  " << num_cross << ": dist = " << distance << " -> ";
      out_state.Print();
    }
    dist_tot += (num_cross + 1) * distance;
    pt += distance * direction; // this is pushed with kTolerance beyond the boundary
    start_state = out_state;
    num_cross++;
  } while (!out_state.IsOutside());

  return num_cross ? dist_tot / (num_cross + 1) : 0;
}

int LoadGDML(const char *gdml_name)
{
#ifndef VECGEOM_GDML
  std::cout << "### VecGeom must be compiled with GDML support to run this.\n";
  return 1;
#else
  auto load = vgdml::Frontend::Load(gdml_name, false, 1);
  if (!load) return 2;
#endif

  auto world = GeoManager::Instance().GetWorld();
  if (!world) return 3;

  std::cout << "synchronizing VecGeom geometry to GPU ...\n";
  auto &cudaManager = vecgeom::cxx::CudaManager::Instance();
  cudaManager.LoadGeometry(world);
  if (!cudaManager.Synchronize()) return 4;

  vecgeom::cxx::BVHManager::Init();
  vecgeom::cxx::BVHManager::DeviceInit();

  return 0;
}
