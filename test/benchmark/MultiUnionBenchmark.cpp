#include "VecGeom/base/Config.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeomTest/Benchmarker.h"
#include "VecGeom/management/GeoManager.h"
#include "ArgParser.h"
#include "VecGeom/base/Stopwatch.h"
#include <iostream>
#include "VecGeom/volumes/MultiUnion.h"
#include "VecGeom/volumes/BooleanVolume.h"
#include "VecGeom/base/RNG.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/volumes/utilities/VolumeUtilities.h"

using namespace vecgeom;

int main(int argc, char *argv[])
{
  OPTION_INT(npoints, 1024);
  OPTION_INT(nrep, 4);
  OPTION_DOUBLE(nsolids, 100);
  OPTION_BOOL(factory, false);

  constexpr double size = 10.;

  UnplacedBox worldUnplaced = UnplacedBox(2 * size, 2 * size, 2 * size);

  UnplacedMultiUnion multiunion;
  double sized = size * std::pow(0.5 / nsolids, 1. / 3.);
  for (size_t i = 0; i < nsolids; ++i) {
    if (factory) {
      // Shared faces exercise internal handoffs, including shallow crossings,
      // in the CPU/ROOT/CUDA distance comparison.
      Transformation3D trans(-size + (2 * i + 1) * size / nsolids, 0., 0.);
      multiunion.AddNode(new UnplacedBox(size / nsolids, size, size), trans);
      continue;
    }
    Vector3D<double> pos(RNG::Instance().uniform(-size, size), RNG::Instance().uniform(-size, size),
                         RNG::Instance().uniform(-size, size));
    double sizernd = RNG::Instance().uniform(0.8 * sized, 1.2 * sized);
    Transformation3D trans(pos.x(), pos.y(), pos.z(), RNG::Instance().uniform(-180, 180),
                           RNG::Instance().uniform(-180, 180), RNG::Instance().uniform(-180, 180));
    trans.SetProperties();
    UnplacedBox *box = new UnplacedBox(sizernd, sizernd, sizernd);
    multiunion.AddNode(box, trans);
  }
  multiunion.Close();

  // Exercise opt-in conversion and device copying with touching components.
  VUnplacedVolume const *solid = &multiunion;
  if (factory) {
    auto const *united = multiunion.GetNode(0);
    for (size_t i = 1; i < multiunion.GetNumberOfSolids(); ++i)
      united = (new LogicalVolume(new UnplacedBooleanVolume<kUnion>(kUnion, united, multiunion.GetNode(i))))->Place();
    solid = united->GetUnplacedVolume();
  }

  std::cout << "Benchmarking multi-union solid having " << nsolids
            << (factory ? " touching boxes\n" : " random boxes\n");
  LogicalVolume world("world", &worldUnplaced);
  LogicalVolume lunion("multiunion", solid);

  Transformation3D placement(0, 0, 0);
  const VPlacedVolume *placedMunion = world.PlaceDaughter("multi-union", &lunion, &placement);
  (void)placedMunion;

  VPlacedVolume *worldPlaced = world.Place();

  if (factory) GeoManager::Instance().SetBooleanOptimizationThreshold(8);
  GeoManager::Instance().SetWorldAndClose(worldPlaced);

  Benchmarker tester(GeoManager::Instance().GetWorld());
  tester.SetVerbosity(2);
  tester.SetRepetitions(nrep);
  tester.SetPointCount(npoints);
  tester.SetToInBias(0.8);
  tester.SetPoolMultiplier(1);
  //  tester.RunToInBenchmark();
  //  tester.RunToOutBenchmark();
  return tester.RunBenchmark();
}
