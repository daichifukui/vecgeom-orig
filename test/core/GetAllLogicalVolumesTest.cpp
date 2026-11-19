// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// Checks that GeoManager::GetAllLogicalVolumes lists every logical volume once, in the order a walk
/// of all placed volumes first meets them, on a geometry where volumes are placed many times.

#undef NDEBUG
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"

#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>

using namespace vecgeom;

namespace {
/// The former algorithm: every placed volume, first occurrences kept.
void walkPlaced(VPlacedVolume const *pv, std::vector<LogicalVolume const *> &found)
{
  auto lvol = pv->GetLogicalVolume();
  if (std::find(found.begin(), found.end(), lvol) == found.end()) found.push_back(lvol);
  for (auto daughter : pv->GetDaughters()) {
    walkPlaced(daughter, found);
  }
}
} // namespace

int main()
{
  // world > 3 x mid > 4 x leaf; world > 2 x side > 1 x leaf; side > 1 x mid; an unplaced volume is not listed
  UnplacedBox worldBox(100., 100., 100.), midBox(10., 10., 10.), sideBox(20., 20., 20.), leafBox(1., 1., 1.);
  LogicalVolume world("world", &worldBox), mid("mid", &midBox), side("side", &sideBox), leaf("leaf", &leafBox);
  LogicalVolume unused("unused", &leafBox);
  std::vector<Transformation3D> t;
  for (int i = 0; i < 16; ++i) {
    t.emplace_back(-60. + 8. * i, 0., 0.);
  }
  for (int i = 0; i < 4; ++i) {
    mid.PlaceDaughter(&leaf, &t[6 + i]);
  }
  side.PlaceDaughter(&leaf, &t[0]);
  side.PlaceDaughter(&mid, &t[8]);
  for (int i = 0; i < 3; ++i) {
    world.PlaceDaughter(&mid, &t[i]);
  }
  world.PlaceDaughter(&side, &t[12]);
  world.PlaceDaughter(&side, &t[14]);
  GeoManager::Instance().SetWorld(world.Place());
  GeoManager::Instance().CloseGeometry();

  std::vector<LogicalVolume const *> expected;
  walkPlaced(GeoManager::Instance().GetWorld(), expected);
  std::vector<LogicalVolume const *> found;
  GeoManager::Instance().GetAllLogicalVolumes(found);

  for (auto lvol : found) {
    std::cout << lvol->GetName() << " ";
  }
  std::cout << "\n";
  assert(expected.size() == 4);
  assert(found == expected);
  return 0;
}
