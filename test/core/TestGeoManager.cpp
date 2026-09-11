#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/BooleanVolume.h"
#include "VecGeom/volumes/MultiUnion.h"
#include "VecGeom/volumes/VolumeTree.h"
#ifdef VECGEOM_ROOT
#include <TGeoManager.h>
#include <TGeoShape.h>
#endif
#ifdef VECGEOM_USE_SURF
#include "VecGeom/surfaces/conv/SolidConverter.h"
#endif
#include <memory>
#include <random>

// make sure that assert are included even in Release mode
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "VecGeom/base/Assert.h"
// Noddy assertion with message
#define assert_m(exp, msg) VECGEOM_ASSERT(((void)msg, exp))

using vecgeom::GeoManager;
using vecgeom::LogicalVolume;
using vecgeom::UnplacedBox;

// Create a basic geometry (well, just register create logical volumes)
void TestRegistry()
{
  // Expect GeoManager to ...
  GeoManager &gm = GeoManager::Instance();

  assert_m(gm.GetBooleanOptimizationThreshold() == 0, "Boolean replacement must be disabled by default");

  // ... have no world
  assert_m(gm.GetWorld() == nullptr, "Default world must be nullptr");

  // ... have no logical volumes
  assert_m(gm.GetRegisteredVolumesCount() == 0, "Default geometry has zero logical volumes");

  // Expect that after creating a logical volume...
  UnplacedBox world_params(4., 4., 4.);
  LogicalVolume worldl("world", &world_params);

  // ... manager has one logical volume
  assert_m(gm.GetRegisteredVolumesCount() == 1, "Manager has 1 logical volumes after instantiating a LogicalVolume");

  // ... that is the one we expect
  assert_m(gm.FindLogicalVolume("world") == &worldl, "Manager must have the world logical volume");

  // ... with the correct id
  assert_m(gm.GetLogicalVolumeLabel(0) == "world", "First logical volume added must have id 0");

  // ... with round tripping giving the same answer
  assert_m(gm.GetLogicalVolumeId("world") == 0, "First logical volume added must have id 0");

  // Add two more
  UnplacedBox largebox_params(1.5, 1.5, 1.5);
  LogicalVolume largebox("Large box", &largebox_params);

  UnplacedBox smallbox_params(0.5, 0.5, 0.5);
  LogicalVolume smallbox("Small box", &smallbox_params);

  // Expect that ...
  // ... manager now has three lvs
  assert_m(gm.GetRegisteredVolumesCount() == 3, "Manager has 3 logical volumes after adding two more LogicalVolumes");

  // ... with expected id and label roundtrip
  assert_m(gm.GetLogicalVolumeLabel(1) == "Large box", "Second logical volume added must have id 1");
  assert_m(gm.GetLogicalVolumeId("Large box") == 1, "Second logical volume added must have id 1");

  assert_m(gm.GetLogicalVolumeLabel(2) == "Small box", "Third logical volume added must have id 2");
  assert_m(gm.GetLogicalVolumeId("Small box") == 2, "Third logical volume added must have id 2");

  // Expect that...
  // ... should get nullptr for unknown volume label
  assert_m(gm.FindLogicalVolume("foo") == nullptr, "Manager must return nullptr for unknown volumes");
  // ... should get nullptr out-of-range id
  assert_m(gm.FindLogicalVolume(42) == nullptr, "Manager must return nullptr for unknown volumes");
  // ... should get -1 for id of unknown volume, "" for name of out-of-range index
  assert_m(gm.GetLogicalVolumeId("foo") == -1, "Manager must return -1 as Id of unknown volume");
  assert_m(gm.GetLogicalVolumeLabel(42) == "", "Manager must return empty string as name of unknown volume");
}

void TestBooleanReplacement(bool enabled)
{
  using namespace vecgeom;
  auto &gm = GeoManager::Instance();
  gm.Clear();
  gm.SetBooleanOptimizationThreshold(enabled ? 8 : 0);

  auto *box                   = new LogicalVolume(new UnplacedBox(0.5, 4., 4.));
  VPlacedVolume const *united = box->Place(new Transformation3D(-3.5, 0., 0.));
  for (unsigned i = 1; i < 8; ++i)
    united = (new LogicalVolume(new UnplacedBooleanVolume<kUnion>(kUnion, united,
                                                                  box->Place(new Transformation3D(-3.5 + i, 0., 0.)))))
                 ->Place();
  auto const *originalWorld = united->GetUnplacedVolume();
  auto *worldLogical        = new LogicalVolume("factory_world", originalWorld);
  auto *world               = worldLogical->Place("world_placement");
  world->SetCopyNo(73);

  auto *body               = new LogicalVolume(new UnplacedBox(3., 2., 2.));
  auto *hole               = new LogicalVolume(new UnplacedBox(0.15, 0.3, 3.));
  VPlacedVolume const *cut = body->Place();
  for (unsigned i = 0; i < 8; ++i)
    cut = (new LogicalVolume(new UnplacedBooleanVolume<kSubtraction>(
               kSubtraction, cut, hole->Place(new Transformation3D(-2.1 + 0.6 * i, 0., 0.)))))
              ->Place();
  auto const *originalChild = cut->GetUnplacedVolume();
  auto *firstLogical        = new LogicalVolume("factory_first", originalChild);
  auto *secondLogical       = new LogicalVolume("factory_second", originalChild);
  auto *first               = firstLogical->Place("first_placement");
  auto *second              = secondLogical->Place("second_placement", new Transformation3D(0., 0., 1.));
  first->SetCopyNo(81);
  second->SetCopyNo(82);
  worldLogical->PlaceDaughter(first);
  worldLogical->PlaceDaughter(second);
  auto *daughterLogical = new LogicalVolume("retained_daughter", new UnplacedBox(0.1, 0.1, 0.1));
  auto const *daughter  = firstLogical->PlaceDaughter(daughterLogical, new Transformation3D(0., 1., 0.));

  const auto worldId = world->id(), firstId = first->id(), secondId = second->id(), daughterId = daughter->id();
  const auto worldLogicalId = worldLogical->id();
  gm.SetWorldAndClose(world);
  VECGEOM_ASSERT(gm.CheckIndexHierarchy());
  VECGEOM_ASSERT(gm.GetWorld() == gm.Convert(worldId));
  VECGEOM_ASSERT(gm.GetWorld()->GetLogicalVolume() == worldLogical);
  VECGEOM_ASSERT(gm.FindLogicalVolume(worldLogicalId) == worldLogical);
  VECGEOM_ASSERT(gm.GetWorld()->GetLabel() == "world_placement" && gm.GetWorld()->GetCopyNo() == 73);
  VECGEOM_ASSERT(worldLogical->GetDaughters().size() == 2);
  VECGEOM_ASSERT(worldLogical->GetDaughters()[0] == gm.Convert(firstId));
  VECGEOM_ASSERT(worldLogical->GetDaughters()[1] == gm.Convert(secondId));
  VECGEOM_ASSERT(gm.Convert(firstId)->GetChildId() == 0 && gm.Convert(firstId)->GetCopyNo() == 81);
  VECGEOM_ASSERT(gm.Convert(secondId)->GetChildId() == 1 && gm.Convert(secondId)->GetCopyNo() == 82);
  VECGEOM_ASSERT(gm.Convert(firstId)->GetLabel() == "first_placement");
  VECGEOM_ASSERT(gm.Convert(secondId)->GetLogicalVolume() == secondLogical);
  VECGEOM_ASSERT(firstLogical->GetDaughters()[0] == gm.Convert(daughterId));
  VECGEOM_ASSERT(firstLogical->GetUnplacedVolume() == secondLogical->GetUnplacedVolume());
  VECGEOM_ASSERT((worldLogical->GetUnplacedVolume() != originalWorld) == enabled);
  VECGEOM_ASSERT((firstLogical->GetUnplacedVolume() != originalChild) == enabled);

  if (enabled) {
    VECGEOM_ASSERT(dynamic_cast<PlacedMultiUnion const *>(gm.GetWorld()));
    VECGEOM_ASSERT(dynamic_cast<PlacedBooleanVolume<kSubtraction> const *>(gm.Convert(firstId)));
    auto const *node  = BooleanHelper::GetBooleanStruct(firstLogical->GetUnplacedVolume());
    auto const *multi = dynamic_cast<UnplacedMultiUnion const *>(node->fRightVolume->GetUnplacedVolume());
    VECGEOM_ASSERT(multi && multi->GetNumberOfSolids() == 8);
    for (size_t i = 0; i < multi->GetNumberOfSolids(); ++i)
      VECGEOM_ASSERT(multi->GetNode(i) == gm.Convert(multi->GetNode(i)->id()));
  }
  VECGEOM_ASSERT(gm.GetWorld()->Inside(Vector3D<Precision>(0.)) == kInside);
  VECGEOM_ASSERT(std::abs(gm.GetWorld()->DistanceToOut(Vector3D<Precision>(0.), Vector3D<Precision>(1., 0., 0.)) - 4.) <
                 1.e-8);
  VECGEOM_ASSERT(gm.Convert(firstId)->Inside(Vector3D<Precision>(0., 1., 0.)) == kInside);
  VECGEOM_ASSERT(
      std::abs(gm.Convert(firstId)->DistanceToOut(Vector3D<Precision>(0., 1., 0.), Vector3D<Precision>(1., 0., 0.)) -
               3.) < 1.e-8);

  // Automatic replacement must remain usable as ordinary Boolean operations
  // in ROOT and in the surface model.
  // The fixture has only planes, so evaluate their half-spaces
  // independently and compare the resulting shell logic with the solid.
#if defined(VECGEOM_USE_SURF) || defined(VECGEOM_ROOT)
  if (enabled) {
#ifdef VECGEOM_ROOT
    TGeoManager rootGeometry("factory_export", "factory_export");
#endif
    for (auto const *placed : {gm.GetWorld(), gm.Convert(firstId)}) {
      auto const *solid = placed->GetUnplacedVolume();
#ifdef VECGEOM_ROOT
      auto const *exported = placed->ConvertToRoot();
      VECGEOM_ASSERT(exported);
#endif
#ifdef VECGEOM_USE_SURF
      auto &data = vgbrep::CPUsurfData<Precision>::Instance();
      data.fShells.clear();
      data.fSceneShells.clear();
      data.fShells.resize(1);
      data.fSceneShells.resize(1);
      VECGEOM_ASSERT(vgbrep::conv::CreateSolidSurfaces<Precision>(solid, 0));
      auto const &shell = data.fShells[0];
      VECGEOM_ASSERT(shell.fSimplified);
      std::unique_ptr<bool[]> values(new bool[data.fLocalSurfaces.size()]{});
#endif
      std::mt19937 engine(713);
      std::uniform_real_distribution<Precision> sample(-5., 5.);
      for (unsigned i = 0; i < 2048; ++i) {
        Vector3D<Precision> point(sample(engine), sample(engine), sample(engine));
        const bool expected = solid->Contains(point);
#ifdef VECGEOM_ROOT
        double p[] = {point.x(), point.y(), point.z()};
        VECGEOM_ASSERT(exported->Contains(p) == expected);
#endif
#ifdef VECGEOM_USE_SURF
        for (auto id : shell.fSurfaces) {
          auto const &surface = data.fLocalSurfaces[id];
          VECGEOM_ASSERT(surface.fSurface.type == vgbrep::SurfaceType::kPlanar);
          values[id] = surface.fTrans.Transform(point).z() < 0.;
        }
        int evaluations = 0;
        VECGEOM_ASSERT(vgbrep::logichelper::evaluate_logic(shell.fLogic, values.get(), evaluations) == expected);
#endif
      }
    }
  }
#endif
  for (unsigned id = 0; id < gm.GetPlacedVolumesCount(); ++id)
    VECGEOM_ASSERT(gm.Convert(id) && gm.Convert(id)->id() == id);
  gm.Clear();
}

int main()
{
  TestRegistry();
  TestBooleanReplacement(false);
  TestBooleanReplacement(true);
  return 0;
}
