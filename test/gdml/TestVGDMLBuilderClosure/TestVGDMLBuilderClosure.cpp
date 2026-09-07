//!    \file TestVGDMLBuilderClosure.cpp
//!    \brief Regression tests for GDML shapes requiring explicit finalization

#include "Frontend.h"

#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/UnplacedBooleanVolume.h"
#include "VecGeom/volumes/PlacedVolume.h"
#include "VecGeom/volumes/UnplacedMultiUnion.h"
#include "VecGeom/volumes/UnplacedTessellated.h"
#include "vg_test_config.h"

#include <gtest/gtest.h>

#include <string>

namespace {

using vecgeom::GeoManager;
using vecgeom::kSubtraction;
using vecgeom::UnplacedBooleanVolume;
using vecgeom::UnplacedMultiUnion;
using vecgeom::UnplacedTessellated;
using vecgeom::Vector3D;

void ExpectVectorNear(Vector3D<vecgeom::Precision> const &actual, Vector3D<vecgeom::Precision> const &expected,
                      vecgeom::Precision tolerance)
{
  EXPECT_NEAR(actual[0], expected[0], tolerance);
  EXPECT_NEAR(actual[1], expected[1], tolerance);
  EXPECT_NEAR(actual[2], expected[2], tolerance);
}

std::string GdmlFilename(std::string const &basename)
{
  std::string filename = vecgeom_source_dir;
  filename += "/test/gdml/gdmls/";
  filename += basename;
  filename += ".gdml";
  return filename;
}

class VGDMLBuilderClosure : public ::testing::Test {
protected:
  void SetUp() override { GeoManager::Instance().Clear(); }
  void TearDown() override { GeoManager::Instance().Clear(); }

  vecgeom::VUnplacedVolume const *LoadWorldUnplaced(std::string const &filename)
  {
    constexpr bool validate_xml_schema = false;
    constexpr double mm_unit           = 0.1;
    constexpr bool verbose             = false;
    if (!vgdml::Frontend::Load(filename, validate_xml_schema, mm_unit, verbose)) {
      return nullptr;
    }

    auto const *world = GeoManager::Instance().GetWorld();
    return world ? world->GetUnplacedVolume() : nullptr;
  }
};

TEST_F(VGDMLBuilderClosure, TessellatedSolidIsClosed)
{
  auto const filename  = GdmlFilename("oneTesselatedSolid");
  auto const *unplaced = LoadWorldUnplaced(filename);
  ASSERT_NE(unplaced, nullptr) << "failed to load tessellated GDML world from " << filename;

  auto const *tessellated = dynamic_cast<UnplacedTessellated const *>(unplaced);
  ASSERT_NE(tessellated, nullptr) << "world is not an UnplacedTessellated";

  auto const &runtime = tessellated->GetStruct();
  EXPECT_GT(runtime.fNFacets, 0);
  EXPECT_NE(runtime.fFacets, nullptr);
  EXPECT_NE(runtime.fBVH, nullptr);
}

TEST_F(VGDMLBuilderClosure, MultiUnionIsClosed)
{
  auto const filename  = GdmlFilename("solidMultiUnion");
  auto const *unplaced = LoadWorldUnplaced(filename);
  ASSERT_NE(unplaced, nullptr) << "failed to load multiunion GDML world from " << filename;

  auto const *multiunion = dynamic_cast<UnplacedMultiUnion const *>(unplaced);
  ASSERT_NE(multiunion, nullptr) << "world is not an UnplacedMultiUnion";

  auto const &structure = multiunion->GetStruct();
  EXPECT_GT(structure.fVolumes.size(), 0);
  EXPECT_NE(structure.fNavHelper, nullptr);
  EXPECT_NE(structure.fNeighbourOffsets, nullptr);
  EXPECT_NE(structure.fNeighbours, nullptr);
  for (size_t i = 0; i < multiunion->GetNumberOfSolids(); ++i) {
    auto const *component = multiunion->GetNode(i);
    EXPECT_EQ(component, GeoManager::Instance().GetPlacedVolume(component->id()));
  }
}

TEST_F(VGDMLBuilderClosure, BooleanFirstOperandTransformIsApplied)
{
  auto const filename  = GdmlFilename("boolean_first_operand_transform");
  auto const *unplaced = LoadWorldUnplaced(filename);
  ASSERT_NE(unplaced, nullptr) << "failed to load Boolean GDML world from " << filename;

  auto const *boolean = dynamic_cast<UnplacedBooleanVolume<kSubtraction> const *>(unplaced);
  ASSERT_NE(boolean, nullptr) << "world is not a Boolean subtraction";

  EXPECT_EQ(boolean->Inside(Vector3D<vecgeom::Precision>(7.5, 0., 0.)), vecgeom::kInside);
  EXPECT_EQ(boolean->Inside(Vector3D<vecgeom::Precision>(0., 0., 0.)), vecgeom::kOutside);
  EXPECT_EQ(boolean->Inside(Vector3D<vecgeom::Precision>(5., 0., 0.)), vecgeom::kOutside);

  constexpr vecgeom::Precision tolerance = 1.e-12;
  Vector3D<vecgeom::Precision> normal;

  EXPECT_NEAR(boolean->DistanceToIn(Vector3D<vecgeom::Precision>(1., 0., 0.), Vector3D<vecgeom::Precision>(1., 0., 0.)),
              1., tolerance);
  EXPECT_NEAR(boolean->SafetyToIn(Vector3D<vecgeom::Precision>(1., 0., 0.)), 1., tolerance);

  EXPECT_NEAR(boolean->DistanceToIn(Vector3D<vecgeom::Precision>(5., 0., 0.), Vector3D<vecgeom::Precision>(1., 0., 0.)),
              0.5, tolerance);
  EXPECT_NEAR(boolean->SafetyToIn(Vector3D<vecgeom::Precision>(5., 0., 0.)), 0.5, tolerance);

  EXPECT_NEAR(
      boolean->DistanceToOut(Vector3D<vecgeom::Precision>(7.5, 0., 0.), Vector3D<vecgeom::Precision>(1., 0., 0.)), 0.5,
      tolerance);
  EXPECT_NEAR(boolean->SafetyToOut(Vector3D<vecgeom::Precision>(7.5, 0., 0.)), 0.5, tolerance);

  ASSERT_TRUE(boolean->Normal(Vector3D<vecgeom::Precision>(8., 0., 0.), normal));
  ExpectVectorNear(normal, Vector3D<vecgeom::Precision>(1., 0., 0.), tolerance);

  EXPECT_NEAR(
      boolean->DistanceToOut(Vector3D<vecgeom::Precision>(6., 0., 0.), Vector3D<vecgeom::Precision>(-1., 0., 0.)), 0.5,
      tolerance);
  EXPECT_NEAR(boolean->SafetyToOut(Vector3D<vecgeom::Precision>(6., 0., 0.)), 0.5, tolerance);

  ASSERT_TRUE(boolean->Normal(Vector3D<vecgeom::Precision>(5.5, 0., 0.), normal));
  ExpectVectorNear(normal, Vector3D<vecgeom::Precision>(-1., 0., 0.), tolerance);
}

} // namespace
