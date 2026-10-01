//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file navigation/NavView.BoundaryNormals.test.cpp
//---------------------------------------------------------------------------//
#include "VecGeom/navigation/NavView.h"
#include "NavViewTest.h"
#include "VecGeom/base/Math.h"
#include "VecGeom/navigation/BVHNavigator.h"
#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/UnplacedTube.h"
#ifdef VECGEOM_ENABLE_CUDA
#include "VecGeom/management/CudaManager.h"
#endif

#include <gtest/gtest.h>

namespace vecgeom {
namespace test {

using NFRKind = NavFindResultKind;

// Additional shapes exercise frames, coincident exits, and concave faces.
class BoundaryNormals : public CustomTestBase {
  cxx::VPlacedVolume *MakeWorld() final
  {
    auto world    = new LogicalVolume("world", new UnplacedBox(100, 100, 100));
    auto envelope = new LogicalVolume("envelope", new UnplacedBox(10, 10, 10));
    auto a        = new LogicalVolume("a", new UnplacedBox(2, 3, 4));
    auto b        = new LogicalVolume("b", new UnplacedBox(2, 3, 4));
    envelope->PlaceDaughter("a", a, new Transformation3D(-2, 0, 0));
    envelope->PlaceDaughter("b", b, new Transformation3D(2, 0, 0));
    world->PlaceDaughter("envelope", envelope, new Transformation3D(10, 20, 30, 90, 0, 0));
    auto tube = new LogicalVolume("tube", GeoManager::MakeInstance<UnplacedTube>(2., 4., 5., 0., kTwoPi));
    world->PlaceDaughter("tube", tube, new Transformation3D(-30, 0, 0));
    auto parent = new LogicalVolume("parent", new UnplacedBox(4, 4, 4));
    auto child  = new LogicalVolume("child", new UnplacedBox(2, 2, 2));
    parent->PlaceDaughter("child", child, new Transformation3D(2, 0, 0));
    world->PlaceDaughter("parent", parent, new Transformation3D(30, 0, 0));
    auto left   = new LogicalVolume("left", new UnplacedBox(4, 4, 4));
    auto right  = new LogicalVolume("right", new UnplacedBox(4, 4, 4));
    auto nested = new LogicalVolume("nested", new UnplacedBox(4, 4, 4));
    auto deep   = new LogicalVolume("deep", new UnplacedBox(2, 2, 2));
    nested->PlaceDaughter("deep", deep, new Transformation3D(-2, 0, 0));
    right->PlaceDaughter("nested", nested, new Transformation3D());
    world->PlaceDaughter("left", left, new Transformation3D(0, -30, 0));
    world->PlaceDaughter("right", right, new Transformation3D(8, -30, 0));
    return world->Place();
  }
};

TEST_F(BoundaryNormals, rotated_siblings)
{
  for (Precision sign : {Precision(-1), Precision(1)}) {
    NavData data;
    auto view = data.make_view();
    Real3 direction(0, sign, 0);
    view.Initialize(unknown_path, {10, 20 - 2 * sign, 30}, direction);
    auto result = view.FindNextBoundary(100);
    ASSERT_EQ(NFRKind::hit, result.GetKind());
    EXPECT_NEAR(2, result.GetDistance(), 1e-12);
    EXPECT_EQ("envelope", data.next.Top()->GetLogicalVolume()->GetLabel());
    view.MoveToBoundary(result.GetDistance());
    EXPECT_LT((view.CalcNextNormal() - direction).Mag(), 1e-12);
    view.CrossBoundary();
    EXPECT_EQ(sign > 0 ? "b" : "a", this->LvStr(view));
  }
}

TEST_F(BoundaryNormals, rotated_entry)
{
  NavData data;
  auto view = data.make_view();
  // Enter the rotated envelope, then a daughter in its rotated parent frame.
  for (Precision start : {Precision(5), Precision(14)}) {
    view.Initialize(unknown_path, {10, start, 30}, {0, 1, 0});
    auto result = view.FindNextBoundary(100);
    ASSERT_EQ(NFRKind::hit, result.GetKind());
    EXPECT_NEAR(start == 5 ? 5 : 2, result.GetDistance(), 1e-12);
    view.MoveToBoundary(result.GetDistance());
    EXPECT_LT((view.CalcNextNormal() - Real3(0, 1, 0)).Mag(), 1e-12);
  }
}

TEST_F(BoundaryNormals, concave_exit)
{
  NavData data;
  auto view = data.make_view();
  view.Initialize(unknown_path, {-27, 0, 0}, {-1, 0, 0});
  auto result = view.FindNextBoundary(100);
  ASSERT_EQ(NFRKind::hit, result.GetKind());
  EXPECT_DOUBLE_EQ(1, result.GetDistance());
  view.MoveToBoundary(result.GetDistance());
  EXPECT_EQ(Real3(-1, 0, 0), view.CalcNextNormal());
}

TEST_F(BoundaryNormals, coincident_multilevel_exit)
{
  NavData data;
  auto view = data.make_view();
  view.Initialize(unknown_path, {32, 0, 0}, {1, 0, 0});
  auto result = view.FindNextBoundary(100);
  ASSERT_EQ(NFRKind::hit, result.GetKind());
  EXPECT_DOUBLE_EQ(2, result.GetDistance());
  EXPECT_EQ("world", data.next.Top()->GetLogicalVolume()->GetLabel());
  view.MoveToBoundary(result.GetDistance());
  EXPECT_EQ(Real3(1, 0, 0), view.CalcNextNormal());
}

TEST_F(BoundaryNormals, normal_before_relocation)
{
  struct Crossing {
    Real3 position;
    Real3 direction;
    char const *destination;
  } const crossings[] = {
      {{0, -30, 0}, {1, 0, 0}, "deep"},     // A sibling branch deeper than the old state
      {{36, 0, 0}, {-1, 0, 0}, "child"},    // Coincident entry through parent and child
      {{10, 18, 30}, {0, 1, 0}, "b"},       // Rotated sibling
      {{10, 5, 30}, {0, 1, 0}, "envelope"}, // Rotated entry
      {{-27, 0, 0}, {-1, 0, 0}, "world"},   // Concave inner tube exit
      {{0, 0, 90}, {0, 0, 1}, nullptr},     // World exit
  };
  for (auto const &crossing : crossings) {
    NavState current, next;
    auto position = crossing.position;
    BVHNavigator::LocatePointIn(GeoManager::Instance().GetWorld(), position, current, true);
    auto step = BVHNavigator::ComputeStepAndNextVolume(position, crossing.direction, 100, current, next);
    ASSERT_TRUE(next.IsOnBoundary());
    position += step * crossing.direction;
    Real3 normal;
    ASSERT_TRUE(BVHNavigator::ComputeNextNormal(position, current, next, normal));
    BVHNavigator::RelocateToNextVolume(position, crossing.direction, next);
    if (crossing.destination) {
      ASSERT_FALSE(next.IsOutside());
      EXPECT_EQ(crossing.destination, next.Top()->GetLogicalVolume()->GetLabel());
    } else {
      EXPECT_TRUE(next.IsOutside());
    }
    // Retain the normal computed before relocation for boundary processing.
    EXPECT_LT((normal - crossing.direction).Mag(), 1e-12);
  }
}

#ifdef VECGEOM_ENABLE_CUDA
bool CheckBoundaryNormalsOnDevice(cuda::VPlacedVolume const *world);

TEST_F(BoundaryNormals, device_normal_before_relocation)
{
  auto &manager = CudaManager::Instance();
  manager.LoadGeometry(GeoManager::Instance().GetWorld());
  auto world = manager.Synchronize();
  BVHManager::DeviceInit();
  EXPECT_TRUE(CheckBoundaryNormalsOnDevice(world.GetPtr()));
}
#endif

} // namespace test
} // namespace vecgeom
