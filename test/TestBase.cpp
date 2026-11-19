//------------------------------- -*- C++ -*- -------------------------------//
// Copyright G4VG contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file TestBase.cpp
//---------------------------------------------------------------------------//
#include "TestBase.h"
#include <fstream>
#include <sstream>

#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/management/Logger.h"
#include "VecGeom/navigation/NavView.h"
#include "VecGeom/base/Assert.h"
#include "vg_test_config.h"

#ifdef VECGEOM_GDML
#include "Frontend.h"
#endif
#ifdef VECGEOM_ENABLE_DEVICE
#include "VecGeom/management/DeviceManager.h"
#endif

#ifdef VECGEOM_ENABLE_DEVICE
#define VG_CUDA_CALL(CODE) CODE
#else
#define VG_CUDA_CALL(CODE) VECGEOM_UNREACHABLE
#endif

namespace vecgeom {
namespace test {
//---------------------------------------------------------------------------//
// TestBase
//---------------------------------------------------------------------------//

/*!
 * Load Vecgeom geometry during setup.
 */
void TestBase::SetUp()
{
  auto &geo_manager = GeoManager::Instance();

  // Guard against loading multiple geometry in the same run
  static std::string loaded_basename{};
  std::string this_basename = this->GetBasename();

  if (this_basename == loaded_basename) {
    // The loaded file matches the current one; exit early
    return;
  } else if (!loaded_basename.empty()) {
    VECGEOM_LOG(info) << "Clearing geo manager due to geometry name change";
    geo_manager.Clear();
    loaded_basename.clear();
#ifdef VECGEOM_ENABLE_DEVICE
    DeviceManager::Instance().Clear();
#endif
  }

  // Set the basename to a temporary value in case something goes wrong
  loaded_basename = "<FAILURE>";

  // Save world volume
  this->LoadWorld();
  ASSERT_TRUE(geo_manager.GetWorld() != nullptr) << "Failed to create world volume";

  // Set up tracking
  this->SetUpVolumeTracking();

  // Save the basename
  if (!this->HasFatalFailure()) {
    // Everything loaded successfully
    loaded_basename = this_basename;
  }
}

//! Use the GoogleTest harness to set a base name for geometry
std::string TestBase::GetBasename() const
{
  auto *ut = ::testing::UnitTest::GetInstance();
  VECGEOM_ASSERT(ut);
  auto *test = ut->current_test_info();
  VECGEOM_VALIDATE(test, << "cannot get default GDML filename when run outside test");
  return test->test_suite_name();
}

//! Set up VecGeom internals after loading
void TestBase::SetUpVolumeTracking()
{
  using ABBoxManager_t = ABBoxManager<Precision>;
  using BVHManager_t   = BVHManager;

  ABBoxManager_t::Instance().InitABBoxesForCompleteGeometry();
  BVHManager_t::Init();
}

//! Get the "top" logical volume from a navigation view
std::string TestBase::LvStr(NavView const &nav) const
{
  if (nav.IsOutside()) {
    return "[OUTSIDE]";
  }
  auto &geo_manager = vecgeom::GeoManager::Instance();
  auto lv_id        = nav.GetLogicalVolumeId();
  if (lv_id >= geo_manager.NumLogicalVolumes()) {
    return "[INVALID]";
  }
  auto *lv = geo_manager.GetLogicalVolume(lv_id);
  if (!lv) {
    return "[NULL]";
  }
  return lv->GetLabel();
}

//! Get a slash-joined path string from a nav view's state
std::string TestBase::PathStr(NavView const &nav) const
{
  if (nav.IsOutside()) return "/";

  // Create temporary state based on opaque path
  NavView::NavState state{nav.GetOpaquePath()};

  std::ostringstream ss;
  for (int lev = 0, end_lev = state.GetLevel() + 1; lev < end_lev; ++lev) {
    ss << '/';
    auto *pv = state.At(lev);
    if (pv) {
      ss << pv->GetLabel();
    } else {
      ss << "[NULL]";
    }
  }
  return std::move(ss).str();
}

VPlacedVolume const &TestBase::GetHostWorld() const
{
  auto const *world = GeoManager::Instance().GetWorld();
  VECGEOM_VALIDATE(world, << "world was not loaded");
  return *world;
}

VPlacedVolumeT<MemSpace::device> const &TestBase::GetDeviceWorld() const
{
#ifdef VECGEOM_ENABLE_DEVICE
  auto &manager   = DeviceManager::Instance();
  auto *world_gpu = manager.world_gpu();
  if (world_gpu) {
    VECGEOM_LOG(debug) << "Reusing GPU geometry";
    return *world_gpu;
  }

  // Set up CUDA
  DeviceSyncOptions options;
  options.fBVH = true;
  manager.LoadGeometry(&this->GetHostWorld());
  world_gpu = manager.Synchronize(options);
  VECGEOM_VALIDATE(world_gpu, << "failed to synchronize world");
  return *world_gpu;
#else
  VECGEOM_NOT_CONFIGURED("CUDA");
#endif
}

//---------------------------------------------------------------------------//
// CustomTestBase
//---------------------------------------------------------------------------//

//! Dispatch to the custom test's load function
void CustomTestBase::LoadWorld()
{
  auto &geo_manager = GeoManager::Instance();
  VECGEOM_VALIDATE(geo_manager.GetWorld() == nullptr, << "currently, world can be only loaded once per execution");

  auto *world = this->MakeWorld();
  ASSERT_TRUE(world) << "Custom test did not create world volume";

  // Set world in VecGeom manager
  geo_manager.RegisterPlacedVolume(world);
  geo_manager.SetWorldAndClose(world);
}

//---------------------------------------------------------------------------//
// GdmlTestBase
//---------------------------------------------------------------------------//

void GdmlTestBase::LoadWorld()
{
  // Construct absolute path to GDML input
  std::string filename = vecgeom_source_dir;
  filename += "/test/";
  filename += this->GetGdmlDir();
  filename += '/';
  filename += this->GetBasename();
  filename += ".gdml";

  {
    std::ifstream file{filename};
    ASSERT_TRUE(file) << "GDML file expected at '" << filename << "' is not readable";
  }

  auto unit_system = this->GetUnitLength();
  auto mm_value    = (unit_system == UnitLength::mm ? 1.0 : unit_system == UnitLength::cm ? 0.1 : 0.0);

  VECGEOM_LOG(info) << "Loading GDML at " << filename;
#ifdef VECGEOM_GDML
  vgdml::Frontend::Load(filename,
                        /* validate_xml_schema = */ false,
                        /* mm_unit = */ mm_value,
                        /* verbose = */ false);
#else
  FAIL() << "VGDML is not enabled: cannot run test";
  (void)sizeof(mm_value);
#endif
}

//---------------------------------------------------------------------------//
} // namespace test
} // namespace vecgeom
