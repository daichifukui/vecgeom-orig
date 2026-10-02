//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file navigation/NavViewTest.h
//---------------------------------------------------------------------------//
#include "VecGeom/base/MemSpace.h"
#include "VecGeom/navigation/NavView.h"
#include "TestBase.h"
#include "TestMacros.h" // IWYU pragma: export

namespace vecgeom {
namespace test {
//---------------------------------------------------------------------------//

using NavState = NavView::NavState;
using Real3    = NavView::Real3;
using LvId     = NavView::LogicalVolumeId;
using PvId     = NavView::PlacedVolumeId;

//! Helper to store navigation data locally
struct NavData {
  NavView::NavSetupT setup{GeoManager::Instance().GetWorld()};
  NavState cur;
  NavState next{NavIndex_t{1}}; // Initialize with garbage data
  Real3 pos;
  Real3 dir{0, 0, 0};

  //! Return a view to this data
  auto make_view() & { return NavView{setup, cur, next, pos, dir}; }
};

//! Load the navigation setup for the host or device
template <MemSpace M>
NavParams<M> GetNavSetup(TestBase const &test)
{
  NavParams<M> result;
  if constexpr (M == MemSpace::host) {
    result.world = &test.GetHostWorld();
  } else if constexpr (M == MemSpace::device) {
    result.world = &test.GetDeviceWorld();
  }
  return result;
}

//---------------------------------------------------------------------------//

/*!
 * Look for tests inside {source}/test/navigation/data/{suitename}.gdml .
 *
 * NOTE: GDML name is inferred from test suite via TestBase::GetBasename ,
 * and default units are cm.
 */
class NavViewTest : public GdmlTestBase {
public:
  //! Load the navigation setup for the host or device
  template <MemSpace M>
  NavParams<M> GetNavSetup() const
  {
    return ::vecgeom::test::GetNavSetup<M>(*this);
  }

  std::string GetGdmlDir() const final { return "navigation/data"; };
};

} // namespace test
} // namespace vecgeom
