//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file navigation/NavView.FourLevels.test.cpp
//---------------------------------------------------------------------------//
#include "VecGeom/navigation/NavView.h"
#include "NavViewTest.h"
#include "TestMacros.h"
#include "VecGeom/navigation/NavFindResult.h"

#include <gtest/gtest.h>

namespace vecgeom {
namespace test {
//---------------------------------------------------------------------------//
// TwoBoxes
//---------------------------------------------------------------------------//

/*!
 * Test harness for navigation with transformed children.
 *
 * The image at test/navigation/data/FourLevels.png is a slice at z=10 cm (or z=-10).
 */
class FourLevels : public NavViewTest {
protected:
  UnitLength GetUnitLength() const final { return UnitLength::cm; }

  void SetUp() override
  {
    NavViewTest::SetUp();
    data_.setup = this->GetNavSetup<MemSpace::host>();
  }

protected:
  NavData data_;
  static constexpr Precision tolerance{1e-12};
};

TEST_F(FourLevels, InitFromRelocation)
{
  auto view   = data_.make_view();
  auto PathAt = [&](Real3 const &pos) {
    view.Initialize(unknown_path, pos, {0, 0, 1});
    return this->PathStr(view);
  };
  EXPECT_EQ("/World_PV/env1/Shape1_PV/Shape2_PV", PathAt({10, 10, 10}));
  EXPECT_EQ("/", PathAt({1000, -10000, 0}));
  EXPECT_EQ("/World_PV/env5/Shape1_PV", PathAt({-10, -10, 4.5}));
  EXPECT_EQ("/World_PV", PathAt({0, 0, 0}));
  EXPECT_EQ("/World_PV", PathAt({1, 2, 5}));
  EXPECT_EQ("/World_PV/env8", PathAt({-3, -7.5, -4.5}));
}

TEST_F(FourLevels, TrackRightward)
{
  // Initialize
  auto view = data_.make_view();
  view.Initialize(unknown_path, {0, -10, 10.0}, {1, 0, 0});
  EXPECT_EQ("/World_PV", this->PathStr(view));

  auto nfr = view.FindNextBoundary(10);
  ASSERT_RESULT_NEAR(NavFindResult{3}, nfr, tolerance);
  view.MoveToBoundary(nfr.GetDistance());
  EXPECT_TRUE(view.IsOnBoundary());
  view.CrossBoundary();
  EXPECT_EQ("/World_PV/env3", this->PathStr(view));

  nfr = view.FindNextBoundary(3);
  ASSERT_RESULT_NEAR(NavFindResult{1}, nfr, tolerance);
  view.MoveToBoundary(nfr.GetDistance());
  EXPECT_TRUE(view.IsOnBoundary());
  view.CrossBoundary();
  EXPECT_EQ("/World_PV/env3/Shape1_PV", this->PathStr(view));

  // Move halfway
  nfr = view.FindNextBoundary(1.0);
  EXPECT_RESULT_EQ(NavFindResult::Miss(), nfr);
  view.MoveInternal(0.5);
  EXPECT_NEAR(0.5, view.FindSafety(1.5), tolerance);

  // Move to boundary, backscatter, cross
  nfr = view.FindNextBoundary(1.0);
  ASSERT_RESULT_NEAR(NavFindResult(0.5), nfr, tolerance);
  view.MoveToBoundary(nfr.GetDistance());
  EXPECT_POS_NEAR(Real3(5, -10, 10), view.GetPosition(), tolerance);
  view.ChangeDirection(Real3(-1, 0, 0));
  view.CrossBoundary();
  EXPECT_EQ("/World_PV/env3/Shape1_PV/Shape2_PV", this->PathStr(view));

  // Check backscatter into parent volume
  nfr = view.FindNextBoundary(1.0);
  EXPECT_RESULT_EQ(NavFindResult::Reentrant(), nfr);
  view.CrossBoundary();
  EXPECT_EQ("/World_PV/env3/Shape1_PV", this->PathStr(view));
}

} // namespace test
} // namespace vecgeom
