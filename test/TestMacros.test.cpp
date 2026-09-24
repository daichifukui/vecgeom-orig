//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file TestMacros.test.cpp
//---------------------------------------------------------------------------//
#include "TestMacros.h"

#include <limits>

#include <gtest/gtest-spi.h> // meta-testing
#include <gtest/gtest.h>

namespace vecgeom {
namespace test {

template <typename Type>
class TestMacrosTest : public ::testing::Test {
protected:
  using value_type = Type;

  //! Much finer tolerance then vecgeom's kTolerance
  static constexpr Type tolerance() { return 100 * std::numeric_limits<Type>::epsilon(); }
};

using FloatingPointTypes = ::testing::Types<float, double>;
TYPED_TEST_SUITE(TestMacrosTest, FloatingPointTypes);

TYPED_TEST(TestMacrosTest, expect_pos_near)
{
  using Real_t = typename TestFixture::value_type;
  using Vec_t  = Vector3D<Real_t>;

  Real_t const tol = TestFixture::tolerance();

  // Identical points
  EXPECT_POS_NEAR((Vec_t{1, 2, 3}), (Vec_t{1, 2, 3}), tol);

  // Points within tolerance
  EXPECT_POS_NEAR((Vec_t{0, 0, 0}), (Vec_t{tol / 10, 0, 0}), tol);

  // Points outside tolerance should fail
  EXPECT_NONFATAL_FAILURE(EXPECT_POS_NEAR((Vec_t{0, 0, 0}), (Vec_t{10 * tol, 0, 0}), tol), "exceeds");
}

TYPED_TEST(TestMacrosTest, expect_dir_near)
{
  using Real_t = typename TestFixture::value_type;
  using Vec_t  = Vector3D<Real_t>;

  Real_t const tol = TestFixture::tolerance();
  Vec_t const unperturbed{1, 0, 0};

  // Identical unit vectors
  EXPECT_DIR_NEAR(unperturbed, unperturbed, tol);

  // Slightly perturbed but still unit vectors within tolerance
  // (since eps is smaller than sqrt(e_mach), 1 - sqrt(eps) == 1 exactly
  Real_t const eps = tol / 10;
  Vec_t const perturbed{1, eps, 0};
  EXPECT_DIR_NEAR((Vec_t{1, 0, 0}), perturbed, tol);

  // Non-unit vector should fail the magnitude check
  EXPECT_NONFATAL_FAILURE(EXPECT_DIR_NEAR((Vec_t{1, 0, 0}), (Vec_t{2, 0, 0}), tol), "not unity");
  EXPECT_NONFATAL_FAILURE(EXPECT_DIR_NEAR((Vec_t{2, 0, 0}), (Vec_t{1, 0, 0}), tol), "not unity");

  // Opposite unit vectors should fail the distance check
  EXPECT_NONFATAL_FAILURE(EXPECT_DIR_NEAR((Vec_t{1, 0, 0}), (Vec_t{-1, 0, 0}), tol), "exceeds");
}

//! Edge cases with NaN and infinite components for both macros.
TYPED_TEST(TestMacrosTest, edge_cases_nan_inf)
{
  using Real_t = typename TestFixture::value_type;
  using Vec_t  = Vector3D<Real_t>;

  Real_t const tol = TestFixture::tolerance();
  Real_t const nan = std::numeric_limits<Real_t>::quiet_NaN();
  Real_t const inf = std::numeric_limits<Real_t>::infinity();

  // NaN in expected/actual position should never compare as near
  EXPECT_NONFATAL_FAILURE(EXPECT_POS_NEAR((Vec_t{nan, 0, 0}), (Vec_t{0, 0, 0}), tol), "exceeds");
  EXPECT_NONFATAL_FAILURE(EXPECT_POS_NEAR((Vec_t{0, 0, 0}), (Vec_t{nan, 0, 0}), tol), "exceeds");

  // Infinite position components never compare as near to finite ones
  EXPECT_NONFATAL_FAILURE(EXPECT_POS_NEAR((Vec_t{inf, 0, 0}), (Vec_t{0, 0, 0}), tol), "exceeds");

  // Two identical infinities produce a NaN distance, which fails the near check
  EXPECT_NONFATAL_FAILURE(EXPECT_POS_NEAR((Vec_t{inf, 0, 0}), (Vec_t{inf, 0, 0}), tol), "exceeds");

  // NaN direction components fail the unit-magnitude check
  EXPECT_NONFATAL_FAILURE(EXPECT_DIR_NEAR((Vec_t{nan, 0, 0}), (Vec_t{1, 0, 0}), tol), "not unity");
  EXPECT_NONFATAL_FAILURE(EXPECT_DIR_NEAR((Vec_t{1, 0, 0}), (Vec_t{nan, 0, 0}), tol), "not unity");

  // Infinite direction components fail the unit-magnitude check
  EXPECT_NONFATAL_FAILURE(EXPECT_DIR_NEAR((Vec_t{inf, 0, 0}), (Vec_t{1, 0, 0}), tol), "not unity");
}

} // namespace test
} // namespace vecgeom
