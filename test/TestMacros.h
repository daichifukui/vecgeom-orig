//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file TesMacros.h
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/Math.h"
#include "VecGeom/base/Vector3D.h"

#include <cmath>
#include <gtest/gtest.h>

namespace vecgeom {
namespace test {

#define EXPECT_UNIT_MAG_NEAR(actual, tolerance) \
  EXPECT_PRED_FORMAT2(::vecgeom::test::ExpectUnitMagNear, actual, tolerance)
#define EXPECT_POS_NEAR(expected, actual, tolerance) \
  EXPECT_PRED_FORMAT3(::vecgeom::test::ExpectPosNear, expected, actual, tolerance)
#define EXPECT_DIR_NEAR(expected, actual, tolerance) \
  EXPECT_PRED_FORMAT3(::vecgeom::test::ExpectDirNear, expected, actual, tolerance)

#define ASSERT_POS_NEAR(expected, actual, tolerance) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectPosNear, expected, actual, tolerance)
#define ASSERT_DIR_NEAR(expected, actual, tolerance) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectDirNear, expected, actual, tolerance)

//---------------------------------------------------------------------------//
//! Functor for comparing values with an absolute precision.
//! TODO: this will be replaced with corecel vector functionality.
template <class RealType>
class SoftNear {
public:
  //!@{
  //! \name Type aliases
  using value_type = RealType;
  //!@}

public:
  // Construct with absolute precision
  explicit constexpr SoftNear(value_type abs) : abs_{abs} {}

  // Construct with default absolute precision
  constexpr SoftNear() : SoftNear{kTolerance} {}

  //! Compare two values (implicitly casting arguments)
  bool operator()(value_type a, value_type b) const { return std::fabs(a - b) < abs_; }

  //! Absolute tolerance
  constexpr value_type abs() const { return abs_; }

private:
  value_type abs_;
};

template <typename Type>
::testing::AssertionResult ExpectUnitMagNear(const char *expected_expr, const char *tol_expr,
                                             Vector3D<Type> const &expected, Type tolerance)
{
  // See celeritas::ArraySoftUnit documentation
  SoftNear is_near_sq{3 * tolerance};
  if (!is_near_sq(expected.Mag2(), 1)) {
    return ::testing::AssertionFailure() << "The magnitude of " << expected_expr << " is not unity by "
                                         << std::fabs(expected.Mag2() - Type(1)) << ", which exceeds " << tol_expr
                                         << ", where\n"
                                         << expected_expr << " evaluates to " << expected << ",\n"
                                         << tol_expr << " evaluates to " << tolerance << ".";
  }

  return ::testing::AssertionSuccess();
}

/*!
 * Implements EXPECT_DIR_NEAR.

 * The distance between the two directions must be within tolerance (so two tracks moved a unit distance along the two
 directions end up within the neighborhood of the tolerance). Since many direction calculations use 1 - sqrt(x), the
 tolerance may need to be O(sqrt(eps_machine).
 */
template <typename Type>
::testing::AssertionResult ExpectDirNear(const char *expected_expr, const char *actual_expr, const char *tol_expr,
                                         Vector3D<Type> const &expected, Vector3D<Type> const &actual, Type tolerance)
{
  if (auto result = ExpectUnitMagNear(expected_expr, tol_expr, expected, tolerance); !result) {
    return result;
  }
  if (auto result = ExpectUnitMagNear(actual_expr, tol_expr, actual, tolerance); !result) {
    return result;
  }

  const Type distance = (expected - actual).Mag();
  if (!SoftNear{tolerance}(distance, 0)) {
    return ::testing::AssertionFailure() << "The distance between unit vectors " << expected_expr << " and "
                                         << actual_expr << " is " << distance
                                         << " (dot product - 1 = " << expected.Dot(actual) - 1 << "), which exceeds "
                                         << tol_expr << ", where\n"
                                         << expected_expr << " evaluates to " << expected << ",\n"
                                         << actual_expr << " evaluates to " << actual << ", and\n"
                                         << tol_expr << " evaluates to " << tolerance << ".";
  }

  return ::testing::AssertionSuccess();
}

//! Implements EXPECT_POS_NEAR
template <typename Type>
::testing::AssertionResult ExpectPosNear(const char *expected_expr, const char *actual_expr, const char *tol_expr,
                                         Vector3D<Type> const &expected, Vector3D<Type> const &actual, Type tolerance)
{
  SoftNear is_near{tolerance};

  const Type distance = (expected - actual).Mag();
  if (!is_near(distance, 0)) {
    return ::testing::AssertionFailure() << "The distance between " << expected_expr << " and " << actual_expr << " is "
                                         << distance << ", which exceeds " << tol_expr << ", where\n"
                                         << expected_expr << " evaluates to " << expected << ",\n"
                                         << actual_expr << " evaluates to " << actual << ", and\n"
                                         << tol_expr << " evaluates to " << tolerance << ".";
  }

  return ::testing::AssertionSuccess();
}

//---------------------------------------------------------------------------//
} // namespace test
} // namespace vecgeom
