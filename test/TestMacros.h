//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file TesMacros.h
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/Math.h"
#include "VecGeom/base/Vector3D.h"

#include <gtest/gtest.h>

namespace vecgeom {
class NavFindResult;
namespace test {

//---------------------------------------------------------------------------//
// MACROS
//---------------------------------------------------------------------------//

#define EXPECT_UNIT_MAG_NEAR(actual, tolerance) \
  EXPECT_PRED_FORMAT2(::vecgeom::test::ExpectUnitMagNear, actual, tolerance)
#define EXPECT_POS_NEAR(expected, actual, tolerance) \
  EXPECT_PRED_FORMAT3(::vecgeom::test::ExpectPosNear, expected, actual, tolerance)
#define EXPECT_DIR_NEAR(expected, actual, tolerance) \
  EXPECT_PRED_FORMAT3(::vecgeom::test::ExpectDirNear, expected, actual, tolerance)
#define EXPECT_RESULT_NEAR(expected, actual, tolerance) \
  EXPECT_PRED_FORMAT3(::vecgeom::test::ExpectResultNear, expected, actual, tolerance)

#define EXPECT_POS_EQ(expected, actual) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectPosNear, expected, actual, Precision{0})
#define EXPECT_DIR_EQ(expected, actual) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectDirNear, expected, actual, Precision{0})
#define EXPECT_RESULT_EQ(expected, actual) \
  EXPECT_PRED_FORMAT3(::vecgeom::test::ExpectResultNear, expected, actual, Precision{0})

#define ASSERT_POS_NEAR(expected, actual, tolerance) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectPosNear, expected, actual, tolerance)
#define ASSERT_DIR_NEAR(expected, actual, tolerance) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectDirNear, expected, actual, tolerance)
#define ASSERT_RESULT_NEAR(expected, actual, tolerance) \
  ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectResultNear, expected, actual, tolerance)
#define ASSERT_RESULT_EQ(expected, actual) ASSERT_PRED_FORMAT3(::vecgeom::test::ExpectResultNear, expected, actual, 0)

//! Construct a test name that is disabled when CUDA is disabled
#ifdef VECGEOM_ENABLE_DEVICE
#define TEST_IF_VECGEOM_CUDA(name) name
#else
#define TEST_IF_VECGEOM_CUDA(name) DISABLED_##name
#endif

//---------------------------------------------------------------------------//
// ASSERTION FUNCTIONS
//---------------------------------------------------------------------------//

//! Expect a vector to have unit magnitude
template <typename Type>
::testing::AssertionResult ExpectUnitMagNear(const char *expected_expr, const char *tol_expr,
                                             Vector3D<Type> const &expected, Type tolerance);

/*!
 * Implements EXPECT_DIR_NEAR.
 *
 * The distance between the two directions must be within tolerance (so two tracks moved a unit distance along the two
 directions end up within the neighborhood of the tolerance). Since many direction calculations use 1 - sqrt(x), the
 tolerance may need to be O(sqrt(eps_machine).
 */
template <typename Type>
::testing::AssertionResult ExpectDirNear(const char *expected_expr, const char *actual_expr, const char *tol_expr,
                                         Vector3D<Type> const &expected, Vector3D<Type> const &actual, Type tolerance);

//! Implements EXPECT_POS_NEAR
template <typename Type>
::testing::AssertionResult ExpectPosNear(const char *expected_expr, const char *actual_expr, const char *tol_expr,
                                         Vector3D<Type> const &expected, Vector3D<Type> const &actual, Type tolerance);

//! Implements EXPECT_RESULT_NEAR
::testing::AssertionResult ExpectResultNear(const char *expected_expr, const char *actual_expr, const char *tol_expr,
                                            NavFindResult const &expected, NavFindResult const &actual,
                                            Precision tolerance);

//---------------------------------------------------------------------------//
// TEMPLATE INSTANTIATIONS
//---------------------------------------------------------------------------//

extern template ::testing::AssertionResult ExpectUnitMagNear<double>(const char *, const char *,
                                                                     Vector3D<double> const &, double);
extern template ::testing::AssertionResult ExpectDirNear<double>(const char *, const char *, const char *,
                                                                 Vector3D<double> const &, Vector3D<double> const &,
                                                                 double);
extern template ::testing::AssertionResult ExpectPosNear<double>(const char *, const char *, const char *,
                                                                 Vector3D<double> const &, Vector3D<double> const &,
                                                                 double);

extern template ::testing::AssertionResult ExpectUnitMagNear<float>(const char *, const char *, Vector3D<float> const &,
                                                                    float);
extern template ::testing::AssertionResult ExpectDirNear<float>(const char *, const char *, const char *,
                                                                Vector3D<float> const &, Vector3D<float> const &,
                                                                float);
extern template ::testing::AssertionResult ExpectPosNear<float>(const char *, const char *, const char *,
                                                                Vector3D<float> const &, Vector3D<float> const &,
                                                                float);

//---------------------------------------------------------------------------//
} // namespace test
} // namespace vecgeom
