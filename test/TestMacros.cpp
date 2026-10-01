//------------------------------- -*- C++ -*- -------------------------------//
// Copyright G4VG contributors: see top-level COPYRIGHT file for details
// SPDX-License-Identifier: (Apache-2.0 OR MIT)
//---------------------------------------------------------------------------//
//! \file TestMacros.cpp
//---------------------------------------------------------------------------//
#include "TestMacros.h"

#include "VecGeom/base/Math.h"
#include "VecGeom/navigation/NavFindResult.h"

namespace vecgeom {
namespace test {
namespace {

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
  bool operator()(value_type a, value_type b) const { return std::fabs(a - b) <= abs_; }

  //! Absolute tolerance
  constexpr value_type abs() const { return abs_; }

private:
  value_type abs_;
};
} // namespace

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

::testing::AssertionResult ExpectResultNear(const char *expected_expr, const char *actual_expr, const char *tol_expr,
                                            NavFindResult const &expected, NavFindResult const &actual,
                                            Precision tolerance)
{
  if (actual.GetKind() != expected.GetKind()) {
    return ::testing::AssertionFailure() << actual_expr << " has kind " << actual.GetKind() << ", expected "
                                         << expected.GetKind() << ", where\n"
                                         << expected_expr << " evaluates to " << expected << ",\n"
                                         << actual_expr << " evaluates to " << actual << ".";
  }
  SoftNear is_near{tolerance};
  if (expected.GetKind() == NavFindResultKind::hit && !is_near(expected.GetDistance(), actual.GetDistance())) {
    return ::testing::AssertionFailure() << actual_expr << " has distance " << actual.GetDistance()
                                         << ", which differs from " << expected_expr << " by "
                                         << std::fabs(actual.GetDistance() - expected.GetDistance()) << ", exceeding "
                                         << tol_expr << ", where\n"
                                         << expected_expr << " evaluates to " << expected << ",\n"
                                         << actual_expr << " evaluates to " << actual << ",\n"
                                         << tol_expr << " evaluates to " << tolerance << ".";
  }

  return ::testing::AssertionSuccess();
}

//---------------------------------------------------------------------------//
// Explicit instantiations
//---------------------------------------------------------------------------//

template ::testing::AssertionResult ExpectUnitMagNear<double>(const char *, const char *, Vector3D<double> const &,
                                                              double);
template ::testing::AssertionResult ExpectDirNear<double>(const char *, const char *, const char *,
                                                          Vector3D<double> const &, Vector3D<double> const &, double);
template ::testing::AssertionResult ExpectPosNear<double>(const char *, const char *, const char *,
                                                          Vector3D<double> const &, Vector3D<double> const &, double);

template ::testing::AssertionResult ExpectUnitMagNear<float>(const char *, const char *, Vector3D<float> const &,
                                                             float);
template ::testing::AssertionResult ExpectDirNear<float>(const char *, const char *, const char *,
                                                         Vector3D<float> const &, Vector3D<float> const &, float);
template ::testing::AssertionResult ExpectPosNear<float>(const char *, const char *, const char *,
                                                         Vector3D<float> const &, Vector3D<float> const &, float);

} // namespace test
} // namespace vecgeom
