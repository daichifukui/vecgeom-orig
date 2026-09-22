// This file is part of VecGeom and is distributed under the
// conditions in the file LICENSE.txt in the top directory.
// For the full list of authors see CONTRIBUTORS.txt and `git log`.

/// Unit tests for NavStateIndex and NavStateTuple

#include "VecGeom/base/Global.h"
#include "VecGeom/navigation/NavStateIndex.h"
#include "VecGeom/navigation/NavStateTuple.h"
#include <type_traits>
#include <gtest/gtest.h>
#include "VecGeom/navigation/NavTuple.h"

namespace vecgeom {

namespace test {
//---------------------------------------------------------------------------//

class NameGenerator {
public:
  template <typename T>
  static constexpr std::string GetName(int)
  {
    if constexpr (std::is_same_v<T, cxx::NavStateIndex>) return "cxx state_index";
    if constexpr (std::is_same_v<T, NavStateTuple>) return "state_tuple";
    if constexpr (std::is_same_v<T, NavIndex_t>) return "index";
    if constexpr (std::is_same_v<T, NavTuple_t>) return "tuple";
  }
};

//---------------------------------------------------------------------------//
template <typename T>
class AllTypeTest : public ::testing::Test {};

using AllStateTypes = ::testing::Types<NavStateIndex, NavStateTuple, NavIndex_t, NavTuple_t>;
TYPED_TEST_SUITE(AllTypeTest, AllStateTypes, NameGenerator);

TYPED_TEST(AllTypeTest, triviality)
{
  EXPECT_TRUE(std::is_standard_layout_v<TypeParam>);
  EXPECT_TRUE(std::is_trivially_constructible_v<TypeParam>);
  EXPECT_TRUE(std::is_trivially_copyable_v<TypeParam>);
  EXPECT_TRUE(std::is_trivially_destructible_v<TypeParam>);
}

//---------------------------------------------------------------------------//
// Opaque indices (index, tuple)

template <typename T>
class OpaqueIndexTypeTest : public ::testing::Test {};

using OpaqueIndexTypes = ::testing::Types<NavIndex_t, NavTuple_t>;
TYPED_TEST_SUITE(OpaqueIndexTypeTest, OpaqueIndexTypes, NameGenerator);

TYPED_TEST(OpaqueIndexTypeTest, construction)
{
  // Must be able to construct implicitly from navindex_t due to use throughout code
  EXPECT_TRUE((std::is_constructible_v<TypeParam, NavIndex_t>));
}

//---------------------------------------------------------------------------//
// Nav states

template <typename T>
class NavStateTypeTest : public ::testing::Test {};

using NavStateTypes = ::testing::Types<cxx::NavStateIndex, NavStateTuple>;
TYPED_TEST_SUITE(NavStateTypeTest, NavStateTypes, NameGenerator);

TYPED_TEST(NavStateTypeTest, construction)
{
  // Must be able to construct implicitly from navindex_t due to use throughout code
  EXPECT_TRUE((std::is_constructible_v<TypeParam, NavIndex_t>));
}

//---------------------------------------------------------------------------//
} // namespace test
} // namespace vecgeom
