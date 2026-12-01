// Purpose: Span (VecGeom/base/Span.h) views, conversions and sub-ranges on the host; Vector2D/Vector3D Min/Max lookup.

#include "VecGeom/base/Span.h"
#include "VecGeom/base/Vector2D.h"
#include "VecGeom/base/Vector3D.h"

#include <gtest/gtest.h>

#include <numeric>
#include <type_traits>
#include <vector>

using vecgeom::make_span;
using vecgeom::Span;

TEST(Span, DefaultIsEmpty)
{
  Span<double> s;
  EXPECT_TRUE(s.empty());
  EXPECT_EQ(s.size(), 0u);
  EXPECT_EQ(s.data(), nullptr);
  EXPECT_EQ(s.begin(), s.end());
}

TEST(Span, ViewsContainer)
{
  std::vector<int> v(10);
  std::iota(v.begin(), v.end(), 0);
  auto s = make_span(v);
  static_assert(std::is_same<decltype(s), Span<int>>::value);
  ASSERT_EQ(s.size(), v.size());
  EXPECT_EQ(s.data(), v.data());
  EXPECT_EQ(s.front(), 0);
  EXPECT_EQ(s.back(), 9);
  s[3] = 42; // a view: writes go to the container
  EXPECT_EQ(v[3], 42);
  int sum = 0;
  for (int x : s)
    sum += x;
  EXPECT_EQ(sum, 45 - 3 + 42);
}

TEST(Span, ConstViewAndConversion)
{
  std::vector<double> const v{1., 2., 3.};
  auto s = make_span(v);
  static_assert(std::is_same<decltype(s), Span<const double>>::value);
  std::vector<double> w{4., 5.};
  Span<const double> c = make_span(w); // Span<double> -> Span<const double>
  EXPECT_EQ(c.size(), 2u);
  EXPECT_EQ(c[1], 5.);
  static_assert(!std::is_convertible<Span<const double>, Span<double>>::value, "constness must not be dropped");
  // A mutable view of const elements keeps its element constness
  auto again = make_span(c);
  static_assert(std::is_same<decltype(again), Span<const double>>::value);
  EXPECT_EQ(again.data(), c.data());
}

TEST(Span, SubRanges)
{
  std::vector<int> v(8);
  std::iota(v.begin(), v.end(), 0);
  auto s = make_span(v);
  auto f = s.first(3);
  EXPECT_EQ(f.size(), 3u);
  EXPECT_EQ(f.back(), 2);
  auto l = s.last(2);
  EXPECT_EQ(l.size(), 2u);
  EXPECT_EQ(l.front(), 6);
  auto m = s.subspan(2, 4);
  EXPECT_EQ(m.size(), 4u);
  EXPECT_EQ(m.front(), 2);
  EXPECT_EQ(m.back(), 5);
  auto r = s.subspan(5);
  EXPECT_EQ(r.size(), 3u);
  EXPECT_EQ(r.front(), 5);
  EXPECT_TRUE(s.subspan(8).empty());
}

#ifndef NDEBUG
TEST(Span, InvalidRangesThrowInDebug)
{
  std::vector<int> v(3);
  auto s = make_span(v);
  EXPECT_ANY_THROW((void)s[3]);
  EXPECT_ANY_THROW((void)s.first(4));
  EXPECT_ANY_THROW((void)s.last(4));
  EXPECT_ANY_THROW((void)s.subspan(4));
  EXPECT_ANY_THROW((void)s.subspan(2, std::size_t(-2))); // offset + n wraps around
}
#endif

TEST(Span, Layout)
{
  static_assert(std::is_trivially_copyable<Span<float>>::value);
  static_assert(sizeof(Span<float>) == sizeof(float *) + sizeof(std::size_t));
  SUCCEED();
}

namespace {

using vecCore::math::Max;
using vecCore::math::Min;

/// @brief Calls Min on a vector while VecCore Min is visible.
/// @details This exercises the lookup pattern that exposed the regression:
/// VecCore scalar overloads are imported into namespace-scope ordinary lookup,
/// matching Math.h without using a block-scope declaration that can suppress
/// ADL on some compilers.
template <typename Vector>
Vector MinViaADL(Vector const &lhs, Vector const &rhs)
{
  return Min(lhs, rhs);
}

/// @brief Calls Max on a vector while VecCore Max is visible.
/// @details Same lookup pattern as MinViaADL.
template <typename Vector>
Vector MaxViaADL(Vector const &lhs, Vector const &rhs)
{
  return Max(lhs, rhs);
}

} // namespace

TEST(VecgeomBaseVector, Vector3DMinMaxUseADL)
{
  using Vec3D = vecgeom::Vector3D<double>;

  Vec3D lhs(1., 100., 1.);
  Vec3D rhs(2., 2., 2.);

  EXPECT_TRUE(MinViaADL(lhs, rhs) == Vec3D(1., 2., 1.));
  EXPECT_TRUE(MaxViaADL(lhs, rhs) == Vec3D(2., 100., 2.));
}

TEST(VecgeomBaseVector, Vector2DMinMaxUseADL)
{
  using Vec2D = vecgeom::Vector2D<double>;

  Vec2D lhs(1., 100.);
  Vec2D rhs(2., 2.);

  EXPECT_TRUE(MinViaADL(lhs, rhs) == Vec2D(1., 2.));
  EXPECT_TRUE(MaxViaADL(lhs, rhs) == Vec2D(2., 100.));
}
