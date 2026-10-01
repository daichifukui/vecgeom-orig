//------------------------------- -*- C++ -*- -------------------------------//
// Copyright VecGeom contributors: see top-level LICENSE file for details
// SPDX-License-Identifier: Apache-2.0
//---------------------------------------------------------------------------//
//! \file VecGeom/navigation/NavFindResult.h
//---------------------------------------------------------------------------//
#pragma once

#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Macros.h"
#include "VecGeom/base/Math.h"

#if !VECGEOM_DEVICE_COMPILE
#include <ostream>
#endif

namespace vecgeom {
//---------------------------------------------------------------------------//

/*!
 * Classification of a boundary search result.
 *
 * The \c NavFindResult uses this classification in conjunction with its
 * returned distance (see \c NavFindResult::GetDistance() ) and the expected
 * next actions of the \c NavView (see \c NavView::FindNextBoundary() ).
 *  - \c hit: an intersection with another volume has been found at a
 *    strictly positive distance.
 *  - \c miss: no boundary was found within the search distance
 *  - \c reentrant: an intersection was found at zero (or slightly negative)
 *    distance, indicating the search was performed on a boundary while headed
 *    outward from the current volume.
 *  - \c error: a nontrivial negative distance was encountered to the next
 *    volume, likely indicating a geometry overlap or navigation error.
 */
enum class NavFindResultKind {
  hit,       //!< intersection found
  miss,      //!< no intersection found within specified search distance
  reentrant, //!< on a boundary headed into it: zero distance to cross
  error,     //!< overlap detected
  size_      // (enum size sentinel)
};

#if !VECGEOM_DEVICE_COMPILE
//! Get a string representation of the result
inline char const *ToString(NavFindResultKind k)
{
  // TODO: use corecel::EnumToString
  constexpr auto size                   = static_cast<int>(NavFindResultKind::size_);
  static char const *const values[size] = {"hit", "miss", "reentrant", "error"};
  return values[static_cast<int>(k)];
}

//! Print the result for debugging and testing
inline std::ostream &operator<<(std::ostream &os, NavFindResultKind k) { return (os << ToString(k)); }
#endif

/*!
 * Boundary search result.
 *
 * Returned by \c NavView::FindNextBoundary, this provides an unambiguous
 * interface to the combination of "next distance" and "boundary flag".
 * The distance is \em only meaningful if the result is a
 * \c NavFindResultKind::hit.
 */
class NavFindResult {
public:
  using Kind = NavFindResultKind;
  using Real = ::vecgeom::Precision;

  //! Create a find "missed" find result
  static constexpr VECGEOM_FUNCTION NavFindResult Miss() { return NavFindResult{Kind::miss}; }

  //! Create a find "reentrant" find result
  static constexpr VECGEOM_FUNCTION NavFindResult Reentrant() { return NavFindResult{Kind::reentrant}; }

  //! Create a find "error" find result
  static constexpr VECGEOM_FUNCTION NavFindResult Error() { return NavFindResult{Kind::error}; }

  //! Prohibit default construction
  constexpr VECGEOM_FUNCTION NavFindResult() = delete;

  //! Initialize with \em positive distance to hit
  explicit constexpr VECGEOM_FUNCTION NavFindResult(Real distance) : kind_{Kind::hit}, distance_{distance}
  {
    VECGEOM_ASSERT(distance_ > 0);
  }

  //! Get the category of search result: hit, miss, reentrant, error
  constexpr VECGEOM_FUNCTION Kind GetKind() const { return kind_; }

  //! Get the distance to a hit: can be called only when kind == hit
  constexpr VECGEOM_FUNCTION Real GetDistance() const
  {
    VECGEOM_ASSERT(kind_ == Kind::hit);
    return distance_;
  }

#if !VECGEOM_DEVICE_COMPILE
  //! Print the result for debugging and testing
  friend std::ostream &operator<<(std::ostream &os, NavFindResult const &r)
  {
    os << r.GetKind();
    if (r.GetKind() == Kind::hit) {
      os << '@' << r.GetDistance();
    }
    return os;
  }
#endif

private:
  Kind kind_{};
  Real distance_{};

  //! Private constructor used by static helpers: initialize with a non-hit value
  explicit constexpr VECGEOM_FUNCTION NavFindResult(Kind k) : kind_{k} { VECGEOM_ASSERT(kind_ != Kind::hit); }
};

//---------------------------------------------------------------------------//
} // namespace vecgeom
