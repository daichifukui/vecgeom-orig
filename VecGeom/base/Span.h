/// \file Span.h
/// \brief Non-owning view of a contiguous array, used on host and device.

#ifndef VECGEOM_BASE_SPAN_H_
#define VECGEOM_BASE_SPAN_H_

#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Global.h"

#include <cstddef>
#include <type_traits>

namespace vecgeom {

/**
 * @brief Pointer and size of a contiguous array; never allocates or frees.
 * @details Runtime geometry structs hold their arrays as spans: on the host the span views storage owned next to
 * it (a host-only std::vector), and in a device image it views the copied elements. Trivially copyable, so the
 * image builder only rewrites its pointer. Element access is bounds-checked on the host in debug builds only.
 */
template <typename T>
class Span {
public:
  using element_type   = T;
  using value_type     = std::remove_cv_t<T>;
  using size_type      = std::size_t;
  using iterator       = T *;
  using const_iterator = T const *;

  Span() = default;

  VECCORE_ATT_HOST_DEVICE
  constexpr Span(T *data, size_type size) : fData(data), fSize(size) {}

  /// Span<U> converts to Span<const U> (and between other compatible element types)
  template <typename U, std::enable_if_t<std::is_convertible<U (*)[], T (*)[]>::value, int> = 0>
  VECCORE_ATT_HOST_DEVICE constexpr Span(Span<U> const &other) : fData(other.data()), fSize(other.size())
  {
  }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr T *data() const { return fData; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr size_type size() const { return fSize; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr bool empty() const { return fSize == 0; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr iterator begin() const { return fData; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr iterator end() const { return fData + fSize; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr const_iterator cbegin() const { return fData; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  constexpr const_iterator cend() const { return fData + fSize; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T &operator[](size_type i) const
  {
#if !VECGEOM_DEVICE_COMPILE
    VECGEOM_ASSERT(i < fSize); // unchecked on the device: navigation loops index spans
#endif
    return fData[i];
  }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T &front() const { return (*this)[0]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T &back() const { return (*this)[fSize - 1]; }

  /// First n elements
  VECCORE_ATT_HOST_DEVICE
  Span first(size_type n) const
  {
    VECGEOM_ASSERT(n <= fSize);
    return {fData, n};
  }

  /// Last n elements
  VECCORE_ATT_HOST_DEVICE
  Span last(size_type n) const
  {
    VECGEOM_ASSERT(n <= fSize);
    return {fData + fSize - n, n};
  }

  /// n elements from offset; all remaining elements if n is not given
  VECCORE_ATT_HOST_DEVICE
  Span subspan(size_type offset, size_type n = size_type(-1)) const
  {
    VECGEOM_ASSERT(offset <= fSize);
    if (n == size_type(-1)) n = fSize - offset;
    VECGEOM_ASSERT(n <= fSize - offset);
    return {fData + offset, n};
  }

private:
  T *fData{nullptr};
  size_type fSize{0};
};

/// View of a container with data() and size(), such as std::vector; the element type follows data(), so const
/// containers and views of const elements give spans of const elements
template <class Container>
auto make_span(Container &c) -> Span<std::remove_pointer_t<decltype(c.data())>>
{
  return {c.data(), c.size()};
}

static_assert(std::is_trivially_copyable<Span<double>>::value, "Span must be trivially copyable");
static_assert(sizeof(Span<double>) == sizeof(double *) + sizeof(std::size_t), "Span is a pointer and a size");

} // namespace vecgeom

#endif // VECGEOM_BASE_SPAN_H_
