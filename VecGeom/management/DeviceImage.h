/// \file DeviceImage.h
/// \brief Host-side builder of a memory image of geometry data for a target address space.

#ifndef VECGEOM_MANAGEMENT_DEVICEIMAGE_H_
#define VECGEOM_MANAGEMENT_DEVICEIMAGE_H_

#include "VecGeom/base/Vector.h"

#include <cstddef>
#include <cstring>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace vecgeom {

/// True for types with a `template <class V> void Visit(V &) const` member
template <class T, class = void>
struct HasVisit : std::false_type {};
template <class T>
struct HasVisit<T, std::void_t<decltype(std::declval<T const &>().Visit(std::declval<int &>()))>> : std::true_type {};

/**
 * @brief Memory image of geometry data, built on the host at its final target addresses.
 *
 * Objects are appended at offsets from the image start, and pointers stored in the image are target
 * addresses (`base` + offset), so the image is copied to the target as is. An object is copied byte-wise;
 * the `Visit` member of its type lists the members the copy must rewrite:
 *  - `v(vector)` for a `Vector` member: its elements are written into the image and the copy becomes a
 *    non-owning view of them;
 *  - `v(pointer)` for a pointer to another geometry object: replaced by the translated address;
 *  - `v.HostOnly(pointer)` for a pointer the target does not use: cleared.
 * All other members must be trivially copyable. Types without `Visit` must be trivially copyable; arrays
 * of pointers (as in `Vector<T const *>`) hold geometry objects and are translated element-wise.
 */
class DeviceImage {
public:
  /// @param base Target address of the image start; null when only sizing the image.
  explicit DeviceImage(void *base) : fBase(static_cast<char *>(base)) {}

  std::size_t Size() const { return fBytes.size(); }
  char const *Bytes() const { return fBytes.data(); }

  /// Target address of an image offset
  void *Address(std::size_t offset) const { return fBase + offset; }

  /// Append zeroed space and return its offset
  std::size_t Allocate(std::size_t size, std::size_t align)
  {
    std::size_t const at = (fBytes.size() + align - 1) / align * align;
    fBytes.resize(at + size);
    return at;
  }

  /// Construct a T in the image from target-space arguments and return its offset
  template <class T, class... Args>
  std::size_t Emplace(Args &&...args)
  {
    std::size_t const at = Allocate(sizeof(T), alignof(T));
    new (fBytes.data() + at) T(std::forward<Args>(args)...);
    return at;
  }

  /// Copy an object, rewrite the members listed by its Visit and return its offset
  /// @param translate Maps the host address of a geometry object to its target address.
  template <class T, class Translate>
  std::size_t Write(T const &obj, Translate const &translate)
  {
    std::size_t const at = Allocate(sizeof(T), alignof(T));
    Place(obj, at, translate);
    return at;
  }

  /// Copy an array of objects as Write does and return its offset
  template <class T, class Translate>
  std::size_t WriteArray(T const *data, std::size_t n, Translate const &translate)
  {
    std::size_t const at = Allocate(n * sizeof(T), alignof(T));
    for (std::size_t i = 0; i < n; ++i)
      Place(data[i], at + i * sizeof(T), translate);
    return at;
  }

private:
  template <class Translate>
  class Patcher;

  template <class T, class Translate>
  void Place(T const &obj, std::size_t at, Translate const &translate);

  std::vector<char> fBytes;
  char *fBase;
};

/// Visitor rewriting the members of one object copied into the image
template <class Translate>
class DeviceImage::Patcher {
public:
  Patcher(DeviceImage &image, std::size_t at, char const *obj, Translate const &translate)
      : fImage(image), fAt(at), fObj(obj), fTranslate(translate)
  {
  }

  template <class T>
  void operator()(Vector<T> const &member)
  {
    std::size_t const array = fImage.WriteArray(member.begin(), member.size(), fTranslate);
    new (Slot(member)) Vector<T>(static_cast<T *>(fImage.Address(array)), member.size());
  }

  template <class T>
  void operator()(T const *const &member)
  {
    Store(member, fTranslate(member));
  }

  template <class T>
  void HostOnly(T *const &member)
  {
    Store(member, nullptr);
  }

private:
  // Image bytes of a member; recomputed on each use since writing arrays may move the image
  template <class M>
  char *Slot(M const &member) const
  {
    return fImage.fBytes.data() + fAt + (reinterpret_cast<char const *>(&member) - fObj);
  }

  template <class M>
  void Store(M const &member, void *value)
  {
    static_assert(sizeof(M) == sizeof(void *), "pointer member expected");
    std::memcpy(Slot(member), &value, sizeof(void *));
  }

  DeviceImage &fImage;
  std::size_t fAt;
  char const *fObj;
  Translate const &fTranslate;
};

template <class T, class Translate>
void DeviceImage::Place(T const &obj, std::size_t at, Translate const &translate)
{
  if constexpr (std::is_pointer<T>::value) {
    void *const target = translate(obj);
    std::memcpy(fBytes.data() + at, &target, sizeof(void *));
  } else {
    static_assert(HasVisit<T>::value || std::is_trivially_copyable<T>::value,
                  "types with pointer or container members need Visit");
    std::memcpy(fBytes.data() + at, static_cast<void const *>(&obj), sizeof(T));
    if constexpr (HasVisit<T>::value) {
      Patcher<Translate> patcher(*this, at, reinterpret_cast<char const *>(&obj), translate);
      obj.Visit(patcher);
    }
  }
}

} // namespace vecgeom

#endif // VECGEOM_MANAGEMENT_DEVICEIMAGE_H_
