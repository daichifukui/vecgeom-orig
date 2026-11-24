/// \file DeviceImage.h
/// \brief Host-side builder of a memory image of geometry data for a target address space.

#ifndef VECGEOM_MANAGEMENT_DEVICEIMAGE_H_
#define VECGEOM_MANAGEMENT_DEVICEIMAGE_H_

#include "VecGeom/base/AOS3D.h"
#include "VecGeom/base/Array.h"
#include "VecGeom/base/SOA3D.h"
#include "VecGeom/base/Span.h"
#include "VecGeom/base/Vector.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace vecgeom {

/// True for types with a `template <class V> void Visit(V &) const` member
/// True for the containers a device image turns into views
template <class T>
struct IsImageContainer : std::false_type {};
template <class T>
struct IsImageContainer<Vector<T>> : std::true_type {};
template <class T>
struct IsImageContainer<Array<T>> : std::true_type {};
template <class T>
struct IsImageContainer<Span<T>> : std::true_type {};
template <class T>
struct IsImageContainer<SOA3D<T>> : std::true_type {};
template <class T>
struct IsImageContainer<AOS3D<T>> : std::true_type {};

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
 *  - `v(container)` for a `Span`, `Vector`, `Array`, `SOA3D` or `AOS3D` member: its elements are written into the
 *    image and the copy becomes a non-owning view of them;
 *  - `v(member)` for a member struct with its own `Visit`: patched in place;
 *  - `v(pointer)` for a pointer to another geometry object: replaced by the translated address;
 *  - `v.Owned(pointer)`, `v.Owned(pointer, n)`, `v.Owned(vector or span of pointers)` for data the object owns:
 *    the pointees are written into the image;
 *  - `v.HostOnly(pointer)` for a pointer the target does not use: cleared; `v.HostOnly(object)` for a member
 *    object the target does not use: written default-constructed.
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
  void *Address(std::size_t offset) const
  {
    // Integer arithmetic: the base is null while sizing
    return reinterpret_cast<void *>(reinterpret_cast<std::uintptr_t>(fBase) + offset);
  }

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
    if constexpr (std::is_trivially_copyable<T>::value && !std::is_pointer<T>::value && !HasVisit<T>::value &&
                  !IsImageContainer<T>::value) {
      if (n) std::memcpy(fBytes.data() + at, static_cast<void const *>(data), n * sizeof(T));
    } else {
      for (std::size_t i = 0; i < n; ++i)
        Place(data[i], at + i * sizeof(T), translate);
    }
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
  void operator()(Span<T> const &member)
  {
    std::size_t const array = fImage.WriteArray(member.data(), member.size(), fTranslate);
    new (Slot(member)) Span<T>(static_cast<T *>(fImage.Address(array)), member.size());
  }

  template <class T>
  void operator()(Array<T> const &member)
  {
    std::size_t const n     = member.size();
    std::size_t const array = fImage.WriteArray(n ? member.cbegin() : nullptr, n, fTranslate);
    new (Slot(member)) Array<T>(static_cast<T *>(fImage.Address(array)), n);
  }

  template <class T>
  void operator()(SOA3D<T> const &member)
  {
    std::size_t const n = member.size();
    std::size_t const x = fImage.WriteArray(member.x(), n, fTranslate);
    std::size_t const y = fImage.WriteArray(member.y(), n, fTranslate);
    std::size_t const z = fImage.WriteArray(member.z(), n, fTranslate);
    new (Slot(member)) SOA3D<T>(static_cast<T *>(fImage.Address(x)), static_cast<T *>(fImage.Address(y)),
                                static_cast<T *>(fImage.Address(z)), n);
  }

  template <class T>
  void operator()(AOS3D<T> const &member)
  {
    std::size_t const n     = member.size();
    std::size_t const array = fImage.WriteArray(member.content(), n, fTranslate);
    new (Slot(member)) AOS3D<T>(static_cast<Vector3D<T> *>(fImage.Address(array)), n);
  }

  template <class T, std::enable_if_t<HasVisit<T>::value, int> = 0>
  void operator()(T const &member)
  {
    Patcher nested(fImage, fAt + (reinterpret_cast<char const *>(&member) - fObj),
                   reinterpret_cast<char const *>(&member), fTranslate);
    member.Visit(nested);
  }

  template <class T>
  void operator()(T const *const &member)
  {
    Store(member, fTranslate(member));
  }

  template <class T>
  void Owned(T *const &member)
  {
    Store(member, member ? fImage.Address(fImage.Write(*member, fTranslate)) : nullptr);
  }

  template <class T>
  void Owned(T *const &member, std::size_t n)
  {
    Store(member, member ? fImage.Address(fImage.WriteArray(member, n, fTranslate)) : nullptr);
  }

  template <class T>
  void Owned(Vector<T *> const &member)
  {
    std::vector<void *> targets;
    for (T *pointee : member)
      targets.push_back(pointee ? fImage.Address(fImage.Write(*pointee, fTranslate)) : nullptr);
    std::size_t const array = fImage.Allocate(targets.size() * sizeof(void *), alignof(T *));
    std::memcpy(fImage.fBytes.data() + array, targets.data(), targets.size() * sizeof(void *));
    new (Slot(member)) Vector<T *>(static_cast<T **>(fImage.Address(array)), member.size());
  }

  template <class T>
  void Owned(Span<T *> const &member)
  {
    std::vector<void *> targets;
    for (T *pointee : member)
      targets.push_back(pointee ? fImage.Address(fImage.Write(*pointee, fTranslate)) : nullptr);
    std::size_t const array = fImage.Allocate(targets.size() * sizeof(void *), alignof(T *));
    if (!targets.empty()) std::memcpy(fImage.fBytes.data() + array, targets.data(), targets.size() * sizeof(void *));
    new (Slot(member)) Span<T *>(static_cast<T **>(fImage.Address(array)), member.size());
  }

  template <class T>
  void HostOnly(T *const &member)
  {
    Store(member, nullptr);
  }

  /// Host-only member object (as an export cache): written default-constructed
  template <class T, std::enable_if_t<!std::is_pointer<T>::value, int> = 0>
  void HostOnly(T const &member)
  {
    new (Slot(member)) T();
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
  } else if constexpr (IsImageContainer<T>::value) {
    // A container element (as in Vector<Vector<T>>): written as a view of its own image array
    Patcher<Translate> patcher(*this, at, reinterpret_cast<char const *>(&obj), translate);
    patcher(obj);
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
