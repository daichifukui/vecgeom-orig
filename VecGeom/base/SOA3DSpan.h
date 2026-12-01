/// \file SOA3DSpan.h
/// \brief Non-owning structure-of-arrays view of 3D vectors, used on host and device.
#ifndef VECGEOM_BASE_SOA3DSPAN_H_
#define VECGEOM_BASE_SOA3DSPAN_H_

#include "VecGeom/base/Span.h"
#include "VecGeom/base/Vector3D.h"

namespace vecgeom {

/**
 * @brief Three spans over the x, y and z arrays of 3D vectors; never allocates or frees.
 * @details The view counterpart of SOA3D for data structs: trivially copyable, so a struct holding it can be
 * embedded by value in a shell and copied into a device image (Visit lists the three spans). On the host it views
 * an SOA3D owned by the struct's store; the arrays behind x(), y(), z() may extend past size().
 */
template <typename T>
class SOA3DSpan {
public:
  SOA3DSpan() = default;

  VECCORE_ATT_HOST_DEVICE
  SOA3DSpan(T *x, T *y, T *z, std::size_t size) : fX(x, size), fY(y, size), fZ(z, size) {}

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  std::size_t size() const { return fX.size(); }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T *x() const { return fX.data(); }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T *y() const { return fY.data(); }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T *z() const { return fZ.data(); }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T &x(std::size_t i) const { return fX.data()[i]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T &y(std::size_t i) const { return fY.data()[i]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  T &z(std::size_t i) const { return fZ.data()[i]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Vector3D<T> operator[](std::size_t i) const { return Vector3D<T>(fX.data()[i], fY.data()[i], fZ.data()[i]); }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  void set(std::size_t i, T x, T y, T z) const
  {
    fX.data()[i] = x;
    fY.data()[i] = y;
    fZ.data()[i] = z;
  }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  void set(std::size_t i, Vector3D<T> const &v) const { set(i, v.x(), v.y(), v.z()); }

  /// Members a device image rewrites (see DeviceImage)
  template <class V>
  void Visit(V &v) const
  {
    v(fX);
    v(fY);
    v(fZ);
  }

private:
  Span<T> fX;
  Span<T> fY;
  Span<T> fZ;
};

static_assert(std::is_trivially_copyable<SOA3DSpan<double>>::value, "SOA3DSpan must stay a trivially copyable view");

} // namespace vecgeom

#endif // VECGEOM_BASE_SOA3DSPAN_H_
