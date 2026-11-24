#include "VecGeom/volumes/Planes.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

Planes::Planes(int size, bool convex) : fConvex(convex), fStore(4 * size)
{
  Precision *const data = fStore.data();
  fNormals              = SOA3D<Precision>(data, data + size, data + 2 * size, size);
  fDistances            = Span<Precision>(data + 3 * size, size);
}

VECCORE_ATT_HOST_DEVICE
void Planes::Set(int index, Vector3D<Precision> const &normal, Vector3D<Precision> const &x0)
{
  Vector3D<Precision> fixedNormal(normal);
  fixedNormal.FixZeroes();
  Precision inverseLength = 1. / fixedNormal.Mag();
  fNormals.set(index, inverseLength * fixedNormal);
  fDistances[index] = inverseLength * -fixedNormal.Dot(x0);
}

VECCORE_ATT_HOST_DEVICE
void Planes::Set(int index, Vector3D<Precision> const &normal, Precision distance)
{
  fNormals.set(index, normal);
  fDistances[index] = distance;
}

VECCORE_ATT_HOST_DEVICE
void Planes::FlipSign(int index)
{
  fNormals.set(index, -fNormals[index]);
  fDistances[index] = -fDistances[index];
}

std::ostream &operator<<(std::ostream &os, Planes const &planes)
{
  for (int i = 0, iMax = planes.size(); i < iMax; ++i) {
    os << "{" << planes.GetNormal(i) << ", " << planes.GetDistance(i) << "}\n";
  }
  return os;
}

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
