#include "VecGeom/base/SOA3D.h"
#include "VecGeom/base/AOS3D.h"
#include "VecGeom/base/Array.h"
#include "VecGeom/volumes/PolyhedronStruct.h"
#include "VecGeom/volumes/PolyconeStruct.h"
#include <iostream>

using namespace vecgeom;

template <typename T, template <typename> class ContainerType>
void SizeTest()
{
  ContainerType<T> container(0);
  VECGEOM_ASSERT(container.size() == 0);
  VECGEOM_ASSERT(container.capacity() == 0);
  container.reserve(8);
  VECGEOM_ASSERT(container.size() == 0);
  VECGEOM_ASSERT(container.capacity() == 8);
  container.resize(6);
  VECGEOM_ASSERT(container.size() == 6);
  VECGEOM_ASSERT(container.capacity() == 8);
  container.set(3, Vector3D<T>(1, 2, 3));
  container.set(2, 3, 2, 1);
  VECGEOM_ASSERT(container[3] == Vector3D<T>(1, 2, 3));
  VECGEOM_ASSERT(container[2] == Vector3D<T>(3, 2, 1));
  VECGEOM_ASSERT(container.z(3) == 3);
  VECGEOM_ASSERT(container.x(2) == 3);
}

int main()
{
  SizeTest<Precision, AOS3D>();
  SizeTest<Precision, SOA3D>();
  return 0;
}
