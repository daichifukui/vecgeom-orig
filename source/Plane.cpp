#include "VecGeom/volumes/Plane.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

std::ostream &operator<<(std::ostream &os, Plane const &plane)
{
  os << "{" << plane.GetNormal() << ", " << plane.GetDistance() << "}\n";
  return os;
}

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
