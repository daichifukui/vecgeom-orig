/// \file Scale3D.cpp
/// \author Mihaela Gheata (mihaela.gheata@cern.ch)
#include "VecGeom/base/Scale3D.h"

#include <sstream>
#include <stdio.h>

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

const Scale3D Scale3D::kIdentity = Scale3D();

std::ostream &operator<<(std::ostream &os, Scale3D const &scale)
{
  os << "Scale " << scale.Scale();
  return os;
}

#endif // VECGEOM_EMIT_DEFINITIONS
} // namespace vecgeom
