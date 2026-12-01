/// \file TessellatedHelpers.cpp
/// \author Mihaela Gheata (mihaela.gheata@cern.ch)

#include <ostream>
#include "VecGeom/volumes/TessellatedSection.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

#ifndef VECCORE_CUDA
std::ostream &operator<<(std::ostream &os, vecgeom::TessellatedSection<double> const &ts)
{
  os << " tessellated section with " << ts.GetNfacets() << " facets:\n";
  for (size_t i = 0; i < ts.GetNfacets(); ++i) {
    os << ts.GetFacet(i) << "\n";
  }
  return os;
}
#endif
#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
