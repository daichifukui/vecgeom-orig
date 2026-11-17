#include "VecGeom/volumes/PlacedAssembly.h"

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedAssemblyT<MemSpace::native>::PrintType() const { printf("PlacedAssemblyT<MemSpace::native>"); }

void PlacedAssemblyT<MemSpace::native>::PrintType(std::ostream &s) const { s << "PlacedAssemblyT<MemSpace::native>"; }

#endif // VECGEOM_EMIT_DEFINITIONS
} // End namespace vecgeom
