#include "VecGeom/volumes/PlacedAssembly.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedAssembly::PrintType() const { printf("PlacedAssembly"); }

void PlacedAssembly::PrintType(std::ostream &s) const { s << "PlacedAssembly"; }

#endif // VECGEOM_EMIT_DEFINITIONS
} // namespace VECGEOM_IMPL_NAMESPACE
} // End namespace vecgeom
