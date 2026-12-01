/// \file Vector.h
/// \brief Compatibility name for the non-owning array view used in runtime geometry data.

#ifndef VECGEOM_BASE_VECTOR_H_
#define VECGEOM_BASE_VECTOR_H_

#include "VecGeom/base/Span.h"

namespace vecgeom {

/// Former VecGeom container: runtime data now holds non-owning Span views of host std::vector storage. The name is
/// kept so that client code reading those arrays (for example a logical volume's daughters) keeps compiling.
template <typename T>
using Vector = Span<T>;

} // namespace vecgeom

#endif // VECGEOM_BASE_VECTOR_H_
