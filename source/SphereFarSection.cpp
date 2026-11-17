/// @file SphereFarSection.cpp
/// @brief Sphere distance kernels for sections far from the sphere centre (SphereStruct::fFarSection).

#include "VecGeom/volumes/kernel/SphereImplementation.h"

namespace vecgeom {
inline namespace VECGEOM_IMPL_NAMESPACE {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void SphereImplementation::FarDistanceToIn(UnplacedStruct_t const &sphere, Vector3D<Precision> const &point,
                                           Vector3D<Precision> const &direction, Precision stepMax, Precision &distance)
{
  DistanceToInImpl<Precision, true>(sphere, point, direction, stepMax, distance);
}

VECCORE_ATT_HOST_DEVICE
void SphereImplementation::FarDistanceToOut(UnplacedStruct_t const &sphere, Vector3D<Precision> const &point,
                                            Vector3D<Precision> const &direction, Precision stepMax,
                                            Precision &distance, SurfaceHitView<Precision> *hitInfo)
{
  if (hitInfo)
    DistanceToOutImpl<Precision, true, true>(sphere, point, direction, stepMax, distance, hitInfo);
  else
    DistanceToOutImpl<Precision, false, true>(sphere, point, direction, stepMax, distance, nullptr);
}

#endif // VECGEOM_EMIT_DEFINITIONS
} // namespace VECGEOM_IMPL_NAMESPACE
} // namespace vecgeom
