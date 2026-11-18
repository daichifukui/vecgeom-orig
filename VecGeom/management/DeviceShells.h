/// \file DeviceShells.h
/// \brief Geometry classes the device manager constructs on the device from a host-built image.

#ifndef VECGEOM_MANAGEMENT_DEVICESHELLS_H_
#define VECGEOM_MANAGEMENT_DEVICESHELLS_H_

#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedAssembly.h"
#include "VecGeom/volumes/BooleanVolume.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/CoaxialCones.h"
#include "VecGeom/volumes/Cone.h"
#include "VecGeom/volumes/CutTube.h"
#include "VecGeom/volumes/Ellipsoid.h"
#include "VecGeom/volumes/EllipticalCone.h"
#include "VecGeom/volumes/EllipticalTube.h"
#include "VecGeom/volumes/GenTrap.h"
#include "VecGeom/volumes/GenericPolycone.h"
#include "VecGeom/volumes/Extruded.h"
#include "VecGeom/volumes/HalfSpace.h"
#include "VecGeom/volumes/Hype.h"
#include "VecGeom/volumes/MultiUnion.h"
#include "VecGeom/volumes/Orb.h"
#include "VecGeom/volumes/Paraboloid.h"
#include "VecGeom/volumes/Parallelepiped.h"
#include "VecGeom/volumes/Polycone.h"
#include "VecGeom/volumes/Polyhedron.h"
#include "VecGeom/volumes/SExtru.h"
#include "VecGeom/volumes/ScaledShape.h"
#include "VecGeom/volumes/Sphere.h"
#include "VecGeom/volumes/Tessellated.h"
#include "VecGeom/volumes/Tet.h"
#include "VecGeom/volumes/Torus2.h"
#include "VecGeom/volumes/Trapezoid.h"
#include "VecGeom/volumes/Trd.h"
#include "VecGeom/volumes/Tube.h"

#include <cstddef>
#include <new>
#include <type_traits>

namespace vecgeom {

template <class... T>
struct TypeList {
  static constexpr int kSize = sizeof...(T);
};

/**
 * Shell types, in tag order. A shell is an object with a vtable or class invariants: the device builds it
 * with placement new from arguments the host wrote into the device image. Unplaced volumes take their
 * `UnplacedStruct_t` and then the host base-class state (UnplacedShellArgs), placed and logical volumes the
 * records below. The same list serves the host (classification, image) and device (construction)
 * compilations.
 */
// clang-format off
template <MemSpace M>
using DeviceShellTypes = TypeList<
    LogicalVolumeT<M>,
    UnplacedAssemblyT<M>,
    // Unplaced volumes: the types their device copy has always used (universal variants)
    UnplacedBoxT<M>,
    UnplacedCoaxialConesT<M>,
    SUnplacedConeT<M, ConeTypes::UniversalCone>,
    UnplacedCutTubeT<M>,
    UnplacedEllipsoidT<M>,
    UnplacedEllipticalConeT<M>,
    UnplacedEllipticalTubeT<M>,
    UnplacedExtrudedT<M>,
    UnplacedGenTrapT<M>,
    UnplacedGenericPolyconeT<M>,
    UnplacedHalfSpaceT<M>,
    SUnplacedHypeT<M, HypeTypes::UniversalHype>,
    UnplacedMultiUnionT<M>,
    UnplacedOrbT<M>,
    UnplacedParaboloidT<M>,
    UnplacedParallelepipedT<M>,
    SUnplacedPolyconeT<M, ConeTypes::UniversalCone>,
    UnplacedPolyhedronT<M>,
    UnplacedSExtruVolumeT<M>,
    UnplacedScaledShapeT<M>,
    UnplacedSphereT<M>,
    UnplacedTessellatedT<M>,
    UnplacedTetT<M>,
    UnplacedTorus2T<M>,
    UnplacedTrapezoidT<M>,
    SUnplacedTrdT<M, TrdTypes::UniversalTrd>,
    SUnplacedTubeT<M, TubeTypes::UniversalTube>,
    UnplacedBooleanVolumeT<M, kUnion>,
    UnplacedBooleanVolumeT<M, kIntersection>,
    UnplacedBooleanVolumeT<M, kSubtraction>,
    // Placed volumes (CUDA builds force VECGEOM_NO_SPECIALIZATION: universal variants, except Polyhedron)
    SpecializedBoxT<M>,
    SpecializedCoaxialConesT<M>,
    SpecializedConeT<M, ConeTypes::UniversalCone>,
    SpecializedCutTubeT<M>,
    SpecializedEllipsoidT<M>,
    SpecializedEllipticalConeT<M>,
    SpecializedEllipticalTubeT<M>,
    SpecializedExtrudedT<M>,
    SpecializedGenTrapT<M>,
    SpecializedGenericPolyconeT<M>,
    SpecializedHalfSpaceT<M>,
    SpecializedHypeT<M, HypeTypes::UniversalHype>,
    SpecializedMultiUnionT<M>,
    SpecializedOrbT<M>,
    SpecializedParaboloidT<M>,
    SpecializedParallelepipedT<M>,
    SpecializedPolyconeT<M, ConeTypes::UniversalCone>,
    // Polyhedron placements are specialized on inner radii and phi cutout in every build
    SimplePolyhedronT<M>,
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kFalse, Polyhedron::EPhiCutout::kFalse>,
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kFalse, Polyhedron::EPhiCutout::kTrue>,
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kFalse, Polyhedron::EPhiCutout::kLarge>,
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kTrue, Polyhedron::EPhiCutout::kFalse>,
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kTrue, Polyhedron::EPhiCutout::kTrue>,
    SpecializedPolyhedronT<M, Polyhedron::EInnerRadii::kTrue, Polyhedron::EPhiCutout::kLarge>,
    SpecializedSExtruT<M>,
    SpecializedScaledShapeT<M>,
    SpecializedSphereT<M>,
    SpecializedTessellatedT<M>,
    SpecializedTetT<M>,
    SpecializedTorus2T<M>,
    SpecializedTrapezoidT<M>,
    SpecializedTrdT<M, TrdTypes::UniversalTrd>,
    SpecializedTubeT<M, TubeTypes::UniversalTube>,
    SpecializedBooleanVolumeT<M, kUnion>,
    SpecializedBooleanVolumeT<M, kIntersection>,
    SpecializedBooleanVolumeT<M, kSubtraction>>;
// clang-format on

/// Arguments of an unplaced volume: device address of its data and the host base-class state
struct UnplacedShellArgs {
  void *fData;
  UnplacedBaseState fBase;
};

/// Constructor arguments of a logical volume; pointers are device addresses
struct LogicalShellArgs {
  void const *fUnplaced;
  void *fDaughters;
  unsigned int fId;
};

/// Constructor arguments of a placed volume; pointers are device addresses
struct PlacedShellArgs {
  void const *fLogical;
  void const *fTransformation;
  unsigned int fId;
  int fCopyNo;
  int fChildId;
};

/// One shell to construct: type tag, device address of the object and of its arguments
struct ShellRecord {
  int fTag;
  void *fSlot;
  void *fArgs;
};

/// Device size and alignment of a shell type and size of its arguments, from the device compilation
struct ShellLayout {
  std::size_t fSize;
  std::size_t fAlign;
  std::size_t fArgsSize;
};

/// Shell kinds: logical volume, placed volume or unplaced volume
template <class T>
constexpr bool IsLogicalShell = std::is_same<T, LogicalVolumeT<MemSpace::native>>::value;
template <class T>
constexpr bool IsPlacedShell = std::is_base_of<VPlacedVolumeT<MemSpace::native>, T>::value;

/// Unplaced volumes with a data struct; the others (Assembly) are default-constructed on the device
template <class T, class = void>
struct HasUnplacedStruct : std::false_type {};
template <class T>
struct HasUnplacedStruct<T, std::void_t<typename T::UnplacedStruct_t>> : std::true_type {};

/// Size of the constructor arguments of a shell type
template <class T>
constexpr std::size_t ShellArgsSize()
{
  if constexpr (IsLogicalShell<T>)
    return sizeof(LogicalShellArgs);
  else if constexpr (IsPlacedShell<T>)
    return sizeof(PlacedShellArgs);
  else if constexpr (HasUnplacedStruct<T>::value)
    return sizeof(typename T::UnplacedStruct_t);
  else
    return 0;
}

/// Call f(T *) with a null pointer of the shell type of a tag; false for an unknown tag
template <class F, class... T>
bool ForShellType(int tag, F &&f, TypeList<T...>)
{
  int i = 0;
  return ((tag == i++ ? (f(static_cast<T *>(nullptr)), true) : false) || ...);
}

#ifdef VECCORE_CUDA
/// Construct the shell of type T at slot from its arguments
template <class T>
VECCORE_ATT_DEVICE void ConstructShell(void *slot, void *args)
{
  if constexpr (IsLogicalShell<T>) {
    auto const &a = *static_cast<LogicalShellArgs const *>(args);
    new (slot) T(static_cast<VUnplacedVolume const *>(a.fUnplaced), a.fId,
                 static_cast<Vector<VPlacedVolume const *> *>(a.fDaughters));
  } else if constexpr (IsPlacedShell<T>) {
    auto const &a = *static_cast<PlacedShellArgs const *>(args);
    new (slot) T(static_cast<LogicalVolume const *>(a.fLogical),
                 static_cast<Transformation3D const *>(a.fTransformation), a.fId, a.fCopyNo, a.fChildId);
  } else {
    auto const &a = *static_cast<UnplacedShellArgs const *>(args);
    T *volume     = nullptr;
    if constexpr (HasUnplacedStruct<T>::value)
      volume = new (slot) T(*static_cast<typename T::UnplacedStruct_t *>(a.fData));
    else
      volume = new (slot) T();
    volume->SetBaseState(a.fBase);
  }
}

/// Construct the shell of a record, dispatching on its tag
template <class... T>
VECCORE_ATT_DEVICE void ConstructShellRecord(ShellRecord const &record, TypeList<T...>)
{
  int i = 0;
  (void)((record.fTag == i++ ? (ConstructShell<T>(record.fSlot, record.fArgs), true) : false) || ...);
}
#endif

} // namespace vecgeom

#endif // VECGEOM_MANAGEMENT_DEVICESHELLS_H_
