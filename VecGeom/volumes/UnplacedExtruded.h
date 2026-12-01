/// @file UnplacedExtruded.h
/// @author Mihaela Gheata (mihaela.gheata@cern.ch)

#ifndef VECGEOM_VOLUMES_UNPLACEDEXTRUDED_H_
#define VECGEOM_VOLUMES_UNPLACEDEXTRUDED_H_

#include "VecGeom/base/Cuda.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/base/AlignedBase.h"
#include "VecGeom/volumes/UnplacedVolume.h"
#include "ExtrudedStruct.h"
#include "VecGeom/volumes/kernel/ExtrudedImplementation.h"
#include "VecGeom/volumes/UnplacedVolumeImplHelper.h"

namespace vecgeom {

// Defined for the native memory space only: the other instance stays incomplete in this compilation
template <>
class UnplacedExtrudedT<MemSpace::native> : public UnplacedVolumeImplHelper<ExtrudedImplementation>,
                                            public AlignedBase {

  template <typename U>
  using vector_t = std::vector<U>;

private:
  ExtrudedStruct fXtru; ///< View of the data, by value
#if !VECGEOM_DEVICE_SOURCE
  /// Host storage behind fXtru, shared by copies (Geant4's G4UExtrudedSolid copies its shell); image shells have none
  std::shared_ptr<ExtrudedStore> fStore{std::make_shared<ExtrudedStore>()};
#endif

public:
  /** @brief Dummy constructor */
  UnplacedExtrudedT() { ComputeBBox(); }

#if !VECGEOM_DEVICE_SOURCE // host shells own their store
  /** @brief Constructor providing polygon vertices and sections */
  UnplacedExtrudedT(int nvertices, XtruVertex2 const *vertices, int nsections, XtruSection const *sections)
  {
    fXtru.Initialize(*fStore, nvertices, vertices, nsections, sections);
    fGlobalConvexity = (nsections == 2) && fXtru.IsConvexPolygon();
    ComputeBBox();
  }

  UnplacedExtrudedT(int nvertices, const Precision *x, const Precision *y, Precision zmin, Precision zmax)
  {
    fXtru            = ExtrudedStruct(*fStore, nvertices, x, y, zmin, zmax);
    fGlobalConvexity = fXtru.IsConvexPolygon();
    ComputeBBox();
  }
#endif

  /// @brief Construct around extruded data in a device image, as the device manager does.
  /// @details The view is copied; its arrays stay in the image. Convexity and bounding box come with the host
  /// base-class state.
  VECCORE_ATT_HOST_DEVICE
  explicit UnplacedExtrudedT(ExtrudedStruct const &data) : fXtru(data) {}

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  virtual ESolidType GetType() const override { return ESolidType::extruded; }

  VECCORE_ATT_HOST_DEVICE
  ExtrudedStruct const &GetStruct() const { return fXtru; }

#if !VECGEOM_DEVICE_SOURCE // host shells own their store
  /** @brief Initialize */
  void Initialize(int nvertices, XtruVertex2 const *vertices, int nsections, XtruSection const *sections)
  {
    if (fXtru.fInitialized) return;
    fStore = std::make_shared<ExtrudedStore>(); // a copy of this empty shell may share the old store
    fXtru.Initialize(*fStore, nvertices, vertices, nsections, sections);
    fGlobalConvexity = (nsections == 2) && fXtru.IsConvexPolygon();
    ComputeBBox();
  }
#endif

  /** @brief GetThe number of sections */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  size_t GetNSections() const { return fXtru.GetNSections(); }

  /** @brief Get section i */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  XtruSection GetSection(int i) const { return fXtru.GetSection(i); }

  /** @brief Get the number of vertices */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  size_t GetNVertices() const { return fXtru.GetNVertices(); }

  auto GetMeshHelper() const { return fXtru.GetMeshHelper(); }

  /** @brief Get the polygon vertex i */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  void GetVertex(int i, Precision &x, Precision &y) const { fXtru.GetVertex(i, x, y); }

  VECCORE_ATT_HOST_DEVICE
  void Extent(Vector3D<Precision> &aMin, Vector3D<Precision> &aMax) const override;

#ifndef VECCORE_CUDA
  /// @brief Calculate a conservative clipped extent from extruded polygon sections.
  /// @param axis Mother-frame axis queried after applying `transform`.
  /// @param limits Mother-frame voxel limits used to clip the extent.
  /// @param transform Local-to-mother transform of this solid.
  /// @param[out] min Lower extent along `axis` when the clipped envelope exists.
  /// @param[out] max Upper extent along `axis` when the clipped envelope exists.
  /// @return True when the conservative extruded envelope or fallback intersects `limits`.
  bool CalculateClippedExtent(Axis axis, VoxelLimits const &limits, Transformation3D const &transform, Precision &min,
                              Precision &max) const override;
#endif

  // Computes capacity of the shape in [length^3]
  Precision Capacity() const override;

  // VECCORE_ATT_HOST_DEVICE
  Precision SurfaceArea() const override;

  int ChooseSurface() const;

  Vector3D<Precision> SamplePointOnSurface() const override;

  VECCORE_ATT_HOST_DEVICE
  bool Normal(Vector3D<Precision> const &point, Vector3D<Precision> &normal) const override;

  VECCORE_ATT_HOST_DEVICE
  virtual void Print() const final;

  virtual void Print(std::ostream &os) const final;

  virtual int memory_size() const final { return sizeof(*this); }
  std::string GetEntityType() const { return "Extruded"; }

#ifndef VECCORE_CUDA
  virtual SolidMesh *CreateMesh3D(Transformation3D const &trans, size_t nSegments) const override;
#endif

  VECCORE_ATT_DEVICE
  static VPlacedVolume *Create(LogicalVolume const *const logical_volume, Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
                               const int id, const int copy_no, const int child_id,
#endif
                               VPlacedVolume *const placement = NULL);

  std::ostream &StreamInfo(std::ostream &os) const;

#ifndef VECCORE_CUDA
#ifdef VECGEOM_ROOT
  TGeoShape const *ConvertToRoot(char const *label) const;
#endif

#ifdef VECGEOM_GEANT4
  G4VSolid const *ConvertToGeant4(char const *label) const;
#endif
#endif

private:
  VECCORE_ATT_DEVICE
  virtual VPlacedVolume *SpecializedVolume(LogicalVolume const *const volume,
                                           Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
                                           const int id, const int copy_no, const int child_id,
#endif
                                           VPlacedVolume *const placement = NULL) const override; // final;
};

template <>
struct Maker<UnplacedExtruded> {
  template <typename... ArgTypes>
  static UnplacedExtruded *MakeInstance(const size_t nvertices, XtruVertex2 const *vertices, const int nsections,
                                        XtruSection const *sections);
};

template <MemSpace M>
using GenericUnplacedExtrudedT = UnplacedExtrudedT<M>;
VECGEOM_MEMSPACE_ALIASES(GenericUnplacedExtruded)

} // namespace vecgeom

#endif // VECGEOM_VOLUMES_UNPLACEDEXTRUDED_H_
