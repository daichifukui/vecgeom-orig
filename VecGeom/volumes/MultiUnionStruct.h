#ifndef VECGEOM_VOLUMES_MULTIUNIONSTRUCT_H_
#define VECGEOM_VOLUMES_MULTIUNIONSTRUCT_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/base/Span.h"
#include "VecGeom/management/ABBoxManager.h"

#include <utility>
#include <vector>

namespace vecgeom {

/**
 @brief Struct containing placed volume components representing a multiple union solid
 @author mihaela.gheata@cern.ch
*/

template <MemSpace M>
struct MultiUnionStructT {

  using BVHReal_t    = float;
  using BVHStructure = IndexedBVH<BVHReal_t>;

  Span<VPlacedVolumeT<M> const *> fVolumes;            ///< Component placed volumes
  std::vector<VPlacedVolumeT<M> const *> fVolumeStore; ///< Host-only storage of fVolumes
  BVHStructure *fNavHelper = nullptr;                  ///< Component AABB hierarchy

  Vector3D<Precision> fMinExtent;           ///< Minimum extent
  Vector3D<Precision> fMaxExtent;           ///< Maximum extent
  mutable Precision fCapacity    = -1;      ///< Capacity of the multiple union
  mutable Precision fSurfaceArea = -1;      ///< Surface area of the multiple union
  size_t *fNeighbourOffsets      = nullptr; ///< Component-to-neighbour range offsets
  size_t *fNeighbours            = nullptr; ///< Compact overlapping-component indices

  MultiUnionStructT()
  {
    fMinExtent.Set(kInfLength);
    fMaxExtent.Set(-kInfLength);
  }

  MultiUnionStructT(MultiUnionStructT const &)            = delete;
  MultiUnionStructT &operator=(MultiUnionStructT const &) = delete;

  /// Takes over the components, hierarchy and neighbour arrays of other, which is left empty
  MultiUnionStructT(MultiUnionStructT &&other)
      : fVolumes(other.fVolumes), fVolumeStore(std::move(other.fVolumeStore)), fNavHelper(other.fNavHelper),
        fMinExtent(other.fMinExtent), fMaxExtent(other.fMaxExtent), fCapacity(other.fCapacity),
        fSurfaceArea(other.fSurfaceArea), fNeighbourOffsets(other.fNeighbourOffsets), fNeighbours(other.fNeighbours)
  {
    other.fVolumes          = {};
    other.fNavHelper        = nullptr;
    other.fNeighbourOffsets = nullptr;
    other.fNeighbours       = nullptr;
  }

  /// Members a device image rewrites (see DeviceImage); offsets have one entry per component plus one
  template <class V>
  void Visit(V &v) const
  {
    std::size_t const n = fVolumes.size();
    v(fVolumes);
    v.HostOnly(fVolumeStore);
    v.Owned(fNavHelper);
    v.Owned(fNeighbourOffsets, fNeighbourOffsets ? n + 1 : 0);
    v.Owned(fNeighbours, fNeighbourOffsets ? fNeighbourOffsets[n] : 0);
  }

  ~MultiUnionStructT()
  {
    delete fNavHelper;
    delete[] fNeighbourOffsets;
    delete[] fNeighbours;
  }

  VECCORE_ATT_HOST
  void AddNode(VPlacedVolumeT<M> const *volume)
  {
    Vector3D<Precision> amin, amax;
    ABBoxManager<Precision>::ComputeABBox(volume, &amin, &amax);
    fMinExtent.Set(Min(fMinExtent.x(), amin.x()), Min(fMinExtent.y(), amin.y()), Min(fMinExtent.z(), amin.z()));
    fMaxExtent.Set(Max(fMaxExtent.x(), amax.x()), Max(fMaxExtent.y(), amax.y()), Max(fMaxExtent.z(), amax.z()));
    fVolumeStore.push_back(volume);
    fVolumes = make_span(fVolumeStore);
  }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  static bool ABBoxOverlap(Vector3D<Precision> const &amin1, Vector3D<Precision> const &amax1,
                           Vector3D<Precision> const &amin2, Vector3D<Precision> const &amax2)
  {
    // Check if two aligned boxes overlap
    if ((amax1 - amin2).Min() < -kTolerance || (amax2 - amin1).Min() < -kTolerance) return false;
    return true;
  }

  VECCORE_ATT_HOST
  void Close()
  {
    using BoxCorner_t   = ABBoxManager<Precision>::ABBox_s;
    const size_t nboxes = fVolumes.size();
    VECGEOM_VALIDATE(nboxes > 0, << "Cannot close a MultiUnion with no component solids!");

    std::vector<BoxCorner_t> boxcorners(2 * nboxes);
    for (size_t i = 0; i < nboxes; ++i)
      ABBoxManager<Precision>::ComputeABBox(fVolumes[i], &boxcorners[2 * i], &boxcorners[2 * i + 1]);

    delete fNavHelper;
    fNavHelper = new BVHStructure(0, boxcorners.data(), static_cast<int>(nboxes));

    // Preserve the exact legacy overlap graph in a device-copyable CSR layout.
    std::vector<std::pair<size_t, size_t>> edges;
    std::vector<size_t> counts(nboxes, 0);
    for (size_t i = 0; i < nboxes - 1; ++i) {
      for (size_t j = i + 1; j < nboxes; ++j) {
        if (ABBoxOverlap(boxcorners[2 * i], boxcorners[2 * i + 1], boxcorners[2 * j], boxcorners[2 * j + 1])) {
          edges.emplace_back(i, j);
          ++counts[i];
          ++counts[j];
        }
      }
    }

    delete[] fNeighbourOffsets;
    delete[] fNeighbours;
    fNeighbourOffsets    = new size_t[nboxes + 1];
    fNeighbourOffsets[0] = 0;
    for (size_t i = 0; i < nboxes; ++i)
      fNeighbourOffsets[i + 1] = fNeighbourOffsets[i] + counts[i];

    const size_t nneighbours = fNeighbourOffsets[nboxes];
    fNeighbours              = nneighbours ? new size_t[nneighbours] : nullptr;
    std::vector<size_t> next(fNeighbourOffsets, fNeighbourOffsets + nboxes);
    for (auto const &edge : edges) {
      fNeighbours[next[edge.first]++]  = edge.second;
      fNeighbours[next[edge.second]++] = edge.first;
    }
  }
};
VECGEOM_MEMSPACE_ALIASES(MultiUnionStruct)
// End struct

} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_MULTIUNIONSTRUCT_H_ */
