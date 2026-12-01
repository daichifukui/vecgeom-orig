#ifndef VECGEOM_VOLUMES_MULTIUNIONSTRUCT_H_
#define VECGEOM_VOLUMES_MULTIUNIONSTRUCT_H_

#include "VecGeom/base/Global.h"
#include "VecGeom/volumes/VolumesFwd.h"
#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/base/Span.h"
#include "VecGeom/management/ABBoxManager.h"

#include <memory>
#include <utility>
#include <vector>

namespace vecgeom {

/**
 @brief Struct containing placed volume components representing a multiple union solid
 @author mihaela.gheata@cern.ch
*/

/// Host-only storage behind a MultiUnionStructT view, filled by AddNode and Close
template <MemSpace M>
struct MultiUnionStoreT {
  std::vector<VPlacedVolumeT<M> const *> fVolumes;
  std::unique_ptr<IndexedBVH<float>> fNavHelper;
  std::vector<size_t> fNeighbourOffsets;
  std::vector<size_t> fNeighbours;
};

/// A trivially copyable view over a MultiUnionStoreT (host) or the device image
template <MemSpace M>
struct MultiUnionStructT {

  using BVHReal_t    = float;
  using BVHStructure = IndexedBVH<BVHReal_t>;

  Span<VPlacedVolumeT<M> const *> fVolumes; ///< Component placed volumes
  BVHStructure *fNavHelper = nullptr;       ///< Component AABB hierarchy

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

  /// Members a device image rewrites (see DeviceImage); offsets have one entry per component plus one
  template <class V>
  void Visit(V &v) const
  {
    std::size_t const n = fVolumes.size();
    v(fVolumes);
    v.Owned(fNavHelper);
    v.Owned(fNeighbourOffsets, fNeighbourOffsets ? n + 1 : 0);
    v.Owned(fNeighbours, fNeighbourOffsets ? fNeighbourOffsets[n] : 0);
  }

  VECCORE_ATT_HOST
  void AddNode(MultiUnionStoreT<M> &store, VPlacedVolumeT<M> const *volume)
  {
    Vector3D<Precision> amin, amax;
    ABBoxManager<Precision>::ComputeABBox(volume, &amin, &amax);
    fMinExtent.Set(Min(fMinExtent.x(), amin.x()), Min(fMinExtent.y(), amin.y()), Min(fMinExtent.z(), amin.z()));
    fMaxExtent.Set(Max(fMaxExtent.x(), amax.x()), Max(fMaxExtent.y(), amax.y()), Max(fMaxExtent.z(), amax.z()));
    store.fVolumes.push_back(volume);
    fVolumes = make_span(store.fVolumes);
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
  void Close(MultiUnionStoreT<M> &store)
  {
    using BoxCorner_t   = ABBoxManager<Precision>::ABBox_s;
    const size_t nboxes = fVolumes.size();
    VECGEOM_VALIDATE(nboxes > 0, << "Cannot close a MultiUnion with no component solids!");

    std::vector<BoxCorner_t> boxcorners(2 * nboxes);
    for (size_t i = 0; i < nboxes; ++i)
      ABBoxManager<Precision>::ComputeABBox(fVolumes[i], &boxcorners[2 * i], &boxcorners[2 * i + 1]);

    store.fNavHelper = std::make_unique<BVHStructure>(0, boxcorners.data(), static_cast<int>(nboxes));
    fNavHelper       = store.fNavHelper.get();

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

    store.fNeighbourOffsets.assign(nboxes + 1, 0);
    fNeighbourOffsets = store.fNeighbourOffsets.data();
    for (size_t i = 0; i < nboxes; ++i)
      fNeighbourOffsets[i + 1] = fNeighbourOffsets[i] + counts[i];

    const size_t nneighbours = fNeighbourOffsets[nboxes];
    store.fNeighbours.assign(nneighbours, 0);
    fNeighbours = nneighbours ? store.fNeighbours.data() : nullptr;
    std::vector<size_t> next(fNeighbourOffsets, fNeighbourOffsets + nboxes);
    for (auto const &edge : edges) {
      fNeighbours[next[edge.first]++]  = edge.second;
      fNeighbours[next[edge.second]++] = edge.first;
    }
  }
};
static_assert(std::is_trivially_copyable<MultiUnionStructT<MemSpace::native>>::value,
              "MultiUnionStruct must stay a trivially copyable view");

VECGEOM_MEMSPACE_ALIASES(MultiUnionStruct)
VECGEOM_MEMSPACE_ALIASES(MultiUnionStore)
// End struct

} // namespace vecgeom

#endif /* VECGEOM_VOLUMES_MULTIUNIONSTRUCT_H_ */
