# Indexed BVH

`IndexedBVH` is a standalone, host-built BVH over AABBs. It stores nodes,
primitive indices, and primitive AABBs in flat arrays. An optional map allows
several boxes to reference one item.

The implementation in `VecGeom/base/IndexedBVH.h` documents the node encoding,
SAH builder, precision rules, and CPU/CUDA box predicates.

`IndexedBVH` owns no navigation query. It exposes the flat node, primitive-index,
box, and optional box-to-item arrays, plus inlined node/box intersection,
containment, and Safety predicates. Query owners traverse these arrays and apply
exact primitive operations immediately, so a reduced distance or Safety prunes
the remaining traversal without storing an intermediate candidate list.

`BVHNavigator` owns daughter-volume ray, containment, approach, and Safety
traversal. `BVHSurfNavigator` uses the same ray and Safety traversal with surface
primitive operations. Tessellated navigation owns the corresponding facet
traversal. `MultiUnion` owns component-volume traversals for containment, ray
entry, and Safety queries.

## Current integrations

VecGeom uses `IndexedBVH` for:

- daughter-volume navigation through `BVHNavigator` and `BVHManager`;
- facet acceleration in tessellated and general extruded solids;
- component-solid acceleration in `MultiUnion`;
- B-rep surface and daughter-solid acceleration through `BVHSurfNavigator`.

Applications normally use these integrations rather than constructing the
utility directly. Daughter-AABB subdivision must be configured before
`BVHManager::Init()`:

```cpp
using namespace vecgeom;

GeoManager::Instance().CloseGeometry();
BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kFast);
BVHManager::Init();
```

Configuration changes after `Init()` do not rebuild existing hierarchies. See
[BVH daughter AABB subdivision](aabb_subdivision.md) for all controls.

Two build policies are used by the current integrations:

- the default `{node=1, primitive=3, leaf=4}` policy for facets;
- `VolumeNavigationBuildConfig()`, using `{1,2,4}` up to eight boxes and
  `{2,1,12}` above eight boxes.

## Migration from the legacy BVH

This change is a source and binary compatibility boundary for BVH-specific
interfaces. Rebuild VecGeom and all dependent applications together; do not mix
headers and libraries from opposite sides of this change. VecGeom does not
provide binary compatibility across this boundary: an old consumer may link
against the new library and then fail at runtime. A clean rebuild of every
dependent library and application is required.

Direct users of the removed interfaces should migrate as follows:

- replace `VecGeom/base/BVH.h` and `BVH<Real_t>` with
  `VecGeom/base/IndexedBVH.h` and `IndexedBVH<Real_t>`;
- use `BVHNavigator` for volume queries instead of invoking hierarchy traversal
  directly;
- replace `BVHLevelLocator` point-location calls with the corresponding
  `BVHNavigator::LocatePointIn()` interface;
- expect `BVHManager::GetBVH()` and the device accessors to return
  `IndexedBVH` pointers;
- remove `VECGEOM_TESSELLATED_INDEXED_BVH`; tessellated and general extruded
  solids always use `IndexedBVH`.

## CPU and CUDA

The data and query results are shared. The hot paths differ:

- CUDA selects slab endpoints from direction-octant bits; CPU loads both
  endpoints and applies min/max.
- Volume Safety scans mothers with at most eight boxes directly on the host;
  CUDA traverses the tree.

Input bounds are rounded outward when stored in a narrower BVH scalar type.
Squared AABB Safety is biased downward before conversion to geometry precision.

`MultiUnion` builds its float `IndexedBVH` on the host and copies a packed,
non-owning view to CUDA together with its component pointers. Its overlapping
component graph remains a compact CSR array so `DistanceToOut` and
`SafetyToOut` use identical host/device relocation semantics without SIMD-only
storage.

## Validation and comparison

Use [BVHNavigationBenchmark](bvh_navigation_benchmark.md) with
`-navigator indexed_bvh`. Compare with an older implementation by building that
revision in a separate Git worktree. Use the same compiler options, subdivision
configuration, geometry, reference, track count, repeat count, and GPU setting
for both executables. This keeps comparison-only code out of the active
navigator and device-transfer paths.
