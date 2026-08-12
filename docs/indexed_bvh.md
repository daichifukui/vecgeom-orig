# Indexed BVH

`IndexedBVH` is a standalone, host-built BVH over AABBs. It stores nodes,
primitive indices, and primitive AABBs in flat arrays. An optional map allows
several boxes to reference one item.

The implementation in `VecGeom/base/IndexedBVH.h` documents the node encoding,
SAH builder, queries, precision rules, and CPU/CUDA specializations.

## Current integrations

VecGeom uses `IndexedBVH` for:

- daughter-volume navigation through `BVHNavigator` and `BVHManager`, and
- facet acceleration in tessellated and general extruded solids.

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

## CPU and CUDA

The data and query results are shared. The hot paths differ:

- CUDA selects slab endpoints from direction-octant bits; CPU loads both
  endpoints and applies min/max.
- The host directly reduces Safety over mothers with at most eight boxes;
  CUDA traverses the tree.

Input bounds are rounded outward when stored in a narrower BVH scalar type.
Squared AABB Safety is biased downward before conversion to geometry precision.

## Validation and comparison

Use [BVHNavigationBenchmark](bvh_navigation_benchmark.md) with
`-navigator indexed_bvh`. For a legacy A/B comparison, configure a separate
build with `-DVECGEOM_NAVIGATION_LEGACY_BVH=ON`; `BVHManager::Init()` then
builds both hierarchies from the same inputs. Select `-navigator bvh` and
`-navigator indexed_bvh` in separate benchmark runs using the same reference
and options. The legacy build switch is a temporary validation path and a
candidate for removal after the IndexedBVH transition is established.
