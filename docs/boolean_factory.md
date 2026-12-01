# Boolean conversion to MultiUnion

Boolean replacement is disabled by default. Applications can explicitly enable
conversion of sufficiently large union groups and left subtraction chains at
`GeoManager::CloseGeometry()`, before placement compaction:

```cpp
#include "VecGeom/management/GeoManager.h"

auto &geometry = vecgeom::GeoManager::Instance();
geometry.SetBooleanOptimizationThreshold(8);
geometry.SetWorldAndClose(world); // world is the completed native geometry
auto const *optimizedWorld = geometry.GetWorld();
```

Zero disables conversion; eight is a measured starting threshold when enabling
it. Counts refer to union components, independently of the cached operand scores
used to screen expensive `Inside` queries. For a subtraction chain the count is
the number of combined cutters, excluding the base solid.

The factory applies associativity to unions and the identity
`(A - B) - C = A - (B union C)` to left subtraction chains. It composes component
placements into the enclosing Boolean frame. Intersections and right-hand
subtractions retain their grouping; eligible groups within them can still be
converted. Existing MultiUnions can contribute their components to a larger
union. Scaled solids retain their scale and can have their inner solid replaced.
Every component must have finite bounds; an ineligible group retains its
Boolean structure while eligible child groups are considered independently.

Conversion starts at physical logical volumes. Shared input solids reuse their
replacement. Logical volumes retain their identity, labels, and daughters;
placed specializations are refreshed with the same transform, ID, label, copy
number, and child index. Subsequent compaction updates component pointers as
usual. Conversion changes concrete solid and placed-volume types. Applications
opting in must stop relying on the original concrete types and reacquire their
geometry placements after compaction.

For standalone solid conversion, including application adapters:

```cpp
#include "VecGeom/management/BooleanFactory.h"
#include "VecGeom/volumes/LogicalVolume.h"

vecgeom::BooleanFactory factory(8);
auto const *converted = factory.Create(original);
auto *logical = new vecgeom::LogicalVolume("optimized", converted);
auto *placed = logical->Place();
```

This interface leaves the original solid unchanged. It returns the original
pointer when no replacement is needed. Results can reuse input geometry; keep
that geometry alive and immutable while using the factory or its results.
Created solids, component logical volumes, placements, and
transforms follow the usual geometry lifetime; the factory destructor releases
only its lookup tables. Original graphs are retained, so conversion adds host
construction work and memory. MultiUnion builds its BVH and neighbour lists
once, at construction. Only reachable geometry is copied by `DeviceManager`.

ROOT export expands MultiUnions into regular `TGeoUnion`/`TGeoCompositeShape`
objects. Surface conversion expands them into ordinary Boolean OR expressions
before the existing simplification and evaluation. Neither path requires a
MultiUnion representation in the destination.

## External wrappers

Keep construction-time optimization separate from wrapper lifetime. A wrapper
may retain a placement, own its destruction, or embed a concrete unplaced type.
Do not close or compact native VecGeom geometry containing placements retained
by such wrappers. For a pointer-based adapter, explicitly run the standalone
factory on the complete solid before creating its final logical volume and
placement; then construct the wrapper with that result.

ROOT's `TGeoVGShape` builds the complete VecGeom solid before creating its
placement. That is the integration point for an opt-in adapter policy, which
must also apply when reconstructing the wrapper during ROOT I/O. ROOT's adapter
does not call native `GeoManager::CloseGeometry()` and retains its own placement
handle. This factory does not enable conversion in ROOT automatically.

Geant4's current USolids adapter embeds a concrete VecGeom unplaced type and
dispatches through that type. Its Boolean operations remain native Geant4
Booleans over `G4VSolid` operands, so there is no complete VecGeom Boolean tree
to pass to this factory in that path. Supporting it needs explicit conversion
of a completed Boolean root and an adapter designed to own a polymorphic solid.
Geant4 geometry closure is separate from VecGeom geometry closure. An importer
that creates a separate native VecGeom geometry can opt in on that destination,
provided it respects the placement and concrete-type contracts above.

## Threshold and validation

Eight is a suggested opt-in threshold from host measurements of disjoint and
overlapping box unions and sparse/overlapping cylindrical subtraction cutters, with counts
2, 4, 8, 16, 32, 64, 116, and 128. Eight was the first tested count that improved
`Inside`, outside `DistanceToIn`, and inside `DistanceToOut` in all four workloads.
Four-component overlapping unions still slowed down entry queries. The best
cutoff depends on component geometry, overlap, and the query distribution; the
suggested threshold is not a universal break-even claim.

`TestBooleans` covers threshold boundaries, transformed subtraction chains,
right subtraction and intersection grouping, shared results, idempotence,
scaled/reflected solids, finite-body fallback, and internal union contacts,
including grazing handoffs that remain in the surface tolerance band.
`TestGeoManager` checks replacement and compaction with shared logical solids,
metadata preservation, and ordinary Boolean conversion to ROOT and surfaces
when those features are enabled.

Run the existing MultiUnion benchmark with a Boolean input of touching boxes
to explicitly enable conversion and exercise internal handoffs and the available
CPU/CUDA comparison paths:

```sh
<build-dir>/test/benchmark/MultiUnionBenchmark -factory true -nsolids 16 -npoints 4096 -nrep 4
```
