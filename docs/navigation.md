# Navigation interface

This guide describes the application-facing navigation interface provided by
[`NavView`](../VecGeom/navigation/NavView.h) and
[`BVHNavigator`](../VecGeom/navigation/BVHNavigator.h). It covers locating a
track, querying distances, moving within a volume, crossing boundaries, and
obtaining boundary normals. The same BVH implementation serves CPU and device
tracking; NavView adds a per-track view and workflow checks.

For navigation-state representation and table construction, see the
[navigation implementation notes](../VecGeom/navigation/README.md). BVH
construction and traversal are described in [Indexed BVH](indexed_bvh.md).

## Geometry setup and coordinates

Navigation requires a closed geometry, its navigation tables, and initialized
bounding boxes and BVHs. A host setup sequence, given a fully constructed
placed world volume `world`, is:

```cpp
#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"

vecgeom::GeoManager::Instance().SetWorldAndClose(world);
vecgeom::ABBoxManager<vecgeom::Precision>::Instance().InitABBoxesForCompleteGeometry();
vecgeom::BVHManager::Init();
```

Complete geometry setup before tracking. Paths, volume IDs, and acceleration
structures refer to that geometry and must not outlive it or be reused after
it is replaced. Device tracking additionally requires geometry and navigation
data on the device; see [CPU and device use](#cpu-and-device-use).

NavView positions, directions, and returned normals are global. Directions
must be unit vectors; initialization and direction changes validate them but
do not normalize them. Distances and coordinates use the same length unit as
the loaded geometry; the interface performs no unit conversion.

## Track state and ownership

NavView borrows four caller-owned objects:

| Object | Meaning |
| --- | --- |
| Current `NavigationState` | Current touchable path and boundary state. |
| Next `NavigationState` | Scratch path prepared by a boundary query, before full relocation. |
| Position | Mutable global `Vector3D<Precision>`. |
| Direction | Mutable global unit `Vector3D<Precision>`. |

```cpp
#include "VecGeom/navigation/NavView.h"

vecgeom::NavView::NavState current, next;
vecgeom::NavView::Real3 position{0, 0, 0};
vecgeom::NavView::Real3 direction{0, 0, 1};
vecgeom::NavView view(current, next, position, direction);
```

The current and next states must be distinct objects, and all four objects
must outlive the view. Each independently tracked particle needs its own
mutable state. Constructing a view only binds references; it neither locates
the track nor resets an existing state. Recreating a view over the same objects
preserves their contents.

`NavView::Real` is `Precision`, `Real3` is `Vector3D<Precision>`, and
`FindResult` is `NavFindResult`. `NavState` follows the `VECGEOM_NAV` build option
(`index` or `tuple`). `OpaquePath` is the corresponding `OpaqueNavPath` value;
it identifies a touchable in this geometry, not a portable serialized path.
Keep its representation opaque to application code.

The view does not own a cached safety, step distance, normal, or
`NavFindResult`. Retain returned values in the caller when needed.

## Initialization

Both overloads replace the position, direction, and current state and clear
the next state.

### Locate from a position

```cpp
view.Initialize(vecgeom::unknown_path, position, direction);
```

This searches from the world for the enclosing path. Positions inside, on a
boundary, or outside the world are accepted. Check `IsOutside()` afterwards
before querying distances or volume IDs. This is a point-location operation;
the following directional boundary query determines the next crossing.

The current implementation obtains the world through the host GeoManager.
For device initialization, use the options in
[CPU and device use](#cpu-and-device-use).

### Restore a known path

```cpp
vecgeom::FullPath saved{view.GetOpaquePath(), view.IsOnBoundary()};
// Later, with the matching position and direction:
view.Initialize(saved, position, direction);
```

`FullPath` contains an opaque path and a boundary flag (false by default).
Initialization from it performs no location search. The caller must provide
the correct path for the position: the position must belong to that volume
and not to one of its daughters, subject to the boundary convention.

`GetWorldPath()` identifies the world itself; it does not locate an arbitrary
point within its daughters. `GetOutsidePath()` represents an outside or
uninitialized path. Restoring an outside path is allowed, but navigation
queries require a subsequent initialization inside the geometry.

## Safety and boundary queries

### Safety

`FindSafety(max)` returns a conservative isotropic distance to the nearest
boundary, clamped to `[0, max]`. It requires `max > 0`, a track inside the
world, and a current boundary flag of false. Zero is a valid result, including
when the position is numerically on a surface despite that flag.

A displacement strictly within the safety sphere remains in the current
volume. Safety is independent of direction and is useful for bounded curved
or transverse displacements. It is measured from the query position and is
not retained or updated by NavView as the particle moves.

### Next boundary

`FindNextBoundary(max)` searches along the current
direction, subject to a positive step limit. The track must be inside the
world, but may be on a boundary. The query leaves the current position and
path unchanged and prepares the next state.

The returned [`NavFindResult`](../VecGeom/navigation/NavFindResult.h) classifies
the step:

| `GetKind()` | Meaning | Caller action |
| --- | --- | --- |
| `hit` | A boundary at a positive distance. | Read `GetDistance()`, then move to and cross that boundary. |
| `miss` | The search is limited by `max`. | Move internally by the permitted physics step, at most `max`. |
| `reentrant` | A zero-distance boundary transition or relocation. | Use `MoveToBoundary(0)` and handle the crossing. |
| `error` | An invalid boundary distance. | Apply the application's error/recovery policy. |

`GetDistance()` is valid only for `hit`. A miss does not store the physics
limit for later retrieval; retain `max` in the caller. `error` is not a comprehensive
overlap diagnostic: some wrong-side cases trigger zero-distance relocation.

The current BVH implementation can report `miss` when a boundary lies exactly
at `max`. Do not infer a boundary transition from distance equality. Query
again before a later crossing instead of reusing a miss as a boundary result.

## Moving and crossing

Movement and relocation are separate operations:

| Method | Preconditions and effect |
| --- | --- |
| `MoveInternal(step)` | Advance a positive distance along the current direction without crossing a boundary. Keep the current path and clear its boundary flag. The caller must establish the permitted distance. |
| `MoveInternal(newPosition)` | Set a global position strictly within the current safety sphere. Keep the path, clear the current and next boundary flags. No location search or safety check is performed. |
| `MoveToBoundary(step)` | Use the distance from the latest hit. Advance the position and set the current boundary flag; the current path still identifies the volume before crossing. |
| `CalcNextNormal()` | Compute the global normal pointing from current toward next, after moving to the boundary and before crossing. See [Boundary normals](#boundary-normals). |
| `CrossBoundary()` | Adopt the prepared next state, complete relocation through coincident boundaries, and clear the next state. The position is unchanged. |
| `ChangeDirection(newDirection)` | Set a unit global direction. Clear next only in the interior; preserve the prepared next state at a boundary. Keep position, current path, and current boundary flag. |

After a crossing, `IsOutside()` indicates whether the track left the world.
Otherwise the path and volume IDs identify the destination volume. The
boundary flag remains set until an internal move clears it; a safety query
is therefore not the next operation immediately after crossing.

The next state is a *partial* relocation result. A daughter hit enters that
daughter; an exit may pop several ancestor levels. A later relocation can
find a sibling or descend through coincident daughter boundaries. It is not
a second independently located particle state.

### Straight-line step example

This host example performs one step and transmits through a boundary. Geometry
and track initialization are assumed complete. Applications insert their own
boundary process where indicated. A distance-only caller uses
`FindNextBoundary(maxStep)` and omits the normal query.

```cpp
#include "VecGeom/navigation/NavView.h"
#include <stdexcept>

void AdvanceOneStep(vecgeom::NavView &view, vecgeom::Precision maxStep)
{
  if (view.IsOutside()) return;
  using Kind = vecgeom::NavFindResultKind;
  auto result = view.FindNextBoundary(maxStep);
  switch (result.GetKind()) {
  case Kind::miss:
    view.MoveInternal(maxStep);
    break;
  case Kind::hit:
    view.MoveToBoundary(result.GetDistance());
    [[fallthrough]];
  case Kind::reentrant: {
    auto normal = view.CalcNextNormal();
    // Apply the application's boundary process using normal.
    view.CrossBoundary();
    break;
  }
  default:
    throw std::runtime_error("invalid navigation boundary result");
  }
}
```

For reflection or another direction change at the boundary, `ChangeDirection`
preserves the prepared next state. The normal continues to point from current
toward that next state, even if the new direction points back into current.
The application can call `FindNextBoundary` again to follow the changed
trajectory without crossing. Alternatively, crossing with the retained next
state and then searching again can produce a zero-distance crossing back.

### Query lifetime

Each boundary search replaces the next state. Initialization and crossing
clear it; a direction change clears it only in the interior. After an internal
move, a fresh search is the straightforward way to prepare the next boundary
operation: previous distances are relative to the previous position and are
not reduced automatically. The scalar `MoveInternal(step)` overload does not
clear the stored next path, so its presence is not evidence that a saved
distance still matches the current position.

Avoid changing the borrowed position, direction, or states behind the view
while relying on a previous query. NavView checks the workflow but does not
verify every geometric precondition or associate a result with a query ID.

## Boundary normals

`CalcNextNormal()` computes a unit normal in global coordinates, pointing from
current toward next. "Next" identifies the state transition prepared by
`FindNextBoundary`; it does not mean the current particle direction. The normal
can therefore be queried before or after changing direction at the boundary,
with the same result while the point and current/next states are unchanged.

Call it after `MoveToBoundary` and before `CrossBoundary`. Both `hit` and
`reentrant` queries can prepare a crossing; use `MoveToBoundary(0)` for the
latter. The point must be at a surface for which the selected solid supplies
a normal, and current and next must represent distinct paths. A zero-distance
relocation from a wrong-side point need not satisfy that surface requirement.

The view forwards to the single `BVHNavigator::ComputeNextNormal` method:

| Transition | Normal convention |
| --- | --- |
| Current solid to an ancestor or outside the world | Outward normal of the current solid. |
| Current to a daughter | Negated outward normal of the entered daughter. |
| Current solid exit that will relocate into a sibling or another branch | Outward normal of the current solid, computed before relocation. |

The solid's `Normal` method determines the normal at edges and corners. The
navigator converts it to global coordinates and applies the sign above;
it does not flip the normal to follow the particle direction. No additional
boundary search is performed.

NavView, NavigationState, and NavFindResult do not cache a normal. Store the
returned vector in the caller if it is needed after `CrossBoundary`, which
replaces current and clears next. Once current has been replaced, it is too
late to recompute this transition's normal through the view. A new boundary
query describes a new transition and can return the opposite normal when
crossing back.

`BVHNavigator::ComputeNextNormal` must be called **before relocation**. Pass
exactly the candidate next state prepared by `ComputeStepAndNextVolume`, with
the point advanced to the returned boundary endpoint. Neither
`RelocateToNextVolume` nor `RelocatePoint` may have modified that candidate.
A fully relocated next state is outside this method's contract: the candidate
encodes which solid supplied the boundary, and relocation can replace it with
a sibling or descend through coincident surfaces. Save the computed normal
in the caller before relocating, including when boundary processing needs the
destination material first. `NavView::CalcNextNormal()` enforces the same
ordering by requiring the query before `CrossBoundary()`.

If the selected solid cannot supply a valid surface normal, the BVH method
returns false and leaves its output unspecified; NavView raises a runtime
error (an assertion on device). This includes a candidate next state ending
at an assembly, which has no surface normal of its own. The normal query does
not resolve assembly descendants. The interface returns only the normal;
there is no surface-hit information or `leftBehind` certificate.

## State accessors

| Method | Meaning and lifetime |
| --- | --- |
| `IsOutside()` | True for an outside or uninitialized current path. Check this before distance or volume-ID queries, including after a world exit. |
| `IsOnBoundary()` | Current navigation boundary flag, not a new geometric classification of the point. It does not override an outside state. |
| `GetLogicalVolumeId()` | Logical volume ID for material or region lookup; requires an inside path. |
| `GetPlacedVolumeId()` | Placed volume ID at the current path's top; requires an inside path. Use the full path when touchable context matters. |
| `GetOpaquePath()` | Const reference to the current path value. Copy it to retain a snapshot. |
| `GetPosition()`, `GetDirection()` | Const references to the borrowed global position and direction. Copy them when a later move must not change the observed values. |

Volume IDs and paths belong to the loaded geometry. The view exposes no
public accessor for its next state; applications needing direct control of
that state can use the BVH interface.

## Direct BVHNavigator interface

`BVHNavigator` exposes static host/device methods; `IndexedBVHNavigator` is an
alias for it. Callers manage distinct current/next states and position updates
themselves. Step methods return a scalar distance and do not move the supplied
global point. Use an inside current state, a unit direction, and a positive
limit for step queries.

| Method | Purpose and coordinate frame |
| --- | --- |
| `LocatePointIn(volume, point, path, top, exclude = nullptr)` | Extend a path from the parent of `volume` to its deepest containing daughter. The point is in the parent's frame. `top` requests a containment check of `volume`; `exclude` skips a volume in the first daughter query. |
| `LocatePointInNavState(localPoint, path, top, exclude = nullptr)` | Descend from the current path top using a point in that top volume's frame. The top volume must exist. |
| `RelocatePoint(localPoint, path)` | Climb and descend after leaving the path top. The input point is in the old top's local frame; the path is updated. |
| `ComputeSafety(globalPoint, state, limit)` | Isotropic safety query; outside returns infinity. `limit` defaults to infinity and is an accuracy/search bound, not the strict output clamp supplied by NavView. |
| `ComputeStepAndNextVolume(globalPoint, globalDirection, limit, current, next)` | Compute a distance-only step and partial next state. |
| `ComputeNextNormal(globalPoint, current, next, normal)` | At the boundary endpoint, return validity and write the global normal from current toward next. Requires the candidate next state from `ComputeStepAndNextVolume`, before relocation. The output normal is unspecified on failure. |
| `RelocateToNextVolume(globalPoint, globalDirection, state)` | Complete relocation of the partial next state at the boundary endpoint. |
| `ComputeStepAndPropagatedState(globalPoint, globalDirection, limit, current, next)` | Compute a step and fully relocate the output state in one operation. No boundary-information output is provided. |
| `ComputeStepToApproachNextVolume(globalPoint, globalDirection, limit, state)` | Approach daughter bounding boxes without changing state. It does not include the current solid's exit and cannot replace a full boundary query. |

For the split stepping interface, use this sequence:

1. Call `ComputeStepAndNextVolume` with distinct current and next states.
2. Advance the global point by the returned step. The next state's boundary
   flag distinguishes a geometry transition from a physics-limited step.
3. At a boundary, call `ComputeNextNormal` if needed, check its return value,
   and retain the normal. Current and the candidate next must still be the
   states from that step query, before relocation.
4. Complete relocation with `RelocateToNextVolume` on next. Outside states
   need no further relocation. Inspect the destination material and use the
   saved normal as needed, then adopt next as current.

`ComputeStepAndPropagatedState` is an alternative for callers that want the
relocated output immediately and do not need this normal query. Its output
cannot be passed to `ComputeNextNormal`: use the separate step, normal, and
relocation calls above when a normal is required.

BVH navigation uses tolerance-scale boundary handling internally
(`kBoundaryPush = 10 * kTolerance`). Preserve the returned distance and state
together instead of adding an application displacement to the boundary point
before a normal query. A boundary endpoint need not be on an ideal surface to
machine precision.

## CPU and device use

NavView operations and BVH tracking use the same navigation code on CPU and
device. Geometry, navigation tables, and BVHs must be initialized in the
address space where the query runs. Host setup for device geometry uses
`CudaManager::LoadGeometry`, `CudaManager::Synchronize`, and
`BVHManager::DeviceInit`; the
[CUDA navigation test](../test/navigation/NavView.Box.test.cu) and its
[host fixture](../test/navigation/NavView.Box.test.cpp) show the complete setup.

`Initialize(FullPath, ...)` works with an already valid path on either side.
The current `Initialize(unknown_path, ...)` implementation references the host
GeoManager, so use it on the host. For device point location, clear a current
state and call `BVHNavigator::LocatePointIn` with the device world pointer and
the point in the world's parent frame, then construct the view over that state
and a separate cleared next state.

NavView workflow validation reports runtime errors on the host and assertions
on the device. Direct BVH methods rely on their caller preconditions and
assertions; the boolean return of `ComputeNextNormal` reports normal-query
failure without NavView's exception handling.

## Compatibility and examples

`FindNextBoundary(max)` and the BVH stepping methods retain their ordinary
signatures and behavior. `NavFindResult` remains the distance/kind result from
that query. Normal computation adds no work or storage to stepping; callers
invoke `CalcNextNormal()` or `ComputeNextNormal` only when they need a normal.
`CalcNextNormal()` replaces the previously unimplemented `CalcNormal()` stub.

AdePT's volume navigator alias can use the same sequence without changing its
step call:

```cpp
auto step = AdePTNavigator::ComputeStepAndNextVolume(
    position, direction, limit, current, next);
position += step * direction;
if (next.IsOnBoundary()) {
  vecgeom::Vector3D<vecgeom::Precision> normal;
  bool valid = AdePTNavigator::ComputeNextNormal(position, current, next, normal);
  if (!next.IsOutside()) {
    AdePTNavigator::RelocateToNextVolume(position, direction, next);
  }
  // Inspect next's material and consume the saved normal only if valid.
}
next.CopyTo(&current);
```

For field propagation, use the accepted boundary endpoint and its matching
current/candidate-next states before relocation. This interface does not change
field or surface-navigation
wrappers. Existing AdePT distance-only calls need no changes.

The [Box navigation tests](../test/navigation/NavView.Box.test.cpp) cover
initialization, safety, internal movement, direction changes, zero-distance
crossings, and normals. The
[FourLevels test](../test/navigation/NavView.FourLevels.test.cpp) exercises
location in a transformed hierarchy. For transport benchmarking, see
[BVHNavigationBenchmark](bvh_navigation_benchmark.md).
