# VecGeom v2.2.0 Release Notes

Released: 2nd October 2026

This release replaces the legacy BVH with IndexedBVH, extends exit-normal
reporting across solids, adds optional Boolean-to-MultiUnion conversion, and
improves navigation correctness and solid-query performance. It also expands
shape-contract testing with a collection of real LHC detector solids.

The changes below are relative to v2.1.1. This release includes source and
binary compatibility changes; dependent libraries and applications require a
clean rebuild, and users of the affected interfaces must migrate as described
below.

## Compatibility and Migration

- Replaced `VecGeom/base/BVH.h` and `BVH<Real_t>` with
  `VecGeom/base/IndexedBVH.h` and `IndexedBVH<Real_t>`. Volume queries belong to
  `BVHNavigator`; `BVHManager::GetBVH()` and its device accessors now return
  IndexedBVH pointers. Do not mix old headers, libraries, or dependent binaries
  with this release. See the [Indexed BVH migration guide](../indexed_bvh.md).
- Revised `SurfaceHitView` to report an optional exit normal and the
  `fLeftBehind` supporting-plane flag. Removed the public opaque surface-code
  interface (`SurfaceCode`, `fSurface`, and `SetSurface`) and the
  `DistanceToIn(..., SurfaceHitView *)` overloads. Existing three-argument
  distance queries remain available. `Clear()` now resets only the flag and
  leaves caller-owned normal storage untouched.
- Updated `NavView` construction to take a shared
  `NavParams<MemSpace::native>` before the current and next states, position,
  and direction. Supply the matching host or device world pointer for
  `unknown_path` initialization, and keep the shared parameters alive for the
  lifetime of the view. Replace `CalcNormal()` with `CalcNextNormal()` and
  `NavView::FindResult` with `NavFindResult`.
- `NavFindResult` no longer has a default constructor. Use `Miss()`,
  `Reentrant()`, or `Error()` for non-hit results, or the positive-distance
  constructor for a hit. Read `GetDistance()` only for a hit.
- Removed the separate original-daughter Safety hierarchy and its subdivision
  tuning fields (`minSafetyCostReduction`, `safetyNodeCost`, `safetyBoxCost`,
  and `safetySolidCost`). Distance and Safety now use the same accepted
  IndexedBVH. Daughter-AABB subdivision remains disabled by default.
- Added numeric configuration macros for the backend, navigation state,
  geometry/BVH precision, external integrations, and surface support. Use
  numeric feature macros in `#if` expressions; the previous presence-based
  feature macros remain as compatibility aliases. CMake backend, navigation,
  and instruction-set selections are normalized to lowercase, including the
  exported `VecGeom_BACKEND` value.

## Geometry Acceleration and Navigation

- Adopted IndexedBVH for daughter-volume navigation, tessellated and extruded
  facets, MultiUnion components, and surface-model acceleration. Flat node,
  index, and bounding-box arrays support CPU and CUDA traversal, with exact
  solid or facet queries performed directly by the query owner.
- Kept bounding boxes conservative when narrowing their precision and kept
  squared bounding-box safeties conservative when converting back to geometry
  precision. Improved construction, traversal ordering, point queries, and
  device storage, with regression coverage for mixed-precision bounds.
- Restored IndexedBVH-backed `BVHNavigatorV` and `BVHLevelLocator` for clients
  using the virtual `VNavigator`/level-locator interfaces, together with
  `BVHSafetyEstimator`.
- Added `NavView::CalcNextNormal()` and `BVHNavigator::ComputeNextNormal()`.
  The unit normal is in global coordinates and points from the current volume
  toward the prepared next state. Query it at the boundary before
  `CrossBoundary()` relocates the track; retain it in the caller if needed
  afterwards.
- Added shared host/device navigation parameters so point-location
  initialization can use a device world pointer without host GeoManager access.
- Fixed daughter relocation after propagated steps, limited relocation
  exclusions to the first search level, and allowed a positive-distance
  re-entry into a non-convex daughter that was just exited.
- Used cached navigation transforms directly and expanded boundary, safety,
  nested-volume, and CPU/CUDA navigation coverage.

## Exit Normals and Composite Solids

- Extended `DistanceToOut(..., SurfaceHitView *)` exit-normal reporting across
  primitive, polycone, polyhedron, tessellated, extruded, scaled, Boolean, and
  MultiUnion solids. A requested normal is written for every finite exit,
  independently of whether that normal defines a supporting plane for the
  whole solid.
- `fLeftBehind` is true only when the complete solid lies behind or on the
  plane through the hit point with the reported normal. A false flag does not
  invalidate the exit normal. With no finite exit, normal storage is left
  untouched. This contract is distinct from the standalone `Normal()` result.
- Preserved local-frame normals for unplaced and local placed-volume exit
  queries, and transformed normals to the containing frame for
  `PlacedDistanceToOut`. Distance-only calls retain their existing interfaces.
- Made MultiUnion navigation and component storage portable to CUDA using
  IndexedBVH and compact component-neighbour data.
- Added opt-in Boolean-to-MultiUnion conversion through `BooleanFactory` or
  `GeoManager::SetBooleanOptimizationThreshold()` before `CloseGeometry()`.
  Eligible finite union groups and left subtraction chains can be converted;
  conversion is disabled by default and preserves intersection/right-subtraction
  grouping.
- Conversion changes concrete solid and placed-volume types. Applications
  enabling it must reacquire placements after compaction. External wrappers
  retaining placements should use the standalone factory before constructing
  the wrapper. ROOT and Geant4 adapters are not opted in automatically. See
  [Boolean conversion to MultiUnion](../boolean_factory.md).
- Added ROOT and surface-model export of converted MultiUnions through regular
  Boolean unions. Reduced repeated classification and safety work in Boolean
  queries, and corrected surface-sampling weights for partially exposed operands.

## Solid Correctness and Performance

- Fixed shallow and near-parallel exits from Box and Trd, Tube z-cap exits,
  Cone cap/phi crossings, and repeated-z Polycone hand-offs. Preserved exact
  section z coordinates during contour reduction to prevent invalid sections
  and crashes.
- Fixed Polyhedron safety blind spots at cutouts and finite faces, inner-edge
  and knife-edge crossings, and shallow repeated-z exits. Removed invalid
  zero-height terminal sections during construction. Cached-outline safeties
  and bounded entry traversal reduce query work while retaining conservative
  distance estimates.
- Fixed GenericTrap twisted-face edge and tangent crossings, incorrect lateral
  normals, and shallow planar exits. Reduced distance-query cost through
  improved root selection and reuse of quadratic terms.
- Corrected Sphere theta-boundary classification, normals, and entry roots,
  including large-radius mirror geometry and shared phi-axis exits. Reduced
  redundant angular checks and normal calculations.
- Fixed bounded-phi Torus entries, thin-ring surface exits, and near-double-root
  quartic handling. Fixed Hype construction/sampling floating-point exceptions,
  inner-apex exits, and cap/hole safeties.
- Fixed Paraboloid apex normals, signed-zero axial exits, and outer-surface
  tolerance consistency; corrected Tet tolerance and approached-entry handling.
- Fixed normal-incidence Extruded entries, concave extrusion exits at reentrant
  vertices, tessellated shared-feature crossings, and shallow SExtru cap exits.
  Used relative tolerance for long polygon edges and improved tessellated
  classification and concave extrusion queries.
- Corrected GenericPolycone normals at section seams and Boolean union exits
  across coincident faces, avoiding repeated internal boundary steps.
- Reduced repeated normalization, classification, divisions, and section
  searches in analytic-solid distance, safety, and normal queries, including
  elliptic solids, Cone, CutTube, Sphere, Tet, Trd, Hype, and polycones.
- Preserved degenerate cone end radii instead of artificially inflating them.
  Updated cone/polycone surface conversion to omit degenerate end faces and
  fixed conical-surface crossings through the apex.

## Testing and Validation Infrastructure

- Added GDML solid-collection input to `ShapeContractTest`, with deterministic
  per-case sampling, single-case replay, and a `-keep_going` option that reports
  all failing sampled case/family pairs before returning failure.
- Added 231 representative solids from ALICE, ATLAS, CMS, and LHCb. Following
  [MR !1602](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1602), their
  CTest registration is enabled by default when `VECGEOM_GDML=ON`. Set
  `VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS=OFF` to skip them; the option is forced off
  when GDML support is disabled.
- Registered all 231 LHC cases at the default medium tier and at the fast tier.
  Six expensive Boolean cases remain excluded from slow-tier CTest registration
  but can be run explicitly. The per-test timeout is 300 seconds.
- Added finite-exit normal checks independent of supporting-plane validity,
  including face, edge, and vertex cases, transformed/scaled solids, and
  equality of distance-only, flag-only, and normal-enabled queries.
- Documented that correct-side safeties must remain useful conservative
  estimates away from the tolerance band. Wrong-side safeties may be zero or
  negative without a prescribed sentinel. Added focused safety-quality tests
  and corrected shallow-ray checker false positives.
- Expanded deterministic GDML replay, nested Boolean, IndexedBVH, CUDA
  transfer, virtual navigator, and multi-level navigation tests, and added
  vector-comparison GoogleTest helpers.

## Build, CI, and Documentation

- Restored single-precision compilation in solid, clipped-extent, and test code.
- Kept CMake package component detection consistent with normalized backend
  selections and retained the `vector_backend` compatibility component.
- Improved compiler-warning portability, switched affected Ubuntu CI jobs to
  a mirror, and limited Jenkins environment output to build metadata.
- Added navigation, IndexedBVH, and Boolean-conversion guides and updated
  subdivision, benchmark, and shape-testing documentation.

## Contributors

We thank the following contributors for development and/or reviews included in
this release:

- Andrei Gheata
- Gabriele Cosmo
- Julien Esseiva
- Philippe Canal
- Sandro Christian Wenzel
- Seth Johnson
- Severin Diederichs
- Tristan Wenzel

We also acknowledge assistance from Anthropic Claude and OpenAI ChatGPT models
in development, testing, documentation, and code review.
