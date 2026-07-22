# VecGeom v2.1.0 Release Notes

Released: 22nd June 2026

This release collects the post-2.0.0 development since the 5th December 2025
release. It focuses on stronger shape contracts, broad scalar navigation
cleanup, new tessellated and half-space capabilities, improved GPU support, and
integration updates for Geant4, ROOT, and downstream VecGeom users.

Below is a high-level summary of the main areas.

## Overview
- Added a replayable helper-based shape-contract test framework with strict
surface checks, manual edge cases, deterministic sampling, and hot-cache
benchmarking.
- Rewrote tessellated solid navigation around compact BVH-backed data with GPU
support and adaptive safety.
- Added a ROOT-compatible half-space primitive for use as a Boolean CSG
operand, including CPU/CUDA kernels, ROOT conversion, C++ export support, and
finite-body validation.
- Added optional surface-hit metadata for distance queries, implemented first
for cone and used to make polycone section hand-off more robust and faster.
- Cleaned and scalarized navigation kernels across the solid implementations,
removing legacy vector-mask plumbing from scalar paths while preserving active
host SIMD helper paths where they are still useful.
- Strengthened surface, grazing, and boundary conventions across many solids,
then made strict generated surface checks mandatory for registered
ShapeContractTest cases.
- Removed obsolete navigation-state infrastructure and improved guidance for
NavStateIndex/NavStateTuple memory choices in large geometries.
- Modernized build, documentation, CI, warning-cleanup, GTest, and CDash
tooling.

## Testing & Validation Infrastructure
- Introduced the helper-based `ShapeContractTest` workflow:
  - reusable families for contracts, normals, surface behavior, DistanceToIn,
    DistanceToOut, safeties, hit consistency, and manual edge cases;
  - one replayable runner with `fast`, `medium`, and `slow` tiers;
  - explicit `seed`, `stream_id`, `npoints`, and `replay_index` arguments for
    reproducing sampled failures;
  - deterministic per-stream RNG support and structured shape-check results;
  - per-solid sampling configuration and explicit per-solid tolerance policy;
  - documentation in `docs/shape_testing.md`.
- Added a `ShapeContractTest -benchmark` mode for hot-cache timing of the same
solid factories, sample sets, replayed rays, and manual edge cases used by the
correctness helpers.
- Printed shape-contract replay vectors at full precision to make sampled
failures reproducible across build types.
- Added generated strict surface checks covering finite DistanceToOut from
surface starts, shallow inward/outward surface rays, exact tangential
material-continuation cases, and the rule that tested surface rays must not
produce both DistanceToIn and DistanceToOut as zero.
- Added and expanded manual edge-case coverage for boundary/topology cases in
cone, tube, cut tube, polycone, generic polycone, tessellated, extruded,
Boolean, SExtru, orb, sphere, Hype, ellipsoid, paraboloid, trapezoid, Trd,
torus2, tetrahedron, half-space Boolean cases, and others.
- Added GoogleTest infrastructure through CMake and converted/added selected
core tests.
- Added CTest coverage for torus2 and coaxial-cone unit tests.

## New APIs, Interfaces
- Added `SurfaceHitView` and `SurfaceHitDispatch`:
  - optional distance-query metadata can report an opaque shape-local surface
    code and, when requested, the outward normal at the actual hit point;
  - cone distance queries can report z-cap, conical, and phi-plane hit bits;
  - polycone DistanceToOut uses cone hit codes to distinguish real exits from
    internal section hand-offs without repeated full section classification;
  - safety queries are intentionally not part of the surface-hit API.
- Added VecGeom-owned `Min`/`Max` forwarding in `Math.h`, exposed remaining
VecCore math wrappers consistently through the `vecgeom` namespace, and cleaned
shared CPU/CUDA code to use VecGeom math aliases.
- Exported VecCore backend feature macros through VecGeom targets so downstream
projects see the same backend configuration as the VecGeom build.
- Replaced fixed `AlignedBase` alignment with a configure-time probe of the
selected VecCore backend alignment and added
`VECGEOM_ALIGNEDBASE_ALIGNMENT_OVERRIDE` for cross-compilation.

## New Half-Space Boolean Primitive
- Added `HalfSpaceStruct`, `UnplacedHalfSpace`, `PlacedHalfSpace`,
`SpecializedHalfSpace`, `HalfSpaceImplementation`, and `HalfSpace.h`.
- A half-space is an infinite plane-bounded solid intended for use as a Boolean
operand. Raw half-spaces are rejected as placed worlds or daughters unless the
full placed root expression is finite.
- Implemented scalar CPU/CUDA kernels for Contains, Inside, DistanceToIn,
DistanceToOut, SafetyToIn, SafetyToOut, and Normal.
- Added ROOT conversion to and from `TGeoHalfSpace`, C++ export support, CUDA
copy support, `ESolidType::halfspace`, `shape_testHalfSpace`, and
`BoxMinusHalfSpaceUnionBenchmark`.
- Added recursive finite-body validation for placed CSG expressions:
  - union requires both operands finite;
  - intersection is finite if either operand is finite;
  - subtraction is finite if the left operand is finite.
- Extended Boolean surface sampling for finite Boolean results containing
half-spaces and added shape-contract cases for box/tube/union half-space
subtractions.
- Geant4 Boolean conversion now returns `nullptr` for trees containing
half-space children instead of constructing unsupported Geant4 Boolean solids.

## Tessellated, Extruded & Mesh Support
- Rewrote tessellated navigation around a compact `TessellatedStruct` with flat
tessellation data suitable for GPU copying.
- Tessellated solids now use BVH-backed Contains, Inside, DistanceToIn,
DistanceToOut, SafetyToIn, and SafetyToOut on CPU and CUDA.
- Added generic BVH construction from arbitrary leaf bounding boxes plus
callback-based ray-intersection and safety traversal hooks.
- Added priority-queue-based BVH safety traversal and leaf-box SafetySqr helpers
for tessellated adaptive safety.
- Added OBJ import support for tessellated initialization, TGeo <-> VecGeom
tessellated conversion support, and the ability to benchmark polyhedra through
the tessellated path.
- Added `VECGEOM_NO_WRONGSIDE_CONV` to allow external clients to opt out of
extra tessellated wrong-side convention checks where that overhead is not
needed.
- Fixed tessellated step-limited navigation: when no intersection is found up
to `stepMax`, tessellated DistanceToIn now returns `stepMax` instead of
infinity, avoiding navigator-level zero-step stalls.
- Fixed tessellated shallow surface entries by using typed distance tolerance
for facet parallel checks and by returning zero for current-facet inward
surface starts when the positive-root path skips the valid surface entry.
- Fixed GDML middleware closure for tessellated and multiunion solids so they
are fully initialized after file import.
- Cleaned extruded/tessellated helper scalar interfaces.
- Enabled CUDA copy support for `UnplacedExtruded`, including deep-copying the
embedded tessellated runtime data and preserving the SExtru GPU representation
where the host object uses the simple-extruded path.

## Solids / Geometry
- Broad scalar navigation cleanup:
  - replaced residual `Mask_v`, `Bool_v`, `Inside_v`, `MaskedAssign`, and
    vector-style output plumbing with scalar `bool` / `Inside_t` decisions in
    scalar navigation paths;
  - preserved active Vc/vector helper paths where they still provide measured
    acceleration, notably quadrilateral/plane and ABBox-style batch helpers;
  - removed obsolete vector helper wrappers and unused Boolean-minus
    experimental headers/tests.

- Cone
  - Fixed phi-boundary classification for phi-section cones.
  - Fixed thin-shell DistanceToOut z-edge handling.
  - Fixed narrow-phi same-boundary root handling in DistanceToIn.
  - Fixed degenerate closing-ring normals and entry handling.
  - Added surface-hit metadata bits for z, conical, and phi hits.
  - Accepted inner conical tangents with material continuation as zero-distance
    entries.
  - Cleaned and scalarized cone hot paths and documented cone utilities.

- Tube and CutTube
  - Scalarized tube and cuttube wrapper/kernel paths and refreshed Doxygen.
  - Fixed cuttube DistanceToIn for a grazing cut-plane surface topology.
  - Fixed tube shallow/grazing exits, including phi-plane negative roots and
    tangent/outward outer-cylinder starts.
  - Fixed tube cap surface entries and inner-cylinder tangential material
    continuation.
  - Fixed cuttube shallow cut-plane entries/exits and reused local cut-plane
    signed distances/projections in corrected paths.

- Polycone and GenericPolycone
  - Fixed classic polycone failures for CMS-like, sharp-jump, alternating, and
    near-repeated-z profiles.
  - Fixed repeated-z hand-offs, shared end-plane ownership, degenerate closing
    rings, internal section cap classification, and HEC liquid-argon polycone
    surface classification.
  - Added exact outside SafetyToIn for non-convex classic polycone profiles via
    a local `(r,z)` contour search.
  - Used cone surface-hit codes in specialized polycone DistanceToOut to avoid
    repeated section Inside probes on z hand-offs.
  - Fixed generic-polycone shared-section and surface-boundary behavior,
    including DistanceToIn, DistanceToOut, SafetyToIn, SafetyToOut, normals,
    and surface sampling.
  - Added contract and manual replay coverage for polycone boundary cases.

- Polyhedron
  - Scalarized polyhedron control flow and removed misleading scalar wrapper
    layers.
  - Made `VECGEOM_QUADRILATERAL_ACCELERATION` configuration reliable for Vc
    builds.
  - Aligned accelerated quadrilateral/plane predicates with scalar tolerance
    behavior for grazing and boundary-sensitive cases.

- Boolean solids
  - Scalarized Boolean kernels where vector-mask plumbing was unnecessary.
  - Fixed placed-operand transform handling in normal and safety selection.
  - Reworked subtraction DistanceToIn boundary walking so internal pushes are
    used only to continue the search while reported distances remain geometric.
  - Fixed subtraction surface exits involving negative right-operand
    DistanceToIn candidates.
  - Expanded Boolean contract coverage for transformed operands, nested trees,
    shared/near-shared faces, tangent contacts, polyhedron-left subtraction, and
    half-space Boolean cases.

- Trd, Trapezoid, Box and Parallelepiped
  - Scalarized Trd, trapezoid, box, and parallelepiped-style paths and
    documented the kernel contracts.
  - Fixed Trd shallow grazing entries and corrected Y-side tolerance for
    Y-dominant Trd faces.
  - Fixed trapezoid tolerated side-plane DistanceToOut exits and the
    parallelepiped-like trapezoid constructor cache initialization.
  - Added a Vc PlaneShell DistanceToOut helper used by trapezoid exits while
    keeping scalar behavior unchanged.

- Sphere, Orb, Torus and Hype
  - Fixed sphere grazing DistanceToIn roots, shallow surface contracts, inner
    tangential material continuation, and full-theta SafetyToIn performance.
  - Fixed orb grazing/shallow surface DistanceToIn/DistanceToOut conventions
    and optimized orb distance kernels by reusing squared radius and radial
    projection terms.
  - Fixed torus boundary conventions for exact/near surface starts, grazing
    roots, phi-boundary zero-distance handling, and quartic derivative-side
    validation after refinement.
  - Optimized torus sector safeties by avoiding Wedge value copies.
  - Fixed Hype surface boundary contracts, cap tolerance ownership, and
    tangential material continuation; optimized DistanceToIn root work.

- Ellipsoid, Paraboloid, Tet and elliptical solids
  - Fixed ellipsoid shallow side-surface entries and scalarized/documented
    ellipsoid kernels.
  - Fixed Paraboloid side-surface normal assignment, shallow/grazing side
    entries, cap-edge manual cases, and optimized Normal by avoiding unnecessary
    parabolic normal construction for pure z-plane queries.
  - Replaced tetrahedron distance navigation with a convex four-plane slab
    algorithm using local signed plane invariants and tolerance-scale clamps.
  - Scalarized and documented elliptical tube and elliptical cone navigation.
  - Fixed elliptical cone grazing DistanceToIn.

- SExtru, MultiUnion and other shapes
  - Fixed concave SExtru wrong-side, reentrant-notch, side/cap surface, and
    safety behavior.
  - Optimized concave SExtru safety checks by combining winding and nearest-edge
    safety in one pass with cheap XY extent rejection.
  - Fixed MultiUnion bounding-box refresh after `Close()` and normal dispatch
    for transformed components.
  - Cleaned scaled-shape, ImplAs, PlanarPolygon, Plane, GenericKernels, and
    normal-validity helper signatures as part of the scalar API cleanup.

## Navigation & Surface Model
- Removed `NavStatePath` from VecGeom and kept the GPU-capable representations:
`NavStateIndex` and `NavStateTuple`.
- Made the navigation-table builder and validator independent of NavStatePath
by using a lightweight stack-based reference traversal helper.
- Made `NavStateTuple` with depth 4 the default navigation state and documented
the NavStateIndex/NavStateTuple table-layout tradeoffs.
- Added navigation-table size guidance:
  - configurable `VECGEOM_NAVTABLE_WARN_MEMORY_MB`;
  - cheap index-size guidance in normal tuple builds;
  - opt-in `VECGEOM_NAVTABLE_RECOMMEND` for exact tuple-depth/index
    recommendations.
- Removed obsolete `NavStatePool`; internal users now use ordinary containers
of fixed-size `NavigationState` objects and explicit size/capacity checks for
cached state files.
- Removed legacy NavigationState factory/release/size helpers in favor of
direct construction, copy, and `sizeof(NavigationState)`.
- Removed user-configurable custom navigation pushes from BVHNavigator and
LoopNavigator. Only `kBoundaryPush` remains for boundary and relocation
decisions.
- Added the navigation-view API with tests for boundary-distance behavior.
- Fixed CUDA logical-volume construction so CPU navigation-helper pointers are
left null on device.
- Fixed generated navigation specializer output to use the common
NavigationState Push API.
- Added a separate `ComputeSurfaceSafety` call for the surface model so
`BVHSurfNavigator` keeps surface-safety semantics while solid `BVHNavigator`
continues using solid safety semantics.

## Build, Configuration, CI & Tooling
- Updated CMakeGitVersion to provide a fallback version for shallow clones,
avoiding installed version strings of `0.0.0` when tags are unavailable.
- Marked support for CMake 4.1 in the version tooling.
- Migrated Doxygen generation to CMake's `FindDoxygen` /
`doxygen_add_docs`, retiring the manually managed Doxyfile infrastructure.
- Added formatting and spell-check tooling with GitLab CI integration for
changed files.
- Migrated CDash submissions to the new CERN instance.
- Fixed warning and CI issues for Clang 16/19, GCC 16, variable-length arrays
in tests, and non-PIC static GTest packages.
- Improved GoogleTest discovery and fallback handling.
- Fixed IWYU issues in VecCore-facing headers and avoided header-level
`using namespace`.
- Made VecGeom vector Min/Max overload lookup independent of local VecCore
imports.
- Moved aligned bounding-box batch helper kernels from `BoxImplementation.h` to
`VecGeom/management/ABBoxImplementation.h`, clarifying ownership of ABBox
navigation/acceleration helpers.

## Documentation
- Added or refreshed Doxygen for many scalarized kernel headers, including box,
cone, tube, cuttube, polycone, generic polycone, polyhedron, Trd, trapezoid,
sphere, orb, torus, Hype, ellipsoid, paraboloid, tetrahedron, SExtru,
extruded, elliptical tube, elliptical cone, half-space, and related helpers.
- Documented Stopwatch timing semantics: `Elapsed()` uses a monotonic steady
clock, `CpuElapsed()` uses process CPU time, and the class is host-side even
when included from CUDA translation units.
- Updated `docs/shape_testing.md` to document helper families, replay commands,
strict surface policy, manual edge cases, and CTest registration policy.
- Documented navigation-state table layouts, memory thresholds, and
NavStateIndex/NavStateTuple selection guidance.
