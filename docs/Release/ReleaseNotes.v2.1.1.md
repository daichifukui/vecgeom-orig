# VecGeom v2.1.1 Release Notes

Released: 22nd July 2026

This patch release adds host-side clipped extents and optional split-BVH
construction, improves GPU support for convex extruded solids, and fixes
several geometry, GDML, build, and portability issues found after v2.1.0.

## Geometry and Navigation

- Added conservative host-side clipped-extent queries to unplaced solids,
  including tighter implementations for the supported primitives and Boolean
  volumes.
- Added bounding-envelope and AABB-subdivision utilities as preparation for
  voxelized BVH construction.
- Shared phi-wedge navigation data across polycone sections, reducing
  duplicated state while preserving section behavior.
- Fixed architecture-dependent polycone contour validation.
- Normalized full-phi spans so equivalent angle representations are handled
  consistently.
- Fixed missed Torus2 boundary crossings and strengthened the associated
  boundary checks.
- Fixed a legacy torus corner case and added regression coverage.
- Initialized global convexity consistently for unplaced solids.
- Avoided a floating-point exception in ThetaCone handling and initialized
  `NavTuple` storage consistently.

## Split BVH Construction

- Added optional daughter-AABB subdivision using conservative clipped extents.
  Split boxes map back to their original daughters so locate, distance, Safety,
  and relocation keep the existing navigation semantics.
- Added `Off`, `Fast`, `Balanced`, and `Navigation` subdivision policies. The
  default remains `Off`; `Fast` is the bounded opt-in policy, while `Balanced`
  and `Navigation` remain experimental.
- Applied geometry and cost gates so subdivisions are retained only when their
  tighter boxes are predicted to improve traversal. Distance and Safety may
  select their hierarchies independently.
- Transferred split-box mappings and optional original-daughter Safety
  hierarchies to CUDA while keeping subdivision and heuristic evaluation in
  host initialization.
- Added concurrent subdivision and per-volume BVH construction through the
  standard-thread executor or an application-provided executor.
- Added compact persisted slicing recipes with geometry and configuration
  compatibility checks, plus live reconstruction when a recipe is unsuitable.
- Added documentation and regression coverage for split traversal, bounded
  approach distances, repeated initialization, recipes, executor behavior,
  host/device mapping, and navigation corner cases.

## Tessellated and Extruded Solids

- Made convex-extruded tessellated sections directly copyable to CUDA devices
  using contiguous facet storage.
- Retained packed host SIMD navigation for tessellated sections while using a
  compact scalar representation on devices.
- Removed the obsolete internal tessellated-cluster helper after migrating its
  active host functionality into `TessellatedSection`.

## GDML and Integration

- Fixed GDML Boolean import so the first operand's transform is preserved.
- Added a focused GDML regression test for transformed first operands.
- Updated the Geant4 project URL to its current official address.

## Build, CI, and Portability

- Fixed the fallback version used by source archives without Git metadata.
- Made fork pipelines fetch canonical upstream tags before deriving the
  version.
- Normalized project and system include syntax across the source tree.
- Removed non-ASCII source characters that caused tooling portability issues.
- Fixed macOS warnings in the BVH navigation benchmark.

## Testing and Benchmarks

- Added a GDML-based BVH navigation reference benchmark with CPU and CUDA
  implementations and accompanying documentation.
- Added focused tests for clipped extents, AABB subdivision, convexity,
  polycone profiles, torus boundary cases, and the
  `BVH::Intersect<false>` path.
- Extended shape-contract coverage for extruded, polycone, and Torus2 edge
  cases.
