# BVH Navigation Benchmark

This note documents the workflow for `BVHNavigationBenchmark`, a GDML-based
reference and timing tool for VecGeom navigators.

The benchmark is intended to be merged before BVH implementation changes. Its main
purpose is to record the behavior of the current `BVHNavigator` on a geometry,
then replay the same tracks on another branch to detect any navigation output
change. It also measures transport, safety, and distance calls separately on
CPU and, when available, GPU.

## Scope

Use this benchmark for:

1. comparing a BVH-navigation branch against a reference produced on `master`,
2. detecting changes in transported track states, step lengths, safety values,
   and boundary normals,
3. checking whether another navigator follows the same reference behavior,
4. timing full transport and independent safety/distance calls,
5. replaying one failing track or one failing stored step.

Two transport workflows are available. The default `navigation` workflow calls
Safety and distance for every iteration, preserving the original broad
navigation workload. The `physics` workflow uses limited Safety to avoid
distance calls for free flights that cannot reach a boundary. An independent
`-safetyBoundaryCheck 1` regression validates that Safety never exceeds the
linear distance to the next boundary during propagation.

The default regression workflow uses `-navigator indexed_bvh` on both sides. Other
navigators can intentionally be checked against the same persisted BVH
reference to prove that the benchmark catches behavioral differences. Such
cross-navigator differences are not automatically benchmark bugs; they are
diagnostics to be investigated separately.

## Build

Configure VecGeom with GDML support. Use a CUDA-enabled build when GPU replay
and timings are needed.

```bash
cmake -S . -B <build-dir> -DVECGEOM_GDML=ON
cmake --build <build-dir> --target BVHNavigationBenchmark
```

The executable is:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark
```

## Reference Workflow

Generate the reference from the branch that defines the expected behavior,
normally `master`:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -ntracks 100000 \
  -maxSteps 128 \
  -seed 12345 \
  -refout <geometry>.bvhnav.ref \
  <geometry.gdml>
```

Then switch to the branch under test, rebuild, and replay the same reference.
For correctness checks, use the default `-repeat 1`:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.bvhnav.ref \
  <geometry.gdml>
```

The reference contains the selected navigator name, generated track starts,
directions, transport step-limit model, and either full per-step outputs or
compact per-track digests, depending on the selected reference format. The
replay run recomputes the same operations with the currently selected navigator
and fails if any recorded output changes outside the configured tolerances.

The default reference format is `auto`: generated references with more than
100000 tracks use the compact format, while smaller generated references use
the full format. Use `-refFormat full` to force a full per-step reference, for
example when independent safety/distance call benchmarks or CUDA per-step
replay must run from the same file. Use `-refFormat compact` to force a compact
reference for smaller studies. Compact references hash exact paths, states,
boundary/output flags, and transport inputs, and store a tolerant per-track numeric checksum for transport
distances. Boundary normal values are intentionally validated only by full
references; a compact mismatch should be replayed with a full reference when
exact per-step diagnostics are needed.

Full references also store a dedicated limited-Safety input and result for
every non-boundary step. This is required because the Safety API guarantees
accuracy only within the supplied limit; a result produced with another limit
is not a valid raw oracle. Full references written before this data was added
remain readable, but their independent Safety benchmark is skipped.

In the default mode, comparison errors do not stop the benchmark immediately.
The benchmark continues through all enabled CPU and GPU checks, prints timing
records, reports the accumulated error counts in `benchmark_result`, and then
returns a non-zero exit code if any error was found. Structural setup failures,
such as an unreadable GDML file or a reference that cannot be reconstructed,
still stop the run because later measurements would not be meaningful.

Use the same GDML file, length scale, navigation-state configuration, and build
precision for reference generation and replay. A reference generated with tuple
navigation state depth 4 should be replayed with the same state configuration.

`-repeat` is a timing control, not a correctness control. Increasing it repeats
GPU transport and the independent CPU/GPU call timing loops; the host reference
replay remains one correctness pass. It should not change mismatch counts or
replay coverage. Use `-repeat 1` when debugging failures, and use a larger value
only for performance tables.

## Transport Step Limits

The default `-stepModel uniform` draws each deterministic transport limit
uniformly from `[stepMin,stepMax]`. This preserves the original benchmark
workload and is useful for broad coverage across distance scales.

Use `-stepModel exponential` for a physics-like workload:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -stepModel exponential \
  -stepMean 1.0 \
  -ntracks 100000 \
  -maxSteps 128 \
  -refout <geometry>.physics.bvhnav.ref \
  <geometry.gdml>
```

The generated limit is `stepMin` plus an exponentially distributed free-flight
distance, capped at `stepMax` to exclude rare timing outliers. If `-stepMean`
is omitted, its default is 1 percent of `stepMax - stepMin` in the standalone
exponential navigation workload and 0.2 percent in physics mode. The sample is a
deterministic function of seed, track, and step, so full and compact references
remain replayable. `stepMin`, `stepMax`, and `stepMean` use the benchmark's
internal geometry length unit after applying `-mmunit` during GDML loading.

The step model and effective mean are stored in new references. Reading an
older reference selects the historical uniform model automatically. During a
replay, the stored model takes precedence over command-line generation options.
When both `-stepModel exponential` and the automatic `-safetyMean` are used,
the independent limited-Safety workload uses the same mean as transport.

## Physics Transport

Use `-transportMode physics` to measure a Safety-driven transport sequence:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -transportMode physics \
  -ntracks 100000 \
  -maxSteps 128 \
  -refFormat full \
  -refout <geometry>.physics.bvhnav.ref \
  <geometry.gdml>
```

Each iteration draws a deterministic exponential physics step. For states not
marked on-boundary, the navigator computes Safety with that step as its limit.
If the returned conservative Safety reaches the limit, the benchmark moves by
the physics step without calling distance, keeps the navigation state, and
draws a new normalized direction. Otherwise it computes distance with the same
limit. A non-boundary distance result also moves by the physics step and changes
direction. A shorter boundary result relocates and preserves direction before
the next iteration. Safety is not called for an on-boundary input state.

To prevent repeated scattering from keeping a track local to its generated
point, physics mode also enforces a boundary-coverage interval. After nine
consecutive iterations without a crossing, the default
`-physicsBoundaryInterval 10` makes the tenth iteration bypass Safety, call
distance with `kInfLength`, propagate to the returned boundary, and relocate.
A natural boundary crossing resets the counter. Therefore every complete block
of 10 iterations contains a crossing unless the track exits the setup. Set the
interval to `0` to disable this coverage guard.

Physics mode always selects the exponential step model; `-stepMean` controls
its mean and `-stepMax` provides the finite cap for sampled physics steps. The
default mean is 0.2 percent of `stepMax - stepMin`; with the default boundary
interval this produced a 52.4/47.6 percent Safety-pruned/distance-call mix for
4096 EMEC tracks with at most 256 iterations. Direction changes use a
separate deterministic stream derived from the reference seed, track id, and
step id. CPU generation, compact replay, full replay, and CUDA replay therefore
receive the same sequence.

Full references store the input direction, forced-boundary marker, and the
`distance_called` and `direction_changed` decisions for every step. Branch
decisions are diagnostics and workload counters, not correctness outputs: two
conservative Safety implementations may legitimately differ on whether a
distance call is needed while producing the same transported state. Compact
digests therefore include the transport mode, direction, forced-boundary
schedule, and navigation outputs, but exclude these internal branch decisions.
Older references have no transport-mode field and are read as `navigation`
mode.

The `navigator_check` and `gpu_transport` records report:

| Field | Meaning |
| --- | --- |
| `safety_pruned_steps` | distance calls skipped because limited Safety reached the physics step |
| `distance_calls` | iterations that required `ComputeStepAndNextVolume()` |
| `safety_distance_calls` | distance calls made after limited Safety was below the physics step |
| `boundary_input_distance_calls` | distance calls made directly because the input state was on-boundary |
| `forced_boundary_steps` | unlimited distance calls inserted by the boundary-coverage interval |
| `scatters` | non-boundary physics moves that selected a new direction |
| `boundary_steps` | iterations that reached and relocated across a boundary |

Independent Safety timing uses the same limits as the reference transport and
excludes both on-boundary and forced-boundary iterations. Independent distance
timing contains only iterations where the reference transport called distance;
forced calls use `kInfLength`, matching transport. The full transport counters
report the decisions made by the navigator under test, while these independent
call sets remain fixed for comparable A/B timings.

## Safety Boundary Regression

Use the dedicated host regression option to check the conservative Safety
contract during propagation without generating or replaying a reference:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -safetyBoundaryCheck 1 \
  -ntracks 100000 \
  -maxSteps 256 \
  geometry.gdml
```

For every input state not marked on-boundary, the regression first computes
unlimited Safety and the unlimited linear distance to the next boundary from
the same point, direction, and navigation state. It fails when Safety exceeds
that distance outside `-absTol` and `-relTol`.

Only after this comparison does it draw a deterministic exponential physics
step. A physics step shorter than Safety advances without changing the
navigation state and selects a new direction. Otherwise the track advances to
the already computed boundary and relocates. The first step after relocation
does not call Safety; it uses the sampled physics step as the navigation limit.
The regression resumes Safety comparisons once the input state is no longer
on-boundary.

The automatic physics-step mean is 0.02 percent of the generated step range,
ten times smaller than physics mode, so the regression samples Safety densely
inside volumes. Use `-stepMean` to override it. The
`safety_boundary_check` output record reports the number of Safety comparisons,
physics steps, boundary-input steps, boundary crossings, violations, and the
largest observed Safety excess. A violation also prints its track, step, point,
direction, navigation path, Safety, and boundary distance, followed by a
copy-paste `REPLAY:` command. That command regenerates the same accepted-track
sampling stream but propagates only the failing track. Its `-debugTrack` and
`-debugStep` selection prints the exact input, boundary, and relocated states,
plus the implicated daughter when the boundary enters one.

## Persisted Split Recipes

The benchmark can export accepted daughter split decisions from a live BVH
build and reuse them later without rerunning the subdivision heuristic. Each
decision stores only daughter id, split axis, and uniform slab count `M`; the
selected slabs are clipped once during reconstruction:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh -bvhAABBSplit fast \
  -bvhAABBRecipeOut geometry.vgbvh \
  geometry.gdml

<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh -bvhAABBSplit off \
  -bvhAABBRecipeIn geometry.vgbvh \
  geometry.gdml
```

A valid saved decision takes precedence over the live mode; `off` in the
second command applies only to missing or rejected mother entries. Fixed slab
reconstruction does not test alternative axes or values of `M`.
The equivalent process cache is:

```bash
export VECGEOM_BVH_AABB_SUBDIVISION_RECIPE=geometry.vgbvh
```

When the path is absent, the benchmark performs the selected live build and
publishes a recipe after successful initialization. A later run reads it. An
existing invalid or stale file is not overwritten; remove it explicitly to
regenerate the cache.

An explicit `-bvhAABBRecipeIn` load takes precedence over that environment
variable. `navigator_config` reports `bvh_recipe_source=api`, `environment`, or
`none`. Explicit reads have a separate `bvh_recipe_read_s`; environment loading
happens inside `BVHManager::Init()` and is included in `navigator_init_s`.
Automatic cache publication is also included in `navigator_init_s` and is
reported separately as `recipe_auto_write_s` plus its created/skipped/failed
outcome counters in `bvh_build_stats`.
The parsed payload is consumed and released by that initialization; a later
explicit rebuild reloads an environment-selected file.

For an initialization comparison, use live `navigator_init_s` versus persisted
`bvh_recipe_read_s + navigator_init_s`. A valid replay should report all
expected `recipe_entries_used`, zero `recipe_entries_live_built`, zero
`split_candidates`, and identical `final_boxes`. The
`recipe_rebuild_s`/`recipe_rebuild_worker_s` fields isolate the selected-slab
reconstruction cost. Use a normal full or compact navigation reference to prove
transport equivalence. The recipe file contract and geometry checks are
documented in
[BVH Daughter AABB Subdivision](aabb_subdivision.md#persisted-slicing-recipes).

## Navigator Selection

The selected navigator is controlled with `-navigator NAME`. Valid names are:

| Name | Purpose |
| --- | --- |
| `indexed_bvh` | default BVHNavigator and CUDA-supported path |
| `loop` | host LoopNavigator comparison |
| `new_simple` | host NewSimpleNavigator comparison |
| `simple_abbox` | host SimpleABBoxNavigator comparison |
| `hybrid` | host HybridNavigator comparison |

CUDA replay and GPU call benchmarks are supported for `indexed_bvh`. Runs with
another navigator must use `-ongpu 0`.

The benchmark does not require the selected navigator to match the navigator
that produced the reference. When they differ, `navigator_config` prints both
the selected navigator and the reference navigator. This is useful for
deliberate A/B checks:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator simple_abbox \
  -ongpu 0 \
  -refin <geometry>.bvhnav.ref \
  <geometry.gdml>
```

When a cross-navigator replay diverges, the benchmark stops checking only the
current track and continues with the next one. This avoids continuing from a
mixed state made of the reference point and a different navigator state. As a
result, `navigator_check steps=...` can be lower in a divergent
cross-navigator run than in a same-navigator regression run. The independent
safety and distance call benchmarks still cover all stored reference calls that
can be reconstructed.

### Comparison with an older revision

Build the older revision in a separate worktree:

```bash
git worktree add <comparison-source> <older-revision>
cmake -S <comparison-source> -B <comparison-build> <same configuration options>
cmake --build <comparison-build> --target BVHNavigationBenchmark
```

Generate or select one reference and replay it with both builds:

```bash
<comparison-build>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh -bvhAABBSplit off \
  -refin geometry.bvhnav.ref geometry.gdml

<current-build>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh -bvhAABBSplit off \
  -refin geometry.bvhnav.ref geometry.gdml
```

Use the same `-bvhAABBSplit`, reference, `-repeat`, and GPU setting in both
runs. Compare each executable's own initialization, memory, transport, Safety,
and Distance fields; no comparison-only hierarchy is built in either process.

## Common Options

| Option | Meaning |
| --- | --- |
| `-ntracks N` | number of generated tracks when no reference is read; default `1024` |
| `-maxSteps N` | maximum stored navigation steps per track; default `128` |
| `-seed N` | random seed used to generate tracks; default `12345` |
| `-stepMin X` | minimum finite step limit; default `0` |
| `-stepMax X` | maximum finite step limit; default is 5 percent of the world diagonal |
| `-stepModel uniform\|exponential` | generated transport step-limit distribution; default `uniform` |
| `-transportMode navigation\|physics` | transport workflow; physics forces exponential free flights |
| `-stepMean X` | exponential transport mean; default is 0.02 percent for the Safety boundary check, 0.2 percent in physics mode, and 1 percent otherwise |
| `-safetyBoundaryCheck 0\|1` | run the direct Safety-versus-next-boundary regression; default `0` |
| `-physicsBoundaryInterval N` | force an unlimited distance call on the Nth consecutive iteration without a boundary; default `10`, `0` disables |
| `-safetyMean X` | mean free path for generated exponential Safety limits; default is the exponential transport mean or 1 percent of `stepMax` |
| `-mmunit X` | GDML length scale passed to VGDML; default `0.1` |
| `-navigator NAME` | selected navigator; default `indexed_bvh` |
| `-bvhAABBSplit NAME` | live BVH subdivision mode; also controls fallback for an incomplete slicing recipe |
| `-bvhBuildThreads N` | BVH build thread cap; `0` uses standard-library hardware concurrency |
| `-bvhAABBRecipeIn FILE` | load persisted split decisions before BVH initialization |
| `-bvhAABBRecipeOut FILE` | write split decisions after BVH initialization |
| `-refout FILE` | write a selected-navigator reference file |
| `-refin FILE` | read and replay a reference file |
| `-refFormat auto\|full\|compact` | generated reference format; `auto` uses compact above 100000 tracks and full otherwise |
| `-compare 0\|1` | compare after generating a fresh reference; default `1` |
| `-benchCalls 0\|1` | benchmark independent safety and distance calls; default `1` |
| `-bvhTraversalStats 0\|1` | collect untimed BVH traversal and daughter-candidate counters from a full reference; default `0` |
| `-repeat N` | repetition count for timing loops only; default `1` |
| `-ongpu 0\|1` | run CUDA replay and timings in CUDA builds; default `1` in CUDA builds, otherwise `0` |
| `-normal 0\|1` | compare boundary normal computation; default `1` |
| `-strictSafety 0\|1` | require raw safety equality instead of accepting conservative lower safety; default `0` |
| `-validate 0\|1` | enable GDML schema validation while loading; default `0` |
| `-absTol X` | absolute tolerance for distance-like values; default `1e-9` |
| `-relTol X` | relative tolerance for distance-like values; default `1e-9` |
| `-normalTol X` | tolerance for normal components and normal-direction dot product; default `1e-7` |
| `-printChecksums 0\|1` | print one checksum line per track; default `0` |
| `-debugTrack N` | replay and print one reference or Safety-boundary track |
| `-debugStep N` | with `-debugTrack`, replay only one reference or Safety-boundary step input |
| `-gpuScan 0\|1` | scan GPU replay one track or prefix at a time to isolate crashes; default `0` |
| `-verbose 0\|1` | print mismatch details; default `0` |

## Output Records

The benchmark prints machine-readable, one-line records. Important records are:

| Record | Meaning |
| --- | --- |
| `navigation_state` | active navigation-state backend and `NavigationState` size |
| `navigator_config` | selected navigator, GPU support flag, requested step model, and stored reference configuration when loaded |
| `timing_phase name=gdml_load` | GDML load time |
| `timing_phase name=navigator_init` | selected navigator initialization time |
| `timing_phase name=bvh_recipe_read` | explicit slicing recipe read time |
| `timing_phase name=bvh_recipe_write` | slicing recipe write time |
| `bvh_build_stats` | BVH build, subdivision, persistence, box-count, and memory diagnostics |
| `navigator_reference` | fresh reference generation statistics |
| `timing_phase name=reference_read` | reference file read time |
| `timing_phase name=reference_write` | reference file write time |
| `navigator_check` | CPU replay comparison against the reference |
| `safety_boundary_check` | direct Safety-versus-next-boundary propagation regression summary |
| `safety_boundary_replay` | selected Safety-boundary step, values, and navigation paths |
| `safety_boundary_candidate` | placed/unplaced diagnostics for the daughter entered by a selected Safety-boundary step |
| `<navigator>_safety_calls` | CPU limited-Safety timing, workload counters, checksum, and first mismatch coordinates |
| `<navigator>_distance_calls` | CPU independent distance/next-volume timing, checksum, and first mismatch coordinates |
| `bvh_traversal_stats` | untimed BVH node, primitive-box, solid-candidate, and duplicate-candidate counters |
| `gpu_setup` | total GPU setup time and its geometry/BVH components |
| `gpu_runtime` | GPU input-transfer, validation, effective runtime, cleanup, and total timing |
| `gpu_transport` | GPU transport replay timing, mismatches, and checksum |
| `gpu_safety_calls` | GPU limited-Safety timing, workload counters, checksum, and first mismatch index |
| `gpu_distance_calls` | GPU independent distance-call timing, checksum, and first mismatch index |
| `timing_summary` | rolled-up timing columns for reporting |
| `benchmark_result` | final accumulated CPU/GPU error counts and pass/fail basis |

### BVH traversal diagnostics

Use a full reference to explain a timing change in terms of BVH work:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.full.bvhnav.ref \
  -benchCalls 0 \
  -bvhTraversalStats 1 \
  -ongpu 0 \
  <geometry.gdml>
```

The diagnostic replays the stored distance-call inputs outside the timed loops.
For every input, it compares the instrumented traversal result with the normal
traversal. A nonzero `traversal_mismatches` value invalidates the
reported counters and contributes to `benchmark_result total_errors`.

`primitive_box_tests` counts tested leaf AABBs. `intersected_boxes` counts those
accepted by the ray/AABB filter, while `solid_calls` counts the resulting
daughter `DistanceToIn` calls. `unique_solid_calls` counts each daughter at
most once per distance call. Its difference from `solid_calls`,
`duplicate_solid_calls`, measures repeated solid calls caused by multiple hit
slices for the same daughter. Compare these raw counters between Off and a
split mode to determine whether subdivision actually saves primitive work;
they are diagnostics, not performance timings.

The same record includes `original_*` counters from an unsplit daughter BVH
reconstructed temporarily by the diagnostic, plus `estimated_*` values from
the build-time isotropic surface-area model. This diagnostic hierarchy is
temporary. `original_result_differences` may be nonzero in invalid overlapping
geometry when equal-distance candidates are selected in a different order.
`traversal_mismatches` must remain zero: it compares the instrumented traversal
with the normal traversal.

When the reference contains limited-Safety inputs, `-bvhTraversalStats 1` also
prints `bvh_safety_traversal_stats`. It reports visited nodes and leaves,
primitive-box tests, boxes below the current Safety, limit shortcuts, daughter
`SafetyToIn()` calls, duplicate daughter calls, and pruned nodes. The
`original_*` fields replay the same point and limit through a temporary unsplit
daughter BVH. The `estimated_*` fields report surface-area ratios for node
visits and occupied-volume ratios for box and solid work. Compare node, box,
and solid-call reductions separately.

`bvh_safety_traversal_stats traversal_mismatches` compares the instrumented
hierarchy with the normal query and must be zero. Its
`original_result_differences` field is diagnostic. A tighter split hierarchy
can return a different conservative Safety, and invalid overlaps can expose
candidate-order differences; use the normal Safety reference counters and the
replay command to qualify those cases.

For compact references, `navigator_config` also prints
`reference_format=compact` and the compact digest mode. Host independent call
benchmarks and CUDA per-step replay require stored per-step states, so compact
references print `compact_reference_skip` records for those sections. The CPU
transport check still replays every compact track and compares the regenerated
per-track digest.

The most useful timing columns for benchmark tables are:

| Column | Meaning |
| --- | --- |
| `gdml_load_s` | time spent loading the GDML into VecGeom |
| `navigator_init_s` | time spent initializing the selected host navigator |
| `bvh_recipe_read_s` | explicit slicing recipe parse time; zero for environment loading |
| `bvh_recipe_write_s` | slicing recipe export time |
| `bvh_initialization_s` | `bvh_recipe_read_s + navigator_init_s` |
| `cpu_effective_s` | CPU reference generation or replay plus call timing work, excluding validation overhead |
| `cpu_validation_s` | CPU validation pass for independent call benchmarks |
| `gpu_geometry_transfer_s` | host-to-device geometry transfer time |
| `gpu_device_bvh_init_s` | device BVH initialization time |
| `gpu_effective_s` | GPU transport, safety, and distance kernel timing |
| `gpu_transfer_s` | total GPU geometry plus benchmark input transfer |
| `gpu_validation_s` | GPU validation bookkeeping time |
| `gpu_cleanup_s` | GPU cleanup time |

`navigator_check mismatches`, `normal_mismatches`, and the `mismatches` fields
on the selected safety and distance call records must be zero for a branch to
be considered equivalent to the reference under the selected tolerances.

When a category has errors, the benchmark prints a `debug_hint` and a `REPLAY:`
command for the first reproducible track/step in that category. CPU call
records print `first_mismatch_track` and `first_mismatch_step` directly. GPU
safety and distance records print a flattened `first_mismatch_index`; the
benchmark maps this back to track/step in the printed GPU replay hint.

`benchmark_result total_errors=...` is the final status line. It is the sum of
`navigator_check_errors`, `safety_errors`, `distance_errors`, and `gpu_errors`.

Checksums are diagnostic values for detecting unexpected changes in aggregate
output. They are intentionally not the pass/fail oracle because they can hide
which field changed and may be affected by aggregate-order details. Use the
mismatch counters and replay hints for correctness decisions.

## Replay Debugging

When a mismatch is found, the benchmark prints a replay hint. Use the same
reference and geometry with `-debugTrack`:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.bvhnav.ref \
  -debugTrack <track-id> \
  <geometry.gdml>
```

To inspect a single stored input step:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.bvhnav.ref \
  -debugTrack <track-id> \
  -debugStep <step-id> \
  <geometry.gdml>
```

The debug output prints the stored point, direction, limit, input path,
boundary state, safety, step, relocated state, and normal information. It also
prints follow-up probes for boundary cases so zero-step boundary ties can be
distinguished from real navigation divergence.

Safety-boundary failures print a self-contained replay command without a
reference file. The command reduces `-ntracks` to the failing track plus one and
`-maxSteps` to the failing step plus one, preserving the seed and step-model
parameters. Sampling all preceding accepted tracks preserves the random stream;
only the selected track is propagated. The selected step is reported as
`safety_boundary_replay`, with detailed input, boundary, relocated, and daughter
candidate diagnostics.

For BVH replay, `bvh_safety_probe` also identifies the daughter with the lowest
primitive Safety, the closest slab box mapped to that daughter, and the lowest
primitive Safety among daughters whose boxes are relevant to the query limit.
This distinguishes a mapping or coverage problem from deliberate pruning of a
loose primitive Safety lower bound.

For compact references, `-debugTrack` first expands the selected track from the
stored start, direction, initial path, deterministic step limits, and digest.
The replay output prints the stored and regenerated digests before showing the
same detailed per-step information as a full reference. This is the intended
debug path for large references. Since compact references intentionally do not
store expected per-step values, generate a full reference for the same seed and
track range if the exact first differing step must be proven.

For GPU-only failures, keep the same debug selection and add `-ongpu 1`. If the
full GPU replay crashes before printing a mismatch, use:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.bvhnav.ref \
  -gpuScan 1 \
  -ongpu 1 \
  <geometry.gdml>
```

`-gpuScan 1` is slower, but it narrows the failing GPU replay to a track or
track prefix.

## Safety And Boundary Policy

Safety is not called by the benchmark when the input navigation state is marked
as on-boundary. In that case the benchmark records zero safety for the replayed
step.

The independent Safety benchmark excludes on-boundary and forced-boundary
inputs instead of timing calls that transport intentionally skipped. For each
remaining stored state it calls
`ComputeSafety(point, state, limit)` with a deterministic exponential limit.
An exponential flight distance models sampling against a fixed total physics
cross section. Physics transport defaults to 0.2 percent of the reference step
range; the standalone exponential workload defaults to 1 percent. Use
`-safetyMean` while generating a full reference to select a scale measured for
a particular particle, energy, and material workload. The exact sampled limit
and result are written to the full reference. CPU and GPU call benchmarks
consume the same filtered states and limits.

Safety call records report `requested_mean`, `mean_limit`, `max_limit`, and
`limit_satisfied`. The latter counts calls returning a safety at or above the
requested limit, where the API can use bounding-box shortcuts without resolving
a closer primitive boundary. `within_limit` counts calls whose result lies below
the limit and therefore needs boundary-relevant accuracy. These fields describe
the exercised workload; they do not directly count AABB or primitive method
invocations.

By default, safety comparison is conservative: a lower non-negative safety is
reported separately through `lower_safety` but is not treated as a hard mismatch
unless `-strictSafety 1` is used. This allows the benchmark to detect changed
behavior without rejecting conservative safety improvements by default. The
independent limited-Safety comparison clamps both values to the stored limit,
because values above that limit are outside the API's required accuracy range.
Physics transport applies the same limited comparison to its Safety result, so
two implementations that both prove the sampled physics step safe do not fail
only because their raw values above the limit differ.

In `physics` transport mode, non-strict raw Safety changes are diagnostics, not
correctness failures. The output reports `safety_changes`, `lower_safety`, and
`higher_safety` for both CPU and GPU Safety-only measurements; the transport
comparison still requires matching steps, boundaries, states, distances, and
normals. This prevents a tighter conservative Safety from failing a performance
study while still detecting a Safety change. Use `-strictSafety 1` when exact
limited-Safety output is the intended reference contract.

In `navigation` mode, a higher Safety than the reference remains a mismatch
because the reference alone cannot prove that the increase is conservative. It
is not automatically unsafe: a tighter bounding hierarchy can legitimately
remove a loose primitive lower bound, such as a signed distance to the extension
of a finite facet. Use the BVH Safety replay probe to inspect that case.

Physics mode is therefore suitable for end-to-end transport regression checks
and heuristic performance tuning, but it is not an independent proof of the
isotropic Safety contract. Such proof also requires conservative split-box
coverage tests or an independent geometric oracle.

Boundary ties are accepted only when the replayed continuation resolves through
zero-length boundary relocation consistently. A different selected candidate at
an exactly shared boundary is not automatically an error if the next
zero-length step reaches the same physical continuation. Persistent divergence
after the boundary resolution is a mismatch.

## Recommended Large-Geometry Run

For branch comparisons on representative detector geometries, use a high track
count and keep the step cap fixed. First generate the reference:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -stepModel exponential \
  -ntracks 1000000 \
  -maxSteps 128 \
  -refout <geometry>.bvhnav.ref \
  <geometry.gdml>
```

With the default `-refFormat auto`, this produces a compact replayable
reference for large runs. It is much smaller than a full per-step reference and
is suitable for branch-to-reference correctness checks. Force
`-refFormat full` only when the per-step safety/distance call benchmarks or
CUDA per-step replay are required for the same run.

Replay the same reference on the branch under test for the correctness result:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.bvhnav.ref \
  <geometry.gdml>
```

For performance reporting from a compact reference, use the `navigator_check`
and `timing_summary` records. If CPU/GPU independent call timings are required,
generate a full reference, normally with a smaller representative track count,
and repeat the timed loops on that reference:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator indexed_bvh \
  -refin <geometry>.bvhnav.ref \
  -repeat 10 \
  <geometry.gdml>
```

Use the `timing_summary`, `navigator_check`, `<navigator>_safety_calls`,
`<navigator>_distance_calls`, and GPU records as the benchmark table input.
