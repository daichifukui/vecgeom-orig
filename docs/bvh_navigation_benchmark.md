# BVH Navigation Benchmark

This note documents the workflow for `BVHNavigationBenchmark`, a GDML-based
reference and timing tool for VecGeom navigators.

The benchmark is intended to be merged before production BVH changes. Its main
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

The production regression workflow uses `-navigator bvh` on both sides. Other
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
  -navigator bvh \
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
  -navigator bvh \
  -refin <geometry>.bvhnav.ref \
  <geometry.gdml>
```

The reference contains the selected navigator name, generated track starts,
directions, and either full per-step outputs or compact per-track digests,
depending on the selected reference format. The replay run recomputes the same
operations with the currently selected navigator and fails if any recorded
output changes outside the configured tolerances.

The default reference format is `auto`: generated references with more than
100000 tracks use the compact format, while smaller generated references use
the full format. Use `-refFormat full` to force a full per-step reference, for
example when independent safety/distance call benchmarks or CUDA per-step
replay must run from the same file. Use `-refFormat compact` to force a compact
reference for smaller studies.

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
the timed transport and independent call loops to reduce timing noise; it
should not change mismatch counts or replay coverage. Use `-repeat 1` when
debugging failures, and use a larger value only for performance tables.

## Navigator Selection

The selected navigator is controlled with `-navigator NAME`. Valid names are:

| Name | Purpose |
| --- | --- |
| `bvh` | default; production BVHNavigator reference and CUDA-supported path |
| `loop` | host LoopNavigator comparison |
| `new_simple` | host NewSimpleNavigator comparison |
| `simple_abbox` | host SimpleABBoxNavigator comparison |
| `hybrid` | host HybridNavigator comparison |

CUDA replay and GPU call benchmarks are currently supported only for
`-navigator bvh`. Runs with another navigator must use `-ongpu 0`.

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

## Common Options

| Option | Meaning |
| --- | --- |
| `-ntracks N` | number of generated tracks when no reference is read; default `1024` |
| `-maxSteps N` | maximum stored navigation steps per track; default `128` |
| `-seed N` | random seed used to generate tracks; default `12345` |
| `-stepMin X` | minimum finite step limit; default `0` |
| `-stepMax X` | maximum finite step limit; default is 5 percent of the world diagonal |
| `-mmunit X` | GDML length scale passed to VGDML; default `0.1` |
| `-navigator NAME` | selected navigator; default `bvh` |
| `-refout FILE` | write a selected-navigator reference file |
| `-refin FILE` | read and replay a reference file |
| `-refFormat auto\|full\|compact` | generated reference format; `auto` uses compact above 100000 tracks and full otherwise |
| `-compare 0\|1` | compare after generating a fresh reference; default `1` |
| `-benchCalls 0\|1` | benchmark independent safety and distance calls; default `1` |
| `-repeat N` | repetition count for timing loops only; default `1` |
| `-ongpu 0\|1` | run CUDA replay and timings in CUDA builds; default `1` in CUDA builds, otherwise `0` |
| `-normal 0\|1` | compare boundary normal computation; default `1` |
| `-strictSafety 0\|1` | require raw safety equality instead of accepting conservative lower safety; default `0` |
| `-validate 0\|1` | enable GDML schema validation while loading; default `0` |
| `-absTol X` | absolute tolerance for distance-like values; default `1e-9` |
| `-relTol X` | relative tolerance for distance-like values; default `1e-9` |
| `-normalTol X` | tolerance for normal components and normal-direction dot product; default `1e-7` |
| `-printChecksums 0\|1` | print one checksum line per track; default `0` |
| `-debugTrack N` | replay and print one stored track |
| `-debugStep N` | with `-debugTrack`, replay only one stored step input |
| `-gpuScan 0\|1` | scan GPU replay one track or prefix at a time to isolate crashes; default `0` |
| `-verbose 0\|1` | print mismatch details; default `0` |

## Output Records

The benchmark prints machine-readable, one-line records. Important records are:

| Record | Meaning |
| --- | --- |
| `navigation_state` | active navigation-state backend and `NavigationState` size |
| `navigator_config` | selected navigator, GPU support flag, and reference navigator when a reference is loaded |
| `timing_phase name=gdml_load` | GDML load time |
| `timing_phase name=navigator_init` | selected navigator initialization time |
| `navigator_reference` | fresh reference generation statistics |
| `timing_phase name=reference_read` | reference file read time |
| `timing_phase name=reference_write` | reference file write time |
| `navigator_check` | CPU replay comparison against the reference |
| `<navigator>_safety_calls` | CPU independent safety-call timing, checksum, and first mismatch coordinates |
| `<navigator>_distance_calls` | CPU independent distance/next-volume timing, checksum, and first mismatch coordinates |
| `gpu_setup` | total GPU setup time and its geometry/BVH components |
| `gpu_runtime` | GPU input-transfer, validation, effective runtime, cleanup, and total timing |
| `gpu_transport` | GPU transport replay timing, mismatches, and checksum |
| `gpu_safety_calls` | GPU independent safety-call timing, checksum, and first mismatch index |
| `gpu_distance_calls` | GPU independent distance-call timing, checksum, and first mismatch index |
| `timing_summary` | rolled-up timing columns for reporting |
| `benchmark_result` | final accumulated CPU/GPU error counts and pass/fail basis |

For compact references, `navigator_config` also prints
`reference_format=compact`. Host independent call benchmarks and CUDA per-step
replay require stored per-step states, so compact references print
`compact_reference_skip` records for those sections. The CPU transport check
still replays every compact track and compares the regenerated per-track
digest.

The most useful timing columns for benchmark tables are:

| Column | Meaning |
| --- | --- |
| `gdml_load_s` | time spent loading the GDML into VecGeom |
| `navigator_init_s` | time spent initializing the selected host navigator |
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
  -navigator bvh \
  -refin <geometry>.bvhnav.ref \
  -debugTrack <track-id> \
  <geometry.gdml>
```

To inspect a single stored input step:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh \
  -refin <geometry>.bvhnav.ref \
  -debugTrack <track-id> \
  -debugStep <step-id> \
  <geometry.gdml>
```

The debug output prints the stored point, direction, limit, input path,
boundary state, safety, step, relocated state, and normal information. It also
prints follow-up probes for boundary cases so zero-step boundary ties can be
distinguished from real navigation divergence.

For compact references, `-debugTrack` first expands the selected track from the
stored start, direction, initial path, deterministic step limits, and digest.
The replay output prints the stored and regenerated digests before showing the
same detailed per-step information as a full reference. This is the intended
debug path for large references.

For GPU-only failures, keep the same debug selection and add `-ongpu 1`. If the
full GPU replay crashes before printing a mismatch, use:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh \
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

By default, safety comparison is conservative: a lower non-negative safety is
reported separately through `lower_safety` but is not treated as a hard mismatch
unless `-strictSafety 1` is used. This allows the benchmark to detect changed
behavior without rejecting conservative safety improvements by default.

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
  -navigator bvh \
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
  -navigator bvh \
  -refin <geometry>.bvhnav.ref \
  <geometry.gdml>
```

For performance reporting from a compact reference, use the `navigator_check`
and `timing_summary` records. If CPU/GPU independent call timings are required,
generate a full reference, normally with a smaller representative track count,
and repeat the timed loops on that reference:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh \
  -refin <geometry>.bvhnav.ref \
  -repeat 10 \
  <geometry.gdml>
```

Use the `timing_summary`, `navigator_check`, `<navigator>_safety_calls`,
`<navigator>_distance_calls`, and GPU records as the benchmark table input.
