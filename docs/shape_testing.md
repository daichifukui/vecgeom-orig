# Shape Testing

This note documents the helper-based shape-testing stack introduced alongside the existing `ShapeTester`.

The new entry point is `ShapeContractTest`. It keeps the current VecGeom shape contracts replayable and debuggable, but splits them into reusable families that can run:

- per solid,
- per shape family,
- per helper family,
- per tier (`fast`, `medium`, `slow`),
- or as curated hand-picked reproductions through `manual_edge_cases`.

The existing `ShapeTester` and `shape_test*` executables still exist. This document describes the new helper-level system and the contract vocabulary shared with the reusable checks in `test/VecGeomTest/ShapeContractChecks.h`.

## Terminology

| Term | Meaning |
| --- | --- |
| `case_name` | One concrete configured solid, such as `box`, `tube_fullphi`, or `polycone_cms_like`. |
| `family` | A shape family used to group cases, such as `tube`, `cone`, or `sphere`. |
| `test_family` | One helper family inside `ShapeContractTest`, such as `contracts`, `normals`, or `distance_to_out`. |
| `tier` | One sampling profile: `fast`, `medium`, or `slow`. |
| sample group | The topology bucket of a sampled point: `inside`, `surface`, `outside`. `edge` exists in the model but is not generated automatically today. |
| replay | Rerunning one recorded sampled ray with `-replay_index` so the exact failing point and direction can be inspected. |
| manual edge case | A curated hand-written reproduction stored in `TestCaseManualEdgeCases.h`. |

## Test Families

| Family | Purpose | Inputs |
| --- | --- | --- |
| `contracts` | The current VecGeom surface/inside/outside navigation conventions. | sampled inside, surface, and outside rays |
| `normals` | Direct and propagated `Normal()` checks, plus a written unit `SurfaceHitView` normal for every finite inside exit. | sampled surface rays plus propagated inside-exit and outside-entry hits |
| `surface` | Surface-point and grazing-ray behavior. | sampled surface rays and derived grazing directions |
| `distance_to_out` | Inside-to-exit distance propagation checks. | sampled inside rays |
| `distance_to_in` | Outside-to-entry distance propagation checks. | sampled outside points plus paired inside targets |
| `safeties` | Safety magnitude and safety-sphere checks. | sampled inside and outside points |
| `hit_consistency` | Cross-checks between distances, propagated hit points, `Inside`, and `Normal`. | sampled inside and outside points |
| `offband` | Opt-in: band-state shallow rays, strict landings and continuation (see 8). Not part of `all`. | sampled surface points as seeds |
| `safety_usefulness` | Opt-in: report zero and box-like safety alarms (see 9). Not part of `all`. | sampled surface points as seeds |
| `manual_edge_cases` | Hand-picked reproductions for chosen solids, topologies, and helper families. | curated explicit rays or outside/inside point pairs |
| `all` | Run the default sampled helper families, excluding `offband`, `safety_usefulness` and `manual_edge_cases` in one process, reusing one sample cache. | same as selected solid/tier sample cache |

## Shape-Level Contracts

The tables below describe the public shape-level rules checked by the helper suite. They are written as API-level conventions, not as the internal implementation steps used by the tests. Failure reports still print an internal `convention_bit` from `ShapeConventionBit`, but that bitset is only the lower-level breakdown used to report which supporting check failed.

`solid_tolerance` is resolved per configured sampled solid. The default is
`vecgeom::kTolerance`. Planar-only, Ellipsoid, EllipticalTube and cone families
(cone, polycone, generic polycone, elliptical cone) use `vecgeom::kTolerance`,
while other second-order families use `vecgeom::kConeTolerance`. Larger values should
only be configured explicitly for a family that demonstrably needs them.

### 1. Classification and Wrong-Side Rules

| API / topology | Convention |
| --- | --- |
| `Inside(point)` on a sampled inside point | returns `kInside` |
| `Inside(point)` on a sampled surface point | returns `kSurface` |
| `Inside(point)` on a sampled outside point | returns `kOutside` |
| `DistanceToIn(point, dir)` from inside | wrong-side value |
| `DistanceToOut(point, dir)` from outside | wrong-side value |
| `SafetyToIn(point)` from inside | wrong-side value |
| `SafetyToOut(point)` from outside | wrong-side value |

With `VECGEOM_NO_WRONGSIDE_CONV=ON`, the checker skips the four wrong-side
distance/safety sign requirements above. Classification, surface behavior and
correct-side distance/safety checks remain enabled. Replays still report the
measured wrong-side values for diagnostics.

### 2. Surface Distance Rules

| API / situation | Convention |
| --- | --- |
| `DistanceToIn(point, dir)` on a surface point with entering direction | zero within tolerance |
| `DistanceToIn(point, dir)` on a surface point with exiting direction | positive |
| `DistanceToOut(point, dir)` on a surface point with exiting direction | zero within tolerance |
| `DistanceToOut(point, dir)` on a surface point with entering direction | greater than `kTolerance` |
| `DistanceToOut(point, dir)` on any tested surface ray | finite |
| derived exact-grazing smooth-surface ray with tangential material continuation | `DistanceToIn` is zero within tolerance and `DistanceToOut` is finite and advancing |
| derived shallow-inward smooth-surface ray whose continuation (`DistanceToOut > kTolerance`) passes through interior points (`Inside` of its midpoint is `kInside`) | `DistanceToIn` has zero projected displacement within tolerance |
| derived shallow-outward smooth-surface ray | `DistanceToOut` has zero projected displacement within tolerance |
| any tested direction on a surface point | `DistanceToIn` and `DistanceToOut` are not both `<= kTolerance` |

The last rule is general. It is intentionally evaluated against `kTolerance`,
not the per-solid `solid_tolerance`, because it checks whether the tested ray
actually advances. Grazing directions are one important subset used by the
tests to probe it.

The finite `DistanceToOut`, derived shallow-ray, and exact tangential
material-continuation rules are enabled for all registered solid cases. The
`surface` helper derives exact-grazing rays for every smooth sampled surface
point. A deterministic sparse subset also checks shallow inward/outward rays and
exact tangential rays whose scale-aware forward probe is inside the solid,
covering concave second-order material continuation without doubling the
surface-family runtime.

Tangential material continuation is not limited to first-order inward motion.
For concave or hollow second-order boundaries, a ray with unresolved normal
motion can still enter material through curvature. In that case
`DistanceToIn` must accept the zero entry and `DistanceToOut` must ignore the
current zero root when looking for the next exit. Plane-like surface plateaus
and section seams are excluded from this exact-tangent rule because a farther
inside probe there represents a finite face/section transition, not immediate
curvature-driven material continuation.

### 3. Safety Rules

| API / topology | Convention |
| --- | --- |
| `SafetyToIn(point)` on a surface point | `<= solid_tolerance` |
| `SafetyToOut(point)` on a surface point | `<= solid_tolerance` |
| `SafetyToOut(point)` from inside | positive |
| `SafetyToIn(point)` from outside | positive |
| positive safety from the correct side | does not exceed the corresponding distance within tolerance |
| safety sphere grown from the correct side | does not cross the boundary |
| either safety queried from the wrong side | zero or negative; no exact sentinel required |

For surface points, the helper checks keep the historical upper-bound rule:
surface safety must not exceed `solid_tolerance`. The checks do not require an
exact zero just to prove a surface classification.

#### Conservative safety must remain useful

For a query on the correct side, let `d` be the true shortest Euclidean
distance to the boundary and `s` the returned safety. Away from the tolerance
band, implementations must satisfy both `alpha * d <= s` and `s <= d`, up to
floating-point error. The lower bound must use a uniform, macroscopic factor
`alpha > 0`: it must not tend to zero with query position, direction, distance,
or supported shape parameters. Aim for `alpha >= 1/sqrt(2)`; a weaker bound
requires an explicit quantitative justification and review.

Zero or tolerance-scale safety far from the boundary is a defect even when
the upper bound is respected. In particular, separate necessary constraints
must not leave "blind" regions where all their distances vanish outside the
actual solid. This requirement also applies to composed solids. Wrong-side
queries and points within the boundary tolerance are excluded from the
relative bound. Wrong-side safety may be zero or naturally negative; do not
add classification or clamping solely to manufacture a particular sentinel.
Checks needed to prevent positive wrong-side bounds in consumers still apply.

The generic safety-sphere and directional-distance checks above primarily
verify the upper bound. They do **not** prove this quality requirement: use an
analytic distance, an independent closest-boundary oracle, or a proven lower
bound on `d` for quality regressions. A ray distance alone is an upper bound
on `d` and cannot be used as the denominator of a required safety ratio.
Exercise limiting sequences as well as sampled points, including far axial
queries, cap/phi corners, holes, and extreme supported facet angles. Existing
implementations are not certified by this statement; each changed algorithm
must provide the relevant bound and validation evidence.

### 4. Normal Rules

| API / situation | Convention |
| --- | --- |
| `Normal(point, n)` on a surface point | returns `true` |
| `Normal(point, n)` on a surface point | returns a unit vector within tolerance |
| `Normal(point, n)` on a surface point | points topologically outward |
| propagated boundary hit reached from the correct side | if used for a normal-oriented rule, it is a valid surface point and the normal keeps the same outward convention |

### 5. Distance-Propagation Rules

| API / situation | Convention |
| --- | --- |
| `DistanceToOut(point, dir)` from inside | positive and finite |
| `DistanceToIn(point, dir)` from outside toward the solid | positive and finite |
| positive finite `DistanceToOut` | propagates to a point classified as `kSurface` |
| positive finite `DistanceToIn` | propagates to a point classified as `kSurface` |
| outside-to-inside ray used for entry checks | enters before the paired inside target point along the ray |

Entry checks first approach the bounding box. For shallow rays, this can reach
the solid's surface tolerance band despite backing off along the ray. A zero
remaining entry distance is accepted only after positive approach travel and
when the approached point is classified as `kSurface`. The propagated-hit checks
still run; zero entry from a point classified as outside remains a failure.

### 6. Boundary-Consistency Rules

| Situation | Convention |
| --- | --- |
| point reached by a positive finite entry or exit distance | is on the boundary according to `Inside` |
| safety values at a propagated boundary point | are within boundary tolerance |
| `Normal`, `DistanceToIn`, and `DistanceToOut` evaluated at a propagated boundary point | agree on boundary orientation and sign expectations |
| outside-to-entry-to-exit path | remains self-consistent across entry point, interior propagation, and exit point |

### 7. Manual Edge Cases (`manual_edge_cases`)

This family normally reuses one of the sampled helper families on a curated point/direction (or outside point plus paired inside target) declared in `TestCaseManualEdgeCases.h`. The `exit_normal` method is a focused contract replay for the optional `DistanceToOut(..., SurfaceHitView *)` result.

An `exit_normal` case records the expected hit point, the incident surfaces, and whether a supporting exit plane is required, forbidden, or optional. It checks that the ordinary, flag-only, and normal-enabled queries return the same distance. The normal must always be written, be unit length, and point along the exiting half-space. When `leftBehind` is true, it must also match a supporting incident surface; at smooth hits, outward probes must reach surface or outside. Probe steps shrink toward the Cartesian tolerance to avoid jumping across thin cavities. At reentrant edges or vertices, an incident outward face normal can enter material across another face, so this probe is not an orientation oracle there. The sampled `normals` family applies the same mandatory written/unit normal check to finite inside exits, independently of `leftBehind`. Its `topology` describes the boundary hit (`surface`, `edge`, or `vertex`), rather than the ray origin.

Use this family when:

- a random sample already exposed a bug and you want a permanent hand-picked reproduction,
- you need to exercise a real edge or corner case that is hard to sample automatically,
- you want one canonical debugging ray for a solid/method/topology combination.

### 8. Off-Band Shallow Rays (`offband`, opt-in)

Rays that start just beyond the tolerance band and run almost parallel to the surface. Random inside and outside
samples essentially never produce them, yet missed shallow exits, false zero entries and far-cap answers occur
there. The family was derived from the CMS D110 solid campaign.

From each sampled surface point `q` with unit normal `n` (up to 250, 2500 or 25000 seeds for the fast, medium and
slow tiers; a quarter of that for Boolean trees 3 to 9 levels deep and 1/256 from 10 levels, whose queries cost one
call per level):

- starts `q + s·δ·n` for `s = ±1` and `δ` in {0.25, 0.75, 0.99, 1.25, 2, 32} × kTolerance and
  max(1024 × kTolerance, 1e-8 × extent);
- directions `±n` and two orthogonal tangents `±t`, `±u`, each tilted along `n` by 0, ±6.123e-17 (the rounding
  residual of cos 90°), ±1e-16, ±1e-12, ±5e-10, ±1e-9, ±2e-9, ±1e-8 and ±1e-5;
- the exact tangents from `q` itself.

Run alone, the family samples only as many points as its seeds need.

Offsets and the allowance `A = max(32 × kTolerance, 1e-11 × bounding-box diagonal)` use the geometric surface
tolerance, not the looser contract tolerance of curved families; the diagonal term keeps 10-100 m solids free of
rounding false positives.

| Start | Check |
| --- | --- |
| classified surface | `DistanceToOut` is finite (`surface_exit_infinite`) and not below `-kTolerance` (`surface_exit_negative`) |
| inside | `DistanceToOut` is finite (`inside_finite_exit`) |
| inside or outside, finite distance `d` | safety from the start side ≤ `d + A` (`safety_le_directional`) |
| any start, finite nonnegative distance `d`, including zero | the endpoint is surface, or at the diffuse kTolerance edge within propagation roundoff (`surface_exit_off_boundary`, `surface_entry_off_boundary`, `missed_exit`, `false_zero_entry`, `entry_off_boundary`) |
| inside or outside, finite distance `d` | a point `max(16A, 1e-8 d)` before the hit is still on the start side, or within `A` (`before_hit_state`) |
| inside or outside, finite distance `d` | re-querying from that point returns the remaining step within `max(32A, 1e-7 d)`, or geometrically consistent surface-band hits (`distance_translation`) |
| outside, finite entry `d` | no point at 0.1 to 0.9 `d` is inside by more than `4A` (`entry_skips_material`) |
| inside, finite exit `d` | no point at 0.1 to 0.9 `d` is outside by more than `4A` (`exit_skips_outside`) |
| outside, no entry | no point along two bounding-box diagonals is inside by more than `4A` (`missed_entry`) |
| classified surface, finite `DistanceToIn` / `DistanceToOut` | as above (`surface_entry_skips_material`, `surface_exit_skips_outside`) |
| classified surface, zero exit, first resolved side is material | entry reaches that material, otherwise the material is lost or skipped (`false_zero_exit`). Re-entry there costs only a step, as in native Geant4 on most solids: counted as `zero_exit_reentry`, report-only |
| classified surface, zero entry | no exterior continuation followed by resolved material (`band_zero_entry`); pure grazing contacts remain accepted |
| classified surface, no entry and `DistanceToOut` <= kTolerance | no material more than `4A` deep along the ray (`surface_missed_material`) |

For shallow rays, translation compares boundary displacement when the ray-distance
difference exceeds that band: both hits and their midpoint must be surface, their
normals must describe consistent crossings, and displacement along either normal
must be within `A`, not the wider ray-distance band. Unequal sentinels and
non-finite results fail.
This reuses the benchmark's geometric comparator; no solid kernel is changed.

The tolerance band belongs to the current state. An exit must follow material when the ray stays in the band
before reaching interior space. A real gap must extend beyond kTolerance for a finite interval. The band-state
check marches with doubling steps from kTolerance to two bounding-box diagonals, then refines the prefix to the
first resolved witness three times with 64 samples. It also tests the interval to a finite entry to reject narrow
real gaps. Sampling is evidence, not a proof that every arbitrarily narrow interval was found. A zero entry is
reported when exterior continuation precedes material; a contact that only grazes the surface remains accepted.
Negative entry sentinels are not bounded by this check.

Every queried finite nonnegative landing contributes to `offband landings`: counts in absolute-offset bins
`<=1`, `(1,2]`, `(2,32]`, `(32,1024]`, `>1024`, in units of kTolerance, plus the maximum offset in length units.
Surface classifications contribute zero; other offsets use the correct-side safety, a lower bound rather than an
independent closest-surface distance. A weak safety can therefore understate the landing error. `unresolved_offsets` counts failed non-surface
endpoints whose safety does not establish an offset beyond kTolerance; these also receive continuation probes.

Landings beyond kTolerance plus propagation roundoff retain their strict endpoint failure and additionally seed
a continuation probe, as do unresolved non-surface endpoints. Starting in the solver's reported state (entry: inside; exit: outside), the probe goes
forward and reverses direction, following up to four alternating entry/exit queries. It reports `continuation_`
checks for `lost_entry`, `lost_exit`, `zero_step_loop`, `skipped_material` and `skipped_exit`, suffixed `_forward`
or `_back`. A wrong-side answer alone is diagnostic, with both settings of `VECGEOM_NO_WRONGSIDE_CONV`.
Lost entries and skipped intervals require sampled material/exterior evidence; a lost exit or a negative answer
requires a correct-side query. A loop requires two consecutive nonadvancing queries at an off-band point. The probe does not push the point. A clean short probe does not certify unlimited transport or excuse a
far-off landing. The histogram is a lower-bound diagnostic; classification failures are retained independently of it.

Replay a failing seed to list its rays with full precision:

```bash
cmake -S . -B <build-dir> -DBUILD_TESTING=ON -DVECGEOM_GDML=ON \
  -DVECGEOM_SHAPE_CONTRACT_CTEST_TIER=medium \
  -DVECGEOM_SHAPE_CONTRACT_OFFBAND=ON -DVECGEOM_SHAPE_CONTRACT_SAFETY_USEFULNESS=ON
cmake --build <build-dir> --target ShapeContractTest ShapeContractDeterministicTest
<build-dir>/test/ShapeContractTest -tier medium -test_family offband -case_name tube_fullphi
# Copy seed, stream_id, npoints and sample_index from the failure's replay_command.
<build-dir>/test/ShapeContractTest -tier medium -test_family offband -case_name tube_fullphi \
  -seed 23 -stream_id 1 -npoints 4998 -replay_index 1250
ctest --test-dir <build-dir> -L offband --output-on-failure
ctest --test-dir <build-dir> -LE 'offband|safety_usefulness' --output-on-failure
# Reconfigure and rebuild to exercise the same continuation probes without wrong-side conventions.
cmake -S . -B <build-dir> -DVECGEOM_NO_WRONGSIDE_CONV=ON
cmake --build <build-dir> --target ShapeContractTest ShapeContractDeterministicTest
```

### 9. Safety Usefulness (`safety_usefulness`, opt-in)

Report-only detectors for the lower-bound quality requirement in section 3. From each surface seed `q` with normal
`n` (same seed counts as `offband`), probe `q +/- t*n`, with `t` log-spaced in `[1e-5, 0.3 * extent]` and derived
from the sample index. Surface classifications are skipped.

- **Sampled ratio:** `s / d_ref`, with `d_ref` the smallest directional distance over 16 fixed directions and the
  direction back to `q`, capped by `t`, and confirmed with 1024 directions below 0.1. `d_ref` is an upper bound of the
  nearest distance, so a low ratio is a candidate, not a proof.

- **Zero off surface:** the correct-side safety is exactly zero at a point classified inside or outside.
- **Box-like safety:** an exterior safety equals either the Euclidean bounding-box distance or its largest axial
  component, within 16 machine epsilons times coordinate scale. The box distance must exceed kTolerance and the
  closest point on the box must be classified outside the solid. This last condition excludes useful tight bounds
  such as Box faces and Tube caps. Equality alone does not establish a defect: compare the replay with a verified
  independent safety, such as native Geant4 on the identical point.
- **Output:** points checked, minimum ratio, counts of each detector, and candidate points with replay commands.
  Replays print the safety, `d_ref`, the ratio and both box distances. Candidates never fail the family.

```bash
<build-dir>/test/ShapeContractTest -tier medium -test_family safety_usefulness -case_name gentrap_twisted
# Use the exact parameters printed by that run.
<build-dir>/test/ShapeContractTest -tier medium -test_family safety_usefulness -case_name gentrap_twisted \
  -seed 67 -stream_id 45 -npoints 4998 -replay_index 1262
ctest --test-dir <build-dir> -L safety_usefulness --output-on-failure
```

Register with `-DVECGEOM_SHAPE_CONTRACT_SAFETY_USEFULNESS=ON`. Both optional families remain excluded from `all`
and from default CTest registration unless their options are enabled.

## Sampling Tiers

Current default sampling statistics are:

| Tier | Default points | Intended use |
| --- | --- | --- |
| `fast` | `10000` | merge-request / smoke coverage |
| `medium` | `100000` | heavier regular validation |
| `slow` | `1000000` | nightly / stress validation |

By default the three tiers use the same deterministic sample stream for a given solid and differ only by the number of points. A solid can opt into an independent `medium` or `slow` profile through `TestCaseSolid`, but the default policy is:

- same seed,
- same `stream_id`,
- same outside-point sampling tuning,
- only higher statistics in larger tiers.

This makes `medium` a superset of `fast`, and `slow` a superset of both, unless a solid explicitly overrides that behavior.

## CTest Registration

CTest registers only one tier at configure time through:

```cmake
-DVECGEOM_SHAPE_CONTRACT_CTEST_TIER=<fast|medium|slow>
```

The default is `medium`.

The local helper executable is always available for all tiers:

```bash
.../ShapeContractTest -tier fast   ...
.../ShapeContractTest -tier medium ...
.../ShapeContractTest -tier slow   ...
```

CTest registers every configured solid case with all sampled helper families.
The opt-in `offband` family is registered separately, for the built-in solids and, with
`VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS`, the LHC solids, with
`-DVECGEOM_SHAPE_CONTRACT_OFFBAND=ON` (label `offband`), and the opt-in `safety_usefulness` family with
`-DVECGEOM_SHAPE_CONTRACT_SAFETY_USEFULNESS=ON` (label `safety_usefulness`).
If a new case exposes a real bug, fix the bug before adding that case to the
CTest registry.

## Building and Running

### Configure the CTest Tier

Choose the CTest tier at configure time with:

```bash
cmake -S . -B <build-dir> -DVECGEOM_SHAPE_CONTRACT_CTEST_TIER=<fast|medium|slow>
cmake --build <build-dir>
```

### Run Through CTest

```bash
cd <build-dir>
ctest --output-on-failure -R 'ShapeContractTest:medium:'
ctest --output-on-failure -R 'ShapeContractTest:slow:'
```

### Run the Executable Directly

```bash
<build-dir>/test/ShapeContractTest -help
<build-dir>/test/ShapeContractTest -list_cases
<build-dir>/test/ShapeContractTest -list_families
<build-dir>/test/ShapeContractTest -list_test_families
<build-dir>/test/ShapeContractTest -list_manual_cases
```

Examples:

```bash
<build-dir>/test/ShapeContractTest -tier fast -test_family contracts -case_name box
<build-dir>/test/ShapeContractTest -tier fast -test_family all -family tube
<build-dir>/test/ShapeContractTest -tier slow -test_family normals -case_name sphere_section
<build-dir>/test/ShapeContractTest -tier fast -test_family manual_edge_cases -case_name box
```

With no arguments, the executable runs the `fast` `contracts` family for every configured solid.

## Debugging Failures

### Sampled Families

When a sampled family fails, the error report prints a **How to debug** block containing:

- the first recorded occurrence,
- a copy-pasteable replay command,
- the replay function,
- the evaluator function,
- the geometry API involved,
- the implementation-oriented function name for `gdb`,
- any supporting API used in the check.

Typical workflow:

1. Run the failing test directly or through CTest.
2. Copy the `replay_command`.
3. Rerun it directly:

```bash
<build-dir>/test/ShapeContractTest \
  -tier slow \
  -test_family normals \
  -case_name polycone_nearly_repeated_z \
  -seed 50 \
  -stream_id 28 \
  -npoints 1000000 \
  -replay_index 19901
```

4. If needed, debug with `gdb` and the printed `implementation_function`.

`-replay_index` is only valid for a single solid and a single sampled helper family.

### Manual Edge Cases

Manual cases are already explicit reproductions. Use:

```bash
<build-dir>/test/ShapeContractTest \
  -tier fast \
  -test_family manual_edge_cases \
  -case_name box \
  -manual_case_name box_inside_exit_positive_x
```

For manual cases, use `-manual_case_name`, `-manual_method`, and `-manual_topology` instead of `-replay_index`. For example, all curated three-surface exit-normal hits can be selected with `-manual_method exit_normal -manual_topology vertex`.

## CLI Summary

| Option | Meaning |
| --- | --- |
| `-tier <fast|medium|slow>` | sampling tier |
| `-test_family <...>` | helper family |
| `-case_name <name|all>` | one configured solid case |
| `-family <name|all>` | all solids in one shape family |
| `-npoints <count>` | override the configured sample count |
| `-seed <seed>` | override the deterministic base seed |
| `-stream_id <id>` | override the logical deterministic sub-stream |
| `-replay_index <index>` | replay one sampled ray |
| `-grazing_tolerance <value>` | tilt grazing rays in the `surface` family |
| `-gdml <file>` | replace the built-in solids by the volumes of a GDML solid collection |
| `-keep_going` | report failing sampled `(case, family)` pairs and continue; exit 1 at the end |
| `-manual_case_name <name|all>` | select one curated manual case |
| `-manual_method <...|all>` | filter manual cases by helper family |
| `-manual_topology <inside|surface|edge|vertex|outside|all>` | filter manual cases by ray-origin or exit-hit topology |
| `-list_cases` | print configured solid cases |
| `-list_families` | print configured shape families |
| `-list_test_families` | print configured helper families |
| `-list_manual_cases` | print curated manual edge cases |
| `-help` | print usage |

## GDML Solid Collections

`-gdml <file>` replaces the built-in registry by one case per non-world logical
volume of a GDML file. The case name is the volume name and the solid is tested
standalone with an identity placement; lengths are read in millimeters.
`-case_name`, `-family`, `-list_cases`, `-list_families`, replay, and benchmark
modes work unchanged, and replay commands printed on failure include the
`-gdml` option. Manual edge cases always refer to the built-in registry.

Per-case properties are derived from the loaded solid:

| Property | Rule |
| --- | --- |
| `family` | built-in family label of the solid type (`boolean` for Boolean solids) |
| `solid_tolerance` | planar types and GenTrap `kTolerance`, Ellipsoid/EllipticalTube `kTolerance`, cone types `kTolerance`, other curved types `kConeTolerance`; Booleans use the loosest leaf tolerance |
| `seed`, `stream_id` | hash of the case name, so sampling does not depend on file order |

Any GDML geometry can be used this way, including a full detector file, to check
one volume with `-case_name <volume>`.

Boolean and multi-union solids estimate their surface area by Monte Carlo and
cache it in the unplaced solid, which several volumes may share. Before sampling,
each case fills these caches bottom-up with seeds derived from each composite
node, so a single-case replay samples the same points as the collection run.
The `ShapeContractTest:gdml_replay` CTest (registered with `VECGEOM_GDML`) checks
this on `test/gdml/gdmls/shared_nested_boolean.gdml`.

### Curated LHC Solid Collection

`test/gdml/gdmls/lhc_solids.gdml` holds 231 real solids from ALICE, ATLAS
(including the EMEC GenericTrap geometry), CMS (DD4hep and native D110 exports),
and LHCb. Solids were grouped by a coarse
topology key (type plus wall, phi-section, profile, extreme-aspect, and Boolean
operand/rotation/depth features) and one representative was kept per key. Extra
members make each solid type cover every size decade it spans in the source
geometries, from sub-millimeter to kilometer-scale mirror spheres. The comment
before each solid records its key, source geometry, and original name.

```bash
<build-dir>/test/ShapeContractTest -gdml test/gdml/gdmls/lhc_solids.gdml -list_cases
<build-dir>/test/ShapeContractTest -gdml test/gdml/gdmls/lhc_solids.gdml -tier fast -test_family all \
    -keep_going
<build-dir>/test/ShapeContractTest -gdml test/gdml/gdmls/lhc_solids.gdml -tier slow -test_family all \
    -case_name box_plate
```

The CTest cases are registered by default when `VECGEOM_GDML=ON`
(`VECGEOM_SHAPE_CONTRACT_LHC_SOLIDS`, default ON; set it OFF to skip them):

```bash
cmake -S . -B <build-dir> -DVECGEOM_GDML=ON
ctest --test-dir <build-dir> -L lhc_solids
```

They register as `ShapeContractTest:<tier>:lhc_solids:<case>` in the configured
CTest tier, with a 300 s per-test timeout. Deep Boolean trees dominate: the
heaviest case takes ~13 s fast and ~41 s medium, and the registered cases take
about 50 s at medium with `ctest -j 8`. Six deep Boolean cases need 75-310 s each at
the slow tier, so `SHAPE_CONTRACT_LHC_SLOW_EXCLUDED_CASES` keeps them out of a
slow-tier registration (heaviest remaining ~12 s); run them explicitly with
`-tier slow` or `-npoints`.

All LHC solids pass every contract family at `-tier slow -npoints 10000000`,
so all of them are registered. `SHAPE_CONTRACT_LHC_KNOWN_FAILING_CASES` in
`test/CMakeLists.txt` is empty; a case exposing a new kernel defect can be listed
there to keep it out of CTest (it stays runnable through `-gdml`) until the defect
is fixed and the case passes at 10M points.
Tiers do not share sample prefixes, so the registered set is validated separately
at fast, medium and slow.

Thin shells and some Boolean trees receive fewer inside samples than requested
(the sampler reports `generated only N/M`), so their effective statistics are
lower than the tier nominally implies.

## Adding a New Sampled Solid

1. Add a `Make...TestSolid()` factory in the matching family header under `test/VecGeomTest/`.
2. Add the case to `GetTestCaseSolids()` in `TestCaseSolids.h`, grouped with the same shape family.
3. Give it:
   - a stable `case_name`,
   - a factory function,
   - an `implementation_debug_type`,
   - default `fast`, `medium`, and, if needed, `slow` sampling profiles.
4. Add the same `case_name` to `SHAPE_CONTRACT_SOLID_CASES` in `test/CMakeLists.txt`.
5. Rebuild and run:

```bash
cmake -S . -B <build-dir> -DVECGEOM_SHAPE_CONTRACT_CTEST_TIER=medium
cmake --build <build-dir>
<build-dir>/test/ShapeContractTest -tier fast   -test_family contracts -case_name <new_case>
<build-dir>/test/ShapeContractTest -tier medium -test_family contracts -case_name <new_case>
<build-dir>/test/ShapeContractTest -tier slow   -test_family contracts -case_name <new_case>
cd <build-dir>
ctest --output-on-failure -R 'ShapeContractTest:'
```

6. If the case exposes a real bug, fix the bug before adding the case to
   `SHAPE_CONTRACT_SOLID_CASES`.

## Adding a New Manual Edge Case

1. Choose an existing `solid_case_name` from `TestCaseSolids.h`.
2. Add a `ManualEdgeCase` entry in `TestCaseManualEdgeCases.h`, grouped with the same shape family.
3. Set:
   - `target_family_name` to the helper family you want to reproduce,
   - `topology` to `inside`, `surface`, `edge`, or `outside` for ordinary helper replays,
   - `point`,
   - either `direction`, or `target_point` with `uses_target_point = true` for outside-to-inside style reproductions.
4. For `surface` manual cases, set `grazing_tolerance` if you want the case to use a near-grazing direction instead of exact grazing.
   For `exit_normal`, use `MakeExitNormalCase`; supply the hit topology (`surface`, `edge`, or `vertex`), incident-surface names, expected hit point, validity expectation, and every acceptable supporting normal.
5. Run:

```bash
<build-dir>/test/ShapeContractTest -list_manual_cases
<build-dir>/test/ShapeContractTest \
  -test_family manual_edge_cases \
  -case_name <solid_case_name> \
  -manual_case_name <new_manual_case>
```

6. Manual cases registered for CTest must pass. Keep known-failing
   reproductions out of the registered manual CTest set until the corresponding
   bug is fixed.

## Code Map

| Path | Role |
| --- | --- |
| `test/core/ShapeContractTest.cpp` | CLI runner, family dispatch, replay, in-process sample cache |
| `test/VecGeomTest/ShapeContractChecks.h` | reusable helper-family implementations and replay helpers |
| `test/VecGeomTest/TestCaseSolids.h` | sampled solid registry |
| `test/VecGeomTest/TestCaseGdmlSolids.h` | sampled cases loaded from a GDML solid collection |
| `test/gdml/gdmls/lhc_solids.gdml` | curated LHC solid collection |
| `test/VecGeomTest/ShapeOffBandChecks.h` | opt-in off-band shallow-ray family |
| `test/VecGeomTest/TestCaseManualEdgeCases.h` | curated manual reproductions |
| `test/CMakeLists.txt` | CTest registration for sampled and manual shape-contract cases |
| `test/VecGeomTest/ShapeTester.*` | legacy wrapper and whole-solid compatibility path |

### EllipticalCone physical surface-band regression

`TestEllipticalCone` sweeps physical normal offsets inside and beyond
`+/-kTolerance` across scales, aspect ratios and both cuts, with normal and
shallow entry/exit directions. Separate axis checks cover an apex cut and
normal validity below the apex. The lateral predicate refines the conservative
safety with its physical gradient; it does not rescale positive safety values.
The shifted-apex and ray-interval rejection thresholds are distinct from the
physical surface band and retain their existing values.
