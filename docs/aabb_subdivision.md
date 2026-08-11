# BVH Daughter AABB Subdivision

VecGeom can represent one placed daughter by several conservative
axis-aligned bounding boxes in its mother's bounding volume hierarchy (BVH).
This reduces empty space in loose AABBs, especially for elongated or rotated
solids, while preserving the original daughter identity.

Subdivision changes only BVH candidate filtering. It does not change the
placed solid, the logical-volume topology, or the solid distance kernels. The
global default is `off`; applications must select subdivision before BVHs are
built.

See [Indexed BVH](indexed_bvh.md) for the hierarchy representation, current
integrations, and CPU/GPU query model. This document focuses on subdivision policy and
configuration.

## Configuration

The primary interface is `vecgeom::BVHManager` in
`VecGeom/management/BVHManager.h`.

```cpp
using namespace vecgeom;

// Build or load the geometry, then compute the baseline daughter AABBs.
GeoManager::Instance().CloseGeometry();

BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kFast);
BVHManager::SetBuildThreadCount(BVHManager::kCPUCount);

BVHManager::Init();
```

Both `CloseGeometry()` and the configuration calls must complete before
`BVHManager::Init()`. There is no required ordering between them:
`CloseGeometry()` computes the baseline daughter AABBs, while the setters only
store configuration consumed by `Init()`. Changing configuration after
`Init()` does not rebuild existing BVHs. Configure and initialize once for each
geometry setup.

When an application explicitly rebuilds the same setup, `Init()` constructs a
complete replacement before publishing it. A failed rebuild leaves the previous
host BVHs, build statistics, and exportable recipe decisions available; a
successful rebuild releases the previous hierarchy after publication.

### Modes

`M` is the requested number of equal-width intervals into which the original
mother-frame AABB is divided along one selected axis. Each non-empty interval
produces one tightened slab AABB, so the final box count can be smaller than `M`
when clipped-extent queries prove some intervals empty. `M=1` is the unsplit
AABB baseline. VecGeom accepts at most `kMaximumAABBSubdivisionM` (currently
1024) intervals per daughter. This structural limit is far above the automatic
mode defaults and protects live configuration and persisted-recipe loading from
impractical allocations.

| Mode | Intended use | Axis and M search | Default maximum M |
|---|---|---|---:|
| `kOff` | Production default and reference behavior | No subdivision | 1 |
| `kFast` | Bounded production-style experiment | One estimated axis; bounded M from AABB aspect ratio | 4 |
| `kBalanced` | Offline tuning with moderate build and memory cost | One axis for moderately loose AABBs; all axes for very loose AABBs | 8 |
| `kNavigation` | Build-time/navigation trade-off studies | All axes and a wider M scan | 20 |

`kFast` is the production-oriented opt-in mode. `kBalanced` and
`kNavigation` are experimental modes for studying initialization, memory, and
navigation trade-offs. Selecting a mode never guarantees that every daughter
will be split; a daughter keeps its original AABB unless a candidate satisfies
the configured acceptance rules.

### BVHManager controls

| Interface | Effect |
|---|---|
| `SetAABBSubdivisionMode(mode)` | Select the global mode for future BVH builds. |
| `GetAABBSubdivisionMode()` | Return the selected mode after environment defaults are applied. |
| `SetAABBSubdivisionMaxM(maxM)` | Apply one positive maximum-M override to all automatic modes; use `0` or a negative value to restore per-mode defaults. |
| `GetAABBSubdivisionMaxM()` | Return the uniform override, or `0` when mode defaults apply. |
| `SetAABBSubdivisionConfig(config)` | Replace the complete host build configuration and clear the uniform maximum-M override. |
| `GetAABBSubdivisionConfig()` | Return the effective host configuration. |
| `GetBuildStatistics()` | Return timings, counts, and memory estimates from the most recent `Init()`. |
| `ReadAABBSubdivisionRecipe(file)` | Load fixed daughter axis/`M` decisions for the next `Init()`. |
| `WriteAABBSubdivisionRecipe(file)` | Export split decisions from the most recent successful `Init()`. |
| `ClearAABBSubdivisionRecipe()` | Discard the loaded recipe and disable environment loading for later builds in this process. |
| `SetBuildThreadCount(count)` | Configure VecGeom's built-in synchronous executor. |
| `SetBuildExecutor(executor)` | Install a non-owned framework executor for future builds. |

`AABBSubdivider` in `VecGeom/volumes/utilities/AABBSubdivider.h` is the
lower-level host utility used by the manager. `Subdivide(placed, M, config)`
requests an exact-M study candidate on the best axis and falls back to the
unsplit AABB if no valid slab set is produced, while
`SubdivideAuto(placed, config)` applies the selected automatic heuristic and
returns `AABBSubdivisionResult` diagnostics. Calling these utilities does not
install their boxes into a logical volume's BVH.

The full tuning structure is `AABBSubdividerConfig` in
`VecGeom/management/BVHSubdivisionOptions.h`. Its defaults are:

| Field | Default | Meaning |
|---|---:|---|
| `fastMaxM` | 4 | Hard M limit for Fast. |
| `balancedMaxM` | 8 | Hard M limit for Balanced. |
| `autoMaxM` | 20 | Hard M limit for Navigation. |
| `fastMinAABBInflation` | 5.0 | Minimum transformed/local AABB surface-area ratio considered by Fast. |
| `balancedMinAABBInflation` | 1.5 | Minimum transformed/local ratio considered by Balanced. |
| `balancedFullSearchAABBInflation` | 3.0 | Ratio above which Balanced tests every axis. |
| `fastMinReduction` | 0.15 | Minimum unpenalized surface-area reduction accepted by Fast. |
| `balancedMinReduction` | 0.15 | Minimum unpenalized reduction accepted by Balanced. |
| `navigationMinReduction` | 0.02 | Minimum unpenalized reduction accepted by Navigation. |
| `fastBoxPenalty` | 0.030 | Objective penalty per extra Fast slab, in units of the original AABB surface area. |
| `balancedBoxPenalty` | 0.020 | Objective penalty per extra Balanced slab. |
| `navigationBoxPenalty` | 0.002 | Objective penalty per extra Navigation slab. |
| `nonImprovingStopCount` | 2 | Consecutive non-improving M values before Balanced or Navigation stops. |
| `fastMinCostReduction` | 0.35 | Minimum estimated whole-BVH traversal-cost reduction required by Fast. |
| `balancedMinCostReduction` | 0.20 | Minimum estimated whole-BVH traversal-cost reduction required by Balanced. |
| `navigationMinCostReduction` | 0.20 | Minimum estimated whole-BVH traversal-cost reduction required by Navigation. |
| `nodeCost` | 1.0 | Relative cost of visiting one BVH node in the post-build estimate. |
| `boxCost` | 1.0 | Relative cost of testing one primitive AABB in the post-build estimate. |
| `solidCost` | 5.0 | Relative cost of one daughter solid distance call in the post-build estimate. |
| `minSafetyCostReduction` | 0.0 | Minimum estimated limited-Safety cost reduction required to use the split hierarchy; zero selects an original-AABB Safety BVH for a predicted regression, and a negative value always uses the split hierarchy. |
| `safetyNodeCost` | 1.0 | Relative cost of visiting one BVH node during a Safety query. |
| `safetyBoxCost` | 1.0 | Relative cost of testing one primitive AABB during a Safety query. |
| `safetySolidCost` | 1.0 | Relative cost of one daughter solid `SafetyToIn()` call. |
| `fastMaxDaughtersPerMother` | 100000 | Largest mother eligible for Fast; a non-positive value disables this gate. |
| `fastMinCandidateFractionPerMother` | 0.15 | Required fraction of Fast-prefiltered daughters in a mother; zero disables this gate. |

These fields are an expert interface. Record the complete configuration with
performance results; changing one threshold can alter build cost, memory, and
candidate ordering together.

### Process environment selection

Three runtime process environment variables support selection without changing
application code. They can be exported by a shell before the application is
launched; they are not CMake options or GDML metadata.

| Variable | Values |
|---|---|
| `VECGEOM_BVH_AABB_SUBDIVISION` | `off`, `fast`, `balanced`, or `navigation` |
| `VECGEOM_BVH_AABB_SUBDIVISION_MAX_M` | Positive uniform maximum M |
| `VECGEOM_BVH_AABB_SUBDIVISION_RECIPE` | Path to a persisted split-decision cache |

```bash
export VECGEOM_BVH_AABB_SUBDIVISION=fast
export VECGEOM_BVH_AABB_SUBDIVISION_MAX_M=4
export VECGEOM_BVH_AABB_SUBDIVISION_RECIPE=geometry.vgbvh
./application
```

Environment values are loaded lazily as defaults. Explicit `BVHManager` mode,
maximum-M, or full-configuration calls take precedence. Prefer the API when an
application has a controlled initialization sequence. An explicit recipe load
or clear takes precedence over `VECGEOM_BVH_AABB_SUBDIVISION_RECIPE`.
When the recipe path exists, `Init()` reads it. When the path is absent, `Init()`
uses the configured live heuristic and publishes the resulting recipe only
after the complete BVH build succeeds. An existing malformed, incompatible, or
stale file is diagnosed and may trigger live fallback, but is never overwritten
automatically. A failed environment load is retried by the next `Init()`, so
repairing or atomically replacing the file at the same path is sufficient;
remove it to regenerate the recipe from live heuristics.

### AdePT ATLAS follow-up

TODO: after the split-BVH integration is available in the VecGeom version used
by AdePT, run an ATLAS transport A/B comparison before proposing any AdePT
default. Keep geometry, primary particles, random seeds, physics configuration,
and GPU launch settings identical. Compare `kOff` with `kNavigation`, recording
geometry/BVH/device initialization separately from event throughput and checking
the application physics observables.

AdePT currently initializes the solid-model BVHs in
`AdePTTransport::InitBVH()`. For an explicit Navigation-mode trial, add the two
configuration calls before the existing `Init()` and `DeviceInit()` calls:

```cpp
void AdePTTransport::InitBVH()
{
  vecgeom::cxx::BVHManager::SetAABBSubdivisionMode(
      vecgeom::AABBSubdivisionMode::kNavigation);
  vecgeom::cxx::BVHManager::SetBuildThreadCount(
      vecgeom::cxx::BVHManager::kCPUCount);
  vecgeom::cxx::BVHManager::Init();
  vecgeom::cxx::BVHManager::DeviceInit();
}
```

The same first A/B test can be made without an AdePT source change:

```bash
VECGEOM_BVH_AABB_SUBDIVISION=off <adept-atlas-command>
VECGEOM_BVH_AABB_SUBDIVISION=navigation <adept-atlas-command>
```

For repeated Navigation runs, also set
`VECGEOM_BVH_AABB_SUBDIVISION_RECIPE` to reuse accepted axis/`M` decisions and
separate recipe reconstruction cost from the live heuristic search. This is an
application-integration follow-up; VecGeom remains `kOff` by default.

## Heuristic

Automatic subdivision uses five distinct decisions. The similarly named
thresholds apply at different stages and should not be interpreted as
interchangeable measures of quality.

### 1. Daughter prefilter

The builder first computes a cheap prefilter from existing daughter data. It
uses the ratio

```text
surface area of the transformed daughter AABB
------------------------------------------------
surface area of the solid's local Extent() AABB
```

Assemblies, degenerate AABBs, and daughters whose ratio is not strictly above
the mode's `*MinAABBInflation` threshold are not split. The name describes the
observed inflation of the placed AABB relative to the solid's local AABB; it
does not describe the expected navigation gain. Navigation deliberately tries
all non-assembly daughters and therefore has no inflation prefilter. Fast
uses its prefilter; Balanced uses the same ratio to choose its search tier.

### 2. Fast mother gate

Fast rejects a complete mother when its daughter count exceeds
`fastMaxDaughtersPerMother` or the fraction passing the prefilter is below
`fastMinCandidateFractionPerMother`. These mother-level gates bound temporary
products and avoid paying for a mapped BVH when only a sparse subset could
benefit. Balanced and Navigation do not apply these Fast-specific predicates.

### 3. Axis and M search

For each accepted candidate:

1. The original mother-frame AABB is divided into `M` uniform slabs along one
   selected mother-frame axis. The current implementation does not recursively
   refine individual slabs.
2. Each slab is tightened with the solid's host-only
   `CalculateClippedExtent()` implementation. Empty slabs are omitted.
3. Fast and the single-axis Balanced tier select the longest transformed-AABB
   axis and derive the largest M worth trying from the longest/second-longest
   aspect ratio.
4. Balanced switches to an all-axis search only when the inflation ratio is
   strictly above `balancedFullSearchAABBInflation`. Navigation always tests
   all non-degenerate axes for each M.
5. The selected candidate minimizes
   `sum(slab surface areas) / original surface area + penalty * extra slabs`.
6. The candidate is accepted only if its raw surface-area reduction also meets
   the mode threshold. Otherwise the daughter keeps its original AABB.

`balancedFullSearchAABBInflation` is a search-effort predicate, not an
acceptance threshold. A Balanced daughter between
`balancedMinAABBInflation` and `balancedFullSearchAABBInflation` still can be
split, but only the cheaper one-axis search is used.

### 4. Per-daughter objective and reduction gate

The objective is dimensionless. `extra slabs` is the number of non-empty slab
boxes minus one, and `penalty` is the configured cost assigned to each such
additional box. It represents memory growth, extra BVH traversal, and possible
duplicate daughter checks that surface-area reduction alone does not capture.
For example, the Fast penalty `0.030` adds `0.03` to the objective for each
extra box, equivalent to requiring an additional benefit of 3% of the original
AABB surface area to offset that box. This objective selects among candidates;
the separate minimum-reduction threshold remains a mandatory acceptance gate.

The `*MinReduction` fields apply to the unpenalized reduction
`(original surface area - sum of slab surface areas) / original surface area`.
They prevent a low-scoring candidate from being accepted when its absolute
geometric improvement is too small. A candidate at exactly the threshold is
accepted.

Surface area is a build-time proxy for expected ray false positives. It does
not model a particular direction distribution or topology, so a lower
objective is not a guarantee of faster navigation.

### 5. Whole-mother BVH cost gates

After all daughter choices for one logical volume are assembled, the builder
constructs the candidate split BVH and a temporary original-daughter BVH. The
first score estimates ray and Distance traversal from surface-area ratios in
the two complete trees:

```text
nodeCost * nodes + boxCost * boxes + candidateCost * candidates
```

Here `nodes`, `boxes`, and `candidates` are isotropic expected counts from the
tree surface-area model, not the literal number of daughters. A candidate is a
ray-intersected primitive box expected to reach the daughter test. Each
candidate has cost `solidCost` in both trees. Split traversal approaches the
daughter directly from the intersected slice and does not perform an
additional original-daughter AABB test.

The split tree is discarded unless
`(original score - split score) / original score` is at least the mode's
`*MinCostReduction` threshold.

A second, independent gate estimates limited-Safety work. Transport points are
boundary-biased, so the node term continues to use surface-area ratios. Leaf
box tests and daughter `SafetyToIn()` calls use occupied-volume ratios, which
model the zero-reach probability that a point lies in each box without random
sampling. Its score is

```text
safetyNodeCost * nodes + safetyBoxCost * boxes + safetySolidCost * candidates
```

Fast, Balanced, and Navigation use this same Safety score, weights, and
`minSafetyCostReduction` threshold. The modes differ in how they construct and
accept the split hierarchy for Distance; applying the common Safety comparison
to those different hierarchies can therefore select different Safety
representations.

The split hierarchy is used for Safety when it reduces this score by at least
`minSafetyCostReduction`. The default value zero permits a neutral estimate but
selects an original-daughter AABB hierarchy for a predicted Safety regression.
A negative value always uses the split hierarchy for Safety. This choice does
not remove subdivision: the split hierarchy remains active for Distance.

The two policies are deliberately separate. A hierarchy that helps directional
ray traversal can add enough nodes to slow isotropic Safety reduction. Failing
the Distance gate restores the original BVH and removes that mother's split
decisions. Failing only the Safety comparison retains the split boxes and adds
an original-AABB hierarchy used only by Safety. The original hierarchy's boxes,
nodes, and indices are transferred into the split `BVH` only in that case.

Valid decisions loaded from a persisted slicing recipe bypass the Distance
gate because the accepted axis and `M` are the persisted result. After the slab
boxes are reconstructed, VecGeom reruns only the inexpensive Safety hierarchy
comparison. No alternative split axes or values of `M` are tested.

The Distance complete-tree gate prevents individually attractive slices from
being kept when their additional nodes and boxes make the resulting BVH
unattractive as a whole. The Safety comparison selects the hierarchy used by
Safety without changing those Distance split decisions. Both remain geometric
estimates rather than models of how often transport reaches each logical
volume. Validate selected policies with a representative navigation workload.

## Clipped Extent Contract

`VUnplacedVolume::CalculateClippedExtent(axis, limits, transform, min, max)` is
a public, host-only virtual API. The query and returned interval are expressed
in the mother frame. `transform` follows the VecGeom placement convention for
the solid's local-to-mother relationship.

The contract is conservative:

- `true` means `[min,max]` contains the requested-axis projection of every
  point in the solid that also satisfies `limits`;
- `false` is allowed only when the implementation guarantees that its
  conservative envelope does not intersect `limits`;
- the three X/Y/Z projection queries for the same limits must agree on whether
  an intersection exists;
- a loose interval is correct but can reduce pruning quality;
- an under-covering interval or a false-empty result can miss a daughter and is
  a navigation correctness error.

The default implementation transforms the solid's local `Extent()` AABB with
the same `kAABBPadding` policy as the plain BVH path, then intersects that box
with the voxel limits. Solid-specific overrides may return tighter intervals.
If the three projections disagree on existence, `AABBSubdivider` falls back to
the original transformed AABB clipped to the slab limits instead of trusting a
partial result. `M=1` is the padded transformed `Extent()` AABB baseline.

The clipped extent is required to be optimal only with respect to the bounding
representation used by that implementation. An exact polyhedral or analytic
envelope should produce the tight projection of its intersection with the
limits; a fallback based on the local AABB is expected to be looser.
Overrides must also be reentrant: parallel BVH initialization can invoke the
const method concurrently on shared solid instances.

## BVH Representation And Traversal

There remains one BVH per logical volume. Its primitive count may exceed its
daughter count:

- every primitive box has an index within the built BVH;
- split BVHs store `box id -> daughter id` explicitly;
- all slabs from one daughter map to the same daughter id;
- unsplit daughter boxes coexist with split boxes in the same BVH;
- unsplit and surface-model BVHs retain identity primitive mapping.

`BVH::GetRootNChild()` reports primitive-box count, not daughter count, once
splitting is active. `GetRootNDaughter()` reports the original daughter count
for mapped BVHs and `GetDaughterId(boxId)` resolves a primitive to its daughter.
`GetDaughterAABBs()` returns the optional original-Safety box array, or null
when Safety uses the primary hierarchy.

Neither an original nor a split AABB is a physical boundary. The original AABB
encloses the whole daughter, so its ray-entry distance cannot be greater than
the first intersection with that daughter. Unsplit BVH traversal uses this
distance to pre-propagate closer to a far candidate before calling the solid,
which reduces floating-point error in the final propagated point.

A split AABB encloses only one clipped part of the daughter. Its ray-entry
distance can lie beyond the first intersection with another part of the same
daughter, so pre-propagating to it can move the query point inside the solid.
In that case `DistanceToIn()` returns a negative wrong-side value. Split
traversal clamps that residual to zero, making the candidate distance equal to
the slice approach. This is an upper bound on the true daughter entry.

The complete slice set conservatively covers the daughter. Therefore at least
one slice contains the true entry point and has an approach no larger than the
true distance. An upper bound from a later slice cannot prune that closer slice
or any ancestor that contains it. Traversing the closer slice recovers the true
daughter distance. This lets split traversal pre-propagate directly to each
slice, retaining the numerical benefit for far candidates without treating a
slice entry as a physical surface.

This argument requires every tested slice to intersect the ray within the
current best step. `AABB::IntersectInvDirApproach()` enforces that bound with a
rounding margin. A farther slice must be rejected, rather than reported with a
zero approach: querying its solid from the original point with an artificial
step cutoff could otherwise replace an already valid candidate. The
adversarial regression covers both a later-slice wrong-side query and this
step-bound predicate.

Safety uses a hierarchy chosen independently for each split logical volume.
When the Safety cost gate passes, it traverses the complete split-box
hierarchy. No individual slab bounds the whole daughter, but every daughter
point is contained by at least one slab. The minimum distance to all slabs
therefore cannot exceed the distance to the daughter and is a conservative
Safety bound. Inner BVH nodes and slab boxes can prune the query without
calling the solid when their bound is already beyond the requested Safety
limit.

When the Safety cost gate fails, Distance keeps the split hierarchy and Safety
traverses an optional hierarchy built from the original daughter AABBs. This is
stored in the same `BVH` object, not published as a second managed BVH. Its
original boxes, nodes, and indices are owned by that `BVH` only when this
fallback is selected. No per-track state or runtime policy decision is added.

The hierarchy choice is fixed for the complete logical-volume BVH during
initialization. Navigation dispatches once at the start of each Safety query:
identity-mapped unsplit BVHs use the original `BVH::ComputeSafety()` traversal,
while mapped split BVHs use `BVH::ComputeSplitSafety()`. The split method uses
the stored original-AABB hierarchy when present, otherwise the primary split
hierarchy, for the complete traversal. It does not switch after reaching a node
or primitive. This keeps split-specific mapping and hierarchy selection out of
the unsplit and surface-model hot paths. Distance queries always use the primary
split hierarchy.

When Safety uses split boxes, several relevant slabs can map to the same
daughter, so one query can call that daughter's `SafetyToIn()` more than once.
This is the same duplicate risk as distance candidate traversal and avoids
per-track checked-id storage. The focused regression test covers both outcomes:
multiple relevant slabs resolve one daughter, while split boxes reject an
empty corner of its original AABB without any solid call.

Split BVHs whose Safety gate accepts the primary hierarchy do not duplicate the
original daughter AABBs. The baseline boxes computed by `ABBoxManager` remain
available to the host builder, but they are attached to a split `BVH` only as
part of a selected original-Safety hierarchy. The clipped-extent shape contract
validates complete uniform M=20 slab coverage for every configured solid case,
through the same `AABBSubdivider` fallback used during production initialization.

The primitive map is copied with every split BVH to the GPU. Original daughter
AABBs and their hierarchy are copied only when the Safety fallback selected
them. Subdivision and `CalculateClippedExtent()` run only during host
initialization; the resulting BVH traversal is host/device code.

Multiple boxes can cause the same daughter distance to be evaluated more than
once for one ray. Traversal does not maintain a per-ray cache of checked
daughter ids, because that state is unsuitable for general GPU tracks. The
heuristic's surface-area objective and box penalty limit this risk indirectly;
measure navigation time and memory for the target topology.

## Parallel Initialization

The built-in executor is selected with `SetBuildThreadCount()`:

- `BVHManager::kCPUCount` uses `std::thread::hardware_concurrency()` and falls
  back to one worker when the standard library reports zero;
- `1` forces serial execution;
- `N > 1` caps execution at N workers.

The implementation also caps workers to the number of useful jobs. It does not
infer physical cores or assume an SMT factor.

Applications with their own initialization scheduler can derive from
`BVHBuildExecutor` and implement synchronous `ParallelFor(begin, end,
minGrainSize, task, context)`. The indices and callback are owned by VecGeom;
the executor only schedules disjoint ranges, invokes the supplied task, waits
for all work, and propagates failures before returning. An installed external
executor takes precedence over the built-in thread setting. It is non-owned and
must remain alive through every `BVHManager::Init()` that can observe it.

One initialization can issue ranges for daughter prefiltering, daughter
subdivision, and independent per-logical-volume BVH construction. Geometry and
solid data are immutable during these phases. Publication into the global BVH
table occurs only after workers complete.

The following adapter assumes `MyFrameworkScheduler::ParallelForRanges()` is a
synchronous framework operation that invokes its callback with disjoint
half-open ranges and propagates worker failures:

```cpp
class MyFrameworkExecutor final : public vecgeom::BVHBuildExecutor {
public:
  explicit MyFrameworkExecutor(MyFrameworkScheduler &scheduler)
      : fScheduler(scheduler)
  {
  }

  void ParallelFor(std::size_t begin, std::size_t end,
                   std::size_t minGrainSize,
                   vecgeom::BVHBuildRangeTask task,
                   void *context) override
  {
    fScheduler.ParallelForRanges(
        begin, end, minGrainSize,
        [task, context](std::size_t rangeBegin, std::size_t rangeEnd) {
          task(rangeBegin, rangeEnd, context);
        });
    // ParallelForRanges() must not return until every callback has completed.
  }

private:
  MyFrameworkScheduler &fScheduler;
};
```

Install the adapter only while its scheduler and executor remain alive:

```cpp
vecgeom::BVHManager::SetAABBSubdivisionMode(
    vecgeom::AABBSubdivisionMode::kFast);
vecgeom::GeoManager::Instance().CloseGeometry();

MyFrameworkScheduler scheduler;
MyFrameworkExecutor executor(scheduler);
vecgeom::BVHManager::SetBuildExecutor(&executor);
try {
  vecgeom::BVHManager::Init();
} catch (...) {
  vecgeom::BVHManager::SetBuildExecutor(nullptr);
  throw;
}
vecgeom::BVHManager::SetBuildExecutor(nullptr);
```

The adapter must cover every index in `[begin,end)` exactly once, but it must
not interpret an index or invoke BVH internals directly. The
`SetBuildThreadCount()` setting is ignored while an external executor is
installed.

## Diagnostics

`BVHManager::GetBuildStatistics()` returns the latest host build statistics.
The navigation benchmark prints the same data in `bvh_build_stats`:

| Benchmark field | Meaning |
|---|---|
| `init_s` | Total `BVHManager::Init()` wall time. |
| `box_prepare_s` | Wall time for all box-product preparation. |
| `prefilter_s` / `prefilter_worker_s` | Prefilter wall time / accumulated worker time. |
| `candidate_prepare_s` | Serial candidate reduction and job preparation. |
| `subdivision_s` / `subdivision_worker_s` | Clipped-extent subdivision wall time / accumulated worker time. |
| `box_assemble_s` | Serial assembly of daughter products by mother. |
| `recipe_validate_s` | Geometry validation and matching of persisted split decisions. |
| `recipe_rebuild_s` / `recipe_rebuild_worker_s` | Fixed-decision slab reconstruction wall time / accumulated worker time. |
| `recipe_auto_write_s` | Time spent preparing and publishing a missing environment-selected recipe file. |
| `bvh_construct_s` / `bvh_construct_worker_s` | BVH construction wall time / accumulated worker time. |
| `original_boxes`, `final_boxes`, `extra_boxes` | Box counts before and after subdivision. |
| `split_candidates`, `accepted_splits`, `split_boxes` | Candidate and accepted split counts. |
| `split_logical_volumes` | Logical volumes containing at least one split daughter. |
| `cost_evaluated_lvs`, `cost_rejected_lvs` | Split logical volumes evaluated by the post-build policies / reverted by the Distance gate. |
| `distance_cost_rejected_lvs` | Logical volumes reverted by the ray/Distance cost gate. |
| `original_safety_bvh_lvs` | Split logical volumes using an original-daughter AABB hierarchy for Safety. |
| `cost_rejected_splits`, `cost_rejected_extra_boxes` | Daughter decisions and added boxes removed by the Distance gate. |
| `fast_mother_skipped_daughters` | Daughters retained because a Fast mother gate rejected the mother. |
| `balanced_single_axis_candidates`, `balanced_multi_axis_candidates` | Balanced search-tier counts. |
| `host_bvh_bytes` | Approximate allocated host BVH array bytes. |
| `device_bvh_bytes` | Approximate device BVH array bytes, printed later in `bvh_device_build_stats`. |
| `recipe_entries_loaded`, `recipe_entries_used` | Mother entries parsed and accepted from the recipe file. |
| `recipe_entries_rejected`, `recipe_entries_missing` | Orphan/stale entries and current mothers without a valid entry. |
| `recipe_entries_live_built` | Mothers sent through the selected live fallback mode. |
| `recipe_split_decisions_used` | Persisted daughter axis/`M` decisions reconstructed. |
| `recipe_split_boxes_built` | Final clipped boxes rebuilt from those decisions. |
| `recipe_decision_bytes_retained` | Approximate host bytes retained for optional post-`Init()` recipe export. |
| `recipe_auto_write_created`, `recipe_auto_write_skipped`, `recipe_auto_write_failed` | Outcome of environment-controlled cache publication. A skipped publication means another initializer created the path first. |

Accumulated worker time can exceed wall time. Use wall fields for initialization
latency and worker fields to understand total CPU cost and scaling efficiency.
The `fast_inflation_*` counters describe the observed transformed/local AABB
ratio distribution and help tune prefilters.

`BVHNavigationBenchmark -bvhTraversalStats 1` performs an untimed diagnostic
replay that counts primitive boxes, solid calls, duplicate solid calls, and
the corresponding unsplit-BVH work. The benchmark reconstructs its comparison
BVH temporarily; it is independent of the optional original-AABB hierarchy
selected for production Safety. Navigation retains no per-track candidate
cache.

`BVHNavigationBenchmark -verbose 1` also prints the largest split logical
volumes as `bvh_split_volume` records. See
[BVH Navigation Benchmark](bvh_navigation_benchmark.md) for reference creation,
compact replay, CPU/GPU validation, timing, and failure replay.

A representative comparison starts from an unsplit reference:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh -bvhAABBSplit off \
  -ntracks 100000 -maxSteps 256 -refFormat compact \
  -refout geometry.bvhnav.ref geometry.gdml

<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh -bvhAABBSplit fast \
  -refin geometry.bvhnav.ref geometry.gdml
```

Correctness requires zero mismatches on valid, non-overlapping geometry.
Changing candidate order can expose a pre-existing overlap or coincident
sibling differently; replay such tracks and determine whether the reference is
already in a zero-step cycle before attributing the difference to subdivision.

## Persisted Slicing Recipes

The persisted slicing recipe stores the accepted split decision for each
daughter, not the final mother-frame boxes. The current subdivider uses `M`
uniform slabs along one mother-frame axis. Every split starts at the lower bound
and ends at the upper bound of the same transformed and padded daughter AABB
supplied by `ABBoxManager` to the live builder:

```text
width = (aabb.max[axis] - aabb.min[axis]) / M
```

Consequently a decision needs only the daughter id, axis, and `M`; no
floating-point offset, spacing, or box coordinate is persisted. Loading skips
the prefilter, heuristic objective, alternative axes, alternative values of
`M`, and rejected daughters. It runs one fixed reconstruction pass, evaluating
`CalculateClippedExtent()` only for the selected `M` slabs, and uses the normal
parallel BVH build executor for that work. The inexpensive post-build Safety
comparison then selects either those split boxes or an original-daughter AABB
hierarchy for Safety; it does not rerun split selection.

The versioned `.vgbvh` recipe file uses a fixed little-endian binary format.
Every integer is encoded and decoded explicitly by byte order; the writer never
dumps C++ structs, so host endianness and padding do not affect the file. The
format stores no floating-point values. It is not intended for manual editing.
The payload contains:

- format and VecGeom producer versions, build precision, BVH storage precision,
  world identity, and a geometry fingerprint;
- each mother logical-volume id, label, fingerprint, and daughter count;
- only accepted daughter splits, each represented by daughter id, axis, and
  uniform slab count `M`.

A magic header and format version identify the grammar. A checksum covers the
complete payload, while bounded counts, canonical daughter ordering, and range
checks reject truncated or structurally invalid records.

An unlisted daughter intentionally keeps its original AABB. A mother record
with no listed daughters is therefore a persisted no-split decision and still
bypasses the live prefilter.

### API workflow

Generate a persisted slicing recipe after a live build:

```cpp
BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kFast);
GeoManager::Instance().CloseGeometry();
BVHManager::Init();

std::string error;
if (!BVHManager::WriteAABBSubdivisionRecipe("geometry.vgbvh", &error)) {
  throw std::runtime_error(error);
}
```

Consume it after loading/closing the same geometry and before BVH
initialization:

```cpp
std::string error;
if (!BVHManager::ReadAABBSubdivisionRecipe("geometry.vgbvh", &error)) {
  throw std::runtime_error(error);
}

// Optional: controls only missing or rejected mothers.
BVHManager::SetAABBSubdivisionMode(AABBSubdivisionMode::kOff);
BVHManager::Init();
```

The process environment alternative is a read-through/write-on-miss cache:

```bash
export VECGEOM_BVH_AABB_SUBDIVISION_RECIPE=geometry.vgbvh
./application
```

If `geometry.vgbvh` is absent, the first successful `Init()` runs the selected
live mode and publishes the decisions. The next initialization reads that
file. Publication first writes a complete sibling temporary file, then creates
the destination without replacing an existing file; concurrent initializers
therefore do not silently overwrite the first published recipe. A publication
failure is reported through logging and build statistics but does not invalidate
the successfully constructed BVHs. The portable implementation uses a hard link
for atomic, no-replace publication; filesystems that do not support it report a
cache write failure instead of exposing a partially copied recipe file.

A valid persisted decision takes precedence over the selected live mode. The
mode and split-selection tuning are not part of compatibility because the
axis/`M` decision has already been made. They control only fallback for a
current mother that is missing from the file or fails validation. The current
Safety cost settings still choose which hierarchy serves Safety after fixed
slab reconstruction. Explicit
`ReadAABBSubdivisionRecipe()` and `ClearAABBSubdivisionRecipe()` calls override
the environment selector. Recipe input is one-shot: `Init()` consumes and
releases the parsed payload after assembling normal BVH products. A later
environment-selected rebuild reloads the file; an application using the API
must call `ReadAABBSubdivisionRecipe()` again.

### Validation and fallback

The saved file contains only the daughter id, split axis, and number of slices
`M`. It does not contain box coordinates. Before using the saved choices for a
logical volume, VecGeom compares the following with the current geometry:

- the logical-volume label;
- the daughter count, order, and labels;
- each daughter's solid type and storage size;
- each daughter's placement transform and original AABB.

If any of these values differ, VecGeom ignores the saved choices for that
logical volume and calculates them again using the selected subdivision mode.
Choices for other logical volumes in the same file can still be used.

VecGeom also checks the file checksum, format version, numeric precision, and
BVH storage width. It rejects malformed entries, invalid axes, and invalid
values of `M`. If a saved choice cannot produce valid slice boxes, VecGeom
calculates the choices again using the selected subdivision mode. These checks
do not call the solid extent methods.

The file records the VecGeom version that wrote it for information only. A file
from another VecGeom version can be used when its format and checked geometry
data still match. The slice boxes are always calculated by the current VecGeom
code.

This check does not compare every solid parameter. For example, a tube inner
radius can change without changing any value listed above. VecGeom may then
reuse the old axis and `M`, but it still calculates the slice boxes from the
current solid. Regenerate the file after changing the source geometry if the
split choices also need to be recalculated.

The parsed input object is released during `Init()`. VecGeom retains one compact
axis/`M` decision per split daughter, grouped only by logical volumes that
actually split, so `WriteAABBSubdivisionRecipe()` remains available after the
build. `recipe_decision_bytes_retained` reports this host cache. The resulting
host and device BVHs use split boxes for Distance and the hierarchy selected by
the Safety cost comparison. The decision cache is not copied to the GPU, and
neither representation adds per-track state.

### Benchmark workflow

`BVHNavigationBenchmark` can create and consume the same recipe file:

```bash
<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh -bvhAABBSplit fast \
  -bvhAABBRecipeOut geometry.vgbvh geometry.gdml

<build-dir>/test/gdml/BVHNavigationBenchmark \
  -navigator bvh -bvhAABBSplit off \
  -bvhAABBRecipeIn geometry.vgbvh geometry.gdml
```

Compare `bvh_recipe_read_s + navigator_init_s` with the live
`navigator_init_s`. The persisted run must report zero `split_candidates`, all
expected entries as used, nonzero `recipe_split_decisions_used` for split
geometries, and the same final box and navigation results as the live build.
GDML auxiliary embedding is not implemented; the recipe file and API avoid
requiring Geant4 or another geometry producer to know VecGeom managers.
