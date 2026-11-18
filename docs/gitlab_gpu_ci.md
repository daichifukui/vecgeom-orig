# GitLab GPU CI pilot

The opt-in `gpu_build_test` job tests VecGeom on CERN's shared `k8s-gpu` runner.
It supplements the existing GitLab CPU jobs and Jenkins CI
while the migration is evaluated.

## Run the trial

Once the pilot branch is available on GitLab, select **Build > Pipelines > New
pipeline**, choose the branch, and add the variable `VECGEOM_GPU_CI` with value
`1`. Without that variable the GPU job is absent. The current CPU jobs also
run in the trial pipeline. A GPU job failure fails the trial pipeline.

1. `gpu_build_test` first records the commit, runner, GPU, driver and CUDA
   compiler. The probe, compilation and tests share the same job and allocation.
2. It installs build dependencies in a CUDA 12.4.1 development image with pinned
   CMake 3.31.10 (the CUDA helpers require CMake 3.24 or newer), derives CUDA
   architectures from the assigned GPUs, configures VecGeom and builds the four
   selected device test targets. Tests run serially to avoid sharing GPU
   resources between test processes.
3. Inspect the job logs and the pipeline's test report. Logs, CMake diagnostics
   and JUnit results are retained for one week, including after failures when
   those files were produced.

The pilot uses the scalar backend, solid model, indexed navigation, GDML,
unspecialized volumes and Release configuration. ROOT, Geant4 and benchmarks
are disabled. VecCore and GoogleTest are downloaded by the existing CMake
configuration; no CVMFS mount or access to a Jenkins host is required.

## Initial coverage

| CTest name | Purpose |
| --- | --- |
| `IndexedBVHVolumeDeviceProbe` | Device BVH mapping and box predicates agree with the host. |
| `BVHSplitDeviceInitProbe` | Split BVH device mapping, cleanup and reinitialization. |
| `BVHDeviceInitProbe` | Upload and initialize the trackML GDML geometry and device BVHs. |
| `GeometryTest-Device-trackML` | Visit device geometry and compare it with host geometry. |

This is a feasibility test, not Jenkins coverage parity or a GPU solid-contract
suite. A successful pilot must include actual CUDA test execution, not only
`nvidia-smi` or a successful compile.

## Expand and decide on migration

Keep Jenkins enabled until the required configurations have passed on matching
commits in both systems. Obtain the active Jenkins job matrix from maintainers:
the repository's `Jenkinsfile` describes a single configurable platform, not the
complete set of jobs invoking it.

Map those jobs to GitLab coverage for compilers, scalar/Vc, Debug/Release,
specialization, ROOT/GDML, solid/surface models, indexed/tuple navigation and
CUDA versions/architectures. Then add full CTest and installation checks,
nightly schedules and any required CDash submission. The pilot deliberately
uses direct CMake/CTest commands and GitLab test reports rather than Jenkins's
dashboard scripts. Record queue time, build time, memory use and reproducibility
before making the new jobs required or retiring Jenkins jobs.

If the shared runner is unsuitable, ask maintainers for the relevant Jenkins
GPU node, GPU model/driver, software setup and an agreed test slot. Reuse the
same pilot commands there to distinguish runner/environment problems from
VecGeom failures. Registering a project runner on that machine, if needed, is a
separate infrastructure step requiring its administrator; change the pilot's
runner tag to the one assigned to that runner.

Runner selection follows [GitLab runner tags](https://docs.gitlab.com/ci/runners/configure_runners/#how-the-runner-uses-tags).

## Jenkins-like LCG matrix

### Compile CUDA without a GPU

Set `VECGEOM_CI_GROUP=lcg_cuda_compile` to select one compilation-only job on
the CPU `cvmfs` runner. It uses GCC13, CUDA 12.4, C++20, scalar/GDML and Release,
with `CMAKE_CUDA_ARCHITECTURES=75` for Tesla T4. Compilation does not require
`nvidia-smi` or a GPU: the architecture is supplied explicitly. All default
targets are built and installed; CTest registrations are recorded without
executing tests. The job lists the CUDA images embedded in the installed
library and retains installed files and test binaries as artifacts.

This validates compilation, not device execution. A later GPU job must use a
compatible runtime environment and retrieve the appropriate build artifacts;
relocation of the test paths and complete runtime packaging still need
qualification. Existing combined build/test jobs retain GPU discovery and
test execution. This job is selected through pipeline variables; the comment
bot does not yet expose this group.

To test an existing build before dedicated GPU runners are available, select
`VECGEOM_CI_GROUP=lcg_cuda_artifact_test` and set `VECGEOM_CUDA_BUILD_JOB_ID`
to its successful CPU compilation job ID. The shared `k8s-gpu` runner downloads
that archive, relocates the build, and runs the four initial CUDA device checks.
It adjusts CTest paths, loads the archived libraries, and verifies that the
binaries are unchanged after testing. Consumer-only CI changes are permitted;
compiled sources and test inputs must match. This is a focused artifact-handoff
check, not full-suite qualification or validation of the eventual private node.
The selected GPU model is recorded. The qualified T4 archive contains native
`sm_75` code without PTX in the final device library, so use a compatible T4
allocation for this artifact. An A100 allocation requires an appropriate build;
the shared tag does not guarantee a particular GPU model.

Set `VECGEOM_CI_GROUP=lcg_cuda_full_suite` to run a fresh CPU compilation and
then all registered tests serially on the shared GPU runner. The dependency
downloads the matching build automatically. This archive also includes the
GoogleTest runtime libraries needed beyond the four device checks, and native
code for both T4 (`75`) and A100 (`80`) allocations. Test names
must match the producer's complete registration list; no tests are excluded.
The job records test start/end markers and keeps JUnit for timing analysis.
An existing complete archive can instead be tested with the artifact-test group
and `VECGEOM_CUDA_TEST_SCOPE=full`.

### Separate host and GPU testing

The `cuda` CTest label identifies tests requiring GPU execution. It includes
CUDA-only device/surface checks and the two navigation targets whose CUDA
builds add device cases under existing CPU test names. In a CUDA-enabled build,
use `ctest -L cuda` for this set and `ctest -LE cuda` for its host-only complement.
Existing labels and full-suite behavior are preserved. CPU-only builds do not
label the navigation targets as CUDA tests.

Set `VECGEOM_CI_GROUP=lcg_cuda_split_suite` to compile once on a CPU runner and
then run the two complementary sets on CPU and GPU workers in parallel. Both
consume the same complete archive; host checks use the CPU job's four-way CTest
parallelism, while GPU checks remain serial. Selection is verified against the
producer's registration, preserving the complete suite across both jobs. The
CPU worker runs the CUDA build's host checks, including surface-model cases
absent from the LCG CPU rows (the ALICE surface rows cover their CPU variants).
The resolved producer LCG view is
reused for runtime setup rather than selecting a newer rolling view.

When CPU-matrix coverage is sufficient, `VECGEOM_CI_GROUP=lcg_cuda_gpu_suite`
selects just the CPU compilation and GPU-required test job. For existing
combined LCG build/test jobs, `VECGEOM_CUDA_TEST_SCOPE=gpu` likewise restricts
CUDA jobs to the `cuda` label while CPU-only jobs retain their full suite.
Without the opt-in selections, full-suite behavior is unchanged.

### Full build and test matrix

Set `VECGEOM_LCG_CI=qualify` to run three Release configurations: GCC13/default
CPU with the scalar backend, and GCC13 CUDA with AVX/Vc and GDML/scalar.
Set `VECGEOM_LCG_CI=full` to run all 20 nightly configurations below.
The existing GitLab CPU jobs remain enabled. The earlier standalone CUDA pilot
is enabled separately by `VECGEOM_GPU_CI=1`.

| Compiler | Runner | Option | Backends | Build types | Jobs |
| --- | --- | --- | --- | --- | --- |
| GCC13 | cvmfs | default | scalar, vc | Debug, Release | 4 |
| GCC14 | cvmfs | AVX | scalar, vc | Debug, Release | 4 |
| GCC16 | cvmfs | GDML | scalar, vc | Debug, Release | 4 |
| Clang22 | cvmfs | default | scalar, vc | Debug, Release | 4 |
| GCC13 | k8s-gpu | AVX | vc | Debug, Release | 2 |
| GCC13 | k8s-gpu | GDML | scalar | Debug, Release | 2 |

All matrix jobs use an EL9 container, probe their own allocation, source the
LCG environment, build, install and run CTest with JUnit output. The default
LCG view is `devgeantv/latest/x86_64+avx2+fma-el9-<compiler>-opt`. GCC14 uses
the complete `LCG_110a/x86_64-el9-gcc14-opt` view because ROOT is absent from
its development view. This stack difference is deliberate and is recorded in
job diagnostics. CUDA jobs source the existing CUDA 12.4 EL9 setup and detect
their own GPU architecture. GPU tests run serially; independent jobs may run
concurrently subject to shared runner capacity.

Debug jobs give curated LHC solid tests 1800 seconds each instead of the
300-second default. Their unoptimized nested Boolean checks can approach 15
minutes on shared runners. Samples, assertions and test selection are unchanged.
CUDA jobs allow three hours overall because the full serial Debug suite can
approach two hours on the shared allocations. This adds runtime margin without
changing the workload or its per-test limits.

The matrix follows the selected Jenkins nightly combinations and the repository
dashboard script's default options. Actual Jenkins extra options, exclusions
and MR/nightly triggering policy still need a matching comparison before
claiming full parity. No schedules are created by this opt-in configuration.

The five pre-existing ALICE-stack configurations are displayed as the `ALICE`
matrix group. Their original configuration names appear in the matrix job
names. ROOT/Vc versions, CMake settings, eight-way build/test parallelism and
the E03 exclusion are preserved. Shared setup installs the union of their
existing packages.

LCG jobs record host CPU information, available cgroup quotas and CPU accounting,
and UTC markers for configure, build, install and test phases. Host core counts
alone do not establish the job's CPU allocation. These diagnostics support
choosing build parallelism after observing the effective resource limits.

MR comment commands and their deployment requirements are described in
[CI comment bot](ci_comment_bot.md). The command handler is prepared separately
from enabling its hosted webhook service.

GPU load snapshots are taken at job startup and before CTest. They include
visible GPU utilization, memory and compute processes, plus host load averages.
A MIG allocation can hide activity in other slices; container namespaces do not
provide a complete inventory of other host jobs. These snapshots establish
visible activity rather than exclusive ownership of the physical host.
