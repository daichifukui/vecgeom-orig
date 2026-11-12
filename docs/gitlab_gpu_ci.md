# GitLab GPU CI pilot

The opt-in `gpu_probe` and `gpu_build_test` jobs test VecGeom on CERN's shared
`k8s-gpu` runner. They supplement the existing GitLab CPU jobs and Jenkins CI
while the migration is evaluated.

## Run the trial

Once the pilot branch is available on GitLab, select **Build > Pipelines > New
pipeline**, choose the branch, and add the variable `VECGEOM_GPU_CI` with value
`1`. Without that variable the GPU jobs are absent. The current CPU jobs also
run in the trial pipeline. GPU job failures fail the trial pipeline.

1. `gpu_probe` records the commit, runner, GPU, driver and CUDA compiler. A
   successful probe establishes scheduling and GPU visibility, but does not yet
   prove a CUDA kernel can run.
2. `gpu_build_test` installs build dependencies in a CUDA 12.4.1 development
   image with pinned CMake 3.31.10 (the CUDA helpers require CMake 3.24 or
   newer), configures VecGeom and builds the four selected device test targets.
   It derives CUDA architectures from its own assigned GPUs because it may run
   on a different machine from the probe. Tests run serially to avoid sharing
   GPU resources between test processes.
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
