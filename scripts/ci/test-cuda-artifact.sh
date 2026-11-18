#!/usr/bin/env bash
# Exercise an existing CUDA build from a different directory without recompiling.
set -euo pipefail
cd "$CI_PROJECT_DIR"
scope=${VECGEOM_CUDA_TEST_SCOPE:-smoke}
if [[ "$scope" != smoke && "$scope" != full && "$scope" != gpu && "$scope" != host ]]; then
  echo 'VECGEOM_CUDA_TEST_SCOPE must be smoke, full, gpu or host.' >&2
  exit 1
fi
mkdir -p ci-logs
exec > >(tee ci-logs/artifact-test.log) 2>&1

printf 'Consumer commit: %s\nRunner: %s %s\nBuild job: %s\n' \
  "$CI_COMMIT_SHA" "$CI_RUNNER_ID" "$CI_RUNNER_DESCRIPTION" "${VECGEOM_CUDA_BUILD_JOB_ID:-same-pipeline dependency}"
uname -a
if command -v lscpu >/dev/null; then lscpu; fi
cat /proc/loadavg
for resource in /sys/fs/cgroup/cpu.max /sys/fs/cgroup/cpu.stat /sys/fs/cgroup/memory.max; do
  if [[ -r "$resource" ]]; then
    printf '%s: ' "$resource"
    cat "$resource"
  fi
done
if [[ "$scope" == host ]]; then
  echo 'Host tests on a CPU worker; NVIDIA device nodes:'
  compgen -G '/dev/nvidia*' || true
else
  nvidia-smi
  nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv
fi

if [[ -n "${VECGEOM_CUDA_BUILD_JOB_ID:-}" ]]; then
  curl --fail --location --silent --show-error \
    --header "JOB-TOKEN: $CI_JOB_TOKEN" \
    "$CI_API_V4_URL/projects/$CI_PROJECT_ID/jobs/$VECGEOM_CUDA_BUILD_JOB_ID/artifacts" \
    --output cuda-build-artifacts.zip
fi

python3 - <<'PY'
import json
import os
import re
import shutil
import zipfile
from pathlib import Path

project = Path(os.environ["CI_PROJECT_DIR"])
runtime = project / "cuda-runtime"
runtime.mkdir()
if os.environ.get("VECGEOM_CUDA_BUILD_JOB_ID"):
    with zipfile.ZipFile("cuda-build-artifacts.zip") as archive:
        assert all((runtime / name).resolve().is_relative_to(runtime) for name in archive.namelist())
        archive.extractall(runtime)
else:
    # GitLab has downloaded the producer artifacts through the needs dependency.
    for directory in ("build", "install"):
        (project / directory).rename(runtime / directory)
    (runtime / "ci-logs").mkdir()
    for name in ("lcg-build.log", "registered-tests.json"):
        shutil.copyfile(project / "ci-logs" / name, runtime / "ci-logs" / name)
cache = (runtime / "build/CMakeCache.txt").read_text()
original = re.search(r"^CMAKE_HOME_DIRECTORY:INTERNAL=(.+)$", cache, re.M).group(1)
log = (runtime / "ci-logs/lcg-build.log").read_text()
build_sha = re.search(r"^Commit: ([0-9a-f]{40})$", log, re.M).group(1)
(project / "ci-logs/build-sha.txt").write_text(build_sha + "\n")
view = re.search(r"^(/cvmfs/\S+/lcg/views/\S+)$", log, re.M).group(1)
(project / "ci-logs/runtime-lcg-view.txt").write_text(view + "\n")
for test_file in (runtime / "build/test").rglob("*.cmake"):
    text = test_file.read_text()
    text = text.replace(original + "/build/", str(runtime / "build") + "/")
    text = text.replace(original + "/install/", str(runtime / "install") + "/")
    text = text.replace(original + "/", str(project) + "/")
    test_file.write_text(text)
registered = json.loads((runtime / "ci-logs/registered-tests.json").read_text())
binaries = set()
for test in registered["tests"]:
    executable = test["command"][0]
    if executable.startswith(original + "/build/"):
        executable = runtime / "build" / executable.removeprefix(original + "/build/")
        assert executable.is_file(), executable
        executable.chmod(executable.stat().st_mode | 0o111)
        binaries.add(str(executable))
libraries = sorted({str(path.parent) for path in runtime.rglob("*.so*") if path.is_file()})
for library in runtime.rglob("*.so*"):
    if library.is_file():
        binaries.add(str(library))
(project / "ci-logs/binary-paths.txt").write_text("\n".join(sorted(binaries)) + "\n")
(project / "ci-logs/runtime-library-path.txt").write_text(":".join(libraries))
print(f"Build commit: {build_sha}; relocated build: {runtime / 'build'}")
PY

# Consumer-only CI changes are allowed; the compiled code and test inputs must match.
git diff --exit-code "$(cat ci-logs/build-sha.txt)" "$CI_COMMIT_SHA" -- \
  . ':!.gitlab-ci.yml' ':!scripts/ci/**' ':!docs/gitlab_gpu_ci.md'

set +u
unset CC CXX FC
source /cvmfs/sft.cern.ch/lcg/contrib/cuda/12.4/x86_64-el9/setup.sh
source "$(cat ci-logs/runtime-lcg-view.txt)/setup.sh"
set -u
export LD_LIBRARY_PATH="$CI_PROJECT_DIR/cuda-runtime/install/lib64:$(cat ci-logs/runtime-library-path.txt):${LD_LIBRARY_PATH:-}"

tests='^(IndexedBVHVolumeDeviceProbe|BVHSplitDeviceInitProbe|BVHDeviceInitProbe|GeometryTest-Device-trackML)$'
selection=(-R "$tests")
parallel=1
case "$scope" in
  full) selection=() ;;
  gpu) selection=(-L cuda) ;;
  host) selection=(-LE cuda); parallel="$CTEST_PARALLEL_LEVEL" ;;
esac
mapfile -t binaries < ci-logs/binary-paths.txt
sha256sum "${binaries[@]}" > ci-logs/binaries.sha256
"${CUDACXX%/*}/cuobjdump" --list-elf cuda-runtime/install/lib*/libvecgeom_final.so
"${CUDACXX%/*}/cuobjdump" --list-ptx cuda-runtime/install/lib*/libvecgeom_final.so
ctest --test-dir cuda-runtime/build/test --show-only=json-v1 "${selection[@]}" > ci-logs/artifact-test-list.json
python3 - <<'PY'
import json
import os
from pathlib import Path

expected = {"IndexedBVHVolumeDeviceProbe", "BVHSplitDeviceInitProbe", "BVHDeviceInitProbe", "GeometryTest-Device-trackML"}
producer = json.loads(Path("cuda-runtime/ci-logs/registered-tests.json").read_text())
scope = os.environ.get("VECGEOM_CUDA_TEST_SCOPE", "smoke")
if scope == "full":
    expected = {test["name"] for test in producer["tests"]}
elif scope in {"gpu", "host"}:
    gpu = {
        test["name"]
        for test in producer["tests"]
        if any(prop["name"] == "LABELS" and "cuda" in prop["value"] for prop in test.get("properties", []))
    }
    assert gpu, "Producer must label all GPU-required tests before selecting a split"
    all_names = {test["name"] for test in producer["tests"]}
    expected = gpu if scope == "gpu" else all_names - gpu
registered = json.loads(Path("ci-logs/artifact-test-list.json").read_text())
assert {test["name"] for test in registered["tests"]} == expected
print(f"Selected {len(expected)} tests for {scope} from {len(producer['tests'])} registrations")
PY
printf 'CI_PHASE test %s; scope=%s\n' "$(date -u +%FT%TZ)" "$scope"
ctest --test-dir cuda-runtime/build/test --output-on-failure --no-tests=error \
  --parallel "$parallel" --timeout 900 "${selection[@]}" --output-junit "$CI_PROJECT_DIR/ci-logs/artifact-tests.xml"
printf 'CI_PHASE done %s\n' "$(date -u +%FT%TZ)"
sha256sum --check ci-logs/binaries.sha256
