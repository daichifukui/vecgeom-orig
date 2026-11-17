#!/usr/bin/env bash
# Exercise an existing CUDA build from a different directory without recompiling.
set -euo pipefail
cd "$CI_PROJECT_DIR"
scope=${VECGEOM_CUDA_TEST_SCOPE:-smoke}
if [[ "$scope" != smoke && "$scope" != full ]]; then
  echo 'VECGEOM_CUDA_TEST_SCOPE must be smoke or full.' >&2
  exit 1
fi
mkdir -p ci-logs
exec > >(tee ci-logs/artifact-test.log) 2>&1

printf 'Consumer commit: %s\nRunner: %s %s\nBuild job: %s\n' \
  "$CI_COMMIT_SHA" "$CI_RUNNER_ID" "$CI_RUNNER_DESCRIPTION" "${VECGEOM_CUDA_BUILD_JOB_ID:-same-pipeline dependency}"
nvidia-smi
nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv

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
source /cvmfs/sft.cern.ch/lcg/views/devgeantv/latest/x86_64+avx2+fma-el9-gcc13-opt/setup.sh
set -u
export LD_LIBRARY_PATH="$CI_PROJECT_DIR/cuda-runtime/install/lib64:$(cat ci-logs/runtime-library-path.txt):${LD_LIBRARY_PATH:-}"

tests='^(IndexedBVHVolumeDeviceProbe|BVHSplitDeviceInitProbe|BVHDeviceInitProbe|GeometryTest-Device-trackML)$'
if [[ "$scope" == full ]]; then
  tests='.*'
fi
mapfile -t binaries < ci-logs/binary-paths.txt
sha256sum "${binaries[@]}" > ci-logs/binaries.sha256
"${CUDACXX%/*}/cuobjdump" --list-elf cuda-runtime/install/lib*/libvecgeom_final.so
"${CUDACXX%/*}/cuobjdump" --list-ptx cuda-runtime/install/lib*/libvecgeom_final.so
ctest --test-dir cuda-runtime/build/test --show-only=json-v1 -R "$tests" > ci-logs/artifact-test-list.json
python3 - <<'PY'
import json
import os
from pathlib import Path

expected = {"IndexedBVHVolumeDeviceProbe", "BVHSplitDeviceInitProbe", "BVHDeviceInitProbe", "GeometryTest-Device-trackML"}
if os.environ.get("VECGEOM_CUDA_TEST_SCOPE") == "full":
    producer = json.loads(Path("cuda-runtime/ci-logs/registered-tests.json").read_text())
    expected = {test["name"] for test in producer["tests"]}
registered = json.loads(Path("ci-logs/artifact-test-list.json").read_text())
assert {test["name"] for test in registered["tests"]} == expected
PY
printf 'CI_PHASE test %s; scope=%s\n' "$(date -u +%FT%TZ)" "$scope"
ctest --test-dir cuda-runtime/build/test --output-on-failure --no-tests=error \
  --parallel 1 --timeout 900 -R "$tests" --output-junit "$CI_PROJECT_DIR/ci-logs/artifact-tests.xml"
printf 'CI_PHASE done %s\n' "$(date -u +%FT%TZ)"
sha256sum --check ci-logs/binaries.sha256
