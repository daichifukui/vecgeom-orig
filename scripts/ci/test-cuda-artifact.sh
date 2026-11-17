#!/usr/bin/env bash
# Exercise an existing CUDA build from a different directory without recompiling.
set -euo pipefail
cd "$CI_PROJECT_DIR"
: "${VECGEOM_CUDA_BUILD_JOB_ID:?Select the CPU compilation job whose artifacts should be tested}"
mkdir -p ci-logs
exec > >(tee ci-logs/artifact-test.log) 2>&1

printf 'Consumer commit: %s\nRunner: %s %s\nBuild job: %s\n' \
  "$CI_COMMIT_SHA" "$CI_RUNNER_ID" "$CI_RUNNER_DESCRIPTION" "$VECGEOM_CUDA_BUILD_JOB_ID"
nvidia-smi
nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv

curl --fail --location --silent --show-error \
  --header "JOB-TOKEN: $CI_JOB_TOKEN" \
  "$CI_API_V4_URL/projects/$CI_PROJECT_ID/jobs/$VECGEOM_CUDA_BUILD_JOB_ID/artifacts" \
  --output cuda-build-artifacts.zip

python3 - <<'PY'
import os
import re
import zipfile
from pathlib import Path

project = Path(os.environ["CI_PROJECT_DIR"])
runtime = project / "cuda-runtime"
runtime.mkdir()
with zipfile.ZipFile("cuda-build-artifacts.zip") as archive:
    assert all((runtime / name).resolve().is_relative_to(runtime) for name in archive.namelist())
    archive.extractall(runtime)
cache = (runtime / "build/CMakeCache.txt").read_text()
original = re.search(r"^CMAKE_HOME_DIRECTORY:INTERNAL=(.+)$", cache, re.M).group(1)
log = (runtime / "ci-logs/lcg-build.log").read_text()
build_sha = re.search(r"^Commit: ([0-9a-f]{40})$", log, re.M).group(1)
(project / "ci-logs/build-sha.txt").write_text(build_sha + "\n")
for test_file in (runtime / "build/test").rglob("CTestTestfile.cmake"):
    text = test_file.read_text()
    text = text.replace(original + "/build/", str(runtime / "build") + "/")
    text = text.replace(original + "/install/", str(runtime / "install") + "/")
    text = text.replace(original + "/", str(project) + "/")
    test_file.write_text(text)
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
export LD_LIBRARY_PATH="$CI_PROJECT_DIR/cuda-runtime/install/lib64:$CI_PROJECT_DIR/cuda-runtime/install/lib:${LD_LIBRARY_PATH:-}"

tests='^(IndexedBVHVolumeDeviceProbe|BVHSplitDeviceInitProbe|BVHDeviceInitProbe|GeometryTest-Device-trackML)$'
executables=(IndexedBVHVolumeDeviceProbe BVHSplitDeviceInitProbe BVHDeviceInitProbe GeometryTest)
for executable in "${executables[@]}"; do
  chmod +x "cuda-runtime/build/test/$executable"
done
sha256sum cuda-runtime/install/lib*/*.so "${executables[@]/#/cuda-runtime/build/test/}" > ci-logs/binaries.sha256
"${CUDACXX%/*}/cuobjdump" --list-elf cuda-runtime/install/lib*/libvecgeom_final.so
"${CUDACXX%/*}/cuobjdump" --list-ptx cuda-runtime/install/lib*/libvecgeom_final.so
ctest --test-dir cuda-runtime/build/test --show-only=json-v1 -R "$tests" > ci-logs/artifact-test-list.json
python3 - <<'PY'
import json
from pathlib import Path

expected = {"IndexedBVHVolumeDeviceProbe", "BVHSplitDeviceInitProbe", "BVHDeviceInitProbe", "GeometryTest-Device-trackML"}
registered = json.loads(Path("ci-logs/artifact-test-list.json").read_text())
assert {test["name"] for test in registered["tests"]} == expected
PY
ctest --test-dir cuda-runtime/build/test --output-on-failure --no-tests=error \
  --parallel 1 --timeout 300 -R "$tests" --output-junit "$CI_PROJECT_DIR/ci-logs/artifact-tests.xml"
sha256sum --check ci-logs/binaries.sha256
