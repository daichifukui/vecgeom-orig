#!/usr/bin/env bash
# Build one Jenkins-equivalent configuration on its assigned GitLab runner.
set -eo pipefail
cd "$CI_PROJECT_DIR"
mkdir -p ci-logs
exec > >(tee ci-logs/lcg-build.log) 2>&1

printf 'Commit: %s\nRunner: %s %s\n' "$CI_COMMIT_SHA" "$CI_RUNNER_ID" "$CI_RUNNER_DESCRIPTION"
uname -a
if command -v lscpu >/dev/null; then lscpu; fi

platform=${LCG_PLATFORM:-x86_64+avx2+fma-el9-${COMPILER}-opt}
view=/cvmfs/sft.cern.ch/lcg/views/${LCG_RELEASE}/${platform}
printf 'LCG view: %s\nBuild: %s / %s / %s / CUDA=%s\n' "$view" "$BUILD_TYPE" "$BACKEND" "$OPTION" "$ENABLE_CUDA"
if [[ ! -r "$view/setup.sh" ]]; then
  echo "LCG setup unavailable on this runner: $view/setup.sh" >&2
  exit 1
fi
if [[ "$platform" == *+avx2+fma-* ]]; then
  for feature in avx2 fma; do
    if ! grep -qm1 -w "$feature" /proc/cpuinfo; then
      echo "LCG platform requires CPU feature $feature" >&2
      exit 1
    fi
  done
fi

# The LCG setup scripts use unset variables; enable nounset after sourcing them.
unset CC CXX FC
if [[ "$ENABLE_CUDA" == ON ]]; then
  nvidia-smi
  nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv
  source /cvmfs/sft.cern.ch/lcg/contrib/cuda/12.4/x86_64-el9/setup.sh
fi
source "$view/setup.sh"
set -u

cmake --version
"$CXX" --version
root-config --version
printf 'ROOTSYS: %s\nCXX: %s\n' "$ROOTSYS" "$CXX"
# Versioned release views and the rolling development view must remain visible in artifacts.
readlink -f "$view"

options=(
  -DCMAKE_BUILD_TYPE="$BUILD_TYPE"
  -DCMAKE_INSTALL_PREFIX="$CI_PROJECT_DIR/install"
  -DCMAKE_CXX_STANDARD="${CMAKE_CXX_STANDARD:-17}"
  -DBUILD_TESTING=ON
  -DVECGEOM_BUILTIN_VECCORE=OFF
  -DVECGEOM_BACKEND="$BACKEND"
  -DVECGEOM_ROOT=ON
  -DVECGEOM_TEST_BENCHMARK=ON
  -DVECGEOM_CUDA_VOLUME_SPECIALIZATION=OFF
  -DCMAKE_DISABLE_FIND_PACKAGE_GTest=ON
  -DVECGEOM_ENABLE_CUDA="$ENABLE_CUDA"
)
case "$OPTION" in
  default) ;;
  AVX) options+=(-DVECGEOM_VECTOR=avx) ;;
  GDML) options+=(-DVECGEOM_GDML=ON) ;;
  *) echo "Unsupported matrix option: $OPTION" >&2; exit 1 ;;
esac
if [[ "$ENABLE_CUDA" == ON ]]; then
  "$CUDACXX" --version
  architectures=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | tr -d '. ' | sort -u | paste -sd ';')
  test -n "$architectures"
  options+=(
    -DCMAKE_CUDA_COMPILER="$CUDACXX"
    -DCMAKE_CUDA_HOST_COMPILER="$CXX"
    -DCMAKE_CUDA_ARCHITECTURES="$architectures"
    -DCMAKE_CUDA_STANDARD="${CMAKE_CXX_STANDARD:-17}"
  )
fi

cmake -S . -B build -G 'Unix Makefiles' "${options[@]}"
cmake --build build
cmake --install build
ctest --test-dir build --show-only=json-v1 > ci-logs/registered-tests.json
ctest --test-dir build --output-on-failure --no-tests=error --timeout 900 \
  --parallel "$CTEST_PARALLEL_LEVEL" --output-junit "$CI_PROJECT_DIR/build/lcg-tests.xml"
