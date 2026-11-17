#!/usr/bin/env python3
"""Check that VecGeom objects compiled by the device compiler contain no host code
that duplicates the host compiler's.

VecGeom sources compiled by nvcc are device-only (see VECGEOM_EMIT_DEFINITIONS):
host code must come from the C++ compilation. The check fails when
 1. a host symbol is defined both in a device-compiled object (*.cu.o) and in a
    host-compiled object (*.cpp.o), apart from C++ standard library instances, or
 2. a device-compiled object defines VecGeom host symbols other than the device
    transfer and kernel launch code listed in ALLOWED.

Device-compiled objects of the generated wrappers (cuda_src/) are checked; native .cu
sources (device manager code) may contain host code and are skipped.

Usage: check_device_only_objects.py <nm> <object files...>
"""

import re
import subprocess
import sys

# Host code that device-compiled objects may still contain: memory transfer and
# kernel launch helpers of the device copy mechanism.
ALLOWED = re.compile(
    r"vecgeom::(cxx|cuda)::("
    r"DevicePtr|ConstructOnGpu|ConstructArrayOnGpu|ConstructManyOnGpu|ConstructManyOnGpu_kernel|"
    r"AllocateOnGpu|FreeFromGpu|CopyToGpu|CopyFromGpu|CudaInterfaceHelpers|"
    r"MaterializeIndexedBVHDeviceImage|MaterializeIndexedBVHDeviceImages|"
    r"MaterializeIndexedBVHDeviceImageKernel|MaterializeIndexedBVHDeviceImagesKernel|"
    r"CopyBBoxesToGpu|CopyBBoxesToGpuImpl)\b"
)


def host_symbols(nm, obj):
    """Mangled and demangled names of host text symbols (T/W) defined in obj."""
    out = subprocess.run(
        [nm, "--defined-only", obj], capture_output=True, text=True, check=True
    ).stdout
    mangled = [
        f[2]
        for f in (l.split() for l in out.splitlines())
        if len(f) == 3 and f[1] in "TW"
    ]
    if not mangled:
        return {}
    dem = subprocess.run(
        ["c++filt"],
        input="\n".join(mangled),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.splitlines()
    return dict(zip(mangled, dem))


def main():
    # CTest passes the object list of $<TARGET_OBJECTS:...> as one ';'-separated argument
    nm, objects = sys.argv[1], [o for a in sys.argv[2:] for o in a.split(";") if o]
    device = [o for o in objects if o.endswith(".cu.o") and "/cuda_src/" in o]
    host = [o for o in objects if o.endswith(".cpp.o") or o.endswith(".cc.o")]
    if not device:
        print("no device-compiled objects given")
        return 1
    host_defs = {}
    for o in host:
        host_defs.update(host_symbols(nm, o))
    errors = 0
    for o in device:
        for mangled, name in host_symbols(nm, o).items():
            if name.startswith("std::"):
                continue
            if mangled in host_defs:
                print(f"DUPLICATE {o}: {name}")
                errors += 1
            elif "vecgeom::" in name.split("(")[0] and not ALLOWED.search(name):
                print(f"HOST CODE {o}: {name}")
                errors += 1
    print(
        f"checked {len(device)} device-compiled and {len(host)} host-compiled objects: {errors} problem(s)"
    )
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
