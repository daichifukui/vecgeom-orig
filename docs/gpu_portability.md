# GPU portability

VecGeom geometry and navigation are compiled from one C++ source for the CPU and for one GPU backend per build:
CUDA (NVIDIA) or HIP (AMD). This document describes how that works: the types, how the geometry gets to the device,
how runtime arrays are held, the backend layer, how libraries with device code are built and linked, and the rules
for code added to VecGeom.

## Contents

1. [What runs on the device](#1-what-runs-on-the-device)
2. [Types: data structs and shells](#2-types-data-structs-and-shells)
3. [Device geometry: one image](#3-device-geometry-one-image)
4. [Runtime arrays: spans over host storage](#4-runtime-arrays-spans-over-host-storage)
5. [Backend layer](#5-backend-layer)
6. [Building](#6-building)
7. [Libraries with device code and how clients link them](#7-libraries-with-device-code-and-how-clients-link-them)
8. [Rules for new code](#8-rules-for-new-code)
9. [Testing](#9-testing)
10. [Limitations](#10-limitations)

## 1. What runs on the device

- All solids, logical and placed volumes, Boolean solids, through virtual functions of `VPlacedVolumeT` and
  `VUnplacedVolumeT`.
- The BVH navigator and the indexed BVH, the navigation index table (`NavIndex`/`NavTuple` states) and the surface
  model when it is built (`VECGEOM_USE_SURF`).
- Value types and kernels: `Vector3D`, `Transformation3D`, `AABB`, the `*Implementation` classes.

The `VNavigator` family, the SIMD navigators, GDML, ROOT and Geant4 conversion are host-only.

Device code uses virtual functions and recursion (composite solids, the volume tree), so libraries are compiled as
relocatable device code (RDC) and linked once per program (section 7).

## 2. Types: data structs and shells

![Types](images/gpu_portability/doc-types.svg)

Each solid is split in two parts.

**Data struct.** A struct in the `vecgeom` namespace, such as `BoxStruct<Precision>` or `PolyconeStruct<Precision>`,
with the same layout in host and device compilations. It has no virtual functions and no member that depends on the
compiler. The kernels (`BoxImplementation`) are static functions over it, shared by host and device.

**Shell.** The polymorphic class that holds the vtable pointer and the data, templated on the memory space:
`UnplacedBoxT<MemSpace>`, `VPlacedVolumeT<MemSpace>`, `LogicalVolumeT<MemSpace>`. A vtable belongs to one processor,
so a shell is constructed where it is used: by the host for host objects, by a kernel for device objects
(section 3).

`MemSpace::native` (`VecGeom/base/MemSpace.h`) is `device` when compiling device code and `host` otherwise. The short
names are the native shells:

```cpp
using UnplacedBox = UnplacedBoxT<MemSpace::native>;
```

In each compilation only the native shell is complete. Host code that needs to name device objects (pointers,
layouts) uses `XT<MemSpace::device>` without an ODR clash. `VecGeom/volumes/VolumesFwd.h` forward-declares all
shells and short names; include it instead of writing forward declarations. `vecgeom::cxx` remains an alias of
`vecgeom` for host clients.

Value types and kernels are not templated: they are the same type on both sides.

## 3. Device geometry: one image

![Device image](images/gpu_portability/doc-image.svg)

`DeviceManager` (`VecGeom/management/DeviceManager.h`) puts the geometry on the device:

```cpp
auto &dm = vecgeom::DeviceManager::Instance();
dm.LoadGeometry(world);                                   // or the GeoManager world
vecgeom::DeviceSyncOptions options;
options.fBVH = true;                                      // after BVHManager::Init()
auto worldGpu = dm.Synchronize(options);
// ...
dm.CleanGpu();                                            // releases everything Synchronize() put on the device
```

`Synchronize` works in four steps:

1. **Layout.** The sizes and alignments of all shell types come from the device compilation
   (`DeviceShellLayouts()`), so the host can lay out one arena: logical volumes, placed volumes, unplaced volumes,
   then their data.
2. **Image.** `DeviceImage` (`VecGeom/management/DeviceImage.h`) writes every data struct into a host buffer at its
   final device address. A struct is copied byte by byte; its `Visit` member lists the members the copy must
   rewrite (below). Pointers to other geometry objects are translated to device addresses.
3. **Copy.** The image is copied to the device in one transfer.
4. **Construction.** One kernel, `ConstructShellsKernel`, constructs every shell with placement new from its record
   (`DeviceShells.h`): the vtable is set by the device, the data is already in place. Nothing is allocated on the
   device.

The device geometry is therefore the host geometry bit for bit: no value is recomputed on the device.

### The `Visit` protocol

```cpp
template <class V>
void Visit(V &v) const
{
  v(fSections);                     // span: elements written into the image, span rebound to them
  v(fZs);
  v.HostOnly(fOriginal_parameters); // host pointer: cleared
}
```

| Call | Member | In the image |
|---|---|---|
| `v(span)` | `Span`, or an `Array`/`SOA3D`/`AOS3D` view | elements copied, member views them |
| `v(member)` | member struct with its own `Visit` | patched in place |
| `v(pointer)` | pointer to another geometry object | translated device address |
| `v.Owned(pointer[, n])` | data owned by the object | pointees written into the image |
| `v.HostOnly(x)` | host pointer or host-only object | cleared or default-constructed |

A type without `Visit` must be trivially copyable; `DeviceImage` checks it with a `static_assert`. A member missing
from `Visit` keeps a host address on the device: this is the first thing to check when a new solid fails on the
device only.

`DeviceSyncOptions` selects what goes to the device: volumes (`fVolumes`), the BVH hierarchies (`fBVH`) and the
surface model (`fSurfaces`). `AllocateDeviceBuffer` gives clients device storage released by the same `CleanGpu()`.

## 4. Runtime arrays: spans over host storage

![Spans](images/gpu_portability/doc-spans.svg)

Data structs hold their arrays as `Span<T>` (`VecGeom/base/Span.h`): a pointer and a size, trivially copyable,
never allocating; 3D vectors in structure-of-arrays form use `SOA3DSpan<T>`. A data struct is therefore a pure view:
spans, scalars and raw pointers, trivially copyable (each one has a `static_assert`).

- The storage behind the spans is a host-only store (`PolyconeStore`, `PolyhedronStore`, ...) of `std::vector`s and
  owning pointers. The construction code takes the store as its first argument, fills it and binds the spans.
- Shells hold their struct by value, so a query reads the data directly from the shell. A host shell also holds the
  store, under `#if !VECGEOM_DEVICE_SOURCE`; a device shell copies the view from its image record and has no store.
- Shells that Geant4 copies (polycone, generic polycone, polyhedron, extruded) hold the store through a
  `std::shared_ptr`: copies share the data, and reinitializing a shell gives it a new store.
- `SOA3D<T>`, `AOS3D<T>` and `Array<T>` allocate on the host only. On the device they are views written by the image.
- `vecgeom::Vector<T>` is an alias of `Span<T>`. Code that reads runtime arrays keeps compiling; code that needs an
  owning container uses `std::vector`.

`LogicalVolume` holds its daughters as `Span<Daughter> fDaughters`, with a host store `std::vector<Daughter> *`.
`GetDaughters()` returns the span. `PlaceDaughter` appends to the store and rebinds the span, so a span obtained
before a later `PlaceDaughter` on the same volume must not be kept.

## 5. Backend layer

![Backends](images/gpu_portability/doc-backend.svg)

The geometry code does not name a vendor. The backend is chosen at configure time and reaches the code through a
few macros and one interface header:

| Macro or function | Meaning |
|---|---|
| `VECGEOM_DEVICE_SOURCE` | compiling a CUDA or HIP source file (replaces `__CUDACC__`) |
| `VECGEOM_DEVICE_COMPILE` | compiling device code (replaces `__CUDA_ARCH__`) |
| `VECGEOM_DEVICE_API_SYMBOL(Malloc)` | `cudaMalloc` or `hipMalloc` |
| `VECGEOM_DEVICE_API_CALL(stmt)` | runtime call with error check |
| `AllocateOnGpu`, `CopyToGpu`, `DevicePtr<T>` | typed device memory (`VecGeom/backend/cuda/Interface.h`) |

Use `VECGEOM_DEVICE_COMPILE`, not `VECCORE_CUDA_DEVICE_COMPILATION` or `__CUDA_ARCH__`, in new code.

A new backend whose runtime follows the CUDA model needs a new prefix in these macros, its runtime header in
`Interface.h`, and a build path in CMake (section 6). The geometry and navigation code do not change.

## 6. Building

| Option | Effect |
|---|---|
| `VECGEOM_ENABLE_CUDA=ON` | CUDA backend; set `CMAKE_CUDA_ARCHITECTURES` |
| `VECGEOM_ENABLE_HIP=ON` | HIP backend; set `CMAKE_HIP_ARCHITECTURES` (for example `gfx1100`) |
| `BUILD_SHARED_LIBS` | shared (with final library, section 7) or static libraries; both backends |

The two backends are exclusive. HIP needs CMake 3.24 or newer, the ROCm `clang++` as `CMAKE_CXX_COMPILER` (it does
the device link), and a VecCore with HIP support: apply `cmake/patches/veccore-hip.patch` or configure with
`VECGEOM_BUILTIN_VECCORE=ON`.

```sh
# CUDA
cmake -S . -B build -DVECGEOM_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=89 -DVECGEOM_BACKEND=scalar
# HIP
cmake -S . -B build -DVECGEOM_ENABLE_HIP=ON -DCMAKE_HIP_ARCHITECTURES=gfx1100 \
      -DCMAKE_CXX_COMPILER=/opt/rocm/llvm/bin/clang++ -DVECGEOM_BACKEND=scalar
```

The `.cpp` sources that contain device code are also compiled by the device compiler through generated `.cu`
wrappers that define `VECGEOM_DEVICE_ONLY_TU`: the wrappers emit device code only, and the host code comes from the
C++ compilation, once.

## 7. Libraries with device code and how clients link them

![Libraries](images/gpu_portability/libraries.svg)

A library with relocatable device code is built by `cuda_rdc_add_library` (`cmake/external/CudaRdcUtils.cmake`, a
copy of the Celeritas helpers with a HIP branch) as three libraries:

| Library | Content |
|---|---|
| `libvecgeom.so` | host code, one copy per process; device symbols left undefined |
| `libvecgeom_static.a` | all objects, host and device code; input of every device link |
| `libvecgeom_final.so` | the device link of the library: `nvcc -dlink` (CUDA) or `clang --hip-link` (HIP) |

`cuda_rdc_target_link_libraries` applies the consumer rule:

- an executable or a module without device code links `libX.so` and `libX_final.so`;
- a shared library without device code links `libX.so` only: the program that loads it brings the final library;
- a target with its own device code, or that depends on several libraries with device code, does its own device
  link from the static archives;
- device sources added to a target later (`cuda_rdc_target_sources`) re-decide the rule;
- in a project that enables neither CUDA nor HIP, the same rule applies to host targets (an executable or module gets
  the final library); several libraries with device code then need a device compiler, and the configuration stops.

This is what lets frameworks without a GPU compiler use VecGeom and AdePT: ATLAS Athena links AdePT in its own CMake,
LHCb Gaussino loads it as a plugin, and CMSSW names the installed libraries.

The rule follows the targets passed to `cuda_rdc_target_link_libraries` and their link dependencies, but not the
dependencies of a plain CMake `INTERFACE` library: list the libraries with device code directly. Otherwise the final
library is missing, which fails at link time on CUDA and is reported by `DeviceManager::Synchronize()` on HIP (whose
first kernel launch would crash instead of returning an error).

With static HIP libraries (`BUILD_SHARED_LIBS=OFF`) the consumer's link does the device link, which only the clang
driver can do: a HIP link, or a C++ link with clang. A consumer linked by another compiler (GCC) gets the host code
only, and the device link must come from a target linked by clang; Athena links Geant4 into shared libraries with a
HIP source for that, as it does for CUDA. A program without such a target links, and `DeviceManager::Synchronize()`
reports the missing device code.

**HIP device parts.** With clang the kernel registration lives in the host objects. A final library linked from the
whole static archive would therefore carry the host code a second time, and static objects would be constructed and
destroyed twice in a process. On HIP the final library is linked from device parts instead:
`cmake/external/CudaRdcHipDevicePart.py` extracts from each archive member only the offload bundle
(`.llvm.offloading`) and the kernel entry table, leaving the kernel handles undefined so that they resolve to the
host library. The script checks the offload format version and stops the build on anything it does not know,
including a kernel with internal linkage launched from another library: such kernels must have external (or
`inline`) linkage. The script is a workaround, to be replaced as soon as clang/ROCm provides an nvcc-like
separate device link (device code linked into its own object or library, without the host code).

## 8. Rules for new code

1. A data struct is a trivially copyable view (`static_assert`); its `Visit` member lists every span and pointer.
2. No owning member in a data struct: storage goes into the solid's host store, which the construction code fills.
3. A shell holds its struct by value and its store under `#if !VECGEOM_DEVICE_SOURCE`, never
   `VECGEOM_DEVICE_COMPILE`: in `.cu` files `MemSpace::native` is `device` in both compiler passes, and the two passes
   must see the same shell layout. Host-only functions that use the store need the same guard.
4. A new shell type is added to `DeviceShellTypes` in `VecGeom/management/DeviceShells.h`.
5. Code that calls host-only functions (allocation, `std::vector`, builders, constructors from parameters) is not
   marked `VECCORE_ATT_HOST_DEVICE`. hip-clang rejects host calls in host-device functions where nvcc only warns.
6. Device-pass checks use `VECGEOM_DEVICE_COMPILE`; runtime calls use `VECGEOM_DEVICE_API_CALL`.
7. Kernels launched from another library have external linkage.
8. A struct change is checked on the device, not only on the host: run the GPU tests and a GPU navigation replay.

## 9. Testing

- `ctest` runs the same unit, contract and navigation tests in CUDA and HIP builds.
- `test/core/TestSpan.cpp` and `test/core/TestDeviceImage.cpp` cover spans and the image builder.
- `test/hip_rdc` (labels `hip;rdc`, HIP builds) builds small libraries with device code in each client pattern: an
  executable without device code, a framework loading a plugin, a CMSSW-like link by library name, device sources
  added late, and a client with its own device link.
- `BVHNavigationBenchmark -ongpu 1` replays recorded navigation on the device and reports mismatches against the
  host reference (`docs/bvh_navigation_benchmark.md`).

## 10. Limitations

- One device backend per build.
- Device code is compiled as RDC and needs one device link per program. A toolchain that cannot link relocatable
  device code from static libraries into a shared library cannot host these libraries as they are.
- Virtual functions and recursion make the device stack depth depend on the geometry; clients set the device stack
  size (deep Boolean solids need the most).
- On AMD, kernels that make indirect calls use a dynamic stack and the maximum register count; the cost is
  measured, not avoided.
- The HIP device-part generator understands the clang offload format version 1 (`.llvm.offloading`); another
  version stops the build with a message instead of producing a wrong library.
