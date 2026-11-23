# GPU portability plan

Status: work in progress on the `wip/gpu-portability` branch. This file is the
plan; it is updated as stages complete. Numbers below were measured on master
at v2.2.1.

## Goal

VecGeom supports one GPU platform, CUDA. The goal is to support HIP (AMD) as
well, with one device platform selected per build and the host (CPU) types
available in every build. The work also removes two mechanisms that make the
current device support hard to maintain:

- the same classes compiled twice, in the `cxx` and `cuda` inline namespaces;
- device initialization that calls a constructor on the GPU for every object.

No portability layer is introduced. Platform differences are handled by the
existing macros (`VECGEOM_DEVICE_API_SYMBOL`, `VECGEOM_DEVICE_SOURCE`,
`VECGEOM_DEVICE_COMPILE`).

## Current state

| Mechanism | Size |
| --- | --- |
| `inline namespace VECGEOM_IMPL_NAMESPACE` | 332 uses in 327 files |
| `VECGEOM_DEVICE_DECLARE_CONV*` type-mapping macros | 156 uses |
| `#if` on `VECCORE_CUDA` | 611 lines in 182 files |
| `CopyToGpu` | 216 lines |
| Sources copied from `.cpp` to `.cu` and compiled again by nvcc | about 50 |

The host and device versions of a class can differ in layout, which is why
they need different names. For example, `VPlacedVolume` has virtual functions
that exist only on the host (`CopyToGpu`, `DeviceSizeOf`, `ConvertToRoot`).

Device navigation calls virtual functions of `VPlacedVolume` and
`VUnplacedVolume`. The objects are therefore constructed on the device, and the
build uses relocatable device code (RDC) so that vtables can refer to functions
in other translation units.

Steps already in place:

- `MemSpace` and `MemSpaceCond_t` in `base/MemSpace.h` select the host or
  device version of a type (`PlacedVolume<M>`, `NavParams<M>`).
- The device runtime API and assertion macros have a HIP branch.
- `SurfData` (surface model) and the device image of `IndexedBVH` are copied to
  the device as buffers, without device constructors.

## Design

Each geometry class is split into two parts.

**Data.** A trivially copyable struct in the plain `vecgeom` namespace, with no
template parameter and the same layout on host and device. Arrays are
non-owning views into one buffer. Types of this kind are called *flavorless*
below. Value types and kernels (`Vector3D`, `Transformation3D`, `AABB`, the
`*Implementation` classes) are flavorless too.

**Dispatch shell.** A thin polymorphic object that holds the vtable pointer and
a pointer to its data. Shells are the only types templated on `MemSpace`:
`X<MemSpace::host>` and `X<MemSpace::device>` replace `cxx::X` and `cuda::X`.

Device initialization:

1. The host builds one buffer holding all data structs and their arrays.
2. The buffer is copied to the device in one operation.
3. A kernel patches the pointers inside the buffer to device addresses, as
   `SurfData` does today.
4. With virtual dispatch, a kernel constructs the shells in place in a
   preallocated region. Nothing is allocated on the device. Each type's
   alignment is respected in the buffer and checked at compile time.

A second dispatch variant has no shells: navigation selects the kernel with a
`switch` on `ESolidType` over the same data. Both variants share the data and
the kernels, so comparing them measures only the dispatch.

### Rules

- A flavorless type must not depend on which compiler is used. Only code inside
  function bodies may depend on the device pass.
- Device-visible structs hold no owning container (`Vector`, `SOA3D`, `AOS3D`,
  `Array`, `std::vector`). The host keeps the owning storage in builder
  objects.
- Navigation algorithms stay shared between host and device.
- The old names `vecgeom::cxx::X` and `vecgeom::cuda::X` remain as aliases
  during the migration so that client code (AdePT, Celeritas) keeps compiling.

### Data readiness of the solids

| Group | Solids |
| --- | --- |
| No pointer or container member | Box, Cone, Ellipsoid, EllipticalCone, EllipticalTube, HalfSpace, Hype, Orb, Paraboloid, Parallelepiped, Tet, Trd, Tube |
| One or two pointers or helper objects | Boolean, CutTube, GenTrap, ScaledShape, Sphere, Trapezoid |
| Owning containers | CoaxialCones, Extruded, GenericPolycone, MultiUnion, Polycone, Polyhedron, Tessellated |

`LogicalVolume` also holds its daughters in an owning container. The grouping comes from a
scan of the data-struct members; stage 1 adds `static_assert` checks of trivial
copyability.

## HIP facts that shape the plan

- HIP supports virtual functions in device code under the same condition as
  CUDA: the object must be constructed in device code for the same GPU
  architecture. The in-place shell construction satisfies it.
- A kernel that makes an indirect call needs a dynamic stack on AMD GPUs, and
  the compiler assumes the maximum register count for it. The cost of virtual
  dispatch on AMD is a performance question and must be measured.
- HIP has RDC (`-fgpu-rdc`). Each translation unit produces device bitcode;
  all device code is linked and compiled at the final link, which must be done
  by the HIP compiler. Static libraries are ordinary archives consumed by that
  link. CMake has no HIP counterpart of `CUDA_SEPARABLE_COMPILATION`, and
  `CudaRdcUtils` has no HIP path.
- VecCore defines its host/device attribute macros only for nvcc and needs a
  HIP branch.

## Stages

Each stage keeps the CUDA build working and is compared with the baseline.

**0. Baseline.** Record on CUDA: unit and contract tests, GPU replay, AdePT
example throughput, build time, and library sizes.

**1. End-to-end experiment.** A few classes through the BVH navigator, CUDA
only: Box and Tube (trivial data), Polycone (containers), Boolean (references
to other solids), `VPlacedVolume`, `LogicalVolume`. It covers the data/shell
split, the buffer copy, in-place shell construction, and the name aliases.
Exit criteria: results identical to master, performance within noise, AdePT
builds unchanged, and a measured amount of change per class to size the later
stages. A compile-only HIP check of this slice follows as soon as it works.

**2. Flavorless types.** Move value types, kernels, and trivially copyable
data structs to plain `vecgeom`.

**3. Data conversion.** Convert the remaining solids and `LogicalVolume` to
buffer views, one class at a time.

**4. Shells.** Template the remaining polymorphic types on `MemSpace`. Remove
the type-mapping macros, the per-class `CopyToGpu`, and the `.cpp` to `.cu`
copies that are no longer needed. `CudaManager` becomes `DeviceManager`, which
performs the buffer copy and the two kernels.

**5. HIP port.** HIP build path, VecCore macros, remaining direct CUDA calls,
RDC linking for VecGeom and for AdePT. Run and time on AMD hardware.

**6. Dispatch without virtual functions.** Add the `switch` variant and
compare it with virtual dispatch on NVIDIA and AMD: throughput, register use,
stack, build time, binary size. Decide then which variant is kept and whether
RDC is still required.

  *Outcome (November 23): virtual dispatch kept, RDC kept.* The switch removed
  the indirect calls but not the recursion, which comes from composite solids
  and the logical tree, so the device stack stays unknown. The transport replay
  got slower on CUDA (full switch 0.72x on LHCb; four hot primitives 0.96x on
  LHCb and 0.89x on CMS). The build took up to 2x longer and the binary grew up
  to 3.25x. Details are kept outside the repository.

## Scope

- Device code covers the BVH navigator, `NavView`, and Boolean solids.
- The `VNavigator` family and the SIMD navigators remain host-only.
- Header-only device code is not a goal; RDC stays unless stage 6 shows a
  measured reason to drop it.
