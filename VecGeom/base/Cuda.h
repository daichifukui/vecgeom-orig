#ifndef VECGEOM_CUDA_H
#define VECGEOM_CUDA_H

#include <memory>

#include "VecGeom/base/Config.h"
#include "VecGeom/base/MemSpace.h"

// Keep compact version of the macros.
// clang-format off

#if (defined(__CUDACC__) || defined(__NVCC__) || defined(__HIP__))
  // Compiling with a device compiler (nvcc or hip-clang)
  #if defined(__HIP__)
    // nvcc includes the CUDA runtime implicitly, hip-clang does not
    #include <hip/hip_runtime.h>
  #endif
  #define VECGEOM_IMPL_NAMESPACE cuda
  #define VECGEOM_NAMESPACE ::vecgeom
  #define VECGEOM_ALIGNED __align__((64))

  namespace wide {
   // 2-lane double
  struct alignas(16) d2 {
    double2 v;
    __host__ __device__ d2() : v{0.0, 0.0} {}
    __host__ __device__ d2(double a, double b) : v{a, b} {}
    __host__ __device__ inline double x() const { return v.x; }
    __host__ __device__ inline double y() const { return v.y; }
    __host__ __device__ inline void set(double a, double b){ v = make_double2(a, b); }
  };

  // 4-lane float
  struct alignas(16) f4 {
    float4 v;
    __host__ __device__ f4() : v{0.f, 0.f, 0.f, 0.f} {}
    __host__ __device__ f4(float a,float b,float c,float d) : v{a, b, c, d} {}
    __host__ __device__ inline float x() const { return v.x; }
    __host__ __device__ inline float y() const { return v.y; }
    __host__ __device__ inline float z() const { return v.z; }
    __host__ __device__ inline float w() const { return v.w; }
    __host__ __device__ inline void set(float a, float b, float c, float d) { v = make_float4(a, b, c, d); }
  };
  } // namespace wide

  #undef VECGEOM_VC
  #undef VECGEOM_CILK
  #undef VECGEOM_ROOT
  #undef VECGEOM_GEANT4
#else
  // Not compiling with NVCC
  #define VECGEOM_IMPL_NAMESPACE cxx
  #define VECGEOM_NAMESPACE ::vecgeom
  namespace wide {
  // 2-lane double
  struct alignas(16) d2 {
    double x_, y_;
    d2() : x_(0.0), y_(0.0) {}
    d2(double a, double b) : x_(a), y_(b) {}
    inline double x() const { return x_; }
    inline double y() const { return y_; }
    inline void set(double a, double b){ x_=a; y_=b; }
  };

  // 4-lane float
  struct alignas(16) f4 {
    float x_, y_, z_, w_;
    f4() : x_(0.f), y_(0.f), z_(0.f), w_(0.f) {}
    f4(float a, float b, float c, float d) : x_(a), y_(b), z_(c), w_(d) {}
    inline float x() const { return x_; }
    inline float y() const { return y_; }
    inline float z() const { return z_; }
    inline float w() const { return w_; }
    inline void set(float a, float b, float c, float d){ x_=a; y_=b; z_=c; w_=d; }
  };

  } // namespace wide
  #ifdef VECGEOM_ENABLE_DEVICE
    // A device backend is enabled, but currently compiling regular C++ code.
    // This enables methods that interface between C++ and device environments
    #define VECGEOM_DEVICE_INTERFACE
    // Former name, kept for clients
    #define VECGEOM_CUDA_INTERFACE
  #endif
  namespace vecgeom {
     // Compatibility for host clients still naming vecgeom::cxx:: types
     namespace cxx = ::vecgeom;
     // Device type of a host type: the same type unless specialized (flavorless types)
     template <typename DataType> struct kCudaType { using type_t = DataType; };
     template <typename DataType> using CudaType_t = typename kCudaType<DataType>::type_t;
     template <> struct kCudaType<float> { using type_t = float; };
     template <> struct kCudaType<double> { using type_t = double; };
     template <> struct kCudaType<int> { using type_t = int; };
     template <> struct kCudaType<size_t> { using type_t = size_t; };
     template <typename DataType> struct kCudaType<DataType*> {
       using type_t = CudaType_t<DataType>*;
     };
     template <typename DataType> struct kCudaType<const DataType> {
       using type_t = const CudaType_t<DataType>;
     };
     // Templates on the memory space map their host instance to the device one
     template <template <MemSpace, auto> class X, auto V> struct kCudaType<X<MemSpace::host, V>> {
       using type_t = X<MemSpace::device, V>;
     };
     template <template <MemSpace, class...> class X, class... A> struct kCudaType<X<MemSpace::host, A...>> {
       using type_t = X<MemSpace::device, CudaType_t<A>...>;
     };
  }
#endif

// Class template XT<MemSpace>: the old name X is the instance of the memory space being compiled
#define VECGEOM_MEMSPACE_ALIASES(X) using X = ::vecgeom::X##T<::vecgeom::MemSpace::native>;
#define VECGEOM_MEMSPACE_ALIASES_1V(X, P) template <P V> using X = ::vecgeom::X##T<::vecgeom::MemSpace::native, V>;
#define VECGEOM_MEMSPACE_ALIASES_1T(X, D) template <class T D> using X = ::vecgeom::X##T<::vecgeom::MemSpace::native, T>;
#define VECGEOM_MEMSPACE_ALIASES_2T(X) template <class T1, class T2> using X = ::vecgeom::X##T<::vecgeom::MemSpace::native, T1, T2>;
#define VECGEOM_MEMSPACE_ALIASES_2V(X, P1, P2) template <P1 V1, P2 V2> using X = ::vecgeom::X##T<::vecgeom::MemSpace::native, V1, V2>;
// Helper XT<M, T, Base> whose base defaults to BaseT<M>
#define VECGEOM_MEMSPACE_ALIASES_1T_BASE(X, BaseT) template <class T, class B = ::vecgeom::BaseT<::vecgeom::MemSpace::native>> using X = ::vecgeom::X##T<::vecgeom::MemSpace::native, T, B>;

// clang-format on

#endif
