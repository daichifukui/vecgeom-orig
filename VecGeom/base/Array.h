/// \file Array.h
/// \author Johannes de Fine Licht (johannes.definelicht@cern.ch)

#ifndef VECGEOM_BASE_ARRAY_H_
#define VECGEOM_BASE_ARRAY_H_

#include "VecGeom/base/Global.h"

#include "VecGeom/base/AlignedBase.h"
#include "VecGeom/backend/scalar/Backend.h"

namespace vecgeom {

template <typename Type>
class Array : public AlignedBase {

private:
  Type *fData        = nullptr;
  unsigned int fSize = 0;
  bool fAllocated    = false;

public:
  Array() = default;

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Array(const unsigned int size);

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Array(const unsigned int size, AlignedAllocator &a);

  VECGEOM_FORCE_INLINE
  Array(Array<Type> const &other);

  /// Takes over the storage (owned or viewed) of other, which is left empty
  VECCORE_ATT_HOST_DEVICE
  Array(Array<Type> &&other) : fData(other.fData), fSize(other.fSize), fAllocated(other.fAllocated)
  {
    other.fData      = nullptr;
    other.fSize      = 0;
    other.fAllocated = false;
  }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Array(Type *data, unsigned int size);

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  ~Array();

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Array &operator=(Array<Type> const &other);

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Type &operator[](const int index) { return fData[index]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Type const &operator[](const int index) const { return fData[index]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  int size() const { return fSize; }

  template <typename... Args>
  VECCORE_ATT_HOST_DEVICE VECGEOM_FORCE_INLINE static size_t aligned_sizeof_data(const size_t initSize,
                                                                                 const Args... args);

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  void Allocate(const unsigned int size);

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  void Deallocate();

  typedef Type *iterator;
  typedef Type const *const_iterator;

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Type *begin() { return &fData[0]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Type *end() { return &fData[fSize]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Type const *cbegin() const { return &fData[0]; }

  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Type const *cend() const { return &fData[fSize]; }
};

template <typename Type>
VECCORE_ATT_HOST_DEVICE Array<Type>::Array(const unsigned int initSize)
{
  Allocate(initSize);
}

template <typename Type>
VECCORE_ATT_HOST_DEVICE Array<Type>::Array(const unsigned int initSize, AlignedAllocator &a)
    : fSize(initSize), fAllocated(false)
{
  fData = a.aligned_alloc<Type>(initSize, kAlignmentBoundary);
}

template <typename Type>
Array<Type>::Array(Array<Type> const &other)
{
  Allocate(other.fSize);
  copy(other.fData, other.fData + other.fSize, fData);
}

template <typename Type>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Array<Type>::Array(Type *data, unsigned int initSize)
    : fData(data), fSize(initSize), fAllocated(false)
{
}

template <typename Type>
VECCORE_ATT_HOST_DEVICE Array<Type>::~Array()
{
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
  if (fAllocated) vecCore::AlignedFree(fData);
#endif
}

template <class Type>
template <class... Args>
VECCORE_ATT_HOST_DEVICE size_t Array<Type>::aligned_sizeof_data(const size_t numElements, const Args... args)
{
  return (AlignedAllocator::aligned_sizeof<Type>(numElements, kAlignmentBoundary, args...));
}

template <typename Type>
VECCORE_ATT_HOST_DEVICE void Array<Type>::Allocate(const unsigned int initSize)
{
  Deallocate();
  fSize = initSize;
  if (initSize == 0) return;

#ifndef VECCORE_CUDA_DEVICE_COMPILATION
  fData = static_cast<Type *>(vecCore::AlignedAlloc(kAlignmentBoundary, fSize * sizeof(Type)));
#else
  fData = static_cast<Type *>(malloc(fSize * sizeof(Type))); // new Type[fSize];
#endif
  fAllocated = true;
}

template <typename Type>
VECCORE_ATT_HOST_DEVICE void Array<Type>::Deallocate()
{
  if (fAllocated) {
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
    vecCore::AlignedFree(fData);
#else
    free(fData);
#endif
  }
  fData      = nullptr;
  fSize      = 0;
  fAllocated = false;
}

template <typename Type>
VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE Array<Type> &Array<Type>::operator=(Array<Type> const &other)
{
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
  Deallocate();
  Allocate(other.fSize);
  copy(other.fData, other.fData + other.fSize, fData);
#else
  fData      = other.fData;
  fSize      = other.fSize;
  fAllocated = false;
#endif
  return *this;
}
} // namespace vecgeom

#endif // VECGEOM_BASE_ARRAY_H_
