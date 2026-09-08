#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/backend/cuda/Interface.h"

#include <array>
#include <cstdlib>
#include <iostream>

using namespace vecgeom;

bool ValidateIndexedBVHVolumeOnDevice(cuda::IndexedBVH<float> const *deviceBVH);

int main()
{
  using Corner = Vector3D<Precision>;
  std::array<Corner, 10> fragments{{{-4., -1., -1.},
                                    {-2., 1., 1.},
                                    {-2., -1., -1.},
                                    {0., 1., 1.},
                                    {2., -1., -1.},
                                    {4., 1., 1.},
                                    {4., -1., -1.},
                                    {6., 1., 1.},
                                    {-1., -1., -4.},
                                    {1., 5.5, -4.}}};
  int const mapping[5] = {0, 0, 1, 1, 1};

  IndexedBVH<float> split(31, fragments.data(), 5, mapping, 2);

  auto *deviceBVH = AllocateOnGpu<cuda::IndexedBVH<float>>(sizeof(IndexedBVH<float>));
  split.CopyToGpu(deviceBVH);
  const bool valid = ValidateIndexedBVHVolumeOnDevice(deviceBVH);
  FreeFromGpu(deviceBVH);

  if (!valid) {
    std::cerr << "mapped IndexedBVH device state or box predicates differ from the host\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
