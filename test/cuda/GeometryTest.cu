// Author: Stephan Hageboeck, CERN, 2021

#include "GeometryTest.h"

#include <cstdio>
#include <err.h>

__managed__ std::size_t g_volumesVisited;
struct VolumeData {
  vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> const *vol;
  unsigned int depth;
};

__global__ void kernel_visitDeviceGeometry(const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> *volume,
                                           GeometryInfo *geoData, const std::size_t nGeoData, VolumeData *volumeStack,
                                           const std::size_t stackCapacity)
{
  g_volumesVisited = 0;
  VECGEOM_ASSERT(stackCapacity > 0);
  auto stackp   = volumeStack;
  auto stackEnd = volumeStack + stackCapacity;
  *(stackp++)   = {volume, 0};

  while (stackp > volumeStack) {
    auto const current = *(--stackp);

    VECGEOM_ASSERT(g_volumesVisited < nGeoData);
    geoData[g_volumesVisited++] = GeometryInfo{current.depth, *current.vol};

    // We push backwards in order to visit the first daughter first
    for (int i = static_cast<int>(current.vol->GetDaughters().size()) - 1; i >= 0; --i) {
      auto daughter = current.vol->GetDaughters()[i];
      VECGEOM_ASSERT(stackp < stackEnd && "Volume stack size exhausted");
      *stackp++ = VolumeData{daughter, current.depth + 1};
    }
  }
}

std::vector<GeometryInfo> visitDeviceGeometry(const vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device> *volume,
                                              std::size_t maxElem, std::size_t stackCapacity)
{
  auto err = VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  if (err != VECGEOM_DEVICE_API_SYMBOL(Success)) {
    errx(2, "Cuda error before visiting device geometry: '%s'", VECGEOM_DEVICE_API_SYMBOL(GetErrorString)(err));
  }

  GeometryInfo *geoDataGPU;
  err = VECGEOM_DEVICE_API_SYMBOL(Malloc)(&geoDataGPU, maxElem * sizeof(GeometryInfo));
  if (err != VECGEOM_DEVICE_API_SYMBOL(Success)) {
    errx(2, "Allocating device geometry data failed with '%s'", VECGEOM_DEVICE_API_SYMBOL(GetErrorString)(err));
  }

  VolumeData *volumeStackGPU;
  err = VECGEOM_DEVICE_API_SYMBOL(Malloc)(&volumeStackGPU, stackCapacity * sizeof(VolumeData));
  if (err != VECGEOM_DEVICE_API_SYMBOL(Success)) {
    VECGEOM_DEVICE_API_SYMBOL(Free)(geoDataGPU);
    errx(2, "Allocating device traversal stack failed with '%s'", VECGEOM_DEVICE_API_SYMBOL(GetErrorString)(err));
  }

  kernel_visitDeviceGeometry<<<1, 1>>>(volume, geoDataGPU, maxElem, volumeStackGPU, stackCapacity);
  err = VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  if (err != VECGEOM_DEVICE_API_SYMBOL(Success)) {
    VECGEOM_DEVICE_API_SYMBOL(Free)(volumeStackGPU);
    VECGEOM_DEVICE_API_SYMBOL(Free)(geoDataGPU);
    errx(2, "Visiting device geometry failed with '%s'", VECGEOM_DEVICE_API_SYMBOL(GetErrorString)(err));
  }

  std::vector<GeometryInfo> geoDataCPU(maxElem);
  VECGEOM_DEVICE_API_SYMBOL(Memcpy)(geoDataCPU.data(), geoDataGPU, maxElem * sizeof(GeometryInfo),
                                    VECGEOM_DEVICE_API_SYMBOL(MemcpyDeviceToHost));
  err = VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  if (err != VECGEOM_DEVICE_API_SYMBOL(Success)) {
    VECGEOM_DEVICE_API_SYMBOL(Free)(volumeStackGPU);
    VECGEOM_DEVICE_API_SYMBOL(Free)(geoDataGPU);
    errx(2, "Retrieving device geometry data failed with '%s'", VECGEOM_DEVICE_API_SYMBOL(GetErrorString)(err));
  }

  VECGEOM_DEVICE_API_SYMBOL(Free)(volumeStackGPU);
  VECGEOM_DEVICE_API_SYMBOL(Free)(geoDataGPU);

  geoDataCPU.resize(g_volumesVisited);
  printf(" %zu visited.\n", g_volumesVisited);

  return geoDataCPU;
}
