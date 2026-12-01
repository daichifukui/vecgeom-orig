// Test geometry library: device code called across libraries, a device variable, host singleton and global
#include "geo.h"
#include "api.h"
__device__ int gGeoCalls = 0;
__device__ double GeoDistance(double x)
{
  atomicAdd(&gGeoCalls, 1);
  return 2. * x;
}
__device__ double Box::Distance(double x) const { return x + fHalf; }
__global__ void ConstructBox(void *slot, double half) { new (slot) Box(half); }
int *GeoHostInstance()
{
  static int instance = 0;
  return &instance;
}
// Host global with a destructor, as VecGeom and AdePT have: constructed and destroyed exactly once
#include <vector>
struct Tracked {
  std::vector<int> fData;
  Tracked() : fData(16, 1) {}
  ~Tracked() { fData.clear(); }
};
Tracked gTracked;
