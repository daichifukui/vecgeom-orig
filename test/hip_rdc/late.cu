// Device source added to an executable after it was linked (as VecGeom's TestNavIndex)
#include "geo.h"
#include "api.h"
#include <cstdio>
__global__ void LateKernel(double *out) { *out = GeoDistance(10.5); }
int LateCheck()
{
  double *d, h = 0;
  if (hipMalloc(&d, sizeof(double)) != hipSuccess) return 1;
  LateKernel<<<1, 1>>>(d);
  if (hipMemcpy(&h, d, sizeof(double), hipMemcpyDeviceToHost) != hipSuccess) return 2;
  printf("late         own kernel result=%.1f -> %s\n", h, h == 21. ? "PASS" : "FAIL");
  return h == 21. ? 0 : 1;
}
