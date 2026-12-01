// Consumer with its own device code calling geo (like AdePT tests)
#include "geo.h"
#include "api.h"
#include <cstdio>
__global__ void MyKernel(double *out) { *out = GeoDistance(21.); }
int main()
{
  double *d, h = 0;
  if (hipMalloc(&d, sizeof(double)) != hipSuccess) return 1;
  MyKernel<<<1, 1>>>(d);
  if (hipMemcpy(&h, d, sizeof(double), hipMemcpyDeviceToHost) != hipSuccess) return 2;
  int rc  = PhysCheck("device_app");
  bool ok = h == 42. && rc == 0;
  printf("device_app   own kernel result=%.1f -> %s\n", h, ok ? "PASS" : "FAIL");
  return ok ? 0 : 1;
}
