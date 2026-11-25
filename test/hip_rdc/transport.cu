// Test transport library: kernels calling into the geometry library, host entry points for host-only users
#include "geo.h"
#include "api.h"
__global__ void Step(Shape const *shape, double *out, int n)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = GeoDistance(i) + shape->Distance(i);
}
extern "C" int RunTransport(int n, double *checksum, int *geoCalls)
{
  void *slot;
  double *out;
  if (hipMalloc(&slot, sizeof(Box)) != hipSuccess || hipMalloc(&out, n * sizeof(double)) != hipSuccess) return 1;
  int zero = 0;
  if (hipMemcpyToSymbol(HIP_SYMBOL(gGeoCalls), &zero, sizeof(int)) != hipSuccess) return 4;
  ConstructBox<<<1, 1>>>(slot, 0.5);
  Step<<<(n + 127) / 128, 128>>>(static_cast<Shape *>(slot), out, n);
  if (hipDeviceSynchronize() != hipSuccess) return 2;
  double *host = new double[n];
  if (hipMemcpy(host, out, n * sizeof(double), hipMemcpyDeviceToHost) != hipSuccess) return 5;
  double s = 0;
  for (int i = 0; i < n; ++i)
    s += host[i];
  *checksum = s;
  if (hipMemcpyFromSymbol(geoCalls, HIP_SYMBOL(gGeoCalls), sizeof(int)) != hipSuccess) return 6;
  delete[] host;
  (void)hipFree(out);
  (void)hipFree(slot);
  return hipGetLastError() == hipSuccess ? 0 : 3;
}
extern "C" int *TransportSeesGeoInstance() { return GeoHostInstance(); }
