// Device API of the test geometry library: a device function, a device variable, a virtual class
#pragma once
#include <hip/hip_runtime.h>
#include <new>
extern __device__ int gGeoCalls;
__device__ double GeoDistance(double x);
struct Shape {
  __device__ virtual double Distance(double x) const = 0;
  __device__ virtual ~Shape() {}
};
struct Box : Shape {
  double fHalf;
  __device__ Box(double h) : fHalf(h) {}
  __device__ double Distance(double x) const override;
};
__global__ void ConstructBox(void *slot, double half);
