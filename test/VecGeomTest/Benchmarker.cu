/// \file Benchmarker.cu
/// \author Johannes de Fine Licht

#include "Benchmarker.h"

#include "VecGeom/base/Stopwatch.h"
#include "VecGeom/backend/cuda/Backend.h"
#include "VecGeom/management/DeviceManager.h"

namespace vecgeom {

__global__ void ContainsBenchmarkCudaKernel(VPlacedVolume const *const volume, const SOA3D<Precision> positions,
                                            const int n, bool *const contains, bool benchmarkTop)
{
  const int i = ThreadIndex();
  if (i >= n) return;
  if (benchmarkTop)
    contains[i] = volume->GetUnplacedVolume()->Contains(positions[i]);
  else
    contains[i] = volume->Contains(positions[i]);
}

__global__ void InsideBenchmarkCudaKernel(VPlacedVolume const *const volume, const SOA3D<Precision> positions,
                                          const int n, Inside_t *const inside, bool benchmarkTop)
{
  const int i = ThreadIndex();
  if (i >= n) return;
  if (benchmarkTop)
    inside[i] = volume->GetUnplacedVolume()->Inside(positions[i]);
  else
    inside[i] = volume->Inside(positions[i]);
}

__global__ void DistanceToInBenchmarkCudaKernel(VPlacedVolume const *const volume, const SOA3D<Precision> positions,
                                                const SOA3D<Precision> directions, const int n,
                                                Precision *const distance, bool benchmarkTop)
{
  const int i = ThreadIndex();
  if (i >= n) return;
  if (benchmarkTop)
    distance[i] = volume->GetUnplacedVolume()->DistanceToIn(positions[i], directions[i]);
  else
    distance[i] = volume->DistanceToIn(positions[i], directions[i]);
}

__global__ void DistanceToOutBenchmarkCudaKernel(VPlacedVolume const *const volume, const SOA3D<Precision> positions,
                                                 const SOA3D<Precision> directions, const int n,
                                                 Precision *const distance, bool benchmarkTop)
{
  const int i = ThreadIndex();
  if (i >= n) return;
  if (benchmarkTop)
    distance[i] = volume->GetUnplacedVolume()->DistanceToOut(positions[i], directions[i]);
  else
    distance[i] = volume->DistanceToOut(positions[i], directions[i]);
}

__global__ void SafetyToInBenchmarkCudaKernel(VPlacedVolume const *const volume, const SOA3D<Precision> positions,
                                              const int n, Precision *const distance, bool benchmarkTop)
{
  const int i = ThreadIndex();
  if (i >= n) return;
  if (benchmarkTop)
    distance[i] = volume->GetUnplacedVolume()->SafetyToIn(positions[i]);
  else
    distance[i] = volume->SafetyToIn(positions[i]);
}

__global__ void SafetyToOutBenchmarkCudaKernel(VPlacedVolume const *const volume, const SOA3D<Precision> positions,
                                               const int n, Precision *const distance, bool benchmarkTop)
{
  const int i = ThreadIndex();
  if (i >= n) return;
  if (benchmarkTop)
    distance[i] = volume->GetUnplacedVolume()->SafetyToOut(positions[i]);
  else
    distance[i] = volume->SafetyToOut(positions[i]);
}

// This is odd ... We are implementing one of the member function of cxx class
// in a .cu file

void Benchmarker::RunInsideCuda(Precision *const posX, Precision *const posY, Precision *const posZ,
                                bool *const contains, Inside_t *const inside)
{

  typedef DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> CudaVolume;
  typedef vecgeom::SOA3D<Precision> CudaSOA3D;

  if (fVerbosity > 0) printf("CUDA          - ");

  std::list<CudaVolume> volumesGpu;
  GetVolumePointers(volumesGpu);

  vecgeom::LaunchParameters launch = vecgeom::LaunchParameters(fPointCount);

  Stopwatch timer;

  DevicePtr<Precision> posXGpu;
  posXGpu.Allocate(fPointCount);
  DevicePtr<Precision> posYGpu;
  posYGpu.Allocate(fPointCount);
  DevicePtr<Precision> posZGpu;
  posZGpu.Allocate(fPointCount);
  posXGpu.ToDevice(posX, fPointCount);
  posYGpu.ToDevice(posY, fPointCount);
  posZGpu.ToDevice(posZ, fPointCount);

  bool *containsGpu   = AllocateOnGpu<bool>(sizeof(bool) * fPointCount);
  Inside_t *insideGpu = AllocateOnGpu<Inside_t>(sizeof(Inside_t) * fPointCount);

  CudaSOA3D positionGpu = CudaSOA3D(posXGpu, posYGpu, posZGpu, fPointCount);

  timer.Start();
  for (unsigned r = 0; r < fRepetitions; ++r) {
    for (std::list<CudaVolume>::const_iterator v = volumesGpu.begin(), vEnd = volumesGpu.end(); v != vEnd; ++v) {
      InsideBenchmarkCudaKernel<<<launch.grid_size, launch.block_size>>>(*v, positionGpu, fPointCount, insideGpu,
                                                                         fBenchmarkTop);
    }
  }
  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  Precision elapsedInside = timer.Stop();

  timer.Start();
  for (unsigned r = 0; r < fRepetitions; ++r) {
    for (std::list<CudaVolume>::const_iterator v = volumesGpu.begin(), vEnd = volumesGpu.end(); v != vEnd; ++v) {
      ContainsBenchmarkCudaKernel<<<launch.grid_size, launch.block_size>>>(*v, positionGpu, fPointCount, containsGpu,
                                                                           fBenchmarkTop);
    }
  }
  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  Precision elapsedContains = timer.Stop();

  CopyFromGpu(insideGpu, inside, fPointCount * sizeof(Inside_t));
  CopyFromGpu(containsGpu, contains, fPointCount * sizeof(bool));
  FreeFromGpu(containsGpu);

  FreeFromGpu(insideGpu);
  posXGpu.Deallocate();
  posYGpu.Deallocate();
  posZGpu.Deallocate();

  if (fVerbosity > 0) {
    printf("Inside: %.6fs (%.6fs), Contains: %.6fs (%.6fs), "
           "Inside/Contains: %.2f\n",
           elapsedInside, elapsedInside / fVolumes.size(), elapsedContains, elapsedContains / fVolumes.size(),
           elapsedInside / elapsedContains);
  }
  fResults.push_back(GenerateBenchmarkResult(elapsedContains, kBenchmarkContains, kBenchmarkCuda, fInsideBias));
  fResults.push_back(GenerateBenchmarkResult(elapsedInside, kBenchmarkInside, kBenchmarkCuda, fInsideBias));

  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
}

void Benchmarker::RunToInCuda(Precision *const posX, Precision *const posY, Precision *const posZ,
                              Precision *const dirX, Precision *const dirY, Precision *const dirZ,
                              Precision *const distances, Precision *const safeties)
{

  typedef DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> CudaVolume;
  typedef vecgeom::SOA3D<Precision> CudaSOA3D;

  if (fVerbosity > 0) printf("CUDA          - ");

  std::list<CudaVolume> volumesGpu;
  GetVolumePointers(volumesGpu);

  vecgeom::LaunchParameters launch = vecgeom::LaunchParameters(fPointCount);
  vecgeom::Stopwatch timer;

  Precision *posXGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *posYGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *posZGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  CopyToGpu(posX, posXGpu, fPointCount * sizeof(Precision));
  CopyToGpu(posY, posYGpu, fPointCount * sizeof(Precision));
  CopyToGpu(posZ, posZGpu, fPointCount * sizeof(Precision));
  CudaSOA3D positionGpu = CudaSOA3D(posXGpu, posYGpu, posZGpu, fPointCount);

  Precision *dirXGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *dirYGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *dirZGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  CopyToGpu(dirX, dirXGpu, fPointCount * sizeof(Precision));
  CopyToGpu(dirY, dirYGpu, fPointCount * sizeof(Precision));
  CopyToGpu(dirZ, dirZGpu, fPointCount * sizeof(Precision));
  CudaSOA3D directionGpu = CudaSOA3D(dirXGpu, dirYGpu, dirZGpu, fPointCount);

  Precision *distancesGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *safetiesGpu  = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);

  timer.Start();
  for (unsigned r = 0; r < fRepetitions; ++r) {
    for (std::list<CudaVolume>::const_iterator v = volumesGpu.begin(), vEnd = volumesGpu.end(); v != vEnd; ++v) {
      SafetyToInBenchmarkCudaKernel<<<launch.grid_size, launch.block_size>>>(*v, positionGpu, fPointCount, safetiesGpu,
                                                                             fBenchmarkTop);
    }
  }
  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  Precision elapsedSafety = timer.Stop();

  timer.Start();
  for (unsigned r = 0; r < fRepetitions; ++r) {
    for (std::list<CudaVolume>::const_iterator v = volumesGpu.begin(), vEnd = volumesGpu.end(); v != vEnd; ++v) {
      DistanceToInBenchmarkCudaKernel<<<launch.grid_size, launch.block_size>>>(
          *v, positionGpu, directionGpu, fPointCount, distancesGpu, fBenchmarkTop);
    }
  }
  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  Precision elapsedDistance = timer.Stop();

  CopyFromGpu(safetiesGpu, safeties, fPointCount * sizeof(Precision));
  CopyFromGpu(distancesGpu, distances, fPointCount * sizeof(Precision));
  FreeFromGpu(distancesGpu);
  FreeFromGpu(dirXGpu);
  FreeFromGpu(dirYGpu);
  FreeFromGpu(dirZGpu);
  FreeFromGpu(safetiesGpu);
  FreeFromGpu(posXGpu);
  FreeFromGpu(posYGpu);
  FreeFromGpu(posZGpu);

  if (fVerbosity > 0) {
    printf("DistanceToIn: %.6fs (%.6fs), SafetyToIn: %.6fs (%.6fs), "
           "DistanceToIn/SafetyToIn: %.2f\n",
           elapsedDistance, elapsedDistance / fVolumes.size(), elapsedSafety, elapsedSafety / fVolumes.size(),
           elapsedDistance / elapsedSafety);
  }
  fResults.push_back(GenerateBenchmarkResult(elapsedDistance, kBenchmarkDistanceToIn, kBenchmarkCuda, fToInBias));
  fResults.push_back(GenerateBenchmarkResult(elapsedSafety, kBenchmarkSafetyToIn, kBenchmarkCuda, fToInBias));

  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
}

void Benchmarker::RunToOutCuda(Precision *const posX, Precision *const posY, Precision *const posZ,
                               Precision *const dirX, Precision *const dirY, Precision *const dirZ,
                               Precision *const distances, Precision *const safeties)
{

  typedef DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> CudaVolume;
  typedef vecgeom::SOA3D<Precision> CudaSOA3D;

  double elapsedDistance;
  double elapsedSafety;

  if (fVerbosity > 0) printf("CUDA          - ");

  std::list<CudaVolume> volumesGpu;
  GetVolumePointers(volumesGpu);

  Precision *posXGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *posYGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *posZGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *dirXGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *dirYGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *dirZGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  CopyToGpu(posX, posXGpu, fPointCount * sizeof(Precision));
  CopyToGpu(posY, posYGpu, fPointCount * sizeof(Precision));
  CopyToGpu(posZ, posZGpu, fPointCount * sizeof(Precision));
  CopyToGpu(dirX, dirXGpu, fPointCount * sizeof(Precision));
  CopyToGpu(dirY, dirYGpu, fPointCount * sizeof(Precision));
  CopyToGpu(dirZ, dirZGpu, fPointCount * sizeof(Precision));

  CudaSOA3D positionGpu  = CudaSOA3D(posXGpu, posYGpu, posZGpu, fPointCount);
  CudaSOA3D directionGpu = CudaSOA3D(dirXGpu, dirYGpu, dirZGpu, fPointCount);

  Precision *distancesGpu = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);
  Precision *safetiesGpu  = AllocateOnGpu<Precision>(sizeof(Precision) * fPointCount);

  vecgeom::LaunchParameters launch = vecgeom::LaunchParameters(fPointCount);
  vecgeom::Stopwatch timer;

  timer.Start();
  for (unsigned r = 0; r < fRepetitions; ++r) {
    for (std::list<CudaVolume>::const_iterator v = volumesGpu.begin(), vEnd = volumesGpu.end(); v != vEnd; ++v) {
      SafetyToOutBenchmarkCudaKernel<<<launch.grid_size, launch.block_size>>>(*v, positionGpu, fPointCount, safetiesGpu,
                                                                              fBenchmarkTop);
    }
  }
  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  elapsedSafety = timer.Stop();

  timer.Start();
  for (unsigned r = 0; r < fRepetitions; ++r) {
    for (std::list<CudaVolume>::const_iterator v = volumesGpu.begin(), vEnd = volumesGpu.end(); v != vEnd; ++v) {
      DistanceToOutBenchmarkCudaKernel<<<launch.grid_size, launch.block_size>>>(
          *v, positionGpu, directionGpu, fPointCount, distancesGpu, fBenchmarkTop);
    }
  }
  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
  elapsedDistance = timer.Stop();

  CopyFromGpu(distancesGpu, distances, fPointCount * sizeof(Precision));
  CopyFromGpu(safetiesGpu, safeties, fPointCount * sizeof(Precision));

  if (fVerbosity > 0) {
    printf("DistanceToOut: %.6fs (%.6fs), SafetyToOut: %.6fs (%.6fs), "
           "DistanceToOut/SafetyToOut: %.2f\n",
           elapsedDistance, elapsedDistance / fVolumes.size(), elapsedSafety, elapsedSafety / fVolumes.size(),
           elapsedDistance / elapsedSafety);
  }
  fResults.push_back(GenerateBenchmarkResult(elapsedDistance, kBenchmarkDistanceToOut, kBenchmarkCuda, 1));
  fResults.push_back(GenerateBenchmarkResult(elapsedSafety, kBenchmarkSafetyToOut, kBenchmarkCuda, 1));

  FreeFromGpu(safetiesGpu);
  FreeFromGpu(posXGpu);
  FreeFromGpu(posYGpu);
  FreeFromGpu(posZGpu);
  FreeFromGpu(dirXGpu);
  FreeFromGpu(dirYGpu);
  FreeFromGpu(dirZGpu);

  VECGEOM_DEVICE_API_SYMBOL(DeviceSynchronize)();
}

} // namespace vecgeom
