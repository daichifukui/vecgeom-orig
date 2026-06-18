#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/management/BVHManager.h"
#include "VecGeom/management/GeoManager.h"
#ifdef VECGEOM_CUDA_INTERFACE
#include "VecGeom/management/CudaManager.h"
#endif
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"

#include <iostream>

using namespace vecgeom;

int main()
{
  UnplacedBox worldBox(300., 300., 20.);
  LogicalVolume world("world", &worldBox);

  UnplacedBox skinnyBox(120., 0.25, 0.25);
  LogicalVolume skinny("skinny", &skinnyBox);

  Transformation3D rotated(0., 0., 0., 0., 0., 45.);
  world.PlaceDaughter("rotated_skinny", &skinny, &rotated);

  VPlacedVolume *placedWorld = world.Place();
  GeoManager::Instance().SetWorld(placedWorld);
  GeoManager::Instance().CloseGeometry();

  BVHManager::Init();
  auto const *bvh = BVHManager::GetBVH(&world);
  VECGEOM_ASSERT(bvh != nullptr);

  auto const nDaughters = world.GetDaughters().size();
  VECGEOM_ASSERT(nDaughters == 1);
  VECGEOM_ASSERT(bvh->GetRootNChild() > static_cast<int>(nDaughters));

  for (int boxId = 0; boxId < bvh->GetRootNChild(); ++boxId) {
    VECGEOM_ASSERT(bvh->GetDaughterId(boxId) == 0);
  }

#ifdef VECGEOM_CUDA_INTERFACE
  CudaManager::Instance().LoadGeometry(GeoManager::Instance().GetWorld());
  auto worldGpu = CudaManager::Instance().Synchronize();
  VECGEOM_ASSERT(worldGpu.GetPtr() != nullptr);
  auto const *deviceBVH = BVHManager::DeviceInit();
  VECGEOM_ASSERT(deviceBVH != nullptr);
  VECGEOM_DEVICE_API_CALL(DeviceSynchronize());
#endif

  std::cout << "automatic BVH subdivision created " << bvh->GetRootNChild() << " boxes for " << nDaughters
            << " daughter\n";
  return 0;
}
