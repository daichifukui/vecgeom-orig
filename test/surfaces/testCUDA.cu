#include <VecGeom/surfaces/BrepCudaManager.h>
#include <VecGeom/surfaces/Model.h>
#include <VecGeom/surfaces/Navigator.h>

using namespace vecgeom;
using BrepCudaManager = vgbrep::BrepCudaManager<vecgeom::Precision>;
using SurfData = vgbrep::SurfData<vecgeom::Precision>;

void TestCUDA(const SurfData &surfData)
{
  BrepCudaManager::Instance().TransferSurfData(surfData);
  BrepCudaManager::Instance().Cleanup();
}
