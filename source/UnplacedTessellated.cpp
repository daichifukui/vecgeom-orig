/// @file UnplacedTessellated.cpp
/// @author Mihaela Gheata (mihaela.gheata@cern.ch)

#include "VecGeom/volumes/UnplacedTessellated.h"
#include "VecGeom/volumes/SpecializedTessellated.h"
#include "VecGeom/volumes/utilities/GenerationUtilities.h"
#include "VecGeom/base/RNG.h"

#include "VecGeom/management/VolumeFactory.h"
#include <cstddef>

namespace vecgeom {

#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void UnplacedTessellatedT<MemSpace::native>::Print() const
{
  printf("UnplacedTessellatedT<MemSpace::native> {%zu facets}", fTessellated.fFacets.size());
}

void UnplacedTessellatedT<MemSpace::native>::Print(std::ostream &os) const
{
  os << "UnplacedTessellatedT<MemSpace::native> {" << fTessellated.fFacets.size() << " facets " << std::endl;
}

Precision UnplacedTessellatedT<MemSpace::native>::Capacity() const
{
  if (fTessellated.fCubicVolume != 0.) return fTessellated.fCubicVolume;

  // For explanation of the following algorithm see:
  // https://en.wikipedia.org/wiki/Polyhedron#Volume
  // http://wwwf.imperial.ac.uk/~rn/centroid.pdf

  int size = fTessellated.fFacets.size();
  for (int i = 0; i < size; ++i) {
    TriangleFacet<Precision> &facet = *fTessellated.fFacets[i];
    Precision area                  = facet.fSurfaceArea;
    fTessellated.fCubicVolume += area * (facet.fVertices[0].Dot(facet.fNormal));
  }
  fTessellated.fCubicVolume /= 3.;
  return fTessellated.fCubicVolume;
}

Precision UnplacedTessellatedT<MemSpace::native>::SurfaceArea() const
{
  if (fTessellated.fSurfaceArea != 0.) return fTessellated.fSurfaceArea;

  int size = fTessellated.fFacets.size();
  for (int i = 0; i < size; ++i) {
    TriangleFacet<Precision> *facet = fTessellated.fFacets[i];
    fTessellated.fSurfaceArea += facet->fSurfaceArea;
  }
  return fTessellated.fSurfaceArea;
}

int UnplacedTessellatedT<MemSpace::native>::ChooseSurface() const
{
  int choice       = 0; // 0 = zm, 1 = zp, 2 = ym, 3 = yp, 4 = xm, 5 = xp
  Precision Stotal = SurfaceArea();

  // random value to choose surface to place the point
  Precision rand = RNG::Instance().uniform() * Stotal;

  while (rand > fTessellated.fFacets[choice]->fSurfaceArea)
    rand -= fTessellated.fFacets[choice]->fSurfaceArea, choice++;

  return choice;
}

size_t UnplacedTessellatedT<MemSpace::native>::FillFromObjFile(std::string const &objfilename, bool close)
{
  using Vec3      = vecgeom::Vector3D<double>;
  auto parseIndex = [](const std::string &token) -> int {
    // Handles "v", "v/t", "v//n", "v/t/n"
    return std::stoi(token.substr(0, token.find('/'))) - 1;
  };

  std::ifstream in(objfilename);
  if (!in) return 0;

  std::vector<Vec3> vertices;
  std::string line;

  int nfacets = 0;
  while (std::getline(in, line)) {
    std::istringstream ss(line);
    std::string tag;
    ss >> tag;

    if (tag == "v") {
      double x, y, z;
      ss >> x >> y >> z;
      vertices.push_back(Vec3(x, y, z));
    } else if (tag == "f") {
      std::string a, b, c;
      ss >> a >> b >> c;

      int i0 = parseIndex(a);
      int i1 = parseIndex(b);
      int i2 = parseIndex(c);

      AddTriangularFacet(vertices[i0], vertices[i1], vertices[i2], true);
      nfacets++;
    }
  }
  if (close) {
    Close();
  }
  return nfacets;
}

UnplacedTessellatedT<MemSpace::native> *UnplacedTessellatedT<MemSpace::native>::CreateFromObjFile(
    std::string const &objfilename, bool close)
{
  auto tsl = new UnplacedTessellatedT<MemSpace::native>();
  /*auto nfacets = */ tsl->FillFromObjFile(objfilename, close);
  // error handling?
  return tsl;
}

void UnplacedTessellatedT<MemSpace::native>::Close()
{
  fTessellated.Close();
  // we can now fill the runtime tessellated struct from fTessellated
  fTessellatedRuntime.InitFrom(fTessellated, true);
  ComputeBBox();
}

#ifndef VECCORE_CUDA
bool UnplacedTessellatedT<MemSpace::native>::CalculateClippedExtent(Axis axis, VoxelLimits const &limits,
                                                                    Transformation3D const &transform, Precision &min,
                                                                    Precision &max) const
{
  // Geant4's production Tessellated CalculateExtent clips the full mesh bounding box;
  // keep the same conservative policy rather than using the disabled facet loop.
  return VUnplacedVolume::CalculateClippedExtent(axis, limits, transform, min, max);
}
#endif

Vector3D<Precision> UnplacedTessellatedT<MemSpace::native>::SamplePointOnSurface() const
{
  int surface  = ChooseSurface();
  Precision r1 = RNG::Instance().uniform(0.0, 1.0);
  Precision r2 = RNG::Instance().uniform(0.0, 1.0);
  if (r1 + r2 > 1.) {
    r1 = 1. - r1;
    r2 = 1. - r2;
  }

  auto facet = fTessellated.fFacets[surface];
  return (facet->fVertices[0] + r1 * (facet->fVertices[1] - facet->fVertices[0]) +
          r2 * (facet->fVertices[2] - facet->fVertices[0]));
}

VECCORE_ATT_HOST_DEVICE
bool UnplacedTessellatedT<MemSpace::native>::Normal(Vector3D<Precision> const &point, Vector3D<Precision> &norm) const
{
  // Redirect to normal implementation
  bool valid = false;
  norm       = TessellatedImplementation::NormalKernel<Precision>(GetStruct(), point, valid);
  return valid;
}

#ifdef VECCORE_CUDA
VECCORE_ATT_DEVICE VPlacedVolume *UnplacedTessellatedT<MemSpace::native>::Create(
    LogicalVolume const *const logical_volume, Transformation3D const *const transformation, const int id,
    const int copy_no, const int child_id, VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedTessellated(logical_volume, transformation, id, copy_no, child_id);
    return placement;
  }
  return new SpecializedTessellated(logical_volume, transformation, id, copy_no, child_id);
}
#else
VPlacedVolume *UnplacedTessellatedT<MemSpace::native>::Create(LogicalVolume const *const logical_volume,
                                                              Transformation3D const *const transformation,
                                                              VPlacedVolume *const placement)
{
  if (placement) {
    new (placement) SpecializedTessellated(logical_volume, transformation);
    return placement;
  }
  return new SpecializedTessellated(logical_volume, transformation);
}
#endif

VECCORE_ATT_DEVICE
VPlacedVolume *UnplacedTessellatedT<MemSpace::native>::SpecializedVolume(LogicalVolume const *const volume,
                                                                         Transformation3D const *const transformation,
#ifdef VECCORE_CUDA
                                                                         const int id, const int copy_no,
                                                                         const int child_id,
#endif
                                                                         VPlacedVolume *const placement) const
{

  return VolumeFactory::CreateByTransformation<UnplacedTessellatedT<MemSpace::native>>(volume, transformation,
#ifdef VECCORE_CUDA
                                                                                       id, copy_no, child_id,
#endif
                                                                                       placement);
}

std::ostream &UnplacedTessellatedT<MemSpace::native>::StreamInfo(std::ostream &os) const
{
  int oldprc = os.precision(16);
  os << "-----------------------------------------------------------\n"
     << "     *** Dump for solid - " << GetEntityType() << " ***\n"
     << "     ===================================================\n"
     << " Solid type: Trd\n"
     << " Parameters: \n"
     << "-----------------------------------------------------------\n";
  os.precision(oldprc);
  return os;
}

#endif // VECGEOM_EMIT_DEFINITIONS

#ifdef VECCORE_CUDA

// Placed-volume copy of the shared helper, still used until all placed volumes come from the image
template void ConstructManyOnGpu<SpecializedVolImplHelperT<MemSpace::device, TessellatedImplementation>>(
    unsigned long, vecgeom::DevicePtr<vecgeom::VPlacedVolumeT<vecgeom::MemSpace::device>> const *,
    vecgeom::DevicePtr<vecgeom::LogicalVolumeT<vecgeom::MemSpace::device>> const *,
    vecgeom::DevicePtr<vecgeom::Transformation3D> const *, unsigned int const *, int const *, int const *);

#endif

} // namespace vecgeom
