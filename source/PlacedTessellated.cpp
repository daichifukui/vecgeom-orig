/// @file PlacedTessellated.cpp
/// @author Mihaela Gheata (mihaela.gheata@cern.ch), Sandro Wenzel (sandro.wenzel@cern.ch)

#include "VecGeom/volumes/Tessellated.h"
#include "VecGeom/volumes/PlacedVolume.h"

#ifndef VECCORE_CUDA
#ifdef VECGEOM_GEANT4
#include <G4TessellatedSolid.hh>
#include <G4TriangularFacet.hh>
#endif
#ifdef VECGEOM_ROOT
#include <TGeoTessellated.h>
#endif

#endif // VECCORE_CUDA

namespace vecgeom {
#if VECGEOM_EMIT_DEFINITIONS

VECCORE_ATT_HOST_DEVICE
void PlacedTessellatedT<MemSpace::native>::PrintType() const { printf("PlacedTessellatedT<MemSpace::native>"); }

void PlacedTessellatedT<MemSpace::native>::PrintType(std::ostream &s) const
{
  s << "PlacedTessellatedT<MemSpace::native>";
}

#ifndef VECCORE_CUDA

VPlacedVolume const *PlacedTessellatedT<MemSpace::native>::ConvertToUnspecialized() const
{
  return new SimpleTessellated(GetLabel().c_str(), GetLogicalVolume(), GetTransformation());
}

#ifdef VECGEOM_ROOT
TGeoShape const *PlacedTessellatedT<MemSpace::native>::ConvertToRoot() const
{
  using Vertex_t = Tessellated::Vertex_t;
  auto tsl       = new TGeoTessellated();
  for (size_t ifacet = 0; ifacet < GetUnplacedVolume()->GetNFacets(); ++ifacet) {
    TriangleFacet<double> *facet = GetUnplacedVolume()->GetFacet(ifacet);
    tsl->AddFacet(Vertex_t(facet->fVertices[0].x(), facet->fVertices[0].y(), facet->fVertices[0].z()),
                  Vertex_t(facet->fVertices[1].x(), facet->fVertices[1].y(), facet->fVertices[1].z()),
                  Vertex_t(facet->fVertices[2].x(), facet->fVertices[2].y(), facet->fVertices[2].z()));
  }
  tsl->CloseShape();
  return tsl;
}
#endif

#ifdef VECGEOM_GEANT4
G4VSolid const *PlacedTessellatedT<MemSpace::native>::ConvertToGeant4() const
{
  G4TessellatedSolid *tsl = new G4TessellatedSolid("");
  for (size_t ifacet = 0; ifacet < GetUnplacedVolume()->GetNFacets(); ++ifacet) {
    TriangleFacet<double> *facet = GetUnplacedVolume()->GetFacet(ifacet);
    tsl->AddFacet(new G4TriangularFacet(
        G4ThreeVector(facet->fVertices[0].x(), facet->fVertices[0].y(), facet->fVertices[0].z()),
        G4ThreeVector(facet->fVertices[1].x(), facet->fVertices[1].y(), facet->fVertices[1].z()),
        G4ThreeVector(facet->fVertices[2].x(), facet->fVertices[2].y(), facet->fVertices[2].z()), ABSOLUTE));
  }
  tsl->SetSolidClosed(true);
  return tsl;
}
#endif

#endif // VECCORE_CUDA

#endif // VECGEOM_EMIT_DEFINITIONS

} // namespace vecgeom
