/*
 * TestReducedPolycone.cpp
 *
 *  Created on: Sep 20, 2018
 *      Author: rasehgal
 */

#include <iostream>
#include <vector>
#include "VecGeom/volumes/ReducedPolycone.h"
#include "VecGeom/volumes/UnplacedPolycone.h"
#include "VecGeom/volumes/UnplacedGenericPolycone.h"
#include "VecGeom/base/Vector2D.h"
#include <iostream>
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/base/FpeEnable.h"

#undef NDEBUG

using namespace vecgeom;
bool TestReducedPolycone()
{

  std::vector<Vector2D<Precision>> rzVect;
  bool contour = false;

  std::cout << "================================  (Trivial) ======================================" << std::endl;
  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(0., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 1.));
  rzVect.push_back(Vector2D<Precision>(4., 1.));
  rzVect.push_back(Vector2D<Precision>(4., 0.));
  vecgeom::ReducedPolycone p(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "Trivial Fails....");

  std::cout << "========================= (Trivial with Mirror Image) ============================" << std::endl;
  rzVect.clear();

  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(0., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 1.));
  rzVect.push_back(Vector2D<Precision>(4., 1.));
  rzVect.push_back(Vector2D<Precision>(4., 0.));
  rzVect.push_back(Vector2D<Precision>(4., -1.));
  rzVect.push_back(Vector2D<Precision>(3., -1.));
  rzVect.push_back(Vector2D<Precision>(3., -2.));
  rzVect.push_back(Vector2D<Precision>(1., -2.));
  rzVect.push_back(Vector2D<Precision>(1., -1.));
  rzVect.push_back(Vector2D<Precision>(0., -1.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "Trivial with Mirror Image Fails....");

  std::cout << "==========  (Contour with only one point in Top and Bottom Z) ====================" << std::endl;
  rzVect.clear();

  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 2.));
  rzVect.push_back(Vector2D<Precision>(2., 3.));
  rzVect.push_back(Vector2D<Precision>(3., 2.5));
  rzVect.push_back(Vector2D<Precision>(3., -1.));
  rzVect.push_back(Vector2D<Precision>(1., -2.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "A2 Fails ....");

  std::cout << "============================== AnitclockWise Contour =============================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(1., -1.));
  rzVect.push_back(Vector2D<Precision>(2., -1.));
  rzVect.push_back(Vector2D<Precision>(2., -2.));
  rzVect.push_back(Vector2D<Precision>(3., -2));
  rzVect.push_back(Vector2D<Precision>(3., -1.));
  rzVect.push_back(Vector2D<Precision>(4., -1.));
  rzVect.push_back(Vector2D<Precision>(4., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 3.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "AnitclockWise Contour Fails ....");

  std::cout << "============================== Triangular Spikes =================================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(0., 2.));
  rzVect.push_back(Vector2D<Precision>(1., 4.));
  rzVect.push_back(Vector2D<Precision>(2., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 5.));
  rzVect.push_back(Vector2D<Precision>(4., 2.));
  rzVect.push_back(Vector2D<Precision>(4., -1.));
  rzVect.push_back(Vector2D<Precision>(2., -2.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(!contour, << "Triangular Spikes Fails ....");

  std::cout << "============================== Square Spikes at End ==============================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(0., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 2.));
  rzVect.push_back(Vector2D<Precision>(2., 2.));
  rzVect.push_back(Vector2D<Precision>(2., 3.));
  rzVect.push_back(Vector2D<Precision>(4., 3.));
  rzVect.push_back(Vector2D<Precision>(4., 2.));
  rzVect.push_back(Vector2D<Precision>(6., 2.));
  rzVect.push_back(Vector2D<Precision>(6., 1.));
  rzVect.push_back(Vector2D<Precision>(4., 1.));
  rzVect.push_back(Vector2D<Precision>(4., -1.));
  rzVect.push_back(Vector2D<Precision>(3., -1.));
  rzVect.push_back(Vector2D<Precision>(3., -2.));
  rzVect.push_back(Vector2D<Precision>(2., -2.));
  rzVect.push_back(Vector2D<Precision>(2., -1.));
  rzVect.push_back(Vector2D<Precision>(1.5, -1.));
  rzVect.push_back(Vector2D<Precision>(1.5, -2.));
  rzVect.push_back(Vector2D<Precision>(0.5, -2.));
  rzVect.push_back(Vector2D<Precision>(0.5, -1.));
  rzVect.push_back(Vector2D<Precision>(0., -1.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(!contour, << "Square Spikes at End Fails ....");

  std::cout << "============================== Square Spikes in beginning ========================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(0., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 2.));
  rzVect.push_back(Vector2D<Precision>(2., 2.));
  rzVect.push_back(Vector2D<Precision>(2., 1.));
  rzVect.push_back(Vector2D<Precision>(3., 1.));
  rzVect.push_back(Vector2D<Precision>(3., 2.));
  rzVect.push_back(Vector2D<Precision>(4., 2.));
  rzVect.push_back(Vector2D<Precision>(4., 1.));
  rzVect.push_back(Vector2D<Precision>(5., 1.));
  rzVect.push_back(Vector2D<Precision>(5., 0.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(!contour, << "Square Spikes in beginning Fails ....");

  std::cout << "================================= PLUS symbol ===================================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(0., 0.));
  rzVect.push_back(Vector2D<Precision>(0., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 2.));
  rzVect.push_back(Vector2D<Precision>(3., 1.));
  rzVect.push_back(Vector2D<Precision>(4., 1.));
  rzVect.push_back(Vector2D<Precision>(4., -1.));
  rzVect.push_back(Vector2D<Precision>(3., -1.));
  rzVect.push_back(Vector2D<Precision>(3., -2.));
  rzVect.push_back(Vector2D<Precision>(1., -2.));
  rzVect.push_back(Vector2D<Precision>(1., -1.));
  rzVect.push_back(Vector2D<Precision>(0., -1.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "PLUS symbol Fails ....");

  std::cout << "========================== Contour with only three points ========================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., -1.));
  rzVect.push_back(Vector2D<Precision>(2., -1.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "X symbol (X) Fails ....");

  std::cout << "============================== VECGEOM-655 ======================================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(0., 5.));
  rzVect.push_back(Vector2D<Precision>(10., 7.));
  rzVect.push_back(Vector2D<Precision>(10., 9.));
  rzVect.push_back(Vector2D<Precision>(5., 11.));
  rzVect.push_back(Vector2D<Precision>(5., 25.));
  rzVect.push_back(Vector2D<Precision>(10., 27.));
  rzVect.push_back(Vector2D<Precision>(10., 29.));
  rzVect.push_back(Vector2D<Precision>(2., 31.));
  rzVect.push_back(Vector2D<Precision>(2., 35.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(contour, << "VECGEOM-655 contour fails");

  std::cout << "================================= X symbol ======================================" << std::endl;
  rzVect.clear();
  rzVect.push_back(Vector2D<Precision>(1., 3.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(1., -1.));
  rzVect.push_back(Vector2D<Precision>(2., -1.));
  rzVect.push_back(Vector2D<Precision>(1., 1.));
  rzVect.push_back(Vector2D<Precision>(2., 3.));
  p.SetRZ(rzVect);
  contour = p.Check();
  VECGEOM_VALIDATE(!contour, << "X2 symbol (X2) Fails ....");

  std::cout << "======================  (Trivial Using UnplacedPolycone) =========================" << std::endl;
  const int numRZ    = 10;
  Precision r[numRZ] = {0., 0., 0., 1., 1., 3., 3., 4., 4., 0.};
  Precision z[numRZ] = {0., 1., 1., 1., 2., 2., 1., 1., 0., 0.};
  auto poly          = GeoManager::MakeInstance<UnplacedPolycone>(0., kTwoPi, numRZ, r, z);
  std::cout << "SurfaceArea : " << poly->SurfaceArea() << std::endl;

  const int numRZ1       = 7;
  Precision polycone_r[] = {0., 1., 1., 2., 3., 3., 1.};
  Precision polycone_z[] = {0., 1., 2., 3., 2.5, -1., -2.};
  auto poly1             = GeoManager::MakeInstance<UnplacedPolycone>(0., kTwoPi, numRZ1, polycone_r, polycone_z);
  std::cout << "SurfaceArea : " << poly1->SurfaceArea() << std::endl;
  std::cout << "Contour : " << contour << std::endl;
  return true;
}

// Splitting a contour must preserve Z planes and endpoint radii exactly.
// Roundoff previously introduced extra planes or tiny horizontal edges.
void TestGenericContourRounding()
{
  struct ContourCase {
    std::vector<Precision> r, z, expectedZ;
    std::vector<unsigned int> expectedSectionEdges;
    unsigned int expectedContourEdges;
    Precision deltaPhi;
    Vector3D<Precision> inside;
  };
  const ContourCase cases[] = {// Z interpolation can introduce extra section planes.
                               {{0.3, 0.0, 0.45, 0.7, 0.75, 0.8, 1.1, 1.2, 1.5, 1.3, 0.4, 0.35},
                                {-0.5, 0.5, 0.0, 0.2, 0.1, 0.2, -0.1, 0.7, 0.0, -0.5, -0.5, -0.49},
                                {-0.5, -0.49, -0.1, 0.0, 0.1, 0.2, 0.5, 0.7},
                                {4, 2, 4, 6, 8, 4, 2},
                                31,
                                kHalfPi,
                                {0.5, 0.5, 0.}},
                               // R interpolation can introduce tiny horizontal edges at endpoints.
                               {{0.1, 0.45, 0.6, 1.0, 0.9, 0.2},
                                {0.0, 1.0, 1.5, 1.0, 0.0, -0.5},
                                {-0.5, 0.0, 1.0, 1.5},
                                {2, 2, 2},
                                6,
                                kTwoPi,
                                {0.5, 0., 0.}}};

  for (auto const &test : cases) {
    const int size = test.r.size();
    // The starting vertex and winding must not change the reduced solid.
    for (int winding : {1, -1}) {
      for (int start = 0; start < size; ++start) {
        std::vector<Precision> r(size), z(size);
        std::vector<Vector2D<Precision>> vertices;
        for (int i = 0; i < size; ++i) {
          int index = (start + winding * i + size) % size;
          r[i]      = test.r[index];
          z[i]      = test.z[index];
          vertices.push_back(Vector2D<Precision>(r[i], z[i]));
        }

        ReducedPolycone reduced(vertices);
        reduced.CreateNewContour();
        std::vector<Precision> planes;
        reduced.GetUniqueZVector(planes);
        VECGEOM_VALIDATE(planes.size() == test.expectedZ.size(), << "Contour splitting introduced extra Z planes");
        for (unsigned int i = 0; i < planes.size(); ++i) {
          VECGEOM_VALIDATE(planes[i] == test.expectedZ[i], << "Contour splitting changed a Z plane");
          if (i + 1 < planes.size()) {
            VECGEOM_VALIDATE(reduced.FindLinesInASection(i).size() == test.expectedSectionEdges[i],
                             << "Incorrect number of contour edges in section " << i);
          }
        }
        std::vector<Line2D> edges;
        reduced.GetLineVector(edges);
        VECGEOM_VALIDATE(edges.size() == test.expectedContourEdges, << "Contour splitting introduced extra edges");
        VECGEOM_VALIDATE(reduced.ContourGeneric(planes), << "Roundoff invalidated the contour");

        UnplacedGenericPolycone solid(0., test.deltaPhi, size, r.data(), z.data());
        VECGEOM_VALIDATE(solid.Inside(test.inside) == EInside::kInside, << "Lost the interior of the generic polycone");
        VECGEOM_VALIDATE(solid.Inside(Vector3D<Precision>(1.4539713858639094, 0.39469867285885682,
                                                          0.44100684346798334)) == EInside::kOutside,
                         << "Point beyond the maximum radius is inside the generic polycone");
      }
    }
  }
}

int main()
{

  TestGenericContourRounding();
  TestReducedPolycone();
  std::cout << "**********************************************************************************" << std::endl;
  std::cout << "Reduced Polycone Passed..." << std::endl;
  std::cout << "**********************************************************************************" << std::endl;
}
