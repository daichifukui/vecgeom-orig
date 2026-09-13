#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASETESSELLATED_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASETESSELLATED_HH

#include <cmath>

#include "VecGeom/volumes/Tessellated.h"
#include "VecGeomTest/TestCaseCommon.h"

namespace vecgeom {
namespace test {

inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTessellatedOrbTestSolid()
{
  auto *tsl               = new vecgeom::UnplacedTessellated();
  constexpr double radius = 10.;
  constexpr int ngrid     = 12;
  const double dtheta     = vecgeom::kPi / ngrid;
  const double dphi       = vecgeom::kTwoPi / ngrid;

  auto vertex = [&](int itheta, int iphi) {
    const double theta = itheta * dtheta;
    const double phi   = iphi * dphi;
    return vecgeom::Vector3D<vecgeom::Precision>(radius * std::sin(theta) * std::cos(phi),
                                                 radius * std::sin(theta) * std::sin(phi), radius * std::cos(theta));
  };

  for (int itheta = 0; itheta < ngrid; ++itheta) {
    for (int iphi = 0; iphi < ngrid; ++iphi) {
      if (itheta == 0) {
        tsl->AddTriangularFacet(vecgeom::Vector3D<vecgeom::Precision>(0., 0., radius), vertex(itheta + 1, iphi),
                                vertex(itheta + 1, iphi + 1));
      } else if (itheta == ngrid - 1) {
        tsl->AddTriangularFacet(vertex(itheta, iphi), vecgeom::Vector3D<vecgeom::Precision>(0., 0., -radius),
                                vertex(itheta, iphi + 1));
      } else {
        tsl->AddQuadrilateralFacet(vertex(itheta, iphi), vertex(itheta + 1, iphi), vertex(itheta + 1, iphi + 1),
                                   vertex(itheta, iphi + 1));
      }
    }
  }
  tsl->Close();
  return MakeStandalonePlacedTestSolid("test-tessellated-orb", tsl);
}

/// @brief Make a tetrahedron whose ABC face is indented to an interior vertex E.
/// @details The three facets meeting E are non-supporting, while the three
/// unchanged outer facets support the complete nonconvex solid.
inline std::unique_ptr<vecgeom::VPlacedVolume> MakeTessellatedIndentedTetrahedronTestSolid()
{
  auto *tsl = new vecgeom::UnplacedTessellated();
  const Vector3D<Precision> a(1., 1., 1.);
  const Vector3D<Precision> b(-1., -1., 1.);
  const Vector3D<Precision> c(-1., 1., -1.);
  const Vector3D<Precision> d(1., -1., -1.);
  const Vector3D<Precision> e(0., 0., 0.);

  // Recessed facets point into the removed ABCE tetrahedron.
  tsl->AddTriangularFacet(a, e, b);
  tsl->AddTriangularFacet(b, e, c);
  tsl->AddTriangularFacet(c, e, a);
  // Unchanged faces retain the original tetrahedron's outward orientation.
  tsl->AddTriangularFacet(a, b, d);
  tsl->AddTriangularFacet(b, c, d);
  tsl->AddTriangularFacet(c, a, d);
  tsl->Close();
  return MakeStandalonePlacedTestSolid("test-tessellated-indented-tetrahedron", tsl);
}

} // namespace test
} // namespace vecgeom

#endif
