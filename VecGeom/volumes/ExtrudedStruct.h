/// @file ExtrudedStruct.h
/// @author Mihaela Gheata (mihaela.gheata@cern.ch)

#ifndef VECGEOM_EXTRUDED_STRUCT_H
#define VECGEOM_EXTRUDED_STRUCT_H

#include "VecGeom/base/Config.h"
#include "VecGeom/base/Triangulation.h"

#include "VecGeom/volumes/PlanarPolygonUtilities.h"
#include "VecGeom/volumes/PolygonalShell.h"
#include "VecGeom/volumes/TessellatedSection.h"
#include "VecGeom/volumes/TessellatedStruct.h"
#include <memory>
#include <vector>

namespace vecgeom {

// Structure wrapping either a polygonal shell helper in case of two
// extruded sections or a tessellated structure in case of more

struct XtruVertex2 {
  Precision x;
  Precision y;
};

struct XtruSection {
  Vector3D<Precision> fOrigin; // Origin of the section
  Precision fScale;
};

struct ExtrudedDeprecatedTslHelper {
  // TODO(VecGeom-release-transition): remove these public compatibility fields
  // after a VecGeom release has given Geant4 time to switch to GetMeshHelper().
  // They emulate the old ExtrudedStruct::fTslHelper.fVertices/fFacets[*]->fIndices
  // export layout only; navigation must use fTslRuntimeHelper instead.
  std::vector<Vector3D<Precision>> fVertices;
  std::vector<TriangleFacet<Precision>> fFacetStorage;
  std::vector<TriangleFacet<Precision> *> fFacets;

  // TODO(VecGeom-release-transition): remove together with the compatibility
  // fields above. New visualization/export code should use GetMeshHelper().
  void FillFrom(TessellatedStruct<3, Precision> const &tsl)
  {
    fVertices.clear();
    fFacetStorage.clear();
    fFacets.clear();

    fVertices.reserve(tsl.fVertices.size());
    for (size_t i = 0; i < tsl.fVertices.size(); ++i)
      fVertices.push_back(tsl.fVertices[i]);

    fFacetStorage.reserve(tsl.fFacets.size());
    fFacets.reserve(tsl.fFacets.size());
    for (size_t i = 0; i < tsl.fFacets.size(); ++i) {
      const auto *facet = tsl.fFacets[i];
      fFacetStorage.push_back(*facet);
      fFacets.push_back(&fFacetStorage[fFacetStorage.size() - 1]);
    }
  }
};

// TODO(VecGeom-release-transition): remove with ExtrudedDeprecatedTslHelper.
/// Host view of ExtrudedDeprecatedTslHelper: keeps GetStruct().fTslHelper.fVertices/fFacets[i]->fIndices compiling
struct ExtrudedDeprecatedTslView {
  Span<Vector3D<Precision>> fVertices;
  Span<TriangleFacet<Precision> *> fFacets;
};

/// Host-only storage behind an ExtrudedStruct view, filled by ExtrudedStruct::Initialize
struct ExtrudedStore {
  PolygonalShellStore fSxtruHelper;
  PlanarPolygonStore fPolygon;
  std::vector<Precision> fZPlanes;
  std::vector<XtruSection> fSections;
  std::vector<std::unique_ptr<TessellatedSection<Precision>>> fTslSectionOwners;
  std::vector<TessellatedSection<Precision> *> fTslSections;
  // TODO(VecGeom-release-transition): remove with ExtrudedDeprecatedTslHelper.
  ExtrudedDeprecatedTslHelper fTslHelper;
};

/// Extruded solid data: a trivially copyable view over an ExtrudedStore (host) or the device image.
class ExtrudedStruct {

  struct FacetInd {
    size_t ind1{0}, ind2{0}, ind3{0};

    FacetInd() = default;
    VECCORE_ATT_HOST_DEVICE
    FacetInd(size_t i1, size_t i2, size_t i3) : ind1(i1), ind2(i2), ind3(i3) {}
  };

  /// @brief Reuse whole-mesh support flags in the section accelerator.
  void CacheExitFacetSupport(size_t firstLateralFacet)
  {
    auto &runtime = fTslRuntimeHelper;
    // Global caps always support the solid, independently of the bounded mesh
    // certification. Lateral planes reuse that cache, avoiding a vertex scan
    // for each side when an extrusion has many sections.
    const size_t lateralEnd = firstLateralFacet + 2 * GetNSegments() * GetNVertices();
    for (size_t facetIndex = 0; facetIndex < firstLateralFacet; ++facetIndex)
      runtime.fFacetSupports[facetIndex] = 1;
    for (size_t facetIndex = lateralEnd; facetIndex < runtime.fNFacets; ++facetIndex)
      runtime.fFacetSupports[facetIndex] = 1;

    // The section accelerator already keeps one convexity byte per quad. No
    // section query consumes its construction-local value, so promote it to
    // the global support result used by the public exit-normal contract.
    for (size_t section = 0; section < fTslSections.size(); ++section) {
      auto *sectionHelper = fTslSections[section];
      for (size_t facet = 0; facet < sectionHelper->GetNfacets(); ++facet) {
        const size_t triangle = firstLateralFacet + 2 * (section * sectionHelper->GetNfacets() + facet);
        sectionHelper->SetFacetSupportsSolid(facet, runtime.FacetSupports(triangle));
      }
    }
  }

  template <typename Facets_t>
  void TriangulatePolygon(Facets_t &facets) const
  {
    const bool triangulated = TriangulateEarClipping(
        GetNVertices(), facets, [](size_t i1, size_t i2, size_t i3) { return FacetInd(i1, i2, i3); },
        [this](size_t i1, size_t i2, size_t i3) { return IsConvexSide(i1, i2, i3); },
        [this](size_t i1, size_t i2, size_t i3, size_t index) { return IsPointInside(i1, i2, i3, index); });
    VECGEOM_VALIDATE(triangulated, << "Triangulation failed");
    (void)triangulated;
  }

public:
  using DeprecatedTslHelper = ExtrudedDeprecatedTslHelper;

  class ExtrudedMeshHelper {
  private:
    ExtrudedStruct const &fXtru;
    std::vector<FacetInd> fCapFacets;

    size_t MeshVertexIndex(size_t ivert, size_t isect) const;

  public:
    // Temporary API view for visualization/export code; navigation keeps using fTslRuntimeHelper.
    explicit ExtrudedMeshHelper(ExtrudedStruct const &xtru);

    size_t GetNvertices() const;

    Vector3D<Precision> GetVertex(size_t index) const;

    size_t GetNfacets() const;

    void GetFacetVertices(size_t ifacet, size_t (&indices)[3]) const;
  };

  bool fIsSxtru                  = false;                ///< Flag for sxtru representation
  bool fInitialized              = false;                ///< Flag for initialization
  Precision *fZPlanes            = nullptr;              ///< Z position of planes
  size_t fNZPlanes               = 0;                    ///< Number of z planes
  mutable Precision fCubicVolume = 0.;                   ///< Cubic volume
  mutable Precision fSurfaceArea = 0.;                   ///< Surface area
  PolygonalShell fSxtruHelper;                           ///< Sxtru helper
  TessellatedRuntimeStruct<Precision> fTslRuntimeHelper; ///< The tessellated helper for navigation
  // TODO(VecGeom-release-transition): remove this old-layout export shim after
  // a VecGeom release. Geant4 and other visualization/export users should use
  // GetMeshHelper(), not the internal tessellated navigation representation.
  ExtrudedDeprecatedTslView fTslHelper;               ///< Host only, empty in the image
  bool fUseTslSections = false;                       ///< Use tessellated section helper
  Span<TessellatedSection<Precision> *> fTslSections; ///< Tessellated sections
  Span<const XtruSection> fSections;                  ///< Sections
  PlanarPolygon fPolygon;                             ///< Planar polygon
  Precision fProjectionSafetySqr  = 0.; ///< Squared polygon separation required for projection; zero disables it.
  Precision fProjectionZTolerance = 0.; ///< Terminal-cap exclusion for the projected classifier.

  /// Members a device image rewrites (see DeviceImage)
  template <class V>
  void Visit(V &v) const
  {
    v.Owned(fZPlanes, fNZPlanes);
    v(fSxtruHelper);
    v(fTslRuntimeHelper);
    v.HostOnly(fTslHelper);
    v.Owned(fTslSections);
    v(fSections);
    v(fPolygon);
  }

public:
  /** @brief Dummy constructor */
  ExtrudedStruct() {}

  /** @brief Constructor providing polygon vertices and sections, built into store */
  ExtrudedStruct(ExtrudedStore &store, int nvertices, XtruVertex2 const *vertices, int nsections,
                 XtruSection const *sections)
  {
    Initialize(store, nvertices, vertices, nsections, sections);
  }

  // Constructor used during Specialization for nsections == 2
  ExtrudedStruct(ExtrudedStore &store, size_t nvertices, const Precision *x, const Precision *y, Precision zmin,
                 Precision zmax)
  {
    XtruVertex2 *vertices = new XtruVertex2[nvertices];
    XtruSection *sections = new XtruSection[2];
    for (size_t i = 0; i < nvertices; ++i) {
      vertices[i].x = x[i];
      vertices[i].y = y[i];
    }

    sections[0].fScale = 1.;
    sections[0].fOrigin.Set(0., 0., zmin);

    sections[1].fScale = 1.;
    sections[1].fOrigin.Set(0., 0., zmax);

    Initialize(store, nvertices, vertices, 2, sections);
    delete[] vertices;
    delete[] sections;
  }

  /// @brief Locate a section, selecting its upper neighbor within a z-plane band.
  /// @param pointZ Local z coordinate.
  /// @param[out] onPlane Optional flag identifying the selected z-plane band.
  /// @return Section index; -1 below the first plane, or the segment count at/above the upper cap.
  VECGEOM_FORCE_INLINE
  VECCORE_ATT_HOST_DEVICE
  int FindZSegment(Precision const &pointZ, bool *onPlane = nullptr) const
  {
    int index              = -1;
    Precision const *begin = fZPlanes;
    Precision const *end   = fZPlanes + fSections.size();
    while (begin < end - 1 && pointZ - kTolerance > *begin) {
      ++index;
      ++begin;
    }
    if (onPlane) *onPlane = false;
    if (begin == end) return index;
    if (pointZ + kTolerance > *begin) {
      if (onPlane) *onPlane = true;
      return index + 1;
    }
    return index;
  }

  /** @brief Initialize based on vertices and sections */
  void Initialize(ExtrudedStore &store, int nvertices, XtruVertex2 const *vertices, int nsections,
                  XtruSection const *sections)
  {
    if (fInitialized) return;
    VECGEOM_ASSERT(nsections > 1 && nvertices > 2);
    store.fZPlanes.assign(nsections, 0.);
    fZPlanes         = store.fZPlanes.data();
    fNZPlanes        = nsections;
    fZPlanes[0]      = sections[0].fOrigin.z();
    bool degenerated = false;
    for (size_t i = 1; i < (size_t)nsections; ++i) {
      fZPlanes[i] = sections[i].fOrigin.z();
      // Make sure sections are defined in increasing order
      VECGEOM_VALIDATE(fZPlanes[i] >= fZPlanes[i - 1], << "Extruded sections not defined in increasing Z order");
      if (fZPlanes[i] - fZPlanes[i - 1] < kTolerance) degenerated = true;
    }
    if (!degenerated) fUseTslSections = true;
    // Check if this is an SXtru
    if (nsections == 2 && (sections[0].fOrigin - sections[1].fOrigin).Perp2() < kTolerance &&
        Abs(sections[0].fScale - sections[1].fScale) < kTolerance)
      fIsSxtru = true;
    if (fIsSxtru) {
      // Put vertices in arrays
      Precision *x = new Precision[nvertices];
      Precision *y = new Precision[nvertices];
      for (size_t i = 0; i < (size_t)nvertices; ++i) {
        x[i] = sections[0].fOrigin.x() + sections[0].fScale * vertices[i].x;
        y[i] = sections[0].fOrigin.y() + sections[0].fScale * vertices[i].y;
      }
      fSxtruHelper.Init(store.fSxtruHelper, nvertices, x, y, sections[0].fOrigin[2], sections[1].fOrigin[2]);
      delete[] x;
      delete[] y;
    }
    // Create the tessellated structure in all cases
    CreateTessellated(store, nvertices, vertices, nsections, sections);
    // Only a single positive-scale section has one unambiguous inverse projection.
    // Keep ill-conditioned polygons and section stacks on the tessellated path.
    if (!fIsSxtru && !fPolygon.IsConvex() && !degenerated && nsections == 2 && sections[0].fScale > 0. &&
        sections[1].fScale > 0.) {
      const auto shift           = sections[1].fOrigin - sections[0].fOrigin;
      const Precision deltaScale = sections[1].fScale - sections[0].fScale;
      Precision maxVelocitySqr = 0., polygonSize = 0., slopeRounding = 0.;
      bool resolved = std::isfinite(shift.z()) && std::isfinite(deltaScale) &&
                      fTslRuntimeHelper.fNFacets == 4 * size_t(nvertices) - 4;
      for (int i = 0; i < nvertices; ++i) {
        const Precision vx          = (shift.x() + deltaScale * vertices[i].x) / shift.z();
        const Precision vy          = (shift.y() + deltaScale * vertices[i].y) / shift.z();
        const Precision velocitySqr = vx * vx + vy * vy;
        resolved &= std::isfinite(velocitySqr);
        maxVelocitySqr = Max(maxVelocitySqr, velocitySqr);
        polygonSize    = Max(polygonSize, Max(Abs(vertices[i].x), Abs(vertices[i].y)));
      }
      // Reserve seven binary guard bits for accumulated roundoff in vertex
      // construction, section interpolation and finite-edge projection. The
      // factor 128 is an engineering allowance, not a tight error bound; it
      // rejects poorly resolved edges and widens the tessellated fallback band
      // without changing the geometric surface tolerance.
      const Precision projectionRoundoff = 128. * kEpsilonT<Precision>;
      for (int i = 0; i < nvertices; ++i) {
        const int j        = (i + 1) % nvertices;
        const Precision dx = vertices[j].x - vertices[i].x, dy = vertices[j].y - vertices[i].y;
        const Precision lengthSqr = dx * dx + dy * dy;
        const Precision edgeError = projectionRoundoff * polygonSize;
        resolved &= std::isfinite(lengthSqr) && std::isfinite(1. / lengthSqr) && lengthSqr > edgeError * edgeError;
        // Contains stores slopes with NonZero(dy); cover its horizontal crossing
        // displacement as well as ordinary arithmetic roundoff.
        const Precision slopeError = dy == 0. ? 0. : Abs(dx) * Abs(NonZero(dy) / dy - 1.);
        resolved &= std::isfinite(slopeError);
        slopeRounding = Max(slopeRounding, slopeError);
      }
      // Include pre-cancellation coordinates: a large polygon and opposite section
      // offset can produce small facets while projection still loses large-coordinate bits.
      const Precision coordinateSize =
          Max(Precision(1.), polygonSize * Max(sections[0].fScale, sections[1].fScale) +
                                 Max(sections[0].fOrigin.Abs().Max(), sections[1].fOrigin.Abs().Max()));
      const Precision rounding = projectionRoundoff * coordinateSize;
      const Precision projectedBand =
          (kTolerance * Sqrt(1. + maxVelocitySqr) + rounding * (1. + Sqrt(maxVelocitySqr))) /
              Min(sections[0].fScale, sections[1].fScale) +
          slopeRounding;
      if (resolved && std::isfinite(projectedBand * projectedBand) && projectedBand > 0.) {
        fProjectionSafetySqr  = projectedBand * projectedBand;
        fProjectionZTolerance = kTolerance + rounding;
      }
    }
    fInitialized = true;
  }

  /** @brief Construct facets based on vertices and sections */
  void CreateTessellated(ExtrudedStore &store, size_t nvertices, XtruVertex2 const *vertices, size_t nsections,
                         XtruSection const *sections)
  {
    TessellatedStruct<3, Precision> tsl_builder_struct;

    // Store sections
    store.fSections.assign(sections, sections + nsections);
    fSections = make_span(store.fSections);

    // Create the polygon
    Precision *vx = new Precision[nvertices];
    Precision *vy = new Precision[nvertices];
    for (size_t i = 0; i < nvertices; ++i) {
      vx[i] = vertices[i].x;
      vy[i] = vertices[i].y;
    }
    fPolygon.Init(store.fPolygon, nvertices, vx, vy);
    fUseTslSections &= fPolygon.IsConvex();
    if (fUseTslSections) {
      // Create tessellated sections
      store.fTslSectionOwners.reserve(nsections - 1);
      for (size_t i = 0; i < nsections - 1; ++i) {
        store.fTslSectionOwners.push_back(std::make_unique<TessellatedSection<Precision>>(
            nvertices, sections[i].fOrigin.z(), sections[i + 1].fOrigin.z()));
        store.fTslSections.push_back(store.fTslSectionOwners.back().get());
      }
      fTslSections = make_span(store.fTslSections);
    }
    std::vector<FacetInd> facets;
    facets.reserve(nvertices);
    // TRIANGULATE POLYGON
    TriangulatePolygon(facets);
    // We have all index facets, create now the real facets
    // Bottom (normals pointing down)
    for (size_t i = 0; i < facets.size(); ++i) {
      size_t i1 = facets[i].ind1;
      size_t i2 = facets[i].ind2;
      size_t i3 = facets[i].ind3;
      tsl_builder_struct.AddTriangularFacet(VertexToSection(i1, 0), VertexToSection(i2, 0), VertexToSection(i3, 0));
    }
    const size_t firstLateralFacet = tsl_builder_struct.fFacets.size();
    // Sections
    for (size_t isect = 0; isect < nsections - 1; ++isect) {
      for (size_t i = 0; i < (size_t)nvertices; ++i) {
        size_t j = (i + 1) % nvertices;
        // Quadrilateral isect:(j, i)  isect+1: (i, j)
        tsl_builder_struct.AddQuadrilateralFacet(VertexToSection(j, isect), VertexToSection(i, isect),
                                                 VertexToSection(i, isect + 1), VertexToSection(j, isect + 1));
        if (fUseTslSections)
          fTslSections[isect]->AddQuadrilateralFacet(VertexToSection(j, isect), VertexToSection(i, isect),
                                                     VertexToSection(i, isect + 1), VertexToSection(j, isect + 1));
      }
    }
    // Top (normals pointing up)
    for (size_t i = 0; i < facets.size(); ++i) {
      size_t i1 = facets[i].ind1;
      size_t i2 = facets[i].ind2;
      size_t i3 = facets[i].ind3;
      tsl_builder_struct.AddTriangularFacet(VertexToSection(i1, nsections - 1), VertexToSection(i3, nsections - 1),
                                            VertexToSection(i2, nsections - 1));
    }
    // Now close the tessellated structure
    tsl_builder_struct.Close();
    store.fTslHelper.FillFrom(tsl_builder_struct);
    fTslHelper.fVertices = make_span(store.fTslHelper.fVertices);
    fTslHelper.fFacets   = make_span(store.fTslHelper.fFacets);
    fTslRuntimeHelper.InitFrom(tsl_builder_struct, !fIsSxtru);
    // General Extruded navigation stores its conservative support classification in
    // the Tessellated per-triangle array. Simple extrusions already cache the
    // same information by side in PolygonalShell.
    if (!fIsSxtru) CacheExitFacetSupport(firstLateralFacet);
#ifndef VECCORE_CUDA_DEVICE_COMPILATION
    if (getenv("NOTSLSECTIONS")) {
      // convenience mode to compare tsl sections against pure tessellated
      fUseTslSections = false;
    }
#endif
  }

  /** @brief Get the number of sections */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  size_t GetNSections() const { return fSections.size(); }

  /** @brief Get the number of planes */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  size_t GetNSegments() const { return (fSections.size() - 1); }

  /** @brief Get section i */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  XtruSection GetSection(int i) const { return fSections[i]; }

  /** @brief Get the number of vertices */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  size_t GetNVertices() const { return fPolygon.GetNVertices(); }

  ExtrudedMeshHelper GetMeshHelper() const { return ExtrudedMeshHelper(*this); }

  /** @brief Get the polygon vertex i */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  void GetVertex(int i, Precision &x, Precision &y) const
  {
    x = fPolygon.GetVertices().x()[i];
    y = fPolygon.GetVertices().y()[i];
  }

  /** Return true if i is on the line through i1, i2 */
  VECGEOM_FORCE_INLINE
  bool IsSameLine(size_t i, size_t i1, size_t i2) const
  {
    return PlanarPolygonUtilities::IsSameLine(fPolygon, i, i1, i2);
  }

  /** @brief Return true if point i is on the line through i1, i2 and lies between i1 and i2 */
  VECGEOM_FORCE_INLINE
  bool IsSameLineSegment(size_t i, size_t i1, size_t i2) const
  {
    return PlanarPolygonUtilities::IsSameLineSegment(fPolygon, i, i1, i2);
  }

  /** @brief Return true if i and j are on the same side of the line through i1, i2 */
  VECGEOM_FORCE_INLINE
  bool IsSameSide(size_t i, size_t j, size_t i1, size_t i2) const
  {
    return PlanarPolygonUtilities::IsSameSide(fPolygon, i, j, i1, i2);
  }

  /** Return true if i is inside of triangle (i1, i2, i3) or on its edges, else returns false */
  VECGEOM_FORCE_INLINE
  bool IsPointInside(size_t i1, size_t i2, size_t i3, size_t i) const
  {
    return PlanarPolygonUtilities::IsPointInsideTriangle(fPolygon, i1, i2, i3, i);
  }

  /** @brief Check if the polygon segments (i0, i1) and (i1, i2) make a convex side */
  VECGEOM_FORCE_INLINE
  bool IsConvexSide(size_t i0, size_t i1, size_t i2) const
  {
    return PlanarPolygonUtilities::IsConvexCorner(fPolygon, i0, i1, i2);
  }

  /** @brief Returns convexity of polygon */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  bool IsConvexPolygon() const { return fPolygon.IsConvex(); }

  /** @brief Returns the coordinates for a given vertex index at a given section */
  VECCORE_ATT_HOST_DEVICE
  VECGEOM_FORCE_INLINE
  Vector3D<Precision> VertexToSection(size_t ivert, size_t isect) const
  {
    const Precision *x = fPolygon.GetVertices().x();
    const Precision *y = fPolygon.GetVertices().y();
    Vector3D<Precision> vert(fSections[isect].fOrigin[0] + fSections[isect].fScale * x[ivert],
                             fSections[isect].fOrigin[1] + fSections[isect].fScale * y[ivert],
                             fSections[isect].fOrigin[2]);
    return vert;
  }
};

static_assert(std::is_trivially_copyable<ExtrudedStruct>::value, "ExtrudedStruct must stay a trivially copyable view");
static_assert(std::is_trivially_copyable<TessellatedRuntimeStruct<Precision>>::value,
              "TessellatedRuntimeStruct must stay a trivially copyable view");

inline size_t ExtrudedStruct::ExtrudedMeshHelper::MeshVertexIndex(size_t ivert, size_t isect) const
{
  return isect * fXtru.GetNVertices() + ivert;
}

inline ExtrudedStruct::ExtrudedMeshHelper::ExtrudedMeshHelper(ExtrudedStruct const &xtru) : fXtru(xtru)
{
  const size_t nvertices = fXtru.GetNVertices();
  // Rebuild only the 2D cap triangulation; 3D vertices are redirected through VertexToSection().
  std::vector<FacetInd> capFacets;
  capFacets.reserve(nvertices);
  fXtru.TriangulatePolygon(capFacets);
  fCapFacets.reserve(capFacets.size());
  for (size_t i = 0; i < capFacets.size(); ++i)
    fCapFacets.push_back(capFacets[i]);
}

inline size_t ExtrudedStruct::ExtrudedMeshHelper::GetNvertices() const
{
  return fXtru.GetNVertices() * fXtru.GetNSections();
}

inline Vector3D<Precision> ExtrudedStruct::ExtrudedMeshHelper::GetVertex(size_t index) const
{
  const size_t nvertices = fXtru.GetNVertices();
  return fXtru.VertexToSection(index % nvertices, index / nvertices);
}

inline size_t ExtrudedStruct::ExtrudedMeshHelper::GetNfacets() const
{
  const size_t nsideFacets = 2 * fXtru.GetNVertices() * (fXtru.GetNSections() - 1);
  return 2 * fCapFacets.size() + nsideFacets;
}

inline void ExtrudedStruct::ExtrudedMeshHelper::GetFacetVertices(size_t ifacet, size_t (&indices)[3]) const
{
  const size_t nvertices     = fXtru.GetNVertices();
  const size_t nsections     = fXtru.GetNSections();
  const size_t ncapFacets    = fCapFacets.size();
  const size_t nsideFacets   = 2 * nvertices * (nsections - 1);
  const size_t firstTopFacet = ncapFacets + nsideFacets;

  if (ifacet < ncapFacets) {
    const auto &facet = fCapFacets[ifacet];
    indices[0]        = MeshVertexIndex(facet.ind1, 0);
    indices[1]        = MeshVertexIndex(facet.ind2, 0);
    indices[2]        = MeshVertexIndex(facet.ind3, 0);
    return;
  }

  if (ifacet < firstTopFacet) {
    // Match the side-face split used by the navigation tessellation: (j,i,i+1) and (j,i+1,j+1).
    const size_t sideFacet = ifacet - ncapFacets;
    const size_t isect     = sideFacet / (2 * nvertices);
    const size_t rem       = sideFacet % (2 * nvertices);
    const size_t i         = rem / 2;
    const size_t j         = (i + 1) % nvertices;
    const bool secondTri   = (rem % 2) != 0;

    indices[0] = MeshVertexIndex(j, isect);
    indices[1] = secondTri ? MeshVertexIndex(i, isect + 1) : MeshVertexIndex(i, isect);
    indices[2] = secondTri ? MeshVertexIndex(j, isect + 1) : MeshVertexIndex(i, isect + 1);
    return;
  }

  const auto &facet = fCapFacets[ifacet - firstTopFacet];
  indices[0]        = MeshVertexIndex(facet.ind1, nsections - 1);
  indices[1]        = MeshVertexIndex(facet.ind3, nsections - 1);
  indices[2]        = MeshVertexIndex(facet.ind2, nsections - 1);
}

} // namespace vecgeom

#endif
