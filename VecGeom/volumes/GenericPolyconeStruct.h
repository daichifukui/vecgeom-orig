/// @file GenericPolyconeStruct.h
/// @brief Runtime storage for generic polycones.
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_GENERICPOLYCONESTRUCT_H_
#define VECGEOM_VOLUMES_GENERICPOLYCONESTRUCT_H_
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/base/Span.h"
#include "VecGeom/volumes/CoaxialConesStruct.h"
#include "VecGeom/volumes/GenericPolyconeSection.h"

#include <memory>
#include <type_traits>
#include <vector>
namespace vecgeom {

/// Host-only storage behind a GenericPolyconeStruct view.
template <typename T = double>
struct GenericPolyconeStore {
  std::vector<T> fRStore;
  std::vector<T> fZStore;
  std::vector<GenericPolyconeSection> fSectionsStore;
  std::vector<Precision> fZsStore;
  std::vector<int> fOuterFaceSupportStore;

  std::vector<CoaxialConesStore<Precision>> fCoaxialStores;
  std::vector<std::unique_ptr<CoaxialConesStruct<Precision>>> fCoaxialOwners;
};

/// @brief View of the generic polycone section decomposition.
/// @details The original `(r,z)` contour is split into ordered z sections.
/// Each section views a `CoaxialConesStruct` shifted to its local z center.
/// The public implementation kernels use `fZs` to locate candidate sections
/// and then operate on the corresponding section helper.
template <typename T = double>
struct GenericPolyconeStruct {

  /// Start phi of the polycone.
  T fSPhi;

  /// Total phi opening of the polycone.
  T fDPhi;

  /// Original (r,z) contour
  int fNumRZ{0};
  Span<const T> fR;
  Span<const T> fZ;

  /// Z extent of the reduced contour
  Vector3D<T> fAMin;
  Vector3D<T> fAMax;

  GenericPolyconeStruct()                                         = default;
  GenericPolyconeStruct(GenericPolyconeStruct const &)            = default;
  GenericPolyconeStruct &operator=(GenericPolyconeStruct const &) = default;
  GenericPolyconeStruct(GenericPolyconeStruct &&)                 = default;
  GenericPolyconeStruct &operator=(GenericPolyconeStruct &&)      = default;

  /// @brief Store the original (r,z) contour.
  void SetContour(GenericPolyconeStore<T> &store, int numRZ, Precision const *r, Precision const *z)
  {
    fNumRZ = numRZ;
    store.fRStore.assign(r, r + numRZ);
    store.fZStore.assign(z, z + numRZ);
    fR = make_span(store.fRStore);
    fZ = make_span(store.fZStore);
  }

  /// @brief Fill the section decomposition from reduced contour data.
  /// @details This internal setup function is called by the unplaced volume
  /// constructor after the input `(r,z)` contour has been reduced into coaxial
  /// cone pieces. It allocates one `CoaxialConesStruct` per z section, stores
  /// the section z shift, and caches z-plane positions and volume.
  /// @param store Host storage for the section data.
  /// @param vectOfRmin1Vect Per-section lower inner radii.
  /// @param vectOfRmax1Vect Per-section lower outer radii.
  /// @param vectOfRmin2Vect Per-section upper inner radii.
  /// @param vectOfRmax2Vect Per-section upper outer radii.
  /// @param zS Ordered z-plane coordinates.
  /// @param sPhi Start phi.
  /// @param dPhi Total phi opening.
  void Set(GenericPolyconeStore<T> &store, std::vector<std::vector<Precision>> const &vectOfRmin1Vect,
           std::vector<std::vector<Precision>> const &vectOfRmax1Vect,
           std::vector<std::vector<Precision>> const &vectOfRmin2Vect,
           std::vector<std::vector<Precision>> const &vectOfRmax2Vect, std::vector<Precision> const &zS, Precision sPhi,
           Precision dPhi)
  {
    fSPhi = sPhi;
    fDPhi = dPhi;
    store.fSectionsStore.clear();
    store.fCoaxialOwners.clear();
    store.fCoaxialStores.clear();
    store.fCoaxialStores.resize(vectOfRmin1Vect.size());
    for (unsigned int i = 0; i < vectOfRmin1Vect.size(); i++) {

      // Creating and filling the GenericPolyconeSection
      GenericPolyconeSection section;
      // Precision shift                             = zS[i] + 0.5 * (zS[i + 1] - zS[i]);
      Precision dz    = 0.5 * (zS[i + 1] - zS[i]);
      Precision shift = zS[i] + dz;
      store.fCoaxialOwners.push_back(std::make_unique<CoaxialConesStruct<Precision>>(
          store.fCoaxialStores[i], vectOfRmin1Vect[i], vectOfRmax1Vect[i], vectOfRmin2Vect[i], vectOfRmax2Vect[i], dz,
          fSPhi, fDPhi));
      CoaxialConesStruct<Precision> *coaxialCones = store.fCoaxialOwners.back().get();
      fCubicVolume += coaxialCones->Capacity();
      section.fShift        = shift;
      section.fCoaxialCones = coaxialCones;

      // Inserting the section just created above
      store.fSectionsStore.push_back(section);
    }
    fSections      = make_span(store.fSectionsStore);
    store.fZsStore = zS;
    fZs            = make_span(store.fZsStore);
    fCubicVolume   = Capacity();
  }

  /// @brief Cache which section-cone outer faces support the complete RZ contour.
  /// @details A supporting RZ line remains a supporting plane after revolution.
  /// The per-cone result lets exit queries validate the selected outer face in
  /// constant time without rescanning the arbitrary input contour.
  /// @param store Host storage for the support flags.
  /// @param contourR Original radial contour coordinates.
  /// @param contourZ Original z contour coordinates.
  void SetOuterFaceSupport(GenericPolyconeStore<T> &store, Span<const Precision> contourR,
                           Span<const Precision> contourZ)
  {
    VECGEOM_ASSERT(contourR.size() == contourZ.size());
    store.fOuterFaceSupportStore.clear();
    std::vector<size_t> first(store.fSectionsStore.size() + 1, 0);
    for (size_t sectionIndex = 0; sectionIndex < store.fSectionsStore.size(); ++sectionIndex) {
      GenericPolyconeSection const &section = store.fSectionsStore[sectionIndex];
      first[sectionIndex]                   = store.fOuterFaceSupportStore.size();
      for (auto const *cone : section.fCoaxialCones->fConeStructVector) {
        const Precision startR    = cone->fRmax1;
        const Precision startZ    = section.fShift - cone->fDz;
        const Precision endR      = cone->fRmax2;
        const Precision endZ      = section.fShift + cone->fDz;
        const Precision normalR   = endZ - startZ;
        const Precision normalZ   = startR - endR;
        const Precision tolerance = kTolerance * Sqrt(normalR * normalR + normalZ * normalZ);

        bool supports = tolerance > 0.;
        for (size_t pointIndex = 0; supports && pointIndex < contourR.size(); ++pointIndex) {
          supports = normalR * (contourR[pointIndex] - startR) + normalZ * (contourZ[pointIndex] - startZ) <= tolerance;
        }
        store.fOuterFaceSupportStore.push_back(static_cast<int>(supports));
      }
    }
    // Views are taken once the storage no longer grows
    first.back() = store.fOuterFaceSupportStore.size();
    Span<const int> const all(store.fOuterFaceSupportStore.data(), store.fOuterFaceSupportStore.size());
    for (size_t sectionIndex = 0; sectionIndex < store.fSectionsStore.size(); ++sectionIndex)
      store.fSectionsStore[sectionIndex].fOuterFaceSupports =
          all.subspan(first[sectionIndex], first[sectionIndex + 1] - first[sectionIndex]);
  }

  /// Ordered z sections of the generic polycone.
  Span<const GenericPolyconeSection> fSections;

  /// Cached z-plane coordinates delimiting `fSections`.
  Span<const Precision> fZs;

  /// Cached surface area.
  T fSurfaceArea;

  /// Cached volume.
  T fCubicVolume;

  /// Members a device image rewrites (see DeviceImage)
  template <class V>
  void Visit(V &v) const
  {
    v(fR);
    v(fZ);
    v(fSections);
    v(fZs);
  }

  // Some Helper function to calculate SurfaceArea
#if (0)
  Precision ConicalSurfaceArea()
  {
    Precision conicalSurfaceArea = 0.;
    for (unsigned int i = 0; i < fSections.size(); i++) {
      conicalSurfaceArea += fSections[i].fCoaxialCones->ConicalSurfaceArea();
    }
    return conicalSurfaceArea;
  }

  Precision SurfaceAreaOfZPlanes()
  {
    Precision surfaceAreaOfZPlanes = 0.;
    if (fSections.size() == 1) {
      return fSections[0].fCoaxialCones->SurfaceAreaOfZPlanes();
    } else if (fSections.size() > 1) {
      CoaxialConesStruct<Precision> *firstSectionCones = fSections[0].fCoaxialCones;
      CoaxialConesStruct<Precision> *lastSectionCones  = fSections[fSections.size() - 1].fCoaxialCones;
      return (firstSectionCones->TotalSurfaceAreaOfLowerZPlanes() + lastSectionCones->TotalSurfaceAreaOfUpperZPlanes());
    }
    /*for(unsigned int i = 0 ; i < fSections.size() ; i++){
      CoaxialConesStruct<Precision> *CoaxialCones = fSections[i].fCoaxialCones;
    }*/
  }
#endif
  /*
    Precision Capacity(){
        Precision volume = 0.;
        for(unsigned int i = 0 ; i < fCoaxialConesStructVector.size() ; i++)
          volume += fCoaxialConesStructVector[i].Capacity();
        return volume;
      }
  */

  /*
    void Print(){
      std::cerr << "TotalNum Of Sections : " << fCoaxialConesStructVector.size() << std::endl;
      for(int i = 0 ; i < fCoaxialConesStructVector.size() ; i++){
        fCoaxialConesStructVector[i].Print();
      }
    }
  */
  /// @brief Compute the volume from all section helpers.
  /// @return Sum of section capacities.
  VECCORE_ATT_HOST_DEVICE
  Precision Capacity()
  {
    Precision volume = 0.;
    for (unsigned int i = 0; i < fSections.size(); i++)
      volume += fSections[i].fCoaxialCones->Capacity();
    return volume;
  }
#if (0)
  Precision SurfaceArea()
  {
    // Precision surfArea = 0.;
    // TODO : Logic to calculate the Surface Area

    return (ConicalSurfaceArea() + SurfaceAreaOfZPlanes());
  }
#endif
  /// @brief Locate the section containing a z coordinate.
  /// @details The return convention is `-1` for points below the first z plane
  /// and `-2` for points above the last z plane. Values on section boundaries
  /// are assigned to the first section whose interval contains the coordinate.
  /// @param zposition Polycone-local z coordinate.
  /// @return Section index, `-1` below the polycone, or `-2` above it.
  VECCORE_ATT_HOST_DEVICE
  int GetSectionIndex(Precision zposition) const
  {
    // TODO: consider binary search
    // TODO: consider making these comparisons tolerant in case we need it
    if (zposition < fZs[0]) return -1;
    for (unsigned int i = 0; i < fZs.size() - 1; ++i) {
      if (zposition >= fZs[i] && zposition <= fZs[i + 1]) return i;
    }
    return -2;
  }

  /// @brief Get the number of z sections.
  /// @return Number of section helpers.
  VECCORE_ATT_HOST_DEVICE
  int GetNSections() const { return fSections.size(); }

  /// @brief Get the section containing a z coordinate.
  /// @param zposition Polycone-local z coordinate.
  /// @return Section containing `zposition`.
  VECCORE_ATT_HOST_DEVICE
  GenericPolyconeSection const &GetSection(Precision zposition) const
  {
    // TODO: consider binary search
    int i = GetSectionIndex(zposition);
    return fSections[i];
  }

  /// @brief Get a section by index.
  /// @param index Section index.
  /// @return Section at `index`.
  VECCORE_ATT_HOST_DEVICE
  GenericPolyconeSection const &GetSection(int index) const { return fSections[index]; }

  /// @brief Get a cached z-plane coordinate.
  /// @param index Z-plane index in `[0, GetNSections()]`.
  /// @return Z coordinate of the requested plane.
  VECCORE_ATT_HOST_DEVICE
  Precision GetZAtPlane(unsigned int index) const
  {
    VECGEOM_ASSERT(index <= fSections.size());
    return fZs[index];
  }
};

static_assert(std::is_trivially_copyable<GenericPolyconeStruct<Precision>>::value,
              "GenericPolyconeStruct must stay a trivially copyable view");

} // namespace vecgeom

#endif
