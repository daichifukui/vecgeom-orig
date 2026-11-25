/// @file CoaxialConesStruct.h
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_COAXIALCONESSTRUCT_H_
#define VECGEOM_VOLUMES_COAXIALCONESSTRUCT_H_
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/base/Span.h"
#include "VecGeom/volumes/ConeStruct.h"

#include <memory>
#include <type_traits>
#include <vector>

namespace vecgeom {

/// Host-only storage behind a CoaxialConesStruct view.
template <typename T = double>
struct CoaxialConesStore {
  // Construction parameters, host only
  std::vector<T> fRmin1Vect;
  std::vector<T> fRmax1Vect;
  std::vector<T> fRmin2Vect;
  std::vector<T> fRmax2Vect;

  std::vector<std::unique_ptr<ConeStruct<T>>> fConeOwners;
  std::vector<ConeStruct<T> *> fConeStore;
};

template <typename T = double>
struct CoaxialConesStruct {

  // CoaxialCone parameters
  unsigned int fNumOfCones;
  T fDz;
  T fSPhi;
  T fDPhi;
  /*
  ** A function to Print the sequence of Coaxial cones,
  ** Useful for debugging the Coaxial cones
  */
  void Print() const
  {

    for (unsigned int i = 0; i < fConeStructVector.size(); i++) {
      std::cerr << std::endl << "====== Index of cone struct : " << i << " ======" << std::endl;
      fConeStructVector[i]->Print();
      std::cerr << std::endl;
    }
  }

  /// Members a device image rewrites (see DeviceImage); the cone structs are owned
  template <class V>
  void Visit(V &v) const
  {
    v.Owned(fConeStructVector);
  }

  CoaxialConesStruct()                                      = default;
  CoaxialConesStruct(CoaxialConesStruct const &)            = default;
  CoaxialConesStruct &operator=(CoaxialConesStruct const &) = default;
  CoaxialConesStruct(CoaxialConesStruct &&)                 = default;
  CoaxialConesStruct &operator=(CoaxialConesStruct &&)      = default;

  CoaxialConesStruct(CoaxialConesStore<T> &store, unsigned int numOfCones, T *rmin1Vect, T *rmax1Vect, T *rmin2Vect,
                     T *rmax2Vect, T dz, T sphi, T dphi)
      : fNumOfCones(numOfCones), fDz(dz), fSPhi(sphi), fDPhi(dphi)
  {

    for (unsigned int i = 0; i < fNumOfCones; i++) {
      store.fRmin1Vect.push_back(rmin1Vect[i]);
      store.fRmax1Vect.push_back(rmax1Vect[i]);
      store.fRmin2Vect.push_back(rmin2Vect[i]);
      store.fRmax2Vect.push_back(rmax2Vect[i]);
    }
    MakeCones(store);
  }

  CoaxialConesStruct(CoaxialConesStore<T> &store, std::vector<Precision> rmin1Vect, std::vector<Precision> rmax1Vect,
                     std::vector<Precision> rmin2Vect, std::vector<Precision> rmax2Vect, T dz, T sphi, T dphi)
      : fNumOfCones(rmin1Vect.size()), fDz(dz), fSPhi(sphi), fDPhi(dphi)
  {
    store.fRmin1Vect = std::move(rmin1Vect);
    store.fRmax1Vect = std::move(rmax1Vect);
    store.fRmin2Vect = std::move(rmin2Vect);
    store.fRmax2Vect = std::move(rmax2Vect);
    MakeCones(store);
  }

  /// Build one cone per set of radii and point the span at them
  void MakeCones(CoaxialConesStore<T> &store)
  {
    for (unsigned int i = 0; i < fNumOfCones; i++) {
      store.fConeOwners.push_back(std::make_unique<ConeStruct<T>>(
          store.fRmin1Vect[i], store.fRmax1Vect[i], store.fRmin2Vect[i], store.fRmax2Vect[i], fDz, fSPhi, fDPhi));
      store.fConeStore.push_back(store.fConeOwners.back().get());
      if (i == 0) {
        fMinR = store.fRmin1Vect[i] < store.fRmin2Vect[i] ? store.fRmin1Vect[i] : store.fRmin2Vect[i];
      }

      if (i == fNumOfCones - 1) {
        fMaxR = store.fRmax1Vect[i] > store.fRmax2Vect[i] ? store.fRmax1Vect[i] : store.fRmax2Vect[i];
      }
    }
    fConeStructVector = make_span(store.fConeStore);
  }

  // Cones: a view of store.fConeStore on the host, of the image copies on the device
  Span<ConeStruct<T> *> fConeStructVector;

  T fSurfaceArea; // area of the surface
  T fCubicVolume; // volume
  T fMaxR;
  T fMinR;

  // Precalculated cached values
  VECCORE_ATT_HOST_DEVICE
  Precision Capacity()
  {
    Precision volume = 0.;
    for (unsigned int i = 0; i < fConeStructVector.size(); i++) {
      volume += fConeStructVector[i]->Capacity();
    }
    return volume;
  }

  VECCORE_ATT_HOST_DEVICE
  Precision ConicalSurfaceArea()
  {
    Precision conicalSurfaceArea = 0.;
    Precision mmin, mmax, dmin, dmax;

    for (unsigned int i = 0; i < fConeStructVector.size(); i++) {

      mmin = (fConeStructVector[i]->fRmin1 + fConeStructVector[i]->fRmin2) * 0.5;
      mmax = (fConeStructVector[i]->fRmax1 + fConeStructVector[i]->fRmax2) * 0.5;
      dmin = (fConeStructVector[i]->fRmin2 - fConeStructVector[i]->fRmin1);
      dmax = (fConeStructVector[i]->fRmax2 - fConeStructVector[i]->fRmax1);

      conicalSurfaceArea += fConeStructVector[i]->fDPhi *
                            (mmin * Sqrt(dmin * dmin + 4 * fConeStructVector[i]->fDz * fConeStructVector[i]->fDz) +
                             mmax * Sqrt(dmax * dmax + 4 * fConeStructVector[i]->fDz * fConeStructVector[i]->fDz));
    }
    return conicalSurfaceArea;
  }

  VECCORE_ATT_HOST_DEVICE
  Precision SurfaceAreaLowerZPlanes(int index)
  {
    return fConeStructVector[index]->fDPhi * 0.5 *
           (fConeStructVector[index]->fRmax1 * fConeStructVector[index]->fRmax1 -
            fConeStructVector[index]->fRmin1 * fConeStructVector[index]->fRmin1);
  }

  VECCORE_ATT_HOST_DEVICE
  Precision SurfaceAreaUpperZPlanes(int index)
  {
    return fConeStructVector[index]->fDPhi * 0.5 *
           (fConeStructVector[index]->fRmax2 * fConeStructVector[index]->fRmax2 -
            fConeStructVector[index]->fRmin2 * fConeStructVector[index]->fRmin2);
  }

  VECCORE_ATT_HOST_DEVICE
  Precision SurfaceAreaOfZPlanes()
  {
    Precision surfaceAreaOfZPlanes = 0.;
    for (unsigned int i = 0; i < fConeStructVector.size(); i++) {
      surfaceAreaOfZPlanes = SurfaceAreaLowerZPlanes(i) + SurfaceAreaUpperZPlanes(i);
    }
    return surfaceAreaOfZPlanes;
  }

  VECCORE_ATT_HOST_DEVICE
  Precision SurfaceArea() { return (ConicalSurfaceArea() + SurfaceAreaOfZPlanes()); }

  VECCORE_ATT_HOST_DEVICE
  bool Normal(Vector3D<Precision> const &p, Vector3D<Precision> &norm) const
  {

    norm.Set(0.);
    bool valid = false;
    for (unsigned int i = 0; i < fConeStructVector.size(); i++) {
      bool validNormal = false;
      Vector3D<Precision> normal(0., 0., 0.);
      validNormal = fConeStructVector[i]->Normal(p, normal);
      if (validNormal) {
        norm += normal;
      }
      valid |= validNormal;
    }
    if (valid) {
      // A single cone already returns a unit normal when it is nonzero.
      // Retain normalization for sums and degenerate zero/NaN axis normals.
      if (fConeStructVector.size() != 1 || !(norm.Mag2() > 0.)) norm.Normalize();
    } else {
      norm.Set(0., 0., 1.);
    }
    return valid;
  }
};

static_assert(std::is_trivially_copyable<CoaxialConesStruct<Precision>>::value,
              "CoaxialConesStruct must stay a trivially copyable view");

} // namespace vecgeom

#endif
