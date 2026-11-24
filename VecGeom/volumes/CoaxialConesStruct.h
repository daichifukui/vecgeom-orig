/// @file CoaxialConesStruct.h
/// @author Raman Sehgal (raman.sehgal@cern.ch)

#ifndef VECGEOM_VOLUMES_COAXIALCONESSTRUCT_H_
#define VECGEOM_VOLUMES_COAXIALCONESSTRUCT_H_
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/base/Span.h"
#include "VecGeom/volumes/ConeStruct.h"

#include <vector>

namespace vecgeom {

template <typename T = double>
struct CoaxialConesStruct {

  // CoaxialCone parameters
  unsigned int fNumOfCones;
  T fDz;
  T fSPhi;
  T fDPhi;
  // Construction parameters, host only
  std::vector<T> fRmin1Vect;
  std::vector<T> fRmax1Vect;
  std::vector<T> fRmin2Vect;
  std::vector<T> fRmax2Vect;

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
    v.HostOnly(fRmin1Vect);
    v.HostOnly(fRmax1Vect);
    v.HostOnly(fRmin2Vect);
    v.HostOnly(fRmax2Vect);
    v.Owned(fConeStructVector);
    v.HostOnly(fConeStore);
  }

  CoaxialConesStruct()                                      = default;
  CoaxialConesStruct(CoaxialConesStruct const &)            = delete;
  CoaxialConesStruct &operator=(CoaxialConesStruct const &) = delete;
  CoaxialConesStruct(CoaxialConesStruct &&)                 = default;
  CoaxialConesStruct &operator=(CoaxialConesStruct &&)      = default;

  CoaxialConesStruct(unsigned int numOfCones, T *rmin1Vect, T *rmax1Vect, T *rmin2Vect, T *rmax2Vect, T dz, T sphi,
                     T dphi)
      : fNumOfCones(numOfCones), fDz(dz), fSPhi(sphi), fDPhi(dphi)
  {

    for (unsigned int i = 0; i < fNumOfCones; i++) {
      fRmin1Vect.push_back(rmin1Vect[i]);
      fRmax1Vect.push_back(rmax1Vect[i]);
      fRmin2Vect.push_back(rmin2Vect[i]);
      fRmax2Vect.push_back(rmax2Vect[i]);
    }
    MakeCones();
  }

  CoaxialConesStruct(std::vector<Precision> rmin1Vect, std::vector<Precision> rmax1Vect,
                     std::vector<Precision> rmin2Vect, std::vector<Precision> rmax2Vect, T dz, T sphi, T dphi)
      : fNumOfCones(rmin1Vect.size()), fDz(dz), fSPhi(sphi), fDPhi(dphi), fRmin1Vect(std::move(rmin1Vect)),
        fRmax1Vect(std::move(rmax1Vect)), fRmin2Vect(std::move(rmin2Vect)), fRmax2Vect(std::move(rmax2Vect))
  {
    MakeCones();
  }

  /// Build one cone per set of radii and point the span at them
  void MakeCones()
  {
    for (unsigned int i = 0; i < fNumOfCones; i++) {
      fConeStore.push_back(
          new ConeStruct<T>(fRmin1Vect[i], fRmax1Vect[i], fRmin2Vect[i], fRmax2Vect[i], fDz, fSPhi, fDPhi));
      if (i == 0) {
        fMinR = fRmin1Vect[i] < fRmin2Vect[i] ? fRmin1Vect[i] : fRmin2Vect[i];
      }

      if (i == fNumOfCones - 1) {
        fMaxR = fRmax1Vect[i] > fRmax2Vect[i] ? fRmax1Vect[i] : fRmax2Vect[i];
      }
    }
    fConeStructVector = make_span(fConeStore);
  }

  // Cones: a view of fConeStore on the host, of the image copies on the device
  Span<ConeStruct<T> *> fConeStructVector;
  std::vector<ConeStruct<T> *> fConeStore;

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

} // namespace vecgeom

#endif
