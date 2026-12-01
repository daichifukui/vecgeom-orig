/*
 * ReducedPolycone.h
 *
 *  Created on: Sep 20, 2018
 *      Author: rasehgal
 */

#ifndef VOLUMES_REDUCEDPOLYCONE_H_
#define VOLUMES_REDUCEDPOLYCONE_H_

#include "VecGeom/base/Vector2D.h"
#include <vector>
#include <iostream>
#include "VecGeom/volumes/CoaxialCones.h"

namespace vecgeom {

// A Container to store index and distance
struct IndexStruct {
  unsigned int index{0};
  double distance{0.};

  IndexStruct() = default;
  IndexStruct(unsigned int ind, double dist) : index(ind), distance(dist) {}
};

// Just a Container for 2D Line
struct Line2D {
  Vector2D<Precision> p1;
  Vector2D<Precision> p2;

  Line2D() {}

  ~Line2D() {}

  Line2D(Vector2D<Precision> p1v, Vector2D<Precision> p2v)
  {
    p1 = p1v;
    p2 = p2v;
  }
#ifndef VECCORE_CUDA
  void Print()
  {
    std::cerr << p1 << " : ";
    std::cerr << p2 << std::endl;
  }
#endif
  Line2D(Precision rmax, Precision zval)
  {
    p1 = Vector2D<Precision>(0, zval);
    p2 = Vector2D<Precision>(rmax, zval);
  }
  Precision GetHorizontalDistance(double yVal)
  {
    if (p1.x() == p2.x()) {
      return p1.x();
    } else {
      return p1.x() + ((p2.x() - p1.x()) / (p2.y() - p1.y())) * (yVal - p1.y());
    }
  }
};

// Just a container for a Section
struct Section {
  Precision rMin1;
  Precision rMax1;
  Precision rMin2;
  Precision rMax2;
  Precision z1;
  Precision z2;

  Section() {}

  ~Section() {}

  Section(Precision rmin1, Precision rmax1, Precision Z1, Precision rmin2, Precision rmax2, Precision Z2)
      : rMin1(rmin1), rMax1(rmax1), rMin2(rmin2), rMax2(rmax2), z1(Z1), z2(Z2)
  {
  }
#ifndef VECCORE_CUDA
  void Print()
  {

    std::cerr << "Rmin1 : " << rMin1 << " :: Rmax1 : " << rMax1 << " :: Z1 : " << z1 << std::endl
              << "Rmin2 : " << rMin2 << " :: Rmax2 : " << rMax2 << " :: Z2 : " << z2 << std::endl;
  }
#endif
};

// struct ConeParam;

class ReducedPolycone {
  std::vector<Vector2D<Precision>> fRZVect;
  Precision fRMax;
  // For SimplePolycone
  std::vector<Section> fSectionVect;

  // For GenericPolycone
  // std::vector<Section> fCoaxialCones;
  std::vector<std::vector<Section>> fCoaxialConesSectionVect;

public:
  ReducedPolycone(std::vector<Vector2D<Precision>> const &rzVect);
  ~ReducedPolycone();
  void SetRZ(std::vector<Vector2D<Precision>> const &rzVect);
  void SetRMax();
  void ConvertToUniqueVector(std::vector<Precision> &vect);
  void GetUniqueZVector(std::vector<Precision> &z);
  void GetLineVector(std::vector<Line2D> &lineVect);
  void CalcPoIVectorFor2DPolygon(std::vector<Vector2D<Precision>> &poiVect, std::vector<Precision> const &z);
  bool ContourCheck(std::vector<Precision> const &z);
  bool Contour(std::vector<Precision> const &z);
  bool ContourGeneric(std::vector<Precision> const &z);
  bool PointExist(Vector2D<Precision> const &pt);
  void CreateNewContour();
  void ProcessContour(std::vector<Precision> const &z);
  void ProcessGenericContour(std::vector<Precision> const &z);
  void GetRandZVectorAtDiffZ(std::vector<Vector2D<Precision>> const &poiVect, std::vector<Precision> &dz,
                             std::vector<std::vector<Precision>> &supVect);
  Section CreateSectionFromTwoLines(Line2D const &l1, Line2D const &l2);
  void Swap(Precision &a, Precision &b);
  bool Check();
  bool CheckGeneric();
  bool GetPolyconeParameters(std::vector<Precision> &rmin, std::vector<Precision> &rmax, std::vector<Precision> &z);

  bool GetLineIntersection(Precision p0_x, Precision p0_y, Precision p1_x, Precision p1_y, Precision p2_x,
                           Precision p2_y, Precision p3_x, Precision p3_y, Precision *i_x, Precision *i_y);

  bool GetLineIntersection(Line2D const &l1, Line2D const &l2);

  bool GetLineIntersection(Line2D const &l1, Line2D const &l2, Vector2D<Precision> &poi)
  {
    // Vector2D<Precision>  poi(0.,0.);
    if (l1.p2.x() == l2.p1.x() && l1.p2.y() == l2.p1.y()) {
      poi.x() = l1.p2.x();
      poi.y() = l1.p2.y();
      return true;
    }
    return GetLineIntersection(l1.p1.x(), l1.p1.y(), l1.p2.x(), l1.p2.y(), l2.p1.x(), l2.p1.y(), l2.p2.x(), l2.p2.y(),
                               &poi.x(), &poi.y());
  }

  std::vector<Line2D> FindLinesInASection(unsigned int secIndex);

  std::vector<Line2D> GetVectorOfSortedLinesByHorizontalDistance(unsigned int secIndex);

  /*
    void GetPolyconeParameters(std::vector<std::vector<ConeParam>> &sectionsParamVector, std::vector<Precision> &zS,
                               Vector3D<Precision> &aMin, Vector3D<Precision> &aMax);
  */

  void GetPolyconeParameters(std::vector<std::vector<Precision>> &vectOfRmin1Vect,
                             std::vector<std::vector<Precision>> &vectOfRmax1Vect,
                             std::vector<std::vector<Precision>> &vectOfRmin2Vect,
                             std::vector<std::vector<Precision>> &vectOfRmax2Vect, std::vector<Precision> &zS,
                             Vector3D<Precision> &aMin, Vector3D<Precision> &aMax);
};

} /* namespace vecgeom */

#endif /* VOLUMES_REDUCEDPOLYCONE_H_ */
