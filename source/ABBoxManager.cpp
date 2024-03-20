/*
 * ABBoxManager.cpp
 *
 *  Created on: 24.04.2015
 *      Author: swenzel
 */

#include "VecGeom/management/ABBoxManager.h"
#include "VecGeom/volumes/UnplacedBox.h"

namespace vecgeom {
inline namespace cxx {

/** Splitted Aligned bounding boxes
 *
 *  This function will calculate the "numOfSlices" num of aligned bounding
 *  boxes of "numOfSlices" divisions of Bounding box of Placed Volume
 *
 *  input : 1. *pvol : A pointer to the Placed Volume.
 *  	    2. numOfSlices : that user want
 *
 *  output : lowerc : A STL vector containing the lower extent of the newly
 *  				  calculated "numOfSlices" num of Aligned Bounding boxes
 *
 *           upperc : A STL vector containing the upper extent of the newly
 *  				  calculated "numOfSlices" num of Aligned Bounding boxes
 *
 */
void ABBoxManager::ComputeSplittedABBox(VPlacedVolume const *pvol, std::vector<ABBox_s> &lowerc,
                                        std::vector<ABBox_s> &upperc, int numOfSlices)
{

  // idea: Split the Placed Bounding Box of volume into the numOfSlices.
  //		  Then pass each placed slice to the ComputABBox function,
  //		  Get the coordinates of lower and upper corner of splittedABBox,
  //		  store these coordinates into the vector of coordinates provided
  //		  by the calling function.

  Vector3D<Precision> tmpLower, tmpUpper;
  pvol->GetUnplacedVolume()->Extent(tmpLower, tmpUpper);
  Vector3D<Precision> delta = tmpUpper - tmpLower;
  // chose the largest dimension for splitting
  int dim = 0;                                        // 0 for x, 1 for y,  2 for z //default considering X is largest
  if (delta.y() > delta.x() && delta.y() > delta.z()) // if y is largest
    dim = 1;
  if (delta.z() > delta.x() && delta.z() > delta.y()) // if z is largest
    dim = 2;

  Precision splitDx = 0., splitDy = 0., splitDz = 0.;
  splitDx = delta.x();
  splitDy = delta.y();
  splitDz = delta.z();

  // Only one will execute, considering slicing only in one dimension
  Precision val = 0.;

  if (dim == 0) {
    splitDx = delta.x() / numOfSlices;
    val     = -delta.x() / 2 + splitDx / 2;
  }
  if (dim == 1) {
    splitDy = delta.y() / numOfSlices;
    val     = -delta.y() / 2 + splitDy / 2;
  }
  if (dim == 2) {
    splitDz = delta.z() / numOfSlices;
    val     = -delta.z() / 2 + splitDz / 2;
  }

  // Precision minx, miny, minz, maxx, maxy, maxz;
  Transformation3D const *transf = pvol->GetTransformation();

  // Actual Stuff of slicing
  for (int i = 0; i < numOfSlices; i++) {
    // TODO :  Try to create sliced placed box.
    // Needs to modifiy translation parameters, without touching rotation
    // parameters

    Transformation3D transf2;
    Vector3D<Precision> transVec(0., 0., 0.);
    if (dim == 0) {
      transVec = transf->InverseTransform(Vector3D<Precision>(val, 0., 0.));
      val += splitDx;
    }
    if (dim == 1) {
      transVec = transf->InverseTransform(Vector3D<Precision>(0., val, 0.));
      val += splitDy;
    }
    if (dim == 2) {
      transVec = transf->InverseTransform(Vector3D<Precision>(0., 0., val));
      val += splitDz;
    }

    transf2.SetTranslation(transVec);
    transf2.SetRotation(transf->Rotation()[0], transf->Rotation()[1], transf->Rotation()[2], transf->Rotation()[3],
                        transf->Rotation()[4], transf->Rotation()[5], transf->Rotation()[6], transf->Rotation()[7],
                        transf->Rotation()[8]);
    transf2.SetProperties();

    Vector3D<Precision> lower1(0., 0., 0.), upper1(0., 0., 0.);
    UnplacedBox newBox2(splitDx / 2., splitDy / 2., splitDz / 2.);
    VPlacedVolume const *newBoxPlaced2 = LogicalVolume("", &newBox2).Place(&transf2);
    ABBoxManager::Instance().ComputeABBox(newBoxPlaced2, &lower1, &upper1);
    lowerc.push_back(lower1);
    upperc.push_back(upper1);
  }
}

template<typename Transformation>
void ABBoxManager::TransformBoundingBox(ABBox_s &lower, ABBox_s &upper, Transformation const &transf)
{
  Vector3D<Precision> delta = upper - lower;
  Precision minx, miny, minz, maxx, maxy, maxz;
  minx = kInfLength;
  miny = kInfLength;
  minz = kInfLength;
  maxx = -kInfLength;
  maxy = -kInfLength;
  maxz = -kInfLength;
  for (int x = 0; x <= 1; ++x)
    for (int y = 0; y <= 1; ++y)
      for (int z = 0; z <= 1; ++z) {
        Vector3D<Precision> corner;
        corner.x()                            = lower.x() + x * delta.x();
        corner.y()                            = lower.y() + y * delta.y();
        corner.z()                            = lower.z() + z * delta.z();
        Vector3D<Precision> transformedcorner = transf.InverseTransform(corner);
        minx                                  = std::min(minx, transformedcorner.x());
        miny                                  = std::min(miny, transformedcorner.y());
        minz                                  = std::min(minz, transformedcorner.z());
        maxx                                  = std::max(maxx, transformedcorner.x());
        maxy                                  = std::max(maxy, transformedcorner.y());
        maxz                                  = std::max(maxz, transformedcorner.z());
      }
  lower.Set(minx, miny, minz);
  upper.Set(maxx, maxy, maxz);
}

void ABBoxManager::ComputeABBox(VPlacedVolume const *pvol, ABBox_s *lowerc, ABBox_s *upperc)
{
  // idea: take the 8 corners of the bounding box in the reference frame of pvol
  // transform those corners and keep track of minimum and maximum extent
  // TODO: could make this code shorter with a more complex Vector3D class
  Vector3D<Precision> lower, upper;
  pvol->GetUnplacedVolume()->Extent(lower, upper);

  auto transformation = pvol->GetTransformation();
  TransformBoundingBox<Transformation3D>(lower, upper, *transformation);
  *lowerc = Vector3D<Precision>(lower.x() - 1E-3, lower.y() - 1E-3, lower.z() - 1E-3);
  *upperc = Vector3D<Precision>(upper.x() + 1E-3, upper.y() + 1E-3, upper.z() + 1E-3);

#ifdef CHECK
  // do some tests on this stuff
  delta                              = (*upperc - *lowerc) / 2.;
  Vector3D<Precision> boxtranslation = (*lowerc + *upperc) / 2.;
  UnplacedBox box(delta);
  Transformation3D tr(boxtranslation.x(), boxtranslation.y(), boxtranslation.z());
  VPlacedVolume const *boxplaced = LogicalVolume("", &box).Place(&tr);
  // no point on the surface of the aligned box should be inside the volume
  std::cerr << "lower " << *lowerc;
  std::cerr << "upper " << *upperc;
  int contains = 0;
  for (int i = 0; i < 10000; ++i) {
    Vector3D<Precision> p = box.SamplePointOnSurface() + boxtranslation;
    std::cerr << *lowerc << " " << *upperc << " " << p << "\n";
    if (pvol->Contains(p)) contains++;
  }
  if (contains > 10) {
    Visualizer visualizer;
    visualizer.AddVolume(*pvol, *pvol->GetTransformation());
    visualizer.AddVolume(*boxplaced, tr);
    visualizer.Show();
  }
  std::cerr << "## wrong points " << contains << "\n";
#endif
}

// void ABBoxManager::TransformBoundingBox(ABBox_s &lower, ABBox_s &upper, Transformation3DMP<Precision> const &transf)
// {
//   Vector3D<Precision> delta = upper - lower;
//   Precision minx, miny, minz, maxx, maxy, maxz;
//   minx = kInfLength;
//   miny = kInfLength;
//   minz = kInfLength;
//   maxx = -kInfLength;
//   maxy = -kInfLength;
//   maxz = -kInfLength;
//   for (int x = 0; x <= 1; ++x)
//     for (int y = 0; y <= 1; ++y)
//       for (int z = 0; z <= 1; ++z) {
//         Vector3D<Precision> corner;
//         corner.x()                            = lower.x() + x * delta.x();
//         corner.y()                            = lower.y() + y * delta.y();
//         corner.z()                            = lower.z() + z * delta.z();
//         Vector3D<Precision> transformedcorner = transf.InverseTransform(corner);
//         minx                                  = std::min(minx, transformedcorner.x());
//         miny                                  = std::min(miny, transformedcorner.y());
//         minz                                  = std::min(minz, transformedcorner.z());
//         maxx                                  = std::max(maxx, transformedcorner.x());
//         maxy                                  = std::max(maxy, transformedcorner.y());
//         maxz                                  = std::max(maxz, transformedcorner.z());
//       }
//   lower.Set(minx, miny, minz);
//   upper.Set(maxx, maxy, maxz);
// }

void ABBoxManager::ComputeSurfaceABBox(vgbrep::FramedSurface const &framedSurface,
                                       Transformation3DMP<Precision> const &surfaceTransform,
                                       Transformation3D const &volumeTransform, 
                                       ABBox_s &lowerc, 
                                       ABBox_s &upperc,
                                       vgbrep::SurfData<Precision> const &surfData)
{
  Vector3D<Precision> lower, upper;

  // Get the frame bounding box
  framedSurface.fFrame.Extent3D(lower, upper, surfData);

  // Apply the local transformation
  TransformBoundingBox<Transformation3DMP<Precision>>(lower, upper, surfaceTransform);

  // Apply the transformation with respect to the mother LV
  TransformBoundingBox<Transformation3D>(lower, upper, volumeTransform);

  // lowerc.Set(lower.x() - 1E-3, lower.y() - 1E-3, lower.z() - 1E-3);
  // upperc.Set(upper.x() + 1E-3, upper.y() + 1E-3, upper.z() + 1E-3);

  lowerc.Set(lower.x(), lower.y(), lower.z());
  upperc.Set(upper.x(), upper.y(), upper.z());
}

void ABBoxManager::InitSurfaceABBoxes(LogicalVolume const *lvol, vgbrep::SurfData<Precision> &surfData)
{
  if (fVolToSurfaceABBoxesMap[lvol->id()] != nullptr) {
    // remove old boxes first
    RemoveSurfaceABBoxes(lvol);
  }

  // Get the shell of the root LV
  auto &rootShell = surfData.fShells[lvol->id()];

  // Allocate space for the AABBs (2 corners per surface)
  ABBox_s *boxes                      = new ABBox_s[2 * rootShell.fNsurf + 2 * rootShell.fNVisibleSurfaces];
  fVolToSurfaceABBoxesMap[lvol->id()] = boxes;

  auto const identityTransform = new Transformation3D();

  // Create AABBs for the Exiting surfaces of this volume
  for(int motherSurfIndex=0; motherSurfIndex<rootShell.fNsurf; motherSurfIndex++)
  {
    // Get the surface
    auto const localSurface = surfData.fLocalSurf[rootShell.fSurfaces[motherSurfIndex]];

    // Local transformation of this surface
    auto const &surfaceTransform = surfData.fLocalTrans[localSurface.fTrans];

    ComputeSurfaceABBox(localSurface, surfaceTransform, *identityTransform, boxes[2 * motherSurfIndex],
                          boxes[2 * motherSurfIndex + 1], surfData);
  }

  // Now, iterate again over the daughters, and fill the array of AABBs
  // We need to go over the daughters since we need to know their transformation
  // Also initialize the local visible surfaces list in surfData
  int localSurfIndex = 0;
  for (auto pvol : lvol->GetDaughters()) {
    // Get the shell
    auto shell = surfData.fShells[pvol->GetLogicalVolume()->id()];
    // Iterate over the local surfaces in this shell
    for (int i = 0; i < shell.fNsurf; i++) {
      auto const &localSurface = surfData.fLocalSurf[shell.fSurfaces[i]];
      // Local transformation of the surface within this daughter volume
      auto const &surfaceTransform = surfData.fLocalTrans[localSurface.fTrans];
      // Transformation of this daughter volume with respect to its mother
      auto daughterTransform = pvol->GetTransformation();
      ComputeSurfaceABBox(localSurface, surfaceTransform, *daughterTransform, boxes[2 * (localSurfIndex + rootShell.fNsurf)],
                          boxes[2 * (localSurfIndex + rootShell.fNsurf) + 1], surfData);
      localSurfIndex++;
    }
  }
}

void ABBoxManager::InitABBoxes(LogicalVolume const *lvol)
{
  if (fVolToABBoxesMap[lvol->id()] != nullptr) {
    // remove old boxes first
    RemoveABBoxes(lvol);
  }
  uint ndaughters              = lvol->GetDaughtersp()->size();
  ABBox_s *boxes               = new ABBox_s[2 * ndaughters];
  fVolToABBoxesMap[lvol->id()] = boxes;

  // same for the vector part
  int extra                      = (ndaughters % vecCore::VectorSize<Float_v>() > 0) ? 1 : 0;
  int size                       = 2 * (ndaughters / vecCore::VectorSize<Float_v>() + extra);
  ABBox_v *vectorboxes           = new ABBox_v[size];
  fVolToABBoxesMap_v[lvol->id()] = vectorboxes;

  // calculate boxes by iterating over daughters
  for (uint d = 0; d < ndaughters; ++d) {
    auto pvol = lvol->GetDaughtersp()->operator[](d);
    ComputeABBox(pvol, &boxes[2 * d], &boxes[2 * d + 1]);
#ifdef CHECK
    // do some tests on this stuff
    Vector3D<Precision> lower = boxes[2 * d];
    Vector3D<Precision> upper = boxes[2 * d + 1];

    Vector3D<Precision> delta          = (upper - lower) / 2.;
    Vector3D<Precision> boxtranslation = (lower + upper) / 2.;
    UnplacedBox box(delta);
    Transformation3D tr(boxtranslation.x(), boxtranslation.y(), boxtranslation.z());
    VPlacedVolume const *boxplaced = LogicalVolume("", &box).Place(&tr);
//                   int contains = 0;
//                   for(int i=0;i<10000;++i)
//                   {
//                       Vector3D<Precision> p =  box.SamplePointOnSurface() + boxtranslation;
//                       std::cerr << *lowerc << " " << * upperc << " " << p << "\n";
//                       if( pvol->Contains( p ) ) contains++;
//                   }
//                   if( contains > 10){
#endif
  }

  // initialize vector version of Container
  int index                          = 0;
  unsigned int assignedscalarvectors = 0;
  for (uint i = 0; i < ndaughters; i += vecCore::VectorSize<Float_v>()) {
    Vector3D<Float_v> lower;
    Vector3D<Float_v> upper;
    // assign by components ( using generic VecCore API )
    for (uint k = 0; k < vecCore::VectorSize<Float_v>(); ++k) {
      if (2 * (i + k) < 2 * ndaughters) {
        vecCore::Set(lower.x(), k, boxes[2 * (i + k)].x());
        vecCore::Set(lower.y(), k, boxes[2 * (i + k)].y());
        vecCore::Set(lower.z(), k, boxes[2 * (i + k)].z());
        vecCore::Set(upper.x(), k, boxes[2 * (i + k) + 1].x());
        vecCore::Set(upper.y(), k, boxes[2 * (i + k) + 1].y());
        vecCore::Set(upper.z(), k, boxes[2 * (i + k) + 1].z());
        assignedscalarvectors += 2;
      } else {
        // filling in bounding boxes of zero size
        // better to put some irrational number than 0?
        vecCore::Scalar<Float_v> neginf = -InfinityLength<vecCore::Scalar<Float_v>>();
        vecCore::Set(lower.x(), k, neginf);
        vecCore::Set(lower.y(), k, neginf);
        vecCore::Set(lower.z(), k, neginf);
        vecCore::Set(upper.x(), k, neginf);
        vecCore::Set(upper.y(), k, neginf);
        vecCore::Set(upper.z(), k, neginf);
      }
    }
    vectorboxes[index++] = lower;
    vectorboxes[index++] = upper;
  }
  assert(index == size);
  assert(assignedscalarvectors == 2 * ndaughters);
  (void)assignedscalarvectors; // silence compiler warnings
}

void ABBoxManager::RemoveABBoxes(LogicalVolume const *lvol)
{
  if (fVolToABBoxesMap[lvol->id()] != nullptr) delete[] fVolToABBoxesMap[lvol->id()];
}

void ABBoxManager::RemoveSurfaceABBoxes(LogicalVolume const *lvol)
{
  if (fVolToSurfaceABBoxesMap[lvol->id()] != nullptr) delete[] fVolToSurfaceABBoxesMap[lvol->id()];
}

} // namespace cxx
} // namespace vecgeom
