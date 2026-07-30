#include "VecGeom/base/Assert.h"
#include "VecGeom/base/Transformation3D.h"
#include "VecGeom/base/BVH.h"
#include "VecGeom/base/IndexedBVH.h"
#include "VecGeom/navigation/BVHNavigator.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/utilities/AABBSubdivider.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace vecgeom;

namespace {

VPlacedVolume const *gDaughter = nullptr;
int gDistanceQueries           = 0;
int gSafetyQueries             = 0;
int gNegativeDistances         = 0;
Precision gMostNegativeDistance{0.};
Vector3D<Precision> gQueryOrigin{0., 0., 0.};
Precision gMaxQueryDisplacement{0.};

struct SingleDaughterNavigator {
  static bool SkipItem(int, int, long) { return false; }

  static Precision CandidateDistanceToIn(int, int index, Vector3D<Precision> localpoint, Vector3D<Precision> localdir,
                                         Precision step)
  {
    VECGEOM_ASSERT(gDaughter != nullptr);
    VECGEOM_ASSERT(index == 0);
    ++gDistanceQueries;
    gMaxQueryDisplacement    = std::max(gMaxQueryDisplacement, (localpoint - gQueryOrigin).Mag());
    const Precision distance = gDaughter->DistanceToIn(localpoint, localdir, step);
    if (distance < 0.) {
      ++gNegativeDistances;
      gMostNegativeDistance = std::min(gMostNegativeDistance, distance);
    }
    return distance;
  }

  static Precision CandidateSafetyToIn(int, int index, Vector3D<Precision> const &localpoint)
  {
    VECGEOM_ASSERT(gDaughter != nullptr);
    VECGEOM_ASSERT(index == 0);
    ++gSafetyQueries;
    return gDaughter->SafetyToIn(localpoint);
  }
};

struct QueryResult {
  Precision step{kInfLength};
  long hitCandidate{-1};
  int distanceQueries{0};
  int negativeDistances{0};
  Precision mostNegativeDistance{0.};
  Precision maxQueryDisplacement{0.};
};

QueryResult Query(BVH<float> const &bvh, VPlacedVolume const *daughter, Vector3D<Precision> const &point,
                  Vector3D<Precision> const &direction)
{
  gDaughter             = daughter;
  gDistanceQueries      = 0;
  gNegativeDistances    = 0;
  gMostNegativeDistance = 0.;
  gQueryOrigin          = point;
  gMaxQueryDisplacement = 0.;

  QueryResult result;
  bvh.CheckDaughterIntersections<SingleDaughterNavigator, Precision>(point, direction, result.step, -1,
                                                                     result.hitCandidate);
  result.distanceQueries      = gDistanceQueries;
  result.negativeDistances    = gNegativeDistances;
  result.mostNegativeDistance = gMostNegativeDistance;
  result.maxQueryDisplacement = gMaxQueryDisplacement;
  return result;
}

// IndexedBVH counterpart of Query(): same boxes and daughter map, but through
// BVHNavigator::IndexedBVHCheckDaughterIntersections(), the code path that had the mapped-box
// zero-step bug (a later slab's wrong-side DistanceToIn pruning away the correct, farther slab).
QueryResult QueryIndexed(IndexedBVH<float> const &bvh, int lvid, Vector3D<Precision> const &point,
                         Vector3D<Precision> const &direction)
{
  QueryResult result;
  result.step = kInfLength;
  BVHNavigator::IndexedBVHCheckDaughterIntersections(bvh, lvid, point, direction, result.step, -1, result.hitCandidate);
  return result;
}

std::vector<Vector3D<Precision>> MakeBoxBuffer(std::vector<SlabBox> const &slabs)
{
  std::vector<Vector3D<Precision>> boxes;
  boxes.reserve(2 * slabs.size());
  for (auto const &slab : slabs) {
    boxes.push_back(slab.min);
    boxes.push_back(slab.max);
  }
  return boxes;
}

bool CloseEnough(Precision lhs, Precision rhs) { return std::abs(lhs - rhs) < Precision(1.e-6); }

bool Contains(SlabBox const &box, Vector3D<Precision> const &point)
{
  constexpr Precision tolerance = Precision(1.e-9);
  return point[0] >= box.min[0] - tolerance && point[0] <= box.max[0] + tolerance &&
         point[1] >= box.min[1] - tolerance && point[1] <= box.max[1] + tolerance &&
         point[2] >= box.min[2] - tolerance && point[2] <= box.max[2] + tolerance;
}

} // namespace

int main()
{
  UnplacedBox worldBox(300., 300., 20.);
  LogicalVolume world("world", &worldBox);

  UnplacedBox skinnyBox(120., 0.25, 0.25);
  LogicalVolume skinny("skinny", &skinnyBox);

  Transformation3D rotated(0., 0., 0., 0., 0., 45.);
  auto *skinnyPlaced = world.PlaceDaughter("rotated_skinny", &skinny, &rotated);

  // Second daughter (index 1), used below only for the overlapping-mapped-box case: a plain
  // axis-aligned box, simple enough that its wrong-side DistanceToIn behavior is easy to reason about.
  UnplacedBox alignedBox(10., 10., 10.); // spans [-10, 10] in x/y/z
  LogicalVolume aligned("aligned", &alignedBox);
  Transformation3D identity(0., 0., 0.);
  auto *alignedPlaced = world.PlaceDaughter("aligned_box", &aligned, &identity);

  // BVHNavigator::CandidateDistanceToIn (used by QueryIndexed below) resolves daughters through
  // GeoManager's compacted id -> volume arrays, which only get built by CloseGeometry().
  GeoManager::Instance().SetWorld(world.Place());
  GeoManager::Instance().CloseGeometry();

  auto &subdivider = AABBSubdivider::Instance();
  auto plainSlabs  = subdivider.Subdivide(skinnyPlaced, 1);
  AABBSubdividerConfig config;
  config.mode       = AABBSubdivisionMode::kNavigation;
  auto splitResult  = subdivider.SubdivideAuto(skinnyPlaced, config);
  auto orderedSlabs = subdivider.SubdivideAlongAxis(skinnyPlaced, 0, 2);

  VECGEOM_ASSERT(plainSlabs.size() == 1);
  VECGEOM_ASSERT(splitResult.slabs.size() > 1);
  VECGEOM_ASSERT(orderedSlabs.size() == 2);

  // Every point in the daughter must be covered by at least one box in the
  // complete slab set. This is the invariant that makes the minimum split-box
  // Safety a conservative lower bound for the whole daughter.
  for (int ix = 0; ix <= 240; ++ix) {
    const Precision x = -120. + ix;
    for (Precision y : {-0.25, 0., 0.25}) {
      for (Precision z : {-0.25, 0., 0.25}) {
        const auto motherPoint = rotated.InverseTransform(Vector3D<Precision>(x, y, z));
        bool covered           = false;
        for (auto const &slab : splitResult.slabs) {
          if (Contains(slab, motherPoint)) {
            covered = true;
            break;
          }
        }
        if (!covered) {
          std::cerr << "split slabs do not cover daughter point " << motherPoint << "\n";
          return EXIT_FAILURE;
        }
      }
    }
  }

  auto plainBoxes   = MakeBoxBuffer(plainSlabs);
  auto splitBoxes   = MakeBoxBuffer(splitResult.slabs);
  auto orderedBoxes = MakeBoxBuffer(orderedSlabs);
  std::vector<int> splitMap(splitResult.slabs.size(), 0);
  std::vector<int> orderedMap(orderedSlabs.size(), 0);

  int const sparseMap[] = {2};
  bool sparseMapRejected{false};
  try {
    BVH<float> invalidBVH(world.id(), plainBoxes.data(), 1, sparseMap);
  } catch (std::runtime_error const &error) {
    sparseMapRejected = std::string(error.what()).find("sparse daughter map") != std::string::npos;
  }
  if (!sparseMapRejected) {
    std::cerr << "mapped BVH did not reject a sparse daughter map before allocation\n";
    return EXIT_FAILURE;
  }

  BVH<float> plainBVH(world.id(), plainBoxes.data(), static_cast<int>(plainSlabs.size()));
  BVH<float> splitBVH(world.id(), splitBoxes.data(), static_cast<int>(splitMap.size()), splitMap.data());
  // Both boxes remain in one leaf. The ray reaches slab 1 first, but slab 0 is
  // stored first and therefore exercises a split approach beyond the true hit.
  BVH<float> orderedBVH(world.id(), orderedBoxes.data(), static_cast<int>(orderedMap.size()), orderedMap.data());
  BVH<float> selectiveBVH(world.id(), splitBoxes.data(), static_cast<int>(splitMap.size()), splitMap.data());
  BVH<float> originalSafetyBVH(world.id(), plainBoxes.data(), static_cast<int>(plainSlabs.size()));
  selectiveBVH.AdoptOriginalSafetyHierarchy(originalSafetyBVH);
  VECGEOM_ASSERT(selectiveBVH.UsesOriginalSafetyHierarchy());
  VECGEOM_ASSERT(selectiveBVH.GetRootNChild() == splitBVH.GetRootNChild());
  VECGEOM_ASSERT(splitBVH.GetRootNDaughter() == static_cast<int>(plainSlabs.size()));
  VECGEOM_ASSERT(splitBVH.GetDaughterAABBs() == nullptr);
  VECGEOM_ASSERT(selectiveBVH.GetDaughterAABBs() != nullptr);

  // A slice entry may lie past the daughter's first hit. Its wrong-side
  // DistanceToIn result must become an upper bound until the slice containing
  // the true entry recovers the direct distance.
  constexpr Precision invSqrt2 = Precision(0.7071067811865475244);
  const Vector3D<Precision> point{150. * invSqrt2, 150. * invSqrt2, 0.};
  const Vector3D<Precision> direction{-invSqrt2, -invSqrt2, 0.};

  const Precision directDistance = skinnyPlaced->DistanceToIn(point, direction, kInfLength);
  const auto plain               = Query(plainBVH, skinnyPlaced, point, direction);
  const auto split               = Query(splitBVH, skinnyPlaced, point, direction);
  const auto ordered             = Query(orderedBVH, skinnyPlaced, point, direction);
  const auto selective           = Query(selectiveBVH, skinnyPlaced, point, direction);

  std::cout << "direct_distance " << directDistance << "\n";
  std::cout << "plain_boxes " << plainSlabs.size() << " plain_step " << plain.step << " plain_hit "
            << plain.hitCandidate << " plain_queries " << plain.distanceQueries << " plain_negative_distances "
            << plain.negativeDistances << " plain_max_query_displacement " << plain.maxQueryDisplacement << "\n";
  std::cout << "split_boxes " << splitResult.slabs.size() << " split_chosen_m " << splitResult.chosenM << " split_step "
            << split.step << " split_hit " << split.hitCandidate << " split_queries " << split.distanceQueries
            << " split_negative_distances " << split.negativeDistances << " split_most_negative_distance "
            << split.mostNegativeDistance << " split_max_query_displacement " << split.maxQueryDisplacement << "\n";
  std::cout << "ordered_split_step " << ordered.step << " ordered_split_hit " << ordered.hitCandidate
            << " ordered_split_queries " << ordered.distanceQueries << " ordered_split_negative_distances "
            << ordered.negativeDistances << " ordered_split_most_negative_distance " << ordered.mostNegativeDistance
            << " ordered_split_max_query_displacement " << ordered.maxQueryDisplacement << "\n";

  const bool plainWorks = plain.hitCandidate == 0 && CloseEnough(plain.step, directDistance);
  const bool splitWorks =
      split.hitCandidate == 0 && CloseEnough(split.step, directDistance) && split.maxQueryDisplacement > 1.;
  const bool orderedSplitWorks      = ordered.hitCandidate == 0 && CloseEnough(ordered.step, directDistance) &&
                                      ordered.distanceQueries == 2 && ordered.negativeDistances > 0 &&
                                      ordered.maxQueryDisplacement > directDistance;
  const bool selectiveDistanceWorks = selective.hitCandidate == split.hitCandidate &&
                                      CloseEnough(selective.step, split.step) &&
                                      selective.distanceQueries == split.distanceQueries;

  if (!plainWorks) {
    std::cerr << "plain BVH did not reproduce the direct DistanceToIn reference\n";
    return EXIT_FAILURE;
  }
  if (!splitWorks) {
    std::cerr << "split BVH did not reproduce the direct DistanceToIn reference\n";
    return EXIT_FAILURE;
  }
  if (!orderedSplitWorks) {
    std::cerr << "split BVH did not recover after approaching a later slab first\n";
    return EXIT_FAILURE;
  }
  if (!selectiveDistanceWorks) {
    std::cerr << "Safety fallback changed split BVH Distance traversal\n";
    return EXIT_FAILURE;
  }

  // IndexedBVH mapped-box case: two overlapping boxes both mapping to alignedPlaced (daughter 1).
  // Unlike the adjacent, non-overlapping slabs above, an overlapping later box's own approach point
  // can land *inside* the real daughter, so DistanceToIn from there returns a genuine wrong-side
  // negative rather than "no further hit". BVHCheckDaughterIntersections must treat that as a
  // conservative upper bound (approach distance), not let it win outright as a spurious zero step.
  {
    Vector3D<Precision> box0min{-10., -10., -10.}, box0max{8., 10., 10.};
    Vector3D<Precision> box1min{-8., -10., -10.}, box1max{10., 10., 10.};
    const Vector3D<Precision> mappedPoint{20., 0., 0.};
    const Vector3D<Precision> mappedDirection{-1., 0., 0.};
    const Precision mappedDirectDistance = alignedPlaced->DistanceToIn(mappedPoint, mappedDirection, kInfLength);
    for (bool box0First : {true, false}) {
      Vector3D<Precision> aabbs[4];
      if (box0First) {
        aabbs[0] = box0min;
        aabbs[1] = box0max;
        aabbs[2] = box1min;
        aabbs[3] = box1max;
      } else {
        aabbs[0] = box1min;
        aabbs[1] = box1max;
        aabbs[2] = box0min;
        aabbs[3] = box0max;
      }
      int const boxToDaughter[2] = {1, 1};
      IndexedBVH<float> mappedIndexedBVH(world.id(), aabbs, 2, boxToDaughter);
      const auto mapped = QueryIndexed(mappedIndexedBVH, world.id(), mappedPoint, mappedDirection);
      if (mapped.hitCandidate != 1 || !CloseEnough(mapped.step, mappedDirectDistance)) {
        std::cerr << "overlapping mapped IndexedBVH did not reproduce the direct DistanceToIn reference"
                  << " (box0First=" << box0First << "): expected step=" << mappedDirectDistance
                  << " hit=1, got step=" << mapped.step << " hit=" << mapped.hitCandidate << "\n";
        return EXIT_FAILURE;
      }
    }
  }

  const Vector3D<Precision> safetyPoint{0., 2., 0.};
  const Precision safetyLimit  = 10.;
  const Precision motherSafety = worldBox.SafetyToOut(safetyPoint);
  gSafetyQueries               = 0;
  const Precision plainSafety = plainBVH.ComputeSafety<SingleDaughterNavigator>(safetyPoint, motherSafety, safetyLimit);
  const int plainSafetyQueries = gSafetyQueries;
  gSafetyQueries               = 0;
  const Precision splitSafety =
      splitBVH.ComputeSplitSafety<SingleDaughterNavigator>(safetyPoint, motherSafety, safetyLimit);
  const int splitSafetyQueries = gSafetyQueries;
  gSafetyQueries               = 0;
  const Precision selectiveSafety =
      selectiveBVH.ComputeSplitSafety<SingleDaughterNavigator>(safetyPoint, motherSafety, safetyLimit);
  const int selectiveSafetyQueries = gSafetyQueries;
  const Precision directSafety     = skinnyPlaced->SafetyToIn(safetyPoint);

  if (!CloseEnough(plainSafety, directSafety) || !CloseEnough(splitSafety, directSafety) || plainSafetyQueries != 1 ||
      splitSafetyQueries < 1 || !CloseEnough(selectiveSafety, plainSafety) ||
      selectiveSafetyQueries != plainSafetyQueries) {
    std::cerr << "split BVH safety differs from the original-daughter BVH: direct=" << directSafety
              << " plain=" << plainSafety << " split=" << splitSafety << " plain_queries=" << plainSafetyQueries
              << " split_queries=" << splitSafetyQueries << " selective=" << selectiveSafety
              << " selective_queries=" << selectiveSafetyQueries << "\n";
    return EXIT_FAILURE;
  }

  // This point lies in an empty corner of the rotated daughter's original
  // AABB. The split hierarchy proves that the daughter is beyond the requested
  // accuracy without calling its SafetyToIn implementation.
  const Vector3D<Precision> emptyCorner{60., -60., 0.};
  const Precision cornerLimit        = 1.;
  const Precision cornerMotherSafety = worldBox.SafetyToOut(emptyCorner);
  gSafetyQueries                     = 0;
  const Precision plainCornerSafety =
      plainBVH.ComputeSafety<SingleDaughterNavigator>(emptyCorner, cornerMotherSafety, cornerLimit);
  const int plainCornerQueries = gSafetyQueries;
  gSafetyQueries               = 0;
  const Precision splitCornerSafety =
      splitBVH.ComputeSplitSafety<SingleDaughterNavigator>(emptyCorner, cornerMotherSafety, cornerLimit);
  const int splitCornerQueries         = gSafetyQueries;
  const Precision directCornerSafety   = skinnyPlaced->SafetyToIn(emptyCorner);
  const bool splitCornerIsConservative = splitCornerSafety >= cornerLimit && directCornerSafety >= cornerLimit;
  if (plainCornerQueries != 1 || splitCornerQueries != 0 || !splitCornerIsConservative) {
    std::cerr << "split BVH did not prune the empty original-AABB corner: direct=" << directCornerSafety
              << " plain=" << plainCornerSafety << " split=" << splitCornerSafety
              << " plain_queries=" << plainCornerQueries << " split_queries=" << splitCornerQueries << "\n";
    return EXIT_FAILURE;
  }

  std::cout << "validated_split_bvh_distance 1 validated_split_bvh_safety 1 validated_selective_safety_bvh 1"
            << " split_safety_queries " << splitSafetyQueries << " selective_safety_queries " << selectiveSafetyQueries
            << " pruned_split_safety_queries " << splitCornerQueries << "\n";
  return EXIT_SUCCESS;
}
