/**
 * @file TestCaseGdmlSolids.h
 * @brief Sampled solid cases loaded from a GDML solid collection.
 *
 * Every logical volume of the file except the world becomes one case named
 * after the volume and testing its solid standalone (identity placement).
 * See docs/shape_testing.md for the file layout and the ShapeContractTest
 * `-gdml` option.
 */

#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASEGDMLSOLIDS_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASEGDMLSOLIDS_HH

#include <algorithm>
#include <cstdint>
#include <deque>
#include <string>
#include <vector>

#include "VecGeom/base/Config.h"
#include "VecGeom/base/RNG.h"
#include "VecGeom/management/GeoManager.h"
#include "VecGeom/volumes/UnplacedBooleanVolume.h"
#include "VecGeom/volumes/UnplacedBox.h"
#include "VecGeom/volumes/UnplacedCone.h"
#include "VecGeom/volumes/UnplacedCutTube.h"
#include "VecGeom/volumes/UnplacedEllipsoid.h"
#include "VecGeom/volumes/UnplacedEllipticalCone.h"
#include "VecGeom/volumes/UnplacedEllipticalTube.h"
#include "VecGeom/volumes/UnplacedExtruded.h"
#include "VecGeom/volumes/UnplacedGenericPolycone.h"
#include "VecGeom/volumes/UnplacedGenTrap.h"
#include "VecGeom/volumes/UnplacedHype.h"
#include "VecGeom/volumes/UnplacedMultiUnion.h"
#include "VecGeom/volumes/UnplacedOrb.h"
#include "VecGeom/volumes/UnplacedParaboloid.h"
#include "VecGeom/volumes/UnplacedParallelepiped.h"
#include "VecGeom/volumes/UnplacedPolycone.h"
#include "VecGeom/volumes/UnplacedPolyhedron.h"
#include "VecGeom/volumes/UnplacedSExtruVolume.h"
#include "VecGeom/volumes/UnplacedScaledShape.h"
#include "VecGeom/volumes/UnplacedSphere.h"
#include "VecGeom/volumes/UnplacedTessellated.h"
#include "VecGeom/volumes/UnplacedTet.h"
#include "VecGeom/volumes/UnplacedTorus2.h"
#include "VecGeom/volumes/UnplacedTrapezoid.h"
#include "VecGeom/volumes/UnplacedTrd.h"
#include "VecGeom/volumes/UnplacedTube.h"
#include "VecGeomTest/TestCaseCommon.h"

#ifdef VECGEOM_GDML
#include "Frontend.h"
#include "Middleware.h"
#endif

namespace vecgeom {
namespace test {

/**
 * @brief Classify one unplaced solid into a registry family and contract tolerance.
 *
 * Families reuse the built-in `-family` labels. Tolerances follow the built-in
 * registry: planar families use kTolerance, twisted GenTrap kToleranceArb4,
 * elliptic families 1e-6, cone families kTolerance, other curved families kConeTolerance. Booleans take
 * the loosest tolerance of their leaves.
 */
inline void ClassifyGdmlTestSolid(VUnplacedVolume const *unplaced, std::string &family, Precision &tolerance)
{
  auto planar = [&](const char *name) {
    family    = name;
    tolerance = kTolerance;
  };
  auto curved = [&](const char *name, Precision tol = kConeTolerance) {
    family    = name;
    tolerance = tol;
  };
  auto boolean_leaves = [&](VPlacedVolume const *left, VPlacedVolume const *right) {
    std::string ignored;
    Precision left_tol = kTolerance, right_tol = kTolerance;
    ClassifyGdmlTestSolid(left->GetUnplacedVolume(), ignored, left_tol);
    ClassifyGdmlTestSolid(right->GetUnplacedVolume(), ignored, right_tol);
    family    = "boolean";
    tolerance = std::max(left_tol, right_tol);
  };

  if (dynamic_cast<UnplacedBox const *>(unplaced)) return planar("box");
  if (dynamic_cast<UnplacedTrd const *>(unplaced)) return planar("trd");
  if (dynamic_cast<UnplacedTrapezoid const *>(unplaced)) return planar("trapezoid");
  if (dynamic_cast<UnplacedParallelepiped const *>(unplaced)) return planar("parallelepiped");
  if (dynamic_cast<UnplacedTet const *>(unplaced)) return planar("tet");
  if (dynamic_cast<UnplacedPolyhedron const *>(unplaced)) return planar("polyhedron");
  if (dynamic_cast<UnplacedSExtruVolume const *>(unplaced)) return planar("sextru");
  if (dynamic_cast<UnplacedExtruded const *>(unplaced)) return planar("extruded");
  if (dynamic_cast<UnplacedTessellated const *>(unplaced)) return planar("tessellated");
  if (auto const *gentrap = dynamic_cast<UnplacedGenTrap const *>(unplaced)) {
    family    = "gentrap";
    tolerance = gentrap->GetStruct().IsPlanar() ? kTolerance : kToleranceArb4<Precision>;
    return;
  }
  if (dynamic_cast<UnplacedCutTube const *>(unplaced)) return curved("cuttube");
  if (dynamic_cast<UnplacedTube const *>(unplaced)) return curved("tube");
  if (dynamic_cast<UnplacedCone const *>(unplaced)) return curved("cone", kTolerance);
  if (dynamic_cast<UnplacedPolycone const *>(unplaced)) return curved("polycone", kTolerance);
  if (dynamic_cast<UnplacedGenericPolycone const *>(unplaced)) return curved("generic_polycone", kTolerance);
  if (dynamic_cast<UnplacedTorus2 const *>(unplaced)) return curved("torus2");
  if (dynamic_cast<UnplacedSphere const *>(unplaced)) return curved("sphere");
  if (dynamic_cast<UnplacedOrb const *>(unplaced)) return curved("orb");
  if (dynamic_cast<UnplacedHype const *>(unplaced)) return curved("hype");
  if (dynamic_cast<UnplacedParaboloid const *>(unplaced)) return curved("paraboloid");
  if (dynamic_cast<UnplacedEllipticalCone const *>(unplaced)) return curved("elliptical_cone");
  if (dynamic_cast<UnplacedEllipticalTube const *>(unplaced)) return curved("elliptical_tube", 1.e-6);
  if (dynamic_cast<UnplacedEllipsoid const *>(unplaced)) return curved("ellipsoid", 1.e-6);
  if (auto const *b = dynamic_cast<UnplacedBooleanVolume<kUnion> const *>(unplaced))
    return boolean_leaves(b->GetLeft(), b->GetRight());
  if (auto const *b = dynamic_cast<UnplacedBooleanVolume<kSubtraction> const *>(unplaced))
    return boolean_leaves(b->GetLeft(), b->GetRight());
  if (auto const *b = dynamic_cast<UnplacedBooleanVolume<kIntersection> const *>(unplaced))
    return boolean_leaves(b->GetLeft(), b->GetRight());
  if (dynamic_cast<UnplacedMultiUnion const *>(unplaced)) return curved("multiunion");
  // Unknown types: keep the conservative second-order tolerance.
  curved("gdml");
}

/**
 * @brief FNV-1a hash step over the bytes of one value.
 */
template <typename T>
inline std::uint64_t HashGdmlTestBytes(std::uint64_t hash, T const &value)
{
  auto const *bytes = reinterpret_cast<unsigned char const *>(&value);
  for (size_t i = 0; i < sizeof(T); ++i)
    hash = (hash ^ bytes[i]) * 1099511628211ull;
  return hash;
}

inline std::uint64_t HashGdmlTestName(std::uint64_t hash, std::string const &name)
{
  for (char c : name)
    hash = HashGdmlTestBytes(hash, c);
  return hash;
}

/**
 * @brief Fill the stochastic surface-area caches of a composite solid deterministically.
 *
 * Boolean and multi-union solids estimate their area by Monte Carlo on first
 * use and cache it in the (possibly shared) unplaced solid; the Boolean surface
 * sampler also memoizes operand areas per operand logical volume. Both draw
 * from RNG::Instance(). Without this warm-up, the first case touching a shared
 * nested solid would fix those caches from its own sample stream, so a
 * single-case replay could sample different points than the collection run.
 *
 * Children are filled before parents, each node reseeding the global RNG from
 * a key derived from the node itself (operation, operand names, operand
 * transformations), so the cached values do not depend on case order or
 * selection. Scaled wrappers sample their wrapped solid, which is warmed in
 * turn; leaf solids need no warm-up.
 */
inline void WarmGdmlTestSurfaceCaches(VUnplacedVolume const *unplaced)
{
  if (auto const *scaled = dynamic_cast<UnplacedScaledShape const *>(unplaced))
    return WarmGdmlTestSurfaceCaches(scaled->UnscaledShape());

  std::vector<VPlacedVolume const *> operands;
  std::uint64_t key = 1469598103934665603ull;
  auto collect      = [&](int op, auto const *composite) {
    key = HashGdmlTestBytes(key, op);
    for (auto const *operand : operands) {
      key                   = HashGdmlTestName(key, operand->GetLogicalVolume()->GetLabel());
      auto const &transform = *operand->GetTransformation();
      for (int i = 0; i < 3; ++i)
        key = HashGdmlTestBytes(key, transform.Translation(i));
      for (int i = 0; i < 9; ++i)
        key = HashGdmlTestBytes(key, transform.Rotation(i));
    }
    return composite;
  };
  VUnplacedVolume const *composite = nullptr;
  if (auto const *b = dynamic_cast<UnplacedBooleanVolume<kUnion> const *>(unplaced)) {
    operands  = {b->GetLeft(), b->GetRight()};
    composite = collect(kUnion, b);
  } else if (auto const *b = dynamic_cast<UnplacedBooleanVolume<kSubtraction> const *>(unplaced)) {
    operands  = {b->GetLeft(), b->GetRight()};
    composite = collect(kSubtraction, b);
  } else if (auto const *b = dynamic_cast<UnplacedBooleanVolume<kIntersection> const *>(unplaced)) {
    operands  = {b->GetLeft(), b->GetRight()};
    composite = collect(kIntersection, b);
  } else if (auto const *mu = dynamic_cast<UnplacedMultiUnion const *>(unplaced)) {
    for (size_t i = 0; i < mu->GetNumberOfSolids(); ++i)
      operands.push_back(mu->GetNode(i));
    composite = collect(-1, mu);
  }
  if (composite == nullptr) return;

  for (auto const *operand : operands)
    WarmGdmlTestSurfaceCaches(operand->GetUnplacedVolume());
  // Separate reseeds keep each cache independent of whether the other one was
  // already filled; the sampled point itself is discarded.
  RNG::SeedStream(key % 1000000, 0);
  composite->SurfaceArea();
  RNG::SeedStream(key % 1000000, 1);
  composite->SamplePointOnSurface();
}

/**
 * @brief Load every non-world logical volume of a GDML file as a sampled case.
 *
 * Lengths are read in millimeters. Case names are the volume names; each case
 * derives its seed and stream id from a hash of that name so results do not
 * depend on file order. Fails the test run if the file cannot be loaded.
 */
inline std::vector<TestCaseSolid> LoadGdmlTestCaseSolids(const std::string &filename)
{
  std::vector<TestCaseSolid> cases;
#ifdef VECGEOM_GDML
  // Case names and the parsed geometry must outlive the returned registry.
  static std::deque<std::string> names;
  static std::deque<std::string> families;
  static std::vector<std::unique_ptr<vgdml::Middleware>> loaded;

  vgdml::Parser parser;
  auto middleware = parser.Load(filename, /*validate=*/false, /*mm_unit=*/1., /*verbose=*/false);
  VECGEOM_VALIDATE(middleware != nullptr, << "Could not load GDML solid collection '" << filename << "'.");
  auto const *world                  = GeoManager::Instance().GetWorld();
  LogicalVolume const *world_logical = world != nullptr ? world->GetLogicalVolume() : nullptr;

  for (auto const &entry : middleware->GetVolumeMap()) {
    LogicalVolume const *logical = entry.second;
    if (logical == world_logical) continue;
    std::string family;
    Precision tolerance = kTolerance;
    ClassifyGdmlTestSolid(logical->GetUnplacedVolume(), family, tolerance);
    names.push_back(entry.first);
    families.push_back(family);

    // FNV-1a on the case name keeps each sample stream stable across file edits.
    std::uint64_t hash = 1469598103934665603ull;
    for (char c : entry.first)
      hash = (hash ^ static_cast<unsigned char>(c)) * 1099511628211ull;
    const unsigned long seed      = 1000 + hash % 1000000;
    const unsigned long stream_id = (hash >> 32) % 1000;

    TestCaseSolid solid_case;
    solid_case.name       = names.back().c_str();
    solid_case.make_shape = [logical] {
      WarmGdmlTestSurfaceCaches(logical->GetUnplacedVolume());
      return std::unique_ptr<VPlacedVolume>(const_cast<LogicalVolume *>(logical)->Place());
    };
    solid_case.fast_contract_sampling   = MakeFastContractSampling(10000, seed, stream_id, 4., 25.);
    solid_case.medium_contract_sampling = MakeMediumContractSampling(100000, seed, stream_id, 4., 25.);
    solid_case.solid_tolerance          = tolerance;
    solid_case.family                   = families.back().c_str();
    cases.push_back(std::move(solid_case));
  }
  loaded.push_back(std::move(middleware));
  VECGEOM_VALIDATE(!cases.empty(), << "GDML solid collection '" << filename << "' defines no non-world volumes.");
#else
  VECGEOM_VALIDATE(false, << "Cannot load '" << filename << "': VecGeom was built without VECGEOM_GDML.");
#endif
  return cases;
}

} // namespace test
} // namespace vecgeom

#endif
