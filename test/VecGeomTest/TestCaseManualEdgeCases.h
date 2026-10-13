/**
 * @file TestCaseManualEdgeCases.h
 * @brief Curated hand-picked rays for explicit helper-family reproduction.
 *
 * Unlike the sampled registries, these cases are meant to reproduce one chosen
 * solid, topology, and helper family with a hand-authored point/direction (or
 * outside-point/inside-target pair). ShapeContractTest exposes them through the
 * `manual_edge_cases` family and the `-manual_*` selectors.
 *
 * See docs/shape_testing.md for the public manual-edge-case workflow and the
 * extension rules followed by the registry below.
 */
//
// How to add a manual edge case:
// 1. Pick an existing solid from TestCaseSolids.h and keep the new case grouped
//    with the same shape family below.
// 2. Choose the helper method to reproduce via target_family_name.
// 3. Choose the topology bucket via topology:
//      inside / surface / edge / outside
// 4. For outside distance_to_in / hit_consistency style cases, set
//    uses_target_point=true and provide a paired inside target_point instead of
//    an explicit direction.
// 5. Manual cases registered for CTest must pass; fix known bugs before adding
//    their reproducer to the registered manual set.

#ifndef VECGEOM_TEST_VECGEOMTEST_TESTCASEMANUALEDGECASES_HH
#define VECGEOM_TEST_VECGEOMTEST_TESTCASEMANUALEDGECASES_HH

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <string>
#include <vector>

#include "VecGeom/base/Assert.h"
#include "VecGeom/volumes/GenTrapStruct.h"
#include "VecGeom/volumes/ParallelepipedStruct.h"
#include "VecGeom/volumes/TetStruct.h"
#include "VecGeomTest/ShapeCheckResult.h"

namespace vecgeom {
namespace test {

/**
 * @brief One curated hand-picked replay case for the manual helper family.
 */
struct ManualEdgeCase {
  const char *name               = "";
  const char *solid_case_name    = "";
  const char *target_family_name = "";
  ShapeSampleCategory topology   = ShapeSampleCategory::kUnknown;
  Vec_t point;
  Vec_t direction;
  bool uses_target_point = false;
  Vec_t target_point;
  Precision grazing_tolerance = 0.;
  const char *description     = "";
  Precision step_max          = vecgeom::kInfLength;

  // Optional DistanceToOut exit-normal contract. The ordinary `topology`
  // classifies the ray origin; this label classifies the boundary reached by
  // the ray, which can independently be a smooth surface, edge, or vertex.
  const char *hit_topology      = "";
  const char *incident_surfaces = "";
  Vec_t expected_hit_point;
  Precision expected_distance             = vecgeom::kInfLength;
  ExitNormalValidity exit_normal_validity = ExitNormalValidity::kNotChecked;
  std::array<Vec_t, 3> acceptable_exit_normals{};
  int acceptable_exit_normal_count = 0;
};

inline ManualEdgeCase MakeExitNormalCase(const char *name, const char *solid_case_name, const char *hit_topology,
                                         const char *incident_surfaces, const Vec_t &point, const Vec_t &hit_point,
                                         ExitNormalValidity validity, std::initializer_list<Vec_t> acceptable_normals,
                                         const char *description)
{
  ManualEdgeCase manual_case;
  manual_case.name                 = name;
  manual_case.solid_case_name      = solid_case_name;
  manual_case.target_family_name   = "exit_normal";
  manual_case.topology             = ShapeSampleCategory::kInside;
  manual_case.point                = point;
  const Vec_t delta                = hit_point - point;
  manual_case.expected_distance    = delta.Mag();
  manual_case.direction            = delta.Unit();
  manual_case.description          = description;
  manual_case.hit_topology         = hit_topology;
  manual_case.incident_surfaces    = incident_surfaces;
  manual_case.expected_hit_point   = hit_point;
  manual_case.exit_normal_validity = validity;
  for (auto const &normal : acceptable_normals) {
    VECGEOM_ASSERT(manual_case.acceptable_exit_normal_count <
                   static_cast<int>(manual_case.acceptable_exit_normals.size()));
    manual_case.acceptable_exit_normals[manual_case.acceptable_exit_normal_count++] = normal.Unit();
  }
  return manual_case;
}

inline Vec_t ConeTopologyPoint(Precision radius, Precision phi, Precision z)
{
  return Vec_t(radius * std::cos(phi), radius * std::sin(phi), z);
}

inline Vec_t ConeOuterNormal(Precision phi, Precision slope)
{
  return Vec_t(std::cos(phi), std::sin(phi), -slope).Unit();
}

inline Vec_t ConePhiStartNormal(Precision phi) { return Vec_t(std::sin(phi), -std::cos(phi), 0.); }

inline Vec_t ConePhiEndNormal(Precision phi) { return Vec_t(-std::sin(phi), std::cos(phi), 0.); }

inline Vec_t SphereTopologyPoint(Precision radius, Precision phi, Precision theta)
{
  return Vec_t(radius * std::sin(theta) * std::cos(phi), radius * std::sin(theta) * std::sin(phi),
               radius * std::cos(theta));
}

inline Vec_t SphereThetaNormal(Precision phi, Precision theta, bool start)
{
  const Vec_t increasingTheta(std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), -std::sin(theta));
  return start ? -increasingTheta : increasingTheta;
}

inline Vec_t TorusTopologyPoint(Precision major_radius, Precision minor_radius, Precision phi, Precision theta)
{
  const Precision radial = major_radius + minor_radius * std::cos(theta);
  return Vec_t(radial * std::cos(phi), radial * std::sin(phi), minor_radius * std::sin(theta));
}

inline Vec_t TorusOuterNormal(Precision phi, Precision theta)
{
  return Vec_t(std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), std::sin(theta));
}

inline Vec_t PolyhedronCornerPoint(Precision apothem, Precision phi, Precision z, Precision halfSidePhi)
{
  return ConeTopologyPoint(apothem / std::cos(halfSidePhi), phi, z);
}

inline Vec_t CutTubePlanePoint(Precision radius, Precision phi, Precision originZ, const Vec_t &normal)
{
  Vec_t point = ConeTopologyPoint(radius, phi, 0.);
  point.z()   = originZ - (normal.x() * point.x() + normal.y() * point.y()) / normal.z();
  return point;
}

/** @brief Append all face, edge, and vertex exits for one convex parallelepiped. */
inline void AppendParallelepipedExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings)
{
  // Match the parameter values used by the registered contract solid. Angle
  // arguments are already in VecGeom's internal angular units.
  ParallelepipedStruct<Precision> data(10., 7., 15., 30., 30., 45.);
  const std::array<const char *, 6> faceNames = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};

  auto fromBoxFrame = [&](const Vec_t &point) {
    return Vec_t(point.x() + data.fTanThetaCosPhi * point.z() + data.fTanAlpha * point.y(),
                 point.y() + data.fTanThetaSinPhi * point.z(), point.z());
  };
  auto faceNormal = [&](int axis, int sign) { return Precision(sign) * data.fNormals[axis]; };
  auto faceName   = [&](int axis, int sign) { return faceNames[2 * axis + (sign > 0)]; };
  auto append     = [&](const std::string &suffix, const char *topology, const std::string &incident,
                        const Vec_t &boxHitPoint, const std::vector<Vec_t> &acceptableNormals) {
    strings.emplace_back("parallelepiped_general_exit_normal_" + suffix);
    strings.emplace_back(incident);
    ManualEdgeCase manualCase;
    manualCase.name                 = strings[strings.size() - 2].c_str();
    manualCase.solid_case_name      = "parallelepiped_general";
    manualCase.target_family_name   = "exit_normal";
    manualCase.topology             = ShapeSampleCategory::kInside;
    manualCase.point                = Vec_t(0.);
    manualCase.expected_hit_point   = fromBoxFrame(boxHitPoint);
    manualCase.direction            = manualCase.expected_hit_point.Unit();
    manualCase.expected_distance    = manualCase.expected_hit_point.Mag();
    manualCase.description          = "Curated Parallelepiped exit-normal topology case.";
    manualCase.hit_topology         = topology;
    manualCase.incident_surfaces    = strings.back().c_str();
    manualCase.exit_normal_validity = ExitNormalValidity::kRequired;
    for (auto const &normal : acceptableNormals)
      manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = normal.Unit();
    cases.push_back(manualCase);
  };

  for (int axis = 0; axis < 3; ++axis) {
    for (int sign : {-1, 1}) {
      Vec_t hitPoint(0.);
      hitPoint[axis] = sign * data.fDimensions[axis];
      append(std::string(faceName(axis, sign)) + "_surface", "surface", faceName(axis, sign), hitPoint,
             {faceNormal(axis, sign)});
    }
  }

  constexpr std::array<std::array<int, 2>, 3> edgeAxes = {{{0, 1}, {0, 2}, {1, 2}}};
  for (auto axes : edgeAxes) {
    for (int firstSign : {-1, 1}) {
      for (int secondSign : {-1, 1}) {
        Vec_t hitPoint(0.);
        hitPoint[axes[0]]          = firstSign * data.fDimensions[axes[0]];
        hitPoint[axes[1]]          = secondSign * data.fDimensions[axes[1]];
        const std::string incident = std::string(faceName(axes[0], firstSign)) + "+" + faceName(axes[1], secondSign);
        append(incident + "_edge", "edge", incident, hitPoint,
               {faceNormal(axes[0], firstSign), faceNormal(axes[1], secondSign)});
      }
    }
  }

  for (int xSign : {-1, 1}) {
    for (int ySign : {-1, 1}) {
      for (int zSign : {-1, 1}) {
        const Vec_t hitPoint(xSign * data.fDimensions.x(), ySign * data.fDimensions.y(), zSign * data.fDimensions.z());
        const std::string incident =
            std::string(faceName(0, xSign)) + "+" + faceName(1, ySign) + "+" + faceName(2, zSign);
        append(incident + "_vertex", "vertex", incident, hitPoint,
               {faceNormal(0, xSign), faceNormal(1, ySign), faceNormal(2, zSign)});
      }
    }
  }
}

/** @brief Append all face, edge, and vertex exits for one convex tetrahedron. */
inline void AppendTetExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings)
{
  TetStruct<Precision> data(Vec_t(0., 0., 2.), Vec_t(0., 0., 0.), Vec_t(2., 0., 0.), Vec_t(0., 2., 0.));
  constexpr std::array<std::array<int, 3>, 4> faceVertices = {{{0, 1, 2}, {1, 2, 3}, {2, 3, 0}, {3, 0, 1}}};
  const Vec_t interior = 0.25 * (data.fVertex[0] + data.fVertex[1] + data.fVertex[2] + data.fVertex[3]);

  auto faceName       = [](int face) { return "face" + std::to_string(face); };
  auto containsVertex = [&](int face, int vertex) {
    auto const &vertices = faceVertices[face];
    return vertices[0] == vertex || vertices[1] == vertex || vertices[2] == vertex;
  };
  auto append = [&](const std::string &suffix, const char *topology, const std::vector<int> &incidentFaces,
                    const Vec_t &hitPoint) {
    std::string incident;
    for (int face : incidentFaces) {
      if (!incident.empty()) incident += "+";
      incident += faceName(face);
    }
    strings.emplace_back("tet_exit_normal_" + suffix);
    strings.emplace_back(incident);
    ManualEdgeCase manualCase;
    manualCase.name                 = strings[strings.size() - 2].c_str();
    manualCase.solid_case_name      = "tet";
    manualCase.target_family_name   = "exit_normal";
    manualCase.topology             = ShapeSampleCategory::kInside;
    manualCase.point                = interior;
    manualCase.expected_hit_point   = hitPoint;
    const Vec_t delta               = hitPoint - interior;
    manualCase.direction            = delta.Unit();
    manualCase.expected_distance    = delta.Mag();
    manualCase.description          = "Curated Tet exit-normal topology case.";
    manualCase.hit_topology         = topology;
    manualCase.incident_surfaces    = strings.back().c_str();
    manualCase.exit_normal_validity = ExitNormalValidity::kRequired;
    for (int face : incidentFaces)
      manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = data.fPlane[face].n;
    cases.push_back(manualCase);
  };

  for (int face = 0; face < 4; ++face) {
    auto const &vertices   = faceVertices[face];
    const Vec_t faceCenter = (data.fVertex[vertices[0]] + data.fVertex[vertices[1]] + data.fVertex[vertices[2]]) / 3.;
    append(faceName(face) + "_surface", "surface", {face}, faceCenter);
  }

  for (int first = 0; first < 4; ++first) {
    for (int second = first + 1; second < 4; ++second) {
      std::vector<int> incidentFaces;
      for (int face = 0; face < 4; ++face) {
        if (containsVertex(face, first) && containsVertex(face, second)) incidentFaces.push_back(face);
      }
      append("edge" + std::to_string(first) + std::to_string(second), "edge", incidentFaces,
             0.5 * (data.fVertex[first] + data.fVertex[second]));
    }
  }

  for (int vertex = 0; vertex < 4; ++vertex) {
    std::vector<int> incidentFaces;
    for (int face = 0; face < 4; ++face) {
      if (containsVertex(face, vertex)) incidentFaces.push_back(face);
    }
    append("vertex" + std::to_string(vertex), "vertex", incidentFaces, data.fVertex[vertex]);
  }
}

/** @brief Append every face, edge and vertex exit for the nonuniformly scaled box. */
inline void AppendScaledBoxExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings)
{
  // Nonzero components select the incident faces: 6 faces, 12 edges, 8 vertices.
  for (int x : {-1, 0, 1}) {
    for (int y : {-1, 0, 1}) {
      for (int z : {-1, 0, 1}) {
        const int count = (x != 0) + (y != 0) + (z != 0);
        if (!count) continue;
        const Vec_t point(10. * x, 3.5 * y, 13.5 * z);
        const char *topology = count == 1 ? "surface" : count == 2 ? "edge" : "vertex";
        std::string incident;
        std::vector<Vec_t> normals;
        const int signs[3]  = {x, y, z};
        const char *axes[3] = {"x", "y", "z"};
        for (int axis = 0; axis < 3; ++axis) {
          if (!signs[axis]) continue;
          if (!incident.empty()) incident += "+";
          incident += std::string(axes[axis]) + (signs[axis] < 0 ? "min" : "max");
          Vec_t normal(0.);
          normal[axis] = signs[axis];
          normals.push_back(normal);
        }
        strings.emplace_back("scaled_box_exit_normal_" + incident + "_" + topology);
        strings.emplace_back(incident);
        ManualEdgeCase manualCase;
        manualCase.name                 = strings[strings.size() - 2].c_str();
        manualCase.solid_case_name      = "scaled_box";
        manualCase.target_family_name   = "exit_normal";
        manualCase.topology             = ShapeSampleCategory::kInside;
        manualCase.point                = Vec_t(0.);
        manualCase.expected_hit_point   = point;
        manualCase.direction            = point.Unit();
        manualCase.expected_distance    = point.Mag();
        manualCase.description          = "Exit through a face, edge or vertex after nonuniform scaling.";
        manualCase.hit_topology         = topology;
        manualCase.incident_surfaces    = strings.back().c_str();
        manualCase.exit_normal_validity = ExitNormalValidity::kRequired;
        for (const auto &normal : normals)
          manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = normal;
        cases.push_back(manualCase);
      }
    }
  }
}

/**
 * @brief Return the effective ray direction for one manual edge case.
 *
 * Cases targeting an outside-to-inside entry store a `target_point` instead of
 * an explicit direction so the intended topology is obvious in the registry.
 */
inline Vec_t EffectiveManualEdgeCaseDirection(const ManualEdgeCase &manual_case)
{
  if (!manual_case.uses_target_point) return manual_case.direction;

  const Vec_t delta         = manual_case.target_point - manual_case.point;
  const Precision magnitude = delta.Mag();
  return magnitude > 0. ? delta.Unit() : Vec_t(0., 0., 0.);
}

/** @brief Append the complete face, edge, and vertex matrix for one eight-vertex solid. */
inline void AppendGenTrapExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings,
                                         const char *prefix, const char *solidCase,
                                         const std::array<Precision, 8> &verticesX,
                                         const std::array<Precision, 8> &verticesY, Precision dz)
{
  GenTrapStruct<Precision> data(verticesX.data(), verticesY.data(), dz);
  std::array<Vec_t, 4> bottom, top, middle, lateralNormal;
  Vec_t bottomCenter(0.), topCenter(0.);
  for (int i = 0; i < 4; ++i) {
    bottom[i] = data.fVertices[i];
    top[i]    = data.fVertices[i + 4];
    middle[i] = 0.5 * (bottom[i] + top[i]);
    bottomCenter += bottom[i];
    topCenter += top[i];
  }
  bottomCenter *= 0.25;
  topCenter *= 0.25;
  const Vec_t middleCenter       = 0.5 * (bottomCenter + topCenter);
  const Precision zInset         = 0.25;
  const Precision sectionMix     = zInset / (2. * dz);
  const Precision inwardFraction = 0.05;
  const Vec_t lowerSectionCenter = bottomCenter + sectionMix * (topCenter - bottomCenter);
  const Vec_t upperSectionCenter = topCenter + sectionMix * (bottomCenter - topCenter);

  for (int i = 0; i < 4; ++i) {
    const int next    = (i + 1) % 4;
    const Vec_t point = 0.5 * (middle[i] + middle[next]);
    lateralNormal[i] =
        data.IsTwisted(i) ? data.fSurf[i].EvaluateGradient(point).Unit() : data.fSurf[i].GetPlaneNormal();
  }

  auto append = [&](const std::string &suffix, const char *topology, const std::string &incident,
                    const Vec_t &insidePoint, const Vec_t &hitPoint, ExitNormalValidity validity,
                    const std::vector<Vec_t> &acceptableNormals) {
    const Vec_t delta     = hitPoint - insidePoint;
    const Vec_t direction = delta.Unit();

    strings.emplace_back(std::string(prefix) + "_exit_normal_" + suffix);
    strings.emplace_back(incident);
    ManualEdgeCase manualCase;
    manualCase.name                 = strings[strings.size() - 2].c_str();
    manualCase.solid_case_name      = solidCase;
    manualCase.target_family_name   = "exit_normal";
    manualCase.topology             = ShapeSampleCategory::kInside;
    manualCase.point                = insidePoint;
    manualCase.direction            = direction;
    manualCase.description          = "Curated eight-vertex exit-normal topology case.";
    manualCase.hit_topology         = topology;
    manualCase.incident_surfaces    = strings.back().c_str();
    manualCase.expected_hit_point   = hitPoint;
    manualCase.expected_distance    = delta.Mag();
    manualCase.exit_normal_validity = validity;
    for (auto const &normal : acceptableNormals) {
      VECGEOM_ASSERT(manualCase.acceptable_exit_normal_count <
                     static_cast<int>(manualCase.acceptable_exit_normals.size()));
      manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = normal.Unit();
    }
    cases.push_back(manualCase);
  };

  const Vec_t lowerNormal(0., 0., -1.);
  const Vec_t upperNormal(0., 0., 1.);
  append("zmin_surface", "surface", "zmin", lowerSectionCenter, bottomCenter, ExitNormalValidity::kRequired,
         {lowerNormal});
  append("zmax_surface", "surface", "zmax", upperSectionCenter, topCenter, ExitNormalValidity::kRequired,
         {upperNormal});

  for (int face = 0; face < 4; ++face) {
    const int next             = (face + 1) % 4;
    const bool supports        = !data.IsTwisted(face);
    const std::string faceName = "lateral" + std::to_string(face);
    const Vec_t facePoint      = 0.5 * (middle[face] + middle[next]);
    append(faceName + "_surface", "surface", faceName, facePoint + inwardFraction * (middleCenter - facePoint),
           facePoint, supports ? ExitNormalValidity::kRequired : ExitNormalValidity::kForbidden,
           supports ? std::vector<Vec_t>{lateralNormal[face]} : std::vector<Vec_t>{});

    const ExitNormalValidity edgeValidity = supports ? ExitNormalValidity::kRequired : ExitNormalValidity::kOptional;
    const Vec_t lowerEdge                 = 0.5 * (bottom[face] + bottom[next]);
    const Vec_t upperEdge                 = 0.5 * (top[face] + top[next]);
    const Vec_t lowerEdgeInset            = lowerEdge + sectionMix * (upperEdge - lowerEdge);
    const Vec_t upperEdgeInset            = upperEdge + sectionMix * (lowerEdge - upperEdge);
    append("zmin_" + faceName + "_edge", "edge", "zmin+" + faceName,
           lowerEdgeInset + inwardFraction * (lowerSectionCenter - lowerEdgeInset), lowerEdge, edgeValidity,
           supports ? std::vector<Vec_t>{lowerNormal, lateralNormal[face]} : std::vector<Vec_t>{lowerNormal});
    append("zmax_" + faceName + "_edge", "edge", "zmax+" + faceName,
           upperEdgeInset + inwardFraction * (upperSectionCenter - upperEdgeInset), upperEdge, edgeValidity,
           supports ? std::vector<Vec_t>{upperNormal, lateralNormal[face]} : std::vector<Vec_t>{upperNormal});
  }

  for (int vertex = 0; vertex < 4; ++vertex) {
    const int previous         = (vertex + 3) % 4;
    const bool previousValid   = !data.IsTwisted(previous);
    const bool nextValid       = !data.IsTwisted(vertex);
    const std::string incident = "lateral" + std::to_string(previous) + "+lateral" + std::to_string(vertex);
    const ExitNormalValidity edgeValidity =
        previousValid || nextValid ? ExitNormalValidity::kOptional : ExitNormalValidity::kForbidden;
    std::vector<Vec_t> edgeNormals;
    if (previousValid) edgeNormals.push_back(lateralNormal[previous]);
    if (nextValid) edgeNormals.push_back(lateralNormal[vertex]);
    append("lateral" + std::to_string(previous) + "_lateral" + std::to_string(vertex) + "_edge", "edge", incident,
           middle[vertex] + inwardFraction * (middleCenter - middle[vertex]), middle[vertex], edgeValidity,
           edgeNormals);

    const bool allLateralSupport = previousValid && nextValid;
    const ExitNormalValidity vertexValidity =
        allLateralSupport ? ExitNormalValidity::kRequired : ExitNormalValidity::kOptional;
    std::vector<Vec_t> bottomNormals{lowerNormal};
    std::vector<Vec_t> topNormals{upperNormal};
    if (previousValid) {
      bottomNormals.push_back(lateralNormal[previous]);
      topNormals.push_back(lateralNormal[previous]);
    }
    if (nextValid) {
      bottomNormals.push_back(lateralNormal[vertex]);
      topNormals.push_back(lateralNormal[vertex]);
    }
    const Vec_t lowerVertexInset = bottom[vertex] + sectionMix * (top[vertex] - bottom[vertex]);
    const Vec_t upperVertexInset = top[vertex] + sectionMix * (bottom[vertex] - top[vertex]);
    append("zmin_lateral" + std::to_string(previous) + "_lateral" + std::to_string(vertex) + "_vertex", "vertex",
           "zmin+" + incident, lowerVertexInset + inwardFraction * (lowerSectionCenter - lowerVertexInset),
           bottom[vertex], vertexValidity, bottomNormals);
    append("zmax_lateral" + std::to_string(previous) + "_lateral" + std::to_string(vertex) + "_vertex", "vertex",
           "zmax+" + incident, upperVertexInset + inwardFraction * (upperSectionCenter - upperVertexInset), top[vertex],
           vertexValidity, topNormals);
  }
}

/** @brief Append the complete face, edge, and vertex matrix for a hollow angular sphere patch. */
inline void AppendSphereExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings)
{
  constexpr Precision rmin     = 5.;
  constexpr Precision rmax     = 20.;
  constexpr Precision sphi     = 0.2;
  constexpr Precision ephi     = 1.4;
  constexpr Precision stheta   = 0.2;
  constexpr Precision etheta   = 0.6;
  constexpr Precision rmid     = 12.5;
  constexpr Precision phimid   = 0.8;
  constexpr Precision thetamid = 0.4;
  auto append = [&](const std::string &suffix, const char *topology, const std::string &incident, const Vec_t &hitPoint,
                    int incidentCount, const std::vector<Vec_t> &outwardNormals,
                    const std::vector<Vec_t> &supportingNormals) {
    strings.emplace_back("sphere_angular_patch_exit_normal_" + suffix);
    strings.emplace_back(incident);
    ManualEdgeCase manualCase;
    manualCase.name               = strings[strings.size() - 2].c_str();
    manualCase.solid_case_name    = "sphere_angular_patch";
    manualCase.target_family_name = "exit_normal";
    manualCase.topology           = ShapeSampleCategory::kInside;
    Vec_t outwardDirection(0.);
    for (auto const &normal : outwardNormals)
      outwardDirection += normal;
    manualCase.point              = hitPoint - 0.05 * outwardDirection.Unit();
    const Vec_t delta             = hitPoint - manualCase.point;
    manualCase.direction          = delta.Unit();
    manualCase.description        = "Curated sphere exit-normal topology case.";
    manualCase.hit_topology       = topology;
    manualCase.incident_surfaces  = strings.back().c_str();
    manualCase.expected_hit_point = hitPoint;
    manualCase.expected_distance  = delta.Mag();
    manualCase.exit_normal_validity =
        supportingNormals.empty()
            ? ExitNormalValidity::kForbidden
            : (static_cast<int>(supportingNormals.size()) == incidentCount ? ExitNormalValidity::kRequired
                                                                           : ExitNormalValidity::kOptional);
    for (auto const &normal : supportingNormals)
      manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = normal.Unit();
    cases.push_back(manualCase);
  };

  auto radialNormal = [](Precision phi, Precision theta) { return SphereTopologyPoint(1., phi, theta); };
  auto phiNormal    = [](bool start) { return start ? ConePhiStartNormal(sphi) : ConePhiEndNormal(ephi); };
  auto thetaNormal  = [=](Precision phi, bool start) { return SphereThetaNormal(phi, start ? stheta : etheta, start); };

  append("outer_surface", "surface", "outer", SphereTopologyPoint(rmax, phimid, thetamid), 1,
         {radialNormal(phimid, thetamid)}, {radialNormal(phimid, thetamid)});
  append("inner_surface", "surface", "inner", SphereTopologyPoint(rmin, phimid, thetamid), 1,
         {-radialNormal(phimid, thetamid)}, {});
  append("phi_start_surface", "surface", "phi_start", SphereTopologyPoint(rmid, sphi, thetamid), 1, {phiNormal(true)},
         {phiNormal(true)});
  append("phi_end_surface", "surface", "phi_end", SphereTopologyPoint(rmid, ephi, thetamid), 1, {phiNormal(false)},
         {phiNormal(false)});
  append("theta_start_surface", "surface", "theta_start", SphereTopologyPoint(rmid, phimid, stheta), 1,
         {thetaNormal(phimid, true)}, {});
  append("theta_end_surface", "surface", "theta_end", SphereTopologyPoint(rmid, phimid, etheta), 1,
         {thetaNormal(phimid, false)}, {thetaNormal(phimid, false)});

  for (int outer = 0; outer < 2; ++outer) {
    const Precision radius = outer ? rmax : rmin;
    const char *radial     = outer ? "outer" : "inner";
    for (int end = 0; end < 2; ++end) {
      const Precision phi = end ? ephi : sphi;
      const char *phiName = end ? "phi_end" : "phi_start";
      std::vector<Vec_t> outwardNormals{phiNormal(!end),
                                        outer ? radialNormal(phi, thetamid) : -radialNormal(phi, thetamid)};
      std::vector<Vec_t> normals{phiNormal(!end)};
      if (outer) normals.push_back(outwardNormals.back());
      append(std::string(radial) + '_' + phiName + "_edge", "edge", std::string(radial) + '+' + phiName,
             SphereTopologyPoint(radius, phi, thetamid), 2, outwardNormals, normals);
    }
    for (int end = 0; end < 2; ++end) {
      const Precision theta = end ? etheta : stheta;
      const char *thetaName = end ? "theta_end" : "theta_start";
      std::vector<Vec_t> outwardNormals{outer ? radialNormal(phimid, theta) : -radialNormal(phimid, theta),
                                        thetaNormal(phimid, !end)};
      std::vector<Vec_t> normals;
      if (outer) normals.push_back(outwardNormals.front());
      if (end) normals.push_back(outwardNormals.back());
      append(std::string(radial) + '_' + thetaName + "_edge", "edge", std::string(radial) + '+' + thetaName,
             SphereTopologyPoint(radius, phimid, theta), 2, outwardNormals, normals);
    }
  }

  for (int phiEnd = 0; phiEnd < 2; ++phiEnd) {
    const Precision phi = phiEnd ? ephi : sphi;
    const char *phiName = phiEnd ? "phi_end" : "phi_start";
    for (int thetaEnd = 0; thetaEnd < 2; ++thetaEnd) {
      const Precision theta = thetaEnd ? etheta : stheta;
      const char *thetaName = thetaEnd ? "theta_end" : "theta_start";
      std::vector<Vec_t> outwardNormals{phiNormal(!phiEnd), thetaNormal(phi, !thetaEnd)};
      std::vector<Vec_t> normals{outwardNormals.front()};
      if (thetaEnd) normals.push_back(outwardNormals.back());
      append(std::string(phiName) + '_' + thetaName + "_edge", "edge", std::string(phiName) + '+' + thetaName,
             SphereTopologyPoint(rmid, phi, theta), 2, outwardNormals, normals);
    }
  }

  for (int outer = 0; outer < 2; ++outer) {
    const Precision radius = outer ? rmax : rmin;
    const char *radial     = outer ? "outer" : "inner";
    for (int phiEnd = 0; phiEnd < 2; ++phiEnd) {
      const Precision phi = phiEnd ? ephi : sphi;
      const char *phiName = phiEnd ? "phi_end" : "phi_start";
      for (int thetaEnd = 0; thetaEnd < 2; ++thetaEnd) {
        const Precision theta = thetaEnd ? etheta : stheta;
        const char *thetaName = thetaEnd ? "theta_end" : "theta_start";
        std::vector<Vec_t> outwardNormals{outer ? radialNormal(phi, theta) : -radialNormal(phi, theta),
                                          phiNormal(!phiEnd), thetaNormal(phi, !thetaEnd)};
        std::vector<Vec_t> normals{outwardNormals[1]};
        if (outer) normals.push_back(outwardNormals[0]);
        if (thetaEnd) normals.push_back(outwardNormals[2]);
        append(std::string(radial) + '_' + phiName + '_' + thetaName + "_vertex", "vertex",
               std::string(radial) + '+' + phiName + '+' + thetaName, SphereTopologyPoint(radius, phi, theta), 3,
               outwardNormals, normals);
      }
    }
  }
}

/** @brief Append every boundary surface, edge, and vertex of an Extruded test solid. */
inline void AppendExtrudedExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings,
                                          bool convex, bool simple = false)
{
  constexpr int nvertices                   = 8;
  constexpr int maxSections                 = 4;
  const int nsections                       = simple ? 2 : maxSections;
  const int nsegments                       = nsections - 1;
  std::array<Vec_t, nvertices> polygon      = {Vec_t(-3., -3., 0.),   Vec_t(-3., 3., 0.),   Vec_t(3., 3., 0.),
                                               Vec_t(3., -3., 0.),    Vec_t(1.5, -3.5, 0.), Vec_t(0.5, -3.6, 0.),
                                               Vec_t(-0.5, -3.6, 0.), Vec_t(-1.5, -3.5, 0.)};
  std::array<Vec_t, maxSections> origins    = {Vec_t(-2., 1., -4.), Vec_t(0., 0., 1.), Vec_t(0., 0., 1.5),
                                               Vec_t(2., 2., 4.)};
  std::array<Precision, maxSections> scales = {1.5, 0.5, 0.7, 0.9};
  const Vec_t lowerNormal(0., 0., -1.);
  const Vec_t upperNormal(0., 0., 1.);
  const char *solidCaseName  = simple ? (convex ? "extruded_simple_convex" : "extruded_simple_concave")
                                      : (convex ? "extruded_convex_multilayer" : "extruded_multilayer");
  const std::string caseName = solidCaseName;
  if (simple) {
    origins[0] = Vec_t(0., 0., -4.);
    origins[1] = Vec_t(0., 0., 4.);
    scales[0]  = 1.;
    scales[1]  = 1.;
  }
  if (!convex) {
    polygon[4] = Vec_t(1.5, -3., 0.);
    polygon[5] = Vec_t(1.5, 1.5, 0.);
    polygon[6] = Vec_t(-1.5, 1.5, 0.);
    polygon[7] = Vec_t(-1.5, -3., 0.);
  }

  auto vertex     = [&](int section, int index) { return origins[section] + scales[section] * polygon[index]; };
  auto sideNormal = [&](int segment, int edge) {
    const int next = (edge + 1) % nvertices;
    const Vec_t v0 = vertex(segment, next);
    const Vec_t v1 = vertex(segment, edge);
    const Vec_t v2 = vertex(segment + 1, edge);
    return Vec_t::Cross(v1 - v0, v2 - v0).Unit();
  };
  auto supports = [&](const Vec_t &point, const Vec_t &normal) {
    for (int section = 0; section < nsections; ++section)
      for (int index = 0; index < nvertices; ++index)
        if ((vertex(section, index) - point).Dot(normal) > kTolerance) return false;
    return true;
  };
  auto capCenter = [&](int section) {
    if (!convex) return origins[section] + scales[section] * Vec_t(0., 2., 0.);
    Vec_t center(0.);
    for (int index = 0; index < nvertices; ++index)
      center += vertex(section, index);
    return center / Precision(nvertices);
  };
  auto sideCenter = [&](int segment, int edge) {
    const int next = (edge + 1) % nvertices;
    return Precision(0.25) *
           (vertex(segment, edge) + vertex(segment, next) + vertex(segment + 1, edge) + vertex(segment + 1, next));
  };
  auto sideName = [](int segment, int edge) {
    return "side_s" + std::to_string(segment) + "_e" + std::to_string(edge);
  };
  auto append = [&](const std::string &suffix, const char *topology, const std::string &incident, const Vec_t &hitPoint,
                    const std::vector<Vec_t> &outwardNormals, const std::vector<Vec_t> &supportingNormals) {
    VECGEOM_ASSERT(!outwardNormals.empty());
    VECGEOM_ASSERT(supportingNormals.size() <= 3);
    Vec_t outwardDirection(0.);
    for (auto const &normal : outwardNormals)
      outwardDirection += normal;
    // Oblique cap/side normals can have a negative dot product with their
    // unweighted sum. Project into the common outward halfspaces so the
    // paired origin is strictly behind every incident face.
    for (int iteration = 0; iteration < 32; ++iteration) {
      for (auto const &normal : outwardNormals) {
        const Precision projection = outwardDirection.Dot(normal);
        if (projection < Precision(0.1)) outwardDirection += (Precision(0.1) - projection) * normal;
      }
    }
    VECGEOM_ASSERT(outwardDirection.Mag2() > 0.);

    strings.emplace_back(caseName + "_exit_normal_" + suffix);
    strings.emplace_back(incident);
    ManualEdgeCase manualCase;
    manualCase.name               = strings[strings.size() - 2].c_str();
    manualCase.solid_case_name    = solidCaseName;
    manualCase.target_family_name = "exit_normal";
    manualCase.topology           = ShapeSampleCategory::kInside;
    manualCase.point              = hitPoint - Precision(0.05) * outwardDirection.Unit();
    const Vec_t delta             = hitPoint - manualCase.point;
    manualCase.direction          = delta.Unit();
    manualCase.description        = "Curated Extruded exit-normal topology case.";
    manualCase.hit_topology       = topology;
    manualCase.incident_surfaces  = strings.back().c_str();
    manualCase.expected_hit_point = hitPoint;
    manualCase.expected_distance  = delta.Mag();
    manualCase.exit_normal_validity =
        supportingNormals.empty() ? ExitNormalValidity::kForbidden
                                  : (supportingNormals.size() == outwardNormals.size() ? ExitNormalValidity::kRequired
                                                                                       : ExitNormalValidity::kOptional);
    for (auto const &normal : supportingNormals)
      manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = normal;
    cases.push_back(manualCase);
  };
  auto appendWithSupport = [&](const std::string &suffix, const char *topology, const std::string &incident,
                               const Vec_t &hitPoint, const std::vector<Vec_t> &outwardNormals) {
    std::vector<Vec_t> supportingNormals;
    for (auto const &normal : outwardNormals)
      if (supports(hitPoint, normal)) supportingNormals.push_back(normal);
    append(suffix, topology, incident, hitPoint, outwardNormals, supportingNormals);
  };

  append("lower_cap_surface", "surface", "zmin", capCenter(0), {lowerNormal}, {lowerNormal});
  append("upper_cap_surface", "surface", "zmax", capCenter(nsections - 1), {upperNormal}, {upperNormal});
  for (int segment = 0; segment < nsegments; ++segment) {
    for (int edge = 0; edge < nvertices; ++edge) {
      const auto name   = sideName(segment, edge);
      const auto normal = sideNormal(segment, edge);
      appendWithSupport(name + "_surface", "surface", name, sideCenter(segment, edge), {normal});
    }
  }

  for (int edge = 0; edge < nvertices; ++edge) {
    const int next           = (edge + 1) % nvertices;
    const auto lowerSideName = sideName(0, edge);
    const auto upperSideName = sideName(nsegments - 1, edge);
    appendWithSupport("lower_cap_e" + std::to_string(edge) + "_edge", "edge", "zmin+" + lowerSideName,
                      Precision(0.5) * (vertex(0, edge) + vertex(0, next)), {lowerNormal, sideNormal(0, edge)});
    appendWithSupport("upper_cap_e" + std::to_string(edge) + "_edge", "edge", "zmax+" + upperSideName,
                      Precision(0.5) * (vertex(nsections - 1, edge) + vertex(nsections - 1, next)),
                      {upperNormal, sideNormal(nsegments - 1, edge)});
  }

  for (int segment = 0; segment < nsegments; ++segment) {
    for (int index = 0; index < nvertices; ++index) {
      const int previous = (index + nvertices - 1) % nvertices;
      const auto first   = sideName(segment, previous);
      const auto second  = sideName(segment, index);
      appendWithSupport("s" + std::to_string(segment) + "_v" + std::to_string(index) + "_longitudinal_edge", "edge",
                        first + "+" + second,
                        Precision(0.75) * vertex(segment, index) + Precision(0.25) * vertex(segment + 1, index),
                        {sideNormal(segment, previous), sideNormal(segment, index)});
    }
  }

  for (int section = 1; section < nsections - 1; ++section) {
    for (int edge = 0; edge < nvertices; ++edge) {
      const int next   = (edge + 1) % nvertices;
      const auto lower = sideName(section - 1, edge);
      const auto upper = sideName(section, edge);
      appendWithSupport("section" + std::to_string(section) + "_e" + std::to_string(edge) + "_kink_edge", "edge",
                        lower + "+" + upper, Precision(0.5) * (vertex(section, edge) + vertex(section, next)),
                        {sideNormal(section - 1, edge), sideNormal(section, edge)});
    }
  }

  for (int index = 0; index < nvertices; ++index) {
    const int previous = (index + nvertices - 1) % nvertices;
    appendWithSupport("lower_v" + std::to_string(index) + "_vertex", "vertex",
                      "zmin+" + sideName(0, previous) + "+" + sideName(0, index), vertex(0, index),
                      {lowerNormal, sideNormal(0, previous), sideNormal(0, index)});
    appendWithSupport("upper_v" + std::to_string(index) + "_vertex", "vertex",
                      "zmax+" + sideName(nsegments - 1, previous) + "+" + sideName(nsegments - 1, index),
                      vertex(nsections - 1, index),
                      {upperNormal, sideNormal(nsegments - 1, previous), sideNormal(nsegments - 1, index)});
  }

  for (int section = 1; section < nsections - 1; ++section) {
    for (int index = 0; index < nvertices; ++index) {
      const int previous               = (index + nvertices - 1) % nvertices;
      const std::vector<Vec_t> normals = {sideNormal(section - 1, previous), sideNormal(section - 1, index),
                                          sideNormal(section, previous), sideNormal(section, index)};
      appendWithSupport("section" + std::to_string(section) + "_v" + std::to_string(index) + "_vertex", "vertex",
                        sideName(section - 1, previous) + "+" + sideName(section - 1, index) + "+" +
                            sideName(section, previous) + "+" + sideName(section, index),
                        vertex(section, index), normals);
    }
  }
}

/** @brief Append every boundary surface, edge, and vertex of an SExtru test solid. */
inline void AppendSExtruExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings,
                                        bool circular)
{
  std::vector<Vec_t> polygon;
  const char *solidCaseName = circular ? "sextru_circular" : "sextru_concave";
  if (circular) {
    constexpr int nvertices = 20;
    polygon.reserve(nvertices);
    for (int index = 0; index < nvertices; ++index) {
      const Precision angle = index * (Precision(2.) * kPi) / nvertices;
      polygon.emplace_back(4. * std::sin(angle), 4. * std::cos(angle), 0.);
    }
  } else {
    polygon = {Vec_t(-4., -4., 0.), Vec_t(4., -4., 0.), Vec_t(4., -1., 0.),
               Vec_t(1., -1., 0.),  Vec_t(1., 4., 0.),  Vec_t(-4., 4., 0.)};
  }

  const int nvertices        = static_cast<int>(polygon.size());
  constexpr Precision lowerZ = -5.;
  constexpr Precision upperZ = 10.;
  const Vec_t lowerNormal(0., 0., -1.);
  const Vec_t upperNormal(0., 0., 1.);
  Precision signedArea = 0.;
  for (int index = 0; index < nvertices; ++index) {
    const Vec_t &first = polygon[index];
    const Vec_t &next  = polygon[(index + 1) % nvertices];
    signedArea += first.x() * next.y() - next.x() * first.y();
  }
  auto sideNormal = [&](int edge) {
    const Vec_t delta = polygon[(edge + 1) % nvertices] - polygon[edge];
    return (signedArea > 0. ? Vec_t(delta.y(), -delta.x(), 0.) : Vec_t(-delta.y(), delta.x(), 0.)).Unit();
  };
  auto vertex   = [&](int index, Precision z) { return Vec_t(polygon[index].x(), polygon[index].y(), z); };
  auto supports = [&](const Vec_t &point, const Vec_t &normal) {
    for (auto const &candidate : polygon)
      if ((candidate - point).Dot(normal) > kTolerance) return false;
    return true;
  };
  auto sideName = [](int edge) { return "side_e" + std::to_string(edge); };
  auto append = [&](const std::string &suffix, const char *topology, const std::string &incident, const Vec_t &hitPoint,
                    const std::vector<Vec_t> &outwardNormals) {
    std::vector<Vec_t> supportingNormals;
    for (auto const &normal : outwardNormals)
      if (normal.z() != 0. || supports(hitPoint, normal)) supportingNormals.push_back(normal);

    Vec_t outwardDirection(0.);
    for (auto const &normal : outwardNormals)
      outwardDirection += normal;
    for (int iteration = 0; iteration < 32; ++iteration) {
      for (auto const &normal : outwardNormals) {
        const Precision projection = outwardDirection.Dot(normal);
        if (projection < Precision(0.1)) outwardDirection += (Precision(0.1) - projection) * normal;
      }
    }

    strings.emplace_back(std::string(solidCaseName) + "_exit_normal_" + suffix);
    strings.emplace_back(incident);
    ManualEdgeCase manualCase;
    manualCase.name               = strings[strings.size() - 2].c_str();
    manualCase.solid_case_name    = solidCaseName;
    manualCase.target_family_name = "exit_normal";
    manualCase.topology           = ShapeSampleCategory::kInside;
    manualCase.point              = hitPoint - Precision(0.05) * outwardDirection.Unit();
    const Vec_t delta             = hitPoint - manualCase.point;
    manualCase.direction          = delta.Unit();
    manualCase.description        = "Curated SExtru exit-normal topology case.";
    manualCase.hit_topology       = topology;
    manualCase.incident_surfaces  = strings.back().c_str();
    manualCase.expected_hit_point = hitPoint;
    manualCase.expected_distance  = delta.Mag();
    manualCase.exit_normal_validity =
        supportingNormals.empty() ? ExitNormalValidity::kForbidden
                                  : (supportingNormals.size() == outwardNormals.size() ? ExitNormalValidity::kRequired
                                                                                       : ExitNormalValidity::kOptional);
    for (auto const &normal : supportingNormals)
      manualCase.acceptable_exit_normals[manualCase.acceptable_exit_normal_count++] = normal;
    cases.push_back(manualCase);
  };

  append("lower_cap_surface", "surface", "zmin", Vec_t(0., 0., lowerZ), {lowerNormal});
  append("upper_cap_surface", "surface", "zmax", Vec_t(0., 0., upperZ), {upperNormal});
  for (int edge = 0; edge < nvertices; ++edge) {
    const int next     = (edge + 1) % nvertices;
    const Vec_t middle = Precision(0.5) * (polygon[edge] + polygon[next]);
    append(sideName(edge) + "_surface", "surface", sideName(edge), Vec_t(middle.x(), middle.y(), 2.5),
           {sideNormal(edge)});
    append("lower_cap_e" + std::to_string(edge) + "_edge", "edge", "zmin+" + sideName(edge),
           Vec_t(middle.x(), middle.y(), lowerZ), {lowerNormal, sideNormal(edge)});
    append("upper_cap_e" + std::to_string(edge) + "_edge", "edge", "zmax+" + sideName(edge),
           Vec_t(middle.x(), middle.y(), upperZ), {upperNormal, sideNormal(edge)});
  }
  for (int index = 0; index < nvertices; ++index) {
    const int previous              = (index + nvertices - 1) % nvertices;
    const std::string incidentSides = sideName(previous) + "+" + sideName(index);
    const std::vector<Vec_t> sideNormals{sideNormal(previous), sideNormal(index)};
    append("v" + std::to_string(index) + "_vertical_edge", "edge", incidentSides, vertex(index, 2.5), sideNormals);
    append("lower_v" + std::to_string(index) + "_vertex", "vertex", "zmin+" + incidentSides, vertex(index, lowerZ),
           {lowerNormal, sideNormals[0], sideNormals[1]});
    append("upper_v" + std::to_string(index) + "_vertex", "vertex", "zmax+" + incidentSides, vertex(index, upperZ),
           {upperNormal, sideNormals[0], sideNormals[1]});
  }
}

/// @brief Cover all faces, edges and vertices of the indented tessellated tetrahedron.
inline void AppendTessellatedExitNormalCases(std::vector<ManualEdgeCase> &cases, std::vector<std::string> &strings)
{
  const std::array<Vec_t, 5> vertices            = {Vec_t(1., 1., 1.), Vec_t(-1., -1., 1.), Vec_t(-1., 1., -1.),
                                                    Vec_t(1., -1., -1.), Vec_t(0., 0., 0.)};
  const std::array<Vec_t, 6> normals             = {Vec_t(-1., 1., 0.).Unit(),   Vec_t(0., 1., 1.).Unit(),
                                                    Vec_t(-1., 0., 1.).Unit(),   Vec_t(1., -1., 1.).Unit(),
                                                    Vec_t(-1., -1., -1.).Unit(), Vec_t(1., 1., -1.).Unit()};
  const std::array<std::array<int, 3>, 6> facets = {
      std::array<int, 3>{0, 4, 1}, {1, 4, 2}, {2, 4, 0}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
  const std::array<const char *, 6> names = {"aeb", "bec", "cea", "outer_ab", "outer_bc", "outer_ca"};
  auto append = [&](std::string const &suffix, const char *topology, Vec_t hit, std::initializer_list<int> incident) {
    Vec_t outward(0.);
    std::vector<Vec_t> supports;
    std::string surfaces;
    for (int f : incident) {
      outward += normals[f];
      if (f >= 3) supports.push_back(normals[f]);
      if (!surfaces.empty()) surfaces += "+";
      surfaces += names[f];
    }
    // All incident half-spaces must see an outward ray, including reentrant edges.
    for (int iteration = 0; iteration < 32; ++iteration)
      for (int f : incident) {
        Precision projection = outward.Dot(normals[f]);
        if (projection < .1) outward += (.1 - projection) * normals[f];
      }
    outward = outward.Unit();
    // The exit-normal checker also replays the propagated surface start.
    strings.emplace_back("tessellated_indented_tetrahedron_exit_normal_" + suffix);
    strings.emplace_back(surfaces);
    ManualEdgeCase c;
    c.name                 = strings[strings.size() - 2].c_str();
    c.solid_case_name      = "tessellated_indented_tetrahedron";
    c.target_family_name   = "exit_normal";
    c.topology             = ShapeSampleCategory::kInside;
    c.point                = hit - .05 * outward;
    c.direction            = outward;
    c.description          = "Tessellated supporting and non-supporting boundary topology.";
    c.hit_topology         = topology;
    c.incident_surfaces    = strings.back().c_str();
    c.expected_hit_point   = hit;
    c.expected_distance    = .05;
    c.exit_normal_validity = supports.empty() ? ExitNormalValidity::kForbidden
                                              : (supports.size() == incident.size() ? ExitNormalValidity::kRequired
                                                                                    : ExitNormalValidity::kOptional);
    for (auto const &n : supports)
      c.acceptable_exit_normals[c.acceptable_exit_normal_count++] = n;
    cases.push_back(c);
  };
  for (int f = 0; f < 6; ++f) {
    auto const &v = facets[f];
    append(names[f], "surface", (vertices[v[0]] + vertices[v[1]] + vertices[v[2]]) / 3., {f});
  }
  const std::array<std::array<int, 4>, 9> edges = {std::array<int, 4>{0, 1, 0, 3},
                                                   {1, 2, 1, 4},
                                                   {2, 0, 2, 5},
                                                   {0, 4, 0, 2},
                                                   {1, 4, 0, 1},
                                                   {2, 4, 1, 2},
                                                   {0, 3, 3, 5},
                                                   {1, 3, 3, 4},
                                                   {2, 3, 4, 5}};
  for (size_t i = 0; i < edges.size(); ++i) {
    auto const &e = edges[i];
    append("edge_" + std::to_string(i), "edge", .5 * (vertices[e[0]] + vertices[e[1]]), {e[2], e[3]});
  }
  append("a_vertex", "vertex", vertices[0], {0, 2, 3, 5});
  append("b_vertex", "vertex", vertices[1], {0, 1, 3, 4});
  append("c_vertex", "vertex", vertices[2], {1, 2, 4, 5});
  append("d_vertex", "vertex", vertices[3], {3, 4, 5});
  append("e_vertex", "vertex", vertices[4], {0, 1, 2});
}

/** @brief Append representative MultiUnion exits and global support-plane cases. */
inline void AppendMultiUnionExitNormalCases(std::vector<ManualEdgeCase> &cases)
{
  static std::vector<std::string> names;
  names.reserve(26);
  // Cover every face, edge and vertex of the single-component forwarding path.
  for (int x : {-1, 0, 1}) {
    for (int y : {-1, 0, 1}) {
      for (int z : {-1, 0, 1}) {
        const int count = (x != 0) + (y != 0) + (z != 0);
        if (!count) continue;
        names.push_back("multiunion_single_box_" + std::to_string(x) + "_" + std::to_string(y) + "_" +
                        std::to_string(z));
        auto entry =
            MakeExitNormalCase(names.back().c_str(), "multiunion_single_box",
                               count == 1   ? "surface"
                               : count == 2 ? "edge"
                                            : "vertex",
                               "component_box", Vec_t(0.), Vec_t(3. * x, 4. * y, 5. * z), ExitNormalValidity::kRequired,
                               {}, "A single component preserves the selected incident supporting plane.");
        if (x) entry.acceptable_exit_normals[entry.acceptable_exit_normal_count++] = Vec_t(x, 0., 0.);
        if (y) entry.acceptable_exit_normals[entry.acceptable_exit_normal_count++] = Vec_t(0., y, 0.);
        if (z) entry.acceptable_exit_normals[entry.acceptable_exit_normal_count++] = Vec_t(0., 0., z);
        cases.push_back(entry);
      }
    }
  }
  const Vec_t positiveX(1., 0., 0.);
  const Vec_t positiveY(0., 1., 0.);
  const Vec_t positiveZ(0., 0., 1.);

  cases.push_back(MakeExitNormalCase("multiunion_boxes_right_xmax_surface", "multiunion_boxes", "surface", "right_xmax",
                                     Vec_t(4., 0., 0.), Vec_t(7., 0., 0.), ExitNormalValidity::kRequired, {positiveX},
                                     "The rightmost component plane supports the complete union."));
  cases.push_back(MakeExitNormalCase("multiunion_boxes_right_xmax_ymax_edge", "multiunion_boxes", "edge",
                                     "right_xmax+right_ymax", Vec_t(4., 0., 0.), Vec_t(7., 3., 0.),
                                     ExitNormalValidity::kRequired, {positiveX},
                                     "The selected +x edge plane supports the complete union."));
  cases.push_back(MakeExitNormalCase("multiunion_boxes_upper_vertex", "multiunion_boxes", "vertex",
                                     "upper_xmax+upper_ymax+upper_zmax", Vec_t(0., 3.5, 0.), Vec_t(1.5, 5., 6.),
                                     ExitNormalValidity::kRequired, {positiveY, positiveZ},
                                     "A supporting incident plane is returned at the upper component vertex."));
  cases.push_back(MakeExitNormalCase("multiunion_boxes_overlap_chain_surface", "multiunion_boxes", "surface",
                                     "right_xmax_after_overlap", Vec_t(0.), Vec_t(7., 0., 0.),
                                     ExitNormalValidity::kRequired, {positiveX},
                                     "The final component hit survives traversal across an overlap chain."));
  cases.push_back(MakeExitNormalCase("multiunion_boxes_left_ymax_nonsupporting", "multiunion_boxes", "surface",
                                     "left_ymax", Vec_t(-4., 0., 0.), Vec_t(-4., 3., 0.),
                                     ExitNormalValidity::kForbidden, {},
                                     "The exposed component plane cuts through components extending to larger y."));
}

/** @brief Append Boolean exit topologies with independently known supporting planes. */
inline void AppendBooleanExitNormalCases(std::vector<ManualEdgeCase> &cases)
{
  static std::vector<std::string> names;
  names.reserve(52);
  // Exhaust the six outer faces, twelve edges and eight vertices, including
  // intersection boundaries selected from different operands.
  for (bool subtraction : {false, true}) {
    const char *profile = subtraction ? "boolean_subtraction_box_tube" : "boolean_intersection_boxes";
    const Vec_t size    = subtraction ? Vec_t(10.) : Vec_t(3., 3., 4.);
    for (int x : {-1, 0, 1}) {
      for (int y : {-1, 0, 1}) {
        for (int z : {-1, 0, 1}) {
          const int count = (x != 0) + (y != 0) + (z != 0);
          if (!count) continue;
          names.push_back(std::string(profile) + "_exit_" + std::to_string(x) + "_" + std::to_string(y) + "_" +
                          std::to_string(z));
          const Vec_t hit(size.x() * x, size.y() * y, size.z() * z);
          auto entry =
              MakeExitNormalCase(names.back().c_str(), profile,
                                 count == 1   ? "surface"
                                 : count == 2 ? "edge"
                                              : "vertex",
                                 "outer_box", subtraction ? 0.99 * hit : Vec_t(0.), hit, ExitNormalValidity::kRequired,
                                 {}, "Every incident outer plane supports the complete Boolean result.");
          if (x) entry.acceptable_exit_normals[entry.acceptable_exit_normal_count++] = Vec_t(x, 0., 0.);
          if (y) entry.acceptable_exit_normals[entry.acceptable_exit_normal_count++] = Vec_t(0., y, 0.);
          if (z) entry.acceptable_exit_normals[entry.acceptable_exit_normal_count++] = Vec_t(0., 0., z);
          cases.push_back(entry);
        }
      }
    }
  }
  const Vec_t positiveX(1., 0., 0.), positiveY(0., 1., 0.), positiveZ(0., 0., 1.);
  // Union support is deliberately optional; an exposed plane cutting through
  // the other operand is forbidden.
  cases.push_back(MakeExitNormalCase("boolean_union_offset_boxes_left_xmax_surface", "boolean_union_offset_boxes",
                                     "surface", "left_xmax", Vec_t(0., 4., 0.), Vec_t(5., 4., 0.),
                                     ExitNormalValidity::kOptional, {positiveX},
                                     "The left +x plane supports both operands of the union."));
  cases.push_back(MakeExitNormalCase("boolean_union_offset_boxes_left_xmax_ymax_edge", "boolean_union_offset_boxes",
                                     "edge", "left_xmax+left_ymax", Vec_t(0.), Vec_t(5., 5., 0.),
                                     ExitNormalValidity::kOptional, {positiveX, positiveY},
                                     "Both incident planes support the complete union."));
  cases.push_back(MakeExitNormalCase("boolean_union_offset_boxes_right_ymax_surface", "boolean_union_offset_boxes",
                                     "surface", "right_ymax", Vec_t(-2.5, 0., 10.), Vec_t(-2.5, 2., 10.),
                                     ExitNormalValidity::kForbidden, {},
                                     "The exposed right +y plane cuts through the left operand."));
  cases.push_back(MakeExitNormalCase("boolean_union_offset_boxes_right_ymax_zmax_edge", "boolean_union_offset_boxes",
                                     "edge", "right_ymax+right_zmax", Vec_t(-2.5, 0., 3.5), Vec_t(-2.5, 2., 13.5),
                                     ExitNormalValidity::kOptional, {positiveZ},
                                     "The right +z plane supports the union at this mixed-validity edge."));
  cases.push_back(MakeExitNormalCase("boolean_union_offset_boxes_right_vertex", "boolean_union_offset_boxes", "vertex",
                                     "right_xmax+right_ymax+right_zmax", Vec_t(-2.5, 0., 3.5), Vec_t(-0.5, 2., 13.5),
                                     ExitNormalValidity::kOptional, {positiveZ},
                                     "Only the incident +z plane supports the whole union."));
  cases.push_back(MakeExitNormalCase("boolean_intersection_box_tube_outer_surface", "boolean_intersection_box_tube",
                                     "surface", "tube_outer", Vec_t(3., 0., 0.), Vec_t(4., 0., 0.),
                                     ExitNormalValidity::kRequired, {positiveX},
                                     "The tube outer tangent plane supports the intersection."));
  cases.push_back(MakeExitNormalCase("boolean_intersection_box_tube_inner_surface", "boolean_intersection_box_tube",
                                     "surface", "tube_inner", Vec_t(3., 0., 0.), Vec_t(2., 0., 0.),
                                     ExitNormalValidity::kForbidden, {},
                                     "The inner tangent plane does not support the intersection."));
  for (int sign : {-1, 1}) {
    // Each disconnected cap/rim is covered, including tied mixed-validity exits.
    const char *cap    = sign > 0 ? "boolean_intersection_cap_top" : "boolean_intersection_cap_bottom";
    const char *outer  = sign > 0 ? "boolean_intersection_outer_top_rim" : "boolean_intersection_outer_bottom_rim";
    const char *inner  = sign > 0 ? "boolean_intersection_inner_top_rim" : "boolean_intersection_inner_bottom_rim";
    const Vec_t normal = sign * positiveZ;
    cases.push_back(MakeExitNormalCase(cap, "boolean_intersection_box_tube", "surface", "box_cap", Vec_t(3., 0., 0.),
                                       Vec_t(3., 0., 5. * sign), ExitNormalValidity::kRequired, {normal},
                                       "The clipping cap supports the intersection."));
    cases.push_back(MakeExitNormalCase(outer, "boolean_intersection_box_tube", "edge", "tube_outer+box_cap",
                                       Vec_t(3., 0., 0.), Vec_t(4., 0., 5. * sign), ExitNormalValidity::kRequired,
                                       {positiveX, normal}, "Either incident plane supports this outer rim."));
    cases.push_back(MakeExitNormalCase(inner, "boolean_intersection_box_tube", "edge", "tube_inner+box_cap",
                                       Vec_t(3., 0., 0.), Vec_t(2., 0., 5. * sign), ExitNormalValidity::kRequired,
                                       {normal}, "The cap remains supporting at the non-supporting inner rim."));
    cases.push_back(MakeExitNormalCase(
        sign > 0 ? "boolean_subtraction_opening_top" : "boolean_subtraction_opening_bottom",
        "boolean_subtraction_box_tube", "edge", "cavity+box_cap", Vec_t(0., -2.5, 0.), Vec_t(-0.25, -2.5, 10. * sign),
        ExitNormalValidity::kRequired, {normal}, "The host cap supports the solid at either cavity opening."));
  }
  cases.push_back(MakeExitNormalCase("boolean_subtraction_box_tube_cavity_surface", "boolean_subtraction_box_tube",
                                     "surface", "right_outer_inverted", Vec_t(0., -2.5, 0.), Vec_t(-0.25, -2.5, 0.),
                                     ExitNormalValidity::kForbidden, {},
                                     "A cylindrical cavity tangent does not support the subtraction."));
}

/**
 * @brief Return the full curated manual edge-case registry.
 */
inline const std::vector<ManualEdgeCase> &GetManualEdgeCases()
{
  const Vec_t boxInterior(0., 0., 0.);
  const Vec_t boxPositiveX(1., 0., 0.);
  const Vec_t boxNegativeX(-1., 0., 0.);
  const Vec_t boxPositiveY(0., 1., 0.);
  const Vec_t boxNegativeY(0., -1., 0.);
  const Vec_t boxPositiveZ(0., 0., 1.);
  const Vec_t boxNegativeZ(0., 0., -1.);
  const Vec_t trdInterior(0., 0., 0.);
  const Vec_t trdPositiveX     = Vec_t(1., 0., -0.125).Unit();
  const Vec_t trdNegativeX     = Vec_t(-1., 0., -0.125).Unit();
  const Vec_t trdPositiveY     = Vec_t(0., 1., -0.25).Unit();
  const Vec_t trdNegativeY     = Vec_t(0., -1., -0.25).Unit();
  const Precision conePhiStart = 0.35;
  const Precision conePhiEnd   = 0.36;
  const Precision conePhiMid   = 0.355;
  const Vec_t coneInterior     = ConeTopologyPoint(3.5, conePhiMid, 0.);
  const Vec_t lowerNormal(0., 0., -1.);
  const Vec_t upperNormal(0., 0., 1.);
  const Vec_t phiStartNormal      = ConePhiStartNormal(conePhiStart);
  const Vec_t phiEndNormal        = ConePhiEndNormal(conePhiEnd);
  const Precision tubePhiStart    = vecgeom::kPi / 5.;
  const Precision tubePhiEnd      = tubePhiStart + 0.01;
  const Precision tubePhiMid      = 0.5 * (tubePhiStart + tubePhiEnd);
  const Vec_t tubeInterior        = ConeTopologyPoint(7.5, tubePhiMid, 0.);
  const Vec_t tubeOuterNormal     = ConeTopologyPoint(1., tubePhiMid, 0.);
  const Vec_t tubePhiStartNormal  = ConePhiStartNormal(tubePhiStart);
  const Vec_t tubePhiEndNormal    = ConePhiEndNormal(tubePhiEnd);
  const Precision cutTubePhiStart = 0.;
  const Precision cutTubePhiEnd   = 2. * vecgeom::kPi / 3.;
  const Precision cutTubePhiMid   = vecgeom::kPi / 3.;
  const Vec_t cutTubeBottomNormal(std::sin(3. * vecgeom::kPi / 4.) * std::cos(vecgeom::kPi / 3.),
                                  std::sin(3. * vecgeom::kPi / 4.) * std::sin(vecgeom::kPi / 3.),
                                  std::cos(3. * vecgeom::kPi / 4.));
  const Vec_t cutTubeTopNormal(std::sin(vecgeom::kPi / 4.) * std::cos(2. * vecgeom::kPi / 3.),
                               std::sin(vecgeom::kPi / 4.) * std::sin(2. * vecgeom::kPi / 3.),
                               std::cos(vecgeom::kPi / 4.));
  const Vec_t cutTubeInterior         = ConeTopologyPoint(4., cutTubePhiMid, 0.);
  const Vec_t cutTubeOuterNormal      = ConeTopologyPoint(1., cutTubePhiMid, 0.);
  const Vec_t cutTubePhiStartNormal   = ConePhiStartNormal(cutTubePhiStart);
  const Vec_t cutTubePhiEndNormal     = ConePhiEndNormal(cutTubePhiEnd);
  const Vec_t cutTubeInnerStartOrigin = ConeTopologyPoint(4., cutTubePhiStart, 0.) - cutTubePhiStartNormal;
  const Vec_t cutTubeInnerEndOrigin   = ConeTopologyPoint(4., cutTubePhiEnd, 0.) - cutTubePhiEndNormal;

  const Precision polyconePhiStart     = 0.2;
  const Precision polyconePhiEnd       = 2.2;
  const Precision polyconePhiMid       = 1.2;
  const Vec_t polyconeInterior         = ConeTopologyPoint(10., polyconePhiMid, 10.);
  const Vec_t polyconePhiStartNormal   = ConePhiStartNormal(polyconePhiStart);
  const Vec_t polyconePhiEndNormal     = ConePhiEndNormal(polyconePhiEnd);
  const Vec_t polyconeOuterMidNormal   = ConeTopologyPoint(1., polyconePhiMid, 0.);
  const Vec_t polyconeOuterStartNormal = ConeTopologyPoint(1., polyconePhiStart, 0.);
  const Vec_t polyconeOuterEndNormal   = ConeTopologyPoint(1., polyconePhiEnd, 0.);

  const Precision polyhedronPhiStart     = 0.2;
  const Precision polyhedronPhiEnd       = 1.4;
  const Precision polyhedronFacetPhi     = 0.65;
  const Precision polyhedronNextFacetPhi = 0.95;
  const Precision polyhedronSeamPhi      = 0.8;
  const Precision polyhedronHalfSidePhi  = 0.15;
  const Vec_t polyhedronInterior         = ConeTopologyPoint(10., polyhedronFacetPhi, 10.);
  const Vec_t polyhedronOuterNormal      = ConeTopologyPoint(1., polyhedronFacetPhi, 0.);
  const Vec_t polyhedronNextOuterNormal  = ConeTopologyPoint(1., polyhedronNextFacetPhi, 0.);
  const Vec_t polyhedronPhiStartNormal   = ConePhiStartNormal(polyhedronPhiStart);
  const Vec_t polyhedronPhiEndNormal     = ConePhiEndNormal(polyhedronPhiEnd);

  static const std::vector<ManualEdgeCase> cases = {
      // Box
      {"box_surface_grazing_positive_x", "box", "surface", ShapeSampleCategory::kSurface, Vec_t(10., 0., 0.),
       Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0., "Smooth +X face grazing ray on the box surface."},
      {"box_surface_entering_positive_x", "box", "contracts", ShapeSampleCategory::kSurface, Vec_t(10., 0., 0.),
       Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Surface entering ray on the +X box face for convention checks."},
      {"box_surface_normal_positive_x", "box", "normals", ShapeSampleCategory::kSurface, Vec_t(10., 0., 0.),
       Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0., "Surface normal check on the +X box face."},
      {"box_inside_exit_positive_x", "box", "distance_to_out", ShapeSampleCategory::kInside, Vec_t(0., 0., 0.),
       Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0., "Inside radial exit ray towards the +X box face."},
      {"box_outside_entry_positive_x", "box", "distance_to_in", ShapeSampleCategory::kOutside, Vec_t(12., 0., 0.),
       Vec_t(0., 0., 0.), true, Vec_t(0., 0., 0.), 0., "Outside entry ray targeting the box center from +X."},
      {"box_inside_safety_positive_x", "box", "safeties", ShapeSampleCategory::kInside, Vec_t(0., 0., 0.),
       Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0., "Inside safety check paired with a +X exit ray in the box."},
      {"box_outside_hit_consistency_positive_x", "box", "hit_consistency", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 0.), Vec_t(0., 0., 0.), true, Vec_t(0., 0., 0.), 0.,
       "Outside -> inside propagated hit-consistency ray for the box."},

      // Box DistanceToOut exit-normal contract. These rays cover all six
      // faces, all twelve edges, and all eight vertices.
      MakeExitNormalCase("box_exit_normal_positive_x_surface", "box", "surface", "xmax", boxInterior,
                         Vec_t(10., 0., 0.), ExitNormalValidity::kRequired, {boxPositiveX},
                         "Exit through the interior of the +X face."),
      MakeExitNormalCase("box_exit_normal_negative_x_surface", "box", "surface", "xmin", boxInterior,
                         Vec_t(-10., 0., 0.), ExitNormalValidity::kRequired, {boxNegativeX},
                         "Exit through the interior of the -X face."),
      MakeExitNormalCase("box_exit_normal_positive_y_surface", "box", "surface", "ymax", boxInterior,
                         Vec_t(0., 15., 0.), ExitNormalValidity::kRequired, {boxPositiveY},
                         "Exit through the interior of the +Y face."),
      MakeExitNormalCase("box_exit_normal_negative_y_surface", "box", "surface", "ymin", boxInterior,
                         Vec_t(0., -15., 0.), ExitNormalValidity::kRequired, {boxNegativeY},
                         "Exit through the interior of the -Y face."),
      MakeExitNormalCase("box_exit_normal_positive_z_surface", "box", "surface", "zmax", boxInterior,
                         Vec_t(0., 0., 20.), ExitNormalValidity::kRequired, {boxPositiveZ},
                         "Exit through the interior of the +Z face."),
      MakeExitNormalCase("box_exit_normal_negative_z_surface", "box", "surface", "zmin", boxInterior,
                         Vec_t(0., 0., -20.), ExitNormalValidity::kRequired, {boxNegativeZ},
                         "Exit through the interior of the -Z face."),

      MakeExitNormalCase("box_exit_normal_positive_x_positive_y_edge", "box", "edge", "xmax+ymax", boxInterior,
                         Vec_t(10., 15., 0.), ExitNormalValidity::kRequired, {boxPositiveX, boxPositiveY},
                         "Exit on the +X/+Y edge."),
      MakeExitNormalCase("box_exit_normal_positive_x_negative_y_edge", "box", "edge", "xmax+ymin", boxInterior,
                         Vec_t(10., -15., 0.), ExitNormalValidity::kRequired, {boxPositiveX, boxNegativeY},
                         "Exit on the +X/-Y edge."),
      MakeExitNormalCase("box_exit_normal_negative_x_positive_y_edge", "box", "edge", "xmin+ymax", boxInterior,
                         Vec_t(-10., 15., 0.), ExitNormalValidity::kRequired, {boxNegativeX, boxPositiveY},
                         "Exit on the -X/+Y edge."),
      MakeExitNormalCase("box_exit_normal_negative_x_negative_y_edge", "box", "edge", "xmin+ymin", boxInterior,
                         Vec_t(-10., -15., 0.), ExitNormalValidity::kRequired, {boxNegativeX, boxNegativeY},
                         "Exit on the -X/-Y edge."),
      MakeExitNormalCase("box_exit_normal_positive_x_positive_z_edge", "box", "edge", "xmax+zmax", boxInterior,
                         Vec_t(10., 0., 20.), ExitNormalValidity::kRequired, {boxPositiveX, boxPositiveZ},
                         "Exit on the +X/+Z edge."),
      MakeExitNormalCase("box_exit_normal_positive_x_negative_z_edge", "box", "edge", "xmax+zmin", boxInterior,
                         Vec_t(10., 0., -20.), ExitNormalValidity::kRequired, {boxPositiveX, boxNegativeZ},
                         "Exit on the +X/-Z edge."),
      MakeExitNormalCase("box_exit_normal_negative_x_positive_z_edge", "box", "edge", "xmin+zmax", boxInterior,
                         Vec_t(-10., 0., 20.), ExitNormalValidity::kRequired, {boxNegativeX, boxPositiveZ},
                         "Exit on the -X/+Z edge."),
      MakeExitNormalCase("box_exit_normal_negative_x_negative_z_edge", "box", "edge", "xmin+zmin", boxInterior,
                         Vec_t(-10., 0., -20.), ExitNormalValidity::kRequired, {boxNegativeX, boxNegativeZ},
                         "Exit on the -X/-Z edge."),
      MakeExitNormalCase("box_exit_normal_positive_y_positive_z_edge", "box", "edge", "ymax+zmax", boxInterior,
                         Vec_t(0., 15., 20.), ExitNormalValidity::kRequired, {boxPositiveY, boxPositiveZ},
                         "Exit on the +Y/+Z edge."),
      MakeExitNormalCase("box_exit_normal_positive_y_negative_z_edge", "box", "edge", "ymax+zmin", boxInterior,
                         Vec_t(0., 15., -20.), ExitNormalValidity::kRequired, {boxPositiveY, boxNegativeZ},
                         "Exit on the +Y/-Z edge."),
      MakeExitNormalCase("box_exit_normal_negative_y_positive_z_edge", "box", "edge", "ymin+zmax", boxInterior,
                         Vec_t(0., -15., 20.), ExitNormalValidity::kRequired, {boxNegativeY, boxPositiveZ},
                         "Exit on the -Y/+Z edge."),
      MakeExitNormalCase("box_exit_normal_negative_y_negative_z_edge", "box", "edge", "ymin+zmin", boxInterior,
                         Vec_t(0., -15., -20.), ExitNormalValidity::kRequired, {boxNegativeY, boxNegativeZ},
                         "Exit on the -Y/-Z edge."),

      MakeExitNormalCase("box_exit_normal_positive_x_positive_y_positive_z_vertex", "box", "vertex", "xmax+ymax+zmax",
                         boxInterior, Vec_t(10., 15., 20.), ExitNormalValidity::kRequired,
                         {boxPositiveX, boxPositiveY, boxPositiveZ}, "Exit on the +X/+Y/+Z vertex."),
      MakeExitNormalCase("box_exit_normal_positive_x_positive_y_negative_z_vertex", "box", "vertex", "xmax+ymax+zmin",
                         boxInterior, Vec_t(10., 15., -20.), ExitNormalValidity::kRequired,
                         {boxPositiveX, boxPositiveY, boxNegativeZ}, "Exit on the +X/+Y/-Z vertex."),
      MakeExitNormalCase("box_exit_normal_positive_x_negative_y_positive_z_vertex", "box", "vertex", "xmax+ymin+zmax",
                         boxInterior, Vec_t(10., -15., 20.), ExitNormalValidity::kRequired,
                         {boxPositiveX, boxNegativeY, boxPositiveZ}, "Exit on the +X/-Y/+Z vertex."),
      MakeExitNormalCase("box_exit_normal_positive_x_negative_y_negative_z_vertex", "box", "vertex", "xmax+ymin+zmin",
                         boxInterior, Vec_t(10., -15., -20.), ExitNormalValidity::kRequired,
                         {boxPositiveX, boxNegativeY, boxNegativeZ}, "Exit on the +X/-Y/-Z vertex."),
      MakeExitNormalCase("box_exit_normal_negative_x_positive_y_positive_z_vertex", "box", "vertex", "xmin+ymax+zmax",
                         boxInterior, Vec_t(-10., 15., 20.), ExitNormalValidity::kRequired,
                         {boxNegativeX, boxPositiveY, boxPositiveZ}, "Exit on the -X/+Y/+Z vertex."),
      MakeExitNormalCase("box_exit_normal_negative_x_positive_y_negative_z_vertex", "box", "vertex", "xmin+ymax+zmin",
                         boxInterior, Vec_t(-10., 15., -20.), ExitNormalValidity::kRequired,
                         {boxNegativeX, boxPositiveY, boxNegativeZ}, "Exit on the -X/+Y/-Z vertex."),
      MakeExitNormalCase("box_exit_normal_negative_x_negative_y_positive_z_vertex", "box", "vertex", "xmin+ymin+zmax",
                         boxInterior, Vec_t(-10., -15., 20.), ExitNormalValidity::kRequired,
                         {boxNegativeX, boxNegativeY, boxPositiveZ}, "Exit on the -X/-Y/+Z vertex."),
      MakeExitNormalCase("box_exit_normal_negative_x_negative_y_negative_z_vertex", "box", "vertex", "xmin+ymin+zmin",
                         boxInterior, Vec_t(-10., -15., -20.), ExitNormalValidity::kRequired,
                         {boxNegativeX, boxNegativeY, boxNegativeZ}, "Exit on the -X/-Y/-Z vertex."),

      // General Trd DistanceToOut exit-normal contract. These rays cover all
      // six faces, twelve edges, and eight vertices of trd_increasing_xy.
      MakeExitNormalCase("trd_exit_normal_xmax_surface", "trd_increasing_xy", "surface", "xmax", trdInterior,
                         Vec_t(15., 0., 0.), ExitNormalValidity::kRequired, {trdPositiveX},
                         "Exit through the interior of the +X sloped face."),
      MakeExitNormalCase("trd_exit_normal_xmin_surface", "trd_increasing_xy", "surface", "xmin", trdInterior,
                         Vec_t(-15., 0., 0.), ExitNormalValidity::kRequired, {trdNegativeX},
                         "Exit through the interior of the -X sloped face."),
      MakeExitNormalCase("trd_exit_normal_ymax_surface", "trd_increasing_xy", "surface", "ymax", trdInterior,
                         Vec_t(0., 30., 0.), ExitNormalValidity::kRequired, {trdPositiveY},
                         "Exit through the interior of the +Y sloped face."),
      MakeExitNormalCase("trd_exit_normal_ymin_surface", "trd_increasing_xy", "surface", "ymin", trdInterior,
                         Vec_t(0., -30., 0.), ExitNormalValidity::kRequired, {trdNegativeY},
                         "Exit through the interior of the -Y sloped face."),
      MakeExitNormalCase("trd_exit_normal_zmax_surface", "trd_increasing_xy", "surface", "zmax", trdInterior,
                         Vec_t(0., 0., 40.), ExitNormalValidity::kRequired, {boxPositiveZ},
                         "Exit through the interior of the upper end cap."),
      MakeExitNormalCase("trd_exit_normal_zmin_surface", "trd_increasing_xy", "surface", "zmin", trdInterior,
                         Vec_t(0., 0., -40.), ExitNormalValidity::kRequired, {boxNegativeZ},
                         "Exit through the interior of the lower end cap."),

      MakeExitNormalCase("trd_exit_normal_xmax_ymax_edge", "trd_increasing_xy", "edge", "xmax+ymax", trdInterior,
                         Vec_t(15., 30., 0.), ExitNormalValidity::kRequired, {trdPositiveX, trdPositiveY},
                         "Exit on the +X/+Y lateral edge."),
      MakeExitNormalCase("trd_exit_normal_xmax_ymin_edge", "trd_increasing_xy", "edge", "xmax+ymin", trdInterior,
                         Vec_t(15., -30., 0.), ExitNormalValidity::kRequired, {trdPositiveX, trdNegativeY},
                         "Exit on the +X/-Y lateral edge."),
      MakeExitNormalCase("trd_exit_normal_xmin_ymax_edge", "trd_increasing_xy", "edge", "xmin+ymax", trdInterior,
                         Vec_t(-15., 30., 0.), ExitNormalValidity::kRequired, {trdNegativeX, trdPositiveY},
                         "Exit on the -X/+Y lateral edge."),
      MakeExitNormalCase("trd_exit_normal_xmin_ymin_edge", "trd_increasing_xy", "edge", "xmin+ymin", trdInterior,
                         Vec_t(-15., -30., 0.), ExitNormalValidity::kRequired, {trdNegativeX, trdNegativeY},
                         "Exit on the -X/-Y lateral edge."),
      MakeExitNormalCase("trd_exit_normal_xmax_zmax_edge", "trd_increasing_xy", "edge", "xmax+zmax", trdInterior,
                         Vec_t(20., 0., 40.), ExitNormalValidity::kRequired, {trdPositiveX, boxPositiveZ},
                         "Exit on the +X/upper-cap edge."),
      MakeExitNormalCase("trd_exit_normal_xmax_zmin_edge", "trd_increasing_xy", "edge", "xmax+zmin", trdInterior,
                         Vec_t(10., 0., -40.), ExitNormalValidity::kRequired, {trdPositiveX, boxNegativeZ},
                         "Exit on the +X/lower-cap edge."),
      MakeExitNormalCase("trd_exit_normal_xmin_zmax_edge", "trd_increasing_xy", "edge", "xmin+zmax", trdInterior,
                         Vec_t(-20., 0., 40.), ExitNormalValidity::kRequired, {trdNegativeX, boxPositiveZ},
                         "Exit on the -X/upper-cap edge."),
      MakeExitNormalCase("trd_exit_normal_xmin_zmin_edge", "trd_increasing_xy", "edge", "xmin+zmin", trdInterior,
                         Vec_t(-10., 0., -40.), ExitNormalValidity::kRequired, {trdNegativeX, boxNegativeZ},
                         "Exit on the -X/lower-cap edge."),
      MakeExitNormalCase("trd_exit_normal_ymax_zmax_edge", "trd_increasing_xy", "edge", "ymax+zmax", trdInterior,
                         Vec_t(0., 40., 40.), ExitNormalValidity::kRequired, {trdPositiveY, boxPositiveZ},
                         "Exit on the +Y/upper-cap edge."),
      MakeExitNormalCase("trd_exit_normal_ymax_zmin_edge", "trd_increasing_xy", "edge", "ymax+zmin", trdInterior,
                         Vec_t(0., 20., -40.), ExitNormalValidity::kRequired, {trdPositiveY, boxNegativeZ},
                         "Exit on the +Y/lower-cap edge."),
      MakeExitNormalCase("trd_exit_normal_ymin_zmax_edge", "trd_increasing_xy", "edge", "ymin+zmax", trdInterior,
                         Vec_t(0., -40., 40.), ExitNormalValidity::kRequired, {trdNegativeY, boxPositiveZ},
                         "Exit on the -Y/upper-cap edge."),
      MakeExitNormalCase("trd_exit_normal_ymin_zmin_edge", "trd_increasing_xy", "edge", "ymin+zmin", trdInterior,
                         Vec_t(0., -20., -40.), ExitNormalValidity::kRequired, {trdNegativeY, boxNegativeZ},
                         "Exit on the -Y/lower-cap edge."),

      MakeExitNormalCase("trd_exit_normal_xmax_ymax_zmax_vertex", "trd_increasing_xy", "vertex", "xmax+ymax+zmax",
                         trdInterior, Vec_t(20., 40., 40.), ExitNormalValidity::kRequired,
                         {trdPositiveX, trdPositiveY, boxPositiveZ}, "Exit on the +X/+Y/upper-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmax_ymin_zmax_vertex", "trd_increasing_xy", "vertex", "xmax+ymin+zmax",
                         trdInterior, Vec_t(20., -40., 40.), ExitNormalValidity::kRequired,
                         {trdPositiveX, trdNegativeY, boxPositiveZ}, "Exit on the +X/-Y/upper-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmin_ymax_zmax_vertex", "trd_increasing_xy", "vertex", "xmin+ymax+zmax",
                         trdInterior, Vec_t(-20., 40., 40.), ExitNormalValidity::kRequired,
                         {trdNegativeX, trdPositiveY, boxPositiveZ}, "Exit on the -X/+Y/upper-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmin_ymin_zmax_vertex", "trd_increasing_xy", "vertex", "xmin+ymin+zmax",
                         trdInterior, Vec_t(-20., -40., 40.), ExitNormalValidity::kRequired,
                         {trdNegativeX, trdNegativeY, boxPositiveZ}, "Exit on the -X/-Y/upper-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmax_ymax_zmin_vertex", "trd_increasing_xy", "vertex", "xmax+ymax+zmin",
                         trdInterior, Vec_t(10., 20., -40.), ExitNormalValidity::kRequired,
                         {trdPositiveX, trdPositiveY, boxNegativeZ}, "Exit on the +X/+Y/lower-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmax_ymin_zmin_vertex", "trd_increasing_xy", "vertex", "xmax+ymin+zmin",
                         trdInterior, Vec_t(10., -20., -40.), ExitNormalValidity::kRequired,
                         {trdPositiveX, trdNegativeY, boxNegativeZ}, "Exit on the +X/-Y/lower-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmin_ymax_zmin_vertex", "trd_increasing_xy", "vertex", "xmin+ymax+zmin",
                         trdInterior, Vec_t(-10., 20., -40.), ExitNormalValidity::kRequired,
                         {trdNegativeX, trdPositiveY, boxNegativeZ}, "Exit on the -X/+Y/lower-cap vertex."),
      MakeExitNormalCase("trd_exit_normal_xmin_ymin_zmin_vertex", "trd_increasing_xy", "vertex", "xmin+ymin+zmin",
                         trdInterior, Vec_t(-10., -20., -40.), ExitNormalValidity::kRequired,
                         {trdNegativeX, trdNegativeY, boxNegativeZ}, "Exit on the -X/-Y/lower-cap vertex."),
      // Tessellated
      MakeExitNormalCase("tessellated_concave_vertex_touch", "tessellated_indented_tetrahedron", "surface", "outer_ca",
                         -.1 * Vec_t(1., 2., -3.).Unit(), Vec_t(1., 2., -3.) / 6., ExitNormalValidity::kRequired,
                         {Vec_t(1., 1., -1.).Unit()},
                         "Crossing a recessed vertex from inside must continue to the outer supporting face."),
      {"tessellated_orb_inside_finite_step_exit", "tessellated_orb", "finite_distance_to_out",
       ShapeSampleCategory::kInside, Vec_t(0., 0., 0.), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Inside ray whose tessellated exit is beyond the finite step limit; finite DistanceToOut must return stepMax.",
       1.},
      // Tube
      {"tube_fullphi_surface_grazing_outer_r", "tube_fullphi", "surface", ShapeSampleCategory::kSurface,
       Vec_t(10., 0., 0.), Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Outer-radius grazing ray on the full-phi tube."},
      {"tube_fullphi_outer_r_shallow_overlap_band", "tube_fullphi", "surface", ShapeSampleCategory::kSurface,
       Vec_t(10., 0., 0.), Vec_t(-7.e-11, 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Outer-radius shallow ray in the former DistanceToIn/DistanceToOut zero-overlap band."},
      {"tube_fullphi_surface_entering_outer_r", "tube_fullphi", "contracts", ShapeSampleCategory::kSurface,
       Vec_t(10., 0., 0.), Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Surface entering ray on the outer radius of the full-phi tube."},
      {"tube_fullphi_surface_normal_outer_r", "tube_fullphi", "normals", ShapeSampleCategory::kSurface,
       Vec_t(10., 0., 0.), Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Surface normal check on the outer radius of the full-phi tube."},
      {"tube_fullphi_inside_radial_exit", "tube_fullphi", "distance_to_out", ShapeSampleCategory::kInside,
       Vec_t(7.5, 0., 0.), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Inside radial exit ray from the tube shell mid-radius."},
      {"tube_fullphi_outside_radial_entry", "tube_fullphi", "distance_to_in", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 0.), Vec_t(0., 0., 0.), true, Vec_t(7.5, 0., 0.), 0.,
       "Outside radial entry ray targeting a known inside point in the tube shell."},
      {"tube_fullphi_inside_safety_radial", "tube_fullphi", "safeties", ShapeSampleCategory::kInside,
       Vec_t(7.5, 0., 0.), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Inside safety check paired with a radial exit ray in the tube shell."},
      {"tube_fullphi_outside_hit_consistency_radial", "tube_fullphi", "hit_consistency", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 0.), Vec_t(0., 0., 0.), true, Vec_t(7.5, 0., 0.), 0.,
       "Outside -> inside propagated hit-consistency ray for the full-phi tube."},
      // Tube DistanceToOut exit-normal contract. The narrow phi section
      // covers all six boundary surfaces, all twelve pairwise edge classes,
      // and all eight three-surface vertices.
      MakeExitNormalCase("tube_exit_normal_lower_cap_surface", "tube_narrow_phi", "surface", "zmin", tubeInterior,
                         ConeTopologyPoint(7.5, tubePhiMid, -20.), ExitNormalValidity::kRequired, {lowerNormal},
                         "Exit through the interior of the lower annular cap."),
      MakeExitNormalCase("tube_exit_normal_upper_cap_surface", "tube_narrow_phi", "surface", "zmax", tubeInterior,
                         ConeTopologyPoint(7.5, tubePhiMid, 20.), ExitNormalValidity::kRequired, {upperNormal},
                         "Exit through the interior of the upper annular cap."),
      MakeExitNormalCase("tube_exit_normal_outer_surface", "tube_narrow_phi", "surface", "outer", tubeInterior,
                         ConeTopologyPoint(10., tubePhiMid, 0.), ExitNormalValidity::kRequired, {tubeOuterNormal},
                         "Exit through the smooth outer cylindrical surface."),
      MakeExitNormalCase("tube_exit_normal_inner_surface", "tube_narrow_phi", "surface", "inner", tubeInterior,
                         ConeTopologyPoint(5., tubePhiMid, 0.), ExitNormalValidity::kForbidden, {},
                         "Exit through the non-supporting inner cylindrical surface."),
      MakeExitNormalCase("tube_exit_normal_start_phi_surface", "tube_narrow_phi", "surface", "phi_start", tubeInterior,
                         ConeTopologyPoint(7.5, tubePhiStart, 0.), ExitNormalValidity::kRequired, {tubePhiStartNormal},
                         "Exit through the supporting start-phi plane."),
      MakeExitNormalCase("tube_exit_normal_end_phi_surface", "tube_narrow_phi", "surface", "phi_end", tubeInterior,
                         ConeTopologyPoint(7.5, tubePhiEnd, 0.), ExitNormalValidity::kRequired, {tubePhiEndNormal},
                         "Exit through the supporting end-phi plane."),

      MakeExitNormalCase("tube_exit_normal_lower_outer_edge", "tube_narrow_phi", "edge", "zmin+outer", tubeInterior,
                         ConeTopologyPoint(10., tubePhiMid, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal, tubeOuterNormal}, "Exit on the lower-cap/outer-cylinder edge."),
      MakeExitNormalCase("tube_exit_normal_upper_outer_edge", "tube_narrow_phi", "edge", "zmax+outer", tubeInterior,
                         ConeTopologyPoint(10., tubePhiMid, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, tubeOuterNormal}, "Exit on the upper-cap/outer-cylinder edge."),
      MakeExitNormalCase("tube_exit_normal_lower_inner_edge", "tube_narrow_phi", "edge", "zmin+inner", tubeInterior,
                         ConeTopologyPoint(5., tubePhiMid, -20.), ExitNormalValidity::kOptional, {lowerNormal},
                         "Exit on the lower-cap/inner-cylinder edge."),
      MakeExitNormalCase("tube_exit_normal_upper_inner_edge", "tube_narrow_phi", "edge", "zmax+inner", tubeInterior,
                         ConeTopologyPoint(5., tubePhiMid, 20.), ExitNormalValidity::kOptional, {upperNormal},
                         "Exit on the upper-cap/inner-cylinder edge."),
      MakeExitNormalCase("tube_exit_normal_lower_start_phi_edge", "tube_narrow_phi", "edge", "zmin+phi_start",
                         tubeInterior, ConeTopologyPoint(7.5, tubePhiStart, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal, tubePhiStartNormal}, "Exit on the lower-cap/start-phi edge."),
      MakeExitNormalCase("tube_exit_normal_lower_end_phi_edge", "tube_narrow_phi", "edge", "zmin+phi_end", tubeInterior,
                         ConeTopologyPoint(7.5, tubePhiEnd, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal, tubePhiEndNormal}, "Exit on the lower-cap/end-phi edge."),
      MakeExitNormalCase("tube_exit_normal_upper_start_phi_edge", "tube_narrow_phi", "edge", "zmax+phi_start",
                         tubeInterior, ConeTopologyPoint(7.5, tubePhiStart, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, tubePhiStartNormal}, "Exit on the upper-cap/start-phi edge."),
      MakeExitNormalCase("tube_exit_normal_upper_end_phi_edge", "tube_narrow_phi", "edge", "zmax+phi_end", tubeInterior,
                         ConeTopologyPoint(7.5, tubePhiEnd, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, tubePhiEndNormal}, "Exit on the upper-cap/end-phi edge."),
      MakeExitNormalCase("tube_exit_normal_outer_start_phi_edge", "tube_narrow_phi", "edge", "outer+phi_start",
                         tubeInterior, ConeTopologyPoint(10., tubePhiStart, 0.), ExitNormalValidity::kRequired,
                         {ConeTopologyPoint(1., tubePhiStart, 0.), tubePhiStartNormal},
                         "Exit on the outer-cylinder/start-phi edge."),
      MakeExitNormalCase("tube_exit_normal_outer_end_phi_edge", "tube_narrow_phi", "edge", "outer+phi_end",
                         tubeInterior, ConeTopologyPoint(10., tubePhiEnd, 0.), ExitNormalValidity::kRequired,
                         {ConeTopologyPoint(1., tubePhiEnd, 0.), tubePhiEndNormal},
                         "Exit on the outer-cylinder/end-phi edge."),
      MakeExitNormalCase("tube_exit_normal_inner_start_phi_edge", "tube_narrow_phi", "edge", "inner+phi_start",
                         tubeInterior, ConeTopologyPoint(5., tubePhiStart, 0.), ExitNormalValidity::kOptional,
                         {tubePhiStartNormal}, "Exit on the inner-cylinder/start-phi edge."),
      MakeExitNormalCase("tube_exit_normal_inner_end_phi_edge", "tube_narrow_phi", "edge", "inner+phi_end",
                         tubeInterior, ConeTopologyPoint(5., tubePhiEnd, 0.), ExitNormalValidity::kOptional,
                         {tubePhiEndNormal}, "Exit on the inner-cylinder/end-phi edge."),

      MakeExitNormalCase("tube_exit_normal_lower_outer_start_vertex", "tube_narrow_phi", "vertex",
                         "zmin+outer+phi_start", tubeInterior, ConeTopologyPoint(10., tubePhiStart, -20.),
                         ExitNormalValidity::kRequired,
                         {lowerNormal, ConeTopologyPoint(1., tubePhiStart, 0.), tubePhiStartNormal},
                         "Exit on the lower/outer/start-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_lower_outer_end_vertex", "tube_narrow_phi", "vertex", "zmin+outer+phi_end",
                         tubeInterior, ConeTopologyPoint(10., tubePhiEnd, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal, ConeTopologyPoint(1., tubePhiEnd, 0.), tubePhiEndNormal},
                         "Exit on the lower/outer/end-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_upper_outer_start_vertex", "tube_narrow_phi", "vertex",
                         "zmax+outer+phi_start", tubeInterior, ConeTopologyPoint(10., tubePhiStart, 20.),
                         ExitNormalValidity::kRequired,
                         {upperNormal, ConeTopologyPoint(1., tubePhiStart, 0.), tubePhiStartNormal},
                         "Exit on the upper/outer/start-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_upper_outer_end_vertex", "tube_narrow_phi", "vertex", "zmax+outer+phi_end",
                         tubeInterior, ConeTopologyPoint(10., tubePhiEnd, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, ConeTopologyPoint(1., tubePhiEnd, 0.), tubePhiEndNormal},
                         "Exit on the upper/outer/end-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_lower_inner_start_vertex", "tube_narrow_phi", "vertex",
                         "zmin+inner+phi_start", tubeInterior, ConeTopologyPoint(5., tubePhiStart, -20.),
                         ExitNormalValidity::kOptional, {lowerNormal, tubePhiStartNormal},
                         "Exit on the lower/inner/start-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_lower_inner_end_vertex", "tube_narrow_phi", "vertex", "zmin+inner+phi_end",
                         tubeInterior, ConeTopologyPoint(5., tubePhiEnd, -20.), ExitNormalValidity::kOptional,
                         {lowerNormal, tubePhiEndNormal}, "Exit on the lower/inner/end-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_upper_inner_start_vertex", "tube_narrow_phi", "vertex",
                         "zmax+inner+phi_start", tubeInterior, ConeTopologyPoint(5., tubePhiStart, 20.),
                         ExitNormalValidity::kOptional, {upperNormal, tubePhiStartNormal},
                         "Exit on the upper/inner/start-phi vertex."),
      MakeExitNormalCase("tube_exit_normal_upper_inner_end_vertex", "tube_narrow_phi", "vertex", "zmax+inner+phi_end",
                         tubeInterior, ConeTopologyPoint(5., tubePhiEnd, 20.), ExitNormalValidity::kOptional,
                         {upperNormal, tubePhiEndNormal}, "Exit on the upper/inner/end-phi vertex."),

      MakeExitNormalCase("tube_exit_normal_wide_start_phi_surface", "tube_section", "surface", "phi_start",
                         ConeTopologyPoint(4., vecgeom::kPi / 7. + 0.2, 0.),
                         ConeTopologyPoint(4., vecgeom::kPi / 7., 0.), ExitNormalValidity::kForbidden, {},
                         "A wide phi section has no supporting plane at its start-phi boundary."),
      MakeExitNormalCase("tube_exit_normal_wide_end_phi_surface", "tube_section", "surface", "phi_end",
                         ConeTopologyPoint(4., vecgeom::kPi / 7. + 1.5 * vecgeom::kPi - 0.2, 0.),
                         ConeTopologyPoint(4., vecgeom::kPi / 7. + 1.5 * vecgeom::kPi, 0.),
                         ExitNormalValidity::kForbidden, {},
                         "A wide phi section has no supporting plane at its end-phi boundary."),
      // Orb
      // An orb has one smooth topological surface and no edges or vertices.
      MakeExitNormalCase("orb_exit_normal_positive_x_surface", "orb", "surface", "outer", Vec_t(0., 0., 0.),
                         Vec_t(8., 0., 0.), ExitNormalValidity::kRequired, {Vec_t(1., 0., 0.)},
                         "Axis-aligned exit on the orb's single smooth surface."),
      MakeExitNormalCase("orb_exit_normal_oblique_surface", "orb", "surface", "outer", Vec_t(1., -2., 0.5),
                         Vec_t(2.1380899352993952, 4.2761798705987904, 6.4142698058981857),
                         ExitNormalValidity::kRequired,
                         {Vec_t(0.2672612419124244, 0.53452248382484879, 0.80178372573727319)},
                         "Oblique exit verifies the radial normal away from coordinate axes."),
      {"orb_surface_grazing_positive_x", "orb", "surface_exit", ShapeSampleCategory::kSurface, Vec_t(8., 0., 0.),
       Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0., "Smooth +X surface grazing exit ray on the orb."},
      {"orb_surface_shallow_inward_positive_x", "orb", "contracts", ShapeSampleCategory::kSurface, Vec_t(8., 0., 0.),
       Vec_t(-1.e-6, 0.9999999999995, 0.), false, Vec_t(0., 0., 0.), 0.,
       "Smooth +X surface ray with a finite shallow inward radial component."},
      // Ellipsoid
      {"ellipsoid_side_surface_grazing_positive_x", "ellipsoid", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(3., 0., 0.), Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Smooth +X side surface exact tangent ray on the ellipsoid."},
      {"ellipsoid_side_surface_sub_tolerance_inward_positive_x", "ellipsoid", "surface", ShapeSampleCategory::kSurface,
       Vec_t(3., 0., 0.), Vec_t(-7.5e-11, 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Smooth +X side surface ray with only sub-tolerance material continuation."},

      // Ellipsoid DistanceToOut exit-normal contract. The clipped ellipsoid
      // has three surface classes, two rim edges, and no vertices.
      MakeExitNormalCase("ellipsoid_exit_normal_curved_surface", "ellipsoid", "surface", "curved", Vec_t(0.),
                         Vec_t(3., 0., 0.), ExitNormalValidity::kRequired, {Vec_t(1., 0., 0.)},
                         "Exit through the smooth curved surface."),
      MakeExitNormalCase("ellipsoid_exit_normal_lower_cap_surface", "ellipsoid", "surface", "zmin", Vec_t(0.),
                         Vec_t(0., 0., -4.5), ExitNormalValidity::kRequired, {Vec_t(0., 0., -1.)},
                         "Exit through the interior of the lower cut plane."),
      MakeExitNormalCase("ellipsoid_exit_normal_upper_cap_surface", "ellipsoid", "surface", "zmax", Vec_t(0.),
                         Vec_t(0., 0., 3.5), ExitNormalValidity::kRequired, {Vec_t(0., 0., 1.)},
                         "Exit through the interior of the upper cut plane."),
      MakeExitNormalCase("ellipsoid_exit_normal_lower_rim_edge", "ellipsoid", "edge", "curved+zmin", Vec_t(0.),
                         Vec_t(3. * std::sqrt(0.19), 0., -4.5), ExitNormalValidity::kRequired,
                         {Vec_t(3. * std::sqrt(0.19) / 9., 0., -4.5 / 25.), Vec_t(0., 0., -1.)},
                         "Exit on the lower cut-plane/curved-surface rim."),
      MakeExitNormalCase("ellipsoid_exit_normal_upper_rim_edge", "ellipsoid", "edge", "curved+zmax", Vec_t(0.),
                         Vec_t(3. * std::sqrt(0.51), 0., 3.5), ExitNormalValidity::kRequired,
                         {Vec_t(3. * std::sqrt(0.51) / 9., 0., 3.5 / 25.), Vec_t(0., 0., 1.)},
                         "Exit on the upper cut-plane/curved-surface rim."),

      // EllipticalCone DistanceToOut exit-normal contract. The truncated
      // solid has three surface classes and two rim edges; the apex-cut
      // variant adds the degenerate upper-rim vertex.
      MakeExitNormalCase("elliptical_cone_exit_normal_lateral_surface", "elliptical_cone", "surface", "lateral",
                         Vec_t(0.), Vec_t(5. / std::sqrt(2.), 4. / std::sqrt(2.), 0.), ExitNormalValidity::kRequired,
                         {Vec_t(20. / std::sqrt(2.), 25. / std::sqrt(2.), 10.)},
                         "Exit through the smooth elliptical lateral surface."),
      MakeExitNormalCase("elliptical_cone_exit_normal_lower_cap_surface", "elliptical_cone", "surface", "zmin",
                         Vec_t(0.), Vec_t(0., 0., -5.), ExitNormalValidity::kRequired, {Vec_t(0., 0., -1.)},
                         "Exit through the interior of the lower cut plane."),
      MakeExitNormalCase("elliptical_cone_exit_normal_upper_cap_surface", "elliptical_cone", "surface", "zmax",
                         Vec_t(0.), Vec_t(0., 0., 5.), ExitNormalValidity::kRequired, {Vec_t(0., 0., 1.)},
                         "Exit through the interior of the upper cut plane."),
      MakeExitNormalCase("elliptical_cone_exit_normal_lower_rim_edge", "elliptical_cone", "edge", "lateral+zmin",
                         Vec_t(0.), Vec_t(7.5, 0., -5.), ExitNormalValidity::kRequired,
                         {Vec_t(2., 0., 1.), Vec_t(0., 0., -1.)}, "Exit on the lower lateral/cut-plane rim."),
      MakeExitNormalCase("elliptical_cone_exit_normal_upper_rim_edge", "elliptical_cone", "edge", "lateral+zmax",
                         Vec_t(0.), Vec_t(2.5, 0., 5.), ExitNormalValidity::kRequired,
                         {Vec_t(2., 0., 1.), Vec_t(0., 0., 1.)}, "Exit on the upper lateral/cut-plane rim."),
      MakeExitNormalCase("elliptical_cone_exit_normal_apex_vertex", "elliptical_cone_apex", "vertex", "lateral+zmax",
                         Vec_t(0.), Vec_t(0., 0., 10.), ExitNormalValidity::kRequired, {Vec_t(0., 0., 1.)},
                         "Exit at the apex where the upper cut plane degenerates to a point."),

      // EllipticalTube DistanceToOut exit-normal contract. The solid has
      // three surface classes, two rim edges, and no vertices.
      MakeExitNormalCase("elliptical_tube_exit_normal_lateral_surface", "elliptical_tube", "surface", "lateral",
                         Vec_t(0.), Vec_t(5., 0., 0.), ExitNormalValidity::kRequired, {Vec_t(1., 0., 0.)},
                         "Exit through the smooth elliptical lateral surface."),
      MakeExitNormalCase("elliptical_tube_exit_normal_lower_cap_surface", "elliptical_tube", "surface", "zmin",
                         Vec_t(0.), Vec_t(0., 0., -1.), ExitNormalValidity::kRequired, {Vec_t(0., 0., -1.)},
                         "Exit through the interior of the lower cap."),
      MakeExitNormalCase("elliptical_tube_exit_normal_upper_cap_surface", "elliptical_tube", "surface", "zmax",
                         Vec_t(0.), Vec_t(0., 0., 1.), ExitNormalValidity::kRequired, {Vec_t(0., 0., 1.)},
                         "Exit through the interior of the upper cap."),
      MakeExitNormalCase("elliptical_tube_exit_normal_lower_rim_edge", "elliptical_tube", "edge", "lateral+zmin",
                         Vec_t(0.), Vec_t(5., 0., -1.), ExitNormalValidity::kRequired,
                         {Vec_t(1., 0., 0.), Vec_t(0., 0., -1.)}, "Exit on the lower lateral/cap rim."),
      MakeExitNormalCase("elliptical_tube_exit_normal_upper_rim_edge", "elliptical_tube", "edge", "lateral+zmax",
                         Vec_t(0.), Vec_t(5., 0., 1.), ExitNormalValidity::kRequired,
                         {Vec_t(1., 0., 0.), Vec_t(0., 0., 1.)}, "Exit on the upper lateral/cap rim."),
      // Hype
      {"hype_solid_lower_cap_centre_normal", "hype_solid_stereo", "normals", ShapeSampleCategory::kSurface,
       Vec_t(0., 0., -50.), Vec_t(0., 0., -1.), false, Vec_t(), 0.,
       "The axis is not an inner surface of a solid hyperboloid."},
      {"hype_solid_upper_cap_centre_normal", "hype_solid_stereo", "normals", ShapeSampleCategory::kSurface,
       Vec_t(0., 0., 50.), Vec_t(0., 0., 1.), false, Vec_t(), 0.,
       "The axis is not an inner surface of a solid hyperboloid."},
      // Hype DistanceToOut exit-normal contract. The general shell has four
      // surface classes and four cap/rim edges. The inner-apex vertex has no
      // traversing exit ray: a radial direction continues into material.
      MakeExitNormalCase("hype_exit_normal_outer_surface", "hype", "surface", "outer", Vec_t(15., 0., 0.),
                         Vec_t(20., 0., 0.), ExitNormalValidity::kForbidden, {},
                         "A stereo outer hyperboloid has no global supporting tangent plane."),
      MakeExitNormalCase("hype_exit_normal_inner_surface", "hype", "surface", "inner", Vec_t(15., 0., 0.),
                         Vec_t(5., 0., 0.), ExitNormalValidity::kForbidden, {},
                         "The inner hyperboloid bounds a hollow region and is not supporting."),
      MakeExitNormalCase("hype_exit_normal_lower_cap_surface", "hype", "surface", "zmin", Vec_t(15., 0., 0.),
                         Vec_t(50., 0., -50.), ExitNormalValidity::kRequired, {Vec_t(0., 0., -1.)},
                         "Exit through the interior of the lower annular cap."),
      MakeExitNormalCase("hype_exit_normal_upper_cap_surface", "hype", "surface", "zmax", Vec_t(15., 0., 0.),
                         Vec_t(50., 0., 50.), ExitNormalValidity::kRequired, {Vec_t(0., 0., 1.)},
                         "Exit through the interior of the upper annular cap."),
      MakeExitNormalCase("hype_exit_normal_lower_outer_rim", "hype", "edge", "zmin+outer",
                         Vec_t(std::sqrt(7900.) - 10., 0., -49.), Vec_t(std::sqrt(7900.), 0., -50.),
                         ExitNormalValidity::kOptional, {Vec_t(0., 0., -1.)},
                         "Exit on the lower-cap/outer-hyperboloid rim."),
      MakeExitNormalCase("hype_exit_normal_upper_outer_rim", "hype", "edge", "zmax+outer",
                         Vec_t(std::sqrt(7900.) - 10., 0., 49.), Vec_t(std::sqrt(7900.), 0., 50.),
                         ExitNormalValidity::kOptional, {Vec_t(0., 0., 1.)},
                         "Exit on the upper-cap/outer-hyperboloid rim."),
      MakeExitNormalCase("hype_exit_normal_lower_inner_rim", "hype", "edge", "zmin+inner",
                         Vec_t(std::sqrt(2575. / 3.) + 10., 0., -49.), Vec_t(std::sqrt(2575. / 3.), 0., -50.),
                         ExitNormalValidity::kOptional, {Vec_t(0., 0., -1.)},
                         "Exit on the lower-cap/inner-hyperboloid rim."),
      MakeExitNormalCase("hype_exit_normal_upper_inner_rim", "hype", "edge", "zmax+inner",
                         Vec_t(std::sqrt(2575. / 3.) + 10., 0., 49.), Vec_t(std::sqrt(2575. / 3.), 0., 50.),
                         ExitNormalValidity::kOptional, {Vec_t(0., 0., 1.)},
                         "Exit on the upper-cap/inner-hyperboloid rim."),
      MakeExitNormalCase("hype_hollow_cylinder_exit_normal_outer_surface", "hype_hollow_cylinder", "surface", "outer",
                         Vec_t(12., 0., 0.), Vec_t(20., 0., 0.), ExitNormalValidity::kRequired, {Vec_t(1., 0., 0.)},
                         "The outer cylindrical wall supports the complete hollow solid."),
      MakeExitNormalCase("hype_hollow_cylinder_exit_normal_inner_surface", "hype_hollow_cylinder", "surface", "inner",
                         Vec_t(12., 0., 0.), Vec_t(5., 0., 0.), ExitNormalValidity::kForbidden, {},
                         "The inner cylindrical wall remains non-supporting."),
      {"hype_top_cap_tolerance_outward_exit", "hype", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(60., 0., 50. + vecgeom::kTolerance), Vec_t(0., 0., 1.), false, Vec_t(0., 0., 0.), 0.,
       "Tolerated top-cap surface start just outside z must have a zero outward DistanceToOut."},
      {"hype_bottom_cap_tolerance_outward_exit", "hype", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(60., 0., -50. - vecgeom::kTolerance), Vec_t(0., 0., -1.), false, Vec_t(0., 0., 0.), 0.,
       "Tolerated bottom-cap surface start just outside z must have a zero outward DistanceToOut."},
      {"hype_inner_apex_axial_positive_z", "hype_inner_apex", "surface_exit", ShapeSampleCategory::kEdge,
       Vec_t(0., 0., 0.), Vec_t(0., 0., 1.), false, Vec_t(0., 0., 0.), 0.,
       "An axial ray from the inner apex immediately leaves material for the upper hollow cone.", vecgeom::kInfLength,
       "vertex"},
      {"hype_inner_apex_axial_negative_z", "hype_inner_apex", "surface_exit", ShapeSampleCategory::kEdge,
       Vec_t(0., 0., 0.), Vec_t(0., 0., -1.), false, Vec_t(0., 0., 0.), 0.,
       "An axial ray from the inner apex immediately leaves material for the lower hollow cone.", vecgeom::kInfLength,
       "vertex"},
      {"hype_inner_apex_oblique_positive_z", "hype_inner_apex", "surface_exit", ShapeSampleCategory::kEdge,
       Vec_t(0., 0., 0.), Vec_t(.25, 0., 1.).Unit(), false, Vec_t(0., 0., 0.), 0.,
       "An oblique ray from the inner apex enters the upper hollow cone without crossing a smooth face.",
       vecgeom::kInfLength, "vertex"},
      {"hype_inner_apex_oblique_negative_z", "hype_inner_apex", "surface_exit", ShapeSampleCategory::kEdge,
       Vec_t(0., 0., 0.), Vec_t(0., .25, -1.).Unit(), false, Vec_t(0., 0., 0.), 0.,
       "An oblique ray from the inner apex enters the lower hollow cone without crossing a smooth face.",
       vecgeom::kInfLength, "vertex"},
      {"hype_inner_apex_above_hole_safety", "hype_inner_apex", "distance_to_in", ShapeSampleCategory::kOutside,
       Vec_t(0., 15., 50.2), Vec_t(0., std::cos(vecgeom::kPi / 6.), -std::sin(vecgeom::kPi / 6.)), false,
       Vec_t(0., 0., 0.), 0., "Above the hole, the nearest inner cone point is below the endcap rim."},
      {"hype_above_hole_safety", "hype", "distance_to_in", ShapeSampleCategory::kOutside, Vec_t(0., 15., 50.2),
       Vec_t(0., std::cos(vecgeom::kPi / 6.), -std::sin(vecgeom::kPi / 6.)), false, Vec_t(0., 0., 0.), 0.,
       "Above the hole, the sloping inner hyperboloid can be reached before the endcap rim safety."},
      // GenericTrap
      // UV bounds need roundoff slack, but a distance tolerance in unit-square
      // coordinates can admit an extended twisted face before a real entry.
      {"gentrap_emec_finite_twisted_patch_entry", "gentrap_emec", "normals", ShapeSampleCategory::kOutside,
       Vec_t(6057.002967967881, -228.49710291964706, -1419.8665755785735),
       Vec_t(-0.96500693338811094, 0.13421833105702591, 0.22527107697425464), false, Vec_t(0.), 0.,
       "An extended twisted-face root must not precede the finite planar entry on a long lateral face."},
      {"gentrap_rotated_top_edge_exit", "gentrap_rotated_top", "surface_exit", ShapeSampleCategory::kEdge,
       Vec_t(0.47409767833728811, 5.2290152851178862, 0.),
       Vec_t(-0.15038329405834167, 0.97504128222447128, 0.16333818545037571), false, Vec_t(0.), 0.,
       "A zero lateral-edge root must not be rejected by rounded parametric bounds, exposing a distant cap.",
       vecgeom::kInfLength, "edge"},
      {"gentrap_rotated_top_edge_entry", "gentrap_rotated_top", "surface", ShapeSampleCategory::kEdge,
       Vec_t(0.47409767833728811, 5.2290152851178862, 0.),
       Vec_t(0.15038329405834167, -0.97504128222447128, -0.16333818545037571), false, Vec_t(0.), 0.,
       "The reverse ray enters through the same finite edge and must retain its zero entry root.", vecgeom::kInfLength,
       "edge"},
      {"gentrap_planar_shallow_inside_exit", "gentrap_planar", "distance_to_out", ShapeSampleCategory::kInside,
       Vec_t(2.5 - std::ldexp(1., -29), -1., 0.), Vec_t(std::ldexp(1., -30), 1., 0.), false, Vec_t(0.), 0.,
       "A resolved shallow crossing must reach the x face before overshooting it at the y face."},
      {"gentrap_mixed_inside_near_parallel_exit", "gentrap_mixed_planar_twisted", "distance_to_out",
       ShapeSampleCategory::kInside, Vec_t(0., 0., 0.), Vec_t(-1., -3.e-10, 0.), false, Vec_t(0., 0., 0.), 0.,
       "A strictly interior start must not clamp a nearly parallel inward plane crossing to a zero exit."},
      {"gentrap_mixed_surface_near_parallel_inward", "gentrap_mixed_planar_twisted", "surface",
       ShapeSampleCategory::kSurface, Vec_t(0., 3., 0.), Vec_t(-1., -3.e-10, 0.), false, Vec_t(0., 0., 0.), 0.,
       "A shallow inward ray from the planar y face must continue to the x face."},
      {"gentrap_mixed_surface_near_parallel_outward", "gentrap_mixed_planar_twisted", "surface_exit",
       ShapeSampleCategory::kSurface, Vec_t(0., 3., 0.), Vec_t(-1., 3.e-10, 0.), false, Vec_t(0., 0., 0.), 0.,
       "A shallow outward ray from the planar y face must exit immediately."},
      {"gentrap_planar_surface_tangent", "gentrap_planar", "surface", ShapeSampleCategory::kSurface,
       Vec_t(2.1040804228580199, -2.5202331318722297, -0.20233131872229571),
       Vec_t(-0.55579022073045681, 0.082719688327710497, 0.82719688327710506), false, Vec_t(0., 0., 0.), 0.,
       "A tangent to a planar side must not produce a spurious near-zero exit before the endcap."},
      {"gentrap_planar_inside_tangent", "gentrap_planar", "contracts", ShapeSampleCategory::kInside,
       Vec_t(-0.42567816636429079, -0.96656729380353257, -0.14641340116614998),
       Vec_t(-0.086151990442447549, -0.50036116322966739, 0.8615199016124111), false, Vec_t(0., 0., 0.), 0.,
       "An inside ray tangent to a side plane must retain the wrong-side DistanceToIn sentinel."},
      {"gentrap_emec_planar_surface_exit", "gentrap_emec", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(-13.619223253651096, 2005.1383006754106, 0.93445862415556036),
       Vec_t(-0.316539091264368744, 0.450832436250688529, 0.834597578552560004), false, Vec_t(0., 0., 0.), 0.,
       "A tolerated planar surface exit must clamp the backward root before checking the distance window."},
      {"gentrap_emec_twisted_surface_entry", "gentrap_emec", "contracts", ShapeSampleCategory::kSurface,
       Vec_t(-8.1360738215997266, 861.42041252059084, 6.8670846834876471),
       Vec_t(0.48660233305330353, 0.44262430134928438, -0.75319446182386396), false, Vec_t(0., 0., 0.), 0.,
       "A backward root within the twisted surface tolerance must remain available for a zero entry."},
      {"gentrap_emec_twisted_surface_exit", "gentrap_emec", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(-17.365461266498642, 1628.1641876132583, 5.5948444766663776),
       Vec_t(0.66242373024926748, 0.52547883807656715, -0.53391646569135387), false, Vec_t(0., 0., 0.), 0.,
       "A backward root within the twisted surface tolerance must remain available for a zero exit."},
      // SExtru
      {"sextru_concave_reentrant_vertex_notch_exit", "sextru_concave", "surface_exit", ShapeSampleCategory::kEdge,
       Vec_t(1., -1., 0.), Vec_t(0.70710678118654757, 0.70710678118654757, 0.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the reentrant vertex of the concave notch and immediately leaves into the missing quadrant."},
      {"sextru_concave_reentrant_vertex_material_entry", "sextru_concave", "surface", ShapeSampleCategory::kEdge,
       Vec_t(1., -1., 0.), Vec_t(-0.70710678118654757, -0.70710678118654757, 0.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the reentrant vertex of the concave notch and enters the owned material region."},
      {"sextru_concave_notch_wrong_side_conventions", "sextru_concave", "contracts", ShapeSampleCategory::kOutside,
       Vec_t(2., 2., 0.), Vec_t(-0.9759000729485332, 0.19518001458970663, 0.097590007294853315), false,
       Vec_t(0., 0., 0.), 0.,
       "Ray starts in the concave notch outside the solid; wrong-side DistanceToOut and SafetyToOut must stay "
       "negative while DistanceToIn can enter through the vertical notch wall."},
      {"sextru_concave_inside_infinite_side_plane_exit", "sextru_concave", "distance_to_out",
       ShapeSampleCategory::kInside, Vec_t(1., -2., 0.), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Inside point lies on the infinite extension of the concave notch side plane but must exit through the owned "
       "outer side rectangle."},
      {"sextru_concave_side_tolerance_outward_exit", "sextru_concave", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(4. + 0.5 * vecgeom::kTolerance, -2., 0.), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Tolerated side-surface point moving outward must clamp the near-zero side hit to zero, not return a "
       "negative backward step."},
      // Extruded
      MakeExitNormalCase("extruded_multilayer_concave_vertex_touch", "extruded_multilayer", "edge",
                         "outer_y_section_seam", Vec_t(1.25, .25, 1.), Vec_t(0., 1.5, 1.),
                         ExitNormalValidity::kForbidden, {},
                         "The ray touches the notch vertex before exiting at the outer section seam."),
      MakeExitNormalCase("extruded_simple_concave_vertex_touch", "extruded_simple_concave", "surface", "outer_y",
                         Vec_t(2.5, .5, 0.), Vec_t(0., 3., 0.), ExitNormalValidity::kRequired, {Vec_t(0., 1., 0.)},
                         "Touching a reentrant vertex from inside must not truncate a material path."),
      {"extruded_simple_concave_shallow_outward_entry_rejection", "extruded_simple_concave", "surface",
       ShapeSampleCategory::kSurface, Vec_t(-2.2735414240903964, 3., 3.0347859408612203),
       Vec_t(0.43057180263161565, 6.5505855040084672e-10, -0.90255632665145114), false, Vec_t(0., 0., 0.), 0.,
       "A shallow outward side crossing is an exit and must not also be accepted as a zero entry."},
      {"extruded_multilayer_concave_surface_band_exit", "extruded_multilayer", "surface_exit",
       ShapeSampleCategory::kSurface, Vec_t(0.30976205338747437, 0.5807234924341953, -3.402379472372207),
       Vec_t(-0.45014257890416565, 0.77334640518889208, -0.44643812139973565), false, Vec_t(0., 0., 0.), 0.,
       "The legacy near-side replay is 0.62*kTolerance inside its face and now belongs to the surface band."},
      {"extruded_multilayer_concave_near_side_exit", "extruded_multilayer", "distance_to_out",
       ShapeSampleCategory::kInside,
       Vec_t(0.30976205338747437, 0.5807234924341953, -3.402379472372207) -
           2. * vecgeom::kTolerance * Vec_t(-1., 0., .1).Unit(),
       Vec_t(-0.45014257890416565, 0.77334640518889208, -0.44643812139973565), false, Vec_t(0., 0., 0.), 0.,
       "Legacy ShapeTester replay shifted two tolerances inward: the near-side inside point must not be "
       "accepted as a zero surface exit."},
      {"extruded_convex_multilayer_outside_wrong_side", "extruded_convex_multilayer", "contracts",
       ShapeSampleCategory::kOutside, Vec_t(5., 0., 0.), Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Outside lateral start on the convex section-helper path must keep wrong-side DistanceToOut and SafetyToOut "
       "sentinels."},
      {"extruded_convex_multilayer_inside_wrong_side", "extruded_convex_multilayer", "contracts",
       ShapeSampleCategory::kInside, Vec_t(0., 0., 0.), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Inside start on the convex section-helper path must keep the wrong-side SafetyToIn sentinel."},
      {"extruded_convex_multilayer_tangent_surface_exit", "extruded_convex_multilayer", "surface",
       ShapeSampleCategory::kSurface, Vec_t(2.416189534901378, -3.4629559374498178, -3.8607552480363081),
       Vec_t(-0.17293959454984364, 0.89682425297976076, -0.40718319698169048), false, Vec_t(0., 0., 0.), 0.,
       "A smooth lateral surface start must not turn a roundoff-sized tangential projection into a backward exit."},
      {"extruded_convex_multilayer_shallow_surface_entry", "extruded_convex_multilayer", "surface",
       ShapeSampleCategory::kSurface, Vec_t(2.2857268667252852, 0.99710621228315066, -2.9286343336264267),
       Vec_t(-0.42724649024849409, -0.19289530967347432, 0.88331864922932424), false, Vec_t(0., 0., 0.), 0.,
       "A shallow inward ray from a tolerated lateral surface must clamp DistanceToIn to zero."},
      {"extruded_convex_multilayer_shallow_surface_exit", "extruded_convex_multilayer", "surface",
       ShapeSampleCategory::kSurface, Vec_t(-2.0628991936311163, 2.2612662479530869, 0.048417190058641424),
       Vec_t(-0.23264491108602969, 0.42337506121623331, 0.87557404192102684), false, Vec_t(0., 0., 0.), 0.,
       "A shallow outward ray from a tolerated lateral surface must clamp DistanceToOut to zero."},
      // Tube
      {"tube_fullphi_cap_grazing_entry_continuation", "tube_fullphi", "grazing_entry", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 20.), Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray lies on the top cap plane and crosses the outer ring; if DistanceToIn accepts that grazing entry, "
       "DistanceToOut must carry the ray across the cap annulus to the next ring."},
      {"tube_fullphi_cap_near_grazing_entry_continuation", "tube_fullphi", "grazing_entry",
       ShapeSampleCategory::kOutside, Vec_t(12., 0., 20.), Vec_t(-1., 0., -1.e-10), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance inward z component on the top cap plane; near-grazing entries must keep the "
       "same non-zero DistanceToOut continuation convention as exact grazing."},
      {"tube_fullphi_cap_near_grazing_outward_miss", "tube_fullphi", "grazing_miss", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 20.), Vec_t(-1., 0., 1.e-10), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance outward z component on the top cap plane; it must not report a cap-plane "
       "DistanceToIn hit because there is no owned continuation interval."},

      // Paraboloid DistanceToOut exit-normal contract. The truncated solid has
      // three surface classes and two rim edges; a zero lower radius adds the
      // degenerate lower-rim apex vertex.
      MakeExitNormalCase("paraboloid_exit_normal_side_surface", "paraboloid", "surface", "parabolic_side", Vec_t(0.),
                         Vec_t(std::sqrt(34.), std::sqrt(34.), 0.), ExitNormalValidity::kRequired,
                         {Vec_t(std::sqrt(34.), std::sqrt(34.), -1.6)},
                         "Exit through the smooth parabolic side surface."),
      MakeExitNormalCase("paraboloid_exit_normal_lower_cap_surface", "paraboloid", "surface", "zmin", Vec_t(0.),
                         Vec_t(0., 0., -10.), ExitNormalValidity::kRequired, {Vec_t(0., 0., -1.)},
                         "Exit through the interior of the lower cap."),
      MakeExitNormalCase("paraboloid_exit_normal_upper_cap_surface", "paraboloid", "surface", "zmax", Vec_t(0.),
                         Vec_t(0., 0., 10.), ExitNormalValidity::kRequired, {Vec_t(0., 0., 1.)},
                         "Exit through the interior of the upper cap."),
      MakeExitNormalCase("paraboloid_exit_normal_lower_rim_edge", "paraboloid", "edge", "parabolic_side+zmin",
                         Vec_t(0.), Vec_t(6., 0., -10.), ExitNormalValidity::kRequired,
                         {Vec_t(6., 0., -1.6), Vec_t(0., 0., -1.)}, "Exit on the lower side/cap rim."),
      MakeExitNormalCase("paraboloid_exit_normal_upper_rim_edge", "paraboloid", "edge", "parabolic_side+zmax",
                         Vec_t(0.), Vec_t(10., 0., 10.), ExitNormalValidity::kRequired,
                         {Vec_t(10., 0., -1.6), Vec_t(0., 0., 1.)}, "Exit on the upper side/cap rim."),
      MakeExitNormalCase("paraboloid_exit_normal_apex_vertex", "paraboloid_apex", "vertex", "parabolic_side+zmin",
                         Vec_t(0.), Vec_t(0., 0., -10.), ExitNormalValidity::kRequired, {Vec_t(0., 0., -1.)},
                         "Exit at the lower apex where the cap degenerates to a point."),

      // Existing Paraboloid boundary regressions.
      {"paraboloid_apex_point_normal", "paraboloid_apex", "normals", ShapeSampleCategory::kSurface, Vec_t(0., 0., -10.),
       Vec_t(0., 0., -1.), false, Vec_t(0.), 0.,
       "At the lower apex, the side and cap normals must reinforce rather than cancel to a zero vector."},
      [] {
        auto c = MakeExitNormalCase("paraboloid_negative_zero_inside_exit", "paraboloid", "surface", "parabolic_side",
                                    Vec_t(0.), Vec_t(std::sqrt(68.), 0., 0.), ExitNormalValidity::kRequired,
                                    {Vec_t(std::sqrt(68.), 0., -1.6)},
                                    "A negative-zero axial direction must not select a backward cap distance.");
        c.direction = Vec_t(1., 0., -0.);
        return c;
      }(),
      {"paraboloid_negative_zero_surface_inward", "paraboloid", "contracts", ShapeSampleCategory::kSurface,
       Vec_t(-std::sqrt(68.), 0., 0.), Vec_t(1., 0., -0.), false, Vec_t(0.), 0.,
       "An inward surface ray with negative-zero vz must cross the parabolic section."},
      [] {
        auto c = MakeExitNormalCase("paraboloid_apex_negative_zero_inside_exit", "paraboloid_apex", "surface",
                                    "parabolic_side", Vec_t(0.), Vec_t(std::sqrt(50.), 0., 0.),
                                    ExitNormalValidity::kRequired, {Vec_t(std::sqrt(50.), 0., -2.5)},
                                    "The zero-lower-radius profile also retains a forward exit for negative-zero vz.");
        c.direction = Vec_t(1., 0., -0.);
        return c;
      }(),
      {"paraboloid_side_surface_normal", "paraboloid", "normals", ShapeSampleCategory::kSurface,
       Vec_t(-5.4537221697500797, -5.8275575265773867, -1.3426524280024168),
       Vec_t(-0.38200388098470184, -0.89699774286683653, 0.2224142176310373), false, Vec_t(0., 0., 0.), 0.,
       "Parabolic-side surface replay where the normal must point topologically outward."},
      {"paraboloid_side_surface_grazing", "paraboloid", "surface", ShapeSampleCategory::kSurface,
       Vec_t(-5.4537221697500797, -5.8275575265773867, -1.3426524280024168),
       Vec_t(-0.38200388098470184, -0.89699774286683653, 0.2224142176310373), false, Vec_t(0., 0., 0.), 0.,
       "Parabolic-side grazing replay where DistanceToIn and DistanceToOut must not both collapse to zero."},
      {"paraboloid_side_surface_shallow_entry", "paraboloid", "contracts", ShapeSampleCategory::kSurface,
       Vec_t(8.2462112512353212, 0., 0.), Vec_t(-1.0186502561360584e-11, 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Parabolic-side surface ray with only sub-tolerance material continuation must not be accepted as an entry."},
      {"paraboloid_top_edge_tangent", "paraboloid", "surface", ShapeSampleCategory::kEdge, Vec_t(10., 0., 10.),
       Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Top cap/parabolic-side edge tangent must not report both DistanceToIn and DistanceToOut as zero."},
      {"paraboloid_bottom_edge_tangent", "paraboloid", "surface", ShapeSampleCategory::kEdge, Vec_t(6., 0., -10.),
       Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Bottom cap/parabolic-side edge tangent must not report both DistanceToIn and DistanceToOut as zero."},

      // Sphere
      {"sphere_narrow_phi_phi_plane_grazing", "sphere_narrow_phi", "surface", ShapeSampleCategory::kSurface,
       Vec_t(7.0183278628341847, 3.0503842933005898, -3.1897304680763678),
       Vec_t(0.58396691489260943, 0.31306753242111229, 0.74898021499540546), false, Vec_t(0., 0., 0.), 0.,
       "Narrow-phi sphere replay where the generated phi-plane grazing ray must not report both DistanceToIn and "
       "DistanceToOut as zero."},
      {"sphere_section_phi_plane_grazing", "sphere_section", "surface", ShapeSampleCategory::kSurface,
       Vec_t(-6.4694147812101477, 11.205355096293074, -10.260967364622779),
       Vec_t(-0.45590986957403301, 0.36092696892014486, 0.81355879562027045), false, Vec_t(0., 0., 0.), 0.,
       "Section sphere replay where the generated phi-plane grazing ray must not report both DistanceToIn and "
       "DistanceToOut as zero."},

      // Torus2
      {"torus2_simple_full_torus_missed_exit", "torus2_simple", "distance_to_out", ShapeSampleCategory::kInside,
       Vec_t(11.391723015717197, -25.890285814273586, 3.014519480434263),
       Vec_t(-0.43555128300975576, -0.88520219635446207, 0.16343852494987909), false, Vec_t(0., 0., 0.), 0.,
       "Full torus inside ray where the analytic quartic path missed the finite outer-radius exit."},
      {"torus2_general_phi_cut_missed_exit", "torus2_general", "distance_to_out", ShapeSampleCategory::kInside,
       Vec_t(-13.317493956337625, 35.238516591471978, 3.3723554278439813),
       Vec_t(0.85840120081614746, 0.17255032354142502, -0.48308773973590508), false, Vec_t(0., 0., 0.), 0.,
       "Phi-cut hollow torus ray where DistanceToOut must find the outer-radius exit."},
      {"torus2_general_phi_cut_missed_entry", "torus2_general", "distance_to_in", ShapeSampleCategory::kOutside,
       Vec_t(126.10691001010082, 63.264719247183294, -75.092376578744208), Vec_t(0., 0., 0.), true,
       Vec_t(-13.317493956337625, 35.238516591471978, 3.3723554278439813), 0.,
       "Reverse outside-to-inside ray for the phi-cut hollow torus missed by DistanceToIn."},
      {"torus2_hgtd_cooling_fluid_near_biquadratic_exit", "torus2_hgtd_cooling_fluid", "distance_to_out",
       ShapeSampleCategory::kInside, Vec_t(-206.03343617908573, 814.77278011155988, 1.4402277062563371),
       Vec_t(0.78414195042007162, -0.62058132568064894, 0.00046883670370197308), false, Vec_t(0., 0., 0.), 0.,
       "HGTD coolant-torus ray where the near-biquadratic quartic shortcut must fall back to the generic solver."},
      {"torus2_hgtd_cooling_fluid_near_biquadratic_entry", "torus2_hgtd_cooling_fluid", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-1669.4017429899684, 1856.643481304224, 3.2158491779647873),
       Vec_t(0., 0., 0.), true, Vec_t(-41.189049580037704, 839.64894401860397, 1.1718001964521148), 0.,
       "HGTD coolant-torus outside ray where the near-biquadratic quartic shortcut skipped the first entry."},
      {"torus2_hgtd_cooling_fluid_top_entry_skipped", "torus2_hgtd_cooling_fluid", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-279.59604451639478, -3949.8579679910631, 81.720653536181032),
       Vec_t(0., 0., 0.), true, Vec_t(795.59158746945627, -267.59470159390776, 1.3561288476613456), 0.,
       "HGTD coolant-torus top-entry ray where the near-zero quartic shortcut skipped the first crossing."},
      {"torus2_hgtd_cooling_fluid_top_entry_infinite_a", "torus2_hgtd_cooling_fluid", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(2349.1943966819795, 3930.4755183456937, 2688.9882506467538),
       Vec_t(0., 0., 0.), true, Vec_t(789.56991835043277, -290.87677227109054, -0.10238655378976946), 0.,
       "HGTD coolant-torus top-entry ray where residual filtering rejected the finite first crossing."},
      {"torus2_hgtd_cooling_fluid_top_entry_infinite_b", "torus2_hgtd_cooling_fluid", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(1086.7123374146981, 905.59751590162807, 4291.4895673201945),
       Vec_t(0., 0., 0.), true, Vec_t(818.24096537862511, -196.44525967241862, -0.021464726140342005), 0.,
       "HGTD coolant-torus steep top-entry ray where DistanceToIn must keep the finite first crossing."},
      {"torus2_ring_wire_inner_near_tangent_exit", "torus2_ring_wire", "distance_to_out", ShapeSampleCategory::kInside,
       Vec_t(-0.33585296687354571, -101.13661737277903, 0.01317188524209012),
       Vec_t(-0.99800885013534257, 0.05691444333463918, -0.027186047734807758), false, Vec_t(0., 0., 0.), 0.,
       "High-aspect hollow torus ray where a near-tangent inner-radius candidate must be rejected."},
      {"torus2_ring_wire_inner_near_surface_entry", "torus2_ring_wire", "distance_to_in", ShapeSampleCategory::kOutside,
       Vec_t(92.775905127882297, 34.557237342623701, 0.07589165379873411), Vec_t(0., 0., 0.), true,
       Vec_t(89.363648075850676, 43.913666850534646, 0.97796076110362495), 0.,
       "High-aspect hollow torus entry where a near-surface inner-radius root must not be accepted early."},
      {"torus2_ring_wire_entry_exit_handoff", "torus2_ring_wire", "hit_consistency", ShapeSampleCategory::kOutside,
       Vec_t(-27.206989162255589, 101.12689778131075, 1.6416275217283762), Vec_t(0., 0., 0.), true,
       Vec_t(-26.453970607301656, 100.46916818320159, 1.6227905456901692), 0.,
       "High-aspect hollow torus entry point within tolerance must hand off to a finite DistanceToOut exit."},
      {"torus2_ring_wire_inner_surface_entry_to_out", "torus2_ring_wire", "contracts", ShapeSampleCategory::kSurface,
       Vec_t(7.3874763258875218, -99.828013566049279, 0.99488799852549481),
       Vec_t(0.15158591964681886, 0.98353126451437289, 0.098427438692607561), false, Vec_t(0., 0., 0.), 0.,
       "High-aspect hollow torus inner-surface entering ray where DistanceToOut must skip the current zero root."},

      // Torus2 has outer and inner radial surfaces plus two phi faces. The
      // four radial/phi intersections are edges; there are no vertices.
      MakeExitNormalCase("torus2_exit_normal_outer_convex_surface", "torus2_general", "surface", "outer_convex",
                         TorusTopologyPoint(30., 7.5, 0.5 * vecgeom::kPi, 0.),
                         TorusTopologyPoint(30., 10., 0.5 * vecgeom::kPi, 0.), ExitNormalValidity::kRequired,
                         {TorusOuterNormal(0.5 * vecgeom::kPi, 0.)},
                         "The radially convex outer-tube tangent plane supports the complete torus sector."),
      MakeExitNormalCase("torus2_exit_normal_outer_top_surface", "torus2_general", "surface", "outer_convex",
                         TorusTopologyPoint(30., 7.5, 0.5 * vecgeom::kPi, 0.5 * vecgeom::kPi),
                         TorusTopologyPoint(30., 10., 0.5 * vecgeom::kPi, 0.5 * vecgeom::kPi),
                         ExitNormalValidity::kRequired, {TorusOuterNormal(0.5 * vecgeom::kPi, 0.5 * vecgeom::kPi)},
                         "The top outer-tube tangent plane supports the complete torus sector."),
      MakeExitNormalCase("torus2_exit_normal_outer_concave_surface", "torus2_general", "surface", "outer_concave",
                         TorusTopologyPoint(30., 7.5, 0.5 * vecgeom::kPi, vecgeom::kPi),
                         TorusTopologyPoint(30., 10., 0.5 * vecgeom::kPi, vecgeom::kPi), ExitNormalValidity::kForbidden,
                         {}, "The concave half of the outer tube does not define a global supporting plane."),
      MakeExitNormalCase("torus2_exit_normal_inner_surface", "torus2_general", "surface", "inner",
                         TorusTopologyPoint(30., 7.5, 0.5 * vecgeom::kPi, 0.),
                         TorusTopologyPoint(30., 5., 0.5 * vecgeom::kPi, 0.), ExitNormalValidity::kForbidden, {},
                         "An inner-tube exit bounds the torus cavity and is not supporting."),
      MakeExitNormalCase(
          "torus2_exit_normal_start_phi_surface", "torus2_general", "surface", "phi_start",
          TorusTopologyPoint(30., 7.5, 0.25 * vecgeom::kPi, 0.) - ConePhiStartNormal(0.25 * vecgeom::kPi),
          TorusTopologyPoint(30., 7.5, 0.25 * vecgeom::kPi, 0.), ExitNormalValidity::kRequired,
          {ConePhiStartNormal(0.25 * vecgeom::kPi)}, "A narrow-sector start-phi plane supports the complete torus."),
      MakeExitNormalCase("torus2_exit_normal_end_phi_surface", "torus2_general", "surface", "phi_end",
                         TorusTopologyPoint(30., 7.5, vecgeom::kPi, 0.) - ConePhiEndNormal(vecgeom::kPi),
                         TorusTopologyPoint(30., 7.5, vecgeom::kPi, 0.), ExitNormalValidity::kRequired,
                         {ConePhiEndNormal(vecgeom::kPi)},
                         "A narrow-sector end-phi plane supports the complete torus."),
      MakeExitNormalCase("torus2_exit_normal_outer_start_phi_edge", "torus2_general", "edge", "outer+phi_start",
                         TorusTopologyPoint(30., 10., 0.25 * vecgeom::kPi, 0.) -
                             TorusOuterNormal(0.25 * vecgeom::kPi, 0.) - ConePhiStartNormal(0.25 * vecgeom::kPi),
                         TorusTopologyPoint(30., 10., 0.25 * vecgeom::kPi, 0.), ExitNormalValidity::kRequired,
                         {TorusOuterNormal(0.25 * vecgeom::kPi, 0.), ConePhiStartNormal(0.25 * vecgeom::kPi)},
                         "Exit on the supporting outer/start-phi rim."),
      MakeExitNormalCase("torus2_exit_normal_outer_end_phi_edge", "torus2_general", "edge", "outer+phi_end",
                         TorusTopologyPoint(30., 10., vecgeom::kPi, 0.) - TorusOuterNormal(vecgeom::kPi, 0.) -
                             ConePhiEndNormal(vecgeom::kPi),
                         TorusTopologyPoint(30., 10., vecgeom::kPi, 0.), ExitNormalValidity::kRequired,
                         {TorusOuterNormal(vecgeom::kPi, 0.), ConePhiEndNormal(vecgeom::kPi)},
                         "Exit on the supporting outer/end-phi rim."),
      MakeExitNormalCase(
          "torus2_exit_normal_outer_concave_start_phi_edge", "torus2_general", "edge", "outer+phi_start",
          TorusTopologyPoint(30., 10., 0.25 * vecgeom::kPi, vecgeom::kPi) -
              TorusOuterNormal(0.25 * vecgeom::kPi, vecgeom::kPi) - ConePhiStartNormal(0.25 * vecgeom::kPi),
          TorusTopologyPoint(30., 10., 0.25 * vecgeom::kPi, vecgeom::kPi), ExitNormalValidity::kOptional,
          {ConePhiStartNormal(0.25 * vecgeom::kPi)}, "Only the start-phi plane supports this concave outer rim."),
      MakeExitNormalCase("torus2_exit_normal_outer_concave_end_phi_edge", "torus2_general", "edge", "outer+phi_end",
                         TorusTopologyPoint(30., 10., vecgeom::kPi, vecgeom::kPi) -
                             TorusOuterNormal(vecgeom::kPi, vecgeom::kPi) - ConePhiEndNormal(vecgeom::kPi),
                         TorusTopologyPoint(30., 10., vecgeom::kPi, vecgeom::kPi), ExitNormalValidity::kOptional,
                         {ConePhiEndNormal(vecgeom::kPi)}, "Only the end-phi plane supports this concave outer rim."),
      MakeExitNormalCase("torus2_exit_normal_inner_start_phi_edge", "torus2_general", "edge", "inner+phi_start",
                         TorusTopologyPoint(30., 5., 0.25 * vecgeom::kPi, 0.) +
                             TorusOuterNormal(0.25 * vecgeom::kPi, 0.) - ConePhiStartNormal(0.25 * vecgeom::kPi),
                         TorusTopologyPoint(30., 5., 0.25 * vecgeom::kPi, 0.), ExitNormalValidity::kOptional,
                         {ConePhiStartNormal(0.25 * vecgeom::kPi)}, "Exit on the inner/start-phi rim."),
      MakeExitNormalCase("torus2_exit_normal_inner_end_phi_edge", "torus2_general", "edge", "inner+phi_end",
                         TorusTopologyPoint(30., 5., vecgeom::kPi, 0.) + TorusOuterNormal(vecgeom::kPi, 0.) -
                             ConePhiEndNormal(vecgeom::kPi),
                         TorusTopologyPoint(30., 5., vecgeom::kPi, 0.), ExitNormalValidity::kOptional,
                         {ConePhiEndNormal(vecgeom::kPi)}, "Exit on the inner/end-phi rim."),
      MakeExitNormalCase("torus2_exit_normal_wide_start_phi_surface", "torus2_wide_sector", "surface", "phi_start",
                         TorusTopologyPoint(30., 7.5, 0.2, 0.) - ConePhiStartNormal(0.2),
                         TorusTopologyPoint(30., 7.5, 0.2, 0.), ExitNormalValidity::kForbidden, {},
                         "A phi plane does not support a sector wider than pi."),
      MakeExitNormalCase("torus2_exit_normal_wide_end_phi_surface", "torus2_wide_sector", "surface", "phi_end",
                         TorusTopologyPoint(30., 7.5, 4.9, 0.) - ConePhiEndNormal(4.9),
                         TorusTopologyPoint(30., 7.5, 4.9, 0.), ExitNormalValidity::kForbidden, {},
                         "A phi plane does not support a sector wider than pi."),
      MakeExitNormalCase("torus2_exit_normal_wide_outer_start_phi_edge", "torus2_wide_sector", "edge",
                         "outer+phi_start",
                         TorusTopologyPoint(30., 10., 0.2, 0.) - TorusOuterNormal(0.2, 0.) - ConePhiStartNormal(0.2),
                         TorusTopologyPoint(30., 10., 0.2, 0.), ExitNormalValidity::kOptional,
                         {TorusOuterNormal(0.2, 0.)}, "Only the convex outer surface supports this wide-sector rim."),
      MakeExitNormalCase("torus2_exit_normal_wide_outer_end_phi_edge", "torus2_wide_sector", "edge", "outer+phi_end",
                         TorusTopologyPoint(30., 10., 4.9, 0.) - TorusOuterNormal(4.9, 0.) - ConePhiEndNormal(4.9),
                         TorusTopologyPoint(30., 10., 4.9, 0.), ExitNormalValidity::kOptional,
                         {TorusOuterNormal(4.9, 0.)}, "Only the convex outer surface supports this wide-sector rim."),
      MakeExitNormalCase("torus2_exit_normal_wide_outer_concave_start_phi_edge", "torus2_wide_sector", "edge",
                         "outer+phi_start",
                         TorusTopologyPoint(30., 10., 0.2, vecgeom::kPi) - TorusOuterNormal(0.2, vecgeom::kPi) -
                             ConePhiStartNormal(0.2),
                         TorusTopologyPoint(30., 10., 0.2, vecgeom::kPi), ExitNormalValidity::kForbidden, {},
                         "Neither incident surface supports this wide-sector concave outer rim."),
      MakeExitNormalCase(
          "torus2_exit_normal_wide_outer_concave_end_phi_edge", "torus2_wide_sector", "edge", "outer+phi_end",
          TorusTopologyPoint(30., 10., 4.9, vecgeom::kPi) - TorusOuterNormal(4.9, vecgeom::kPi) - ConePhiEndNormal(4.9),
          TorusTopologyPoint(30., 10., 4.9, vecgeom::kPi), ExitNormalValidity::kForbidden, {},
          "Neither incident surface supports this wide-sector concave outer rim."),
      MakeExitNormalCase("torus2_exit_normal_wide_inner_start_phi_edge", "torus2_wide_sector", "edge",
                         "inner+phi_start",
                         TorusTopologyPoint(30., 5., 0.2, 0.) + TorusOuterNormal(0.2, 0.) - ConePhiStartNormal(0.2),
                         TorusTopologyPoint(30., 5., 0.2, 0.), ExitNormalValidity::kForbidden, {},
                         "Neither incident surface supports this wide-sector inner rim."),
      MakeExitNormalCase("torus2_exit_normal_wide_inner_end_phi_edge", "torus2_wide_sector", "edge", "inner+phi_end",
                         TorusTopologyPoint(30., 5., 4.9, 0.) + TorusOuterNormal(4.9, 0.) - ConePhiEndNormal(4.9),
                         TorusTopologyPoint(30., 5., 4.9, 0.), ExitNormalValidity::kForbidden, {},
                         "Neither incident surface supports this wide-sector inner rim."),

      // Extruded
      {"extruded_shifted_concave_side_grazing", "extruded_shifted_concave", "surface", ShapeSampleCategory::kSurface,
       Vec_t(45.617401372823636, -33.021039578562473, 55.831683371500219),
       Vec_t(0.0026572123170394376, -0.99221867779315287, 0.12447905310175607), false, Vec_t(0.), 0.,
       "A nearly tangential side ray must not accept the current facet as both a zero entry and a zero exit."},

      {"extruded_shifted_concave_cap_shallow_entry", "extruded_shifted_concave", "surface",
       ShapeSampleCategory::kSurface, Vec_t(-10., 20., 80.), Vec_t(1., 0., -1.e-9), false, Vec_t(0.), 0.,
       "Entry and exit must agree on zero-root ownership for tolerated shallow motion on a planar cap."},

      // Boolean
      {"boolean_intersection_boxes_zero_entry_progress", "boolean_intersection_boxes", "normals",
       ShapeSampleCategory::kOutside, Vec_t(-8.2717340528801095, -0.41914818243773888, 3.9995114753887915),
       Vec_t(0.99999999552524566, -3.4928005825921575e-05, 8.7917819721024517e-05), false, Vec_t(0.), 0.,
       "Artificial zero-entry progress must not move the reported boundary strictly inside."},
      {"boolean_subtraction_box_tube_positive_canceled_entry", "boolean_subtraction_box_tube", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-1.6380535441588933, -0.43670648845704818, 10.000000004029097), Vec_t(0.),
       true, Vec_t(-1.2173242263559312, 0.376097391464442, 9.597089723785932), 0.,
       "Positive coincident cap entries below the overlap tolerance must advance to the later cutter exit."},
      {"boolean_intersection_rotated_boxes_rotated_face_normal", "boolean_intersection_rotated_boxes", "normals",
       ShapeSampleCategory::kSurface, Vec_t(0.20710678118654757, -0.79289321881345243, 0.),
       Vec_t(0.70710678118654757, 0.70710678118654757, 0.), false, Vec_t(0., 0., 0.), 0.,
       "Surface point on the rotated right constituent of an intersection; normal selection must compute "
       "SafetyToOut in constituent-local coordinates."},
      {"boolean_nested_transformed_subtraction_inner_cut_grazing", "boolean_nested_transformed_subtraction", "surface",
       ShapeSampleCategory::kSurface, Vec_t(2.8, 0., 0.), Vec_t(0., 0., 1.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the transformed cutter inner face that remains as the nested subtraction boundary."},
      {"boolean_subtraction_box_halfspace_cut_plane_exit", "boolean_subtraction_box_halfspace", "contracts",
       ShapeSampleCategory::kSurface, Vec_t(0., 0., 0.), Vec_t(0., 0., -1.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the finite clipping plane made by subtracting the half-space from the host box."},
      {"boolean_subtraction_tube_halfspace_cut_plane_exit", "boolean_subtraction_tube_halfspace", "contracts",
       ShapeSampleCategory::kSurface, Vec_t(0.5, -0.5, 0.), Vec_t(0., -0.70710678118654757, -0.70710678118654757),
       false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the finite clipping plane made by subtracting the oblique half-space from the transformed tube."},
      {"boolean_subtraction_halfspace_union_from_box_cut_plane_exit", "boolean_subtraction_halfspace_union_from_box",
       "contracts", ShapeSampleCategory::kSurface, Vec_t(5., -0.5, 0.),
       Vec_t(0., -0.70710678118654757, -0.70710678118654757), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the exposed oblique half-space plane of the nested union cutter outside the removed tube."},
      // These polyhedron-left subtraction probes complement random sampling by
      // hitting edge starts, shared planes, and grazing rays that are otherwise
      // zero-measure topologies.
      {"boolean_subtraction_polyhedron_z_slab_shared_edge_grazing", "boolean_subtraction_polyhedron_exact_z_slab",
       "surface", ShapeSampleCategory::kEdge, Vec_t(5., 0., 2.), Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the shared z-slab cut and outer polyhedron side, then grazes along the edge-like boundary."},
      {"boolean_subtraction_polyhedron_z_slab_shared_plane_entering", "boolean_subtraction_polyhedron_exact_z_slab",
       "contracts", ShapeSampleCategory::kSurface, Vec_t(0., 0., 2.), Vec_t(0., 0., 1.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the shared z-slab cut plane and enters the remaining upper polyhedron component."},
      {"boolean_subtraction_polyhedron_radial_shell_top_edge_grazing",
       "boolean_subtraction_polyhedron_exact_radial_shell", "surface", ShapeSampleCategory::kEdge, Vec_t(3., 0., 5.),
       Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the top edge of the inner prism left after subtracting the exactly matching radial shell."},
      {"boolean_subtraction_polyhedron_side_cut_tube_edge_grazing", "boolean_subtraction_polyhedron_side_cut_tube",
       "surface", ShapeSampleCategory::kEdge, Vec_t(5., 0.714142842854285, 0.), Vec_t(0., 0., 1.), false,
       Vec_t(0., 0., 0.), 0.,
       "Ray starts on the intersection edge between the left polyhedron side and the subtracted tube opening."},
      {"boolean_subtraction_polyhedron_phi_seam_rotated_top_edge_grazing",
       "boolean_subtraction_polyhedron_phi_seam_rotated", "surface", ShapeSampleCategory::kEdge,
       Vec_t(2.2275163104709197, 1.1349762493488669, 5.), Vec_t(0., 0., 1.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the rotated cutter phi seam where it meets the shared top z plane."},
      {"boolean_subtraction_polyhedron_near_coincident_cut_plane_grazing",
       "boolean_subtraction_polyhedron_near_coincident", "surface", ShapeSampleCategory::kSurface,
       Vec_t(2., 0., -20. * vecgeom::kConeTolerance), Vec_t(1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the near-coincident cutter top plane and grazes along that Boolean boundary."},

      // Preserve the original sampled point as a surface case, and move the inside
      // checks beyond the full band so they still reject premature zero exits.
      {"tet_sliver_full_band_base_exit", "tet_sliver_like", "surface_exit", ShapeSampleCategory::kSurface,
       Vec_t(22.567907070438881, 44.980948209916768, 8.2571758099080944e-10),
       Vec_t(0.36220811879952841, 0.17633486294854334, -0.9152656962787501), false, Vec_t(0., 0., 0.), 0.,
       "The sampled point 0.83*kTolerance above the base now exits from the surface band."},
      {"tet_sliver_inside_near_base_contracts", "tet_sliver_like", "contracts", ShapeSampleCategory::kInside,
       Vec_t(22.567907070438881, 44.980948209916768, 2. * vecgeom::kTolerance),
       Vec_t(0.36220811879952841, 0.17633486294854334, -0.9152656962787501), false, Vec_t(0., 0., 0.), 0.,
       "A strictly inside point near the base must retain the negative entry convention."},
      {"tet_sliver_inside_near_base_exit", "tet_sliver_like", "distance_to_out", ShapeSampleCategory::kInside,
       Vec_t(22.567907070438881, 44.980948209916768, 2. * vecgeom::kTolerance),
       Vec_t(0.36220811879952841, 0.17633486294854334, -0.9152656962787501), false, Vec_t(0., 0., 0.), 0.,
       "The positive base-plane crossing must not be snapped to zero for an inside point."},
      {"tet_sliver_inside_near_base_hit", "tet_sliver_like", "hit_consistency", ShapeSampleCategory::kInside,
       Vec_t(22.567907070438881, 44.980948209916768, 2. * vecgeom::kTolerance),
       Vec_t(0.36220811879952841, 0.17633486294854334, -0.9152656962787501), false, Vec_t(0., 0., 0.), 0.,
       "A near-base inside exit must propagate to the surface with consistent distances and safeties."},

      // Generic polycone
      {"generic_polycone_irregular_approach_surface_entry", "generic_polycone_irregular", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-10.255714418858162, 28.888105728486181, 13.896317480739965),
       Vec_t(0., 0., 0.), true, Vec_t(-8.9902453107837061, -0.22544771082342585, 2.3235363794225434), 0.,
       "The bounding-box approach puts this shallow ray in the surface band, allowing zero remaining entry."},
      {"generic_polycone_irregular_approach_surface_hit", "generic_polycone_irregular", "hit_consistency",
       ShapeSampleCategory::kOutside, Vec_t(-10.255714418858162, 28.888105728486181, 13.896317480739965),
       Vec_t(0., 0., 0.), true, Vec_t(-8.9902453107837061, -0.22544771082342585, 2.3235363794225434), 0.,
       "A zero entry after reaching the surface band must still run the propagated-hit consistency checks."},
      {"generic_polycone_irregular_surface_entering_outer_shell", "generic_polycone_irregular", "contracts",
       ShapeSampleCategory::kSurface, Vec_t(2.234812625997622, 8.71811978162044, 0.5),
       Vec_t(0.2898461953301249, -0.7252236297254806, 0.62453172052382588), false, Vec_t(0., 0., 0.), 0.,
       "Surface-entering replay ray on the irregular generic polycone outer shell where DistanceToIn and SafetyToIn "
       "previously stayed positive on a surface point."},
      {"generic_polycone_irregular_outside_entry_outer_shell_upper", "generic_polycone_irregular", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-19.158840713111452, -33.920580785138945, 13.220637837805752),
       Vec_t(0., 0., 0.), true, Vec_t(5.8765881963591688, -1.3579933407038025, 2.3590887344045499), 0.,
       "Outside-to-inside replay ray whose ApproachSolid point landed near the upper outer shell and previously "
       "collapsed to DistanceToIn == 0."},
      {"generic_polycone_irregular_outside_entry_outer_shell_mid", "generic_polycone_irregular", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-43.620431324114101, 33.367883641868751, -47.743502220288306),
       Vec_t(0., 0., 0.), true, Vec_t(-6.9768590480932753, -1.9493795535573799, 4.0939785634756207), 0.,
       "Outside-to-inside replay ray whose ApproachSolid point landed near the mid outer shell and previously "
       "collapsed to DistanceToIn == 0."},
      {"generic_polycone_irregular_shallow_surface_entry_outer_shell", "generic_polycone_irregular", "contracts",
       ShapeSampleCategory::kSurface, Vec_t(-5.135213975735361, 7.391182410373338, 0.12297458592897575),
       Vec_t(-0.18865236894158444, -0.13111298697105264, -0.97325210934282436), false, Vec_t(0., 0., 0.), 0.,
       "Shallow inward ray from the exact outer shell where the section cone kernel reported the later crossing "
       "instead of the zero DistanceToIn entry."},
      {"generic_polycone_irregular_inside_near_outer_shell_safety_to_in", "generic_polycone_irregular", "contracts",
       ShapeSampleCategory::kInside, Vec_t(7.9604176988052195, -2.9783436513347485, 0.30039621002943101),
       Vec_t(-0.17271031333314549, 0.27234560960769244, 0.94657224584063371), false, Vec_t(0., 0., 0.), 0.,
       "Inside point close to the irregular outer shell where SafetyToIn must keep the wrong-side negative "
       "convention instead of being clamped to zero."},
      {"generic_polycone_irregular_lower_corner_entering_to_out", "generic_polycone_irregular", "surface",
       ShapeSampleCategory::kSurface, Vec_t(-0.037247392199863581, 0.99930607546347894, 0.),
       Vec_t(0.5814130076837466, -0.20624047999702957, 0.78703480158550454), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the exposed lower RZ corner and points into the first section; DistanceToOut must skip the "
       "current boundary and return the next exit."},
      {"generic_polycone_zigzag_top_corner_entering_to_out", "generic_polycone_zigzag_profile", "surface",
       ShapeSampleCategory::kSurface, Vec_t(-0.91076575325808495, 9.9584389218216582, 140.),
       Vec_t(-0.75238141223081711, -0.57721172253262865, -0.3174095743680031), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts on the exposed top corner of the zig-zag contour and points into the last section; DistanceToOut "
       "must not report the starting surface."},
      {"cuttube_section_inner_cut_plane_grazing", "cuttube_section_inner", "surface", ShapeSampleCategory::kSurface,
       Vec_t(4.1438716887445688, 0., -0.20947942872035785),
       Vec_t(0.46997756897067333, 0.5375170920854937, 0.70014031478009531), false, Vec_t(0., 0., 0.), 0.,
       "Smooth cut-plane surface replay whose grazing direction previously drove the embedded infinite-z tube path "
       "through invalid z-plane arithmetic."},
      {"cuttube_section_inner_cap_band_radial_entry", "cuttube_section_inner", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(1.4317397622622761, 2.6363081205685708, -7.0010203138069933),
       Vec_t(0., 0., 0.), true,
       Vec_t(1.4317397622622761, 2.6363081205685708, -7.0010203138069933) +
           0.1 * Vec_t(.93541434315795147, -.2314550310668623, .26726124898349218),
       0.,
       "Start in the inner hole behind both cut planes: a backward lower-cap intersection must not reject the "
       "forward radial entry."},
      {"cuttube_section_inner_upper_cap_band_radial_entry", "cuttube_section_inner", "distance_to_in",
       ShapeSampleCategory::kOutside, Vec_t(-1.4317397622622761, 2.6363081205685708, 7.0010203138069933),
       Vec_t(0., 0., 0.), true, Vec_t(-1.5, 2.6131626174618847, 6.9742941889086438), 0.,
       "Start in the inner hole behind the upper cut plane must retain its forward radial entry."},

      // CutTube DistanceToOut exit-normal contract. The section covers all
      // six surfaces, all twelve pairwise edge classes, and all eight
      // three-surface vertices.
      MakeExitNormalCase("cuttube_exit_normal_bottom_surface", "cuttube_section_inner", "surface", "bottom",
                         cutTubeInterior, CutTubePlanePoint(4., cutTubePhiMid, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kRequired, {cutTubeBottomNormal},
                         "Exit through the interior of the lower cut plane."),
      MakeExitNormalCase("cuttube_exit_normal_top_surface", "cuttube_section_inner", "surface", "top", cutTubeInterior,
                         CutTubePlanePoint(4., cutTubePhiMid, 10., cutTubeTopNormal), ExitNormalValidity::kRequired,
                         {cutTubeTopNormal}, "Exit through the interior of the upper cut plane."),
      MakeExitNormalCase("cuttube_exit_normal_outer_surface", "cuttube_section_inner", "surface", "outer",
                         cutTubeInterior, ConeTopologyPoint(5., cutTubePhiMid, 0.), ExitNormalValidity::kRequired,
                         {cutTubeOuterNormal}, "Exit through the smooth outer cylindrical surface."),
      MakeExitNormalCase("cuttube_exit_normal_inner_surface", "cuttube_section_inner", "surface", "inner",
                         cutTubeInterior, ConeTopologyPoint(3., cutTubePhiMid, 0.), ExitNormalValidity::kForbidden, {},
                         "Exit through the non-supporting inner cylindrical surface."),
      MakeExitNormalCase("cuttube_exit_normal_start_phi_surface", "cuttube_section_inner", "surface", "phi_start",
                         cutTubeInterior, ConeTopologyPoint(4., cutTubePhiStart, 0.), ExitNormalValidity::kRequired,
                         {cutTubePhiStartNormal}, "Exit through the supporting start-phi plane."),
      MakeExitNormalCase("cuttube_exit_normal_end_phi_surface", "cuttube_section_inner", "surface", "phi_end",
                         cutTubeInterior, ConeTopologyPoint(4., cutTubePhiEnd, 0.), ExitNormalValidity::kRequired,
                         {cutTubePhiEndNormal}, "Exit through the supporting end-phi plane."),

      MakeExitNormalCase("cuttube_exit_normal_bottom_outer_edge", "cuttube_section_inner", "edge", "bottom+outer",
                         cutTubeInterior, CutTubePlanePoint(5., cutTubePhiMid, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kRequired, {cutTubeBottomNormal, cutTubeOuterNormal},
                         "Exit on the lower-cut/outer-cylinder edge."),
      MakeExitNormalCase("cuttube_exit_normal_top_outer_edge", "cuttube_section_inner", "edge", "top+outer",
                         cutTubeInterior, CutTubePlanePoint(5., cutTubePhiMid, 10., cutTubeTopNormal),
                         ExitNormalValidity::kRequired, {cutTubeTopNormal, cutTubeOuterNormal},
                         "Exit on the upper-cut/outer-cylinder edge."),
      MakeExitNormalCase("cuttube_exit_normal_bottom_inner_edge", "cuttube_section_inner", "edge", "bottom+inner",
                         cutTubeInterior, CutTubePlanePoint(3., cutTubePhiMid, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kOptional, {cutTubeBottomNormal},
                         "Exit on the lower-cut/inner-cylinder edge."),
      MakeExitNormalCase("cuttube_exit_normal_top_inner_edge", "cuttube_section_inner", "edge", "top+inner",
                         cutTubeInterior, CutTubePlanePoint(3., cutTubePhiMid, 10., cutTubeTopNormal),
                         ExitNormalValidity::kOptional, {cutTubeTopNormal},
                         "Exit on the upper-cut/inner-cylinder edge."),
      MakeExitNormalCase("cuttube_exit_normal_bottom_start_phi_edge", "cuttube_section_inner", "edge",
                         "bottom+phi_start", cutTubeInterior,
                         CutTubePlanePoint(4., cutTubePhiStart, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kRequired, {cutTubeBottomNormal, cutTubePhiStartNormal},
                         "Exit on the lower-cut/start-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_bottom_end_phi_edge", "cuttube_section_inner", "edge", "bottom+phi_end",
                         cutTubeInterior, CutTubePlanePoint(4., cutTubePhiEnd, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kRequired, {cutTubeBottomNormal, cutTubePhiEndNormal},
                         "Exit on the lower-cut/end-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_top_start_phi_edge", "cuttube_section_inner", "edge", "top+phi_start",
                         cutTubeInterior, CutTubePlanePoint(4., cutTubePhiStart, 10., cutTubeTopNormal),
                         ExitNormalValidity::kRequired, {cutTubeTopNormal, cutTubePhiStartNormal},
                         "Exit on the upper-cut/start-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_top_end_phi_edge", "cuttube_section_inner", "edge", "top+phi_end",
                         cutTubeInterior, CutTubePlanePoint(4., cutTubePhiEnd, 10., cutTubeTopNormal),
                         ExitNormalValidity::kRequired, {cutTubeTopNormal, cutTubePhiEndNormal},
                         "Exit on the upper-cut/end-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_outer_start_phi_edge", "cuttube_section_inner", "edge", "outer+phi_start",
                         cutTubeInterior, ConeTopologyPoint(5., cutTubePhiStart, 0.), ExitNormalValidity::kRequired,
                         {ConeTopologyPoint(1., cutTubePhiStart, 0.), cutTubePhiStartNormal},
                         "Exit on the outer-cylinder/start-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_outer_end_phi_edge", "cuttube_section_inner", "edge", "outer+phi_end",
                         cutTubeInterior, ConeTopologyPoint(5., cutTubePhiEnd, 0.), ExitNormalValidity::kRequired,
                         {ConeTopologyPoint(1., cutTubePhiEnd, 0.), cutTubePhiEndNormal},
                         "Exit on the outer-cylinder/end-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_inner_start_phi_edge", "cuttube_section_inner", "edge", "inner+phi_start",
                         cutTubeInnerStartOrigin, ConeTopologyPoint(3., cutTubePhiStart, 0.),
                         ExitNormalValidity::kOptional, {cutTubePhiStartNormal},
                         "Exit on the inner-cylinder/start-phi edge."),
      MakeExitNormalCase("cuttube_exit_normal_inner_end_phi_edge", "cuttube_section_inner", "edge", "inner+phi_end",
                         cutTubeInnerEndOrigin, ConeTopologyPoint(3., cutTubePhiEnd, 0.), ExitNormalValidity::kOptional,
                         {cutTubePhiEndNormal}, "Exit on the inner-cylinder/end-phi edge."),

      MakeExitNormalCase("cuttube_exit_normal_bottom_outer_start_vertex", "cuttube_section_inner", "vertex",
                         "bottom+outer+phi_start", cutTubeInterior,
                         CutTubePlanePoint(5., cutTubePhiStart, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kRequired,
                         {cutTubeBottomNormal, ConeTopologyPoint(1., cutTubePhiStart, 0.), cutTubePhiStartNormal},
                         "Exit on the lower-cut/outer/start-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_bottom_outer_end_vertex", "cuttube_section_inner", "vertex",
                         "bottom+outer+phi_end", cutTubeInterior,
                         CutTubePlanePoint(5., cutTubePhiEnd, -10., cutTubeBottomNormal), ExitNormalValidity::kRequired,
                         {cutTubeBottomNormal, ConeTopologyPoint(1., cutTubePhiEnd, 0.), cutTubePhiEndNormal},
                         "Exit on the lower-cut/outer/end-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_top_outer_start_vertex", "cuttube_section_inner", "vertex",
                         "top+outer+phi_start", cutTubeInterior,
                         CutTubePlanePoint(5., cutTubePhiStart, 10., cutTubeTopNormal), ExitNormalValidity::kRequired,
                         {cutTubeTopNormal, ConeTopologyPoint(1., cutTubePhiStart, 0.), cutTubePhiStartNormal},
                         "Exit on the upper-cut/outer/start-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_top_outer_end_vertex", "cuttube_section_inner", "vertex",
                         "top+outer+phi_end", cutTubeInterior,
                         CutTubePlanePoint(5., cutTubePhiEnd, 10., cutTubeTopNormal), ExitNormalValidity::kRequired,
                         {cutTubeTopNormal, ConeTopologyPoint(1., cutTubePhiEnd, 0.), cutTubePhiEndNormal},
                         "Exit on the upper-cut/outer/end-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_bottom_inner_start_vertex", "cuttube_section_inner", "vertex",
                         "bottom+inner+phi_start", cutTubeInnerStartOrigin,
                         CutTubePlanePoint(3., cutTubePhiStart, -10., cutTubeBottomNormal),
                         ExitNormalValidity::kOptional, {cutTubeBottomNormal, cutTubePhiStartNormal},
                         "Exit on the lower-cut/inner/start-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_bottom_inner_end_vertex", "cuttube_section_inner", "vertex",
                         "bottom+inner+phi_end", cutTubeInnerEndOrigin,
                         CutTubePlanePoint(3., cutTubePhiEnd, -10., cutTubeBottomNormal), ExitNormalValidity::kOptional,
                         {cutTubeBottomNormal, cutTubePhiEndNormal}, "Exit on the lower-cut/inner/end-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_top_inner_start_vertex", "cuttube_section_inner", "vertex",
                         "top+inner+phi_start", cutTubeInnerStartOrigin,
                         CutTubePlanePoint(3., cutTubePhiStart, 10., cutTubeTopNormal), ExitNormalValidity::kOptional,
                         {cutTubeTopNormal, cutTubePhiStartNormal}, "Exit on the upper-cut/inner/start-phi vertex."),
      MakeExitNormalCase("cuttube_exit_normal_top_inner_end_vertex", "cuttube_section_inner", "vertex",
                         "top+inner+phi_end", cutTubeInnerEndOrigin,
                         CutTubePlanePoint(3., cutTubePhiEnd, 10., cutTubeTopNormal), ExitNormalValidity::kOptional,
                         {cutTubeTopNormal, cutTubePhiEndNormal}, "Exit on the upper-cut/inner/end-phi vertex."),
      // Cone DistanceToOut exit-normal contract. These rays explicitly cover
      // all six boundary surfaces, every pairwise edge class, and all eight
      // three-surface vertices of a hollow phi-section cone.
      MakeExitNormalCase("cone_exit_normal_lower_cap_surface", "cone_narrow_phi", "surface", "zmin", coneInterior,
                         ConeTopologyPoint(2.25, conePhiMid, -10.), ExitNormalValidity::kRequired, {lowerNormal},
                         "Exit through the interior of the lower annular cap."),
      MakeExitNormalCase("cone_exit_normal_upper_cap_surface", "cone_narrow_phi", "surface", "zmax", coneInterior,
                         ConeTopologyPoint(5., conePhiMid, 10.), ExitNormalValidity::kRequired, {upperNormal},
                         "Exit through the interior of the upper annular cap."),
      MakeExitNormalCase("cone_exit_normal_outer_surface", "cone_narrow_phi", "surface", "outer", coneInterior,
                         ConeTopologyPoint(5.5, conePhiMid, 0.), ExitNormalValidity::kRequired,
                         {ConeOuterNormal(conePhiMid, 0.15)}, "Exit through the smooth outer conical surface."),
      MakeExitNormalCase("cone_exit_normal_inner_surface", "cone_narrow_phi", "surface", "inner", coneInterior,
                         ConeTopologyPoint(1.75, conePhiMid, 0.), ExitNormalValidity::kForbidden, {},
                         "Exit through the non-supporting inner conical surface."),
      MakeExitNormalCase("cone_exit_normal_start_phi_surface", "cone_narrow_phi", "surface", "phi_start", coneInterior,
                         ConeTopologyPoint(3.5, conePhiStart, 0.), ExitNormalValidity::kRequired, {phiStartNormal},
                         "Exit through the supporting start-phi plane."),
      MakeExitNormalCase("cone_exit_normal_end_phi_surface", "cone_narrow_phi", "surface", "phi_end", coneInterior,
                         ConeTopologyPoint(3.5, conePhiEnd, 0.), ExitNormalValidity::kRequired, {phiEndNormal},
                         "Exit through the supporting end-phi plane."),

      MakeExitNormalCase("cone_exit_normal_lower_outer_edge", "cone_narrow_phi", "edge", "zmin+outer", coneInterior,
                         ConeTopologyPoint(4., conePhiMid, -10.), ExitNormalValidity::kRequired,
                         {lowerNormal, ConeOuterNormal(conePhiMid, 0.15)}, "Exit on the lower-cap/outer-cone edge."),
      MakeExitNormalCase("cone_exit_normal_upper_outer_edge", "cone_narrow_phi", "edge", "zmax+outer", coneInterior,
                         ConeTopologyPoint(7., conePhiMid, 10.), ExitNormalValidity::kRequired,
                         {upperNormal, ConeOuterNormal(conePhiMid, 0.15)}, "Exit on the upper-cap/outer-cone edge."),
      MakeExitNormalCase("cone_exit_normal_lower_inner_edge", "cone_narrow_phi", "edge", "zmin+inner", coneInterior,
                         ConeTopologyPoint(0.5, conePhiMid, -10.), ExitNormalValidity::kOptional, {lowerNormal},
                         "Exit on the lower-cap/inner-cone edge."),
      MakeExitNormalCase("cone_exit_normal_upper_inner_edge", "cone_narrow_phi", "edge", "zmax+inner", coneInterior,
                         ConeTopologyPoint(3., conePhiMid, 10.), ExitNormalValidity::kOptional, {upperNormal},
                         "Exit on the upper-cap/inner-cone edge."),
      MakeExitNormalCase("cone_exit_normal_lower_start_phi_edge", "cone_narrow_phi", "edge", "zmin+phi_start",
                         coneInterior, ConeTopologyPoint(2.25, conePhiStart, -10.), ExitNormalValidity::kRequired,
                         {lowerNormal, phiStartNormal}, "Exit on the lower-cap/start-phi edge."),
      MakeExitNormalCase("cone_exit_normal_lower_end_phi_edge", "cone_narrow_phi", "edge", "zmin+phi_end", coneInterior,
                         ConeTopologyPoint(2.25, conePhiEnd, -10.), ExitNormalValidity::kRequired,
                         {lowerNormal, phiEndNormal}, "Exit on the lower-cap/end-phi edge."),
      MakeExitNormalCase("cone_exit_normal_upper_start_phi_edge", "cone_narrow_phi", "edge", "zmax+phi_start",
                         coneInterior, ConeTopologyPoint(5., conePhiStart, 10.), ExitNormalValidity::kRequired,
                         {upperNormal, phiStartNormal}, "Exit on the upper-cap/start-phi edge."),
      MakeExitNormalCase("cone_exit_normal_upper_end_phi_edge", "cone_narrow_phi", "edge", "zmax+phi_end", coneInterior,
                         ConeTopologyPoint(5., conePhiEnd, 10.), ExitNormalValidity::kRequired,
                         {upperNormal, phiEndNormal}, "Exit on the upper-cap/end-phi edge."),
      MakeExitNormalCase("cone_exit_normal_outer_start_phi_edge", "cone_narrow_phi", "edge", "outer+phi_start",
                         coneInterior, ConeTopologyPoint(5.5, conePhiStart, 0.), ExitNormalValidity::kRequired,
                         {ConeOuterNormal(conePhiStart, 0.15), phiStartNormal},
                         "Exit on the outer-cone/start-phi edge."),
      MakeExitNormalCase("cone_exit_normal_outer_end_phi_edge", "cone_narrow_phi", "edge", "outer+phi_end",
                         coneInterior, ConeTopologyPoint(5.5, conePhiEnd, 0.), ExitNormalValidity::kRequired,
                         {ConeOuterNormal(conePhiEnd, 0.15), phiEndNormal}, "Exit on the outer-cone/end-phi edge."),
      MakeExitNormalCase("cone_exit_normal_inner_start_phi_edge", "cone_narrow_phi", "edge", "inner+phi_start",
                         coneInterior, ConeTopologyPoint(1.75, conePhiStart, 0.), ExitNormalValidity::kOptional,
                         {phiStartNormal}, "Exit on the inner-cone/start-phi edge."),
      MakeExitNormalCase("cone_exit_normal_inner_end_phi_edge", "cone_narrow_phi", "edge", "inner+phi_end",
                         coneInterior, ConeTopologyPoint(1.75, conePhiEnd, 0.), ExitNormalValidity::kOptional,
                         {phiEndNormal}, "Exit on the inner-cone/end-phi edge."),

      MakeExitNormalCase("cone_exit_normal_lower_outer_start_vertex", "cone_narrow_phi", "vertex",
                         "zmin+outer+phi_start", coneInterior, ConeTopologyPoint(4., conePhiStart, -10.),
                         ExitNormalValidity::kRequired,
                         {lowerNormal, ConeOuterNormal(conePhiStart, 0.15), phiStartNormal},
                         "Exit on the lower/outer/start-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_lower_outer_end_vertex", "cone_narrow_phi", "vertex", "zmin+outer+phi_end",
                         coneInterior, ConeTopologyPoint(4., conePhiEnd, -10.), ExitNormalValidity::kRequired,
                         {lowerNormal, ConeOuterNormal(conePhiEnd, 0.15), phiEndNormal},
                         "Exit on the lower/outer/end-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_upper_outer_start_vertex", "cone_narrow_phi", "vertex",
                         "zmax+outer+phi_start", coneInterior, ConeTopologyPoint(7., conePhiStart, 10.),
                         ExitNormalValidity::kRequired,
                         {upperNormal, ConeOuterNormal(conePhiStart, 0.15), phiStartNormal},
                         "Exit on the upper/outer/start-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_upper_outer_end_vertex", "cone_narrow_phi", "vertex", "zmax+outer+phi_end",
                         coneInterior, ConeTopologyPoint(7., conePhiEnd, 10.), ExitNormalValidity::kRequired,
                         {upperNormal, ConeOuterNormal(conePhiEnd, 0.15), phiEndNormal},
                         "Exit on the upper/outer/end-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_lower_inner_start_vertex", "cone_narrow_phi", "vertex",
                         "zmin+inner+phi_start", coneInterior, ConeTopologyPoint(0.5, conePhiStart, -10.),
                         ExitNormalValidity::kOptional, {lowerNormal, phiStartNormal},
                         "Exit on the lower/inner/start-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_lower_inner_end_vertex", "cone_narrow_phi", "vertex", "zmin+inner+phi_end",
                         coneInterior, ConeTopologyPoint(0.5, conePhiEnd, -10.), ExitNormalValidity::kOptional,
                         {lowerNormal, phiEndNormal}, "Exit on the lower/inner/end-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_upper_inner_start_vertex", "cone_narrow_phi", "vertex",
                         "zmax+inner+phi_start", coneInterior, ConeTopologyPoint(3., conePhiStart, 10.),
                         ExitNormalValidity::kOptional, {upperNormal, phiStartNormal},
                         "Exit on the upper/inner/start-phi vertex."),
      MakeExitNormalCase("cone_exit_normal_upper_inner_end_vertex", "cone_narrow_phi", "vertex", "zmax+inner+phi_end",
                         coneInterior, ConeTopologyPoint(3., conePhiEnd, 10.), ExitNormalValidity::kOptional,
                         {upperNormal, phiEndNormal}, "Exit on the upper/inner/end-phi vertex."),

      MakeExitNormalCase("cone_exit_normal_wide_start_phi_surface", "cone_section", "surface", "phi_start",
                         ConeTopologyPoint(3., vecgeom::kPi / 9. + 0.2, 0.),
                         ConeTopologyPoint(3., vecgeom::kPi / 9., 0.), ExitNormalValidity::kForbidden, {},
                         "A wide phi section has no supporting plane at its start-phi boundary."),
      MakeExitNormalCase("cone_exit_normal_wide_end_phi_surface", "cone_section", "surface", "phi_end",
                         ConeTopologyPoint(3., vecgeom::kPi / 9. + 1.3 * vecgeom::kPi - 0.2, 0.),
                         ConeTopologyPoint(3., vecgeom::kPi / 9. + 1.3 * vecgeom::kPi, 0.),
                         ExitNormalValidity::kForbidden, {},
                         "A wide phi section has no supporting plane at its end-phi boundary."),

      // Polycone DistanceToOut exit-normal contract. The hollow stepped
      // narrow sector exposes all eight surface classes, all eighteen
      // pairwise edge classes, and all twelve triple-surface vertices.
      MakeExitNormalCase("polycone_exit_normal_bottom_surface", "polycone_narrow_sector", "surface", "zmin",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiMid, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal}, "Exit through the global bottom cap."),
      MakeExitNormalCase("polycone_exit_normal_top_surface", "polycone_narrow_sector", "surface", "zmax",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiMid, 20.), ExitNormalValidity::kRequired,
                         {upperNormal}, "Exit through the global top cap."),
      MakeExitNormalCase("polycone_exit_normal_recessed_outer_surface", "polycone_narrow_sector", "surface",
                         "recessed_outer", polyconeInterior, ConeTopologyPoint(20., polyconePhiMid, -10.),
                         ExitNormalValidity::kForbidden, {},
                         "The recessed lower outer wall does not support the complete contour."),
      MakeExitNormalCase("polycone_exit_normal_supporting_outer_surface", "polycone_narrow_sector", "surface",
                         "supporting_outer", polyconeInterior, ConeTopologyPoint(30., polyconePhiMid, 10.),
                         ExitNormalValidity::kRequired, {polyconeOuterMidNormal},
                         "The upper outer wall supports the complete contour."),
      MakeExitNormalCase("polycone_exit_normal_inner_surface", "polycone_narrow_sector", "surface", "inner",
                         polyconeInterior, ConeTopologyPoint(5., polyconePhiMid, 10.), ExitNormalValidity::kForbidden,
                         {}, "The hollow inner wall has no supporting exit plane."),
      MakeExitNormalCase("polycone_exit_normal_internal_step_surface", "polycone_narrow_sector", "surface",
                         "internal_step", polyconeInterior, ConeTopologyPoint(25., polyconePhiMid, 0.),
                         ExitNormalValidity::kForbidden, {},
                         "The exposed internal step plane has solid on both sides of its plane."),
      MakeExitNormalCase("polycone_exit_normal_start_phi_surface", "polycone_narrow_sector", "surface", "phi_start",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiStart, 10.), ExitNormalValidity::kRequired,
                         {polyconePhiStartNormal}, "The narrow sector start-phi plane supports the complete solid."),
      MakeExitNormalCase("polycone_exit_normal_end_phi_surface", "polycone_narrow_sector", "surface", "phi_end",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiEnd, 10.), ExitNormalValidity::kRequired,
                         {polyconePhiEndNormal}, "The narrow sector end-phi plane supports the complete solid."),

      MakeExitNormalCase("polycone_exit_normal_bottom_inner_edge", "polycone_narrow_sector", "edge", "zmin+inner",
                         polyconeInterior, ConeTopologyPoint(5., polyconePhiMid, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal}, "Exit on the bottom-cap/inner-wall edge."),
      MakeExitNormalCase("polycone_exit_normal_bottom_recessed_outer_edge", "polycone_narrow_sector", "edge",
                         "zmin+recessed_outer", polyconeInterior, ConeTopologyPoint(20., polyconePhiMid, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal}, "Exit on the bottom-cap/recessed-outer edge."),
      MakeExitNormalCase("polycone_exit_normal_recessed_outer_step_edge", "polycone_narrow_sector", "edge",
                         "recessed_outer+internal_step", polyconeInterior, ConeTopologyPoint(20., polyconePhiMid, 0.),
                         ExitNormalValidity::kForbidden, {},
                         "Neither incident face at the inner step circle supports the complete solid."),
      MakeExitNormalCase("polycone_exit_normal_step_supporting_outer_edge", "polycone_narrow_sector", "edge",
                         "internal_step+supporting_outer", polyconeInterior, ConeTopologyPoint(30., polyconePhiMid, 0.),
                         ExitNormalValidity::kRequired, {polyconeOuterMidNormal},
                         "The outer wall supports the outer step circle."),
      MakeExitNormalCase("polycone_exit_normal_top_supporting_outer_edge", "polycone_narrow_sector", "edge",
                         "zmax+supporting_outer", polyconeInterior, ConeTopologyPoint(30., polyconePhiMid, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyconeOuterMidNormal},
                         "Exit on the top-cap/supporting-outer edge."),
      MakeExitNormalCase("polycone_exit_normal_top_inner_edge", "polycone_narrow_sector", "edge", "zmax+inner",
                         polyconeInterior, ConeTopologyPoint(5., polyconePhiMid, 20.), ExitNormalValidity::kRequired,
                         {upperNormal}, "Exit on the top-cap/inner-wall edge."),

      MakeExitNormalCase("polycone_exit_normal_bottom_start_phi_edge", "polycone_narrow_sector", "edge",
                         "zmin+phi_start", polyconeInterior, ConeTopologyPoint(10., polyconePhiStart, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal, polyconePhiStartNormal},
                         "Exit on the bottom-cap/start-phi edge."),
      MakeExitNormalCase("polycone_exit_normal_bottom_end_phi_edge", "polycone_narrow_sector", "edge", "zmin+phi_end",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiEnd, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal, polyconePhiEndNormal}, "Exit on the bottom-cap/end-phi edge."),
      MakeExitNormalCase("polycone_exit_normal_recessed_outer_start_phi_edge", "polycone_narrow_sector", "edge",
                         "recessed_outer+phi_start", polyconeInterior, ConeTopologyPoint(20., polyconePhiStart, -10.),
                         ExitNormalValidity::kRequired, {polyconePhiStartNormal},
                         "The start-phi plane supports the recessed outer edge."),
      MakeExitNormalCase("polycone_exit_normal_recessed_outer_end_phi_edge", "polycone_narrow_sector", "edge",
                         "recessed_outer+phi_end", polyconeInterior, ConeTopologyPoint(20., polyconePhiEnd, -10.),
                         ExitNormalValidity::kRequired, {polyconePhiEndNormal},
                         "The end-phi plane supports the recessed outer edge."),
      MakeExitNormalCase("polycone_exit_normal_step_start_phi_edge", "polycone_narrow_sector", "edge",
                         "internal_step+phi_start", polyconeInterior, ConeTopologyPoint(25., polyconePhiStart, 0.),
                         ExitNormalValidity::kRequired, {polyconePhiStartNormal},
                         "The start-phi plane supports the internal-step edge."),
      MakeExitNormalCase("polycone_exit_normal_step_end_phi_edge", "polycone_narrow_sector", "edge",
                         "internal_step+phi_end", polyconeInterior, ConeTopologyPoint(25., polyconePhiEnd, 0.),
                         ExitNormalValidity::kRequired, {polyconePhiEndNormal},
                         "The end-phi plane supports the internal-step edge."),
      MakeExitNormalCase("polycone_exit_normal_supporting_outer_start_phi_edge", "polycone_narrow_sector", "edge",
                         "supporting_outer+phi_start", polyconeInterior, ConeTopologyPoint(30., polyconePhiStart, 10.),
                         ExitNormalValidity::kRequired, {polyconeOuterStartNormal, polyconePhiStartNormal},
                         "Both the upper outer wall and start-phi plane support this edge."),
      MakeExitNormalCase("polycone_exit_normal_supporting_outer_end_phi_edge", "polycone_narrow_sector", "edge",
                         "supporting_outer+phi_end", polyconeInterior, ConeTopologyPoint(30., polyconePhiEnd, 10.),
                         ExitNormalValidity::kRequired, {polyconeOuterEndNormal, polyconePhiEndNormal},
                         "Both the upper outer wall and end-phi plane support this edge."),
      MakeExitNormalCase("polycone_exit_normal_top_start_phi_edge", "polycone_narrow_sector", "edge", "zmax+phi_start",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiStart, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, polyconePhiStartNormal}, "Exit on the top-cap/start-phi edge."),
      MakeExitNormalCase("polycone_exit_normal_top_end_phi_edge", "polycone_narrow_sector", "edge", "zmax+phi_end",
                         polyconeInterior, ConeTopologyPoint(10., polyconePhiEnd, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, polyconePhiEndNormal}, "Exit on the top-cap/end-phi edge."),
      MakeExitNormalCase("polycone_exit_normal_inner_start_phi_edge", "polycone_narrow_sector", "edge",
                         "inner+phi_start", polyconeInterior, ConeTopologyPoint(5., polyconePhiStart, 10.),
                         ExitNormalValidity::kRequired, {polyconePhiStartNormal},
                         "The start-phi plane supports the inner-wall edge."),
      MakeExitNormalCase("polycone_exit_normal_inner_end_phi_edge", "polycone_narrow_sector", "edge", "inner+phi_end",
                         polyconeInterior, ConeTopologyPoint(5., polyconePhiEnd, 10.), ExitNormalValidity::kRequired,
                         {polyconePhiEndNormal}, "The end-phi plane supports the inner-wall edge."),

      MakeExitNormalCase("polycone_exit_normal_bottom_inner_start_vertex", "polycone_narrow_sector", "vertex",
                         "zmin+inner+phi_start", polyconeInterior, ConeTopologyPoint(5., polyconePhiStart, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal, polyconePhiStartNormal},
                         "Exit on the bottom/inner/start-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_bottom_inner_end_vertex", "polycone_narrow_sector", "vertex",
                         "zmin+inner+phi_end", polyconeInterior, ConeTopologyPoint(5., polyconePhiEnd, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal, polyconePhiEndNormal},
                         "Exit on the bottom/inner/end-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_bottom_recessed_outer_start_vertex", "polycone_narrow_sector", "vertex",
                         "zmin+recessed_outer+phi_start", polyconeInterior,
                         ConeTopologyPoint(20., polyconePhiStart, -20.), ExitNormalValidity::kRequired,
                         {lowerNormal, polyconePhiStartNormal}, "Exit on the bottom/recessed-outer/start-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_bottom_recessed_outer_end_vertex", "polycone_narrow_sector", "vertex",
                         "zmin+recessed_outer+phi_end", polyconeInterior, ConeTopologyPoint(20., polyconePhiEnd, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal, polyconePhiEndNormal},
                         "Exit on the bottom/recessed-outer/end-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_recessed_outer_step_start_vertex", "polycone_narrow_sector", "vertex",
                         "recessed_outer+internal_step+phi_start", polyconeInterior,
                         ConeTopologyPoint(20., polyconePhiStart, 0.), ExitNormalValidity::kRequired,
                         {polyconePhiStartNormal}, "Only the start-phi plane supports the inner step vertex."),
      MakeExitNormalCase("polycone_exit_normal_recessed_outer_step_end_vertex", "polycone_narrow_sector", "vertex",
                         "recessed_outer+internal_step+phi_end", polyconeInterior,
                         ConeTopologyPoint(20., polyconePhiEnd, 0.), ExitNormalValidity::kRequired,
                         {polyconePhiEndNormal}, "Only the end-phi plane supports the inner step vertex."),
      MakeExitNormalCase("polycone_exit_normal_step_supporting_outer_start_vertex", "polycone_narrow_sector", "vertex",
                         "internal_step+supporting_outer+phi_start", polyconeInterior,
                         ConeTopologyPoint(30., polyconePhiStart, 0.), ExitNormalValidity::kRequired,
                         {polyconeOuterStartNormal, polyconePhiStartNormal},
                         "The outer wall and start-phi plane support the outer step vertex."),
      MakeExitNormalCase("polycone_exit_normal_step_supporting_outer_end_vertex", "polycone_narrow_sector", "vertex",
                         "internal_step+supporting_outer+phi_end", polyconeInterior,
                         ConeTopologyPoint(30., polyconePhiEnd, 0.), ExitNormalValidity::kRequired,
                         {polyconeOuterEndNormal, polyconePhiEndNormal},
                         "The outer wall and end-phi plane support the outer step vertex."),
      MakeExitNormalCase("polycone_exit_normal_top_supporting_outer_start_vertex", "polycone_narrow_sector", "vertex",
                         "zmax+supporting_outer+phi_start", polyconeInterior,
                         ConeTopologyPoint(30., polyconePhiStart, 20.), ExitNormalValidity::kRequired,
                         {upperNormal, polyconeOuterStartNormal, polyconePhiStartNormal},
                         "All three incident planes support the top/outer/start-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_top_supporting_outer_end_vertex", "polycone_narrow_sector", "vertex",
                         "zmax+supporting_outer+phi_end", polyconeInterior, ConeTopologyPoint(30., polyconePhiEnd, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyconeOuterEndNormal, polyconePhiEndNormal},
                         "All three incident planes support the top/outer/end-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_top_inner_start_vertex", "polycone_narrow_sector", "vertex",
                         "zmax+inner+phi_start", polyconeInterior, ConeTopologyPoint(5., polyconePhiStart, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyconePhiStartNormal},
                         "Exit on the top/inner/start-phi vertex."),
      MakeExitNormalCase("polycone_exit_normal_top_inner_end_vertex", "polycone_narrow_sector", "vertex",
                         "zmax+inner+phi_end", polyconeInterior, ConeTopologyPoint(5., polyconePhiEnd, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyconePhiEndNormal},
                         "Exit on the top/inner/end-phi vertex."),

      MakeExitNormalCase("polycone_exit_normal_wide_start_phi_surface", "polycone_many_section_sector", "surface",
                         "phi_start", ConeTopologyPoint(10., 1.95, 60.), ConeTopologyPoint(10., 0.2, 60.),
                         ExitNormalValidity::kForbidden, {},
                         "A wide Polycone sector has no supporting plane at its start-phi boundary."),
      MakeExitNormalCase("polycone_exit_normal_wide_end_phi_surface", "polycone_many_section_sector", "surface",
                         "phi_end", ConeTopologyPoint(10., 1.95, 60.), ConeTopologyPoint(10., 3.7, 60.),
                         ExitNormalValidity::kForbidden, {},
                         "A wide Polycone sector has no supporting plane at its end-phi boundary."),

      // Polyhedron DistanceToOut exit-normal contract. The stepped narrow
      // sector covers every face family, pairwise edge family, and triple-face
      // vertex family, including the polygon-specific facet seams.
      {"polyhedron_inner_edge_continue_to_phi_start", "polyhedron_narrow_sector", "contracts",
       ShapeSampleCategory::kSurface, PolyhedronCornerPoint(5., polyhedronSeamPhi, 10., polyhedronHalfSidePhi),
       Vec_t(std::sin(polyhedronSeamPhi), -std::cos(polyhedronSeamPhi), 0.), false, Vec_t(0.), 0.,
       "An inner-edge ray moving towards start phi enters material, not the hole."},
      {"polyhedron_inner_edge_continue_to_phi_end", "polyhedron_narrow_sector", "contracts",
       ShapeSampleCategory::kSurface, PolyhedronCornerPoint(5., polyhedronSeamPhi, 10., polyhedronHalfSidePhi),
       Vec_t(-std::sin(polyhedronSeamPhi), std::cos(polyhedronSeamPhi), 0.), false, Vec_t(0.), 0.,
       "An inner-edge ray moving towards end phi enters material, not the hole."},
      MakeExitNormalCase("polyhedron_exit_normal_bottom_surface", "polyhedron_narrow_sector", "surface", "zmin",
                         polyhedronInterior, ConeTopologyPoint(10., polyhedronFacetPhi, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal}, "Exit through the global bottom cap."),
      MakeExitNormalCase("polyhedron_exit_normal_top_surface", "polyhedron_narrow_sector", "surface", "zmax",
                         polyhedronInterior, ConeTopologyPoint(10., polyhedronFacetPhi, 20.),
                         ExitNormalValidity::kRequired, {upperNormal}, "Exit through the global top cap."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_outer_surface", "polyhedron_narrow_sector", "surface",
                         "recessed_outer", polyhedronInterior, ConeTopologyPoint(20., polyhedronFacetPhi, -10.),
                         ExitNormalValidity::kForbidden, {}, "The recessed lower outer facet is not supporting."),
      MakeExitNormalCase("polyhedron_exit_normal_supporting_outer_surface", "polyhedron_narrow_sector", "surface",
                         "supporting_outer", polyhedronInterior, ConeTopologyPoint(30., polyhedronFacetPhi, 10.),
                         ExitNormalValidity::kRequired, {polyhedronOuterNormal},
                         "The upper outer facet supports the complete polyhedron."),
      MakeExitNormalCase("polyhedron_exit_normal_inner_surface", "polyhedron_narrow_sector", "surface", "inner",
                         polyhedronInterior, ConeTopologyPoint(5., polyhedronFacetPhi, 10.),
                         ExitNormalValidity::kForbidden, {}, "The hollow inner facet is not supporting."),
      MakeExitNormalCase("polyhedron_exit_normal_internal_step_surface", "polyhedron_narrow_sector", "surface",
                         "internal_step", polyhedronInterior, ConeTopologyPoint(25., polyhedronFacetPhi, 0.),
                         ExitNormalValidity::kForbidden, {}, "The exposed internal step plane is not supporting."),
      MakeExitNormalCase("polyhedron_exit_normal_start_phi_surface", "polyhedron_narrow_sector", "surface", "phi_start",
                         polyhedronInterior, ConeTopologyPoint(10., polyhedronPhiStart, 10.),
                         ExitNormalValidity::kRequired, {polyhedronPhiStartNormal},
                         "The narrow-sector start-phi plane supports the complete polyhedron."),
      MakeExitNormalCase("polyhedron_exit_normal_end_phi_surface", "polyhedron_narrow_sector", "surface", "phi_end",
                         polyhedronInterior, ConeTopologyPoint(10., polyhedronPhiEnd, 10.),
                         ExitNormalValidity::kRequired, {polyhedronPhiEndNormal},
                         "The narrow-sector end-phi plane supports the complete polyhedron."),

      MakeExitNormalCase("polyhedron_exit_normal_bottom_inner_edge", "polyhedron_narrow_sector", "edge", "zmin+inner",
                         polyhedronInterior, ConeTopologyPoint(5., polyhedronFacetPhi, -20.),
                         ExitNormalValidity::kOptional, {lowerNormal}, "Exit on the bottom/inner edge."),
      MakeExitNormalCase("polyhedron_exit_normal_bottom_recessed_outer_edge", "polyhedron_narrow_sector", "edge",
                         "zmin+recessed_outer", polyhedronInterior, ConeTopologyPoint(20., polyhedronFacetPhi, -20.),
                         ExitNormalValidity::kOptional, {lowerNormal}, "Only the bottom cap supports this outer edge."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_outer_step_edge", "polyhedron_narrow_sector", "edge",
                         "recessed_outer+internal_step", polyhedronInterior,
                         ConeTopologyPoint(20., polyhedronFacetPhi, 0.), ExitNormalValidity::kForbidden, {},
                         "Neither incident plane supports the inner step edge."),
      MakeExitNormalCase("polyhedron_exit_normal_step_supporting_outer_edge", "polyhedron_narrow_sector", "edge",
                         "internal_step+supporting_outer", polyhedronInterior,
                         ConeTopologyPoint(30., polyhedronFacetPhi, 0.), ExitNormalValidity::kOptional,
                         {polyhedronOuterNormal}, "The upper outer facet supports the outer step edge."),
      MakeExitNormalCase("polyhedron_exit_normal_top_supporting_outer_edge", "polyhedron_narrow_sector", "edge",
                         "zmax+supporting_outer", polyhedronInterior, ConeTopologyPoint(30., polyhedronFacetPhi, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyhedronOuterNormal},
                         "Exit on the top/supporting-outer edge."),
      MakeExitNormalCase("polyhedron_exit_normal_top_inner_edge", "polyhedron_narrow_sector", "edge", "zmax+inner",
                         polyhedronInterior, ConeTopologyPoint(5., polyhedronFacetPhi, 20.),
                         ExitNormalValidity::kOptional, {upperNormal}, "Exit on the top/inner edge."),

      MakeExitNormalCase("polyhedron_exit_normal_bottom_start_phi_edge", "polyhedron_narrow_sector", "edge",
                         "zmin+phi_start", polyhedronInterior, ConeTopologyPoint(10., polyhedronPhiStart, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal, polyhedronPhiStartNormal},
                         "Exit on the bottom/start-phi edge."),
      MakeExitNormalCase("polyhedron_exit_normal_bottom_end_phi_edge", "polyhedron_narrow_sector", "edge",
                         "zmin+phi_end", polyhedronInterior, ConeTopologyPoint(10., polyhedronPhiEnd, -20.),
                         ExitNormalValidity::kRequired, {lowerNormal, polyhedronPhiEndNormal},
                         "Exit on the bottom/end-phi edge."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_outer_start_phi_edge", "polyhedron_narrow_sector", "edge",
                         "recessed_outer+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronPhiStart, -10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {polyhedronPhiStartNormal},
                         "The start-phi plane supports the recessed outer edge."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_outer_end_phi_edge", "polyhedron_narrow_sector", "edge",
                         "recessed_outer+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronPhiEnd, -10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {polyhedronPhiEndNormal},
                         "The end-phi plane supports the recessed outer edge."),
      MakeExitNormalCase("polyhedron_exit_normal_step_start_phi_edge", "polyhedron_narrow_sector", "edge",
                         "internal_step+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(25., polyhedronPhiStart, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {polyhedronPhiStartNormal},
                         "The start-phi plane supports the internal-step edge."),
      MakeExitNormalCase("polyhedron_exit_normal_step_end_phi_edge", "polyhedron_narrow_sector", "edge",
                         "internal_step+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(25., polyhedronPhiEnd, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {polyhedronPhiEndNormal},
                         "The end-phi plane supports the internal-step edge."),
      MakeExitNormalCase("polyhedron_exit_normal_supporting_outer_start_phi_edge", "polyhedron_narrow_sector", "edge",
                         "supporting_outer+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronPhiStart, 10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {ConeTopologyPoint(1., 0.35, 0.), polyhedronPhiStartNormal},
                         "The outer facet and start-phi plane support this edge."),
      MakeExitNormalCase("polyhedron_exit_normal_supporting_outer_end_phi_edge", "polyhedron_narrow_sector", "edge",
                         "supporting_outer+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronPhiEnd, 10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {ConeTopologyPoint(1., 1.25, 0.), polyhedronPhiEndNormal},
                         "The outer facet and end-phi plane support this edge."),
      MakeExitNormalCase("polyhedron_exit_normal_top_start_phi_edge", "polyhedron_narrow_sector", "edge",
                         "zmax+phi_start", polyhedronInterior, ConeTopologyPoint(10., polyhedronPhiStart, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyhedronPhiStartNormal},
                         "Exit on the top/start-phi edge."),
      MakeExitNormalCase("polyhedron_exit_normal_top_end_phi_edge", "polyhedron_narrow_sector", "edge", "zmax+phi_end",
                         polyhedronInterior, ConeTopologyPoint(10., polyhedronPhiEnd, 20.),
                         ExitNormalValidity::kRequired, {upperNormal, polyhedronPhiEndNormal},
                         "Exit on the top/end-phi edge."),
      MakeExitNormalCase("polyhedron_exit_normal_inner_start_phi_edge", "polyhedron_narrow_sector", "edge",
                         "inner+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(5., polyhedronPhiStart, 10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {polyhedronPhiStartNormal},
                         "Only the start-phi plane supports the inner edge."),
      MakeExitNormalCase(
          "polyhedron_exit_normal_inner_end_phi_edge", "polyhedron_narrow_sector", "edge", "inner+phi_end",
          polyhedronInterior, PolyhedronCornerPoint(5., polyhedronPhiEnd, 10., polyhedronHalfSidePhi),
          ExitNormalValidity::kOptional, {polyhedronPhiEndNormal}, "Only the end-phi plane supports the inner edge."),

      MakeExitNormalCase("polyhedron_exit_normal_recessed_outer_facet_seam", "polyhedron_narrow_sector", "edge",
                         "recessed_outer_facets", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronSeamPhi, -10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kForbidden, {}, "Neither recessed outer facet is supporting."),
      MakeExitNormalCase("polyhedron_exit_normal_supporting_outer_facet_seam", "polyhedron_narrow_sector", "edge",
                         "supporting_outer_facets", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronSeamPhi, 10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {polyhedronOuterNormal, polyhedronNextOuterNormal},
                         "Both upper outer facets support their common seam."),
      MakeExitNormalCase("polyhedron_exit_normal_inner_facet_seam", "polyhedron_narrow_sector", "edge", "inner_facets",
                         polyhedronInterior, PolyhedronCornerPoint(5., polyhedronSeamPhi, 10., polyhedronHalfSidePhi),
                         ExitNormalValidity::kForbidden, {}, "Neither inner facet is supporting."),

      MakeExitNormalCase("polyhedron_exit_normal_bottom_outer_facet_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmin+recessed_outer_facets", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronSeamPhi, -20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {lowerNormal},
                         "Only the bottom cap supports the lower outer facet vertex."),
      MakeExitNormalCase(
          "polyhedron_exit_normal_bottom_inner_facet_vertex", "polyhedron_narrow_sector", "vertex", "zmin+inner_facets",
          polyhedronInterior, PolyhedronCornerPoint(5., polyhedronSeamPhi, -20., polyhedronHalfSidePhi),
          ExitNormalValidity::kOptional, {lowerNormal}, "Only the bottom cap supports the inner facet vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_step_facet_vertex", "polyhedron_narrow_sector", "vertex",
                         "recessed_outer_facets+internal_step", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronSeamPhi, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kForbidden, {}, "No incident plane supports the inner step vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_step_supporting_facet_vertex", "polyhedron_narrow_sector", "vertex",
                         "internal_step+supporting_outer_facets", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronSeamPhi, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {polyhedronOuterNormal, polyhedronNextOuterNormal},
                         "Either upper outer facet can support the outer step vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_top_outer_facet_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmax+supporting_outer_facets", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronSeamPhi, 20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {upperNormal, polyhedronOuterNormal, polyhedronNextOuterNormal},
                         "The top cap and both outer facets support this vertex."),
      MakeExitNormalCase(
          "polyhedron_exit_normal_top_inner_facet_vertex", "polyhedron_narrow_sector", "vertex", "zmax+inner_facets",
          polyhedronInterior, PolyhedronCornerPoint(5., polyhedronSeamPhi, 20., polyhedronHalfSidePhi),
          ExitNormalValidity::kOptional, {upperNormal}, "Only the top cap supports the inner facet vertex."),

      MakeExitNormalCase("polyhedron_exit_normal_bottom_outer_start_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmin+recessed_outer+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronPhiStart, -20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {lowerNormal, polyhedronPhiStartNormal},
                         "The bottom and start-phi planes support this vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_bottom_outer_end_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmin+recessed_outer+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronPhiEnd, -20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired, {lowerNormal, polyhedronPhiEndNormal},
                         "The bottom and end-phi planes support this vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_bottom_inner_start_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmin+inner+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(5., polyhedronPhiStart, -20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {lowerNormal, polyhedronPhiStartNormal},
                         "The bottom and start-phi planes support this inner vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_bottom_inner_end_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmin+inner+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(5., polyhedronPhiEnd, -20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {lowerNormal, polyhedronPhiEndNormal},
                         "The bottom and end-phi planes support this inner vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_step_start_vertex", "polyhedron_narrow_sector", "vertex",
                         "recessed_outer+internal_step+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronPhiStart, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {polyhedronPhiStartNormal},
                         "Only the start-phi plane supports the inner step vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_recessed_step_end_vertex", "polyhedron_narrow_sector", "vertex",
                         "recessed_outer+internal_step+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(20., polyhedronPhiEnd, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {polyhedronPhiEndNormal},
                         "Only the end-phi plane supports the inner step vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_step_outer_start_vertex", "polyhedron_narrow_sector", "vertex",
                         "internal_step+supporting_outer+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronPhiStart, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {ConeTopologyPoint(1., 0.35, 0.), polyhedronPhiStartNormal},
                         "The upper outer facet and start-phi plane support this vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_step_outer_end_vertex", "polyhedron_narrow_sector", "vertex",
                         "internal_step+supporting_outer+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronPhiEnd, 0., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {ConeTopologyPoint(1., 1.25, 0.), polyhedronPhiEndNormal},
                         "The upper outer facet and end-phi plane support this vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_top_outer_start_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmax+supporting_outer+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronPhiStart, 20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired,
                         {upperNormal, ConeTopologyPoint(1., 0.35, 0.), polyhedronPhiStartNormal},
                         "All three incident planes support this vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_top_outer_end_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmax+supporting_outer+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(30., polyhedronPhiEnd, 20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kRequired,
                         {upperNormal, ConeTopologyPoint(1., 1.25, 0.), polyhedronPhiEndNormal},
                         "All three incident planes support this vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_top_inner_start_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmax+inner+phi_start", polyhedronInterior,
                         PolyhedronCornerPoint(5., polyhedronPhiStart, 20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {upperNormal, polyhedronPhiStartNormal},
                         "The top and start-phi planes support this inner vertex."),
      MakeExitNormalCase("polyhedron_exit_normal_top_inner_end_vertex", "polyhedron_narrow_sector", "vertex",
                         "zmax+inner+phi_end", polyhedronInterior,
                         PolyhedronCornerPoint(5., polyhedronPhiEnd, 20., polyhedronHalfSidePhi),
                         ExitNormalValidity::kOptional, {upperNormal, polyhedronPhiEndNormal},
                         "The top and end-phi planes support this inner vertex."),

      MakeExitNormalCase("polyhedron_exit_normal_wide_start_phi_surface", "polyhedron_phi_section", "surface",
                         "phi_start", ConeTopologyPoint(1.2, 15. * vecgeom::kDegToRad + 0.2, 0.),
                         ConeTopologyPoint(1.2, 15. * vecgeom::kDegToRad, 0.), ExitNormalValidity::kForbidden, {},
                         "A wide Polyhedron sector has no supporting plane at its start-phi boundary."),
      MakeExitNormalCase("polyhedron_exit_normal_wide_end_phi_surface", "polyhedron_phi_section", "surface", "phi_end",
                         ConeTopologyPoint(1.2, 355. * vecgeom::kDegToRad - 0.2, 0.),
                         ConeTopologyPoint(1.2, 355. * vecgeom::kDegToRad, 0.), ExitNormalValidity::kForbidden, {},
                         "A wide Polyhedron sector has no supporting plane at its end-phi boundary."),

      MakeExitNormalCase("generic_polycone_exit_normal_wide_start_phi_surface", "generic_polycone_wide_sector",
                         "surface", "phi_start", ConeTopologyPoint(10., 1.95, 10.), ConeTopologyPoint(10., 0.2, 10.),
                         ExitNormalValidity::kForbidden, {},
                         "A wide GenericPolycone sector has no supporting plane at its start-phi boundary."),
      MakeExitNormalCase("generic_polycone_exit_normal_wide_end_phi_surface", "generic_polycone_wide_sector", "surface",
                         "phi_end", ConeTopologyPoint(10., 1.95, 10.), ConeTopologyPoint(10., 3.7, 10.),
                         ExitNormalValidity::kForbidden, {},
                         "A wide GenericPolycone sector has no supporting plane at its end-phi boundary."),

      // Arbitrary-contour profiles exercise multiple coaxial pieces and both
      // supporting and re-entrant sloped faces beyond the stepped-sector matrix.
      MakeExitNormalCase("generic_polycone_irregular_bottom_vertex", "generic_polycone_irregular", "vertex",
                         "zmin+inner+outer", Vec_t(2., 0., 0.5), Vec_t(1., 0., 0.), ExitNormalValidity::kRequired,
                         {lowerNormal}, "The first coaxial piece converges at a vertex on the global lower plane."),
      MakeExitNormalCase("generic_polycone_irregular_supporting_outer", "generic_polycone_irregular", "surface",
                         "supporting_outer", Vec_t(7., 0., 2.5), Vec_t(9., 0., 2.5), ExitNormalValidity::kRequired,
                         {Vec_t(1., 0., 0.)},
                         "The r=9 outer wall supports every coaxial piece of the irregular contour."),
      MakeExitNormalCase("generic_polycone_irregular_reentrant_outer", "generic_polycone_irregular", "surface",
                         "reentrant_outer", Vec_t(3., 0., 1.5), Vec_t(4., 0., 1.5), ExitNormalValidity::kForbidden, {},
                         "The inner coaxial piece exits into a gap while another piece remains beyond its outer wall."),
      MakeExitNormalCase("generic_polycone_irregular_inner", "generic_polycone_irregular", "surface", "inner",
                         Vec_t(7., 0., 1.5), Vec_t(6.5, 0., 1.5), ExitNormalValidity::kForbidden, {},
                         "The inner face of the outer coaxial piece is not a supporting plane."),
      MakeExitNormalCase("generic_polycone_irregular_top_vertex", "generic_polycone_irregular", "vertex",
                         "zmax+inner+outer", Vec_t(8., 0., 4.5), Vec_t(9., 0., 5.), ExitNormalValidity::kRequired,
                         {upperNormal}, "The closing coaxial piece converges at a vertex on the global upper plane."),

      MakeExitNormalCase("generic_polycone_zigzag_lower_supporting_outer", "generic_polycone_zigzag_profile", "surface",
                         "supporting_outer", Vec_t(20., 0., -90.), Vec_t(30., 0., -90.), ExitNormalValidity::kRequired,
                         {ConeOuterNormal(0., 1. / 3.)},
                         "A lower convex-hull segment supports the complete zig-zag contour."),
      MakeExitNormalCase("generic_polycone_zigzag_reentrant_outer", "generic_polycone_zigzag_profile", "surface",
                         "reentrant_outer", Vec_t(20., 0., -5.), Vec_t(30., 0., -5.), ExitNormalValidity::kForbidden,
                         {}, "A middle zig-zag excursion has solid vertices ahead of its exit plane."),
      MakeExitNormalCase("generic_polycone_zigzag_upper_supporting_outer", "generic_polycone_zigzag_profile", "surface",
                         "supporting_outer", Vec_t(20., 0., 110.), Vec_t(30., 0., 110.), ExitNormalValidity::kRequired,
                         {ConeOuterNormal(0., -2. / 3.)},
                         "The final descending outer segment supports the complete zig-zag contour."),
      MakeExitNormalCase("generic_polycone_zigzag_inner", "generic_polycone_zigzag_profile", "surface", "inner",
                         Vec_t(20., 0., 0.), Vec_t(10., 0., 0.), ExitNormalValidity::kForbidden, {},
                         "The cylindrical inner wall is not a supporting plane."),
      MakeExitNormalCase("generic_polycone_zigzag_bottom_vertex", "generic_polycone_zigzag_profile", "vertex",
                         "zmin+inner+outer", Vec_t(12., 0., -130.), Vec_t(10., 0., -140.),
                         ExitNormalValidity::kRequired, {lowerNormal},
                         "The zig-zag contour begins at a vertex on the global lower plane."),
      {"generic_polycone_smooth_inner_seam_normal", "generic_polycone_irregular", "normals",
       ShapeSampleCategory::kSurface, Vec_t(2., 0., 2.), Vec_t(-1., 0., 1.).Unit(), false, Vec_t(0., 0., 0.), 0.,
       "The collinear RZ edges at (2,2) form one smooth cone, not a physical z cap."},
      {"generic_polycone_step_phi_seam_normal", "generic_polycone_narrow_sector", "normals", ShapeSampleCategory::kEdge,
       ConeTopologyPoint(20., 0.2, 0.), Vec_t(0., 0., -1.), false, Vec_t(0., 0., 0.), 0.,
       "Average the actual outer, ledge and phi faces, without section-local cap contributions."},
      MakeExitNormalCase("generic_polycone_zigzag_top_vertex", "generic_polycone_zigzag_profile", "vertex",
                         "zmax+inner+outer", Vec_t(14., 0., 130.), Vec_t(10., 0., 140.), ExitNormalValidity::kRequired,
                         {upperNormal}, "The zig-zag contour closes at a vertex on the global upper plane."),

      MakeExitNormalCase("sphere_exit_normal_upper_theta_start_surface", "sphere_narrow_theta", "surface",
                         "theta_start", SphereTopologyPoint(12.5, 0., 0.205), SphereTopologyPoint(12.5, 0., 0.2),
                         ExitNormalValidity::kForbidden, {}, "The upper start-theta cone is concave."),
      MakeExitNormalCase("sphere_exit_normal_upper_theta_end_surface", "sphere_narrow_theta", "surface", "theta_end",
                         SphereTopologyPoint(12.5, 0., 0.205), SphereTopologyPoint(12.5, 0., 0.21),
                         ExitNormalValidity::kRequired, {SphereThetaNormal(0., 0.21, false)},
                         "The upper end-theta cone supports the complete sphere patch."),
      MakeExitNormalCase("sphere_exit_normal_wide_phi_axis_continuation", "sphere_almost_full_phi", "surface", "outer",
                         Vec_t(0., -1., 10.), Vec_t(0., std::sqrt(300.), 10.), ExitNormalValidity::kRequired,
                         {Vec_t(0., std::sqrt(3.) / 2., .5)},
                         "Crossing the shared phi axis through material must continue to the outer sphere."),
      MakeExitNormalCase("sphere_exit_normal_wide_phi_start_surface", "sphere_almost_full_phi", "surface", "phi_start",
                         SphereTopologyPoint(12.5, 0.21, kHalfPi), SphereTopologyPoint(12.5, 0.2, kHalfPi),
                         ExitNormalValidity::kForbidden, {}, "A phi plane does not support a sector wider than pi."),
      MakeExitNormalCase("sphere_exit_normal_wide_phi_end_surface", "sphere_almost_full_phi", "surface", "phi_end",
                         SphereTopologyPoint(12.5, 0.2 + kTwoPi - 0.0101, kHalfPi),
                         SphereTopologyPoint(12.5, 0.2 + kTwoPi - 0.0001, kHalfPi), ExitNormalValidity::kForbidden, {},
                         "A phi plane does not support a sector wider than pi."),
      MakeExitNormalCase("sphere_exit_normal_solid_angular_apex", "sphere_solid_angular_patch", "vertex",
                         "phi_start+phi_end+theta_start+theta_end", SphereTopologyPoint(10., 0.8, 0.3), Vec_t(0.),
                         ExitNormalValidity::kRequired,
                         {ConePhiStartNormal(0.2), ConePhiEndNormal(1.4), SphereThetaNormal(0.8, 0.6, false)},
                         "All four angular boundaries meet at the solid-sphere apex."),

      {"cone_thin_shell_surface_entering_outer_lower_ring", "cone_thin_shell", "contracts",
       ShapeSampleCategory::kSurface, Vec_t(-43.093354838211269, -25.356710388709519, -200.0),
       Vec_t(0.90448163727274844, 0.15468343036337337, -0.39747453277842609), false, Vec_t(0., 0., 0.), 0.,
       "Surface-entering replay ray on the lower outer ring of the thin-shell cone from the 10M-point stress run."},
      {"cone_fullphi_cap_grazing_entry_continuation", "cone_fullphi", "grazing_entry", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 12.), Vec_t(-1., 0., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray lies on the upper cap plane and crosses the outer conical ring; a finite grazing entry must be "
       "matched by a non-zero cap-annulus DistanceToOut continuation."},
      {"cone_fullphi_cap_near_grazing_entry_continuation", "cone_fullphi", "grazing_entry",
       ShapeSampleCategory::kOutside, Vec_t(12., 0., 12.), Vec_t(-1., 0., -1.e-10), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance inward z component on the upper cap plane; the finite near-grazing entry must "
       "still hand off to a non-zero DistanceToOut continuation."},
      {"cone_fullphi_cap_near_grazing_outward_miss", "cone_fullphi", "grazing_miss", ShapeSampleCategory::kOutside,
       Vec_t(12., 0., 12.), Vec_t(-1., 0., 1.e-10), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance outward z component on the upper cap plane; it must not report a cap-plane "
       "DistanceToIn hit because there is no owned continuation interval."},
      {"cone_narrow_phi_outside_phi_entry", "cone_narrow_phi", "distance_to_in", ShapeSampleCategory::kOutside,
       Vec_t(2.8232263578195393, 1.0145900317433738, 0.0), Vec_t(0., 0., 0.), true,
       Vec_t(2.812939466458048, 1.0427710957073528, 0.0), 0.,
       "Outside-to-inside entry ray crossing the start-phi plane of the narrow-phi hollow cone."},
      {"cone_narrow_phi_surface_edge_zero_distances", "cone_narrow_phi", "surface", ShapeSampleCategory::kSurface,
       Vec_t(0.61463510936581522, 0.22435935479431501, -8.7655697525015839),
       Vec_t(-0.59316595886414847, 0.71320369634116421, -0.37348980276585314), false, Vec_t(0., 0., 0.), 0.,
       "Surface-family replay ray on the narrow-phi cone where DistanceToIn and DistanceToOut both collapse to zero "
       "in the 10M-point stress run."},
      {"cone_narrow_phi_inner_surface_phi_entry", "cone_narrow_phi", "normals", ShapeSampleCategory::kOutside,
       Vec_t(-6.1441232475786585, -6.905494206470741, 3.3662893389393158),
       Vec_t(0.6551617812940832, 0.58006963578204196, 0.48402712524739061), false, Vec_t(0., 0., 0.), 0.,
       "Outside-entry replay ray where an inner-cone candidate just outside the start-phi plane must not be accepted "
       "before the real phi-plane entry."},
      {"polycone_nearly_repeated_z_inside_exit_shared_plane", "polycone_nearly_repeated_z", "normals",
       ShapeSampleCategory::kInside, Vec_t(5.4792351593165733, -34.959087641413987, 34.407379510600208),
       Vec_t(0.54113638620723326, 0.66772399699134932, -0.51119084045439689), false, Vec_t(0., 0., 0.), 0.,
       "Inside-exit replay ray from the 10M stress run where DistanceToOut lands on the nearly repeated shared-z "
       "plane but the propagated boundary point is still classified inside."},
      {"polycone_nearly_repeated_z_conical_shared_plane_exit", "polycone_nearly_repeated_z", "surface",
       ShapeSampleCategory::kSurface, Vec_t(18.486560116986055, -7.6320393213976239, 40.000999999225698),
       Vec_t(-0.1413266423828419, -0.10968512041626184, 0.98386785419184342), false, Vec_t(0., 0., 0.), 0.,
       "Surface replay from the 10M polycone_nearly_repeated_z stress run where a steep conical section side near "
       "the z=40.001 shared plane must own the DistanceToOut start."},
      {"polycone_hec_liquid_argon_internal_section_cap_inside", "polycone_hec_liquid_argon", "contracts",
       ShapeSampleCategory::kInside, Vec_t(248.87806656871494, -275.26268266211776, 280.50000000945784),
       Vec_t(0.32046639779611685, 0.05217843469949715, 0.94582170562738288), false, Vec_t(0., 0., 0.), 0.,
       "HEC liquid-argon replay from gpu_region_boundary_reproducer.gdml where a point just above the internal "
       "z=280.5 section join must classify as inside, not as an artificial cone-cap surface."},
      {"polycone_cms_like_outer_surface_shallow_entry", "polycone_cms_like", "contracts", ShapeSampleCategory::kSurface,
       Vec_t(-976.1984929977509, -1079.2134870677442, 1362.7027647827215),
       Vec_t(0.74011640214303753, -0.6694684497540464, -0.0635586820407682), false, Vec_t(0., 0., 0.), 0.,
       "Surface-entry replay from the 10M polycone_cms_like stress run where an outer cylindrical section surface "
       "point must be accepted by DistanceToIn despite a shallow inward normal component."},
      {"polycone_two_section_sharp_jump_surface_exit_exposed_annulus", "polycone_two_section_sharp_jump", "contracts",
       ShapeSampleCategory::kSurface, Vec_t(20., 0., -20.), Vec_t(0., 0., -1.), false, Vec_t(0., 0., 0.), 0.,
       "Surface-exit ray on the exposed annulus of a repeated-z transition where the boundary point belongs only to "
       "the upper section and DistanceToOut must still return zero instead of wrong-side -1."},
      {"polycone_two_section_sharp_jump_transition_circle_grazing", "polycone_two_section_sharp_jump", "surface",
       ShapeSampleCategory::kEdge, Vec_t(70., 0., -20.), Vec_t(0., 1., 0.), false, Vec_t(0., 0., 0.), 0.,
       "Ray starts exactly on the outer circle of the exposed transition annulus; the grazing surface convention must "
       "not report both DistanceToIn and DistanceToOut as zero."},
      {"polycone_two_section_sharp_jump_shared_plane_grazing_entry_continuation", "polycone_two_section_sharp_jump",
       "grazing_entry", ShapeSampleCategory::kOutside, Vec_t(80., 0., -20.), Vec_t(-1., 0., 0.), false,
       Vec_t(0., 0., 0.), 0.,
       "Outside ray lies on a repeated-z transition plane. If the polycone accepts the grazing entry, the chosen hit "
       "must be the one with a non-zero DistanceToOut continuation in the owned radial interval."},
      {"polycone_two_section_sharp_jump_shared_plane_near_grazing_up_entry_continuation",
       "polycone_two_section_sharp_jump", "grazing_entry", ShapeSampleCategory::kOutside, Vec_t(80., 0., -20.),
       Vec_t(-1., 0., 1.e-10), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance positive z component on the repeated-z transition plane; the upper-section "
       "entry must still expose a non-zero DistanceToOut continuation."},
      {"polycone_two_section_sharp_jump_shared_plane_near_grazing_down_entry_continuation",
       "polycone_two_section_sharp_jump", "grazing_entry", ShapeSampleCategory::kOutside, Vec_t(80., 0., -20.),
       Vec_t(-1., 0., -1.e-10), false, Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance negative z component on the repeated-z transition plane; the lower-section "
       "entry must still expose a non-zero DistanceToOut continuation."},
      {"polycone_two_section_sharp_jump_top_cap_near_grazing_outward_miss", "polycone_two_section_sharp_jump",
       "grazing_miss", ShapeSampleCategory::kOutside, Vec_t(80., 0., 120.), Vec_t(-1., 0., 1.e-10), false,
       Vec_t(0., 0., 0.), 0.,
       "Outside ray has a sub-tolerance outward z component on the terminal top cap plane; unlike an internal "
       "handoff plane, it must not report a DistanceToIn hit."},
  };

  // The generic narrow-sector contour is deliberately identical to the
  // classic stepped polycone. Replay its complete surface/edge/vertex matrix
  // against both implementations without duplicating the geometric data.
  static std::vector<std::string> genericPolyconeNames;
  static std::vector<std::string> trapezoidStrings;
  static std::vector<std::string> parallelepipedStrings;
  static std::vector<std::string> tetStrings;
  static std::vector<std::string> sphereStrings;
  static std::vector<std::string> genTrapStrings;
  static std::vector<std::string> tessellatedStrings;
  static std::vector<std::string> scaledBoxStrings;
  static std::vector<std::string> extrudedConvexStrings, extrudedConcaveStrings;
  static std::vector<std::string> extrudedSimpleConvexStrings, extrudedSimpleConcaveStrings;
  static std::vector<std::string> sextruCircularStrings, sextruConcaveStrings;
  static const std::vector<ManualEdgeCase> extendedCases = [] {
    std::vector<ManualEdgeCase> result = cases;
    result.reserve(2 * cases.size() + 68);
    genericPolyconeNames.reserve(cases.size());
    for (ManualEdgeCase const &source : cases) {
      if (std::string(source.solid_case_name) != "polycone_narrow_sector" ||
          std::string(source.target_family_name) != "exit_normal")
        continue;

      genericPolyconeNames.emplace_back("generic_" + std::string(source.name));
      ManualEdgeCase genericCase  = source;
      genericCase.name            = genericPolyconeNames.back().c_str();
      genericCase.solid_case_name = "generic_polycone_narrow_sector";
      result.push_back(genericCase);
    }
    // A planar Trapezoid is the same eight-vertex geometry as a planar GenericTrap.
    trapezoidStrings.reserve(52);
    AppendGenTrapExitNormalCases(result, trapezoidStrings, "trapezoid_corners", "trapezoid_corners",
                                 {7., 6., 12., 11., -13., -15., -3., -5.}, {-11., -1., -1., -11., -4., 16., 16., -4.},
                                 15.);
    parallelepipedStrings.reserve(52);
    AppendParallelepipedExitNormalCases(result, parallelepipedStrings);
    tetStrings.reserve(28);
    AppendTetExitNormalCases(result, tetStrings);
    sphereStrings.reserve(68);
    AppendSphereExitNormalCases(result, sphereStrings);
    // Reserve both strings for all 26 topological cases per profile before
    // storing c_str() pointers in the registry.
    genTrapStrings.reserve(260);
    AppendGenTrapExitNormalCases(result, genTrapStrings, "gentrap_planar", "gentrap_planar",
                                 {-3., -3., 3., 3., -2., -2., 2., 2.}, {-3., 3., 3., -3., -2., 2., 2., -2.}, 5.);
    AppendGenTrapExitNormalCases(result, genTrapStrings, "gentrap_twisted", "gentrap_twisted",
                                 {-3., -2.5, 3., 2.5, -2., -2., 2., 2.}, {-2.5, 3., 2.5, -3., -2., 2., 2., -2.}, 5.);
    AppendGenTrapExitNormalCases(result, genTrapStrings, "gentrap_emec", "gentrap_emec",
                                 {0.896627857949204, -0.948748880854048, -1.63491584809173, 1.46457499100965,
                                  -5.65714565287452, -7.50463942638245, -23.6312418315791, -20.5248321431158},
                                 {613.710713143274, 613.710713143274, 2000.80727630046, 2000.80727630046,
                                  616.052231799555, 616.052231799555, 2008.45977950464, 2008.45977950464},
                                 7.08333333333333);
    AppendGenTrapExitNormalCases(result, genTrapStrings, "gentrap_partial_heavy_twist", "gentrap_partial_heavy_twist",
                                 {-3., -3., 3., 3., -2., -2., -1.8, 3.}, {-3., 3., 3., -3., -2., 0., 5., -3.}, 5.);
    AppendGenTrapExitNormalCases(result, genTrapStrings, "gentrap_mixed_planar_twisted", "gentrap_mixed_planar_twisted",
                                 {-3., -3., 3., 3., -3., -3., 3., 2.}, {-3., 3., 3., -3., -3., 3., 3., -2.}, 5.);
    tessellatedStrings.reserve(80);
    extrudedConvexStrings.reserve(256);
    extrudedConcaveStrings.reserve(256);
    extrudedSimpleConvexStrings.reserve(160);
    extrudedSimpleConcaveStrings.reserve(160);
    sextruCircularStrings.reserve(256); // 244 strings; keep stored c_str() pointers stable.
    sextruConcaveStrings.reserve(160);
    AppendExtrudedExitNormalCases(result, extrudedConvexStrings, true);
    AppendExtrudedExitNormalCases(result, extrudedConcaveStrings, false);
    AppendExtrudedExitNormalCases(result, extrudedSimpleConvexStrings, true, true);
    AppendExtrudedExitNormalCases(result, extrudedSimpleConcaveStrings, false, true);
    AppendSExtruExitNormalCases(result, sextruCircularStrings, true);
    AppendSExtruExitNormalCases(result, sextruConcaveStrings, false);
    AppendTessellatedExitNormalCases(result, tessellatedStrings);
    scaledBoxStrings.reserve(52); // Two stable strings per topological case.
    AppendScaledBoxExitNormalCases(result, scaledBoxStrings);
    AppendMultiUnionExitNormalCases(result);
    AppendBooleanExitNormalCases(result);
    const Vec_t localPoint = Vec_t(1., 1., 1.).Unit() * 5.;
    const Vec_t scaledPoint(2. * localPoint.x(), 0.5 * localPoint.y(), 1.5 * localPoint.z());
    const Vec_t scaledNormal = Vec_t(localPoint.x() / 2., localPoint.y() / 0.5, localPoint.z() / 1.5).Unit();
    result.push_back(MakeExitNormalCase("scaled_orb_exit_normal_oblique_surface", "scaled_orb", "surface", "outer",
                                        Vec_t(0.), scaledPoint, ExitNormalValidity::kRequired, {scaledNormal},
                                        "Oblique normal must use inverse-transpose nonuniform scaling."));
    return result;
  }();
  return extendedCases;
}

/**
 * @brief Find one curated manual edge case by its stable name.
 */
inline const ManualEdgeCase *FindManualEdgeCase(const std::string &name)
{
  for (auto const &manual_case : GetManualEdgeCases()) {
    if (manual_case.name == name) return &manual_case;
  }
  return nullptr;
}

/**
 * @brief Return every curated manual edge case for one sampled solid case.
 */
inline std::vector<const ManualEdgeCase *> FindManualEdgeCasesForSolid(const std::string &solid_case_name)
{
  std::vector<const ManualEdgeCase *> matches;
  for (auto const &manual_case : GetManualEdgeCases()) {
    if (manual_case.solid_case_name == solid_case_name) matches.push_back(&manual_case);
  }
  return matches;
}

/**
 * @brief Return the stable list of curated manual edge-case names.
 */
inline const std::vector<std::string> &GetManualEdgeCaseNames()
{
  static const std::vector<std::string> names = [] {
    std::vector<std::string> values;
    values.reserve(GetManualEdgeCases().size());
    for (auto const &manual_case : GetManualEdgeCases()) {
      values.emplace_back(manual_case.name);
    }
    return values;
  }();
  return names;
}

/**
 * @brief Return the sampled-solid names that currently have manual edge cases.
 */
inline const std::vector<std::string> &GetManualEdgeCaseSolidNames()
{
  static const std::vector<std::string> solid_names = [] {
    std::vector<std::string> values;
    values.reserve(GetManualEdgeCases().size());
    for (auto const &manual_case : GetManualEdgeCases()) {
      if (std::find(values.begin(), values.end(), manual_case.solid_case_name) == values.end()) {
        values.emplace_back(manual_case.solid_case_name);
      }
    }
    return values;
  }();
  return solid_names;
}

} // namespace test
} // namespace vecgeom

#endif
