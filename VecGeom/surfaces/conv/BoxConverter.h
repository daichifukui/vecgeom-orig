#ifndef VECGEOM_SURFACE_BOXCONVERTER_H_
#define VECGEOM_SURFACE_BOXCONVERTER_H_

#include <VecGeom/surfaces/conv/Builder.h>
#include <VecGeom/surfaces/Model.h>
#include <VecGeom/volumes/Box.h>

namespace vgbrep {
namespace conv {

/// @brief Converter for Box
/// @tparam Real_t Precision type
/// @param box Box solid to be converted
/// @param logical_id Id of the logical volume
/// @return Conversion success
template <typename Real_t>
bool CreateBoxSurfaces(vecgeom::UnplacedBox const &box, int logical_id)
{
    using Vector3 = vecgeom::Vector3D<vecgeom::Precision>;
    const int N = 4;  // Hardcoded subdivision factor
    int isurf;
    LogicExpressionCPU logic; // AND logic: 0 & 1 & 2 & 3 & 4 & 5

    auto dx = box.x();
    auto dy = box.y();
    auto dz = box.z();
    // corners represented as vectors (-x, -y, -z), (+x, -y, -z), (+x, +y, -z), (-x, +y, -z), same for +z
    std::vector<Vector3> corners = {{-dx, -dy, -dz}, {dx, -dy, -dz}, {dx, dy, -dz}, {-dx, dy, -dz},
                                    {-dx, -dy, dz},  {dx, -dy, dz},  {dx, dy, dz},  {-dx, dy, dz}};
    auto assertWindow = [](int isurf) {
        assert(isurf >= 0 && CPUsurfData<Real_t>::Instance().fLocalSurfaces[isurf].fFrame.type == FrameType::kWindow);
    };

    auto subdivideSurface = [&](const Vector3& v0, const Vector3& v1, const Vector3& v2, const Vector3& v3) {
        std::vector<Vector3> vert;
        std::vector<int> sub_logic;

        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                // Calculate the vertices of the subdivided surface
                Vector3 sub_v0 = v0 + (v3 - v0) * (Real_t(i) / N) + (v1 - v0) * (Real_t(j) / N);
                Vector3 sub_v1 = v0 + (v3 - v0) * (Real_t(i) / N) + (v1 - v0) * (Real_t(j + 1) / N);
                Vector3 sub_v2 = v0 + (v3 - v0) * (Real_t(i + 1) / N) + (v1 - v0) * (Real_t(j + 1) / N);
                Vector3 sub_v3 = v0 + (v3 - v0) * (Real_t(i + 1) / N) + (v1 - v0) * (Real_t(j) / N);

                vert = {sub_v0, sub_v1, sub_v2, sub_v3};
                int isurf = builder::CreateLocalSurfaceFromVertices<Real_t>(vert, logical_id);
                assertWindow(isurf);
                sub_logic.push_back(isurf);
            }
        }
        return sub_logic;
    };

    std::vector<Vector3> vert;
    std::vector<int> sub_logic;

    // Subdivide each surface and add to logic
    sub_logic = subdivideSurface(corners[3], corners[0], corners[4], corners[7]); // -dx
    for (size_t i = 0; i < sub_logic.size(); ++i) {
        if (!logic.empty()) {
            logic.push_back(land);
        }
        logic.push_back(sub_logic[i]);
    }

    sub_logic = subdivideSurface(corners[1], corners[2], corners[6], corners[5]); // +dx
    for (size_t i = 0; i < sub_logic.size(); ++i) {
        if (!logic.empty()) {
            logic.push_back(land);
        }
        logic.push_back(sub_logic[i]);
    }

    sub_logic = subdivideSurface(corners[0], corners[1], corners[5], corners[4]); // -dy
    for (size_t i = 0; i < sub_logic.size(); ++i) {
        if (!logic.empty()) {
            logic.push_back(land);
        }
        logic.push_back(sub_logic[i]);
    }

    sub_logic = subdivideSurface(corners[2], corners[3], corners[7], corners[6]); // +dy
    for (size_t i = 0; i < sub_logic.size(); ++i) {
        if (!logic.empty()) {
            logic.push_back(land);
        }
        logic.push_back(sub_logic[i]);
    }

    sub_logic = subdivideSurface(corners[0], corners[3], corners[2], corners[1]); // -dz
    for (size_t i = 0; i < sub_logic.size(); ++i) {
        if (!logic.empty()) {
            logic.push_back(land);
        }
        logic.push_back(sub_logic[i]);
    }

    sub_logic = subdivideSurface(corners[4], corners[5], corners[6], corners[7]); // +dz
    for (size_t i = 0; i < sub_logic.size(); ++i) {
        if (!logic.empty()) {
            logic.push_back(land);
        }
        logic.push_back(sub_logic[i]);
    }

    builder::AddLogicToShell<Real_t>(logical_id, logic);
    return true;
}

} // namespace conv
} // namespace vgbrep

#endif
