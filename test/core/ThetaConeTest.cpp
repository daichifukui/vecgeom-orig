//
//
// TestBox
//             Ensure asserts are compiled in

#undef NDEBUG
#include "VecGeom/base/FpeEnable.h"
#include "VecGeom/base/Global.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/volumes/Box.h"
// #include "VecGeom/volumes/Orb.h"
#include "VecGeom/volumes/ThetaCone_Evolution.h"
// #include "ApproxEqual.h"

#include <cmath>
#include <limits>

#define PI 3.14159265358979323846
using namespace vecgeom;
// template <class Vec_t = vecgeom::Vector3D<vecgeom::Precision> >
bool TestThetaCone()
{
  typedef Vector3D<Precision> Vec_t;
  // int verbose=0;

  vecgeom::Precision fR = 9.;
  Vec_t pzero(0, 0, 0);
  Vec_t pbigx(100, 0, 0), pbigy(0, 100, 0), pbigz(0, 0, 100);
  Vec_t pbigmx(-100, 0, 0), pbigmy(0, -100, 0), pbigmz(0, 0, -100);
  Vec_t ponx(fR, 0., 0.);   // point on surface on X axis
  Vec_t ponmx(-fR, 0., 0.); // point on surface on minus X axis
  Vec_t pony(0., fR, 0.);   // point on surface on Y axis
  Vec_t ponmy(0., -fR, 0.); // point on surface on minus Y axis
  Vec_t ponz(0., 0., fR);   // point on surface on Z axis
  Vec_t ponmz(0., 0., -fR); // point on surface on minus Z axis

  Vec_t ponxside(fR, 0, 0), ponyside(0, fR, 0), ponzside(0, 0, fR);
  Vec_t ponmxside(-fR, 0, 0), ponmyside(0, -fR, 0), ponmzside(0, 0, -fR);

  Vec_t vx(1, 0, 0), vy(0, 1, 0), vz(0, 0, 1);
  Vec_t vmx(-1, 0, 0), vmy(0, -1, 0), vmz(0, 0, -1);
  Vec_t vxy(1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxy(-1 / std::sqrt(2.0), 1 / std::sqrt(2.0), 0);
  Vec_t vmxmy(-1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmy(1 / std::sqrt(2.0), -1 / std::sqrt(2.0), 0);
  Vec_t vxmz(1 / std::sqrt(2.0), 0, -1 / std::sqrt(2.0));
  Vec_t px(30, 0, 0), py(0, 30, 0), pz(0, 0, 30);

  auto inside = [](ThetaCone const &thetaCone, Vec_t const &point) {
    return thetaCone.template Inside<Precision>(point);
  };

  ThetaCone tc(0, PI / 3);
  VECGEOM_ASSERT(tc.IsCompletelyInside<Precision>(Vec_t(0., 0., std::numeric_limits<Precision>::max())));
  // Need a check only when fStheta=0 otherwise
  // should be OK
  VECGEOM_ASSERT(inside(tc, vz) ==
                 vecgeom::EInside::kInside); // This point is resolved now, The point should be inside point
  // not the surface point

  VECGEOM_ASSERT(inside(tc, vmz) == vecgeom::EInside::kOutside);

  VECGEOM_ASSERT(inside(tc, vx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc, vmx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc, vy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc, vmy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc, Vec_t(1, 0, 1)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc, Vec_t(0, 1, 1)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc, Vec_t(0, std::sqrt(3), 1)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc, Vec_t(-std::sqrt(3), 0, 1)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc, Vec_t(-std::sqrt(3), 0, -1)) == vecgeom::EInside::kOutside);

  // Testing Contains function
  VECGEOM_ASSERT(!tc.Contains<Precision>(vx));
  VECGEOM_ASSERT(!tc.Contains<Precision>(vmx));
  VECGEOM_ASSERT(!tc.Contains<Precision>(vy));
  VECGEOM_ASSERT(!tc.Contains<Precision>(vmy));
  VECGEOM_ASSERT(tc.Contains<Precision>(Vec_t(1, 0, 1)));
  VECGEOM_ASSERT(tc.Contains<Precision>(Vec_t(-1, 0, 1)));
  VECGEOM_ASSERT(!tc.Contains<Precision>(Vec_t(0, 2, 1)));
  VECGEOM_ASSERT(tc.Contains<Precision>(Vec_t(0, -1, 1)));

  ThetaCone tc2(2 * PI / 3, PI / 3);
  VECGEOM_ASSERT(inside(tc2, vz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc2, -vz) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc2, vx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc2, vmx) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc2, vy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc2, vmy) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc2, Vec_t(1, 0, -1)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc2, Vec_t(0, 1, -1)) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc2, Vec_t(0, std::sqrt(3), -1)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc2, Vec_t(-std::sqrt(3), 0, -1)) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc2, Vec_t(-std::sqrt(3), 0, 1)) == vecgeom::EInside::kOutside);

  ThetaCone tc3(0, 2 * PI / 3);
  VECGEOM_ASSERT(inside(tc3, vz) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc3, vx) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc3, vy) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc3, -vz) == vecgeom::EInside::kOutside);

  ThetaCone tc4(PI / 3, 2 * PI / 3);
  VECGEOM_ASSERT(inside(tc4, vz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc4, vx) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc4, vy) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc4, -vz) == vecgeom::EInside::kInside);

  ThetaCone tc5(0, 0.50 * PI);
  VECGEOM_ASSERT(inside(tc5, vz) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc5, vmz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc5, vx) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, vmx) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, vy) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, vmy) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, pz) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc5, -pz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc5, px) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, -px) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, py) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc5, -py) == vecgeom::EInside::kSurface);

  ThetaCone tc6(0.50 * PI, 0.50 * PI);
  VECGEOM_ASSERT(inside(tc6, vz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc6, vmz) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc6, vx) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, vmx) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, vy) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, vmy) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, pz) == vecgeom::EInside::kOutside);
  VECGEOM_ASSERT(inside(tc6, -pz) == vecgeom::EInside::kInside);
  VECGEOM_ASSERT(inside(tc6, px) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, -px) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, py) == vecgeom::EInside::kSurface);
  VECGEOM_ASSERT(inside(tc6, -py) == vecgeom::EInside::kSurface);

  return true;
}

int main(int argc, char *argv[])
{

  VECGEOM_ASSERT(TestThetaCone());
  std::cout << "---------------------------------------\n";
  std::cout << "------ ThetaCone Test Passed ----------\n";
  std::cout << "---------------------------------------\n";

  return 0;
}
