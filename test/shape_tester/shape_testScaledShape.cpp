#include "../benchmark/ArgParser.h"
#include "VecGeomTest/ShapeTester.h"
#include "VecGeomTest/TestCaseScaledShape.h"

#include <iostream>
#include <memory>

namespace {

std::unique_ptr<vecgeom::VPlacedVolume> MakeScaledShapeTestSolid(int type)
{
  switch (type) {
  case 0:
    return vecgeom::test::MakeScaledBoxTestSolid();
  case 1:
    return vecgeom::test::MakeScaledOrbTestSolid();
  default:
    std::cerr << "Unknown scaled-shape test type " << type << "\n";
    return nullptr;
  }
}

} // namespace

int main(int argc, char *argv[])
{
  if (argc == 1) {
    std::cout << "Usage: shape_testScaledShape -type <#> -npoints <#>:\n"
                 "       0 - non-uniformly scaled box\n"
                 "       1 - non-uniformly scaled orb\n";
  }

  OPTION_INT(npoints, 10000);
  OPTION_BOOL(debug, false);
  OPTION_BOOL(stat, false);
  OPTION_INT(type, 0);

  auto solid = MakeScaledShapeTestSolid(type);
  if (!solid) return 1;

  solid->Print();

  ShapeTester<vecgeom::VPlacedVolume> tester;
  tester.setDebug(debug);
  tester.setStat(stat);
  tester.SetMaxPoints(npoints);
  tester.SetSolidTolerance(vecgeom::kConeTolerance);
  tester.SetCheckConventions(true);

  const int errCode = tester.Run(solid.get());
  std::cout << "Final Error count for Shape *** " << solid->GetName() << "*** = " << errCode << "\n"
            << "=========================================================\n";
  return errCode;
}
