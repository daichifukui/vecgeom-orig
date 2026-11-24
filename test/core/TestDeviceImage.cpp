// Purpose: host round trip of the device image (DeviceImage.h). The data of a solid is written into an
// image at host addresses, the solid is rebuilt around the image with the constructor the device manager
// uses, and both must answer identically. A member missing from a Visit list makes the image share or
// lose data and fails here.

#include "VecGeom/management/DeviceImage.h"
#include "VecGeom/volumes/BooleanVolume.h"
#include "VecGeom/volumes/Box.h"
#include "VecGeom/volumes/LogicalVolume.h"
#include "VecGeom/volumes/Polycone.h"
#include "VecGeom/volumes/Tube.h"
#include "VecGeom/volumes/Cone.h"
#include "VecGeom/volumes/Ellipsoid.h"
#include "VecGeom/volumes/EllipticalCone.h"
#include "VecGeom/volumes/EllipticalTube.h"
#include "VecGeom/volumes/UnplacedHalfSpace.h"
#include "VecGeom/volumes/Hype.h"
#include "VecGeom/volumes/Orb.h"
#include "VecGeom/volumes/Paraboloid.h"
#include "VecGeom/volumes/Parallelepiped.h"
#include "VecGeom/volumes/Tet.h"
#include "VecGeom/volumes/Torus2.h"
#include "VecGeom/volumes/Trd.h"
#include "VecGeom/volumes/Trapezoid.h"
#include "VecGeom/volumes/CoaxialCones.h"
#include "VecGeom/volumes/GenericPolycone.h"
#include "VecGeom/volumes/SExtru.h"
#include "VecGeom/volumes/Polyhedron.h"
#include "VecGeom/volumes/GenTrap.h"
#include "VecGeom/volumes/Tessellated.h"
#include "VecGeom/volumes/Extruded.h"
#include "VecGeom/volumes/MultiUnion.h"
#include "VecGeom/volumes/CutTube.h"
#include "VecGeom/volumes/Sphere.h"
#include "VecGeom/volumes/UnplacedScaledShape.h"
#include "VecGeom/volumes/SpecializedBooleanVolume.h"
#include "VecGeom/volumes/SpecializedMultiUnion.h"
#include "VecGeom/volumes/SpecializedScaledShape.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <cstring>
#include <random>
#include <vector>
#include <type_traits>

using namespace vecgeom;
using Vec3D = Vector3D<Precision>;

static_assert(
    std::is_same<SpecializedBooleanVolumeT<MemSpace::device, kUnion>,
                 SpecializedVolImplHelperT<MemSpace::device, BooleanImplementationT<MemSpace::device, kUnion>>>::value);
static_assert(
    std::is_same<SpecializedMultiUnionT<MemSpace::device>,
                 SpecializedVolImplHelperT<MemSpace::device, MultiUnionImplementationT<MemSpace::device>>>::value);
static_assert(
    std::is_same<SpecializedScaledShapeT<MemSpace::device>,
                 SpecializedVolImplHelperT<MemSpace::device, ScaledShapeImplementationT<MemSpace::device>>>::value);

static_assert(!std::is_copy_constructible<TessellatedSection<Precision>>::value);

namespace {

/// Image of one data struct, copied to the host addresses it was built for
template <class Struct>
class HostImage {
public:
  explicit HostImage(Struct const &data)
  {
    auto const identity = [](void const *p) { return const_cast<void *>(p); };
    DeviceImage sizing(nullptr);
    sizing.Write(data, identity);
    fBuffer.resize(sizing.Size() + kAlign);
    auto const raw   = reinterpret_cast<std::uintptr_t>(fBuffer.data());
    char *const base = fBuffer.data() + (kAlign - raw % kAlign) % kAlign;
    DeviceImage image(base);
    std::size_t const at = image.Write(data, identity);
    EXPECT_EQ(image.Size(), sizing.Size());
    std::memcpy(base, image.Bytes(), image.Size());
    fBegin = base;
    fEnd   = base + image.Size();
    // As on the device: the image bytes are used as the object
    fData = reinterpret_cast<Struct *>(base + at);
  }

  Struct &Data() { return *fData; }
  bool Holds(void const *p) const { return p >= fBegin && p < fEnd; }

private:
  static constexpr std::size_t kAlign = 64;
  std::vector<char> fBuffer;
  char const *fBegin = nullptr;
  char const *fEnd   = nullptr;
  Struct *fData      = nullptr;
};

/// Compare the answers of two solids at random points and directions around a bounding box
void ExpectSameAnswers(VUnplacedVolume const &a, VUnplacedVolume const &b)
{
  Vec3D amin, amax, bmin, bmax;
  a.Extent(amin, amax);
  b.Extent(bmin, bmax);
  EXPECT_EQ(amin, bmin);
  EXPECT_EQ(amax, bmax);
  EXPECT_EQ(a.IsConvex(), b.IsConvex());

  std::mt19937_64 rng(12345);
  std::uniform_real_distribution<Precision> unit(-1., 1.);
  Vec3D const center = 0.5 * (amin + amax), half = 0.6 * (amax - amin);
  for (int i = 0; i < 20000; ++i) {
    Vec3D const p(center.x() + half.x() * unit(rng), center.y() + half.y() * unit(rng),
                  center.z() + half.z() * unit(rng));
    Vec3D const d           = Vec3D(unit(rng), unit(rng), unit(rng)).Unit();
    EnumInside const inside = a.Inside(p);
    ASSERT_EQ(inside, b.Inside(p)) << "point " << p;
    if (inside != EInside::kInside) {
      ASSERT_EQ(a.DistanceToIn(p, d), b.DistanceToIn(p, d)) << "point " << p << " direction " << d;
      ASSERT_EQ(a.SafetyToIn(p), b.SafetyToIn(p)) << "point " << p;
    }
    if (inside != EInside::kOutside) {
      ASSERT_EQ(a.DistanceToOut(p, d), b.DistanceToOut(p, d)) << "point " << p << " direction " << d;
      ASSERT_EQ(a.SafetyToOut(p), b.SafetyToOut(p)) << "point " << p;
    }
  }
}

/// Rebuild a solid from the image of its data and compare
template <class T>
void ExpectRoundTrip(T const &solid)
{
  HostImage<typename T::UnplacedStruct_t> image(solid.GetStruct());
  T copy(image.Data());
  copy.SetBaseState(solid.GetBaseState()); // as the device manager does
  ExpectSameAnswers(solid, copy);
}

/// The runtime pattern for arrays: a host-only owner next to the span that views it
struct SpanOwner {
  std::vector<double> fStore; ///< Host owner; empty in an image
  Span<const double> fValues; ///< View of fStore on the host, of the image copy on the device
  int fTag{7};

  explicit SpanOwner(std::vector<double> values) : fStore(std::move(values)), fValues(make_span(fStore)) {}
  SpanOwner(SpanOwner const &)            = delete; // a copy would view the original's storage
  SpanOwner &operator=(SpanOwner const &) = delete;
  SpanOwner(SpanOwner &&)                 = default; // the vector keeps its buffer, so the span stays valid

  template <class V>
  void Visit(V &v) const
  {
    v.HostOnly(fStore);
    v(fValues);
  }
};

} // namespace

TEST(DeviceImage, SpanOwner)
{
  SpanOwner owner({1.5, -2.5, 3.25, 4.});
  HostImage<SpanOwner> image(owner);
  SpanOwner const &copy = image.Data();
  EXPECT_TRUE(copy.fStore.empty());
  ASSERT_EQ(copy.fValues.size(), owner.fValues.size());
  EXPECT_TRUE(image.Holds(copy.fValues.data())) << "the view must point into the image";
  EXPECT_NE(copy.fValues.data(), owner.fValues.data());
  for (std::size_t i = 0; i < owner.fValues.size(); ++i)
    EXPECT_EQ(copy.fValues[i], owner.fValues[i]);
  EXPECT_EQ(copy.fTag, 7);

  SpanOwner moved(std::move(owner));
  EXPECT_EQ(moved.fValues.data(), moved.fStore.data());
  static_assert(!std::is_copy_constructible<SpanOwner>::value);
}

TEST(DeviceImage, Box)
{
  UnplacedBox const box(1., 2., 3.);
  HostImage<BoxStruct<Precision>> image(box.GetStruct());
  UnplacedBox const copy(image.Data());
  ExpectSameAnswers(box, copy);
}

TEST(DeviceImage, TubeSection)
{
  GenericUnplacedTube const tube(0.5, 2., 3., 0.3, 4.);
  HostImage<TubeStruct<Precision>> image(tube.GetStruct());
  GenericUnplacedTube const copy(image.Data());
  ExpectSameAnswers(tube, copy);
}

TEST(DeviceImage, Polycone)
{
  Precision const z[]    = {-3., -1., -1., 2., 4.};
  Precision const rmin[] = {0., 0.5, 1., 1., 0.2};
  Precision const rmax[] = {2., 2.5, 3., 2., 1.};
  GenericUnplacedPolycone const polycone(0.2, 5., 5, z, rmin, rmax);
  PolyconeStruct<Precision> const &original = polycone.GetStruct();
  HostImage<PolyconeStruct<Precision>> image(original);
  PolyconeStruct<Precision> &data = image.Data();

  // Arrays are copied into the image, never shared with the original
  ASSERT_EQ(data.fSections.size(), original.fSections.size());
  EXPECT_TRUE(image.Holds(data.fSections.begin()));
  EXPECT_TRUE(image.Holds(data.fZs.begin()));
  EXPECT_TRUE(image.Holds(data.fRMinTwoDVec.begin()));
  EXPECT_TRUE(image.Holds(data.fRMaxTwoDVec.begin()));
  EXPECT_TRUE(image.Holds(data.fTwoDVec.begin()));
  EXPECT_EQ(data.fOriginal_parameters, nullptr);

  GenericUnplacedPolycone const copy(data);
  ExpectSameAnswers(polycone, copy);
}

TEST(DeviceImage, BooleanSubtraction)
{
  UnplacedBox const box(3., 3., 3.);
  GenericUnplacedTube const tube(0., 1., 4., 0., kTwoPi);
  LogicalVolume const boxLogical("box", &box), tubeLogical("tube", &tube);
  Transformation3D const shift(1., 0.5, 0.);
  VPlacedVolume const *left  = boxLogical.Place();
  VPlacedVolume const *right = tubeLogical.Place(&shift);
  UnplacedBooleanVolume<kSubtraction> const subtraction(kSubtraction, left, right);

  // Operands are translated like any geometry pointer; the identity keeps the host placements
  HostImage<BooleanStruct> image(subtraction.GetStruct());
  EXPECT_EQ(image.Data().fLeftVolume, left);
  EXPECT_EQ(image.Data().fRightVolume, right);
  UnplacedBooleanVolume<kSubtraction> const copy(image.Data());
  ExpectSameAnswers(subtraction, copy);
}

TEST(DeviceImage, PlainSolids)
{
  ExpectRoundTrip(GenericUnplacedCone(0.5, 2., 1., 3., 2., 0.2, 4.));
  ExpectRoundTrip(UnplacedEllipsoid(2., 3., 4., -3., 2.5));
  ExpectRoundTrip(UnplacedEllipticalCone(0.5, 0.8, 4., 2.));
  ExpectRoundTrip(UnplacedEllipticalTube(2., 3., 4.));
  ExpectRoundTrip(GenericUnplacedHype(1., 3., 0.4, 0.6, 4.));
  ExpectRoundTrip(UnplacedOrb(3.));
  ExpectRoundTrip(UnplacedParaboloid(1., 3., 2.));
  ExpectRoundTrip(UnplacedParallelepiped(2., 3., 4., 0.2, 0.3, 0.4));
  ExpectRoundTrip(UnplacedTet(Vec3D(0., 0., 2.), Vec3D(0., 2., -1.), Vec3D(-2., -1., -1.), Vec3D(2., -1., -1.)));
  ExpectRoundTrip(UnplacedTorus2(0.5, 1., 4., 0.3, 4.));
  ExpectRoundTrip(GenericUnplacedTrd(1., 2., 1.5, 2.5, 3.));
  ExpectRoundTrip(UnplacedCutTube(0.5, 2., 3., 0.3, 4., Vec3D(0., -0.6, -0.8), Vec3D(0.6, 0., 0.8)));
  ExpectRoundTrip(UnplacedSphere(1., 3., 0.2, 4., 0.3, 2.));
  ExpectRoundTrip(UnplacedTrapezoid(3., 0.2, 0.3, 2., 1., 1.5, 0.1, 2.5, 2., 2.5, 0.1));
}

TEST(DeviceImage, CoaxialCones)
{
  Precision rmin1[] = {0., 2., 4.}, rmax1[] = {1., 3., 5.}, rmin2[] = {0.5, 2.5, 4.5}, rmax2[] = {1.5, 3.5, 5.5};
  UnplacedCoaxialCones const cones(3, rmin1, rmax1, rmin2, rmax2, 2., 0.3, 4.);
  CoaxialConesStruct<Precision> const &original = cones.GetStruct();
  HostImage<CoaxialConesStruct<Precision>> image(original);
  // Owned cone structs are copied into the image, never shared with the original
  ASSERT_EQ(image.Data().fConeStructVector.size(), original.fConeStructVector.size());
  for (size_t i = 0; i < original.fConeStructVector.size(); ++i) {
    EXPECT_TRUE(image.Holds(image.Data().fConeStructVector[i]));
    EXPECT_NE(image.Data().fConeStructVector[i], original.fConeStructVector[i]);
  }
  // Construction parameters and the cone owner stay on the host
  EXPECT_TRUE(image.Data().fRmin1Vect.empty());
  EXPECT_TRUE(image.Data().fConeStore.empty());
  UnplacedCoaxialCones copy(image.Data());
  copy.SetBaseState(cones.GetBaseState());
  ExpectSameAnswers(cones, copy);
}

TEST(DeviceImage, GenericPolycone)
{
  // Contour with a reentrant step: several sections, each owning coaxial cones
  Precision const r[] = {1., 3., 3., 2., 2., 1.};
  Precision const z[] = {-3., -3., 0., 0., 3., 3.};
  UnplacedGenericPolycone const polycone(0.2, 5., 6, r, z);
  GenericPolyconeStruct<Precision> const &original = polycone.GetStruct();
  HostImage<GenericPolyconeStruct<Precision>> image(original);
  GenericPolyconeStruct<Precision> &data = image.Data();
  ASSERT_EQ(data.fSections.size(), original.fSections.size());
  for (size_t i = 0; i < original.fSections.size(); ++i)
    EXPECT_TRUE(image.Holds(data.fSections[i].fCoaxialCones));
  EXPECT_TRUE(image.Holds(data.fR.begin()));
  UnplacedGenericPolycone copy(data);
  copy.SetBaseState(polycone.GetBaseState());
  ExpectSameAnswers(polycone, copy);
}

TEST(DeviceImage, SExtru)
{
  // Non-convex polygon (clockwise)
  Precision x[] = {-2., -2., 0., 2., 2., 0.5};
  Precision y[] = {-2., 2., 0.5, 2., -2., 0.};
  UnplacedSExtruVolume const extru(6, x, y, -3., 3.);
  HostImage<PolygonalShell> image(extru.GetStruct());
  UnplacedSExtruVolume copy(image.Data());
  copy.SetBaseState(extru.GetBaseState());
  ExpectSameAnswers(extru, copy);
}

TEST(DeviceImage, Polyhedron)
{
  // Inner radii and a phi cutout: all quadrilateral sets are populated
  Precision const z[]    = {-3., -1., 1., 3.};
  Precision const rmin[] = {0.5, 1., 1., 0.5};
  Precision const rmax[] = {2., 3., 3., 2.5};
  UnplacedPolyhedron const polyhedron(0.3, 4., 5, 4, z, rmin, rmax);
  PolyhedronStruct<Precision> const &original = polyhedron.GetStruct();
  HostImage<PolyhedronStruct<Precision>> image(original);
  PolyhedronStruct<Precision> &data = image.Data();
  EXPECT_TRUE(image.Holds(&data.fZSegments[0]));
  EXPECT_TRUE(image.Holds(data.fPhiSections.x()));
  EXPECT_EQ(data.fAreaStruct, nullptr);
  UnplacedPolyhedron copy(data);
  copy.SetBaseState(polyhedron.GetBaseState());
  ExpectSameAnswers(polyhedron, copy);
}

TEST(DeviceImage, GenTrap)
{
  // Planar (owns a tessellated section helper) and twisted
  Precision const px[] = {-3., -3., 3., 3., -2., -2., 2., 2.}, py[] = {-3., 3., 3., -3., -2., 2., 2., -2.};
  Precision const tx[] = {-3., -3., 3., 3., -2., -2.5, 2., 2.5}, ty[] = {-3., 3., 3., -3., -2.5, 2., 2.5, -2.};
  for (auto const *x : {px, tx}) {
    Precision const *y = (x == px) ? py : ty;
    UnplacedGenTrap const trap(x, y, 4.);
    GenTrapStruct<Precision> const &original = trap.GetStruct();
    HostImage<GenTrapStruct<Precision>> image(original);
    if (original.fTslHelper) {
      EXPECT_TRUE(image.Holds(image.Data().fTslHelper));
    } else {
      EXPECT_EQ(image.Data().fTslHelper, nullptr);
    }
    UnplacedGenTrap copy(image.Data());
    copy.SetBaseState(trap.GetBaseState());
    ExpectSameAnswers(trap, copy);
  }
}

TEST(DeviceImage, Tessellated)
{
  // Tetrahedron: facets, supports and the facet hierarchy are written into the image
  UnplacedTessellated tet;
  Vec3D const a(0., 0., 2.), b(0., 2., -1.), c(-2., -1., -1.), d(2., -1., -1.);
  tet.AddTriangularFacet(a, b, c, true);
  tet.AddTriangularFacet(a, d, b, true);
  tet.AddTriangularFacet(a, c, d, true);
  tet.AddTriangularFacet(b, d, c, true);
  tet.Close();
  TessellatedRuntimeStruct<Precision> const &original = tet.GetStruct();
  HostImage<TessellatedRuntimeStruct<Precision>> image(original);
  EXPECT_TRUE(image.Holds(image.Data().fFacets));
  EXPECT_TRUE(image.Holds(image.Data().fBVH));
  UnplacedTessellated copy(image.Data());
  copy.SetBaseState(tet.GetBaseState());
  ExpectSameAnswers(tet, copy);
}

TEST(DeviceImage, Extruded)
{
  // Three sections (tessellated path) and two sections (SExtru path)
  XtruVertex2 const vertices[] = {{-2., -2.}, {-2., 2.}, {0., 0.5}, {2., 2.}, {2., -2.}, {0.5, 0.}};
  XtruSection const three[]    = {{Vec3D(0., 0., -3.), 1.}, {Vec3D(0.2, 0., 0.), 0.8}, {Vec3D(0., 0.1, 3.), 1.1}};
  XtruSection const two[]      = {{Vec3D(0., 0., -3.), 1.}, {Vec3D(0., 0., 3.), 1.}};
  for (auto const *sections : {three, two}) {
    int const nsections = (sections == three) ? 3 : 2;
    UnplacedExtruded const extruded(6, vertices, nsections, sections);
    HostImage<ExtrudedStruct> image(extruded.GetStruct());
    EXPECT_TRUE(image.Holds(image.Data().fZPlanes));
    UnplacedExtruded copy(image.Data());
    copy.SetBaseState(extruded.GetBaseState());
    ExpectSameAnswers(extruded, copy);
  }
}

TEST(DeviceImage, MultiUnion)
{
  // Overlapping components: hierarchy and neighbour arrays are written into the image
  UnplacedMultiUnion multiUnion;
  UnplacedBox const box(1., 1., 1.), slab(2., 0.5, 0.5);
  multiUnion.AddNode(&box, Transformation3D(-0.5, 0., 0.));
  multiUnion.AddNode(&box, Transformation3D(0.8, 0.3, 0.));
  multiUnion.AddNode(&slab, Transformation3D(0., 0., 1.2));
  multiUnion.Close();
  MultiUnionStruct const &original = multiUnion.GetStruct();
  HostImage<MultiUnionStruct> image(original);
  EXPECT_TRUE(image.Holds(image.Data().fNavHelper));
  EXPECT_TRUE(image.Holds(image.Data().fNeighbourOffsets));
  // The copy is a view of the image: never destroyed, as on the device
  auto *copy = new UnplacedMultiUnion(image.Data());
  copy->SetBaseState(multiUnion.GetBaseState());
  ExpectSameAnswers(multiUnion, *copy);
}

TEST(DeviceImage, ScaledShape)
{
  // The operand pointer is translated like any geometry pointer; the identity keeps the host placement
  UnplacedBox const box(1., 2., 3.);
  UnplacedScaledShape const scaled(&box, 0.5, 1.5, 2.);
  HostImage<ScaledShapeStruct<Precision>> image(scaled.GetStruct());
  EXPECT_EQ(image.Data().fPlaced, scaled.GetStruct().fPlaced);
  UnplacedScaledShape copy(image.Data());
  copy.SetBaseState(scaled.GetBaseState()); // convexity and bounding box come from the host
  ExpectSameAnswers(scaled, copy);
}

TEST(DeviceImage, HalfSpace)
{
  // Unbounded: compared at points only, since its extent is infinite
  UnplacedHalfSpace const halfSpace(Vec3D(0., 0., 1.), Vec3D(0., 0.6, 0.8));
  HostImage<HalfSpaceStruct<Precision>> image(halfSpace.GetStruct());
  UnplacedHalfSpace const copy(image.Data());
  std::mt19937_64 rng(7);
  std::uniform_real_distribution<Precision> unit(-5., 5.);
  for (int i = 0; i < 1000; ++i) {
    Vec3D const p(unit(rng), unit(rng), unit(rng));
    ASSERT_EQ(halfSpace.Inside(p), copy.Inside(p));
    ASSERT_EQ(halfSpace.SafetyToIn(p), copy.SafetyToIn(p));
  }
}
