# VecGeom v2.2.1 Release Notes

Released: 13th November 2026

This patch release makes the solids agree on a single surface tolerance band of
+/-`kTolerance` and makes queries started inside that band consistent: entry and
exit now take the same decision, so a track no longer gets a zero exit followed
by a zero entry at the same point, and band starts no longer skip material or
exterior. It also fixes many shallow- and grazing-ray defects, speeds up the
twisted GenericTrap, and adds opt-in shape-contract families that check
off-band rays, band states and safety usefulness.

The changes below are relative to v2.2.0. The internal data layout of several
solids changed (GenTrap, Sphere, Tessellated/Extruded, Polyhedron, Polycone,
Cone, Tube), so dependent libraries and applications, including CUDA device
code, require a clean rebuild.

## Compatibility

- Removed the unused public constant `kToleranceArb4` from
  `VecGeom/base/Math.h`. Use `kTolerance`.
- Solid surface bands, landings and zero-distance answers now follow the
  +/-`kTolerance` convention described below. Applications comparing distances
  with a tighter or looser band may see different answers on the surface.

## Surface Tolerance Band

- Aligned classification (`Inside`), surface landings and band entries to
  +/-`kTolerance` for Box, Parallelepiped, Trd, Tet, Tessellated, Extruded,
  Ellipsoid, EllipticalTube, EllipticalCone, Torus, Sphere theta cones, Hype,
  Paraboloid, GenTrap and the Cone family. The Cone family previously used a
  band up to 100 times wider on conical faces.
- Tube exits at the accepted inner surface band, and Cone, Trd and Polyhedron
  enter at zero distance from the full band of their caps, steps and faces.
- Bounded the cone tolerance bands by the finite radial extents.

## Band Starts: One Decision for Entry and Exit

A start inside the band of a surface can be classified inside or outside within
the tolerance. Entry and exit previously used different rules there, which could
return zero for both (a zero-step loop in navigation) or skip material or
exterior beyond the band. Each solid now takes one decision from the ray's
motion and shares it between `DistanceToIn` and `DistanceToOut`:

- Tube and CutTube, Cone, Polycone and GenericPolycone (walls, caps and phi
  faces), Sphere (including the phi axis, inner grazes and phi band), Hype,
  Torus, Paraboloid, GenTrap (following the ray's parabola on twisted faces),
  Polyhedron (cap band over the hole, knife-edge walls, band starts),
  Tessellated and Extruded.
- For Tessellated and Extruded solids, the ray is followed inside the band of
  its face to the first edge, where the neighbouring face decides. A start
  moving inward continues to the next real surface, as in Geant4, which keeps
  `BooleanUnion` hand-offs across internal seams correct. A ray numerically
  tangent to its facet exits at the fold its band walk reaches.
- Fixed Boolean subtraction `Inside` at coincident faces, deciding off the
  shared plane.

## Fixes Found in CMS Geometries

A campaign on the CMS Phase-2 D110 solids through Geant4 (USolids), and AdePT
navigation in the CMS 2026 and D110 geometries, exposed the following defects,
now fixed with regression tests:

- Tube: a radial ray through the axis of a half tube skipped the first phi exit
  (about 1450 mm instead of 725 mm in a CMS D110 solid)
  ([!1605](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1605)).
- Polycone and GenericPolycone: thin-section entries, closing-cap entries and
  section exits of CMS polycones
  ([!1609](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1609),
  [!1610](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1610)).
- Cone and Polycone: zero entries and exits for phi-tangent rays in the CMS D110
  geometry when built with FMA contraction (macOS)
  ([!1631](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1631)).
- Trd: in the CMS 2026 CSC layers (plain and reflected), 80 grazing rays from the
  surface band got an infinite `DistanceToIn` instead of 0, so the mother volume
  could miss the daughter
  ([!1632](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1632)).
- Polyhedron: on the HCAL barrel spacer `HBLayer0InMidSpacer` (one side, 8.3 deg),
  points beyond the phi wedge were classified on the surface
  ([!1633](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1633)).
- Boolean subtraction: on the CSC frame `csc_ME13AlumFrame` (a slot cut flush
  into a block), `Inside` flipped between surface and outside in the groove
  depending on the transformation path
  ([!1637](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1637)).
- Cone family and Tube surface bands: wrong-side GPU landings in AdePT, for
  example in `CALOECTSRear` and the ECAL `EILY` tubes; off-band landings in CMS
  2026 D110 dropped from 210 to 8
  ([!1639](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1639),
  [!1641](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1641)).
- Polyhedron in the HCAL barrel: a cap-band start passing over the hole returned
  the far exit (1008 mm instead of at most 258 mm), and knife-edge wall tops
  (inner radius equal to outer radius) gave inconsistent entry and exit
  ([!1680](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1680),
  [!1682](https://gitlab.cern.ch/VecGeom/VecGeom/-/merge_requests/1682)).

## Shallow and Grazing Rays

- Fixed shallow-ray intersections and surface exits in Tube, EllipticalTube,
  CutTube, Cone, Polycone (thin sections, step planes, FMA-sensitive phi
  planes), GenericPolycone (closing caps, section exits, normals), Sphere
  (radial misses, common-apex exits, sections far from the centre), Orb, Trd,
  Tet, GenericTrap, Polyhedron (caps next to the inner boundary, reentrant
  edges, shell planes beyond the phi wedge), Extruded, Hype, Paraboloid,
  Ellipsoid, EllipticalCone and Torus.
- Kept Tube material through near-tangent bore excursions and GenTrap entries
  after the AABB approach.
- Sphere without inner radius: a start on the phi axis moving towards a phi
  outside the wedge no longer enters, which gave a zero exit followed by a zero
  entry. Inside the axis band the ray's phi alone decides entry.
- EllipticalCone: rays through or next to the apex are now accurate to well
  below `kTolerance`; before, they could enter up to 2e-7 mm too deep or miss
  the solid.

## Performance

- Optimized `DistanceToIn` and `DistanceToOut` of the twisted GenericTrap, and
  reduced GenTrap CPU and CUDA overhead.
- Queries that start in the surface band cost more for some solids, measured as
  T_old/T_new: Hype surface starts 0.65 to 0.84, Paraboloid surface
  `DistanceToOut` 0.86, Extruded/Tessellated surface `DistanceToIn` 0.88 to 0.92.
  Ordinary (off-surface) queries are unchanged within a few percent.

## Known Limitations

- Tessellated and Extruded: a start near an edge or corner can lie in the band
  of two or more facets. Each facet still decides alone, so such starts can
  still give a zero exit followed by a zero entry, or an infinite exit. Face
  starts are not affected.
- Polyhedron: exit normals of degenerate profiles at knife-edge walls.
- Rare surface rays, one in ten million samples of the shape-contract test
  each: a Polycone section start can still give a zero exit followed by a zero
  entry, and a Torus-Boolean intersection a zero exit followed by an entry
  after about `kTolerance`. A thin-wall Tube with a phi section exits a shallow
  outward surface ray after 0.88 mm instead of at once, as in v2.2.0.

## Testing and Validation

- Added opt-in `ShapeContractTest` families: off-band shallow rays
  (`VECGEOM_SHAPE_CONTRACT_OFFBAND`), safety usefulness
  (`VECGEOM_SHAPE_CONTRACT_SAFETY_USEFULNESS`), and band-state, continuation and
  safety alarms, with path checks and report-only counters.
- Validated material continuation before rejecting grazing zero distances,
  compared translated hits with geometric tolerance, resolved narrow cavities in
  exit-normal probes, and stabilized grazing directions near surface normals.
- Honored disabled wrong-side conventions (`VECGEOM_NO_WRONGSIDE_CONV`) in the
  shape checks, and tightened off-band landing checks to `kTolerance`.
- Added regression tests following Geant4 behaviour for Cone and Polycone band
  exits and entries, and for the new band decisions of each solid.

## Build and CI

- Restored GCC 10.3 compatibility, avoided GCC 16 Polycone array-bounds
  warnings and unused lambda-capture warnings.
- Unit tests pass with floating-point contraction (FMA), the default of GCC 16
  builds targeting x86-64-v3.
- Skipped the default checkout in the Jenkins preparation stage.

## Contributors

We thank the following contributors for development and/or reviews included in
this release:

- Andrei Gheata
- Gabriele Cosmo
- Sandro Christian Wenzel

We also acknowledge assistance from Anthropic Claude and OpenAI Codex models in
development, testing, documentation, and code review.
