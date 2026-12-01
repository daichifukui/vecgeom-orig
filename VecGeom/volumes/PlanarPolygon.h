#ifndef VECGEOM_PLANAR_POLYGON_H
#define VECGEOM_PLANAR_POLYGON_H

#include "VecGeom/base/Global.h"
#include "VecGeom/base/SOA3D.h"
#include "VecGeom/base/SOA3DSpan.h"
#include "VecGeom/base/Vector3D.h"
#include "VecGeom/base/Span.h"
#include <VecCore/VecCore>
#include <iostream>
#include <limits>
#include <vector>

namespace vecgeom {

VECGEOM_FORCE_INLINE VECCORE_ATT_HOST_DEVICE size_t HostPlanarPolygonVectorSize()
{
#if defined(VECGEOM_VC) && !defined(VECCORE_CUDA)
  return vecCore::VectorSize<vecgeom::VectorBackend::Real_v>();
#else
  return 1;
#endif
}

/// Host-only storage behind a PlanarPolygon view, filled by PlanarPolygon::Init
struct PlanarPolygonStore {
  SOA3D<Precision> fVertices;     ///< vertices, padded to a multiple of the host vector size
  std::vector<Precision> fArrays; ///< the seven per-edge arrays, one padded block each
};

// a class representing a 2D convex or concave polygon
// A trivially copyable view: its arrays live in a PlanarPolygonStore on the host, or in the device image.
class PlanarPolygon {

  friend struct SExtruImplementation;

protected:
  // we have to work on the "ideal" memory layout/placement for this
  // this is WIP
  SOA3DSpan<Precision> fVertices; // a vector of vertices with links between
                                  // note that the z component will hold the slopes between 2 links
                                  // We assume a clockwise order of points
  Span<Precision> fShiftedXJ;
  Span<Precision> fShiftedYJ;
  Span<Precision> fLengthSqr;    // the lengths of each segment
  Span<Precision> fInvLengthSqr; // the inverse square lengths of each segment
  Span<Precision> fA;            // the "a"=x coefficient in the plane equation
  Span<Precision> fB;            // the "b"=y coefficient in the plane equation
  Span<Precision> fD;            // the "d" coefficient in the plane equation

  bool fIsConvex;  // convexity property to be calculated a construction time
  Precision fMinX; // the extent of the polygon
  Precision fMinY;
  Precision fMaxX;
  Precision fMaxY;

  size_t fNVertices; // the actual number of vertices

public:
  /// Members a device image rewrites (see DeviceImage)
  template <class V>
  void Visit(V &v) const
  {
    v(fVertices);
    v(fShiftedXJ);
    v(fShiftedYJ);
    v(fLengthSqr);
    v(fInvLengthSqr);
    v(fA);
    v(fB);
    v(fD);
  }

protected:
  friend class PolygonalShell;

public:
  PlanarPolygon()
      : fVertices(), fIsConvex(false), fMinX(kInfLength), fMinY(kInfLength), fMaxX(-kInfLength), fMaxY(-kInfLength),
        fNVertices(0)
  {
  }

  /// Build the polygon into store, which must outlive the view (vertices are not taken over)
  PlanarPolygon(PlanarPolygonStore &store, int nvertices, Precision *x, Precision *y) : PlanarPolygon()
  {
    Init(store, nvertices, x, y);
  }

  void Init(PlanarPolygonStore &store, int nvertices, Precision *x, Precision *y)
  {
    // allocating more space than nvertices, in order
    // to accommodate an internally vectorized treatment without tails
    // --> the size comes from this formula:
    const size_t kVS                = HostPlanarPolygonVectorSize();
    const auto numberOfVectorChunks = (nvertices / kVS + nvertices % kVS);
    // actual buffersize
    const auto bs = numberOfVectorChunks * kVS;
    VECGEOM_ASSERT(bs > 0);
    fNVertices = nvertices;
    store.fVertices.reserve(bs);
    store.fVertices.resize(nvertices);
    fVertices = SOA3DSpan<Precision>(store.fVertices.x(), store.fVertices.y(), store.fVertices.z(), nvertices);
    store.fArrays.assign(7 * bs, 0.);
    Span<Precision> const arrays = make_span(store.fArrays);
    fShiftedXJ                   = arrays.subspan(0 * bs, bs);
    fShiftedYJ                   = arrays.subspan(1 * bs, bs);
    fLengthSqr                   = arrays.subspan(2 * bs, bs);
    fInvLengthSqr                = arrays.subspan(3 * bs, bs);
    fA                           = arrays.subspan(4 * bs, bs);
    fB                           = arrays.subspan(5 * bs, bs);
    fD                           = arrays.subspan(6 * bs, bs);

    int inc = (GetOrientation(x, y, nvertices) > 0) ? -1 : 1;
    size_t i, j;
    // init the vertices (wrapping around periodically)
    for (i = 0; i < (size_t)fNVertices; ++i) {
      const size_t k = (i * inc + fNVertices) % fNVertices;
      fVertices.set(i, x[k], y[k], 0);
      fMinX = Min(x[k], fMinX);
      fMinY = Min(y[k], fMinY);
      fMaxX = Max(x[k], fMaxX);
      fMaxY = Max(y[k], fMaxY);
    }

    // initialize and cache the slopes as a "hidden" component
    auto slopes        = fVertices.z();
    const auto S       = fNVertices;
    const auto vertexX = fVertices.x();
    const auto verty   = fVertices.y();
    for (i = 0, j = S - 1; i < S; j = i++) {
      const auto vertexXI = vertexX[i];
      const auto vertexXJ = vertexX[j];

      const auto vertyI = verty[i];
      const auto vertyJ = verty[j];

      slopes[i]     = (vertexXJ - vertexXI) / NonZero(vertyJ - vertyI);
      fShiftedYJ[i] = vertyJ;
      fShiftedXJ[i] = vertexXJ;
    }

    for (i = 0; i < (size_t)S; ++i) {
      fLengthSqr[i]    = (vertexX[i] - fShiftedXJ[i]) * (vertexX[i] - fShiftedXJ[i]) +
                         (verty[i] - fShiftedYJ[i]) * (verty[i] - fShiftedYJ[i]);
      fInvLengthSqr[i] = 1. / fLengthSqr[i];
    }

    // init normals
    // this is taken from UnplacedTrapezoid
    // we should make this a standalone function outside any volume class
    for (i = 0; i < (size_t)S; ++i) {
      const auto xi = fVertices.x();
      const auto yi = fVertices.y();

      // arbitrary choice of normal for the moment
      auto a = -(fShiftedYJ[i] - yi[i]);
      auto b = +(fShiftedXJ[i] - xi[i]);

      auto norm = 1.0 / Sqrt(a * a + b * b); // normalization factor, always positive
      a *= norm;
      b *= norm;

      auto d = -(a * xi[i] + b * yi[i]);

      // fix (sign of zero (avoid -0 ))
      if (Abs(a) < kTolerance) a = 0.;
      if (Abs(b) < kTolerance) b = 0.;
      if (Abs(d) < kTolerance) d = 0.;

      //      std::cerr << a << "," << b << "," << d << "\n";

      fA[i] = a;
      fB[i] = b;
      fD[i] = d;
    }

    // fill rest of data buffers periodically (for safe internal vectorized treatment)
    for (i = S; i < bs; ++i) {
      const size_t k = i % fNVertices;
      fVertices.set(i, fVertices.x()[k], fVertices.y()[k], fVertices.z()[k]);
      fShiftedXJ[i]    = fShiftedXJ[k];
      fShiftedYJ[i]    = fShiftedYJ[k];
      fLengthSqr[i]    = fLengthSqr[k];
      fInvLengthSqr[i] = fInvLengthSqr[k];
      fA[i]            = fA[k];
      fB[i]            = fB[k];
      fD[i]            = fD[k];
    }

    // set convexity
    CalcConvexity();

// check orientation
#ifndef VECCORE_CUDA
    if (Area() < 0.) {
      throw std::runtime_error("Polygon not given in clockwise order");
    }
#endif
  }

  VECCORE_ATT_HOST_DEVICE
  Precision GetMinX() const { return fMinX; }

  VECCORE_ATT_HOST_DEVICE
  Precision GetMinY() const { return fMinY; }

  VECCORE_ATT_HOST_DEVICE
  Precision GetMaxX() const { return fMaxX; }

  VECCORE_ATT_HOST_DEVICE
  Precision GetMaxY() const { return fMaxY; }

  VECCORE_ATT_HOST_DEVICE
  SOA3DSpan<Precision> const &GetVertices() const { return fVertices; }

  VECCORE_ATT_HOST_DEVICE
  size_t GetNVertices() const { return fNVertices; }

  // checks if 2D coordinates (x,y) are on the line segment given by index i
  template <typename Real_v, typename InternalReal_v = Precision, typename Bool_v = bool>
  VECCORE_ATT_HOST_DEVICE bool OnSegment(size_t i, Real_v const &px, Real_v const &py) const
  {
    const auto vertexX = fVertices.x();
    const auto verty   = fVertices.y();

    const Real_v bx(vertexX[i]);
    const Real_v by(verty[i]);
    const Real_v ax(fShiftedXJ[i]);
    const Real_v ay(fShiftedYJ[i]);

    const Real_v pymay(py - ay);
    const Real_v pxmax(px - ax);

    // The cross product is the edge length times the distance of the point from the line: compare that distance
    // with the tolerance, so that long edges do not reject points a rounding error off the line.
    const Real_v cross = (pymay * (bx - ax) - pxmax * (by - ay));
    if (cross * cross > Real_v(kTolerance * kTolerance) * Real_v(fLengthSqr[i])) return false;

    const auto dotproduct = pxmax * (bx - ax) + pymay * (by - ay);
    const Real_v tol(kTolerance);
    return (dotproduct >= -tol) && (dotproduct <= tol + Real_v(fLengthSqr[i]));
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE inline bool ContainsConvex(Vector3D<Real_v> const &point) const
  {
    const size_t S  = fVertices.size();
    Real_v distance = -InfinityLength<Real_v>();
    for (size_t i = 0; i < S; ++i) {
      Real_v dseg = -(fA[i] * point.x() + fB[i] * point.y() + fD[i]);
      if (dseg > distance) distance = dseg;
    }
    return distance < Real_v(kTolerance);
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE inline bool Contains(Vector3D<Real_v> const &point) const
  {
    const size_t S = fVertices.size();
    bool result(false);
    // implementation based on the point-polygon test after Jordan
    const auto vertexX = fVertices.x();
    const auto verty   = fVertices.y();
    const auto slopes  = fVertices.z();
    const auto py      = point.y();
    const auto px      = point.x();
    for (size_t i = 0; i < S; ++i) {
      const auto vertyI     = verty[i];
      const auto vertyJ     = fShiftedYJ[i];
      const bool condition1 = (vertyI > py) ^ (vertyJ > py);

      const auto vertexXI   = vertexX[i];
      const auto condition2 = px < (slopes[i] * (py - vertyI) + vertexXI);

      result = (condition1 & condition2) ^ result;
    }
    return result;
  }

  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE inline Inside_t InsideConvex(Vector3D<Real_v> const &point) const
  {
    VECGEOM_ASSERT(fIsConvex);
    const size_t S  = fVertices.size();
    Real_v distance = -InfinityLength<Real_v>();
    for (size_t i = 0; i < S; ++i) {
      Real_v dseg = -(fA[i] * point.x() + fB[i] * point.y() + fD[i]);
      if (dseg > distance) distance = dseg;
    }
    if (distance > Real_v(kTolerance)) return vecgeom::kOutside;
    if (distance < Real_v(-kTolerance)) return vecgeom::kInside;
    return vecgeom::kSurface;
  }

  // calculate an underestimate of safety for the convex case
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Real_v SafetyConvex(Vector3D<Real_v> const &point, bool inside) const
  {
    VECGEOM_ASSERT(fIsConvex);
    const size_t S  = fVertices.size();
    Real_v distance = -InfinityLength<Real_v>();
    for (size_t i = 0; i < S; ++i) {
      Real_v dseg = -(fA[i] * point.x() + fB[i] * point.y() + fD[i]);
      if (dseg > distance) distance = dseg;
    }
    if (inside) distance *= Real_v(-1.);
    return distance;
  }

  // calculate precise safety sqr to the polygon; return the closest "line" id
  template <typename Real_v>
  VECCORE_ATT_HOST_DEVICE Real_v SafetySqr(Vector3D<Real_v> const &point, int &closestid) const
  {
    // implementation based on TGeoPolygone@ROOT
    Real_v safe(1E30);
    int isegmin = -1;

    const auto vertexX = fVertices.x();
    const auto verty   = fVertices.y();
    const auto S       = fVertices.size();
    for (size_t i = 0; i < S; ++i) {

      // could use the slope information to calc
      const Real_v p1[2] = {vertexX[i], verty[i]};
      const Real_v p2[2] = {fShiftedXJ[i], fShiftedYJ[i]};

      const auto dx = p2[0] - p1[0];
      const auto dy = p2[1] - p1[1];
      auto dpx      = point.x() - p1[0];
      auto dpy      = point.y() - p1[1];

      // degenerate edge?
      // const auto lsq = dx * dx + dy * dy;

      // I don't think this is useful -- its a pure static property
      //         if ( ClostToZero(lsq,0)) {
      //            ssq = dpx*dpx + dpy*dpy;
      //            if (ssq < safe) {
      //               safe = ssq;
      //               isegmin = i;
      //            }
      //            continue;
      //         }

      const auto u = (dpx * dx + dpy * dy) * fInvLengthSqr[i];
      if (u > 1) {
        dpx = point.x() - p2[0];
        dpy = point.y() - p2[1];
      } else {
        if (u >= 0) {
          // need to divide by lsq now
          // since this is a static property of the polygon
          // we could actually cache it;
          dpx -= u * dx;
          dpy -= u * dy;
        }
      }
      const auto ssq = dpx * dpx + dpy * dpy;
      if (ssq < safe) {
        safe    = ssq;
        isegmin = i;
      }

      // check if we are done early ( on surface )
      if (Abs(safe) < kTolerance * kTolerance) {
        closestid = isegmin;
        return Real_v(0.);
      }
    }
    closestid = isegmin;
    return safe;
  }

  VECCORE_ATT_HOST_DEVICE
  bool IsConvex() const { return fIsConvex; }

  // check clockwise/counterclockwise condition (returns positive for anti-clockwise)
  // useful function to check orientation of points x,y
  // before calling the PlanarPolygon constructor
  VECCORE_ATT_HOST_DEVICE
  static Precision GetOrientation(Precision *x, Precision *y, size_t N)
  {
    Precision area(0.);
    for (size_t i = 0; i < N; ++i) {
      const Precision p1[2] = {x[i], y[i]};
      const size_t j        = (i + 1) % N;
      const Precision p2[2] = {x[j], y[j]};
      area += (p1[0] * p2[1] - p1[1] * p2[0]);
    }
    return area;
  }

  /* returns area of polygon */
  VECCORE_ATT_HOST_DEVICE
  Precision Area() const
  {
    const auto vertexX = fVertices.x();
    const auto verty   = fVertices.y();

    const auto kS = fVertices.size();
    Precision area(0.);
    for (size_t i = 0; i < kS; ++i) {
      const Precision p1[2] = {vertexX[i], verty[i]};
      const Precision p2[2] = {fShiftedXJ[i], fShiftedYJ[i]};

      area += (p1[0] * p2[1] - p1[1] * p2[0]);
    }
    return 0.5 * area;
  }

private:
  VECCORE_ATT_HOST_DEVICE
  void CalcConvexity()
  {
    // check if we are always turning into the same sense
    // --> check if the sign of the cross product is always the same
    const auto vertexX = fVertices.x();
    const auto verty   = fVertices.y();

    const auto kS = fNVertices;
    int counter(0);
    for (size_t i = 0; i < kS; ++i) {
      size_t j              = (i + 1) % kS;
      size_t k              = (i + 2) % kS;
      const Precision p1[2] = {vertexX[j] - vertexX[i], verty[j] - verty[i]};
      const Precision p2[2] = {vertexX[k] - vertexX[j], verty[k] - verty[j]};
      counter += (p1[0] * p2[1] - p1[1] * p2[0]) < 0 ? -1 : 1;
    }
    fIsConvex = (size_t)Abs(counter) == kS;
  }
};

static_assert(std::is_trivially_copyable<PlanarPolygon>::value, "PlanarPolygon must stay a trivially copyable view");

// template specialization for scalar case
#define SPECIALIZE
#ifdef SPECIALIZE

template <>
VECCORE_ATT_HOST_DEVICE inline bool PlanarPolygon::ContainsConvex(Vector3D<Precision> const &point) const
{
  const size_t S     = fVertices.size();
  Precision distance = -InfinityLength<Precision>();
  for (size_t i = 0; i < S; ++i) {
    Precision dseg = -(fA[i] * point.x() + fB[i] * point.y() + fD[i]);
    distance       = Max(dseg, distance);
  }
  return (distance < 0.);
}

#if defined(VECGEOM_VC) && !defined(VECCORE_CUDA)
// Host Vc specializations keep the SIMD point-polygon loops out of the scalar
// CUDA instantiation, where the generic template body preserves the algorithm.
template <>
inline bool PlanarPolygon::Contains(Vector3D<Precision> const &point) const
{

  using Real_v = vecgeom::VectorBackend::Real_v;
  using Bool_v = vecCore::Mask<Real_v>;
  using vecCore::Load;

  const auto kVectorS = vecCore::VectorSize<Real_v>();

  Bool_v result(false);
  const Real_v px(point.x());
  const Real_v py(point.y());
  const size_t S       = fVertices.size();
  const size_t SVector = S - S % kVectorS;
  size_t i(0);
  const auto vertexX = fVertices.x();
  const auto verty   = fVertices.y();
  const auto slopes  = fVertices.z();
  // treat vectorizable part of loop
  for (; i < SVector; i += kVectorS) {
    const Real_v vertyI(Load<Real_v>(&verty[i]));      // init vectors
    const Real_v vertyJ(Load<Real_v>(&fShiftedYJ[i])); // init vectors

    const auto condition1 = (vertyI > py) ^ (vertyJ > py); // xor

    const Real_v vertexXI(Load<Real_v>(&vertexX[i]));
    const Real_v slope(Load<Real_v>(&slopes[i]));
    const auto condition2 = px < (slope * (py - vertyI) + vertexXI);

    result = result ^ (condition1 & condition2);
  }
  // reduction over vector lanes
  bool reduction(false);
  for (size_t j = 0; j < kVectorS; ++j) {
    if (vecCore::Get(result, j)) reduction = !reduction;
  }

  // treat tail
  using Real_s = vecCore::Scalar<Real_v>;
  for (; i < S; ++i) {
    const Real_s vertyI(Load<Real_s>(&verty[i]));                        // init vectors
    const Real_s vertyJ(Load<Real_s>(&fShiftedYJ[i]));                   // init vectors
    const bool condition1 = (vertyI > point.y()) ^ (vertyJ > point.y()); // xor
    const Real_s vertexXI(Load<Real_s>(&vertexX[i]));
    const Real_s slope(Load<Real_s>(&slopes[i]));
    const bool condition2 = point.x() < (slope * (point.y() - vertyI) + vertexXI);

    reduction = reduction ^ (condition1 & condition2);
  }
  return reduction;
}
#endif

template <>
VECCORE_ATT_HOST_DEVICE inline Inside_t PlanarPolygon::InsideConvex(Vector3D<Precision> const &point) const
{
  const size_t S = fVertices.size();
  VECGEOM_ASSERT(fIsConvex);
  Precision distance = -InfinityLength<Precision>();
  for (size_t i = 0; i < S; ++i) {
    Precision dseg = -(fA[i] * point.x() + fB[i] * point.y() + fD[i]);
    distance       = Max(dseg, distance);
  }
  if (distance > kTolerance) return vecgeom::kOutside;
  if (distance < -kTolerance) return vecgeom::kInside;
  return vecgeom::kSurface;
}

// template specialization for convex safety
template <>
VECCORE_ATT_HOST_DEVICE inline Precision PlanarPolygon::SafetyConvex(Vector3D<Precision> const &point,
                                                                     bool inside) const
{
  const size_t S = fVertices.size();
  VECGEOM_ASSERT(fIsConvex);
  Precision distance = -InfinityLength<Precision>();
  for (size_t i = 0; i < S; ++i) {
    Precision dseg = -(fA[i] * point.x() + fB[i] * point.y() + fD[i]);
    distance       = Max(dseg, distance);
  }
  if (inside) distance *= -1.;
  return distance;
}

#if defined(VECGEOM_VC) && !defined(VECCORE_CUDA)
// Host Vc specialization for scalar safety.
template <>
inline Precision PlanarPolygon::SafetySqr(Vector3D<Precision> const &point, int &closestid) const
{
  using Real_v = vecgeom::VectorBackend::Real_v;
  using vecCore::Load;

  const auto kVectorS = vecCore::VectorSize<Real_v>();
  Precision safe(1E30);
  int isegmin(-1);

  const auto vertexX = fVertices.x();
  const auto verty   = fVertices.y();
  const auto S       = fVertices.size();
  const Real_v px(point.x());
  const Real_v py(point.y());
  for (size_t i = 0; i < S; i += kVectorS) {
    const Real_v p1[2] = {Load<Real_v>(&vertexX[i]), Load<Real_v>(&verty[i])};
    const Real_v p2[2] = {Load<Real_v>(&fShiftedXJ[i]), Load<Real_v>(&fShiftedYJ[i])};

    const auto dx = p2[0] - p1[0];
    const auto dy = p2[1] - p1[1];
    auto dpx      = px - p1[0];
    auto dpy      = py - p1[1];

    // degenerate edge?
    const auto lsq = dx * dx + dy * dy;

    // I don't think this is useful -- its a pure static property
    //         if ( ClostToZero(lsq,0)) {
    //            ssq = dpx*dpx + dpy*dpy;
    //            if (ssq < safe) {
    //               safe = ssq;
    //               isegmin = i;
    //            }
    //            continue;
    //         }

    const auto u     = (dpx * dx + dpy * dy);
    const auto cond1 = (u > lsq);
    const auto cond2 = (!cond1 && (u >= Real_v(0.)));

    if (!vecCore::MaskEmpty(cond1)) {
      vecCore__MaskedAssignFunc(dpx, cond1, px - p2[0]);
      vecCore__MaskedAssignFunc(dpy, cond1, py - p2[1]);
    }
    if (!vecCore::MaskEmpty(cond2)) {
      const auto invlsq = Real_v(1.) / lsq;
      vecCore__MaskedAssignFunc(dpx, cond2, dpx - u * dx * invlsq);
      vecCore__MaskedAssignFunc(dpy, cond2, dpy - u * dy * invlsq);
    }
    const auto ssq = dpx * dpx + dpy * dpy;

// combined reduction is a bit tricky to translate:
// if (ssq < safe) {
//      safe = ssq;
//      isegmin = i;
// }

// a first try is serialized:
#ifndef VECCORE_CUDA
    using std::min;
#endif
    for (size_t j = 0; j < kVectorS; ++j) {
      Precision saftmp = vecCore::Get(ssq, j);
      if (saftmp < safe) {
        safe    = saftmp;
        isegmin = i + j;
      }
    }
    if (Abs(safe) < kTolerance * kTolerance) {
      closestid = isegmin;
      return 0.;
    }
  }
  closestid = isegmin;
  return safe;
}
#endif
#endif

} // end namespace vecgeom

#endif
