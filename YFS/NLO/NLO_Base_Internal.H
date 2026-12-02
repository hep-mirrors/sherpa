#ifndef YFS_NLO_NLO_Base_Internal_H
#define YFS_NLO_NLO_Base_Internal_H

// Private to the NLO_*.C files (not installed): helpers used by more than one
// of them. Inline so that each function-local static (a cached YFS setting)
// exists once per library.

#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "MODEL/Main/Model_Base.H"
#include "YFS/Main/Photon.H"
#include <algorithm>
#include <cmath>
#include <vector>

using namespace YFS;
using namespace MODEL;
using namespace ATOOLS;
using namespace std;

/*
  The squared-level real-virtual (NLO_Part with E). With v = V_sub/B of the
  event, v_{n+1} the same at photon j's (n+1)-body point and
  rho_j = R_j/(crude_j B), the one-photon O(alpha^2) weight
    beta_0 (1 + v) + [R (1 + v_{n+1}) - S B (1 + v)]/crude
  equals (1 + v)(1 + delta) + rho (v_{n+1} - v), delta = (R - S B)/(crude B).
  The real-virtual is the remainder rho (v_{n+1} - v) beyond (1 + v) x real:
  v_{n+1} = lt - B(point legs), plus the exponent's leg difference
  Y_FF+IF(point legs) - Y_FF+IF(generation legs). Each loop is subtracted with
  the B of its own legs, so v_{n+1} - v is free of the IR regulator (mu_IR in
  dim. reg., the photon mass otherwise). ACRAIC's averaged real-virtual uses
  the same convention (NLO_Base::m_rvdv). The double real is
  NLO_Base::RealRealRemainder.
*/
// YFS: REAL_COMBINE, documented where CalculateNLO's real uses it
inline realcombine::code RealCombineMode() {
  static const realcombine::code m(ATOOLS::Settings::GetMainSettings()["YFS"]["REAL_COMBINE"]
                                   .SetDefault(realcombine::product).Get<realcombine::code>());
  return m;
}

/*
  The frame the Born's one-loop is called in (NLO_Base::BornLoopInCanonicalFrame).
  Loop amplitudes are not Lorentz invariant at the percent level for a leg
  near a coordinate axis, so: boost to the beams' rest frame, put the beams
  back to back on z, then apply a fixed generic rotation.
*/
inline Vec4D_Vector BeamRestFrameOnZ(const Vec4D_Vector &p)
{
  Vec4D_Vector q(p);
  if (q.size() < 2) return q;
  Poincare cms(q[0] + q[1]);
  for (Vec4D &v : q) cms.Boost(v);
  if (sqr(q[0][1]) + sqr(q[0][2]) > 0. || q[0][3] < 0.) {
    const Poincare rot(q[0], Vec4D(0., 0., 0., 1.));
    Vec4D a(q[0]), b(q[0]);
    rot.Rotate(a);
    rot.RotateBack(b);
    const bool fwd(sqr(a[1]) + sqr(a[2]) <= sqr(b[1]) + sqr(b[2]));
    for (Vec4D &v : q) { if (fwd) rot.Rotate(v); else rot.RotateBack(v); }
  }
  q[0] = Vec4D(q[0][0], 0., 0.,  Vec3D(q[0]).Abs());
  q[1] = Vec4D(q[1][0], 0., 0., -Vec3D(q[1]).Abs());
  return q;
}

inline Vec4D_Vector CanonicalBeamFrame(const Vec4D_Vector &p)
{
  Vec4D_Vector q(BeamRestFrameOnZ(p));
  // fixed generic rotation (z-y-z Euler angles 0.3, 0.7, 1.1)
  static const double ca(cos(0.3)), sa(sin(0.3)), cb(cos(0.7)), sb(sin(0.7)),
                      cc(cos(1.1)), sc(sin(1.1));
  for (Vec4D &v : q) {
    double x(v[1]), y(v[2]), z(v[3]);
    double x1(ca*x - sa*y), y1(sa*x + ca*y);
    double x2(cb*x1 + sb*z), z2(-sb*x1 + cb*z);
    v = Vec4D(v[0], cc*x2 - sc*y1, sc*x2 + cc*y1, z2);
  }
  return q;
}

/*
  YFS: VIRTUAL_CHECK's second frame: BeamRestFrameOnZ under a fixed generic
  rotation different from CanonicalBeamFrame's.
*/
inline Vec4D_Vector VirtualCheckFrame(const Vec4D_Vector &p)
{
  Vec4D_Vector q(BeamRestFrameOnZ(p));
  static const double ca(cos(1.9)), sa(sin(1.9)), cb(cos(2.3)), sb(sin(2.3)),
                      cc(cos(0.4)), sc(sin(0.4));
  for (Vec4D &v : q) {
    double x(v[1]), y(v[2]), z(v[3]);
    double x1(ca*x - sa*y), y1(sa*x + ca*y);
    double x2(cb*x1 + sb*z), z2(-sb*x1 + cb*z);
    v = Vec4D(v[0], cc*x2 - sc*y1, sc*x2 + cc*y1, z2);
  }
  return q;
}

template <typename Get>
inline void HardestBetas(const YFS::Photon_Vector &ph, Get get,
                         double &h1, double &h2) {
  std::vector<const YFS::Photon *> s;
  s.reserve(ph.size());
  for (const YFS::Photon &k : ph) s.push_back(&k);
  std::sort(s.begin(), s.end(),
            [](const YFS::Photon *a, const YFS::Photon *b) {
              return a->E() > b->E();
            });
  h1 = s.empty() ? 0. : get(*s[0]);
  h2 = h1 + (s.size() < 2 ? 0. : get(*s[1]));
}

#endif
