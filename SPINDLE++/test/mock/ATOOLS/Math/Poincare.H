#ifndef MOCK_POINCARE_H
#define MOCK_POINCARE_H
#include <cmath>
#include "ATOOLS/Math/Vector.H"
namespace ATOOLS {
  /*!
    Mirrors Sherpa's ATOOLS::Poincare: the boost vector is normalised by the
    mass, m_vec = v / v.Mass().  That is singular for a light-like or
    nearly-light-like argument -- which my earlier beta = p/E mock hid
    completely, because beta -> 1 stays finite.
  */
  class Poincare {
    Vec4D m_vec; bool m_triv;
    Vec3D m_a, m_b, m_axis; double m_ct=1., m_st=0.; bool m_rot=false;
  public:
    //! default-constructible, as ATOOLS::Poincare is (it defaults to the
    //! unit vector), which AdjustMomenta relies on
    Poincare() : m_vec(Vec4D(1.,0.,0.,0.)), m_triv(true) {}
    Poincare(const Vec4D & v) {
      double m2(v.Abs2());
      m_triv = (m2<=0.);
      if (m_triv) { m_vec = Vec4D(1.,0.,0.,0.); return; }
      m_vec = (1./std::sqrt(m2))*v;
    }
    /*!
      The rotation constructor, as ATOOLS has it: Poincare(v1,v2) builds the
      rotation taking v1's direction onto v2's, and Rotate/RotateBack apply it.

      It was the identity, stated as such, which was enough while nothing did
      anything with it.  It is not enough now: ConstructFFDipole falls back on
      a rotated n_perp when the dipole is exactly back to back, and an identity
      there leaves the transverse basis wrong -- which showed up as daughters
      off their masses by 1e-7 and a round trip that lost y and z at 1e-8.
      A stub that returns the wrong answer quietly is worse than one that
      refuses, so this is now the real Rodrigues rotation about a x b.
    */
    Poincare(const Vec4D & v1,const Vec4D & v2,int mode=0)
      : m_vec(Vec4D(1.,0.,0.,0.)), m_triv(true) {
      (void)mode;
      Vec3D a(v1), b(v2);
      double aa(a.Abs()), ba(b.Abs());
      if (aa<1.e-12 || ba<1.e-12) return;
      m_a = a/aa; m_b = b/ba;
      m_ct = m_a*m_b;
      m_axis = cross(m_a,m_b);
      double sa(m_axis.Abs());
      m_rot = (sa>1.e-12);
      if (m_rot) m_axis = m_axis/sa;
      m_st = sa;
    }
    //! Rodrigues: v cos t + (n x v) sin t + n (n.v)(1 - cos t)
    void Rotate(Vec4D & v) const {
      if (!m_rot) return;
      Vec3D x(v);
      Vec3D r(m_ct*x+m_st*cross(m_axis,x)+(1.-m_ct)*(m_axis*x)*m_axis);
      v = Vec4D(v[0],r);
    }
    void RotateBack(Vec4D & v) const {
      if (!m_rot) return;
      Vec3D x(v);
      Vec3D r(m_ct*x-m_st*cross(m_axis,x)+(1.-m_ct)*(m_axis*x)*m_axis);
      v = Vec4D(v[0],r);
    }
    void Boost(Vec4D & vin) const {              // into the rest frame
      if (m_triv) return;
      double v0(m_vec[0]*vin[0]-Vec3D(m_vec)*Vec3D(vin));
      double c1((vin[0]+v0)/(m_vec[0]+1.));
      vin = Vec4D(v0,Vec3D(vin)-c1*Vec3D(m_vec));
    }
    void BoostBack(Vec4D & vin) const {          // out of the rest frame
      if (m_triv) return;
      double v0(m_vec[0]*vin[0]+Vec3D(m_vec)*Vec3D(vin));
      double c1((vin[0]+v0)/(m_vec[0]+1.));
      vin = Vec4D(v0,Vec3D(vin)+c1*Vec3D(m_vec));
    }
  };
}
#endif
