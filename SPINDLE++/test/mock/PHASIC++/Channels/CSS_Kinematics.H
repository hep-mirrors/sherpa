#ifndef MOCK_PHASIC_CSS_Kinematics_H
#define MOCK_PHASIC_CSS_Kinematics_H
/*!
  The final-final dipole map, copied verbatim from Sherpa's
  PHASIC++/Channels/CSS_Kinematics.C.

  Not a stand-in: SPINDLE calls the real one, and a mock that approximated it
  would make every test of Splitting_Kinematics a test of the approximation.
  The four functions here are the FF subset -- LT, ComputePhi,
  ConstructFFDipole and its inverse ClusterFFDipole -- and nothing else of that
  file is needed.

  It has to track the original.  If Sherpa's FF map changes and this does not,
  the harness will agree with itself and disagree with the run.
*/
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include <cmath>

namespace PHASIC {
  using namespace ATOOLS;

  struct Kin_Args {
    double m_y, m_z, m_phi, m_mk2, m_x;
    ATOOLS::Vec4D m_pi, m_pj, m_pk;
    int m_mode, m_stat;
    inline Kin_Args(const double &y=0.0,const double &z=0.0,
                    const double &phi=0.0,const int mode=0,
                    const int stat=-1):
      m_y(y), m_z(z), m_phi(phi), m_mk2(-1.0), m_x(0.0),
      m_mode(mode), m_stat(stat) {}
  };

  inline Vec4D LT(const Vec4D &a,const Vec4D &b,const Vec4D &c)
  {
    double t(a[1]*b[2]*c[3]+a[2]*b[3]*c[1]+a[3]*b[1]*c[2]
  	   -a[1]*b[3]*c[2]-a[3]*b[2]*c[1]-a[2]*b[1]*c[3]);
    double x(-a[0]*b[2]*c[3]-a[2]*b[3]*c[0]-a[3]*b[0]*c[2]
  	   +a[0]*b[3]*c[2]+a[3]*b[2]*c[0]+a[2]*b[0]*c[3]);
    double y(-a[1]*b[0]*c[3]-a[0]*b[3]*c[1]-a[3]*b[1]*c[0]
  	   +a[1]*b[3]*c[0]+a[3]*b[0]*c[1]+a[0]*b[1]*c[3]);
    double z(-a[1]*b[2]*c[0]-a[2]*b[0]*c[1]-a[0]*b[1]*c[2]
  	   +a[1]*b[0]*c[2]+a[0]*b[2]*c[1]+a[2]*b[1]*c[0]);
    return Vec4D(t,-x,-y,-z);
  }

  inline double ComputePhi(Vec4D pijt,Vec4D pkt,Vec4D pi)
  {
    Vec4D n_perp(0.0,cross(Vec3D(pijt),Vec3D(pkt)));
    if (n_perp.PSpat2()<=rpa->gen.SqrtAccu()) {
      msg_IODebugging()<<"Set fixed n_perp\n";
      n_perp=Vec4D(0.0,1.0,1.0,0.0);
      Poincare zrot(pijt,Vec4D::ZVEC);
      zrot.RotateBack(n_perp);
    }
    n_perp*=1.0/n_perp.PSpat();
    Vec4D l_perp(LT(pijt,pkt,n_perp));
    l_perp*=1.0/sqrt(dabs(l_perp.Abs2()));
    double cp(-pi*n_perp), sp(-pi*l_perp), phi(atan(sp/cp));
    return cp<0.0?phi+M_PI:(sp>0.0?phi:phi+2.0*M_PI);
  }

  inline int ConstructFFDipole
  (const double &mi2,const double &mj2,const double &mij2,
   const double &mk2,const Vec4D &pij,const Vec4D &pk,Kin_Args &ffp)
  {
    Vec4D n_perp(0.0,cross(Vec3D(pij),Vec3D(pk)));
    if (n_perp.PSpat2()<=rpa->gen.SqrtAccu()) {
      msg_IODebugging()<<"Set fixed n_perp\n";
      n_perp=Vec4D(0.0,1.0,1.0,0.0);
      Poincare zrot(pij,Vec4D::ZVEC);
      zrot.RotateBack(n_perp);
    }
    n_perp*=1.0/n_perp.PSpat();
    Vec4D l_perp(LT(pij,pk,n_perp));
    l_perp*=1.0/sqrt(dabs(l_perp.Abs2()));
    Vec4D Q(pij+pk);
    double Q2(Q.Abs2()), sij(ffp.m_y*(Q2-mk2)+(1.0-ffp.m_y)*(mi2+mj2));
    double po(sqr(Q2-mij2-mk2)-4.0*mij2*mk2);
    double pn(sqr(Q2-sij-mk2)-4.0*sij*mk2);
    if (po<0.0 || pn<0.0) {
      msg_IODebugging()<<METHOD<<"(): Kinematics does not fit."<<std::endl;
      return -1;
    }
    double ecm(Q2-sij-mk2);
    po=Sign(ecm)*sqrt(po);
    pn=Sign(ecm)*sqrt(pn);
    double gam(0.5*(ecm+pn));
    double zt(ecm/pn*(ffp.m_z-mk2/gam*(sij+mi2-mj2)/ecm));
    double ktt(sij*zt*(1.0-zt)-(1.0-zt)*mi2-zt*mj2);
    if (ktt<0.0) {
      msg_IODebugging()<<METHOD<<"(): Invalid kinematics."<<std::endl;
      return -1;
    }
    ktt=sqrt(ktt);
    ffp.m_pk=pn/po*(pk-(Q2-mij2+mk2)/(2.0*Q2)*Q)+(Q2-sij+mk2)/(2.0*Q2)*Q;
    ffp.m_pj=Q-ffp.m_pk;
    ffp.m_pi=ktt*sin(ffp.m_phi)*l_perp;
    ffp.m_pi+=ktt*cos(ffp.m_phi)*n_perp+zt/pn*(gam*ffp.m_pj-sij*ffp.m_pk)+
      (mi2+ktt*ktt)/zt/pn*(ffp.m_pk-mk2/gam*ffp.m_pj);
    ffp.m_pj=Q-ffp.m_pk-ffp.m_pi;
    return 1;
  }

  inline Kin_Args ClusterFFDipole
  (const double &mi2,const double &mj2,const double &mij2,
   const double &mk2,const Vec4D &pi,const Vec4D &pj,
   const Vec4D &pk,const int mode)
  {
    double pipj(pi*pj), pipk(pi*pk), pjpk(pj*pk);
    double yijk(pipj/(pipj+pipk+pjpk)), zi(pipk/(pipk+pjpk));
    double sij((pi+pj).Abs2()), Q2((pi+pj+pk).Abs2());
    double po(sqr(Q2-mij2-mk2)-4.0*mij2*mk2);
    double pn(sqr(Q2-sij-mk2)-4.0*sij*mk2);
    if (pn<0.0 || po<0.0) {
      msg_IODebugging()<<METHOD<<"(): Invalid kinematics."<<std::endl;
      return Kin_Args();
    }
    Vec4D Q(pi+pj+pk);
    Kin_Args res(yijk,zi,0.0,(mode&4)?1:0,1);
    res.m_pk=sqrt(po/pn)*(pk-(Q*pk)/Q2*Q)+(Q2+mk2-mij2)/(2.0*Q2)*Q;
    res.m_pi=Q-res.m_pk;
    if (res.m_pi[0]<0.0 || res.m_pk[0]*pk[0]<0.0) {
      msg_IODebugging()<<METHOD<<"(): Invalid kinematics."<<std::endl;
      return Kin_Args();
    }
    if (mode&1) res.m_phi=ComputePhi(res.m_pi,res.m_pk,pi);
    return res;
  }

}
#endif
