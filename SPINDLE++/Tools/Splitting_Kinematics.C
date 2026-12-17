#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "ATOOLS/Math/MathTools.H"

using namespace SPINDLE;
using namespace ATOOLS;
using namespace PHASIC;

double Splitting_Kinematics::Y(const double & Q2,const double & kt2,
                               const double & z,const double & mi2,
                               const double & mj2,const double & mk2) {
  if (z<=0. || z>=1. || Q2<=mi2+mj2+mk2) return -1.;
  return (kt2/(z*(1.-z))+(1.-z)/z*mi2+z/(1.-z)*mj2)/(Q2-mi2-mj2-mk2);
}

double Splitting_Kinematics::KT2(const double & Q2,const double & y,
                                 const double & z,const double & mi2,
                                 const double & mj2,const double & mk2) {
  double pipj = (Q2-mi2-mj2-mk2)*y;
  return pipj*z*(1.-z)-sqr(1.-z)*mi2-sqr(z)*mj2;
}

bool Splitting_Kinematics::Split(const Vec4D & pij,const Vec4D & pk,
                                 const double & mij2,const double & mi2,
                                 const double & mj2,const double & mk2,
                                 const double & kt2,const double & z,
                                 const double & phi,
                                 Vec4D & pi,Vec4D & pj,Vec4D & pknew) const {
  double Q2 = (pij+pk).Abs2();
  double y = Y(Q2,kt2,z,mi2,mj2,mk2);
  if (y<0.) return false;
  Kin_Args ff(y,z,phi);
  if (ConstructFFDipole(mi2,mj2,mij2,mk2,pij,pk,ff)<0) return false;
  pi = ff.m_pi; pj = ff.m_pj; pknew = ff.m_pk;
  return true;
}

bool Splitting_Kinematics::Cluster(const Vec4D & pi,const Vec4D & pj,
                                   const Vec4D & pk,
                                   const double & mi2,const double & mj2,
                                   const double & mij2,const double & mk2,
                                   Vec4D & pij,Vec4D & pknew,
                                   double & y,double & z) const {
  Kin_Args ff = ClusterFFDipole(mi2,mj2,mij2,mk2,pi,pj,pk,1);
  if (ff.m_stat<0) return false;
  pij = ff.m_pi; pknew = ff.m_pk;
  y = ff.m_y; z = ff.m_z;
  return true;
}
