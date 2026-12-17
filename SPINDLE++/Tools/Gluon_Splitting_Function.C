#include "SPINDLE++/Tools/Gluon_Splitting_Function.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"

using namespace SPINDLE;
using namespace ATOOLS;

Gluon_Splitting_Function::Gluon_Splitting_Function() : m_t0(0.) {}

void Gluon_Splitting_Function::Init() {
  m_t0 = hadpars->Get("gluon_t0");
}

double Gluon_Splitting_Function::Lorentz(const double & z,const double & y,
                                         const double & mui2,
                                         const double & muj2,
                                         const double & muk2) {
  if (z<=0. || z>=1. || y<=0. || y>=1.) return 0.;
  if (mui2==0. && muj2==0. && muk2==0.) return Massless(z);
  double fac = 1.-mui2-muj2-muk2;
  double viji = sqr(fac*y)-4.*mui2*muj2;
  double vijk = sqr(2.*muk2+fac*(1.-y))-4.*muk2;
  if (viji<0. || vijk<0.) return 0.;
  viji = sqrt(viji)/(fac*y+2.*mui2);
  vijk = sqrt(vijk)/(fac*(1.-y));
  if (vijk<=0.) return 0.;
  double frac = (2.*mui2+fac*y)/(2.*(mui2+muj2+fac*y));
  double zm = frac*(1.-viji*vijk), zp = frac*(1.+viji*vijk);
  double massive = 1./vijk*(1.-2.*(z*(1.-z)-zp*zm));
  massive *= 1./(fac+(mui2+muj2)/y);
  return Max(massive,0.);
}

double Gluon_Splitting_Function::operator()(const double & z,const double & y,
                                            const double & mui2,
                                            const double & muj2,
                                            const double & muk2) const {
  return Lorentz(z,y,mui2,muj2,muk2)*JFF(y,mui2,muj2,muk2);
}

double Gluon_Splitting_Function::operator()(const double & z,const double & y,
                                            const double & mui2,
                                            const double & muj2,
                                            const double & muk2,
                                            const double & kt2,
                                            const double & m2,
                                            const double & eps,
                                            const double & cos2dphi) const {
  /*!
    The azimuthal correlation multiplies the Lorentz factor,

        lor [ 1 - 2 z zb eps cos(2 dphi) kT^2 / ((z^2 + zb^2) kT^2 + m^2) ] ,

    the relative coefficient being that of the helicity-resolved collinear
    kernels (Pair_Kernel): the opposite-helicity channels kT^2 z^2 and
    kT^2 zb^2 interfere with -kT^2 z zb cos(2 dphi) each, against the
    unpolarised (z^2 + zb^2) kT^2 + m^2 that includes the helicity flip.  As
    a factor it carries the dipole normalisation inside lor along with the
    unpolarised part, and the phi average is lor exactly.  The Jacobian
    applies to the product: the phase space does not know the gluon is
    polarised.
  */
  double lor = Lorentz(z,y,mui2,muj2,muk2);
  if (lor<=0.) return 0.;
  double jac = JFF(y,mui2,muj2,muk2);
  if (eps<=0.) return lor*jac;
  double denom = (z*z+(1.-z)*(1.-z))*kt2+m2;
  if (denom<=0.) return lor*jac;
  return Max(lor*(1.-2.*z*(1.-z)*eps*cos2dphi*kt2/denom),0.)*jac;
}

std::string Gluon_Splitting_Function::ToString(const Kind & k) {
  switch (k) {
  case Kind::fermion: return "g -> f fbar";
  case Kind::scalar:  return "g -> S S";
  case Kind::vector:  return "g -> V V";
  case Kind::none:    return "none";
  }
  return "?";
}

Gluon_Splitting_Function::Kind
Gluon_Splitting_Function::KindOf(const Flavour & popped) {
  if (popped.IsQuark()) return Kind::fermion;
  if (popped.IsDiQuark())
    return (Spin_Coupling::TwoSpin(popped)==0) ? Kind::scalar : Kind::vector;
  return Kind::none;
}

/*!
  LF_VSS_FF's Lorentz factor times JFF: a gluon into two scalars.

  The massless limit is 1 - 2z(1-z), the same as the fermion pair, and the
  mass enters through vijk and the z+- as it does there -- but with a factor
  vijk rather than 1/vijk and a 4 zp zm rather than 2, which is the whole
  difference between a scalar pair and a fermion one.
*/
double Gluon_Splitting_Function::ScalarPair(const double & z,const double & y,
                                            const double & mui2,
                                            const double & muj2,
                                            const double & muk2) {
  if (z<=0. || z>=1. || y<=0. || y>=1.) return 0.;
  if (mui2==0. && muj2==0. && muk2==0.)
    return Massless(z)*JFF(y,0.,0.,0.,0.);
  double fac = 1.-mui2-muj2-muk2;
  double viji = sqr(fac*y)-4.*mui2*muj2;
  double vijk = sqr(2.*muk2+fac*(1.-y))-4.*muk2;
  if (viji<0. || vijk<0.) return 0.;
  viji = sqrt(viji)/(fac*y+2.*mui2);
  vijk = sqrt(vijk)/(fac*(1.-y));
  double frac = (2.*mui2+fac*y)/(2.*(mui2+muj2+fac*y));
  double zm = frac*(1.-viji*vijk), zp = frac*(1.+viji*vijk);
  double massive = vijk*(1.-2.*(z*(1.-z)-2.*zp*zm));
  double norm = fac+(mui2+muj2)/y;
  if (norm<=0.) return 0.;
  massive /= norm;
  return Max(massive,0.)*JFF(y,mui2,muj2,muk2,0.);
}

/*!
  The two colour orderings of LF_VVV_FF summed: a gluon into two vectors.

  The Lorentz factor is written for massless vectors, so the daughters' own
  masses enter only through JFF and the phase space.  See the header.
*/
double Gluon_Splitting_Function::VectorPair(const double & z,const double & y,
                                            const double & mui2,
                                            const double & muj2,
                                            const double & muk2) {
  if (z<=0. || z>=1. || y<=0. || y>=1.) return 0.;
  double one = 2.*(1./(1.-z+z*y)-1.+z*(1.-z)/2.);
  double two = 2.*(1./(z+y-z*y)-1.+z*(1.-z)/2.);
  if (muk2==0.) return Max(one+two,0.)*JFF(y,mui2,muj2,0.,0.);
  double vijk = sqr(2.*muk2+(1.-muk2)*(1.-y))-4.*muk2;
  if (vijk<0.) return 0.;
  vijk = sqrt(vijk)/((1.-muk2)*(1.-y));
  if (vijk<=0.) return 0.;
  const double kappa = 2./3.;
  double zm = 0.5*(1.-vijk), zp = 0.5*(1.+vijk);
  double corr = (z*(1.-z)/2.-(1.-kappa)*zp*zm/2.-1.)/vijk;
  double pipj = (1.-muk2)*y/2.;
  double pkpj = (1.-muk2)*(1.-y)*(1.-z)/2., pkpi = (1.-muk2)*(1.-y)*z/2.;
  if (pipj<=0. || pkpj<=0. || pkpi<=0.) return 0.;
  double m1 = 2.*(1./(1.-z+z*y)+corr)-muk2/pkpj*pipj/(pipj+pkpj);
  double m2 = 2.*(1./(z+y-z*y)+corr)-muk2/pkpi*pipj/(pipj+pkpi);
  double massive = (m1+m2)/(1.-muk2);
  return Max(massive,0.)*JFF(y,mui2,muj2,muk2,0.);
}

double Gluon_Splitting_Function::operator()(const Flavour & popped,
                                            const double & z,const double & y,
                                            const double & mui2,
                                            const double & muj2,
                                            const double & muk2) const {
  switch (KindOf(popped)) {
  case Kind::fermion: return operator()(z,y,mui2,muj2,muk2);
  case Kind::scalar:  return ScalarPair(z,y,mui2,muj2,muk2);
  case Kind::vector:  return VectorPair(z,y,mui2,muj2,muk2);
  default: break;
  }
  msg_Error()<<METHOD<<": "<<popped<<" is neither a quark nor a diquark, so "
             <<"it has no pair-creation kernel here.\n";
  return 0.;
}

double Gluon_Splitting_Function::Massless(const double & z) {
  return 1.-2.*z*(1.-z);
}

double Gluon_Splitting_Function::JFF(const double & y,const double & mui2,
                                     const double & muj2,const double & muk2,
                                     const double & muij2) {
  double L = Lambda(1.,muij2,muk2);
  if (L<=0.) return 0.;
  return (1.-y)*sqr(1.-mui2-muj2-muk2)/sqrt(L);
}

double Gluon_Splitting_Function::Lambda(const double & a,const double & b,
                                        const double & c) {
  return a*a+b*b+c*c-2.*(a*b+a*c+b*c);
}

double Gluon_Splitting_Function::KT2(const double & z,const double & t,
                                     const double & m2) {
  if (z<=0. || z>=1.) return -1.;
  return z*(1.-z)*t-m2;
}

double Gluon_Splitting_Function::Virtuality(const double & z,const double & m2,
                                            const double & kt2) {
  if (z<=0. || z>=1.) return -1.;
  return (kt2+m2)/(z*(1.-z));
}

double Gluon_Splitting_Function::T0(const double & z,
                                    const double & mf2) const {
  return mf2+z*(1.-z)*m_t0;
}

double Gluon_Splitting_Function::Propagator(const double & kt2,
                                            const double & z,
                                            const double & mf2) const {
  if (z<=0. || z>=1.) return 0.;
  double d = kt2+T0(z,mf2);
  return (d>0.) ? 1./d : 0.;
}
