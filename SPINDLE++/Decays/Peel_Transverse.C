#include "SPINDLE++/Decays/Peel_Transverse.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Emission_Polarisation.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"

using namespace SPINDLE;
using namespace ATOOLS;

Peel_Transverse::Partons::Partons() :
  zg(0.), z(0.), kg2(0.), ks2(0.), circ(0.), lin(0.), dphi(0.), fnew(3),
  chain(false) {}

Peel_Transverse::Peel_Transverse() :
  m_t0(1.), m_kt2max(4.), m_pair3p0kt2(1.), m_zmode(0), m_pairmodel(0),
  m_trials(50), m_entangle(true) {}

void Peel_Transverse::Init() {
  m_t0          = hadpars->Get("gluon_t0");
  m_kt2max      = hadpars->Get("gluon_kt2max");
  m_pair3p0kt2  = hadpars->Get("pair_3p0_kt2");
  m_zmode       = hadpars->Option("peel_z");
  m_pairmodel   = hadpars->Option("pair_spin_model");
  m_trials      = hadpars->Option("fission_trials");
  m_entangle    = hadpars->Switch("pair_entanglement");
}

/*!
  (1 - z)(z M^2 - m_h^2 - k^2) >= z(R^2 + k^2), solved for k^2.
*/
double Peel_Transverse::KT2Max(const Peel & p) {
  return (1.-p.zh)*(p.zh*p.M*p.M-p.mh*p.mh)-p.zh*p.R*p.R;
}

/*!
  By inverse transform, as Gluon_Splitter::DrawKT2.
*/
double Peel_Transverse::DrawKT2(const double & a,const double & U) const {
  const double u = m_kt2max>0. ? Min(m_kt2max,U) : U;
  if (!(u>0.)) return 0.;
  if (a<=0.) return u*ran->Get();
  return a*(pow(1.+u/a,ran->Get())-1.);
}

/*!
  g(zeta) = int dz/z P(z) over this range (the note's two-step density), so
  z at fixed zeta follows P(z) = z^2 + (1-z)^2 there, bounded by 1.
*/
double Peel_Transverse::DrawZ(const double & zeta,const double & zc) {
  const double lo = zeta, hi = Min(1.,zeta/Max(zc,1.e-12));
  if (!(hi>lo)) return lo;
  for (int trial=0;trial<1000;trial++) {
    const double z = lo+(hi-lo)*ran->Get();
    if (ran->Get()<z*z+sqr(1.-z)) return z;
  }
  return 0.5*(lo+hi);
}

/*!
  p^- = (m^2 + kt^2)/p^+, and E, p_n their half sum and difference.
*/
Vec4D Peel_Transverse::LightCone(const double & pp,const Vec3D & kt,
                                 const double & m2,const Vec3D & n) {
  const double pm = (m2+kt*kt)/Max(pp,1.e-12);
  return Vec4D(0.5*(pp+pm),0.5*(pp-pm)*n+kt);
}

/*!
  e1 perpendicular to n and to an event axis it is not close to, e2 = n x e1.
*/
void Peel_Transverse::Frame(const Vec3D & n,Vec3D & e1,Vec3D & e2) {
  e1 = cross(n,Vec3D(1.,0.,0.));
  if (e1.Abs()<1.e-6) e1 = cross(n,Vec3D(0.,1.,0.));
  e1 = e1/e1.Abs();
  e2 = cross(n,e1);
}

/*!
  The partner, slot a, carries 1 - z of the gluon; the interference term is
  symmetric in z.
*/
double Peel_Transverse::SplitWeight(const int & s2,const Partons & pp,
                                    const double & mx2,const double & c2) {
  Pair_Kernel::Pair k;
  k.z = 1.-pp.z; k.kt2 = pp.ks2; k.ma2 = k.mb2 = mx2;
  Pair_Kernel::Parent par;
  par.zc = pp.circ; par.lin = pp.lin; par.cos2dphi = c2;
  double w = 0.;
  if (s2==1) {
    for (const auto & s : Pair_Kernel::QuarkStates())
      w += Pair_Kernel::Weight(1,s[0],s[1],k,par);
    return w;
  }
  for (const auto & s : Pair_Kernel::States())
    w += Pair_Kernel::Weight(2,s[0],s[1],k,par);
  return w+Pair_Kernel::Weight(2,0,0,k,par);
}

/*!
  The envelope is the larger weight at cos 2 phi = +-1: each helicity's
  weight is linear in cos 2 phi or clipped at zero, so the sum is convex.
*/
double Peel_Transverse::DrawDphi(const Peel & p,const Partons & pp) const {
  const int s2 = Spin_Coupling::TwoSpin(p.popped);
  if (!(pp.lin>0.) || !(pp.ks2>0.) || (s2!=1 && s2!=2))
    return 2.*M_PI*ran->Get();
  const double mx2 = p.mx*p.mx;
  const double env = Max(SplitWeight(s2,pp,mx2,1.),SplitWeight(s2,pp,mx2,-1.));
  if (!(env>0.)) return 2.*M_PI*ran->Get();
  for (int trial=0;trial<1000;trial++) {
    const double dphi = 2.*M_PI*ran->Get();
    if (ran->Get()*env<SplitWeight(s2,pp,mx2,cos(2.*dphi))) return dphi;
  }
  return 2.*M_PI*ran->Get();
}

/*!
  The end keeps 1 - z_g, the light-cone fraction the helicity kernels call
  z.  The linear degree is the one the split uses (Pair_Spin::UsedLinearPol).
*/
double Peel_Transverse::Polarise(const Proto_Particle * end,const Peel & p,
                                 const Vec3D & e1,const Vec3D & e2,
                                 Partons & pp) const {
  Vec3D lpol;
  pp.circ = pp.lin = 0.;
  if (!Emission_Polarisation::Emitted(end,pp.pe,pp.pg,1.-pp.zg,pp.kg2,
                                      p.me*p.me,pp.fnew,pp.circ,lpol))
    return 0.;
  const Vec3D used = Pair_Spin::UsedLinearPol(lpol);
  pp.lin = used.Abs();
  return pp.lin>0. ? atan2(used*e2,used*e1) : 0.;
}

/*!
  k_g at a flat azimuth, then k_s at the polarised azimuth; the hadron's
  k = k_s - z k_g.
*/
bool Peel_Transverse::Trial(const Proto_Particle * end,const Peel & p,
                            const double & kmax2,Partons & pp) const {
  const double zg = pp.zg, z = pp.z, eg = zg*p.eplus;
  pp.kg2 = DrawKT2(zg*zg*p.me*p.me+zg*(1.-zg)*m_t0,kmax2/(z*z));
  const double kg = sqrt(pp.kg2);
  pp.ks2 = DrawKT2(p.mx*p.mx+z*(1.-z)*m_t0,sqr(sqrt(kmax2)+z*kg));
  Vec3D e1, e2; Frame(p.n,e1,e2);
  const double phg = 2.*M_PI*ran->Get();
  const Vec3D kgv = kg*(cos(phg)*e1+sin(phg)*e2);
  pp.pe = LightCone((1.-zg)*p.eplus,-1.*kgv,p.me*p.me,p.n);
  pp.pg = LightCone(eg,kgv,0.,p.n);
  const double phpol = Polarise(end,p,e1,e2,pp);
  pp.dphi = DrawDphi(p,pp);
  const double phs = phpol+pp.dphi;
  const Vec3D ksv = sqrt(pp.ks2)*(cos(phs)*e1+sin(phs)*e2);
  pp.k = ksv-z*kgv;
  if (pp.k*pp.k>kmax2) return false;
  pp.pa = LightCone((1.-z)*eg,(1.-z)*kgv+ksv,p.mx*p.mx,p.n);
  pp.pb = LightCone(z*eg,z*kgv-ksv,p.mx*p.mx,p.n);
  return true;
}

/*!
  The split's measure at the hadron's z, below the ceiling, so no draw is
  repeated.
*/
bool Peel_Transverse::Single(const Peel & p,const double & kmax2,
                             Partons & pp) const {
  pp.ks2 = DrawKT2(p.mx*p.mx+p.zh*(1.-p.zh)*m_t0,kmax2);
  Vec3D e1, e2; Frame(p.n,e1,e2);
  const double phi = 2.*M_PI*ran->Get();
  pp.k = sqrt(pp.ks2)*(cos(phi)*e1+sin(phi)*e2);
  return true;
}

/*!
  zeta = 1 - z_h/s, unfolded into z and z_g = zeta/z, then the trials.
*/
bool Peel_Transverse::Draw(const Proto_Particle * end,const Peel & p,
                           Partons & pp) const {
  pp = Partons();
  const double kmax2 = KT2Max(p);
  if (!(kmax2>0.)) return false;
  if (m_zmode==0) return Single(p,kmax2,pp);
  const double zeta = Max(0.,Min(1.,1.-p.zh/p.s));
  pp.z  = DrawZ(zeta,p.zc);
  pp.zg = pp.z>0. ? zeta/pp.z : 0.;
  if (!(pp.zg>0.) || !(pp.z>0.) || pp.z>=1.) { pp = Partons(); return false; }
  for (int trial=0;trial<m_trials;trial++) {
    if (Trial(end,p,kmax2,pp)) { pp.chain = true; return true; }
  }
  pp = Partons();
  return false;
}

/*!
  k stays in the rest frame, where Build uses it.
*/
void Peel_Transverse::ToLab(const Vec4D & P,Partons & pp) {
  Poincare rest(P);
  rest.BoostBack(pp.pe); rest.BoostBack(pp.pg);
  rest.BoostBack(pp.pa); rest.BoostBack(pp.pb);
}

/*!
  The end's final helicity and the gluon's polarisation, then the pair as
  formation makes it (Pair_Spin::Assign), at the split's kT.
*/
void Peel_Transverse::Prepare(Proto_Particle * end,Proto_Particle * gluon,
                              Proto_Particle * x,Proto_Particle * daughter,
                              const Partons & pp) const {
  if (pp.fnew!=3) end->SetHelicity(pp.fnew);
  gluon->Spin().SetCircular(pp.circ);
  gluon->Spin().SetLinearPol(pp.lin*
                             Emission_Polarisation::PlaneAxis(pp.pe,pp.pg));
  const double ma = sqrt(Max(pp.pa.Abs2(),0.)), mb = sqrt(Max(pp.pb.Abs2(),0.));
  Pair_Spin::Assign(gluon,x,daughter,pp.pa,pp.pb,ma,mb,pp.ks2,m_pairmodel,
                    m_pair3p0kt2,m_entangle);
}
