/*
   The peel's transverse momentum (peel_kt 1): four-momentum and charge in
   every peel with the remainder above its floor, the kT^2 of the emission
   and of the split against the formation measure, the split's cos 2 phi
   against the gluon's linear polarisation, and the peeled pair's spin along
   its transverse relative axis.  peel_kt 0 is covered by identical.sh.
*/
#include "SPINDLE++/Decays/Cluster_Fission.H"
#include "SPINDLE++/Decays/Peel_Transverse.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include <cstdio>
#include <cmath>

namespace ATOOLS { Random * ran = new Random(31); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;

static int bad = 0;
static void chk(const char * n,bool ok) {
  printf("  %-62s %s\n",n,ok?"ok":"<-- FAILED"); if (!ok) bad++;
}

/*!
  F(k^2) = ln(1 + k^2/a)/ln(1 + U/a) is uniform under the measure.
*/
static double CDF(const double & k2,const double & a,const double & U) {
  return log(1.+k2/a)/log(1.+U/a);
}

/*!
  The split's weight summed over a quark pair's helicities at cos 2 phi;
  each helicity's weight is clipped at zero, so it is not linear in cos 2 phi.
*/
static double QuarkWeight(const Peel_Transverse::Partons & pp,
                          const double & mx2,const double & c2) {
  Pair_Kernel::Pair k;
  k.z = 1.-pp.z; k.kt2 = pp.ks2; k.ma2 = k.mb2 = mx2;
  Pair_Kernel::Parent p;
  p.zc = pp.circ; p.lin = pp.lin; p.cos2dphi = c2;
  double w = 0.;
  for (const auto & s : Pair_Kernel::QuarkStates())
    w += Pair_Kernel::Weight(1,s[0],s[1],k,p);
  return w;
}

/*!
  A peel far above the ceiling: the two kT^2 follow the measure up to
  GLUON_KT2MAX, z_g stays above its cut, and the split's azimuth carries
  the expected <cos 2 phi>.
*/
static void Measure() {
  hadpars->Set("peel_z",1.);
  Peel_Transverse tr; tr.Init();
  hadpars->Set("peel_z",0.);
  const double t0 = hadpars->Get("gluon_t0"), U = hadpars->Get("gluon_kt2max");
  Peel_Transverse::Peel p;
  p.n = Vec3D(0.,0.,1.); p.M = 50.; p.eplus = 50.; p.s = 1.; p.zh = 0.5;
  p.mh = 0.14; p.R = 0.3; p.zc = 0.02; p.popped = Flavour(kf_d);
  p.mx = hadpars->KinMass(p.popped); p.me = 0.;
  Proto_Particle end(Flavour(kf_u),Vec4D(25.,0.,0.,25.));
  end.SetCurrentMass(0.);
  const int N = 40000;
  double ug = 0., us = 0., c2 = 0., c2exp = 0.;
  int nchain = 0, nlin = 0, ncut = 0, nq1 = 0, nq2 = 0;
  for (int i=0;i<N;i++) {
    end.SetHelicity(1);
    Peel_Transverse::Partons pp;
    if (!tr.Draw(&end,p,pp) || !pp.chain) continue;
    nchain++;
    if (pp.zg<p.zc-1.e-12 || pp.zg>1.+1.e-12) ncut++;
    const double fg = CDF(pp.kg2,pp.zg*(1.-pp.zg)*t0,U);
    const double fs = CDF(pp.ks2,p.mx*p.mx+pp.z*(1.-pp.z)*t0,U);
    ug += fg; us += fs;
    if (fs<0.25) nq1++;
    if (fg<0.25) nq2++;
    if (!(pp.lin>0.)) continue;
    nlin++;
    double num = 0., den = 0.;
    for (int j=0;j<64;j++) {
      const double c = cos(2.*M_PI*(j+0.5)/64.);
      const double w = QuarkWeight(pp,p.mx*p.mx,c);
      num += c*w; den += w;
    }
    c2exp += num/den;
    c2 += cos(2.*pp.dphi);
  }
  ug /= nchain; us /= nchain; c2 /= Max(nlin,1); c2exp /= Max(nlin,1);
  printf("  %d chains: <F(kg2)> %.4f, <F(ks2)> %.4f, F<1/4: %.4f %.4f\n",
         nchain,ug,us,double(nq2)/nchain,double(nq1)/nchain);
  chk("every draw makes a chain far above the ceiling",nchain==N);
  chk("z_g between its cut and 1",ncut==0);
  chk("emission kT^2 follows the measure (<F> = 1/2 within 0.01)",
      std::fabs(ug-0.5)<0.01 && std::fabs(double(nq2)/nchain-0.25)<0.01);
  chk("split kT^2 follows the measure (<F> = 1/2 within 0.01)",
      std::fabs(us-0.5)<0.01 && std::fabs(double(nq1)/nchain-0.25)<0.01);
  printf("  %d with linear polarisation: <cos 2 dphi> %.4f, expected %.4f\n",
         nlin,c2,c2exp);
  //! 3 sigma, with var(cos 2 phi) close to 1/2
  chk("the split's cos 2 phi as the polarised kernels say, and negative",
      nlin>N/2 && c2exp<-0.01 && std::fabs(c2-c2exp)<3./sqrt(2.*nlin));
}

//! the same with linear_gluon_polarisation off: a flat azimuth
static void Flat() {
  hadpars->Set("linear_gluon_polarisation",0.);
  hadpars->Set("peel_z",1.);
  Peel_Transverse tr; tr.Init();
  hadpars->Set("peel_z",0.);
  Peel_Transverse::Peel p;
  p.n = Vec3D(0.,0.,1.); p.M = 50.; p.eplus = 50.; p.s = 1.; p.zh = 0.5;
  p.mh = 0.14; p.R = 0.3; p.zc = 0.02; p.popped = Flavour(kf_d);
  p.mx = hadpars->KinMass(p.popped); p.me = 0.;
  Proto_Particle end(Flavour(kf_u),Vec4D(25.,0.,0.,25.));
  double c2 = 0.; int n = 0;
  for (int i=0;i<20000;i++) {
    end.SetHelicity(1);
    Peel_Transverse::Partons pp;
    if (!tr.Draw(&end,p,pp)) continue;
    c2 += cos(2.*pp.dphi); n++;
  }
  hadpars->Set("linear_gluon_polarisation",1.);
  printf("  linear polarisation off: <cos 2 dphi> %.4f over %d\n",c2/n,n);
  chk("without linear polarisation the azimuth is flat",std::fabs(c2/n)<0.02);
}

/*!
  Peels of a u dbar cluster at rest, u along +z with helicity +1: momentum,
  charge and the remainder's floor in every peel, a transverse momentum in
  most, and with 3P0 pairs a pseudoscalar's daughter polarised as the end's
  projection on the pair's relative axis, <b.n> = <(r.n)^2>.
*/
static void Peels(const double & zmode,const double & model,const int & N) {
  hadpars->Set("peel_kt",1.); hadpars->Set("peel_z",zmode);
  hadpars->Set("pair_spin_model",model);
  Cluster_Fission peel; peel.Init();
  Double_Transitions * dt(hadpars->GetDoubleTransitions());
  int npeel = 0, nmom = 0, nq = 0, nthr = 0, nkt = 0, nps = 0;
  double bn = 0., rn2 = 0.;
  for (int i=0;i<N;i++) {
    Proto_Particle * a = new Proto_Particle(Flavour(kf_u),Vec4D(2.5,0.,0.,2.5));
    Proto_Particle * b = new Proto_Particle(Flavour(kf_d,true),
                                            Vec4D(2.5,0.,0.,-2.5));
    a->SetCurrentMass(0.); b->SetCurrentMass(0.);
    a->SetHelicity(1);
    Cluster cl(a,b);
    const Vec4D P = cl.Momentum();
    const int q0 = a->Flavour().IntCharge()+b->Flavour().IntCharge();
    std::list<Cluster *> out;
    std::list<Proto_Particle *> hadrons;
    if (!peel.PeelOnce(&cl,out,hadrons)) { delete a; delete b; continue; }
    npeel++;
    Cluster * r = out.front();
    Proto_Particle * h = hadrons.front();
    const Vec4D dP = P-r->Momentum()-h->Momentum();
    if (Vec3D(dP).Abs()+std::fabs(dP[0])>1.e-9) nmom++;
    const int q = h->Flavour().IntCharge()+(*r)[0]->Flavour().IntCharge()+
                  (*r)[1]->Flavour().IntCharge();
    if (q!=q0) nq++;
    const double R = dt->GetLightestMass(OrderedPair((*r)[0]->Flavour(),
                                                     (*r)[1]->Flavour()));
    if (sqrt(Max(r->Momentum().Abs2(),0.))<R-1.e-9) nthr++;
    if (sqrt(sqr(h->Momentum()[1])+sqr(h->Momentum()[2]))>1.e-6) nkt++;
    Proto_Particle * d = (*r)[0];
    const long kf = labs(long(h->Flavour().Kfcode()));
    const bool ps = kf<1000 && kf%10==1 && h->Flavour().IntSpin()==0;
    if (ps && d->Spin().HasHelicity()) {
      nps++;
      const double rn = d->Spin().Axis()[2];
      bn += d->Spin().Helicity()*rn; rn2 += rn*rn;
    }
    delete (*r)[0]; delete (*r)[1]; delete r; delete h;
  }
  hadpars->Set("peel_kt",0.); hadpars->Set("peel_z",0.);
  hadpars->Set("pair_spin_model",0.);
  printf("  peel_z %.0f, pair_spin_model %.0f: %d peels, momentum off %d,"
         " charge off %d, below floor %d, with kT %d\n",zmode,model,npeel,nmom,
         nq,nthr,nkt);
  chk("peel_kt 1 keeps four-momentum and charge, the remainder above R",
      npeel>N*5/6 && nmom==0 && nq==0 && nthr==0);
  chk("most peels carry a transverse momentum",nkt>npeel/2);
  if (model!=1.) return;
  bn /= Max(nps,1); rn2 /= Max(nps,1);
  const double err = 3./sqrt(Max(nps,1));
  printf("  %d pseudoscalar peels: <b.n> %.4f, <(r.n)^2> %.4f, 3 sigma %.4f\n",
         nps,bn,rn2,err);
  chk("3P0 pseudoscalar peel: the daughter's spin along r is the end's",
      nps>1000 && std::fabs(bn-rn2)<err);
  if (zmode==1.) chk("the pair's axis leaves the end's axis",rn2<0.999);
}

/*!
  peel_z 1 against 2 for a u dbar cluster of mass M at rest, at kT = 0:
  with peel_z 2 the remainder's flavour keeps zeta = 1 - z >= m_x/M in
  every peel (massless ends, s = 1), and each peel takes less of the
  cluster's mass squared, <ln 1/(1-z)> = <ln M^2/M'^2> for light hadrons.
*/
static void ZetaCut(const double & M) {
  double step[3] = {0.,0.,0.};
  for (const double zmode : {1.,2.}) {
    hadpars->Set("peel_z",zmode);
    Cluster_Fission peel; peel.Init();
    hadpars->Set("peel_z",0.);
    int n = 0, ncut = 0;
    double zs = 0., ls = 0.;
    for (int i=0;i<20000;i++) {
      Proto_Particle * a = new Proto_Particle(Flavour(kf_u),Vec4D(M/2.,0.,0.,M/2.));
      Proto_Particle * b = new Proto_Particle(Flavour(kf_d,true),
                                              Vec4D(M/2.,0.,0.,-M/2.));
      a->SetCurrentMass(0.); b->SetCurrentMass(0.);
      Cluster cl(a,b);
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!peel.PeelOnce(&cl,out,hadrons)) { delete a; delete b; continue; }
      Cluster * r = out.front();
      Proto_Particle * h = hadrons.front();
      const double z = (h->Momentum()[0]+h->Momentum()[3])/M;
      const double zc = hadpars->DressMass((*r)[0]->Flavour())/M;
      if (zmode==2. && 1.-z<zc-1.e-9) ncut++;
      n++; zs += z; ls += -log(1.-z);
      delete (*r)[0]; delete (*r)[1]; delete r; delete h;
    }
    step[int(zmode)] = ls/Max(n,1);
    printf("  M = %.1f, peel_z %.0f: %d peels, <z> %.3f, <ln 1/(1-z)> %.3f\n",
           M,zmode,n,zs/Max(n,1),ls/Max(n,1));
    if (zmode==2.) chk("peel_z 2: zeta at least m_x/e+ in every peel",
                       n>15000 && ncut==0);
  }
  chk("peel_z 2 takes less mass per peel than peel_z 1",step[2]<step[1]-0.05);
}

int main() {
  for (const double M : {1.9,3.0}) ZetaCut(M);
  Measure();
  Flat();
  for (const double zmode : {1.,2.,0.}) Peels(zmode,0.,3000);
  Peels(1.,1.,20000);
  printf(bad ? "\n  %d FAILED\n" : "\n  all ok\n",bad);
  return bad ? 1 : 0;
}
