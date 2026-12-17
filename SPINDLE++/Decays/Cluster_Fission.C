#include "SPINDLE++/Decays/Cluster_Fission.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Constituents.H"
#include "SPINDLE++/Tools/Hadron_Emission.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include <set>

using namespace SPINDLE;
using namespace ATOOLS;

Cluster_Fission::Cluster_Fission() :
  p_stransitions(NULL), p_dtransitions(NULL), m_zmode(0), m_kt(0),
  m_ktwidth(0.35), m_ktmax(1.), m_endmode(0),
  m_spinrot(true), m_lambda(1.), m_delta(1.),
  m_deltaheavy(1.), m_maxtrials(50), m_maxdepth(20) {}

/*!
  The tables, the break-up flavours, the peel's and the fission's settings.
*/
void Cluster_Fission::Init() {
  p_stransitions = hadpars->GetSingleTransitions();
  p_dtransitions = hadpars->GetDoubleTransitions();
  m_flavs   = hadpars->GetConstituents()->BreakFlavours();
  m_spinrot = hadpars->Switch("spin_recoil_rotation");
  m_zmode   = hadpars->Option("peel_z");
  m_kt      = hadpars->Option("peel_kt");
  m_ktwidth = Max(hadpars->Get("peel_kt_width"),0.);
  m_ktmax   = Max(hadpars->Get("peel_kt_max"),0.);
  m_endmode = hadpars->Option("peel_end");
  m_lambda      = hadpars->Get("formation_scale");
  m_spin.Init();
  m_delta      = Max(hadpars->Get("fission_delta"),0.);
  m_deltaheavy = Max(hadpars->Get("fission_delta_heavy"),0.);
  m_maxtrials  = size_t(hadpars->Option("fission_trials"));
  m_maxdepth   = size_t(hadpars->Option("fission_maxdepth"));
}

/*!
  The roots of M^2 z^2 - (M^2 + m^2 - R^2) z + m^2 = 0; between them the
  remainder's mass is at least R.
*/
bool Cluster_Fission::Window(const double & M,const double & m,
                            const double & R,double & zlo,double & zhi) {
  if (M<=m+R || R<0.) return false;
  const double M2 = M*M, b = M2+m*m-R*R;
  const double disc = b*b-4.*M2*m*m;
  if (disc<=0.) return false;
  zlo = (b-sqrt(disc))/(2.*M2);
  zhi = (b+sqrt(disc))/(2.*M2);
  return zlo<zhi && zlo>0. && zhi<1.;
}

/*!
  The splitting function's integral, z - z^2 + 2z^3/3 between the bounds,
  or for the two-step peel the integral of g over the zeta window; with
  peel_z 2 that window starts at the cut, where g is its uncut form.
*/
double Cluster_Fission::Measure(const Candidate & c) const {
  if (m_zmode==0) {
    auto F = [](const double & z) { return z-z*z+2.*z*z*z/3.; };
    return F(c.zhi)-F(c.zlo);
  }
  return c.zeb>c.zea ? G(c.zeb,c.zg)-G(c.zea,c.zg) : 0.;
}

/*!
  zeta = z z_g: the gluon from 1/z_g above its cut zc, its split from
  z^2 + (1-z)^2, so g(zeta) = [F(min(1, zeta/zc)) - F(zeta)]/zeta with
  F(u) = u - u^2 + 2u^3/3, finite at zeta = 0.
*/
double Cluster_Fission::Two(const double & ze,const double & zc) {
  if (ze<zc) return 1./zc-ze/(zc*zc)+2.*ze*ze/(3.*zc*zc*zc)-(1.-ze+2.*ze*ze/3.);
  return 2./(3.*ze)-1.+ze-2.*ze*ze/3.;
}

//! the antiderivative of Two, continuous at zc
double Cluster_Fission::G(const double & ze,const double & zc) {
  auto A = [&zc](const double & x) {
    return x/zc-x*x/(2.*zc*zc)+2.*x*x*x/(9.*zc*zc*zc)-x+x*x/2.-2.*x*x*x/9.;
  };
  if (ze<zc) return A(ze);
  return A(zc)+2./3.*log(ze/zc)-(ze-zc)+(ze*ze-zc*zc)/2.
         -2.*(ze*ze*ze-zc*zc*zc)/9.;
}

/*!
  The hadron's light-cone fraction: from the splitting function in its
  window, or s(1 - zeta) with zeta drawn from g by hit-or-miss against
  min(1/zc, 2/(3 zeta)), flat below zc and flat in ln(zeta) above.
*/
double Cluster_Fission::DrawZ(const Candidate & c,const double & s) const {
  if (m_zmode==0) {
    for (int trial=0;;trial++) {
      const double z = c.zlo+(c.zhi-c.zlo)*ran->Get();
      if (trial>=1000) return z;
      if (ran->Get()<z*z+sqr(1.-z)) return z;
    }
  }
  const double zc = c.zg, a = c.zea, b = c.zeb;
  const double w1 = a<zc ? (Min(b,zc)-a)/zc : 0.;
  const double w2 = b>zc ? 2./3.*log(b/Max(a,zc)) : 0.;
  for (int trial=0;trial<1000;trial++) {
    double ze, env;
    if (ran->Get()*(w1+w2)<w1) { ze = a+(Min(b,zc)-a)*ran->Get(); env = 1./zc; }
    else {
      const double lo = Max(a,zc);
      ze = lo*pow(b/lo,ran->Get()); env = 2./(3.*ze);
    }
    if (ran->Get()*env<Two(ze,zc)) return s*(1.-ze);
  }
  return s*(1.-0.5*(a+b));
}
/*!
  peel_z 1: the gluon's cut z_g >= 2 m_x/e+, zeta free above 0; peel_z 2:
  zeta >= m_x/e+ itself, the gluon then uncut.  In both, zeta's window is
  the hadron's z window seen through z = s(1 - zeta).
*/
void Cluster_Fission::ZetaWindow(Candidate & c,const double & s,
                                const double & eplus) const {
  const double f = m_zmode==2 ? 1. : 2.;
  c.zg  = Min(f*hadpars->DressMass(c.popped)/Max(eplus,1.e-6),1.);
  c.zea = Max(1.-c.zhi/s,m_zmode==2 ? c.zg : 0.);
  c.zeb = Min(1.-c.zlo/s,1.);
}

/*!
  The species list is the single-hadron table of the end and the partner,
  the remainder's threshold the two-hadron table of what is left.
*/
std::vector<Cluster_Fission::Candidate>
Cluster_Fission::Candidates(const Proto_Particle * end,
                           const Proto_Particle * other,
                           const double & M,const double & s,
                           const double & eplus) const {
  std::vector<Candidate> out;
  const Flavour & fe = end->Flavour(), & fo = other->Flavour();
  for (const Flavour & x : m_flavs) {
    const double wp = hadpars->GetConstituents()->TotWeight(x);
    if (!(wp>0.)) continue;
    const Flavour partner = Hadron_Emission::Partner(fe,x);
    const double R =
      p_dtransitions->GetLightestMass(OrderedPair(partner.Bar(),fo));
    Single_Transition_List * stl =
      p_stransitions->Known(OrderedPair(fe,partner));
    if (R<=0. || stl==NULL) continue;
    for (const auto & t : *stl) {
      Candidate c;
      if (!Window(M,t.first.HadMass(),R,c.zlo,c.zhi)) continue;
      c.popped = x; c.partner = partner; c.hadron = t.first; c.rem = R;
      ZetaWindow(c,s,eplus);
      c.weight = wp*t.second*Measure(c);
      if (c.weight>0.) out.push_back(c);
    }
  }
  return out;
}

/*!
  h^+ = zM and h^- = (m_h^2 + k^2)/(zM) along the end's axis n, k
  transverse to it; the remainder P - p_h opened along -n into its two
  constituents.
*/
bool Cluster_Fission::Build(Cluster * cl,Proto_Particle * end,
                           Proto_Particle * other,const Candidate & c,
                           const double & z,const Vec3D & k,
                           Proto_Particle * & hadron,
                           Proto_Particle * & daughter) const {
  const Vec4D P = cl->Momentum();
  const double M = sqrt(Max(P.Abs2(),0.)), mh = c.hadron.HadMass();
  Poincare rest(P);
  Vec4D pe = end->Momentum(); rest.Boost(pe);
  const Vec3D n = Vec3D(pe)/Max(Vec3D(pe).Abs(),1.e-12);
  const double hp = z*M, hm = (mh*mh+k*k)/(z*M);
  const Vec4D ph(0.5*(hp+hm),0.5*(hp-hm)*n+k);
  const double md = hadpars->KinMass(c.partner.Bar());
  Vec4D pd, po;
  if (!Open(Vec4D(M,0.,0.,0.)-ph,n,md,other->CurrentMass(),pd,po))
    return false;
  Vec4D phl = ph;
  rest.BoostBack(phl); rest.BoostBack(pd); rest.BoostBack(po);
  hadron = new Proto_Particle(c.hadron,phl);
  hadron->SetPosition(end->Position());
  daughter = new Proto_Particle(c.partner.Bar(),pd);
  daughter->SetCurrentMass(md);
  daughter->SetPosition(end->Position());
  daughter->SetSmearVariance(end->SmearVariance());
  Spin_Transport::Move(other,po,P,m_spinrot);
  return true;
}

/*!
  Back to back along n in the remainder's rest frame, the daughter on the
  peeled end's side.
*/
bool Cluster_Fission::Open(const Vec4D & pr,const Vec3D & n,const double & md,
                          const double & mo,Vec4D & pd,Vec4D & po) {
  const double Mr = sqrt(Max(pr.Abs2(),0.));
  if (Mr<=md+mo) return false;
  const double q = sqrt((Mr*Mr-sqr(md+mo))*(Mr*Mr-sqr(md-mo)))/(2.*Mr);
  pd = Vec4D(sqrt(q*q+md*md),q*n);
  po = Vec4D(sqrt(q*q+mo*mo),-q*n);
  Poincare rrest(pr);
  rrest.BoostBack(pd);
  rrest.BoostBack(po);
  return true;
}

/*!
  peel_end 0, inside-out: the end that hadronises first, as the slowest gluon
  is split first in formation.  1: either end at 50/50.  2: end 0 with
  probability gamma_1/(gamma_0 + gamma_1), so the slower end is favoured by
  the ratio of the two and a back-to-back cluster peels from either end.
*/
size_t Cluster_Fission::PeelingEnd(Cluster * cl) const {
  if (m_endmode==1) return ran->Get()<0.5 ? 0 : 1;
  const double g0 = Gamma((*cl)[0]), g1 = Gamma((*cl)[1]);
  if (m_endmode==2) return ran->Get()*(g0+g1)<g1 ? 0 : 1;
  return g0<=g1 ? 0 : 1;
}

/*!
  max(m, Lambda) keeps a light end from counting as infinitely fast, as in
  the formation time's Q^2.
*/
double Cluster_Fission::Gamma(const Proto_Particle * p) const {
  Vec4D q = p->Momentum();
  if (m_event.Abs2()>0.) {
    Poincare rest(m_event);
    rest.Boost(q);
  }
  return q[0]/Max(p->CurrentMass(),m_lambda);
}

/*!
  Resolved if it is linked, drawn from its spin state if it has one,
  (1 + h cos)/2 for +, and by a coin otherwise.
*/
int Cluster_Fission::EndProjection(Proto_Particle * end,const Vec3D & n) const {
  if (end->Spin().Pair()!=NULL) {
    const int h = Pair_Spin::Resolve(end,n);
    if (h!=0) return h;
  }
  if (end->Spin().HasHelicity()) {
    const double c = end->Spin().Axis()*n;
    return ran->Get()<0.5*(1.+end->Spin().Helicity()*c) ? 1 : -1;
  }
  return ran->Get()<0.5 ? 1 : -1;
}

/*!
  The popped pair in 3P0 with its relative momentum along n: no orbital
  projection on n, so its spins along n are opposite.  For an S-wave meson
  the antiquark's projection follows |<1/2 s_e 1/2 s_x|J, s_e+s_x>|^2,
  which sums to the hadron's spin weight for either s_e and so leaves the
  choice of species as it was; a vector gets the pure state |1, m> along n.
  An excited meson or a baryon couples nothing: x is left unpolarised.
*/
void Cluster_Fission::Spins(Proto_Particle * end,Proto_Particle * hadron,
                           Proto_Particle * daughter,
                           const Candidate & c) const {
  Vec3D n = Vec3D(end->Momentum());
  n = n.Abs()>0. ? n/n.Abs() : Vec3D(0.,0.,1.);
  const int se = EndProjection(end,n);
  if (!SWave(end,c)) return;
  const int twoJ = c.hadron.IntSpin();
  const int sx = twoJ==0 ? -se : (ran->Get()<2./3. ? se : -se);
  daughter->Spin().SetSpinState(-sx,n);
  if (twoJ==2) SetVector(hadron,n,se+sx);
}

/*!
  A quark end, a popped quark and a meson with no ten-thousands digit and
  J <= 1.
*/
bool Cluster_Fission::SWave(const Proto_Particle * end,const Candidate & c) {
  const long kf = labs(long(c.hadron.Kfcode()));
  return end->Flavour().IsQuark() && c.popped.IsQuark() &&
         !c.hadron.IsBaryon() && (kf/10000)%10==0 && c.hadron.IntSpin()<=2;
}

/*!
  The density matrix diagonal in |1, m> in the frame (X, n x X, n).
*/
void Cluster_Fission::SetVector(Proto_Particle * hadron,const Vec3D & n,
                               const int & m2) {
  std::vector<std::complex<double> > rf(9,0.);
  const int i = (2-m2)/2;
  rf[i*3+i] = 1.;
  Vec3D X = cross(n,Vec3D(1.,0.,0.));
  if (X.Abs()<1.e-6) X = cross(n,Vec3D(0.,1.,0.));
  X = X/X.Abs();
  hadron->Spin().SetDensity(Spin_Density::FromFrame(2,rf,X,cross(n,X),n));
}

void Cluster_Fission::Record(Cluster * cl,Proto_Particle * hadron,
                            const double & z,const Vec3D & kt) const {
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  ana.Fill("z_peel",z);
  if (m_kt>0) ana.Fill("kt_peel",kt.Abs());
  ana.FillBCluster("peel",cl->Momentum(),long((*cl)[0]->Flavour().Kfcode()),
                   long((*cl)[1]->Flavour().Kfcode()));
  ana.FillHadron(long(hadron->Flavour().Kfcode()),
                 Spindle_Analysis::Origin::peel,hadron->Momentum());
  ana.FillPeel(sqrt(Max(cl->Momentum().Abs2(),0.)),
               long(hadron->Flavour().Kfcode()));
}

/*!
  The emitter's light-cone momentum e+ = E + |p| in the cluster's rest frame
  along its own direction, and its share s = e+/M of the cluster's.
*/
void Cluster_Fission::EmitterShare(Cluster * cl,const Proto_Particle * end,
                                  double & s,double & eplus) const {
  const Vec4D P = cl->Momentum();
  const double M = sqrt(Max(P.Abs2(),0.));
  Vec4D pe = end->Momentum();
  Poincare(P).Boost(pe);
  eplus = pe[0]+Vec3D(pe).Abs();
  s = M>0. ? Min(eplus/M,1.) : 1.;
}

/*!
  In the cluster's rest frame, transverse to the end's axis.  The two-step
  peel: the end emits the gluon with k1, the gluon splits with k2, and the
  pair's x, which stays in the remainder, takes u k1 + k2, u its share of
  the gluon; the hadron, the end and xbar, takes the opposite, the other end
  being untouched.  k1 and k2 are drawn alike (StepKT).  Drawn again while the remainder would fall below its
  floor, and zero if that keeps failing.
*/
Vec3D Cluster_Fission::PeelKT(Cluster * cl,const Proto_Particle * end,
                              const Candidate & c,const double & z,
                              const double & s) const {
  const Vec4D P = cl->Momentum();
  const double M = sqrt(Max(P.Abs2(),0.));
  Vec4D pe = end->Momentum();
  Poincare(P).Boost(pe);
  const Vec3D n = Vec3D(pe)/Max(Vec3D(pe).Abs(),1.e-12);
  const double k2max = KT2Max(c,z,M);
  for (size_t trial=0;trial<100;trial++) {
    Vec3D k = -1.*StepKT(n);
    if (m_zmode>0) {
      const double ze = Max(1.-z/Max(s,1.e-12),0.);
      const double hi = m_zmode==1 ? Min(1.,ze/Max(c.zg,1.e-12)) : 1.;
      k = k-DrawSplitShare(ze,hi)*StepKT(n);
    }
    if (k*k<=k2max) return k;
  }
  return Vec3D(0.,0.,0.);
}

/*!
  The remainder's mass^2 is (M - h^+)(M - h^-) - k^2 with h^+ = zM; it stays
  at or above c.rem^2 for k^2 up to this.
*/
double Cluster_Fission::KT2Max(const Candidate & c,const double & z,
                               const double & M) {
  const double A = M*(1.-z), mh = c.hadron.HadMass();
  const double num = A*M-A*mh*mh/(z*M)-sqr(c.rem);
  return Max(num/(1.+A/(z*M)),0.);
}

/*!
  u from u^2 + (1-u)^2 in [lo, hi], by hit-or-miss against 1; z_g = zeta/u
  then lies in the gluon's window.
*/
double Cluster_Fission::DrawSplitShare(const double & lo,const double & hi) {
  if (!(hi>lo)) return Min(Max(lo,0.),1.);
  for (int trial=0;trial<1000;trial++) {
    const double u = lo+(hi-lo)*ran->Get();
    if (ran->Get()<u*u+sqr(1.-u)) return u;
  }
  return 0.5*(lo+hi);
}

/*!
  A vector transverse to n at a flat azimuth.  peel_kt 1: Gaussian, k^2
  exponential with <k^2> = w^2, w = peel_kt_width; peel_kt 2: dk^2/(k^2 + w^2)
  for k below peel_kt_max, k^2 = w^2 [((kmax^2 + w^2)/w^2)^r - 1].
*/
Vec3D Cluster_Fission::StepKT(const Vec3D & n) const {
  const Vec3D a = dabs(n[1])<0.9 ? Vec3D(0.,1.,0.) : Vec3D(0.,0.,1.);
  const Vec3D e1 = cross(n,a)/cross(n,a).Abs();
  const Vec3D e2 = cross(n,e1);
  const double w2 = sqr(m_ktwidth), r = ran->Get();
  const double k = m_kt==2 ?
    sqrt(w2*(pow((sqr(m_ktmax)+w2)/Max(w2,1.e-12),r)-1.)) :
    m_ktwidth*sqrt(-log(Max(r,1.e-300)));
  const double phi = 2.*M_PI*ran->Get();
  return k*(cos(phi)*e1+sin(phi)*e2);
}

/*!
  One random number against the summed weights.
*/
size_t Cluster_Fission::Pick(const std::vector<Candidate> & cands) {
  double tot = 0.;
  for (const Candidate & c : cands) tot += c.weight;
  if (cands.empty() || !(tot>0.)) return cands.size();
  double r = ran->Get()*tot;
  size_t k = cands.size()-1;
  for (size_t i=0;i<cands.size();i++)
    if ((r -= cands[i].weight)<0.) { k = i; break; }
  return k;
}

/*!
  The end by PeelingEnd, the candidate by its weight, z in its window.
*/
bool Cluster_Fission::PeelOnce(Cluster * cl,std::list<Cluster *> & out,
                               std::list<Proto_Particle *> & hadrons) const {
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  const size_t e = PeelingEnd(cl);
  Proto_Particle * end = (*cl)[e], * other = (*cl)[1-e];
  double s = 1., eplus = M;
  EmitterShare(cl,end,s,eplus);
  const std::vector<Candidate> cands = Candidates(end,other,M,s,eplus);
  const size_t k = Pick(cands);
  if (k>=cands.size()) return false;
  const double z = DrawZ(cands[k],s);
  const Vec3D kt = m_kt>0 ? PeelKT(cl,end,cands[k],z,s) : Vec3D(0.,0.,0.);
  Proto_Particle * hadron = NULL, * daughter = NULL;
  if (!Build(cl,end,other,cands[k],z,kt,hadron,daughter)) return false;
  Cluster * rem = e==0 ? new Cluster(daughter,other)
                       : new Cluster(other,daughter);
  Spins(end,hadron,daughter,cands[k]);
  m_spin(rem);
  out.push_back(rem);
  hadrons.push_back(hadron);
  Record(cl,hadron,z,kt);
  delete end;
  return true;
}

double Cluster_Fission::CriticalMass(Cluster * cl) const {
  const Flavour & f1 = (*cl)[0]->Flavour(), & f2 = (*cl)[1]->Flavour();
  const double low = p_dtransitions->GetLightestMass(OrderedPair(f1,f2));
  if (low<=0.) return -1.;
  return low+(IsHeavyFlavour(f1) || IsHeavyFlavour(f2) ? m_deltaheavy
                                                        : m_delta);
}

bool Cluster_Fission::NeedsFission(Cluster * cl) const {
  const double mc = CriticalMass(cl);
  return mc>0. && sqrt(Max(cl->Momentum().Abs2(),0.))>mc;
}

bool Cluster_Fission::Peel(Cluster * cl,Cluster_List & out,
                           std::list<Proto_Particle *> & hadrons) {
  for (size_t trial=0;trial<m_maxtrials;trial++) {
    const size_t nc = out.size();
    if (!PeelOnce(cl,out,hadrons)) continue;
    Mark(cl,out,nc);
    return true;
  }
  return false;
}

void Cluster_Fission::Mark(Cluster * cl,Cluster_List & out,
                           const size_t & nc) const {
  Cluster_List::iterator d = out.begin();
  std::advance(d,nc);
  for (;d!=out.end();d++) {
    (*d)->SetGeneration(cl->Generation()+1);
    Spindle_Analysis::Instance().Fill("M_fission",
                                      sqrt(Max((*d)->Momentum().Abs2(),0.)));
    Spindle_Analysis::Instance().Fill("l_fission",double((*d)->L()));
  }
}

/*!
  Which end hadronises first is judged in the event's rest frame, the
  clusters' and hadrons' total momentum.
*/
void Cluster_Fission::operator()(std::list<Cluster *> * clusters,
                                 std::list<Proto_Particle *> * hadrons) {
  if (clusters==NULL || hadrons==NULL) return;
  Spindle_Analysis::Instance().SetStage(Spindle_Analysis::Stage::fission);
  Vec4D P(0.,0.,0.,0.);
  for (Cluster * c : *clusters) P += c->Momentum();
  for (Proto_Particle * h : *hadrons) P += h->Momentum();
  m_event = P;
  std::set<Cluster *> left;
  for (size_t depth=0;depth<m_maxdepth;depth++) {
    bool any = false;
    for (Cluster_List::iterator cit(clusters->begin());cit!=clusters->end();) {
      Cluster_List made;
      if (left.count(*cit) || !NeedsFission(*cit)) { cit++; continue; }
      if (!Peel(*cit,made,*hadrons)) { left.insert(*cit); cit++; continue; }
      //! the old cluster's partons are owned by what was made
      delete *cit;
      cit = clusters->erase(cit);
      clusters->insert(cit,made.begin(),made.end());
      any = true;
    }
    if (!any) break;
  }
}
