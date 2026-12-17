#include "SPINDLE++/Tools/Gluon_Splitter.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "SPINDLE++/Tools/Formation_Time.H"
#include "SPINDLE++/Tools/Constituents.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "SPINDLE++/Tools/Emission_Polarisation.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"

using namespace SPINDLE;
using namespace ATOOLS;

Gluon_Splitter::Gluon_Splitter() :
  p_kernel(NULL), p_formation(NULL), m_kt2max(4.), m_trials(200) {}

Split_Result::Split_Result() :
  z(-1.), kt2(0.), ms2(0.), s(0.) {}

Split_Request::Split_Request(Proto_Particle * gl,Proto_Particle * spec,
                             const Split_Threshold & thr,
                             const Split_Accept & acc) :
  gluon(gl), spectator(spec), system(NULL), fixed(NULL),
  threshold(thr), accept(acc) {}

/*!
  The flavours from the constituent table rather than a list here: a copy
  of these masses would be a second source for them.
*/
void Gluon_Splitter::Init(const Gluon_Splitting_Function & kernel,
                          const Formation_Time & formation) {
  p_kernel    = &kernel;
  p_formation = &formation;
  m_kt2max    = hadpars->Get("gluon_kt2max");
  m_trials    = size_t(Max(hadpars->Option("gluon_trials"),1));
  m_shifter.Init();
  m_flavs     = hadpars->GetConstituents()->BreakFlavours();
}

/*!
  The one regulator, owned by the kernel so there is a single definition.
*/
double Gluon_Splitter::T0(const double & z,const double & mf2) const {
  return p_kernel->T0(z,mf2);
}

void Gluon_Splitter::Place(Proto_Particle * qa,Proto_Particle * qb,
                           const Proto_Particle * gluon,const double & virt,
                           const double & stot) const {
  const double kt2 =
    Splitting_Kinematics::PairKT2(qa->Momentum(),qb->Momentum());
  for (Proto_Particle * q : {qa,qb}) (*p_formation)(q,gluon,virt,kt2,stot);
}

double Gluon_Splitter::Cos2DPhi(const Vec4D & pg,const Vec3D & eps,
                                  const Vec4D & pb) {
  Vec3D g = pg; double ga = g.Abs();
  if (ga<1.e-12) return 0.;
  g = g/ga;
  Vec3D e = eps; e -= (e*g)*g;
  Vec3D k = pb;  k -= (k*g)*g;
  double ea = e.Abs(), ka = k.Abs();
  if (ea<1.e-9 || ka<1.e-12) return 0.;
  double c = (e*k)/(ea*ka);
  return 2.*c*c-1.;                        // cos 2x = 2 cos^2 x - 1
}

/*!
  The relative factor of a quark pair's rate from the gluon's linear
  polarisation, at the azimuth the pair came out with; 1 for a diquark pair,
  whose correlation is not derived here, and for an unpolarised gluon.
*/
double Gluon_Splitter::PolFactor(const Flavour & f,const Vec4D & pg,
                                   const Vec3D & eps,const Vec4D & pb,
                                   const double & z,const double & kt2,
                                   const double & mf2) const {
  if (Gluon_Splitting_Function::KindOf(f)!=
      Gluon_Splitting_Function::Kind::fermion) return 1.;
  const double e = Min(Vec3D(eps).Abs(),1.);
  if (e<=0.) return 1.;
  const double zz = z*(1.-z), den = (z*z+sqr(1.-z))*kt2+mf2;
  if (den<=0.) return 1.;
  return 1.-2.*zz*e*Cos2DPhi(pg,eps,pb)*kt2/den;
}

double Gluon_Splitter::DrawZ(const Flavour & f) const {
  const bool quark = Gluon_Splitting_Function::KindOf(f)==
                     Gluon_Splitting_Function::Kind::fermion;
  for (;;) {
    const double z = ran->Get();
    if (quark) {
      if (ran->Get()<z*z+sqr(1.-z)) return z;           // bound 1
    }
    else if (ran->Get()*0.25<z*(1.-z)) return z;         // bound 1/4
  }
}

/*!
  The measure dkT^2/(kT^2 + t_0(z)) is dt/(t + GLUON_T0) in the virtuality
  t = (kT^2 + m^2)/(z(1-z)): the one measure of every split and emission.
*/
double Gluon_Splitter::DrawKT2(const double & z,const double & m2,
                               const double & kt2max) const {
  const double U = m_kt2max>0. ? Min(m_kt2max,kt2max) : kt2max;
  if (U<=0.) return -1.;
  const double a = T0(z,m2);
  if (a<=0.) return U*ran->Get();
  return a*(pow(1.+U/a,ran->Get())-1.);
}

bool Gluon_Splitter::DecayGluon(const Vec4D & P,const Vec4D & Q,
                                  const Flavour & f,const double & z,
                                  const double & kt2,const Vec3D & eps,
                                  Vec4D & pb,Vec4D & pa) const {
  const double ms2 = P.Abs2(), mf2 = sqr(hadpars->KinMass(f));
  if (ms2<=4.*mf2) return false;
  const double ms = sqrt(ms2), qs = sqrt(Max(ms2/4.-mf2,0.));
  //! the axis: the gluon's direction of motion in Q's frame, seen at rest
  Poincare rest(P);
  Vec4D Qr = Q; rest.Boost(Qr);
  Vec3D n = -1.*Vec3D(Qr);
  if (n.Abs()<1.e-12) n = Vec3D(P)/Max(Vec3D(P).Abs(),1.e-12);
  else n = n/n.Abs();
  const double ct = qs>0. ? Max(-1.,Min(1.,(z-0.5)*ms/qs)) : 0.;
  const double st = sqrt(Max(1.-ct*ct,0.));
  Vec3D e1 = cross(n,Vec3D(1.,0.,0.));
  if (e1.Abs()<1.e-6) e1 = cross(n,Vec3D(0.,1.,0.));
  e1 = e1/e1.Abs();
  const Vec3D e2 = cross(n,e1);
  const double lin = Min(eps.Abs(),1.);
  for (int t=0;t<100;t++) {
    const double phi = 2.*M_PI*ran->Get();
    const Vec3D q = qs*(st*cos(phi)*e1+st*sin(phi)*e2+ct*n);
    pb = Vec4D(ms/2.,q); pa = Vec4D(ms/2.,-1.*q);
    rest.BoostBack(pb); rest.BoostBack(pa);
    if (ran->Get()*(1.+lin)<PolFactor(f,P,eps,pb,z,kt2,mf2)) return true;
  }
  return false;
}

Flavour Gluon_Splitter::DrawFlavour(const std::vector<Flavour> & fl,
                                    const std::vector<double> & w) const {
  const size_t i = Weighted_Draw::Index(w);
  return i<fl.size() ? fl[i] : fl.back();
}

/*!
  z and kT^2 of the pair, kT within what msmax allows at that z; the mass.
*/
bool Gluon_Splitter::DrawPair(const Flavour & f,const double & msmax,
                                double & z,double & kt2,double & ms2) const {
  const double mf2 = sqr(hadpars->KinMass(f));
  z   = DrawZ(f);
  kt2 = DrawKT2(z,mf2,z*(1.-z)*sqr(0.999*msmax)-mf2);
  if (kt2<0.) return false;
  ms2 = (kt2+mf2)/(z*(1.-z));
  return true;
}

bool Gluon_Splitter::operator()(const Split_Request & request,
                                Split_Result & result) const {
  return VirtualSplit(request,result);
}

/*!
  Flavour, z and kT by hit-or-miss from the overestimator, the acceptance in
  two steps so only what survives the first pays for the map -- the
  polarisation factor at its bound, then the rest -- and the cluster that
  came out checked against its threshold before the weight, which excludes
  the region where the kernel diverges.
*/

bool Gluon_Splitter::Clears(const Split_Request & request,
                            const Split_Result & result) {
  const double m = request.threshold(result.f);
  return m>0. && sqrt(Max((result.psn+result.pb).Abs2(),0.))>=m;
}

void Gluon_Splitter::FillAnalysis(const Split_Result & result) {
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  ana.FillSplit(result.z,sqrt(Max(result.kt2,0.)));
  ana.FillSplitPlane(result.pg,result.lpol,result.pb);
}

double Gluon_Splitter::PoppingFlavours(const Flavour * fixed,
                                         std::vector<Flavour> & fl,
                                         std::vector<double> & w) const {
  fl.clear(); w.clear();
  if (fixed!=NULL) { fl.push_back(*fixed); w.push_back(1.); return 1.; }
  double wsum = 0.;
  for (const Flavour & f : m_flavs) {
    const double wp = hadpars->GetConstituents()->TotWeight(f);
    if (wp>0.) { fl.push_back(f); w.push_back(wp); wsum += wp; }
  }
  return wsum;
}

bool Gluon_Splitter::VirtualSplit(const Split_Request & request,
                                  Split_Result & result) const {
  std::vector<Flavour> fl;
  std::vector<double> w;
  const double wsum = PoppingFlavours(request.fixed,fl,w);
  if (fl.empty() || wsum<=0.) return false;
  return SystemSplit(request,fl,w,result);
}

bool Gluon_Splitter::SystemSplit(const Split_Request & request,
                                 const std::vector<Flavour> & fl,
                                 const std::vector<double> & w,
                                 Split_Result & result) const {
  std::vector<Proto_Particle *> all;
  if (request.system!=NULL) all = *request.system;
  else all = {request.spectator,request.gluon};
  const std::vector<Proto_Particle *> pref = PayingSystem(all,request.gluon);
  const bool twostage = pref.size()>=2 && pref.size()<all.size();
  for (int stage=(pref.size()>=2 ? 0 : 1);stage<2;stage++) {
    if (stage==1 && pref.size()>=2 && !twostage) break;
    const std::vector<Proto_Particle *> & sys = stage==0 ? pref : all;
    const size_t ntrials = twostage ? Max(m_trials/2,size_t(1)) : m_trials;
    System_Payer payer(m_shifter,sys,request.gluon,request.spectator);
    if (SplitVirtual(payer,request,fl,w,ntrials,result)) {
      FillAnalysis(result);
      return true;
    }
  }
  return false;
}

std::vector<Proto_Particle *>
Gluon_Splitter::PayingSystem(const std::vector<Proto_Particle *> & system,
                             const Proto_Particle * gluon) const {
  std::vector<Proto_Particle *> pref;
  for (Proto_Particle * p : system) {
    const bool kept = p!=gluon &&
                      Constituents::HasHeavyFlavour(p->Flavour());
    if (!kept) pref.push_back(p);
  }
  return pref;
}

bool Gluon_Splitter::SplitVirtual(Payer & payer,const Split_Request & request,
                                  const std::vector<Flavour> & fl,
                                  const std::vector<double> & w,
                                  const size_t & ntrials,
                                  Split_Result & result) const {
  const double msmax = payer.Capacity();
  if (msmax<=0.) return false;
  for (size_t trial=0;trial<ntrials;trial++) {
    result.f = DrawFlavour(fl,w);
    if (!DrawPair(result.f,msmax,result.z,result.kt2,result.ms2)) continue;
    Vec4D Q;
    Vec3D lpol;
    if (payer.Pay(result.ms2,result,Q,lpol) &&
        DecayGluon(result.pg,Q,result.f,result.z,result.kt2,lpol,
                   result.pb,result.pa) &&
        Clears(request,result) && request.accept(result)) return true;
    payer.Restore();
  }
  return false;
}

Gluon_Splitter::System_Payer::
System_Payer(const Mass_Shifter & shifter,
             const std::vector<Proto_Particle *> & system,
             Proto_Particle * gluon,Proto_Particle * spectator) :
  m_shifter(shifter), m_system(system), p_gluon(gluon),
  p_spectator(spectator), m_mass0(gluon->CurrentMass()) {}

double Gluon_Splitter::System_Payer::Capacity() const {
  if (m_system.size()<2) return -1.;
  Vec4D Q = Vec4D(0.,0.,0.,0.);
  double others = 0.;
  for (Proto_Particle * p : m_system) {
    Q += p->Momentum();
    if (p!=p_gluon) others += p->CurrentMass();
  }
  return sqrt(Max(Q.Abs2(),0.))-others;
}

bool Gluon_Splitter::System_Payer::Pay(const double & ms2,
                                       Split_Result & result,Vec4D & Q,
                                       Vec3D & lpol) {
  p_gluon->SetCurrentMass(sqrt(ms2));
  m_keep.clear(); m_spins.clear();
  for (Proto_Particle * p : m_system) {
    m_keep.push_back(p->Momentum());
    m_spins.push_back(p->Spin().Save());
  }
  if (!m_shifter(m_system).ok()) return false;
  Q = Vec4D(0.,0.,0.,0.);
  for (Proto_Particle * p : m_system) Q += p->Momentum();
  result.pg   = p_gluon->Momentum();
  result.lpol = p_gluon->Spin().LinearPol();
  result.psn  = p_spectator->Momentum();
  result.s    = (p_spectator->Momentum()+p_gluon->Momentum()).Abs2();
  lpol = Pair_Spin::UsedLinearPol(p_gluon);
  return true;
}

void Gluon_Splitter::System_Payer::Restore() {
  for (size_t i=0;i<m_keep.size() && i<m_system.size();i++) {
    m_system[i]->SetMomentum(m_keep[i]);
    if (i<m_spins.size()) m_system[i]->Spin().Restore(m_spins[i]);
  }
  m_keep.clear(); m_spins.clear();
  p_gluon->SetCurrentMass(m_mass0);
}

