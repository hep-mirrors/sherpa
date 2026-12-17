#include "SPINDLE++/Tools/Hadron_Emission.H"
#include <cstdlib>
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Message.H"
#include <vector>
#include "SPINDLE++/Tools/Formation_Time.H"
#include "SPINDLE++/Tools/Constituents.H"

using namespace SPINDLE;
using namespace ATOOLS;

Hadron_Emission::Hadron_Emission() :
  p_stransitions(NULL), p_kernel(NULL), p_formation(NULL) {}

void Hadron_Emission::Init(const Gluon_Splitting_Function & kernel,
                           const Formation_Time & formation) {
  p_stransitions = hadpars->GetSingleTransitions();
  p_kernel       = &kernel;
  p_formation    = &formation;
  m_flavs        = hadpars->GetConstituents()->BreakFlavours();
}

Flavour Hadron_Emission::Partner(const Flavour & spec,const Flavour & f) {
  return (IsColourTriplet(f)!=IsColourTriplet(spec)) ? f : f.Bar();
}

Flavour Hadron_Emission::LightestHadron(const Flavour & spec,
                                        const Flavour & partner) const {
  if (p_stransitions==NULL) return Flavour(kf_none);
  return p_stransitions->GetLightestTransition(OrderedPair(spec,partner));
}

double Hadron_Emission::ZFor(const double & S,const double & mspec,
                             const double & mh,const double & mf) {
  if (S<=0.) return -1.;
  double rs = sqrt(S);
  double eh = (S+mh*mh-mf*mf)/(2.*rs);
  double q2 = eh*eh-mh*mh;
  if (q2<0.) return -1.;
  double eg = (S-mspec*mspec)/(2.*rs);
  if (eg<=1.e-12) return -1.;
  return (rs-eh+sqrt(q2))/(2.*eg);
}

namespace {
  //! the first index whose running sum exceeds a draw in [0, tot), else the last
  size_t DrawIndex(const std::vector<double> & w,const double & tot) {
    const double r = ran->Get()*tot;
    double acc = 0.;
    for (size_t i=0;i<w.size();i++) { acc += w[i]; if (r<acc) return i; }
    return w.size()-1;
  }
}

/*!
  The weight of emitting hadron h of transition weight wt: the kernel of the
  pair of flavour kf and its propagator at kT = 0, at the z that puts the side
  on the hadron mass; 0 where that z or the y it implies is unphysical.
*/
double Hadron_Emission::HadronWeight(const Flavour & kf,const Flavour & h,
                                     const double & wt,const double & S,
                                     const double & mspec,const double & mf,
                                     double & zh) const {
  const double mh = h.HadMass(), m2 = mf*mf;
  if (sqrt(Max(S,0.))<mh+mf) return 0.;
  zh = ZFor(S,mspec,mh,mf);
  if (zh<=0. || zh>=1.) return 0.;
  if (Gluon_Splitting_Function::Virtuality(zh,m2,0.)<=0.) return 0.;
  const double yh = Splitting_Kinematics::Y(S,0.,zh,m2,m2,mspec*mspec);
  if (yh<=0. || yh>=1.) return 0.;
  return wt*(*p_kernel)(kf,zh,yh,m2/S,m2/S,mspec*mspec/S)*
         p_kernel->Propagator(0.,zh,m2);
}

Flavour Hadron_Emission::SelectHadron(const Flavour & spec,
                                      const Flavour & partner,
                                      const double & S,const double & mspec,
                                      const double & mf,double & z) const {
  z = -1.;
  if (p_stransitions==NULL) return Flavour(kf_none);
  Single_Transition_List * stl = p_stransitions->Known(OrderedPair(spec,partner));
  if (stl==NULL) return Flavour(kf_none);
  std::vector<Flavour> had;
  std::vector<double>  wgt, zs;
  double tot = 0.;
  for (const auto & t : *stl) {
    double zh = -1.;
    const double w = HadronWeight(partner,t.first,t.second,S,mspec,mf,zh);
    if (w<=0.) continue;
    had.push_back(t.first); wgt.push_back(w); zs.push_back(zh); tot += w;
  }
  if (had.empty() || tot<=0.) return Flavour(kf_none);
  const size_t i = DrawIndex(wgt,tot);
  z = zs[i];
  return had[i];
}

/*!
  The popped flavour and the species drawn together.

  The weight is the one SelectHadron uses, summed over both, and the factor
  that matters for the flavour is the propagator: at kT = 0 the virtuality is
  m_f^2/z(1-z), never below 4 m_f^2, so a diquark enters with roughly
  1/4m_diquark^2 against a light quark's 1/4m_q^2.  Taking the first flavour
  that clears its threshold, which is what the caller did, gives a diquark the
  same chance as a down quark whenever both fit.
*/
bool Hadron_Emission::SelectFlavour(const Flavour & spec,const double & S,
                                    const double & mspec,Flavour & popped,
                                    Flavour & hadron,double & z) const {
  popped = hadron = Flavour(kf_none); z = -1.;
  if (p_stransitions==NULL) return false;
  std::vector<Flavour> pf, hf;
  std::vector<double>  wgt, zs;
  double tot = 0.;
  for (const Flavour & f : m_flavs) {
    Single_Transition_List * stl = p_stransitions->Known(OrderedPair(spec,Partner(spec,f)));
    if (stl==NULL) continue;
    for (const auto & t : *stl) {
      double zh = -1.;
      const double w = HadronWeight(f,t.first,t.second,S,mspec,hadpars->KinMass(f),zh)*
                       hadpars->GetConstituents()->TotWeight(f);
      if (w<=0.) continue;
      pf.push_back(f); hf.push_back(t.first); wgt.push_back(w); zs.push_back(zh);
      tot += w;
    }
  }
  if (pf.empty() || tot<=0.) return false;
  const size_t i = DrawIndex(wgt,tot);
  popped = pf[i]; hadron = hf[i]; z = zs[i];
  return true;
}

double Hadron_Emission::Threshold(const Flavour & spec,
                                  const Flavour & popped) const {
  //! the lightest species: the cheapest way to make this content, so it is
  //! what decides whether the emission is possible at all
  Flavour h = LightestHadron(spec,Partner(spec,popped));
  if (h.Kfcode()==kf_none) return -1.;
  return h.HadMass()+hadpars->KinMass(popped);
}

namespace {
  //! the end's helicity if its spin can have it, otherwise one drawn
  //! uniformly from those it can
  int EndHelicity(const int & twos,const int & lam) {
    if (std::abs(lam)<=twos && (twos-lam)%2==0) return lam;
    return -twos+2*int(ran->Get()*(twos+1));
  }
  //! the weight |<s_e lam_e; s_p, -lam_p | J, lam_e - lam_p>|^2
  double CouplingWeight(const int & twoJ,const int & twose,const int & lame,
                        const int & twosp,const int & lamp) {
    const double c = Spin_Coupling::CG(twose,lame,twosp,-lamp,twoJ,lame-lamp);
    return c*c;
  }
}

int Hadron_Emission::PartnerHelicities(const Flavour & hadron,
                                       const Flavour & end,
                                       const Flavour & partner,
                                       const int & lamspec,int lam[3]) {
  const int twoJ = Spin_Coupling::TwoSpin(hadron);
  const int twose = Spin_Coupling::TwoSpin(end);
  const int twosp = Spin_Coupling::TwoSpin(partner);
  const int lame = EndHelicity(twose,lamspec);
  int n = 0;
  if (std::abs(lame)<=twosp &&
      CouplingWeight(twoJ,twose,lame,twosp,lame)>1.e-12)
    lam[n++] = lame;
  for (int lp=-twosp;lp<=twosp && n<3;lp+=2) {
    if (lp==lame) continue;
    if (CouplingWeight(twoJ,twose,lame,twosp,lp)>1.e-12) lam[n++] = lp;
  }
  return n;
}

bool Hadron_Emission::Helicities(const Flavour & hadron,const Flavour & end,
                                 const Flavour & partner,const int & lamspec,
                                 int & lampartner,int & lamdaughter) {
  const int twoJ = Spin_Coupling::TwoSpin(hadron);
  const int twose = Spin_Coupling::TwoSpin(end);
  const int twosp = Spin_Coupling::TwoSpin(partner);
  const int lame = EndHelicity(twose,lamspec);
  double w[3] = {0.,0.,0.}, tot(0.);
  int lp[3] = {0,0,0}, n(0);
  for (int l=-twosp;l<=twosp && n<3;l+=2) {
    lp[n] = l; w[n] = CouplingWeight(twoJ,twose,lame,twosp,l); tot += w[n]; n++;
  }
  if (tot<=0.) {
    msg_Error()<<METHOD<<": "<<hadron<<" (2J = "<<twoJ<<") cannot be made of "
               <<end<<" and "<<partner<<" in an S wave.\n";
    return false;
  }
  double r = ran->Get()*tot;
  int k = n-1;
  for (int i=0;i<n;i++) { r -= w[i]; if (r<0.) { k = i; break; } }
  lampartner  = lp[k];
  lamdaughter = -lampartner;
  return true;
}

/*!
  DrawHadron, then BuildHadron; z is the drawn z, -1 on failure.
*/
bool Hadron_Emission::operator()(Proto_Particle * end,Proto_Particle * gluon,
                                 Proto_Particle * & hadron,
                                 Proto_Particle * & daughter,
                                 double & z) const {
  hadron = NULL; daughter = NULL;
  Hadron_Split split;
  const bool ok = DrawHadron(end,gluon,split);
  z = split.z;
  if (!ok) return false;
  BuildHadron(end,gluon,split,hadron,daughter);
  return true;
}

bool Hadron_Emission::DrawHadron(Proto_Particle * end,Proto_Particle * gluon,
                                 Hadron_Split & split) const {
  if (end==NULL || gluon==NULL) return false;
  const Flavour & fe = end->Flavour();
  const Vec4D Q = end->Momentum()+gluon->Momentum();
  split.S = Q.Abs2();
  if (split.S<=0.) return false;
  if (!SelectFlavour(fe,split.S,end->CurrentMass(),split.popped,split.hadron,
                     split.z)) return false;
  const Flavour partner = Partner(fe,split.popped);
  const double mf = hadpars->KinMass(split.popped);
  if (!TwoBody(Q,gluon->Momentum(),split.hadron.HadMass(),mf,split.ph,split.pd))
    return false;
  int lampartner = 0;
  return Helicities(split.hadron,fe,partner,end->Spin().Helicity(),lampartner,
                    split.lamdaughter);
}

//! placed where the gluon splits, as Cluster_Emission's daughters are
void Hadron_Emission::BuildHadron(Proto_Particle * end,Proto_Particle * gluon,
                                  const Hadron_Split & split,
                                  Proto_Particle * & hadron,
                                  Proto_Particle * & daughter) const {
  const Flavour partner = Partner(end->Flavour(),split.popped);
  hadron = new Proto_Particle(split.hadron,split.ph);
  hadron->SetPosition(Proto_Particle::MeanPosition({end,gluon}));
  hadron->Inherit(end);
  daughter = new Proto_Particle(partner.Bar(),split.pd);
  daughter->SetCurrentMass(hadpars->KinMass(daughter->Flavour()));
  if (end->Spin().HasHelicity()) daughter->SetHelicity(split.lamdaughter);
  (*p_formation)(daughter,gluon,split.S,0.,split.S);
}

/*!
  The two-body decay of Q at kT = 0: the daughter along the gluon's direction
  in Q's rest frame, the hadron opposite.
*/
bool Hadron_Emission::TwoBody(const Vec4D & Q,const Vec4D & pgluon,
                              const double & mh,const double & mf,
                              Vec4D & phadron,Vec4D & pd) const {
  const double S = Q.Abs2(), rs = sqrt(S);
  const double e1 = (S+mh*mh-mf*mf)/(2.*rs), q = sqrt(Max(e1*e1-mh*mh,0.));
  Poincare rest(Q);
  Vec4D pg = pgluon;
  rest.Boost(pg);
  const double na = Vec3D(pg).Abs();
  if (na<1.e-12) return false;
  const Vec3D n = Vec3D(pg)/na;
  phadron = Vec4D(e1,(-q)*n);
  pd = Vec4D(rs-e1,q*n);
  rest.BoostBack(phadron);
  rest.BoostBack(pd);
  return true;
}
