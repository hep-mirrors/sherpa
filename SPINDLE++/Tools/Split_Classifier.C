#include "SPINDLE++/Tools/Split_Classifier.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "SPINDLE++/Tools/Constituents.H"

using namespace SPINDLE;
using namespace ATOOLS;

std::string SPINDLE::ToString(const Split_Type & t) {
  switch (t) {
  case Split_Type::CC:   return "CC";
  case Split_Type::CH:   return "CH";
  case Split_Type::HC:   return "HC";
  case Split_Type::HH:   return "HH";
  case Split_Type::none: return "0";
  }
  return "?";
}

Split_Classifier::Split_Classifier() :
  p_stransitions(NULL), p_dtransitions(NULL) {}

void Split_Classifier::Init() {
  m_kernel.Init();
  p_stransitions = hadpars->GetSingleTransitions();
  p_dtransitions = hadpars->GetDoubleTransitions();
  m_flavs.clear();
  Constituents * cons = hadpars->GetConstituents();
  for (FlavCCMap::const_iterator it=cons->CCMap.begin();
       it!=cons->CCMap.end();it++) {
    if (Constituents::HasHeavyFlavour(it->first) || it->first.IsGluon())
      continue;
    m_flavs.push_back(it->first);
  }
}

double Split_Classifier::TwoHadronMass(const Flavour & spec,
                                       const Flavour & f) const {
  if (p_dtransitions==NULL) return -1.;
  return p_dtransitions->GetLightestMass(
	   OrderedPair(spec,Hadron_Emission::Partner(spec,f)));
}

Single_Transition_List * Split_Classifier::Species(const Flavour & spec,
                                                   const Flavour & f) const {
  if (p_stransitions==NULL) return NULL;
  return p_stransitions->Known(OrderedPair(spec,Hadron_Emission::Partner(spec,f)));
}

/*!
  The splitting function at the z a fixed hadron mass implies.
*/
double Split_Classifier::KernelAt(const Flavour & f,const double & z,
                                  const double & stot,
                                  const double & mf2) const {
  if (z<=0. || z>=1. || stot<=2.*mf2) return 0.;
  double y = ((1.-z)/z*mf2+z/(1.-z)*mf2)/(stot-2.*mf2);
  if (y<=0. || y>=1.) return 0.;
  return m_kernel(f,z,y,mf2/stot,mf2/stot,0.);
}

Split_Classifier::Trio
Split_Classifier::Geometry(Proto_Particle * left,Proto_Particle * gluon,
                           Proto_Particle * right) {
  Trio t;
  if (left==NULL || gluon==NULL || right==NULL) return t;
  Vec4D pl = left->Momentum(), pg = gluon->Momentum(), pr = right->Momentum();
  t.m_ml2  = sqr(left->CurrentMass());
  t.m_mr2  = sqr(right->CurrentMass());
  t.m_sl   = (pl+pg).Abs2();
  t.m_sr   = (pg+pr).Abs2();
  t.m_slr  = (pl+pr).Abs2();
  t.m_stot = (pl+pg+pr).Abs2();
  return t;
}

double Split_Classifier::MassL2(const Trio & t,const double & mf2,
                                const double & z,const double & kt2) {
  if (z<=0. || z>=1. || !t.Valid()) return -1.;
  double a = t.m_slr-t.m_ml2-t.m_mr2;
  return t.m_ml2+mf2+z*(t.m_sl-t.m_ml2)+(mf2+kt2)*a/(z*(t.m_sr-t.m_mr2));
}

double Split_Classifier::MassR2(const Trio & t,const double & mf2,
                                const double & z,const double & kt2) {
  if (z<=0. || z>=1. || !t.Valid()) return -1.;
  double a = t.m_slr-t.m_ml2-t.m_mr2;
  return t.m_mr2+mf2+(1.-z)*(t.m_sr-t.m_mr2)
         +(mf2+kt2)*a/((1.-z)*(t.m_sl-t.m_ml2));
}

double Split_Classifier::KTMax(const Trio & t,const double & mf2,
                               const double & z,const double & ktcap) {
  if (z<=0. || z>=1. || !t.Valid()) return -1.;
  double rs = sqrt(t.m_stot);
  auto sum=[&](double k){
    double l = MassL2(t,mf2,z,k), r = MassR2(t,mf2,z,k);
    if (l<0. || r<0.) return 2.*rs;
    return sqrt(l)+sqrt(r); };
  if (sum(0.)>rs) return -1.;             // no room even collinear
  double hi = Max(ktcap,0.);
  if (hi<=0. || sum(hi)<=rs) return hi;
  //! both masses rise with kT^2, so the sum does too and a bisection is
  //! enough; 40 steps take it to the double's precision on any real range
  double lo = 0.;
  for (int i=0;i<40;i++) {
    double mid = 0.5*(lo+hi);
    if (sum(mid)<=rs) lo = mid; else hi = mid;
  }
  return lo;
}

/*!
  z from M_L(z,kT) = M.  Multiplying through by z makes it a quadratic,

      z^2 (s_Lg - m_L^2) + z (m_L^2 + m_f^2 - M^2)
        + (m_f^2 + kT^2)(s_LR - m_L^2 - m_R^2)/(s_gR - m_R^2) = 0 ,

  whose larger root is the one that grows with M, which is the branch wanted:
  the other is the configuration where the side is light because the daughter
  took almost nothing.
*/
double Split_Classifier::ZForMassL(const Trio & t,const double & mf2,
                                   const double & M,const double & kt2) {
  if (!t.Valid()) return -1.;
  double A = t.m_sl-t.m_ml2;
  double B = t.m_ml2+mf2-M*M;
  double C = (mf2+kt2)*(t.m_slr-t.m_ml2-t.m_mr2)/(t.m_sr-t.m_mr2);
  double disc = B*B-4.*A*C;
  if (A<=0. || disc<0.) return -1.;
  double z = (-B+sqrt(disc))/(2.*A);
  return (z>0. && z<1.) ? z : -1.;
}

double Split_Classifier::ZForMassR(const Trio & t,const double & mf2,
                                   const double & M,const double & kt2) {
  Trio m;                                  // the mirror system
  m.m_ml2 = t.m_mr2; m.m_mr2 = t.m_ml2;
  m.m_sl  = t.m_sr;  m.m_sr  = t.m_sl;
  m.m_slr = t.m_slr; m.m_stot = t.m_stot;
  double x = ZForMassL(m,mf2,M,kt2);
  return (x>0.) ? 1.-x : -1.;
}

void Split_Classifier::AddCC(std::vector<Split_Choice> & out,const Trio & geo,
                             const Flavour & f,const double & mf2,
                             const double & zcl,const double & zcr) const {
  (void)geo; (void)mf2;
  if (!(zcl<zcr && zcr>0. && zcl<1.)) return;
  Split_Choice c;
  c.m_popped = f;
  c.m_type = Split_Type::CC;
  c.m_zmin = Max(zcl,0.); c.m_zmax = Min(zcr,1.);
  //! the kernel is flat enough across a window at kT = 0 that its width
  //! stands in for the integral; every option carries the popped flavour's
  //! popping weight
  c.m_weight = (c.m_zmax-c.m_zmin)*hadpars->GetConstituents()->TotWeight(f);
  c.m_hl = c.m_hr = Flavour(kf_none);
  c.m_lamleft = c.m_lamright = 0;
  if (c.m_weight>0.) out.push_back(c);
}

void Split_Classifier::AddCH(std::vector<Split_Choice> & out,const Trio & geo,
                             const Flavour & spec,const Flavour & f,
                             const double & mf2,const int & lamspec,
                             const double & zbound,const bool & left) const {
  Single_Transition_List * sp = Species(spec,f);
  if (sp==NULL) return;
  double stot = geo.m_stot;
  for (Single_Transition_List::iterator h=sp->begin();h!=sp->end();h++) {
    double z = left ? ZForMassL(geo,mf2,h->first.HadMass(),0.)
                    : ZForMassR(geo,mf2,h->first.HadMass(),0.);
    if (z<=0. || z>=1.) continue;
    //! the cluster side has to clear its own threshold at that z: above the
    //! bound when the hadron is on the left, below it when on the right
    if (left ? (z>zbound) : (z<zbound)) continue;
    int lam[3];
    if (Hadron_Emission::PartnerHelicities(h->first,spec,f,lamspec,lam)<=0)
      continue;
    Split_Choice c;
    c.m_popped = f;
    c.m_type = left ? Split_Type::HC : Split_Type::CH;
    c.m_zmin = c.m_zmax = z;
    c.m_weight = h->second*KernelAt(f,z,stot,mf2)*
                 hadpars->GetConstituents()->TotWeight(f);
    if (left) { c.m_hl = h->first; c.m_hr = Flavour(kf_none);
                c.m_lamleft = lam[0]; c.m_lamright = -lam[0]; }
    else      { c.m_hl = Flavour(kf_none); c.m_hr = h->first;
                c.m_lamright = lam[0]; c.m_lamleft = -lam[0]; }
    if (c.m_weight>0.) out.push_back(c);
  }
}

/*!
  HH: no z to solve for, only room for the two masses -- and a selection rule
  the other three do not have.  Helicity is conserved along the quark line, so
  the two daughters are opposite; each hadron admits only certain partner
  helicities; and with both sides hadrons the two demands must be met at once.
  Two pseudoscalars therefore need the spectators opposite.
*/
void Split_Classifier::AddHH(std::vector<Split_Choice> & out,const Trio & geo,
                             const Flavour & fl,const Flavour & fr,
                             const Flavour & f,const double & mf2,
                             const int & laml,const int & lamr) const {
  Single_Transition_List * sL = Species(fl,f), * sR = Species(fr,f);
  if (sL==NULL || sR==NULL) return;
  double rstot = sqrt(Max(geo.m_stot,0.));
  for (Single_Transition_List::iterator a=sL->begin();a!=sL->end();a++)
    for (Single_Transition_List::iterator b=sR->begin();b!=sR->end();b++) {
      if (rstot<a->first.HadMass()+b->first.HadMass()) continue;
      int la[3], lb[3];
      int na = Hadron_Emission::PartnerHelicities(a->first,fl,f,laml,la);
      int nb = Hadron_Emission::PartnerHelicities(b->first,fr,f,lamr,lb);
      int pick = 0; bool okhel = false;
      for (int x=0;x<na && !okhel;x++)
        for (int y=0;y<nb && !okhel;y++)
          if (la[x]==-lb[y]) { pick = la[x]; okhel = true; }
      if (!okhel) continue;
      Split_Choice c;
      c.m_popped = f;
      c.m_type = Split_Type::HH;
      c.m_zmin = c.m_zmax = ZForMassL(geo,mf2,a->first.HadMass(),0.);
      c.m_weight = a->second*b->second*hadpars->GetConstituents()->TotWeight(f);
      c.m_hl = a->first; c.m_hr = b->first;
      c.m_lamleft = pick; c.m_lamright = -pick;
      if (c.m_weight>0.) out.push_back(c);
    }
}

/*!
  Every option, one entry per (type, flavour, species).

  Each side contributes one condition in z, opposite in direction because the
  left mass rises with z and the right falls.  A cluster side gives an
  inequality and a hadron side an equality, so CC, CH, HC and HH leave 1, 0, 0
  and -1 free parameters.
*/
std::vector<Split_Choice>
Split_Classifier::Options(Proto_Particle * left,Proto_Particle * gluon,
                          Proto_Particle * right) const {
  std::vector<Split_Choice> out;
  if (left==NULL || gluon==NULL || right==NULL) return out;
  if (!gluon->Flavour().IsGluon()) return out;
  Trio geo = Geometry(left,gluon,right);
  if (!geo.Valid()) return out;
  const Flavour & fl = left->Flavour(), & fr = right->Flavour();
  int laml = left->Spin().Helicity(), lamr = right->Spin().Helicity();
  for (size_t i=0;i<m_flavs.size();i++) {
    const Flavour & f = m_flavs[i];
    double mf2 = sqr(hadpars->KinMass(f));
    double m2hl = TwoHadronMass(fl,f), m2hr = TwoHadronMass(fr,f);
    //! all bounds at kT = 0, which is where the flavours are chosen
    double zcl = (m2hl>0.)?ZForMassL(geo,mf2,m2hl,0.):-1.;
    double zcr = (m2hr>0.)?ZForMassR(geo,mf2,m2hr,0.):-1.;
    if (zcl<0.) zcl = 2.;
    if (zcr<0.) zcr = -1.;
    AddCC(out,geo,f,mf2,zcl,zcr);
    AddCH(out,geo,fr,f,mf2,lamr,zcl,false);   // hadron on the right
    AddCH(out,geo,fl,f,mf2,laml,zcr,true);    // hadron on the left
    AddHH(out,geo,fl,fr,f,mf2,laml,lamr);
  }
  return out;
}

/*!
  The priority, then the weight within the class chosen.
*/
Split_Choice Split_Classifier::Select(Proto_Particle * left,
                                      Proto_Particle * gluon,
                                      Proto_Particle * right) const {
  std::vector<Split_Choice> all(Options(left,gluon,right));
  Split_Type order[4] = { Split_Type::CC, Split_Type::CH,
                          Split_Type::HC, Split_Type::HH };
  for (int pass=0;pass<3;pass++) {
    std::vector<const Split_Choice *> here;
    double tot = 0.;
    for (size_t i=0;i<all.size();i++) {
      //! pass 1 puts CH and HC in one draw: they are the same class and the
      //! asymmetry between them is what the weights are there to express
      bool take = (pass==0 && all[i].m_type==order[0]) ||
                  (pass==1 && (all[i].m_type==order[1] ||
                               all[i].m_type==order[2])) ||
                  (pass==2 && all[i].m_type==order[3]);
      if (!take) continue;
      here.push_back(&all[i]); tot += all[i].m_weight;
    }
    if (here.empty() || tot<=0.) continue;
    double r = ran->Get()*tot, acc = 0.;
    for (size_t i=0;i<here.size();i++) {
      acc += here[i]->m_weight;
      if (r<acc) return *here[i];
    }
    return *here.back();
  }
  return Split_Choice();
}
