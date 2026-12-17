#include "SPINDLE++/Formation/Singlet_Mass_Shifter.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Message.H"
#include <algorithm>

using namespace SPINDLE;
using namespace ATOOLS;

std::string Singlet_Mass_Shifter::ToString(const Donors & d) {
  switch (d) {
  case Donors::grouped:     return "per singlet, then in groups";
  case Donors::democratic:  return "democratic";
  case Donors::per_singlet: return "per singlet";
  }
  return "unknown";
}

Singlet_Mass_Shifter::
Singlet_Mass_Shifter(std::list<Singlet *> * singlets,
                     std::list<Proto_Particle *> * hadrons) :
  p_singlets(singlets), p_hadrons(hadrons), p_stransitions(NULL),
  m_mpi0(0.13498), m_donors(Donors::grouped), m_donor(0) {}

void Singlet_Mass_Shifter::Init() {
  m_shifter.Init();
  m_donors   = Donors(hadpars->Option("massification_donors"));
  m_donor    = hadpars->Option("singlet_rescue_donor");
  p_stransitions = hadpars->GetSingleTransitions();
  m_pion = p_stransitions->GetLightestTransition(
             Flavour_Tools::OrderedPair(Flavour(kf_u),Flavour(kf_u).Bar()));
  if (m_pion.Kfcode()!=kf_none && m_pion.HadMass()>0.)
    m_mpi0 = m_pion.HadMass();
  msg_Info()<<"SPINDLE Singlet_Mass_Shifter: the momentum the mass shells "
            <<"cost is donated "<<ToString(m_donors)<<".\n";
}

bool Singlet_Mass_Shifter::operator()() {
  return ( ShiftAll() && RescueAll() );
}

// ------------------------------------------------------------ phase 1:
// shift partons on their masses and identify and group "dead" singlets

bool Singlet_Mass_Shifter::ShiftAll() {
  if (m_donors==Donors::democratic) {
    if (ShiftTogether(*p_singlets)) return true;
    msg_Error()<<METHOD<<": the parton ensemble could not be put on shell -- "
               <<"rejecting the event; there is nothing outside it to borrow "
               <<"from.\n";
    return false;
  }
  std::list<Singlet *> dead;
  if (!ShiftEach(dead)) return false;
  // only the grouped scheme shifts the dead singlets together; otherwise
  // or if that fails they stay "dead" and go to the rescue system
  if (m_donors==Donors::grouped && !dead.empty()) ShiftGroup(dead);
  return true;
}

bool Singlet_Mass_Shifter::
ShiftTogether(const std::list<Singlet *> & singlets) {
  const Shift_Result r = m_shifter(Singlet::Partons(singlets));
  if (!r.ok()) return false;
  return true;
}

bool Singlet_Mass_Shifter::ShiftEach(std::list<Singlet *> & dead) {
  for (Singlet * s : *p_singlets) {
    const Shift_Result r = m_shifter(Singlet::Partons(s));
    if (r.ok())                       continue;
    if (r.status==Shift_Status::dead) { dead.push_back(s); continue; }
    msg_Error()<<METHOD<<": a singlet of "<<s->size()<<" partons and mass "
               <<sqrt(Max(s->Momentum().Abs2(),0.))<<" could not be shifted"
	       <<" and there is no route to rescue "
               <<"("<<Mass_Shifter::ToString(r.status)<<") -- rejecting the event.\n";
    return false;
  }
  return true;
}

void Singlet_Mass_Shifter::ShiftGroup(const std::list<Singlet *> & dead) {
  std::list<Singlet *> group = dead;
  for (;;) {
    if (ShiftTogether(group)) {
      Spindle_Analysis::Instance().Fill("massification_group",
                                        double(group.size()));
      return;
    }
    Singlet * next = NearestTo(group);
    if (next==NULL) return;
    group.push_back(next);
  }
}

Singlet * Singlet_Mass_Shifter::NearestTo(const std::list<Singlet *> & group,
                                          const double & mh) const {
  Vec4D P(0.,0.,0.,0.);
  for (Singlet * s : group) P += s->Momentum();
  Singlet * best = NULL;
  double s2best = 0.;
  for (Singlet * s : *p_singlets) {
    if (std::find(group.begin(),group.end(),s)!=group.end() || s->empty())
      continue;
    const Vec4D R = s->Momentum();
    const double s2 = (P+R).Abs2();
    if (mh>0. && (R.Abs2()<=0. || s2<=0. || sqrt(s2)<mh+sqrt(R.Abs2())))
      continue;
    if (best==NULL || s2<s2best) { best = s; s2best = s2; }
  }
  return best;
}

// ---------------------------------------------------
// phase 2: the rescue of dead singlets

/*!
  The decision, as the header's list says.
*/
Rescue_Method Singlet_Mass_Shifter::Method(Singlet * s) const {
  if (s==NULL || s->empty() || !Dead(s)) return Rescue_Method::none;
  if (Neutral(s)) return Rescue_Method::annihilate;
  const Flavour h = Hadron(s);
  const double M2 = s->Momentum().Abs2();
  if (h.Kfcode()!=kf_none && M2>0. && sqrt(M2)>=h.HadMass())
    return Rescue_Method::radiate;
  return Rescue_Method::transit;
}

bool Singlet_Mass_Shifter::Dead(Singlet * s) {
  const double M2 = s->Mass2();
  if (M2<=0.) return true;
  double msum = 0.;
  for (Proto_Particle * p : *s) msum += p->CurrentMass();
  return sqrt(M2)<=msum;
}

/*!
  Two identical particles from the singlet's own momentum.
*/
bool Singlet_Mass_Shifter::Annihilate(Singlet * s,std::vector<Flavour> & fl,
                                      std::vector<Vec4D> & p) const {
  const Vec4D P = s->Momentum();
  if (P.Abs2()<=0.) return false;
  const double M = sqrt(P.Abs2());
  Flavour f1,f2;
  //! pi0 pi0 if they fit: the content q qbar of one kf carries no charge
  if (M>2.*m_mpi0+1.e-6) { f1 = m_pion; f2 = m_pion; }
  else { f1 = Flavour(kf_photon); f2 = Flavour(kf_photon); }
  Vec4D p1,p2;
  double m1 = (f1.Kfcode()==kf_photon)?0.:m_mpi0, m2 = m1;
  if (!Mass_Shifter::TwoBody(P,m1,m2,p1,p2)) return false;
  fl.push_back(f1); p.push_back(p1);
  fl.push_back(f2); p.push_back(p2);
  return true;
}

/*!
  The hadron on its shell and a massless photon; false if the singlet lies
  below the hadron's mass or its content has no hadron.
*/
bool Singlet_Mass_Shifter::Radiate(Singlet * s,std::vector<Flavour> & fl,
                                   std::vector<Vec4D> & p) const {
  const Flavour h = Hadron(s);
  if (h.Kfcode()==kf_none) return false;
  Vec4D ph,pg;
  if (!Mass_Shifter::TwoBody(s->Momentum(),h.HadMass(),0.,ph,pg)) return false;
  fl.push_back(h);                 p.push_back(ph);
  fl.push_back(Flavour(kf_photon)); p.push_back(pg);
  return true;
}

/*!
  From the single transitions of the content, ordered triplet first.
*/
Flavour Singlet_Mass_Shifter::Hadron(Singlet * s) const {
  if (s==NULL || s->empty()) return Flavour(kf_none);
  return p_stransitions->GetLightestTransition(
           Flavour_Tools::OrderedPair(s->front()->Flavour(),
                                      s->back()->Flavour()));
}

/*!
  A ring of gluons counts as neutral: it has no flavour to keep.
*/
bool Singlet_Mass_Shifter::Neutral(Singlet * s) {
  if (s->empty()) return false;
  Flavour f1 = s->front()->Flavour(), f2 = s->back()->Flavour();
  if (f1.IsGluon() || f2.IsGluon()) return true;   // a pure gluon ring is neutral
  return (f1.Kfcode()==f2.Kfcode() && f1.IsAnti()!=f2.IsAnti());
}

bool Singlet_Mass_Shifter::RescueAll() {
  const std::vector<Singlet *> singlets(p_singlets->begin(),p_singlets->end());
  for (Singlet * singlet : singlets) {
    const Rescue_Method method = Method(singlet);
    if (method==Rescue_Method::none) continue;
    if (!Rescue(singlet,method)) return false;
  }
  return true;
}

bool Singlet_Mass_Shifter::
Rescue(Singlet * singlet,const Rescue_Method & method) {
  std::vector<ATOOLS::Flavour> flavs;
  std::vector<ATOOLS::Vec4D>   moms;
  bool ok = false;
  switch (method) {
  case Rescue_Method::annihilate:
    ok = Annihilate(singlet,flavs,moms);
    break;
  case Rescue_Method::radiate:
    ok = Radiate(singlet,flavs,moms);
    break;
  case Rescue_Method::transit:
    ok = Transit(singlet,flavs,moms);
    break;
  default:
    break;
  }
  if (!ok) return false;
  Spindle_Analysis::Instance().Fill("singlet_rescue",double(int(method)));
  MakeHadrons(singlet,flavs,moms);
  p_singlets->remove(singlet);
  delete singlet;
  return true;
}

bool Singlet_Mass_Shifter::Transit(Singlet * s,
                                   std::vector<ATOOLS::Flavour> & fl,
                                   std::vector<ATOOLS::Vec4D> & p) {
  const Flavour hadron = Hadron(s);
  if (hadron.Kfcode()==kf_none) {
    msg_Error()<<METHOD<<": no hadron of content "<<s->front()->Flavour()<<" "
               <<s->back()->Flavour()<<" exists in the multiplet table.\n";
    return false;
  }
  std::vector<Proto_Particle *>
    donors = Singlet::Partons(DonorsFor(s,hadron.HadMass()));
  Vec4D ph;
  bool ok = !donors.empty() &&
            m_shifter.Rebalance(s->Momentum(),hadron.HadMass(),donors,ph)==
            Shift_Status::ok;
  if (!ok && p_recoil!=NULL && !p_recoil->empty()) {
    donors.insert(donors.end(),p_recoil->begin(),p_recoil->end());
    ok = m_shifter.Rebalance(s->Momentum(),hadron.HadMass(),donors,ph)==
         Shift_Status::ok;
  }
  if (!ok) return false;
  fl.push_back(hadron); p.push_back(ph);
  return true;
}

std::list<Singlet *>
Singlet_Mass_Shifter::DonorsFor(Singlet * s,const double & mh) const {
  std::list<Singlet *> donors;
  if (m_donor==1) {
    Singlet * one = NearestTo({s},mh);
    if (one!=NULL) donors.push_back(one);
  }
  else
    for (Singlet * o : *p_singlets)
      if (o!=s && !o->empty()) donors.push_back(o);
  return donors;
}

void Singlet_Mass_Shifter::MakeHadrons(Singlet * s,
                                       const std::vector<ATOOLS::Flavour> & fl,
                                       const std::vector<ATOOLS::Vec4D> & p) {
  for (size_t i=0;i<fl.size() && i<p.size();i++) {
    Proto_Particle * h = new Proto_Particle(fl[i],p[i]);
    h->SetPosition(Proto_Particle::MeanPosition({s->front(),s->back()}));
    if (fl[i].Kfcode()!=kf_photon) h->Inherit(s->front(),s->back());
    p_hadrons->push_back(h);
    Spindle_Analysis::Instance().
      FillHadron(long(fl[i].Kfcode()),
                 Spindle_Analysis::Origin::singlet_rescue,p[i]);
  }
}
