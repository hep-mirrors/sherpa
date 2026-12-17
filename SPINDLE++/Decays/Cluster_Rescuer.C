#include "SPINDLE++/Decays/Cluster_Rescuer.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include <algorithm>
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"

using namespace SPINDLE;
using namespace ATOOLS;

Cluster_Rescuer::Cluster_Rescuer() :
  p_tohadrons(NULL), p_dtrans(NULL), p_strans(NULL), m_localpartner(true) {}

void Cluster_Rescuer::Init(Cluster_To_Hadrons * tohadrons,
                           const bool & localpartner) {
  p_tohadrons    = tohadrons;
  m_localpartner = localpartner;
  p_dtrans       = hadpars->GetDoubleTransitions();
  p_strans       = hadpars->GetSingleTransitions();
}

bool Cluster_Rescuer::IsStuck(Cluster * cl) const {
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  const double pair = PairMass(cl), one = TransitMass(cl);
  return !(pair>0. && M>=pair) && !(one>0. && M>=one);
}

//! the lightest hadron this content can become, from the transition table
double Cluster_Rescuer::TransitMass(Cluster * cl) const {
  if (p_strans==NULL) return -1.;
  const Flavour h = p_strans->GetLightestTransition(
                      Flavour_Pair((*cl)[0]->Flavour(),(*cl)[1]->Flavour()));
  return (h==Flavour(kf_none)) ? -1. : h.HadMass();
}

//! the lightest pair whose (L,S) the cluster's J and parity permit
double Cluster_Rescuer::PairMass(Cluster * cl) const {
  if (p_dtrans==NULL || p_tohadrons==NULL) return -1.;
  Double_Transition_List * dtl = NULL;
  try { dtl = (*p_dtrans)[Flavour_Pair((*cl)[0]->Flavour(),(*cl)[1]->Flavour())]; }
  catch (...) { return -1.; }
  if (dtl==NULL) return -1.;
  const Multiplet_Table & table = p_tohadrons->Table();
  double best = -1.;
  for (Double_Transition_List::iterator it=dtl->begin();it!=dtl->end();it++) {
    const Hadron_Entry * e1 = table.Entry(it->first.first);
    const Hadron_Entry * e2 = table.Entry(it->first.second);
    if (e1==NULL || e2==NULL || AllowedLS(cl->TwoJ(),cl->P(),*e1,*e2).empty()) continue;
    const double m = it->first.first.HadMass()+it->first.second.HadMass();
    if (best<0. || m<best) best = m;
  }
  return best;
}

//! see the header: near-first, heavier pair to break ties, every candidate kept
std::vector<std::pair<double,size_t> >
Cluster_Rescuer::Partners(const std::vector<Cluster *> & live,
                          const std::vector<char> & done,
                          const size_t & k) const {
  std::vector<std::pair<double,size_t> > cand;
  for (size_t m=0;m<live.size();m++) {
    if (m==k || done[m]) continue;
    double s = (live[m]->Momentum()+live[k]->Momentum()).Abs2();
    double key = m_localpartner ?
                 -double(m>k ? m-k : k-m)+1.e-6*s :
                 s;
    cand.push_back(std::make_pair(key,m));
  }
  std::sort(cand.begin(),cand.end(),
            std::greater<std::pair<double,size_t> >());
  return cand;
}

/*!
  One option of the transit branch.  The cluster can become a hadron alone; the
  question is what it costs.
*/
bool Cluster_Rescuer::TryTransit(const Option & o,std::vector<Cluster *> & live,
                                 std::vector<char> & done,const size_t & k,
                                 std::list<Proto_Particle *> & hadrons,
                                 bool & borrowed) const {
  if (o==Option::t_photon)       return HadronPhoton(live,done,k,hadrons);
  if (o==Option::t_borrow_decay) return BorrowDecay(live,done,k,hadrons,borrowed);
  return BorrowSingle(live,done,k,hadrons,borrowed);
}

//! C -> h gamma, which needs nothing from anybody
bool Cluster_Rescuer::HadronPhoton(std::vector<Cluster *> & live,
                                   std::vector<char> & done,const size_t & k,
                                   std::list<Proto_Particle *> & hadrons) const {
  Flavour g1,g2; Vec4D q1,q2;
  if (!p_tohadrons->ForceHadronPhoton(live[k],g1,q1,g2,q2)) return false;
  hadrons.push_back(AtVertex(new Proto_Particle(g1,q1),live[k],2));
  hadrons.push_back(AtVertex(new Proto_Particle(g2,q2),live[k],-1));
  done[k] = 1;
  return true;
}

/*!
  Borrow from a partner up to the cluster's lightest pair threshold and decay
  it to two hadrons, the one option that costs no hadron; if the decay fails
  both momenta are put back, so the partner never pays for nothing.
*/
bool Cluster_Rescuer::BorrowDecay(std::vector<Cluster *> & live,
                                  std::vector<char> & done,const size_t & k,
                                  std::list<Proto_Particle *> & hadrons,
                                  bool & borrowed) const {
  for (const auto & c : Partners(live,done,k)) {
    if (done[k]) break;
    Cluster * pt = live[c.second];
    const Vec4D savecl = live[k]->Momentum(), savept = pt->Momentum();
    if (!p_tohadrons->BorrowForPair(live[k],pt)) continue;
    Flavour h1,h2; Vec4D q1,q2;
    if ((*p_tohadrons)(live[k],h1,q1,h2,q2)) {
      hadrons.push_back(AtVertex(new Proto_Particle(h1,q1),live[k],0));
      hadrons.push_back(AtVertex(new Proto_Particle(h2,q2),live[k],1));
      done[k] = 1; borrowed = true;
    }
    else { live[k]->SetMomentum(savecl); pt->SetMomentum(savept); }
  }
  return done[k]!=0;
}

//! C -> h, the deficit paid by a partner's recoil
bool Cluster_Rescuer::BorrowSingle(std::vector<Cluster *> & live,
                                   std::vector<char> & done,const size_t & k,
                                   std::list<Proto_Particle *> & hadrons,
                                   bool & borrowed) const {
  for (const auto & c : Partners(live,done,k)) {
    if (done[k]) break;
    Flavour f; Vec4D p;
    if (!p_tohadrons->ForceSingle(live[k],live[c.second],f,p,true)) continue;
    hadrons.push_back(AtVertex(new Proto_Particle(f,p),live[k],2));
    done[k] = 1; borrowed = true;
  }
  return done[k]!=0;
}

/*!
  A diquark as its two quarks.  kf = q1 q2 0 (2S+1), so the two quark digits
  are the thousands and hundreds places; an antidiquark gives two antiquarks.
*/
bool Cluster_Rescuer::DiQuarkToQuarks(const Flavour & di,
                                      Flavour & q1,Flavour & q2) {
  if (!di.IsDiQuark()) return false;
  long kf = labs(long(di.Kfcode()));
  q1 = Flavour((kf_code)(kf/1000));
  q2 = Flavour((kf_code)((kf/100)%10));
  if (di.IsAnti()) { q1 = q1.Bar(); q2 = q2.Bar(); }
  return true;
}

/*!
  Diquark-antidiquark into two mesons.

  $(q_1q_2)(\bar q_3\bar q_4)$ has no quark to annihilate against in general:
  the natural thing is to re-pair the four quarks crosswise into two colour
  singlets, $(q_1\bar q_3)(q_2\bar q_4)$ or $(q_1\bar q_4)(q_2\bar q_3)$, and
  let each become its lightest hadron.  Both pairings are tried and the one
  whose two hadrons fit inside the cluster mass is used; if both fit, the
  lighter total wins, which keeps the most energy for the kinematics.

  Baryon number is conserved: a diquark carries $2/3$ and an antidiquark
  $-2/3$, so the cluster is a meson-meson system to begin with and two mesons
  is the natural, not the exceptional, outcome.
*/
bool Cluster_Rescuer::AnnihilateToMesons(Cluster * cl,
                                         std::list<Proto_Particle *> & hadrons) const {
  if (p_strans==NULL || p_tohadrons==NULL) return false;
  Flavour a1,a2,b1,b2;
  if (!DiQuarkToQuarks((*cl)[0]->Flavour(),a1,a2) ||
      !DiQuarkToQuarks((*cl)[1]->Flavour(),b1,b2)) return false;
  std::vector<std::pair<double,std::pair<Flavour,Flavour> > > cand;
  const double tot = MesonPairs(cl,a1,a2,b1,b2,cand);
  if (cand.empty() || tot<=0.) return false;
  double disc = tot*ran->Get();
  for (const auto & c : cand) {
    disc -= c.first;
    if (disc<=0.) return Pair(cl,c.second.first,c.second.second,hadrons);
  }
  return Pair(cl,cand.back().second.first,cand.back().second.second,hadrons);
}

/*!
  Both crosswise pairings of the four quarks into colour singlets, and for
  each every hadron pair the transition tables offer that fits in the cluster,
  weighted by w1 w2 PairWeight: the wave-function content times q* and the
  barriers over the (L,S) the cluster's J and parity allow.  Sampled, not
  maximised, so a content does not always give the same two hadrons.
*/
double Cluster_Rescuer::MesonPairs(Cluster * cl,const Flavour & a1,const Flavour & a2,
                                   const Flavour & b1,const Flavour & b2,
                                   std::vector<std::pair<double,
                                     std::pair<Flavour,Flavour> > > & cand) const {
  double tot = 0.;
  for (int p=0;p<2;p++) {
    Single_Transition_List * l1 = (*p_strans)[Flavour_Pair(a1,p==0 ? b1 : b2)];
    Single_Transition_List * l2 = (*p_strans)[Flavour_Pair(a2,p==0 ? b2 : b1)];
    if (l1==NULL || l2==NULL) continue;
    for (const auto & t1 : *l1)
      for (const auto & t2 : *l2) {
        const double w = t1.second*t2.second*p_tohadrons->PairWeight(cl,t1.first,t2.first);
        if (w<=0.) continue;
        tot += w;
        cand.push_back(std::make_pair(w,std::make_pair(t1.first,t2.first)));
      }
  }
  return tot;
}

/*!
  Not two mesons.  It looks for a quark the two diquarks have in common,
  annihilates that pair, and makes the residual quark-antiquark into one hadron
  plus a photon -- so it costs a hadron and leaks energy, the same two
  objections C -> h gamma earns.  The fallback for a content with no
  crosswise meson assignment.

  The heaviest transition below the cluster mass is taken: \code{rbegin()} on
  the list with a mass test.  That is the opposite of the convention
  elsewhere in the module, where the lightest transition is the threshold,
  and places as much of the mass as possible in the hadron rather than the
  photon.
*/
bool Cluster_Rescuer::AnnihilateToHadronPhoton(Cluster * cl,
                                               std::list<Proto_Particle *> & hadrons) const {
  if (p_strans==NULL) return false;
  Flavour a1,a2,b1,b2;
  if (!DiQuarkToQuarks((*cl)[0]->Flavour(),a1,a2) ||
      !DiQuarkToQuarks((*cl)[1]->Flavour(),b1,b2)) return false;
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  const Flavour qa[2] = { a1, a2 }, qb[2] = { b1, b2 };
  for (int i=0;i<2;i++)
    for (int j=0;j<2;j++) {
      if (qa[i].Kfcode()!=qb[j].Kfcode()) continue;   // the annihilating pair
      const Flavour h = HeaviestBelow(Flavour_Pair(qb[1-j],qa[1-i]),M);
      if (h.Kfcode()!=kf_none) return Pair(cl,h,Flavour(kf_photon),hadrons);
    }
  return false;
}

//! the heaviest hadron of this content lighter than M, kf_none if none
Flavour Cluster_Rescuer::HeaviestBelow(const Flavour_Pair & res,const double & M) const {
  Flavour h = kf_none;
  Single_Transition_List * tl = (*p_strans)[res];
  if (tl==NULL) return h;
  for (const auto & t : *tl)
    if (t.first.HadMass()<M && (h==Flavour(kf_none) || t.first.HadMass()>h.HadMass()))
      h = t.first;
  return h;
}

bool Cluster_Rescuer::TryStuck(const Option & o,std::vector<Cluster *> & live,
                               std::vector<char> & done,const size_t & k,
                               std::list<Proto_Particle *> & hadrons,
                               bool & borrowed) const {
  if (o==Option::s_annihilate_mesons) {
    bool ok = AnnihilateToMesons(live[k],hadrons) ||
              AnnihilateToHadronPhoton(live[k],hadrons);
    if (ok) { done[k] = 1;  }
    return ok;
  }
  std::vector<std::pair<double,size_t> > cand(Partners(live,done,k));
  for (size_t c=0;c<cand.size() && !done[k];c++) {
    Flavour f; Vec4D p;
    if (p_tohadrons->ForceSingle(live[k],live[cand[c].second],f,p,false)) {
      hadrons.push_back(AtVertex(new Proto_Particle(f,p),live[k],2));
      done[k] = 1; borrowed = true;  
    }
  }
  return done[k]!=0;
}

//! both constituents gluons: no flavour content, hence its own branch
bool Cluster_Rescuer::TwoGluons(Cluster * cl) {
  return (*cl)[0]->Flavour().IsGluon() && (*cl)[1]->Flavour().IsGluon();
}

/*!
  Two particles of the given flavours, back to back in the cluster rest frame,
  isotropic.  Every imposed-flavour option needs exactly this and nothing more.

  Isotropic, since the decay angle the cluster's own J predicts does not
  apply to a flavour the model did not choose; C -> h gamma is flat in ct for
  the same reason.  g_borrow_split, which lets the cluster pick its own
  flavour and decay, comes first.
*/
bool Cluster_Rescuer::Pair(Cluster * cl,const Flavour & f1,const Flavour & f2,
                           std::list<Proto_Particle *> & hadrons) const {
  Vec4D P = cl->Momentum();
  double s = P.Abs2();
  if (s<=0.) return false;
  double rs = sqrt(s), m1 = f1.HadMass(), m2 = f2.HadMass();
  if (m1+m2>=rs) return false;
  double lam = (s-sqr(m1+m2))*(s-sqr(m1-m2));
  double q = sqrt(Max(lam,0.))/(2.*rs);
  double ct = 2.*ran->Get()-1., st = sqrt(Max(1.-ct*ct,0.));
  double ph = 2.*M_PI*ran->Get();
  Vec3D n(st*cos(ph),st*sin(ph),ct);
  Vec4D p1(sqrt(m1*m1+q*q), q*n), p2(sqrt(m2*m2+q*q),(-1.*q)*n);
  Poincare(P).BoostBack(p1); Poincare(P).BoostBack(p2);
  hadrons.push_back(AtVertex(new Proto_Particle(f1,p1),cl,2));
  hadrons.push_back(AtVertex(new Proto_Particle(f2,p2),cl,2));
  return true;
}

/*!
  One option of the two-gluon branch.

  g_borrow_split is first by default and is the only one that does not impose a
  flavour: it borrows until the ring can split and then lets the ordinary decay
  choose.  The others put a flavour in by hand, which is why they are fallbacks
  and not the policy.
*/
bool Cluster_Rescuer::TryGluonic(const Option & o,std::vector<Cluster *> & live,
                                 std::vector<char> & done,const size_t & k,
                                 std::list<Proto_Particle *> & hadrons,
                                 bool & borrowed) const {
  Cluster * cl = live[k];
  if (o==Option::g_borrow_split) return BorrowDecay(live,done,k,hadrons,borrowed);
  bool ok = false;
  if (o==Option::g_neutral) {
    //! eta pi0 if it fits, else two pi0: no recoil partner needed
    const Flavour eta = kf_eta, pi0 = kf_pi;
    ok = Pair(cl,pi0,(sqrt(Max(cl->Momentum().Abs2(),0.))>eta.HadMass()+pi0.HadMass())
                      ? eta : pi0,hadrons);
  }
  else if (o==Option::g_charged)
    ok = Pair(cl,Flavour(kf_pi_plus),Flavour(kf_pi_plus).Bar(),hadrons);
  else if (o==Option::g_photons)
    ok = Pair(cl,Flavour(kf_photon),Flavour(kf_photon),hadrons);
  if (ok) done[k] = 1;
  return ok;
}

/*!
  The branch is chosen by the classifier.

  A stuck cluster, one that cannot manage alone, borrows first and then
  annihilates, into two mesons or a hadron and a photon, and falls back on
  the transit options; any other goes to the transit options in their
  written order.  A cluster none of them rescues fails the attempt.
*/
bool Cluster_Rescuer::Rescue(std::vector<Cluster *> & live,
                             std::vector<char> & done,const size_t & k,
                             std::list<Proto_Particle *> & hadrons,
                             bool & borrowed) const {
  borrowed = false;
  if (p_tohadrons==NULL) return false;
  //! a two-gluon ring has no flavour content, so no threshold to compare
  if (TwoGluons(live[k])) {
    for (int i=0;i<4 && !done[k];i++)
      TryGluonic(Option(i),live,done,k,hadrons,borrowed);
    return done[k]!=0;
  }
  const bool stuck = IsStuck(live[k]);
  if (stuck) {
    TryStuck(Option::s_borrow_transit,live,done,k,hadrons,borrowed);
    if (!done[k]) TryStuck(Option::s_annihilate_mesons,live,done,k,hadrons,borrowed);
  }
  for (int i=0;i<3 && !done[k];i++)
    TryTransit(Option(i),live,done,k,hadrons,borrowed);
  return done[k]!=0;
}

