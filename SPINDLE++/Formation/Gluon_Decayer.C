#include "SPINDLE++/Formation/Gluon_Decayer.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Constituents.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include <algorithm>
#include <iterator>
#include "ATOOLS/Org/Message.H"


using namespace SPINDLE;
using namespace ATOOLS;

Gluon_Decayer::Gluon_Decayer(Cluster_List * clusters) :
  p_clusters(clusters), p_singlet(NULL), m_spinrot(true), p_tools(NULL) {}

void Gluon_Decayer::Init(const Split_Tools & tools) {
  m_spinrot = hadpars->Switch("spin_recoil_rotation");
  p_tools = &tools;
  m_spin.Init();
  m_flavs.clear();
  Constituents * constituents = hadpars->GetConstituents();
  for (FlavCCMap::const_iterator entry=constituents->CCMap.begin();
       entry!=constituents->CCMap.end();entry++) {
    if (Constituents::HasHeavyFlavour(entry->first) || entry->first.IsGluon())
      continue;
    m_flavs.push_back(entry->first);
  }
  msg_Info()<<"SPINDLE Gluon_Decayer: "<<m_flavs.size()
            <<" break flavours.\n";
}

// ------------------------------------------------------- walking a singlet

//! the singlets in turn: a gluon ring is cut open first, a string is walked
bool Gluon_Decayer::operator()(std::list<Singlet *> * singlets) {
  Spindle_Analysis::Instance().SetStage(Spindle_Analysis::Stage::formation);
  Vec4D pin = MadeMomentum();
  for (Singlet * singlet : *singlets) pin += singlet->Momentum();
  while (!singlets->empty()) {
    p_singlet = singlets->front();
    const bool ok = IsRing(p_singlet) ?
                    DecayRing() : TreatSinglet(p_singlet);
    if (!ok) {
      Cluster::DeleteAll(*p_clusters);
      return false;
    }
    singlets->pop_front();
    delete p_singlet;
  }
  p_singlet = NULL;
  if (!MomentumIsConserved(pin)) {
    Cluster::DeleteAll(*p_clusters);
    return false;
  }
  FillAnalysis();
  return true;
}

/*!
  The slowest gluon of every piece the singlet has fallen into goes first,
  judged in the singlet's rest frame; once no gluon is left, each piece is a
  cluster.
*/
bool Gluon_Decayer::TreatSinglet(Singlet * singlet) {
  p_singlet = singlet;
  if (!ValidEnds()) return false;
  m_pieces.assign(1,singlet);
  m_frame = singlet->Momentum();
  bool ok = true;
  Singlet::iterator g;
  while (ok && (p_singlet = Slowest(g))!=NULL) ok = Step(g);
  for (Singlet * piece : m_pieces) {
    p_singlet = piece;
    if (ok && !piece->empty()) ok = MakeCluster();
    if (piece!=singlet) delete piece;
  }
  m_pieces.clear();
  p_singlet = singlet;
  return ok;
}

/*!
  The last gluon of a piece goes to the endpoint, split in place if the
  endpoint refuses, absorbed only if neither works.
*/
bool Gluon_Decayer::LastOfPiece() {
  if (LastGluon() || SplitInPlace(std::next(p_singlet->begin()))) return true;
  if (!Absorb(TakeFront())) return false;
  Spindle_Analysis::Instance().Fill("gluon_outcome",
                                    double(int(Gluon_Outcome::absorbed)));
  return true;
}

/*!
  Quark ends, and end pairs of non-negative mass squared: two on-shell
  partons cannot have less, so a negative one means broken momenta.
*/
bool Gluon_Decayer::ValidEnds() const {
  if (p_singlet==NULL || p_singlet->size()<2) return false;
  if (EndAt(true)->Flavour().IsGluon() || EndAt(false)->Flavour().IsGluon()) {
    msg_Error()<<METHOD<<": singlet does not end on a quark ("
               <<EndAt(true)->Flavour()<<" ... "<<EndAt(false)->Flavour()
               <<"); rings are not handled here.\n";
    return false;
  }
  if (p_singlet->size()<3) return true;
  const double front_mass2 = (EndAt(true)->Momentum()+
                              (*GluonAt(true))->Momentum()).Abs2();
  const double back_mass2 = (EndAt(false)->Momentum()+
                             (*GluonAt(false))->Momentum()).Abs2();
  if (front_mass2>=0. && back_mass2>=0.) return true;
  msg_Error()<<METHOD<<": an end pair has a negative mass squared (front "
             <<front_mass2<<", back "<<back_mass2
             <<") -- the singlet's momenta are broken.\n";
  return false;
}

/*!
  Three partons: both clusters at once, the spectators now theirs, so only
  the gluon is left to delete.  The trio goes to the analysis.
*/
bool Gluon_Decayer::LastGluon() {
  Singlet::iterator parton = p_singlet->begin();
  Proto_Particle * left = *parton++, * gluon = *parton++, * right = *parton;
  if (!gluon->Flavour().IsGluon()) return false;
  const Vec4D Q = left->Momentum()+gluon->Momentum()+right->Momentum();
  const bool first = ran->Get()<0.5;
  for (const bool lspec : {first,!first}) {
    Cluster * cs = NULL, * co = NULL;
    if (!p_tools->Cluster().EndpointSplit(lspec ? left : right,gluon,
                                          lspec ? right : left,NULL,cs,co))
      continue;
    p_clusters->push_back(cs);
    p_clusters->push_back(co);
    p_singlet->clear();
    delete gluon;
    Spindle_Analysis::Instance().FillEndpoint(Q);
    return true;
  }
  return false;
}

bool Gluon_Decayer::MakeCluster() {
  if (p_singlet->size()!=2) return false;
  Proto_Particle * first = p_singlet->front(), * second = p_singlet->back();
  p_singlet->clear();                     // the cluster owns them now
  Cluster * cluster = new Cluster(first,second);
  m_spin(cluster);
  p_clusters->push_back(cluster);
  return true;
}

bool Gluon_Decayer::IsRing(const Singlet * s) {
  if (s==NULL || s->empty()) return false;
  for (const Proto_Particle * p : *s) if (!p->Flavour().IsGluon()) return false;
  return true;
}

/*!
  A ring has no quark end to walk from: it is cut open at a gluon and walked
  as a string.
*/
bool Gluon_Decayer::DecayRing() {
  if (OpenRing()) return TreatSinglet(p_singlet);
  msg_Error()<<METHOD<<": a ring of "<<p_singlet->size()<<" gluons and mass "
             <<sqrt(Max(p_singlet->Mass2(),0.))<<" cannot be cut open"
             <<" -- rejecting the event.\n";
  return false;
}

bool Gluon_Decayer::OpenRing() {
  if (p_singlet->size()<2) return false;
  Poincare rest(p_singlet->Momentum());
  std::vector<std::pair<double,Singlet::iterator> > order;
  for (Singlet::iterator it=p_singlet->begin();it!=p_singlet->end();it++) {
    Vec4D p = (*it)->Momentum();
    rest.Boost(p);
    order.push_back(std::make_pair(p[0],it));
  }
  std::sort(order.begin(),order.end(),
            [](const std::pair<double,Singlet::iterator> & a,
               const std::pair<double,Singlet::iterator> & b)
            { return a.first<b.first; });
  const std::vector<Proto_Particle *> system(p_singlet->begin(),
                                             p_singlet->end());
  for (const auto & o : order) if (CutRingAt(o.second,system)) return true;
  return false;
}

bool Gluon_Decayer::CutRingAt(Singlet::iterator g,
                              const std::vector<Proto_Particle *> & system) {
  Singlet::iterator l = (g==p_singlet->begin()) ?
                          std::prev(p_singlet->end()) : std::prev(g);
  Singlet::iterator r = (std::next(g)==p_singlet->end()) ?
                        p_singlet->begin() : std::next(g);
  Proto_Particle * gluon = *g, * L = *l, * R = *r;
  const bool left = (L->Momentum()+gluon->Momentum()).Abs2()>=
                    (R->Momentum()+gluon->Momentum()).Abs2();
  Proto_Particle * spec = left ? L : R;
  Split_Result split;
  if (!p_tools->Cluster().DrawPair(spec,gluon,&system,split)) return false;
  //! the back end is an antitriplet, as in every open singlet
  const Flavour back = Flavour_Tools::Partner(Flavour(kf_u),split.f);
  Proto_Particle * b = NULL, * a = NULL;
  p_tools->Cluster().MakePair(spec,gluon,left ? back : back.Bar(),split,b,a);
  //! the ring rotated to start with g, then g taken out: R first, L last
  p_singlet->splice(p_singlet->end(),*p_singlet,p_singlet->begin(),g);
  p_singlet->pop_front();
  delete gluon;
  p_singlet->push_back(left ? b : a);
  p_singlet->push_front(left ? a : b);
  Spindle_Analysis::Instance().Fill("gluon_outcome",
                                    double(int(Gluon_Outcome::split)));
  return true;
}

// --------------------------------------------------------------- one gluon

/*!
  The cluster draw only if the gate is open; a draw the kinematics refuses,
  or a closed gate, leaves absorption.
*/
bool Gluon_Decayer::StepAt(const bool & front) {
  Proto_Particle * end = EndAt(front), * gluon = *GluonAt(front);
  if (!gluon->Flavour().IsGluon()) return false;
  Gluon_Outcome outcome = Gluon_Outcome::failed;
  Split_Result split;
  const std::vector<Proto_Particle *> system(p_singlet->begin(),
                                             p_singlet->end());
  if (ClusterOpen(end,gluon) &&
      p_tools->Cluster().DrawCluster(end,gluon,&system,split)) {
    PlaceCluster(front,split);
    outcome = Gluon_Outcome::cluster;
  }
  else if (Absorb(front)) outcome = Gluon_Outcome::absorbed;
  if (outcome==Gluon_Outcome::failed) return false;
  Spindle_Analysis::Instance().Fill("gluon_outcome",double(int(outcome)));
  return true;
}

/*!
  Inside-outside: the slowest gluon is the one to hadronise first.  Next to
  an end it is walked as any other, with the gates, unless the gate would
  absorb it, when it is split in place with the end as one neighbour; in the
  middle of the chain it is split in place, and only if that is refused
  walked from an end after all.
*/
bool Gluon_Decayer::Step(Singlet::iterator g) {
  if (p_singlet->size()==3) return LastOfPiece();
  const size_t i = std::distance(p_singlet->begin(),g);
  if (i<=1 || i+2>=p_singlet->size()) {
    //! next to an end: walked from it, unless it would be absorbed there
    const bool front = i<=1;
    if (!ClusterOpen(EndAt(front),*g) && SplitInPlace(g))
      return true;
    return StepAt(front);
  }
  return SplitInPlace(g) || StepAt(TakeFront());
}

Singlet * Gluon_Decayer::Slowest(Singlet::iterator & g) const {
  Poincare rest(m_frame);
  Singlet * best = NULL;
  double emin = -1.;
  for (Singlet * piece : m_pieces)
    for (Singlet::iterator it=piece->begin();it!=piece->end();it++) {
      if (!(*it)->Flavour().IsGluon()) continue;
      Vec4D p = (*it)->Momentum();
      rest.Boost(p);
      if (emin<0. || p[0]<emin) { emin = p[0]; best = piece; g = it; }
    }
  return best;
}

/*!
  The front piece is the singlet from its front end to the spectator side's
  daughter, so that daughter pairs with the front end's colour; the back
  piece starts with the other daughter.  The gluon's outcome is "split".
*/
bool Gluon_Decayer::SplitInPlace(Singlet::iterator g) {
  Singlet::iterator l = std::prev(g), r = std::next(g);
  Proto_Particle * gluon = *g, * L = *l, * R = *r;
  const bool left = (L->Momentum()+gluon->Momentum()).Abs2()>=
                    (R->Momentum()+gluon->Momentum()).Abs2();
  Proto_Particle * spec = left ? L : R;
  const std::vector<Proto_Particle *> system(p_singlet->begin(),
                                             p_singlet->end());
  Split_Result split;
  if (!p_tools->Cluster().DrawPair(spec,gluon,&system,split)) return false;
  const Flavour ff = Flavour_Tools::Partner(p_singlet->front()->Flavour(),
                                              split.f);
  Proto_Particle * b = NULL, * a = NULL;
  p_tools->Cluster().MakePair(spec,gluon,left ? ff : ff.Bar(),split,b,a);
  Singlet * back = new Singlet();
  back->splice(back->begin(),*p_singlet,r,p_singlet->end());
  p_singlet->erase(g);
  delete gluon;
  p_singlet->push_back(left ? b : a);
  back->push_front(left ? a : b);
  m_pieces.push_back(back);
  Spindle_Analysis::Instance().Fill("gluon_outcome",
                                    double(int(Gluon_Outcome::split)));
  return true;
}

/*!
  The pair's mass, less the popped quark's, against the two-hadron mass of
  the cluster the end would make with it.
*/
bool Gluon_Decayer::ClusterOpen(Proto_Particle * end,
                                Proto_Particle * gluon) const {
  if (end==NULL || gluon==NULL || !gluon->Flavour().IsGluon()) return false;
  const double pair_mass2 = (end->Momentum()+gluon->Momentum()).Abs2();
  if (pair_mass2<=0.) return false;
  const double pair_mass = sqrt(pair_mass2);
  for (const Flavour & popped : m_flavs) {
    const double needed = p_tools->Cluster().TwoHadronMass(end->Flavour(),popped);
    if (needed>0. && pair_mass-hadpars->KinMass(popped)>=needed) return true;
  }
  return false;
}

// ----------------------------------------------------- what is made of it

/*!
  The cluster of an accepted draw into the cluster list, its other daughter
  in place of the two end partons; the spectator now belongs to the cluster.
*/
void Gluon_Decayer::
PlaceCluster(const bool & front,const Split_Result & split) {
  Proto_Particle * end = EndAt(front), * gluon = *GluonAt(front);
  Cluster * cluster = NULL; Proto_Particle * daughter = NULL;
  p_tools->Cluster().BuildCluster(end,gluon,split,cluster,daughter);
  p_clusters->push_back(cluster);
  ReplaceEnds(front,daughter);
  delete gluon;
}

//! the end parton and its gluon out, the daughter in as the new end
void Gluon_Decayer::
ReplaceEnds(const bool & front,Proto_Particle * daughter) {
  if (front) {
    p_singlet->pop_front(); p_singlet->pop_front();
    p_singlet->push_front(daughter);
  }
  else {
    p_singlet->pop_back(); p_singlet->pop_back();
    p_singlet->push_back(daughter);
  }
}

/*!
  Absorption is a splitting run backwards, so it uses the same map.  A
  singlet-wide rescaling would pay for the merged parton's mass out of every
  parton, including ones far from the gluon; the dipole map pays out of the
  parton beyond it, the one the splitting would have recoiled against.
*/
bool Gluon_Decayer::Absorb(const bool & front) {
  Proto_Particle * end = EndAt(front);
  Singlet::iterator gluon_at(GluonAt(front)), spectator_at(gluon_at);
  if (front) spectator_at++; else spectator_at--;
  Proto_Particle * gluon = *gluon_at, * spectator = *spectator_at;
  Vec4D pmerged, pspectator; double y = -1., z = -1.;
  if (!m_kinematics.Cluster(end->Momentum(),gluon->Momentum(),
                            spectator->Momentum(),sqr(end->CurrentMass()),
                            sqr(gluon->CurrentMass()),
                            sqr(end->CurrentMass()),
                            sqr(spectator->CurrentMass()),
                            pmerged,pspectator,y,z)) return false;
  const Vec4D ptriple = end->Momentum()+gluon->Momentum()+spectator->Momentum();
  Spin_Transport::Move(end,pmerged,ptriple,m_spinrot);
  Spin_Transport::Move(spectator,pspectator,ptriple,m_spinrot);
  p_singlet->erase(gluon_at);
  delete gluon;
  return true;
}

// ------------------------------------------------------------- bookkeeping

Vec4D Gluon_Decayer::MadeMomentum() const {
  Vec4D pmade(0.,0.,0.,0.);
  for (Cluster * cluster : *p_clusters) pmade += cluster->Momentum();
  return pmade;
}

//! formation conserves four-momentum, or the event is rejected
bool Gluon_Decayer::MomentumIsConserved(const Vec4D & pin) const {
  const Vec4D dp = MadeMomentum()-pin;
  const double scale = Max(pin[0],1.);
  for (int i=0;i<4;i++) if (dabs(dp[i])>1.e-6*scale) {
    msg_Error()<<METHOD<<": formation is not momentum conserving, dp = "<<dp
               <<" -- rejecting the event.\n";
    return false;
  }
  return true;
}

/*!
  The mass and l of every cluster formation made.
*/
void Gluon_Decayer::FillAnalysis() const {
  Spindle_Analysis & analysis = Spindle_Analysis::Instance();
  for (Cluster * cluster : *p_clusters) {
    analysis.Fill("M_primary",sqrt(Max(cluster->Momentum().Abs2(),0.)));
    analysis.Fill("l_formation",double(cluster->L()));
  }
}
