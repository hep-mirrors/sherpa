#include "SPINDLE++/Decays/Cluster_Decays.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Constituents.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"

using namespace SPINDLE;
using namespace ATOOLS;

typedef Spindle_Analysis::Route Route;

Cluster_Decays::Cluster_Decays(Cluster_List * clusters,
                               std::list<Proto_Particle *> * hadrons) :
  p_clusters(clusters), p_hadrons(hadrons), m_densities(true) {}

void Cluster_Decays::Init(Multiplet_Table * table) {
  m_tohadrons.Init(table);
  m_tohc.Init(table);
  m_draw.Init(&m_tohadrons);
  m_shifter.Init();
  m_densities = hadpars->Switch("hadron_spin_density");
}

bool Cluster_Decays::operator()() {
  m_tohc(p_clusters,p_hadrons);
  for (Cluster * c : *p_clusters)
    Spindle_Analysis::Instance().Fill("M_final",
                                      sqrt(Max(c->Momentum().Abs2(),0.)));
  std::vector<Single> singles;
  bool ok = true;
  for (Cluster * cl : *p_clusters) ok = ok && Light(cl,singles);
  ok = ok && Singles(singles);
  if (!ok)
    msg_Tracking()<<METHOD<<": a cluster produced no hadrons; the blob is"
                  <<" hadronised again.\n";
  Cluster::DeleteAll(*p_clusters);
  return ok;
}

/*!
  The draw over the pairs and the resonances in reach first; without any,
  one hadron of a state's J^PC; both at the cluster's J, then, if neither
  is open, with J redrawn.  Without any of these, the lightest hadron of
  the content; a content without a hadron -- a diquark and an antidiquark,
  or one the hadron table misses -- its lightest pair.  J_redraw counts 0
  for the cluster's J kept, 1 redrawn, 2 neither.
*/
bool Cluster_Decays::Light(Cluster * cl,std::vector<Single> & singles) {
  Single s; s.cl = cl;
  for (int pass=0;pass<2;pass++) {
    Decay_Draw::Outcome o;
    const int r = Draw(cl,o,pass==1);
    if (r==0) continue;
    Spindle_Analysis::Instance().Fill("J_redraw",double(pass));
    if (r==1 && o.pair) { DecayPair(cl,o.channel,Route::pair); return true; }
    s.hadron = o.hadron; s.route = r==1 ? Route::resonance : Route::single;
    singles.push_back(s);
    return true;
  }
  Spindle_Analysis::Instance().Fill("J_redraw",2.);
  s.route = m_tohadrons.Lightest(cl,s.hadron) ? Route::lightest : Route::lightpair;
  singles.push_back(s);
  return true;
}

/*!
  1 for a pair or a resonance in reach, 2 for one hadron of the state's
  J^PC, 0 for neither; anyJ redraws the cluster's J.
*/
int Cluster_Decays::Draw(Cluster * cl,Decay_Draw::Outcome & o,const bool & anyJ) {
  const int l0 = int(cl->L());
  if (m_draw(cl,Decay_Draw::Mode::decay,o,anyJ)) {
    if (cl->AngularMomentum().Valid())
      Spindle_Analysis::Instance().Fill("dl_light",int(cl->L())-l0);
    return 1;
  }
  return m_draw(cl,Decay_Draw::Mode::hadron,o,anyJ) ? 2 : 0;
}

void Cluster_Decays::DecayPair(Cluster * cl,
                               const Cluster_To_Hadrons::Channel & ch,
                               const Route & route) {
  Flavour f1,f2; Vec4D p1,p2;
  m_tohadrons.Decay(cl,ch,f1,p1,f2,p2);
  Proto_Particle * h1 = cl->AtVertex(new Proto_Particle(f1,p1),0);
  Proto_Particle * h2 = cl->AtVertex(new Proto_Particle(f2,p2),1);
  Spin_Density r1, r2;
  m_tohadrons.LastDensities(r1,r2);
  h1->Spin().SetDensity(r1); h2->Spin().SetDensity(r2);
  p_hadrons->push_back(h1);
  p_hadrons->push_back(h2);
  Record(cl,route,long(f1.Kfcode()),long(f2.Kfcode()));
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  ana.FillBCluster("decay_hh",cl->Momentum(),
                   long((*cl)[0]->Flavour().Kfcode()),
                   long((*cl)[1]->Flavour().Kfcode()));
  ana.FillHadron(long(f1.Kfcode()),Spindle_Analysis::Origin::decay_hh,p1);
  ana.FillHadron(long(f2.Kfcode()),Spindle_Analysis::Origin::decay_hh,p2);
}

/*!
  A single whose recoil fails -- the event cannot pay, or there is no event
  -- takes the hadron-photon exit if it is heavy enough for its hadron.
*/
bool Cluster_Decays::Singles(std::vector<Single> & singles) {
  for (size_t k=0;k<singles.size();k++) {
    if (singles[k].route==Route::lightpair) {
      if (!LightestPair(singles,k)) return false;
      continue;
    }
    Vec4D p;
    if (Recoil(singles,k,singles[k].hadron.h->mass,p)) MakeSingle(singles[k],p);
    else if (!Exit(singles[k].cl,singles[k].hadron.fl)) return false;
  }
  return true;
}

/*!
  The hadron takes the cluster's momentum at its own mass, and it, every
  hadron and every later single's cluster are put on their masses by one
  rescaling of their momenta in the event's rest frame (Mass_Shifter): the
  event recoils as a whole, every direction in its rest frame kept.  The
  later clusters take part through stand-ins carrying their momenta.  Where
  that fails -- one particle, or not enough mass -- the recoil donors join
  the rescaling.
*/
bool Cluster_Decays::Recoil(std::vector<Single> & singles,const size_t & k,
                            const double & m,Vec4D & p) {
  std::vector<Proto_Particle *> parts(p_hadrons->begin(),p_hadrons->end());
  for (Proto_Particle * h : parts)
    h->SetCurrentMass(sqrt(Max(h->Momentum().Abs2(),0.)));
  const size_t nh = parts.size();
  for (size_t j=k;j<singles.size();j++) {
    parts.push_back(new Proto_Particle(Flavour(kf_pi),singles[j].cl->Momentum()));
    parts.back()->SetCurrentMass(j==k ? m :
                                 sqrt(Max(singles[j].cl->Momentum().Abs2(),0.)));
  }
  bool ok = parts.size()>1 && m_shifter(parts).ok();
  if (!ok && p_recoil!=NULL && !p_recoil->empty()) {
    for (Proto_Particle * d : *p_recoil) {
      d->SetCurrentMass(sqrt(Max(d->Momentum().Abs2(),0.)));
      parts.push_back(d);
    }
    ok = m_shifter(parts).ok();
  }
  for (size_t j=k;j<singles.size();j++) {
    Proto_Particle * stand = parts[nh+j-k];
    if (ok && j==k) p = stand->Momentum();
    else if (ok) singles[j].cl->SetMomentum(stand->Momentum());
    delete stand;
  }
  return ok;
}

/*!
  A cluster below the pair is raised just above it, the two hadrons then
  nearly at rest in its frame.
*/
bool Cluster_Decays::LightestPair(std::vector<Single> & singles,
                                  const size_t & k) {
  Cluster * cl = singles[k].cl;
  Flavour f1, f2;
  if (!m_tohadrons.LightestPair(cl,f1,f2)) return false;
  const double target = 1.001*(f1.HadMass()+f2.HadMass());
  Vec4D p = cl->Momentum();
  if (p.Abs2()<sqr(target) && !Recoil(singles,k,target,p)) return false;
  cl->SetMomentum(p);
  Proto_Particle * h1 = cl->AtVertex(new Proto_Particle(f1,Vec4D()),2);
  Proto_Particle * h2 = cl->AtVertex(new Proto_Particle(f2,Vec4D()),2);
  Vec4D q1, q2;
  if (!Mass_Shifter::TwoBody(p,f1.HadMass(),f2.HadMass(),q1,q2)) {
    delete h1; delete h2;
    return false;
  }
  h1->SetMomentum(q1); h2->SetMomentum(q2);
  p_hadrons->push_back(h1); p_hadrons->push_back(h2);
  Record(cl,Route::lightpair,long(f1.Kfcode()),long(f2.Kfcode()));
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  ana.FillHadron(long(f1.Kfcode()),Spindle_Analysis::Origin::decay_hh,q1);
  ana.FillHadron(long(f2.Kfcode()),Spindle_Analysis::Origin::decay_hh,q2);
  return true;
}

/*!
  The hadron of the single if the cluster is heavier, else one of its J^PC
  that is lighter, drawn by weight, else the lightest of its content.
*/
bool Cluster_Decays::Exit(Cluster * cl,const Flavour & hf) {
  Flavour f1,f2; Vec4D p1,p2;
  if (!m_tohadrons.HadronPhoton(cl,hf,f1,p1,f2,p2) &&
      !m_tohadrons.HadronPhoton(cl,Lighter(cl),f1,p1,f2,p2)) return false;
  p_hadrons->push_back(cl->AtVertex(new Proto_Particle(f1,p1),2));
  p_hadrons->push_back(cl->AtVertex(new Proto_Particle(f2,p2),-1));
  Record(cl,Route::exit,0,0);
  Spindle_Analysis::Instance().
    FillHadron(long(f1.Kfcode()),Spindle_Analysis::Origin::exit,p1);
  return true;
}

Flavour Cluster_Decays::Lighter(Cluster * cl) const {
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  std::vector<Cluster_To_Hadrons::Hadron_Candidate> hs;
  std::vector<double> w;
  for (const auto & h : m_tohadrons.Hadrons(cl,false))
    if (h.h->mass<M) { hs.push_back(h); w.push_back(h.weight); }
  const size_t i = Weighted_Draw::Index(w);
  if (i<hs.size()) return hs[i].fl;
  Cluster_To_Hadrons::Hadron_Candidate lightest;
  return m_tohadrons.Lightest(cl,lightest) ? lightest.fl : Flavour(kf_none);
}

/*!
  The lightest hadron of a content does not have the cluster's J^PC, so it
  gets no state.
*/
void Cluster_Decays::MakeSingle(const Single & s,const Vec4D & p) {
  Proto_Particle * h = s.cl->AtVertex(new Proto_Particle(s.hadron.fl,p),2);
  if (m_densities && s.route!=Route::lightest) h->Spin().SetDensity(State(s.cl,p));
  p_hadrons->push_back(h);
  Record(s.cl,s.route,0,0);
  Spindle_Analysis::Instance().
    FillHadron(long(s.hadron.fl.Kfcode()),Spindle_Analysis::Origin::single,p);
}

/*!
  |J M>, M = m + M_S, on the triad of the cluster's packet; the axes are
  those of the cluster's rest frame, carried to the hadron's with its new
  momentum.  No state without a packet.
*/
Spin_Density Cluster_Decays::State(Cluster * cl,const Vec4D & p) const {
  const Angular_Momentum & am = cl->AngularMomentum();
  if (!am.Valid()) return Spin_Density();
  const int J2 = cl->TwoJ(), n = J2+1;
  std::vector<std::complex<double> > amps = cl->Amplitudes();
  if (int(amps.size())!=n) {
    const int MJ2 = 2*cl->M()+cl->TwoMS();
    if (abs(MJ2)>J2) return Spin_Density();
    amps.assign(size_t(n),0.);
    amps[size_t((J2-MJ2)/2)] = 1.;
  }
  std::vector<std::complex<double> > r(size_t(n*n),0.);
  for (int i=0;i<n;i++) for (int k=0;k<n;k++)
    r[size_t(i*n+k)] = amps[size_t(i)]*std::conj(amps[size_t(k)]);
  const Vec4D P = am.PairMomentum();
  Vec3D X = Spin_Transport::FromFrame(am.E1(),p,P);
  const Vec3D Z = Spin_Transport::FromFrame(am.E3(),p,P);
  X -= (X*Z)*Z; X = X/X.Abs();
  return Spin_Density::FromFrame(J2,r,X,cross(Z,X),Z);
}

/*!
  A light cluster's decay into the analysis: mass, quantum numbers, the
  route, and the hadrons' codes for a two-body decay.
*/
void Cluster_Decays::Record(Cluster * cl,const Route & route,
                            const long & kf1,const long & kf2) const {
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  if (!ana.Active()) return;
  if (Constituents::HasHeavyFlavour((*cl)[0]->Flavour()) ||
      Constituents::HasHeavyFlavour((*cl)[1]->Flavour())) return;
  ana.FillClusterDecay(sqrt(Max(cl->Momentum().Abs2(),0.)),
                       m_tohc.CriticalMass(cl),cl->IsPrimary(),
                       cl->TwoJ(),cl->P(),cl->C(),route,kf1,kf2);
}
