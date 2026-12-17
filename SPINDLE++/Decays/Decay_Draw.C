#include "SPINDLE++/Decays/Decay_Draw.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "ATOOLS/Math/MathTools.H"

using namespace SPINDLE;
using namespace ATOOLS;

Decay_Draw::Decay_Draw() : p_tohadrons(NULL) {}

void Decay_Draw::Init(Cluster_To_Hadrons * tohadrons) {
  p_tohadrons = tohadrons;
  m_spin.Init();
}

/*!
  Without a packet m is the cluster's own; with one it runs over Prob(m|l).
  Only the cluster's J enters, unless anyJ: it is conserved.
*/
void Decay_Draw::Couplings(Cluster * cl,const int & l,const double & pl,
                           const bool & anyJ,std::vector<State> & states) const {
  const int S2 = cl->TwoS(), MS2 = cl->TwoMS(), L2 = 2*l;
  const Angular_Momentum & am = cl->AngularMomentum();
  std::vector<int> ms;
  std::vector<double> pm;
  if (am.Valid()) {
    pm = am.MWeights(size_t(l));
    for (size_t i=0;i<pm.size();i++) ms.push_back(-l+2*int(i));
  }
  else { ms.push_back(cl->M()); pm.push_back(1.); }
  for (int J2=abs(L2-S2);J2<=L2+S2;J2+=2) {
    if (!anyJ && J2!=cl->TwoJ()) continue;
    State st; st.l = l; st.J2 = J2;
    for (size_t i=0;i<ms.size();i++) {
      const int MJ2 = 2*ms[i]+MS2;
      if (abs(MJ2)>J2 || pm[i]<=0.) continue;
      const double w = pl*pm[i]*sqr(Spin_Coupling::CG(L2,2*ms[i],S2,MS2,J2,MJ2));
      if (w<=0.) continue;
      st.m.push_back(ms[i]); st.mw.push_back(w);
    }
    if (st.m.empty()) continue;
    Spin_Coupling::QuantumNumbers((*cl)[0]->Flavour(),(*cl)[1]->Flavour(),
                                  l,S2,st.P,st.C);
    states.push_back(st);
  }
}

void Decay_Draw::Apply(Cluster * cl,const State & st,const int & m) {
  cl->SetLM(size_t(st.l),m);
  cl->SetSpin(cl->TwoS(),cl->TwoMS(),st.J2);
  cl->SetPC(st.P,st.C);
}

/*!
  The outcomes' weights are widths of the state (l, J): they do not depend
  on m, which only orients the decay, so any m of the state will do here.
*/
void Decay_Draw::Outcomes(Cluster * cl,const Mode & mode,State & st) const {
  Apply(cl,st,st.m.front());
  double width = 0.;
  if (mode==Mode::decay)
    for (const Cluster_To_Hadrons::Channel & ch : p_tohadrons->Channels(cl)) {
      Outcome o; o.pair = true; o.channel = ch; o.weight = ch.weight;
      st.outcomes.push_back(o); width += o.weight;
    }
  for (const auto & hc : p_tohadrons->Hadrons(cl,mode==Mode::decay)) {
    Outcome o; o.pair = false; o.hadron = hc; o.weight = hc.weight;
    st.outcomes.push_back(o); width += o.weight;
  }
  double prior = 0.;
  for (const double & w : st.mw) prior += w;
  st.weight = prior*width;
}

/*!
  The cluster's state is restored if nothing is open; otherwise it is the
  drawn state, with its amplitudes over M at the drawn l, which the channel
  decays from: the ones it has if l and J are unchanged, the packet's at
  the new l otherwise.  The
  drawn m is kept for the record.
*/
bool Decay_Draw::operator()(Cluster * cl,const Mode & mode,Outcome & out,
                            const bool & anyJ) const {
  const size_t l0 = cl->L();
  const int m0 = cl->M(), J0 = cl->TwoJ(), P0 = cl->P(), C0 = cl->C();
  std::vector<int> ls;
  std::vector<double> pl, w;
  std::vector<State> states;
  m_spin.Orbitals(cl,ls,pl);
  for (size_t i=0;i<ls.size();i++) Couplings(cl,ls[i],pl[i],anyJ,states);
  for (State & st : states) { Outcomes(cl,mode,st); w.push_back(st.weight); }
  const size_t k = Weighted_Draw::Index(w);
  if (k>=states.size()) {
    cl->SetLM(l0,m0); cl->SetSpin(cl->TwoS(),cl->TwoMS(),J0); cl->SetPC(P0,C0);
    return false;
  }
  const State & st = states[k];
  std::vector<double> ow;
  for (const Outcome & o : st.outcomes) ow.push_back(o.weight);
  out = st.outcomes[Min(Weighted_Draw::Index(ow),st.outcomes.size()-1)];
  const int m = st.m[Min(Weighted_Draw::Index(st.mw),st.m.size()-1)];
  Apply(cl,st,m);
  if (size_t(st.l)!=l0 || int(cl->Amplitudes().size())!=st.J2+1)
    cl->SetAmplitudes(Cluster_Spin::StateAmplitudes(cl,size_t(st.l),st.J2));
  if (out.pair) {
    out.channel.twoM = 2*m+cl->TwoMS();
    out.channel.aM   = cl->Amplitudes();
  }
  return true;
}
