#include "AHADIC++/Tools/Soft_Cluster_Handler.H"
#include "AHADIC++/Tools/Hadronisation_Reweighting.H"
#include "AHADIC++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Message.H"

using namespace AHADIC;
using namespace ATOOLS;
using namespace std;

Soft_Cluster_Handler::Soft_Cluster_Handler(list<Proto_Particle *> * hadrons,
					   KT_Selector* ktselector,
					   Hadronisation_Reweighting* reweighting) :
  p_hadrons {hadrons}, p_ktselector {ktselector},
  p_reweighting {reweighting}
{ }

Soft_Cluster_Handler::~Soft_Cluster_Handler() 
{ }

void Soft_Cluster_Handler::Init() {
  p_constituents       = hadpars->GetConstituents();
  p_singletransitions  = hadpars->GetSingleTransitions(); 
  p_doubletransitions  = hadpars->GetDoubleTransitions();
  m_trans_threshold    = hadpars->Get("transition_threshold");
  m_dec_threshold      = hadpars->Get("decay_threshold");
  m_piphoton_threshold = hadpars->Get("piphoton_threshold");
  m_dipion_threshold   = hadpars->Get("dipion_threshold");
  m_open_threshold     = (2.*p_constituents->MinMass()+
			  hadpars->Get("open_threshold"));
  m_chi                = p_reweighting->GetVariationVector("mass_exponent");
  m_n_soft_variations  = p_reweighting->NumberOfSoftVariations();
  m_ktmax              = hadpars->Get("kT_max");
  m_ktorder            = (hadpars->Switch("KT_Ordering")>0);
  m_direct_transition  = (hadpars->Switch("direct_transition")>0);
  m_zeta               = p_reweighting->GetVariationVector("prompt_decay_width");
  m_n_promptdecay_variations = p_reweighting->NumberOfPromptDecayVariations();
  m_probs.resize(Max(m_n_soft_variations,m_n_promptdecay_variations));
}

void Soft_Cluster_Handler::Reset() {
  while (!p_hadrons->empty()) {
    delete p_hadrons->front();
    p_hadrons->pop_front();
  }
}

bool Soft_Cluster_Handler::MustPromptDecay(Cluster * cluster) {
  FillFlavours(cluster);
  // will assume clusters have to decay, if they are lighter than heaviest
  // single (one-hadron) transition or lighter than heaviest decay into
  // two hadrons
  double m_thres1 = TransitionThreshold(m_flavs.first,m_flavs.second);
  double m_thres2 = DecayThreshold(m_flavs.first,m_flavs.second);
  if (m_mass < m_thres1 || m_mass < m_thres2) return true;
  if (m_zeta[0]>0.) {
    // above the thresholds the cluster still decays with
    // p = exp(-(m/m_thres - 1)/zeta), zeta is the width of the smoothing
    const double x = m_mass/Max(m_thres1,m_thres2)-1.;
    const bool mustdecay = ran->Get() < exp(-x/m_zeta[0]);
    if (p_reweighting->Active() && m_n_promptdecay_variations > 1) {
      for (size_t i=0; i<m_n_promptdecay_variations; ++i)
        m_probs[i] = m_zeta[i]>0. ? exp(-x/m_zeta[i]) : 0.;
      p_reweighting->PromptDecayReweighting(mustdecay, m_probs);
    }
    return mustdecay;
  }
  return false;
}

bool Soft_Cluster_Handler::PromptTransit(Cluster * cluster,ATOOLS::Flavour & had) {
  if (!m_direct_transition) return false;
  FillFlavours(cluster);
  if (m_mass>TransitionThreshold(m_flavs.first,m_flavs.second) ||
      m_mass<p_singletransitions->GetLightestMass(m_flavs)) return false;
  if (RadiationWeight(false)>0.) had = m_hads[0];
  //msg_Out()<<"\n\nSelected transition "<<m_mass<<" --> "<<m_hads[0]<<"\n";
  return true;
}

bool Soft_Cluster_Handler::MustPromptDecay(const Flavour & flav1,
					   const Flavour & flav2,
					   const double & mass) {
  m_flavs.first  = flav1;
  m_flavs.second = flav2;
  m_mass         = mass;
  m_mass2        = mass*mass;
  return (m_mass < TransitionThreshold(m_flavs.first,m_flavs.second) ||
	  m_mass < DecayThreshold(m_flavs.first,m_flavs.second));
}

double Soft_Cluster_Handler::TransitionThreshold(const ATOOLS::Flavour & fl1,
						 const ATOOLS::Flavour & fl2) {
  m_flavs.first  = fl1;
  m_flavs.second = fl2;
  return (p_singletransitions->GetLightestMass(m_flavs) * m_trans_threshold       + 
	  p_singletransitions->GetHeaviestMass(m_flavs) * (1.-m_trans_threshold)); 
}

double Soft_Cluster_Handler::DecayThreshold(const ATOOLS::Flavour & fl1,
					    const ATOOLS::Flavour & fl2) {
  m_flavs.first  = fl1;
  m_flavs.second = fl2;
  return (p_doubletransitions->GetLightestMass(m_flavs) * m_dec_threshold       + 
	  p_doubletransitions->GetHeaviestMass(m_flavs) * (1.-m_dec_threshold)); 
}

int Soft_Cluster_Handler::Treat(Cluster * cluster,bool force)
{
  if (force &&
      (*cluster)[0]->Flavour().IsGluon() &&
      (*cluster)[1]->Flavour().IsGluon()) {
    return TreatTwoGluons(cluster);
  }
  FillFlavours(cluster);
  if (IsEqual(m_mass,p_singletransitions->GetLightestMass(m_flavs),1.e-6)) {
    m_hads[0] = p_singletransitions->GetLightestTransition(m_flavs);
    Proto_Particle * part = new Proto_Particle(m_hads[0],cluster->Momentum(),
					       false);
    p_hadrons->push_back(part);
    return 1;
  }
  if (!force) {
    switch (CheckOutsideRange()) {
    case -1: return -1;
    case 1:  return 0;
    default: break;
    }
  }
  // decay returns 1 or -1: -1 is for a failed cluster decay
  return Decay();
}

int Soft_Cluster_Handler::CheckOutsideRange() {
  // we may want to check if we want to take the full range of possible
  // cluster decays into two hadrons
  double mass_single = p_singletransitions->GetLightestMass(m_flavs);
  double mass_double = p_doubletransitions->GetLightestMass(m_flavs);
  // no transition -- check if it can decay regularly.
  // this can go wrong for diquark-diquark objects
  if (mass_single<0. && m_mass<mass_double) return -1;
  // cluster too light for transition and decay --
  // maybe just force off-shell hadron?
  // at the moment this leads to hadronization throwing a new event.
  if (m_mass<=0.999999*Min(mass_single,mass_double)) return -1;
  if (m_mass>TransitionThreshold(m_flavs.first,m_flavs.second) &&
      m_mass>DecayThreshold(m_flavs.first,m_flavs.second)) return 1;
  return 0;
}

bool Soft_Cluster_Handler::RadiativeDecay(Cluster * cluster) {
  FillFlavours(cluster);
  // no single hadron for these flavours (e.g. a diquark-antidiquark pair):
  // the radiative decay would produce a kf_none particle
  const Flavour lightest(p_singletransitions->GetLightestTransition(m_flavs));
  if (lightest==Flavour(kf_none)) return false;
  if (m_mass>lightest.HadMass() && RadiationWeight(false)>0.) {
    m_hads[0] = lightest;
    m_hads[1] = Flavour(kf_photon);
    return FixKinematics();
  }
  return false;
}

bool Soft_Cluster_Handler::Rescue(Cluster * cluster) {
  FillFlavours(cluster);
  if (m_flavs.first.IsGluon() && m_flavs.second.IsGluon()) return TreatTwoGluons(cluster);
  if (m_flavs.first.IsGluon() || m_flavs.second.IsGluon()) return false;
  Flavour newhad  = LowestTransition(m_flavs.first, m_flavs.second);
  double  newmass = newhad.Mass();
  vector<Vec4D>  hadmoms;
  vector<double> hadmasses;
  for (list<Proto_Particle *>::iterator pit=p_hadrons->begin();
       pit!=p_hadrons->end();pit++) {
    hadmoms.push_back((*pit)->Momentum());
    hadmasses.push_back((*pit)->Flavour().Mass());
  }
  // without a hadron for these flavours (e.g. a diquark-antidiquark pair)
  // there is nothing to rescue into: building one would leave a kf_none
  // particle in the event
  const int iwinner(SelectRescuePartner(cluster->Momentum(),
					newhad!=Flavour(kf_none),newmass,
					hadmoms,hadmasses));
  if (iwinner<0) return false;
  list<Proto_Particle *>::iterator wit(p_hadrons->begin());
  advance(wit,iwinner);
  Proto_Particle * winner = (*wit);
  Vec4D  totmom   = winner->Momentum()+cluster->Momentum();
  double totmass2 = totmom.Abs2(), totmass = sqrt(totmass2), wmass2 = sqr(winner->Flavour().Mass());
  Vec4D  wvec     = winner->Momentum();
  Poincare boost  = Poincare(totmom);
  boost.Boost(wvec);
  Poincare rotat  = Poincare(wvec,s_AxisP);
  double E        = (totmass2+wmass2-sqr(newmass))/(2.*totmass);
  double p        = sqrt(sqr(E)-wmass2);
  wvec            = Vec4D(E,0,0,p);
  rotat.RotateBack(wvec);
  boost.BoostBack(wvec);
  Vec4D newvec    = totmom-wvec;
  p_hadrons->push_back(new Proto_Particle(newhad,newvec));
  winner->SetMomentum(wvec);
  return true;
}

int AHADIC::SelectRescuePartner(const Vec4D & cluster,
				const bool hastransition,const double newmass,
				const vector<Vec4D> & hadmoms,
				const vector<double> & hadmasses)
{
  if (!hastransition) return -1;
  int    winner(-1);
  double wratio(1.);
  for (size_t i(0);i<hadmoms.size();++i) {
    const double test((hadmoms[i]+cluster).Abs2()/sqr(newmass+hadmasses[i]));
    if (test>wratio) {
      winner = int(i);
      wratio = test;
    }
  }
  return winner;
}

bool Soft_Cluster_Handler::TreatTwoGluons(Cluster * cluster) {
  FillFlavours(cluster);
  return TreatSingletCluster();
}

bool Soft_Cluster_Handler::TreatSingletCluster() {
  // below pi0 + gamma threshold
  if (m_mass < m_piphoton_threshold) {
    m_hads[0] = m_hads[1] = Flavour(kf_photon);
  }
  // below two-pion threshold
  else if (m_mass <  m_dipion_threshold) {
    size_t i(2.*ran->Get());
    m_hads[i]   = Flavour(kf_photon);
    m_hads[1-i] = Flavour(kf_pi);
  }
  // above two-pion threshold
  else {
    if (ran->Get()>0.66) {
      m_hads[0] = m_hads[1] = Flavour(kf_pi);
    }
    else {
      size_t i(2.*ran->Get());
      m_hads[i]   = Flavour(kf_pi);
      m_hads[1-i] = Flavour(kf_pi).Bar();
    }
  }
  return FixKinematics();
}

void Soft_Cluster_Handler::FillFlavours(Cluster * cluster) {
  p_cluster      = cluster;
  m_mass2        = cluster->Momentum().Abs2();
  m_mass         = sqrt(m_mass2);
  m_flavs.first  = (*cluster)[0]->Flavour();
  m_flavs.second = (*cluster)[1]->Flavour();
}

int Soft_Cluster_Handler::Decay() {
  m_hads[0] = m_hads[1] = Flavour(kf_none);
  double decweight(DecayWeight());
  if (decweight>0.) {
    if (FixKinematics()) return 1;
  }
  m_hads[0] = Flavour(kf_none); m_hads[1] = Flavour(kf_photon);
  double radweight = RadiationWeight();
  if (radweight>0.) {
    if (FixKinematics()) return 1;
  }
  if (m_flavs.first==m_flavs.second.Bar() && TreatSingletCluster()) return 1;
  return -1;
}

bool Soft_Cluster_Handler::FixKinematics() {
  Vec4D mom1((*p_cluster)[0]->Momentum()), mom2((*p_cluster)[1]->Momentum());
  Poincare boost = Poincare(mom1+mom2);
  boost.Boost(mom1);
  Poincare rotat = Poincare(mom1,s_AxisP); 

  double M2(m_mass*m_mass);
  double m12(sqr(m_hads[0].Mass())),m22(sqr(m_hads[1].Mass()));
  double E1((M2+m12-m22)/(2.*m_mass));
  double p1(sqrt(sqr(E1)-m12));
  if (std::isnan(p1)) {
    if (IsZero(sqr(E1) - m12, 1e-3)) {
      msg_Debugging() << METHOD << "(): Cluster energy is a bit too small."
                      << " Assume it's a numerical inaccuracy and set it to"
                      << " threshold.";
      p1 = 0.0;
    }
    else {
      msg_Error() << METHOD << "(): There is not enough energy in the cluster."
                  << " Return false and hope for the best.\n"
		  <<(*p_cluster)<<"\n";
      return false;
    }
  }
  double ktmax = Min(m_ktmax,(m_ktorder?
			      Min(p1,sqrt(Min((*p_cluster)[0]->KT2_Max(),
					      (*p_cluster)[1]->KT2_Max()))):p1));
  double pt, pl;
  //bool   lead  = (*p_cluster)[0]->IsLeading() || (*p_cluster)[1]->IsLeading();
  //if (true || lead) {
  pt = (*p_ktselector)(ktmax, true);
  pl = sqrt(p1*p1-pt*pt);
  //}
  //else {
  //double cost = 1.-2.*ran->Get();
  //double sint = (ran->Get()>0.5?-1:1.)*sqrt(1.-cost*cost);
  //pt = p1*sint;
  //pl = p1*cost;
  // }
  double phi   = 2.*M_PI*ran->Get();
  m_moms[0]    = Vec4D(       E1, pt*cos(phi), pt*sin(phi), pl);
  m_moms[1]    = Vec4D(m_mass-E1,-pt*cos(phi),-pt*sin(phi),-pl);
  for (size_t i=0;i<2;i++) {
    rotat.RotateBack(m_moms[i]);
    boost.BoostBack(m_moms[i]);
  }
  for (size_t i=0;i<2;i++) {
    Proto_Particle * part = new Proto_Particle(m_hads[i],m_moms[i],false);
    p_hadrons->push_back(part);
  }
  return true;
}

double Soft_Cluster_Handler::RadiationWeight(const bool & withPS) {
  // no radiation for diquark-diquark clusters -- must annihilate
  if (m_flavs.first.IsDiQuark() && m_flavs.second.IsDiQuark())
    return Annihilation();
  Single_Transition_List * radiations = (*p_singletransitions)[m_flavs];
  // this should ** NEVER ** happen ..... unless stable BSM coloured particles
  if (radiations==NULL) return 0.;
  m_hads[0] = (--radiations->end())->first;
  // everything is fine - get on with your life and just decay.
  map<Flavour,std::vector<double> > weights;
  std::vector<double> totweight;
  for (Single_Transition_List::reverse_iterator sit=radiations->rbegin();
       sit!=radiations->rend();sit++) {
    double m2(sit->first.Mass());
    if (m2>m_mass) break;
    // wave-function overlap * phase-space (units of 1 in total)
    const std::vector<double> psfacs =
      (withPS ? PhaseSpace(m2,0.,false) : std::vector<double>(m_n_soft_variations,1.));

    std::vector<double> _wgts(m_n_soft_variations);
    totweight.resize(m_n_soft_variations,0.);

    for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar) {
      double wt = sit->second[ivar] * psfacs[ivar];
      _wgts[ivar] = wt;
      totweight[ivar] += wt;
    }
    weights[sit->first] = _wgts;
  }
  if (totweight.empty()) totweight.assign(1,0.);

  double disc = totweight[0] * ran->Get();
  map<Flavour,std::vector<double> >::iterator wit=weights.begin();
  while (wit!=weights.end()) {
    disc -= wit->second[0];
    if (disc<=1.e-12) break;
    wit++;
  }

  if (wit!=weights.end() && totweight[0] != 0. &&
      p_reweighting->Active() && m_n_soft_variations > 1) {
    for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar)
      m_probs[ivar] = wit->second[ivar] / totweight[ivar];
    p_reweighting->SoftClusterReweighting(m_probs);
  }

  if (wit!=weights.end()) m_hads[0] = wit->first;

  return totweight[0];
}

double Soft_Cluster_Handler::DecayWeight() {
  Double_Transition_List * decays = (*p_doubletransitions)[m_flavs];
  // this should ** NEVER ** happen ..... unless stable BSM coloured particles
  if (decays==NULL) {
    msg_Error()<<"No decays found for "
	       <<m_flavs.first<<"/"<<m_flavs.second<<".\n";
    return 0.;
  }
  // lightest possible pair of hadrons.
  m_hads[0] = (--decays->end())->first.first;
  m_hads[1] = (--decays->end())->first.second;

  // last resort: if cluster is light, but consists of two diquarks -
  // may have to "cut open" the diquarks and form two mesons out of
  // two quarks and two anti-quarks.
  if (m_hads[0].Mass()+m_hads[1].Mass()>m_mass) return Annihilation();

  // everything is fine - get on with your life and just decay.
  map<Flavour_Pair,std::vector<double> > weights;
  std::vector<double> totweight;
  for (Double_Transition_List::reverse_iterator dit=decays->rbegin();
       dit!=decays->rend();dit++) {
    double m2(dit->first.first.Mass()), m3(dit->first.second.Mass());
    if (m2+m3>m_mass) break;
    // wave-function overlap * phase-space (units of 1 in total)
    bool heavy = (dit->first.first.IsB_Hadron() || dit->first.first.IsC_Hadron() ||
		  dit->first.second.IsB_Hadron() || dit->first.second.IsC_Hadron());
    const std::vector<double> psfacs = PhaseSpace(m2,m3,heavy);

    std::vector<double> _wgts (m_n_soft_variations);
    totweight.resize(m_n_soft_variations,0);

    for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar) {
      double wt = dit->second[ivar] * psfacs[ivar];
      _wgts[ivar] = wt;
      totweight[ivar] += wt;
    }
    weights[dit->first] = _wgts;
  }

  double disc = totweight[0] * ran->Get();
  map<Flavour_Pair,std::vector<double>>::iterator wit=weights.begin();
  while (wit!=weights.end()) {
    disc -= wit->second[0];
    if (disc<=1.e-12) break;
    wit++;
  }

  if (wit!=weights.end() && totweight[0] != 0. &&
      p_reweighting->Active() && m_n_soft_variations > 1) {
    for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar)
      m_probs[ivar] = wit->second[ivar] / totweight[ivar];
    p_reweighting->SoftClusterReweighting(m_probs);
  }

  if (wit!=weights.end()) {
    m_hads[0] = wit->first.first;
    m_hads[1] = wit->first.second;
  }

  return totweight[0];
}

double Soft_Cluster_Handler::Annihilation() {
  Flavour_Pair one, two;
  Flavour one1, one2, two1, two2;
  if (!(DiQuarkToQuarks(m_flavs.first,one1,one2) &&
	DiQuarkToQuarks(m_flavs.second,two1,two2))) return 0.;
  bool disc(ran->Get()>0.5);
  one.first  = disc?two1:two2;
  one.second = one1;
  two.first  = disc?two2:two1;
  two.second = one2;
  if (DefineHadronsInAnnihilation(one,two) ||
      AnnihilateFlavour(one1,one2,two1,two2)) return true;
  msg_Error()<<METHOD<<" yields error - no annihilation defined for:\n"
	     <<(*p_cluster)
	     <<"   Will return false and hope for the best.\n";
  return false;
}

bool Soft_Cluster_Handler::
DiQuarkToQuarks(const Flavour & di,Flavour & q1,Flavour & q2) {
  if (!di.IsDiQuark()) return false;
  int kfdi(int(di.Kfcode())), kf1(kfdi/1000), kf2((kfdi-kf1*1000)/100);
  q1 = Flavour(kf1);
  q2 = Flavour(kf2);
  if (di.IsAnti()) { q1 = q1.Bar(); q2 = q2.Bar(); }
  return true;
}

bool Soft_Cluster_Handler::
AnnihilateFlavour(const Flavour & one1,const Flavour & one2,
		  const Flavour & two1,const Flavour & two2) {
  kf_code kf11(one1.Kfcode()),kf12(one2.Kfcode());
  kf_code kf21(two1.Kfcode()),kf22(two2.Kfcode());
  m_hads[0] = Flavour(kf_photon);;
  Flavour_Pair residual;
  if (kf12==kf22) {
    residual.first = two1; residual.second = one1;
    Single_Transition_List * trans = (*p_singletransitions)[residual];
    if (trans && trans->rbegin()->first.Mass()<m_mass) {
      m_hads[1] = trans->rbegin()->first;
      return true;
    }
  }
  if (kf12==kf21) {
    residual.first = two2; residual.second = one1;
    Single_Transition_List * trans = (*p_singletransitions)[residual];
    if (trans && trans->rbegin()->first.Mass()<m_mass) {
      m_hads[1] = trans->rbegin()->first;
      return true;
    }
  }
  if (kf11==kf22) {
    residual.first = two1; residual.second = one2;
    Single_Transition_List * trans = (*p_singletransitions)[residual];
    if (trans && trans->rbegin()->first.Mass()<m_mass) {
      m_hads[1] = trans->rbegin()->first;
      return true;
    }
  }
  if (kf11==kf21) {
    residual.first = two2; residual.second = one2;
    Single_Transition_List * trans = (*p_singletransitions)[residual];
    if (trans && trans->rbegin()->first.Mass()<m_mass) {
      m_hads[1] = trans->rbegin()->first;
      return true;
    }
  }
  return false;
}

double Soft_Cluster_Handler::
DefineHadronsInAnnihilation(const Flavour_Pair & one,const Flavour_Pair & two) {
  Single_Transition_List * ones = (*p_singletransitions)[one];
  Single_Transition_List * twos = (*p_singletransitions)[two];
  if (ones==NULL || twos==NULL) return 0.;
  map<Flavour_Pair,std::vector<double> > weights;
  double m2, m3;
  std::vector<double> totweight;
  for (Single_Transition_List::reverse_iterator oit=ones->rbegin();
       oit!=ones->rend();oit++) {
    m2 = oit->first.Mass();
    if (m2>m_mass) break;
    for (Single_Transition_List::reverse_iterator tit=twos->rbegin();
       tit!=twos->rend();tit++) {
      m3 = tit->first.Mass();
      if (m2+m3>m_mass) break;
      // wave-function overlap * phase-space (units of 1 in total)
      const std::vector<double> psfacs = PhaseSpace(m2,m3,false);
      Flavour_Pair flpair;
      flpair.first = oit->first; flpair.second = tit->first;

      std::vector<double> _wgts(m_n_soft_variations);
      totweight.resize(m_n_soft_variations,0.);

      for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar) {
        double wt = oit->second[ivar] * tit->second[ivar] * psfacs[ivar];
        _wgts[ivar] = wt;
        totweight[ivar] += wt;
      }
      weights[flpair] = _wgts;
    }
  }
  if (weights.empty()) return 0.;
  if (totweight.empty()) totweight.assign(1,0.);

  double disc = totweight[0]*ran->Get()*0.9999999;
  map<Flavour_Pair,std::vector<double> >::iterator wit=weights.begin();
  map<Flavour_Pair,std::vector<double> >::iterator sel=weights.end();
  while (disc>0. && wit!=weights.end()) {
    sel = wit;
    disc-=wit->second[0];
    wit++;
  }
  // extra safety net
  if (wit==weights.end()) wit = weights.begin();
  m_hads[0] = wit->first.first;
  m_hads[1] = wit->first.second;

  if (sel!=weights.end() && totweight[0] > 0. &&
      p_reweighting->Active() && m_n_soft_variations > 1) {
    for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar)
      m_probs[ivar] = sel->second[ivar] / totweight[ivar];
    p_reweighting->SoftClusterReweighting(m_probs);
  }
  
  return totweight[0];
}

std::vector<double> Soft_Cluster_Handler::
PhaseSpace(const double & m2,const double & m3,const bool heavyB) {
  if (heavyB) return std::vector<double>(m_n_soft_variations,1.);
  double m22(m2*m2),m32(m3*m3);
  double ps  = sqrt(sqr(m_mass2-m22-m32)-4.*m22*m32)/(8.*M_PI*m_mass2);
  // extra weight to possible steer away from phase space only ... may give
  // preference to higher or lower mass pairs
  std::vector<double> psfacs(m_n_soft_variations);
  for (size_t ivar=0; ivar<m_n_soft_variations; ++ivar) {
    if (m_chi[ivar]<0.) { psfacs[ivar] = 1.; continue; }
    double mwt = m_chi[ivar]<1.e-3?1.:pow(m2/m_mass,m_chi[ivar]) + pow(m3/m_mass,m_chi[ivar]);
    psfacs[ivar]  = ps * mwt;
  }
  return psfacs;
}

double Soft_Cluster_Handler::
MinSingleMass(const Flavour & fl1,const Flavour & fl2) {
  // Two-gluon singlets with mass < 1 GeV should directly transfer into hadrons.
  if (fl1.IsGluon() && fl2.IsGluon()) return 1.;
  m_flavs.first  = fl1;
  m_flavs.second = fl2;
  return p_singletransitions->GetLightestMass(m_flavs);
}

ATOOLS::Flavour Soft_Cluster_Handler::
LowestTransition(const ATOOLS::Flavour & fl1,const ATOOLS::Flavour & fl2) {
  m_flavs.first  = fl1;
  m_flavs.second = fl2;
  return p_singletransitions->GetLightestTransition(m_flavs);
}

double Soft_Cluster_Handler::
MinDoubleMass(const Flavour & fl1,const Flavour & fl2) {
  if (fl1.IsGluon() && fl2.IsGluon()) return 1.;
  m_flavs.first  = fl1;
  m_flavs.second = fl2;
  return p_doubletransitions->GetLightestMass(m_flavs);
}
