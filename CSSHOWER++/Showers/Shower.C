#include "CSSHOWER++/Showers/Shower.H"
#include "CSSHOWER++/Showers/Shower_Enhancement.H"
#include "CSSHOWER++/Tools/Parton.H"
#include "MODEL/Main/Model_Base.H"
#include "PHASIC++/Selectors/Jet_Finder.H"
#include "REMNANTS/Main/Remnant_Base.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "MODEL/Main/Model_Base.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Phys/Cluster_Leg.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/My_Limits.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "PHASIC++/Selectors/Jet_Finder.H"

using namespace CSSHOWER;
using namespace PHASIC;
using namespace ATOOLS;
using namespace std;

Shower::Shower(PDF::ISR_Handler* isr, const int qcd, const int qed, int type)
  : p_actual(NULL), m_sudakov(isr, qcd, qed), p_isr(isr), m_fusing(false)
{
  auto pss = Settings::GetMainSettings()["SHOWER"];
  const int evol{ pss["EVOLUTION_SCHEME"].Get<int>() };
  int kfmode{ pss["KFACTOR_SCHEME"].Get<int>() };
  const int scs{ pss["SCALE_SCHEME"].Get<int>() };
  double k0sqf{ pss["FS_PT2MIN"].Get<double>() };
  double k0sqi{ pss["IS_PT2MIN"].Get<double>() };
  double gsplit_fac{ pss["PT2MIN_GSPLIT_FACTOR"].Get<double>() };
  double fs_as_fac{ pss["FS_AS_FAC"].Get<double>() };
  double is_as_fac{ pss["IS_AS_FAC"].Get<double>() };
  double is_pdf_fac{ pss["PDF_FAC"].Get<double>() };
  const double mth{ pss["MASS_THRESHOLD"].Get<double>() };
  bool   forced_splittings{ pss["FORCED_IS_QUARK_SPLITTING"].Get<bool>() };
  double forced_splittings_gluon_scaling{ pss["FORCED_SPLITTING_GLUON_SCALING"].Get<double>() };
  m_reweight          = pss["REWEIGHT"].Get<bool>();
  m_maxreweightfactor = pss["MAX_REWEIGHT_FACTOR"].Get<double>();
  m_kscheme           = pss["KIN_SCHEME"].Get<int>();
  m_recdec            = pss["RECO_DECAYS"].Get<int>();
  m_maxpart           = pss["MAXPART"].Get<int>();
  m_scvmode           = pss["SCALE_VARIATION_SCHEME"].Get<int>();
  m_sudakov.SetQuarkoniaMode( pss["ENABLE_QUARKONIA"].Get<int>());
  if (type) {
    kfmode=pss["MI_KFACTOR_SCHEME"].Get<int>();
    k0sqf=pss["MI_FS_PT2MIN"].Get<double>();
    k0sqi=pss["MI_IS_PT2MIN"].Get<double>();
    gsplit_fac=pss["MI_PT2MIN_GSPLIT_FACTOR"].Get<double>();
    fs_as_fac=pss["MI_FS_AS_FAC"].Get<double>();
    is_as_fac=pss["MI_IS_AS_FAC"].Get<double>();
    m_kscheme = pss["MI_KIN_SCHEME"].Get<int>();
  }
  std::vector<std::vector<std::string> > helpsvv{
    pss["ENHANCE"].GetMatrix<std::string>() };
  m_efac.clear();
  for (size_t i(0);i<helpsvv.size();++i)
    if (helpsvv[i].size()==2) {
      m_efac[helpsvv[i][0]]=ToType<double>(helpsvv[i][1]);
    }
  for (const auto &entry : pss["ENHANCE_FUNCTION"].GetMatrix<std::string>()) {
    if (entry.size()!=2 || entry[0].empty())
      THROW(fatal_error, "SHOWER: ENHANCE_FUNCTION requires [splitting selector, expression] entries");
    if (m_efunction.count(entry[0]))
      THROW(fatal_error, "Duplicate SHOWER: ENHANCE_FUNCTION selector: "+entry[0]);
    const auto function = std::make_shared<Shower_Enhancement>(entry[1]);
    if (!function->HasBound() && !HasEFac(entry[0]))
      THROW(fatal_error, "SHOWER: ENHANCE_FUNCTION requires an upper range limit or an explicit ENHANCE bound for "+entry[0]);
    m_efunction[entry[0]] = function;
    const double bound = EFac(entry[0]);
    if (IsBad(bound) || bound < 1.)
      THROW(fatal_error, "SHOWER: ENHANCE_FUNCTION requires a finite proposal bound >= 1 for "+entry[0]);
  }
  m_sudakov.SetShower(this);
  m_sudakov.SetMassThreshold(mth);
  m_sudakov.SetScaleScheme(scs);
  m_sudakov.SetFacScaleFactor(is_pdf_fac);
  std::pair<double, double> pdfmin;
  pdfmin.first = pss["PDF_MIN"].Get<double>();
  pdfmin.second = pss["PDF_MIN_X"].Get<double>();
  m_sudakov.SetPDFMin(pdfmin);
  m_sudakov.InitSplittingFunctions(MODEL::s_model,kfmode);
  m_sudakov.SetCoupling(MODEL::s_model,k0sqi,k0sqf,is_as_fac,fs_as_fac,gsplit_fac);
  m_sudakov.SetReweightScaleCutoff(
      pss["REWEIGHT_SCALE_CUTOFF"].Get<double>());
  m_sudakov.SetForcedHQSplittings(forced_splittings,forced_splittings_gluon_scaling);
  m_kinFF.SetEvolScheme(evol-100*(evol/100));
  m_kinFI.SetEvolScheme(evol-100*(evol/100));
  m_kinIF.SetEvolScheme(evol/100);
  m_kinII.SetEvolScheme(evol/100);
  m_last[0]=m_last[1]=m_last[2]=m_last[3]=NULL;
  p_old[0]=Cluster_Leg::New(NULL,Vec4D(),kf_none,ColorID());
  p_old[1]=Cluster_Leg::New(NULL,Vec4D(),kf_none,ColorID());
}

Shower::~Shower()
{
  p_old[0]->Delete();
  p_old[1]->Delete();
}

double Shower::EFac(const std::string &sfk) const
{
  const auto function = EFacFunction(sfk);
  if (function && function->HasBound()) return function->Bound();
  for (std::map<std::string,double,ATOOLS::String_Sort>::const_reverse_iterator
	 eit=m_efac.rbegin();eit!=m_efac.rend();++eit)
    if (sfk.find(eit->first)!=std::string::npos) return eit->second;
  return 1.0;
}

bool Shower::HasEFac(const std::string &sfk) const
{
  for (auto eit=m_efac.rbegin(); eit!=m_efac.rend(); ++eit)
    if (sfk.find(eit->first)!=std::string::npos) return true;
  return false;
}

std::shared_ptr<Shower_Enhancement> Shower::EFacFunction(const std::string &sfk) const
{
  for (auto eit=m_efunction.rbegin(); eit!=m_efunction.rend(); ++eit)
    if (sfk.find(eit->first)!=std::string::npos) return eit->second;
  return nullptr;
}

bool Shower::EvolveShower(Singlet * actual,const size_t &maxem,size_t &nem,
                         bool veto_extra_partons)
{
  m_weightsmap.Clear();
  m_weightsmap["Sudakov"] = Weights {Variations_Type::qcd};
  m_weightsmap["QCUT"] = Weights {Variations_Type::qcut};
  return EvolveSinglet(actual,maxem,nem,veto_extra_partons);
}

double Shower::GetXBj(Parton *const p) const
{
  return p_isr->CalcX(p->Momentum());
}

int Shower::SetXBj(Parton *const p) const
{
  double x(GetXBj(p));
  if (x>1.0) return -1;
  p->SetXbj(x);
  return 1;
}

int Shower::RemnantTest(Parton *const p,const Poincare_Sequence *lt)
{
  Vec4D mom(p->Momentum());
  if (lt) mom=(*lt)*mom;
  if (mom[0]<0.0 || mom.Nan()) return -1;
  double x(p_isr->CalcX(mom));
  if (x>1.0 && !IsEqual(x,1.0,1.0e-6)) return -1;
  if (!m_sudakov.CheckPDF(mom[0]/rpa->gen.PBunch(p->Beam())[0],p->GetFlavour(),p->Beam())) return -1;
  return p_remnants->GetRemnant(p->Beam())->TestExtract(p->GetFlavour(),mom,
                                                        p_remnants->SPair())?1:-1;
}

int Shower::ReconstructDaughters(Singlet *const split,double &jcv,
				 Parton *const pi,Parton *const pj)
{
  if (split->GetSplit()) {
    if (split->GetSplit()->Stat()&part_status::code::decayed) {
      msg_Debugging()<<"Decay. Skip truncated shower veto\n";
    }
    else {
      msg_Debugging()<<"Truncated shower veto\n";
      return 0;
    }
  }
  jcv=split->JetVeto(&m_sudakov);
  return 1;
}

int Shower::UpdateDaughters(Parton *const split,Parton *const newpB,
			    Parton *const newpC,double &jcv,int mode)
{
  newpB->SetStart(split->KtTest());
  newpC->SetStart(split->KtTest());
  newpB->SetVeto(split->KtVeto());
  newpC->SetVeto(split->KtVeto());
  newpB->SetStat(split->Stat());
  newpB->SetFromDec(split->FromDec());
  newpC->SetFromDec(split->FromDec());
  if (split->GetNext()) {
    split->GetNext()->SetPrev(newpB);
    newpB->SetNext(split->GetNext());
  }
  newpB->SetId(split->Id());
  newpC->SetId(split->Id());
  if (split==split->GetSing()->GetSplit()) {
    split->GetSing()->SetSplit(newpB);
  }
  if (split->GetSing()->GetSplit()==NULL ||
      (split->GetSing()->GetSplit()->Stat()&part_status::code::decayed)) {
    split->GetSing()->ArrangeColours(split,newpB,newpC);
  }
  if (newpB==split->GetSing()->GetSplit())
    split->GetSing()->SetSplit(split);
  newpB->SetPrev(split->GetPrev());
  newpC->SetPrev(split->GetPrev());
  double m2=split->Mass2();
  split->SetMass2(newpB->Mass2());
  Flavour fls(split->GetFlavour());
  split->SetFlavour(newpB->GetFlavour());
  int rd=ReconstructDaughters(split->GetSing(),jcv,newpB,newpC);
  split->SetFlavour(fls);
  if (mode && rd==1) rd=-1;
  split->SetMass2(m2);
  split->GetSing()->RemoveParton(newpC);
  if (rd==1 && (p_actual->NLO()&16)) rd=0;
  if (rd<=0) {
    if (split==split->GetSing()->GetSplit()) {
      split->GetSing()->SetSplit(newpB);
    }
    if (split->GetSing()->GetSplit()==NULL ||
        (split->GetSing()->GetSplit()->Stat()&part_status::code::decayed)) {
      split->GetSing()->RearrangeColours(split,newpB,newpC);
    }
    if (newpB==split->GetSing()->GetSplit())
      split->GetSing()->SetSplit(split);
    if (split->GetNext()) {
      newpB->GetNext()->SetPrev(split);
      split->SetNext(newpB->GetNext());
    }
    return rd;
  }
  if (split==split->GetSing()->GetSplit()) {
    split->GetSing()->SetSplit(newpB);
    split->GetSing()->GetLeft()->SetPrev(newpB);
    split->GetSing()->GetRight()->SetPrev(newpB);
  }
  return rd;
}

void Shower::ResetScales(const double &kt2)
{
  for (PLiter pit(p_actual->begin());pit!=p_actual->end();++pit)
    if ((*pit)->KtStart()>kt2) (*pit)->SetStart(kt2);
  m_last[0]=m_last[1]=m_last[2]=NULL;
}

void Shower::SetSplitInfo
(const Vec4D &psplit,const Vec4D &pspect,Parton *const split,
 Parton *const newb,Parton *const newc,const int mode)
{
  p_old[0]->SetMom((mode&1)?-psplit:psplit);
  p_old[1]->SetMom((mode&2)?-pspect:pspect);
  p_old[0]->SetFlav(split->GetFlavour());
  p_old[0]->SetCol(ColorID(split->GetFlow((mode&1)?2:1),
			   split->GetFlow((mode&1)?1:2)));
  m_last[0]=newb;
  m_last[1]=newc;
  m_last[2]=split->GetSpect();
  m_last[3]=split;
}

int Shower::MakeKinematics
(Parton *split,const Flavour &fla,const Flavour &flb,
 const Flavour &flc,double &jcv,int mode)
{
  DEBUG_FUNC("");
  Parton *spect(split->GetSpect()), *pj(NULL);
  Vec4D peo(split->Momentum()), pso(spect->Momentum());


  Parton_List p_list;
  if (m_fusing) {
    // first step for the amplitude: create parton list
    Singlet *s_test = split->GetSing();
    for (Singlet::const_iterator it=s_test->begin();it!=s_test->end();++it){
      Parton *parton = *it;
      if (parton == split) continue;
      if (parton == spect) continue;
      p_list.push_back(parton);
    }
  }
  
  int stype(-1), stat(-1);
  double mc2(m_kinFF.MS()->Mass2(flc)), mi2(0.0);
  if (split->GetType()==pst::FS) {
    mi2=m_kinFF.MS()->Mass2(flb);
    if (split->KScheme()) mi2=split->Mass2();
    if (spect->GetType()==pst::FS) {
      stype=0;
      stat=m_kinFF.MakeKinematics(split,mi2,mc2,flc,pj);
    }
    else {
      stype=2;
      stat=m_kinFI.MakeKinematics(split,mi2,mc2,flc,pj);
    }
  }
  else {
    mi2=m_kinFF.MS()->Mass2(fla);
    if (spect->GetType()==pst::FS) {
      stype=1;
      stat=m_kinIF.MakeKinematics(split,mi2,mc2,flc,pj);
    }
    else {
      stype=3;
      stat=m_kinII.MakeKinematics(split,mi2,mc2,flc,pj);
    }
  }
  Parton *pi(new Parton((stype&1)?fla:flb,
                        split->ForcedSplitting()?split->Momentum():split->LT()*split->Momentum(),
                        split->GetType()));
  if (stype&1) pi->SetBeam(split->Beam());
  if (stat==1) {
    if (split->GetType()==pst::IS &&
	RemnantTest(pi,NULL)==-1) stat=-1;
    if (split->GetSpect()->GetType()==pst::IS &&
	RemnantTest(split->GetSpect(),
		    split->GetType()==pst::IS?
		    &split->LT():NULL)==-1) stat=-1;
  }
  if (stat==-1) {
    split->SetMomentum(peo);
    spect->SetMomentum(pso);
    delete pj;
    delete pi;
    return stat;
  }
  pi->SetMass2(mi2);
  pi->SetSing(split->GetSing());
  pi->SetId(split->Id());
  pi->SetKScheme(split->KScheme());
  pi->SetKin(split->Kin());
  pj->SetKin(m_kscheme);
  pi->SetLT(split->LT());
  SetSplitInfo(peo,pso,split,pi,pj,stype);
  split->GetSing()->AddParton(pj);
  if (stype) split->GetSing()->BoostAllFS(pi,pj,spect,split->ForcedSplitting());
  int ustat(UpdateDaughters(split,pi,pj,jcv,mode));
  if (ustat<=0 || (split->GetSing()->GetLeft() &&
		   !(split->GetSing()->GetSplit()->Stat()&part_status::code::decayed))) {
    if (stype) split->GetSing()->BoostBackAllFS(pi,pj,spect,split->ForcedSplitting());
    delete pi;
    pj->DeleteAll();
    split->SetMomentum(peo);
    spect->SetMomentum(pso);
    return ustat;
  }
  const double split_weight {split->Weight()};
  m_weightsmap["Sudakov"] *= split_weight;
  msg_Debugging() << "sw = " << split_weight
                  << ", w = " << m_weightsmap["Sudakov"].Nominal() << "\n";
  if (m_reweight) {
    ATOOLS::Reweight(m_weightsmap["Sudakov"],
                     [this, split](double varweight,
                                   QCD_Variation_Params& varparams) -> double {
                       return varweight * Reweight(&varparams, *split);
                     });
  }
  Singlet * singlet = split->GetSing();
  split->GetSing()->SplitParton(split,pi,pj);
  for (PLiter plit(singlet->begin());
       plit!=singlet->end();++plit)
    (*plit)->UpdateDaughters();

  if (m_fusing) {
    // add missing particles to parton list
    p_list.push_back(pi);
    p_list.push_back(pj);
    p_list.push_back(spect);

    /*  p_list now contains all relevant partons. add first the IS partons and
        afterwards the FS partons to the amplitude*/

    Cluster_Amplitude * tmp_ampl = Cluster_Amplitude::New();
    size_t count_is(0);
    for(Parton_List::const_iterator it=p_list.begin(); it!=p_list.end(); ++it){
      Parton *parton = *it;
      if (parton->GetType()==pst::IS)  {
        PartonToAmplitude(parton, tmp_ampl);
        count_is++;
      }
    }

    for(Parton_List::const_iterator it=p_list.begin(); it!=p_list.end(); ++it){
      Parton *parton = *it;
      if (parton->GetType()==pst::FS)  PartonToAmplitude(parton, tmp_ampl);
    }

    tmp_ampl->SetNIn(count_is);
    CheckAmplitude(tmp_ampl);
    p_actual->UpdateAmplitude(tmp_ampl);

    msg_Debugging() << "Amplitude after Make kinematics: " << *tmp_ampl << "\n";
    tmp_ampl=NULL;
  }
  
  return 1;
}

void Shower::MakeTransition(Parton *split, const ATOOLS::Flavour &fla,
		       const ATOOLS::Flavour &flb) {
    DEBUG_FUNC("");
  Parton *spect(split->GetSpect());
  Vec4D pemitt(split->Momentum()), // momentum of transitioning gluon
   pspect(spect->Momentum());     // momentum of the spectator
  int stype(-1), stat(-1);
  double mbefore2 = split->Mass2();
  double mafter2 = flb.Mass(1)*flb.Mass(1);
  double mspect2 = spect->Mass2();
  if (fla.Kfcode() != kf_gluon || mbefore2 != 0.0) {
    msg_Error() << METHOD << "Somehow trying to transition something else than a gluon.";
    exit(EXIT_FAILURE);
  }
  if (split->GetType()==pst::FS) {
    if (spect->GetType()==pst::FS) {
      const Vec4D q = (pemitt+pspect);
      const double Q2 = q.Abs2(); 
      const double lam = sqr(Q2 - mafter2 - mspect2) - 4*mafter2*mspect2;
      pspect = (pspect - 0.5*(1.+mspect2/Q2)*q)*sqrt(lam/sqr(Q2-mspect2)) + 0.5*(Q2+mspect2-mafter2)/Q2*q;
      pemitt = q-pspect;
      //recoils the spector so that the emitter now has the correct mass
      //while keeping the correct spectator mass
    }
    else {
      // this is an FI transition
      const Vec4D q = (pspect - pemitt);
      const Vec4D qLong = Vec4D(q[0],0.0,0.0,q[3]);
      const double Q2 = q.Abs2(); 
      const double lam = sqr(Q2 - mafter2 - mspect2) - 4*mafter2*mspect2;
      pspect = (pspect - 0.5*(mspect2+Q2)/qLong.Abs2()*qLong)
          *sqrt((lam-4*mspect2*pemitt.PPerp2())/(sqr(Q2-mspect2) - 4*mspect2*pemitt.PPerp2()))
          + 0.5*(Q2+mspect2-mafter2)/(qLong.Abs2())*qLong;
      pemitt = pspect - q;
    }
  }
  else {
    msg_Error() << METHOD << "Transitions from the initial state are not allowed.";
    exit(EXIT_FAILURE);
  }
  split->SetMomentum(pemitt);
  split->SetMass2(mafter2);
  split->SetFlavour(flb);
  spect->SetMomentum(pspect);
}

bool Shower::EvolveSinglet(Singlet * act,const size_t &maxem,size_t &nem,
                           bool veto_extra_partons)
{
  p_actual=act;

  if (m_fusing) {
    Cluster_Amplitude * cl_tmp = Cluster_Amplitude::New();
    cl_tmp = SingletToAmplitude(act, cl_tmp);
    msg_Debugging() << "Amplitude from Singlet: " << *cl_tmp<< "\n" ;
    p_actual->UpdateAmplitude(cl_tmp);
  }

  Vec4D mom;
  double kt2win;
  if (p_actual->NLO()&128) {
    p_actual->Reduce();
    p_actual->SetNLO(0);
    ResetScales(p_actual->KtNext());
  }
  if (p_actual->NLO()&(4|8)) {
    msg_Debugging()<<"Skip MC@NLO emission\nSet p_T = "
		   <<sqrt(p_actual->KtNext())<<"\n";
    ResetScales(p_actual->KtNext());
    return true;
  }
  if (p_actual->GetSplit() &&
      (p_actual->GetSplit()->Stat()&part_status::code::fragmented) &&
      !(p_actual->GetSplit()->Stat()&part_status::code::decayed)) {
    msg_Debugging()<<"Skip EW clustering\n";
    return true;
  }
  if (p_actual->NME()+nem>m_maxpart) {
    if (p_actual->NLO()&32) {
      p_actual->Reduce();
      p_actual->SetNLO(0);
    }
    return true;
  }
  if (nem>=maxem) {
    if (p_actual->NLO()&32) {
      p_actual->Reduce();
      p_actual->SetNLO(0);
    }
    return true;
  }
  m_sudakov.SetKeepReweightingInfo(m_reweight);
  while (true) {
    // Main splitting loop
    for (Singlet::const_iterator it = p_actual->begin(); it != p_actual->end();
         ++it)
      if ((*it)->GetType() == pst::IS)
        SetXBj(*it);
    kt2win = 0.;
    Parton *split = SelectSplitting(kt2win);
    if ( split != NULL ) {
      msg_IODebugging() << "Selected split: \n" << *split << "\n";
    }
    else {
      msg_IODebugging() << "No split selected. kt2win = " << kt2win << "\n";
    }
    if (split == NULL) { // Singlet evolution is terminated
      msg_Debugging() << "No emission\n";
      ResetScales(p_actual->KtNext());
      for (Singlet::const_iterator it=p_actual->begin(); it!=p_actual->end();++it) {
        const double singlet_weight {(*it)->Weight()};
        if (singlet_weight != 1.0)
          msg_Debugging() << "Add wt for " << (**it) << ": " << singlet_weight
                          << "\n";
        m_weightsmap["Sudakov"] *= singlet_weight;
        if (m_reweight) {
          ATOOLS::Reweight(
              m_weightsmap["Sudakov"],
              [this, it](double varweight, QCD_Variation_Params& varparams)
                  -> double { return varweight * Reweight(&varparams, **it); });
          (*it)->SudakovReweightingInfos().clear();
        }
      }
      if (p_actual->NLO()&32) {
	p_actual->Reduce();
	p_actual->SetNLO(0);
      }
      return true;
    } else if (split->Transition() && m_flavC == (ATOOLS::Flavour)(kf_none)) {
      if (veto_extra_partons) {
        msg_Debugging()<<"CKKW veto of shower quarkonium transition\n";
        return false;
      }
      // Handles transitions
      const double tr_weight {split->Weight()};
      msg_IODebugging() << "Transition " << m_flavA << " -> " << m_flavB << "  ("
                      << m_flavC << ") "
                      << " at kt = " << sqrt(split->KtTest()) << "( "
                      << sqrt(split->GetSing()->KtNext()) << " .. "
                      << sqrt(split->KtStart()) << " ), z = " << split->ZTest()
                      << ", y = " << split->YTest() << " for\n"
                      << *split << "\n" << *split->GetSpect() << "\n"
                      << "Transition weight: " << tr_weight << endl
                      << "Resetting transition tag from " << split->Transition()
                      << " to false.\n";
      m_weightsmap["Sudakov"] *= tr_weight;
      CollectSurvivalWeights(kt2win, split);
      MakeTransition(split, m_flavA, m_flavB);
      msg_IODebugging() << "after transition\n" << *split << "\n" << *split->GetSpect() << "\n"
                      << " Shower weight: " << m_weightsmap["PS"] << endl;
      ResetScales(kt2win);
      ++nem;
      if (p_actual->NME()+nem>m_maxpart || nem >= maxem) return true;
    } else {
      msg_Debugging() << "Emission " << m_flavA << " -> " << m_flavB << " "
                      << m_flavC << " at kt = " << sqrt(split->KtTest()) << "( "
                      << sqrt(split->GetSing()->KtNext()) << " .. "
                      << sqrt(split->KtStart()) << " ), z = " << split->ZTest()
                      << ", y = " << split->YTest() << " for\n"
                      << *split << *split->GetSpect() << "\n";
      m_last[0] = m_last[1] = m_last[2] = m_last[3] = NULL;
      if (kt2win < split->GetSing()->KtNext()) {
        msg_Debugging() << "... Defer split ...\n\n";
        ResetScales(split->GetSing()->KtNext());
        if (p_actual->NLO() & 32) {
          p_actual->Reduce();
          p_actual->SetNLO(0);
          ResetScales(p_actual->KtNext());
        }
        return true;
      }
      ResetScales(kt2win);
      if (p_actual->NSkip()) {
	msg_Debugging()<<"Skip emissions "<<p_actual->NSkip()<<"\n";
	p_actual->SetNSkip(p_actual->NSkip()-1);
	continue;
      }
      if (!veto_extra_partons && p_actual->JF() && p_actual->NMax() &&
	  (p_actual->GetSplit()==NULL ||
	   (p_actual->GetSplit()->Stat()&part_status::code::decayed))) {
	msg_Debugging()<<"Highest Multi -> Disable jet veto\n";
	Singlet *sing(p_actual);
	sing->SetJF(NULL);
	while (sing->GetLeft()) {
	  sing=sing->GetLeft()->GetSing();
	  sing->SetJF(NULL);
	}
      }
      const auto qcd_parton = [](const Flavour &flav) {
        return int(flav.IsQuark() || flav.IsGluon());
      };
      const bool adds_parton = veto_extra_partons &&
        qcd_parton(m_flavC) +
        (split->GetType() == pst::FS ? qcd_parton(m_flavB) - qcd_parton(m_flavA) : 0) > 0;
      const auto quarkonium = [](const Flavour &flav) {
        return flav.IsQuarkonia() || flav.IsOctetMeson();
      };
      const bool changes_quarkonium = veto_extra_partons &&
        (quarkonium(m_flavC) ||
         (m_flavA != m_flavB && (quarkonium(m_flavA) || quarkonium(m_flavB))));
      double jcv(0.0);
      int kstat(MakeKinematics(split,m_flavA,m_flavB,m_flavC,jcv,
			       p_actual->NME()+nem>=m_maxpart));
      msg_Debugging()<<"stat = "<<kstat<<"\n";
      if (kstat<0) continue;
      if (kstat>0 && changes_quarkonium) {
        msg_Debugging()<<"CKKW veto of shower quarkonium splitting\n";
        return false;
      }
      if (kstat>0 && adds_parton) {
        msg_Debugging()<<"CKKW veto of extra shower parton\n";
        return false;
      }
      if (p_actual->NLO()&64) {
	msg_Debugging()<<"UNLOPS veto\n";
	p_actual->Reduce();
	p_actual->SetNLO(0);
	ResetScales(p_actual->KtNext());
	continue;
      }
      jcv = kstat ? jcv : -1.0;
      const bool is_jcv_positive {jcv >= 0.0};
      bool all_vetoed {true};
      const int nqcuts = s_variations->Size(Variations_Type::qcut);
      std::vector<bool> skips (nqcuts + 1, false);
      int nskips {0};
      ATOOLS::ReweightAll(
          m_weightsmap["QCUT"],
          [this, jcv, is_jcv_positive, &all_vetoed, &skips, &nskips](
              double varweight,
              size_t varindex,
              Qcut_Variation_Params* qcutparams) -> double {
            msg_Debugging()
                << "Applying veto weight to qcut var #" << varindex << " {\n";
            bool stat {is_jcv_positive};
            if (stat && p_actual->JF()) {
              const double fac {
                  qcutparams == nullptr ? 1.0 : qcutparams->m_scale_factor};
              stat = jcv < sqr(p_actual->JF()->Qcut() * fac);
              if (p_actual->JF()->Qcut()>rpa->gen.Ecms()) {
                if (!(p_actual->NLO()&2)) THROW(fatal_error, "Internal Error 111");
                stat = 0;
              }
              msg_Debugging() << "  jcv = " << sqrt(jcv) << " vs "
                              << p_actual->JF()->Qcut() << " * " << fac << " = "
                              << p_actual->JF()->Qcut() * fac << "\n";
            }
            if (stat) {
              msg_Debugging() << "} no jet veto\n";
              all_vetoed = false;
              return varweight;
            } else if (p_actual->NLO() & 2) {
              msg_Debugging() << "  skip emission\n";
              skips[varindex] = true;
              ++nskips;
              all_vetoed = false;
              msg_Debugging() << "} no jet veto\n";
              return varweight;
            } else {
              msg_Debugging() << "} jet veto\n";
              return 0.0;
            }
          });
      if (p_actual->NLO() & 2) {
        const int nqcdvars = s_variations->Size(Variations_Type::qcd);
        if (skips[0])
          nskips += nqcdvars;
        const double wskip {nskips / double(nqcuts + nqcdvars + 1)};
        if (ran->Get()<=wskip) {
	  double lkf(p_actual->LKF());
	  Singlet *sing(p_actual);
	  sing->SetLKF(1.0);
	  sing->SetNLO(sing->NLO()&~2);
	  while (sing->GetLeft()) {
	    sing=sing->GetLeft()->GetSing();
	    sing->SetLKF(1.0);
	    sing->SetNLO(sing->NLO()&~2);
	  }
          const double fac {1.0 / lkf / wskip};
          m_weightsmap["Sudakov"] *= fac;
          m_weightsmap["QCUT"] *= skips;
          continue;
        }
	else {
          const double fac {1.0 / (1.0 - wskip)};
          skips.flip();
          m_weightsmap["Sudakov"] *= fac;
          m_weightsmap["QCUT"] *= skips;
        }
      }
      if (all_vetoed) return false;
      Singlet *sing(p_actual);
      sing->SetJF(NULL);
      while (sing->GetLeft()) {
	sing=sing->GetLeft()->GetSing();
	sing->SetJF(NULL);
      }
      if (m_last[0])
        CollectSurvivalWeights(m_last[0]->KtStart(), NULL);
      ++nem;
      if (p_actual->NME()+nem>m_maxpart || nem >= maxem) {
	return true;
      }
    }
  } // FS this closes the main sudakov loop
  return true;
}

Parton *Shower::SelectSplitting(double & kt2win) {
  Parton *winner(NULL);
  for (PLiter splitter = p_actual->begin();
       splitter!=p_actual->end();splitter++) {
    if (TrialEmission(kt2win,*splitter)) winner = *splitter;
    msg_IODebugging() << METHOD << ": Trial emission for " << (*splitter)->GetFlavour().IDName() << ": "
                    << (winner == *splitter ? "selected" : "rejected") << "\n";
  }
  msg_IODebugging() << METHOD << ": Selected splitting: " << (winner ? winner->GetFlavour().IDName() : "none")
          << " at kt = " << sqrt(kt2win) << "\n";
  return winner;
}

bool Shower::TrialEmission(double & kt2win,Parton * split)
{
  if (split->KtStart()==0.0 ||
      split->KtStart()<split->GetSing()->KtNext()) return false;
  double kt2(0.),z(0.),y(0.),phi(0.);
  while (true) {
    if (m_sudakov.Generate(split,kt2win)) {
      m_sudakov.GetSplittingParameters(kt2,z,y,phi);
      split->SetWeight(m_sudakov.Weight());
      msg_IODebugging() << METHOD << ": trial at " << kt2 << " with old kt2win: " << kt2win << "\n";
      msg_IODebugging() << METHOD << ": flavours: A = " <<  m_sudakov.GetFlavourA().IDName()
                      << ", B = " << m_sudakov.GetFlavourB().IDName()
                      << ", C = " << m_sudakov.GetFlavourC().IDName() << "\n";
      if (split->Transition() && m_sudakov.GetFlavourC() == (ATOOLS::Flavour)(kf_none)) {
          // Thresholds are processed only when crossed from above. Keep the
          // exact winning scale for competition with other shower partons.
          kt2win = kt2;
          split->SetTest(kt2, z, y, phi);
          split->SetCol(m_sudakov.GetCol());
          m_flavA = m_sudakov.GetFlavourA();
          m_flavB = m_sudakov.GetFlavourB();
          m_flavC = m_sudakov.GetFlavourC();
          return true;
        }
      if (kt2 > kt2win) {
        kt2win = kt2;
        m_flavA = m_sudakov.GetFlavourA();
        m_flavB = m_sudakov.GetFlavourB();
        m_flavC = m_sudakov.GetFlavourC();
        m_lastcpl = m_sudakov.Selected()->Coupling()->Last();
        split->SetCol(m_sudakov.GetCol());
        split->SetTest(kt2, z, y, phi);
        msg_IODebugging() << METHOD << ": winner at " << kt2 << " with old kt2win: " << kt2win << "\n";
        msg_IODebugging() << METHOD << ": flavours: A = " <<  m_sudakov.GetFlavourA().IDName()
                      << ", B = " << m_sudakov.GetFlavourB().IDName()
                      << ", C = " << m_sudakov.GetFlavourC().IDName() << "\n";
        return true;
      }
    }
    else {
      split->SetWeight(m_sudakov.Weight());
    }
    return false;
  }
  return false;
}

void Shower::CollectSurvivalWeights(const double scale, Parton *const winner)
{
  for (Singlet::const_iterator it = p_actual->begin(); it != p_actual->end(); ++it) {
    // The winner's acceptance and survival corrections are already in Weight().
    // Ordinary winners have been replaced by their daughters at this point;
    // a transition winner remains in the singlet and must be excluded explicitly.
    if (*it != winner) {
      const double survival_weight = (*it)->Weight(scale);
      m_weightsmap["Sudakov"] *= survival_weight;
    }
    (*it)->Weights().clear();
    if (m_reweight) {
      ATOOLS::Reweight(
          m_weightsmap["Sudakov"],
          [this, it, scale](double varweight, QCD_Variation_Params& varparams)
              -> double { return varweight * Reweight(&varparams, **it, scale); });
      (*it)->SudakovReweightingInfos().clear();
    }
  }
}

double Shower::Reweight(QCD_Variation_Params* varparams,
                        Parton& splitter, const double scale)
{
  const double kt2win {scale >= 0. ? scale :
                      ((m_last[0] == NULL) ? 0.0 : m_last[0]->KtStart())};
  Sudakov_Reweighting_Infos& infos = splitter.SudakovReweightingInfos();
  double overallrewfactor {1.0};

  for (auto info : infos) {

    // do not reweighting trial emissions below the scale of the accepted
    // emission
    // NOTE: contrary to what one would expect, the infos are not strictly
    // ordered descending in pT, which means that we can not use `break` here,
    // instead we must use `continue`
    if (info.scale < kt2win)
      continue;

    const double rejwgt {1.0 - info.accwgt};
    double rewfactor {1.0};
    double accrewfactor {1.0};

    // perform PDF reweighting
    // NOTE: also the Jacobians depend on the Running_AlphaS class, but only
    // through the number of flavours, which should not vary between AlphaS
    // variations anyway; therefore we do not insert AlphaS for the PDF
    // reweighting
    const cstp::code type {info.sf->GetType()};
    if (type == cstp::II || type == cstp::FI || type == cstp::IF) {
      // insert new PDF
      const Flavour swappedflspec {info.sf->Lorentz()->FlSpec()};
      info.sf->Lorentz()->SetFlSpec(info.flspec);
      PDF::PDF_Base** swappedpdf {info.sf->PDF()};
      PDF::PDF_Base* pdf[] = {varparams->p_pdf1, varparams->p_pdf2};
      info.sf->SetPDF(pdf);
      // calculate new J
      const double lastJ(info.sf->Lorentz()->LastJ());
      double newJ;
      double muF2fac {1.0};
      if (varparams->m_showermuF2enabled)
	muF2fac = varparams->m_muF2fac;
      const double pdfscalevariation = info.sf->PDFScaleVariation();
      info.sf->SetPDFScaleVariation(muF2fac);
      switch (type) {
      case cstp::II:
        newJ = info.sf->Lorentz()->JII(
            info.z, info.y, info.x, muF2fac * info.scale, info.Q2);
        break;
      case cstp::IF:
        newJ = info.sf->Lorentz()->JIF(
            info.z, info.y, info.x, muF2fac * info.scale);
        break;
      case cstp::FI:
        newJ = info.sf->Lorentz()->JFI(
            info.y, info.x, muF2fac * info.scale);
        break;
      case cstp::FF:
      case cstp::none:
        THROW(fatal_error, "Unexpected splitting configuration");
      }
      // clean up
      info.sf->SetPDFScaleVariation(pdfscalevariation);
      info.sf->SetPDF(swappedpdf);
      info.sf->Lorentz()->SetLastJ(lastJ);
      info.sf->Lorentz()->SetFlSpec(swappedflspec);
      // validate and apply
      if (newJ == 0.0) {
        varparams->IncrementOrInitialiseWarningCounter(
            "different PDF cut-off");
        continue;
      } else {
        const double pdfrewfactor {newJ / info.lastj};
        if (pdfrewfactor < 0.25 || pdfrewfactor > 4.0) {
          varparams->IncrementOrInitialiseWarningCounter(
              "large PDF reweighting factor");
        }
        accrewfactor *= pdfrewfactor;
      }
    }

    // AlphaS reweighting
    if (info.sf->Coupling()->AllowsAlternativeCouplingUsage()) {
      // insert new AlphaS
      const double lastcpl {info.sf->Coupling()->Last()};
      double muR2fac {1.0};
      if (varparams->m_showermuR2enabled)
	muR2fac = varparams->m_muR2fac;
      info.sf->Coupling()->SetAlternativeUnderlyingCoupling(
          varparams->p_alphas, muR2fac);
      // calculate new coupling
      if(m_scvmode & 4)
        info.sf->Coupling()->SetCTFac(info.z);
      else if(m_scvmode & 8) {
        info.sf->Coupling()->SetCTFac(info.z*(1.-info.y));
      }
      double newcpl {info.sf->Coupling()->Coupling(info.scale, 0)};
      info.sf->Coupling()->SetCTFac(1);
      // clean up
      info.sf->Coupling()->SetAlternativeUnderlyingCoupling(nullptr);
      info.sf->Coupling()->SetLast(lastcpl);
      // validate and apply
      const double alphasrewfactor {newcpl / info.lastcpl};
      if (alphasrewfactor < 0.5 || alphasrewfactor > 2.0) {
        varparams->IncrementOrInitialiseWarningCounter(
            "large AlphaS reweighting factor");
      }
      accrewfactor *= alphasrewfactor;
    }

    // calculate and apply overall factor
    if (info.accepted) {
      rewfactor = accrewfactor;
    } else {
      rewfactor = 1.0 + (1.0 - accrewfactor) * (1.0 - rejwgt) / rejwgt;
    }
    overallrewfactor *= rewfactor;
  }

  // guard against gigantic accumulated reweighting factors
  if (std::abs(overallrewfactor) > m_maxreweightfactor) {
    msg_Debugging() << "Veto large CSS Sudakov reweighting factor for parton: "
                    << splitter;
    varparams->IncrementOrInitialiseWarningCounter(
        "vetoed large reweighting factor for parton");
    return 1.0;
  }

  return overallrewfactor;
}

void Shower::SetMS(const ATOOLS::Mass_Selector *const ms)
{
  m_sudakov.SetMS(ms);
  m_kinFF.SetMS(ms);
  m_kinFI.SetMS(ms);
  m_kinIF.SetMS(ms);
  m_kinII.SetMS(ms);
}

ATOOLS::Cluster_Amplitude *  Shower::SingletToAmplitude(const Singlet * sing, ATOOLS::Cluster_Amplitude * ampl){
  size_t is(0);
  for (Singlet::const_iterator it=sing->begin();it!=sing->end();++it){
      Parton *parton = *it;
      if(parton->GetType()==pst::IS){
          PartonToAmplitude(parton, ampl);
          is++;
      }
  }
  for (Singlet::const_iterator it=sing->begin();it!=sing->end();++it){
      Parton *parton = *it;
      if(parton->GetType()==pst::FS)   PartonToAmplitude(parton, ampl);
  }
  ampl->SetNIn(is);
  CheckAmplitude(ampl);
  return ampl;
}


void Shower::PartonToAmplitude(const Parton *parton, Cluster_Amplitude * ampl){
  ampl->CreateLeg(parton->Momentum(), parton->GetFlavour(),parton->Col(),parton->Id());
  // TODO: treat colors correctly. not needed so far
  ATOOLS::Cluster_Leg * leg = ampl->Legs().back();
  leg->SetFromDec(parton->FromDec());
  if (parton->GetType()==pst::IS) leg->SetMom(-leg->Mom());
  if(ampl->KT2()==0){
      ampl->SetKT2(parton->KtStart());
    }
}

void Shower::CheckAmplitude(const ATOOLS::Cluster_Amplitude *ampl){
  ATOOLS::Vec4D check;
  for(ClusterLeg_Vector::const_iterator it=ampl->Legs().begin(); it !=ampl->Legs().end(); ++it){
      ATOOLS::Cluster_Leg *leg = *it;
      check+=leg->Mom();
  }
  msg_Debugging() << " mom sum: " << check << "\n";
  //problematic: hadron decays, where the decaying hadron does not show up in the amplitude since its not a parton

}

