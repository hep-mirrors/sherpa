#include "AHADIC++/Tools/Hadronisation_Parameters.H"
#include "AHADIC++/Tools/Multiplet_Constructor.H"
#include "MODEL/Main/Model_Base.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Phys/Momenta_Stretcher.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Scoped_Settings.H"

using namespace AHADIC;
using namespace ATOOLS;
using namespace MODEL;
using namespace std;


Hadronisation_Parameters* AHADIC::hadpars = NULL;

Hadronisation_Parameters::Hadronisation_Parameters() :
  m_shower(0), p_constituents(nullptr), p_stransitions(nullptr),
  p_dtransitions(nullptr) {}

Hadronisation_Parameters::~Hadronisation_Parameters() {
  if (p_constituents!=NULL) {
    delete p_constituents;
    p_constituents=NULL;
  }
  if (p_stransitions!=NULL) {
    delete p_stransitions;
    p_stransitions=NULL;
  }
  if (p_dtransitions!=NULL) {
    delete p_dtransitions;
    p_dtransitions=NULL;
  }
}

void Hadronisation_Parameters::Init(Hadronisation_Reweighting * reweighting)
{
  bool diquarks  = true;
  p_constituents = new Constituents(diquarks, reweighting);
  Multiplet_Constructor multipletconstructor(false, reweighting);
  Wave_Functions * wavefunctions = multipletconstructor.GetWaveFunctions();
  p_stransitions = new Single_Transitions(wavefunctions, reweighting);
  p_dtransitions = new Double_Transitions(p_stransitions, reweighting);
}


void Hadronisation_Parameters::ReadParameters(string shower)
{
  if (shower=="Dire")     m_shower = 0;
  else if (shower=="CSS") m_shower = 1;
  auto s = Settings::GetMainSettings()["AHADIC"];
  m_parametermap[string("minmass2")] =
    s["MIN_MASS2"].SetDefault(0.10).Get<double>();
  ReadPoppingParameters();
  ReadMesonWeights();
  ReadSplittingParameters();
  ReadClusterToMesonPSParameters();
  for (const auto& kv : m_parametermap_vecs) {
    if (!kv.second.empty()) m_parametermap[kv.first] = kv.second[0];
  }
}

const double Hadronisation_Parameters::Get(string keyword) const
{
  map<string,double>::const_iterator piter = m_parametermap.find(keyword);
  if (piter!=m_parametermap.end()) return piter->second;
  msg_Tracking()<<"Error in Hadronisation_Parameters::Get("<<keyword<<") "
		<<"in "<<m_parametermap.size()<<".\n"
		<<"   Keyword not found. Return 0 and hope for the best.\n";
  return 0.;
}

std::vector<double>
Hadronisation_Parameters::GetVariationVector(const std::string& keyword) const
{
  auto piter = m_parametermap_vecs.find(keyword);
  if (piter != m_parametermap_vecs.end()) return piter->second;
  THROW(fatal_error,"Keyword not found in Hadronisation_Parameters vector map.");
}

const int Hadronisation_Parameters::Switch(string keyword) const
{
  map<string,int>::const_iterator siter = m_switchmap.find(keyword);
  if (siter!=m_switchmap.end()) return siter->second;
  msg_Tracking()<<"Error in Hadronisation_Parameters::Switch("<<keyword<<") "
		<<"in "<<m_switchmap.size()<<".\n"
		<<"   Keyword not found. Return 0 and hope for the best.\n";
  return 0;
}

void Hadronisation_Parameters::ReadSplittingParameters()
{
  auto s = Settings::GetMainSettings()["AHADIC"];
  // modes/forms for decays of gluons and clusters
  m_switchmap["KT_Ordering"] =
    s["KT_ORDER"].SetDefault(0).Get<int>();
  m_switchmap["GluonDecayForm"] =
    s["GLUON_DECAY_MODE"].SetDefault(0).Get<int>();
  m_switchmap["ClusterSplittingForm"] =
    s["CLUSTER_SPLITTING_MODE"].SetDefault(2).Get<int>();
  m_switchmap["RemnantSplittingForm"] =
    s["REMNANT_CLUSTER_MODE"].SetDefault(2).Get<int>();
  m_switchmap["reweight_max_nsplit"] =
    s["REWEIGHT_MAX_NSPLIT"].SetDefault(-1).Get<int>();
  m_parametermap[string("max_reweight_factor")] =
    s["MAX_REWEIGHT_FACTOR"].SetDefault(-1.).Get<double>();
  // generic parameter for non-perturbative transverse momentum
  m_parametermap_vecs[string("kT_0")]   =
    s["KT_0"].SetDefault<double>({1.320}).GetVector<double>();
  // gluon fragmentation
  m_parametermap_vecs[string("alphaG")] =
    s["ALPHA_G"].SetDefault({0.6320}).GetVector<double>();
  // light quark fragmentation
  m_parametermap_vecs[string("alphaL")] =
    s["ALPHA_L"].SetDefault({2.904}).GetVector<double>();
  m_parametermap_vecs[string("betaL")]  =
    s["BETA_L"].SetDefault({0.5394}).GetVector<double>();
  m_parametermap_vecs[string("gammaL")] =
    s["GAMMA_L"].SetDefault({0.3594}).GetVector<double>();
  // di-quark fragmentation
  m_parametermap_vecs[string("alphaD")] =
    s["ALPHA_D"].SetDefault({3.761}).GetVector<double>();
  m_parametermap_vecs[string("betaD")]  =
    s["BETA_D"].SetDefault({0.5405}).GetVector<double>();
  m_parametermap_vecs[string("gammaD")] =
    s["GAMMA_D"].SetDefault({0.02235}).GetVector<double>();
  // beam particle fragmentation
  m_parametermap_vecs[string("alphaB")] =
    s["ALPHA_B"].SetDefault({14.2}).GetVector<double>();
  m_parametermap_vecs[string("betaB")]  =
    s["BETA_B"].SetDefault({1.6}).GetVector<double>();
  m_parametermap_vecs[string("gammaB")] =
    s["GAMMA_B"].SetDefault({8.1}).GetVector<double>();
  // heavy quark fragmentation function
  m_parametermap_vecs[string("alphaH")] =
    s["ALPHA_H"].SetDefault({0.9437}).GetVector<double>();
  m_parametermap_vecs[string("betaH")]  =
    s["BETA_H"].SetDefault({1.028}).GetVector<double>();
  m_parametermap_vecs[string("gammaH")] =
    s["GAMMA_H"].SetDefault({0.07544}).GetVector<double>();
  // These guys make a lot of difference - especially the transition ones, once we switch them on.
  m_switchmap["direct_transition"] =
    s["DIRECT_TRANSITIONS"].SetDefault(1).Get<int>();
  m_parametermap[string("decay_threshold")] =
    s["DECAY_THRESHOLD"].SetDefault(0.02).Get<double>();
  m_parametermap[string("transition_threshold")] =
    s["TRANSITION_THRESHOLD"].SetDefault(0.51).Get<double>();
  // Probably irrelevant as long as they are small.
  // We will probably not have to tune them.
  m_parametermap[string("piphoton_threshold")] =
    s["PI_PHOTON_THRESHOLD"].SetDefault(0.150).Get<double>();
  m_parametermap[string("dipion_threshold")] =
    s["DI_PION_THRESHOLD"].SetDefault(0.300).Get<double>();
  m_parametermap[string("open_threshold")] =
    s["OPEN_THRESHOLD"].SetDefault(0.100).Get<double>();
  m_parametermap_vecs[string("kT_max")] =
    s["PT_MAX"].SetDefault<double>({0.7641}).GetVector<double>();
}

void Hadronisation_Parameters::ReadClusterToMesonPSParameters()
{
  auto s = Settings::GetMainSettings()["AHADIC"];
  m_parametermap_vecs[string("mass_exponent")]          =
    s["MASS_EXPONENT"].SetDefault<double>({0.0}).GetVector<double>();
  m_parametermap_vecs[string("prompt_decay_exponent")]          =
    s["PROMPT_DECAY_EXPONENT"].SetDefault<double>({-1.0}).GetVector<double>();
}

void Hadronisation_Parameters::ReadMesonWeights()
{
  auto s = Settings::GetMainSettings()["AHADIC"];
  m_parametermap_vecs[string("Singlet_Suppression")]   =
    s["SINGLET_MODIFIER"].SetDefault<double>({2.0}).GetVector<double>();
  m_parametermap_vecs[string("Mixing_Angle_0+")]    =
    s["Mixing_0+"].SetDefault<double>({-14.1/180.0*M_PI}).GetVector<double>();
  m_parametermap_vecs[string("Mixing_Angle_1-")]    =
    s["Mixing_1-"].SetDefault<double>({36.4/180.0*M_PI}).GetVector<double>();
  m_parametermap_vecs[string("Mixing_Angle_2+")]    =
    s["Mixing_2+"].SetDefault<double>({27.0/180.0*M_PI}).GetVector<double>();
  m_parametermap[string("Mixing_Angle_3-")]    =
    s["Mixing_3-"].SetDefault<double>(0.5411).Get<double>();;
  m_parametermap[string("Mixing_Angle_4+")]    =
    s["Mixing_4+"].SetDefault<double>(0.6283).Get<double>();;

  // Mesons currently included
  m_parametermap_vecs[string("Multiplet_Meson_R0L0S0")]   =
    s["MULTI_WEIGHT_R0L0_PSEUDOSCALARS"].SetDefault<double>({1.00}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Meson_R0L0S1")]   =
    s["MULTI_WEIGHT_R0L0_VECTORS"].SetDefault<double>({m_shower ? 2.5 : 2.2}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Meson_R0L0S2")]   =
    s["MULTI_WEIGHT_R0L0_TENSORS2"].SetDefault<double>({1.5}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Meson_R0L1S0")]   =
    s["MULTI_WEIGHT_R0L1_SCALARS"].SetDefault<double>({0.0}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Meson_R0L1S1")]   =
    s["MULTI_WEIGHT_R0L1_AXIALVECTORS"].SetDefault<double>({0.0}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Meson_R0L2S2")]   =
    s["MULTI_WEIGHT_R0L2_VECTORS"].SetDefault<double>({0.5}).GetVector<double>();
  // Baryons currently included
  m_parametermap_vecs[string("Multiplet_Baryon_R0L0S1/2")]   =
    s["MULTI_WEIGHT_R0L0_N_1/2"].SetDefault<double>({1.00}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Baryon_R1L0S1/2")]   =
    s["MULTI_WEIGHT_R1L0_N_1/2"].SetDefault<double>({0.1}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Baryon_R2L0S1/2")]   =
    s["MULTI_WEIGHT_R2L0_N_1/2"].SetDefault<double>({0.0}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Baryon_R1_1L0S1/2")] =
    s["MULTI_WEIGHT_R1_1L0_N_1/2"].SetDefault<double>({0.0}).GetVector<double>();
  m_parametermap_vecs[string("Multiplet_Baryon_R0L0S3/2")]   =
    s["MULTI_WEIGHT_R0L0_DELTA_3/2"].SetDefault<double>({0.15}).GetVector<double>();
  // Individual hadrons or groups of hadrons
  m_parametermap_vecs[string("eta_modifier")]   =
    s["ETA_MODIFIER"].SetDefault<double>({m_shower ? 2.761 : 2.82}).GetVector<double>();
  m_parametermap_vecs[string("eta_prime_modifier")]   =
    s["ETA_PRIME_MODIFIER"].SetDefault<double>({m_shower ? 2.302 : 2.03}).GetVector<double>();
  m_parametermap_vecs[string("Singlet_Baryon_modifier")]    =
    s["SINGLETBARYON_MODIFIER"].SetDefault<double>({1.80}).GetVector<double>();
  m_parametermap_vecs[string("CharmBaryon_Enhancement")]    =
    s["CHARMBARYON_ENHANCEMENT"].SetDefault<double>({8.00}).GetVector<double>();
  m_parametermap_vecs[string("BeautyBaryon_Enhancement")]    =
    s["BEAUTYBARYON_ENHANCEMENT"].SetDefault<double>({0.80}).GetVector<double>();
  m_parametermap_vecs[string("CharmStrange_Enhancement")]    =
    s["CHARMSTRANGE_ENHANCEMENT"].SetDefault<double>({2.00}).GetVector<double>();
  m_parametermap_vecs[string("BeautyStrange_Enhancement")]    =
    s["BEAUTYSTRANGE_ENHANCEMENT"].SetDefault<double>({1.40}).GetVector<double>();
  m_parametermap_vecs[string("BeautyCharm_Enhancement")]    =
    s["BEAUTYCHARM_ENHANCEMENT"].SetDefault<double>({1.00}).GetVector<double>();
}

namespace {
  vector<double> Product(vector<double> a, vector<double> b)
  {
    const size_t n = Max(a.size(),b.size());
    a.resize(n,a[0]);
    b.resize(n,b[0]);
    for (size_t i=0;i<n;++i) a[i] *= b[i];
    return a;
  }
}

void Hadronisation_Parameters::ReadPoppingParameters()
{
  auto s = Settings::GetMainSettings()["AHADIC"];
  vector<double> strange;
  m_parametermap_vecs[string("Strange_fraction")] = strange =
    s["STRANGE_FRACTION"].SetDefault({0.4299}).GetVector<double>();
  m_parametermap_vecs[string("Baryon_fraction")]        =
    s["BARYON_FRACTION"].SetDefault({0.2204}).GetVector<double>();
  m_parametermap_vecs[string("P_qs_by_P_qq")]           =
    Product(s["P_QS_by_P_QQ_norm"].SetDefault({0.7248}).GetVector<double>(), strange);
  m_parametermap_vecs[string("P_ss_by_P_qq")]           =
    Product(s["P_SS_by_P_QQ_norm"].SetDefault({0.02930}).GetVector<double>(), Product(strange,strange));
  m_parametermap_vecs[string("P_di_1_by_P_di_0")]       =
    s["P_QQ1_by_P_QQ0"].SetDefault({0.5325}).GetVector<double>();
}


bool Hadronisation_Parameters::AdjustMomenta(const int n,
                                             ATOOLS::Vec4D* moms,
                                             const double* masses)
{
  Momenta_Stretcher stretcher;
  if (n==1) return false;
  bool success(true);
  if (n!=2) {
    bool  prepare=false,boost=false;
    Poincare rest;
    Vec4D cms = Vec4D(0.,0.,0.,0.);
    double mass(0.);
    for (int i=0;i<n;i++) {
      cms  += moms[i];
      mass += masses[i];
      if (dabs(moms[i].Abs2())>1.e-6) prepare = true;
    }
    if (Vec3D(cms).Abs()>1.e-6) {
      boost = true;
      rest  = Poincare(cms);
      for (int i=0;i<n;i++) rest.Boost(moms[i]);
    }
    if (mass>sqrt(cms.Abs2())) {
      msg_Error()<<"Error in "<<METHOD<<" : "<<"\n"
		 <<"   Total mass = "<<mass<<", "
		 <<"total E = "<<sqrt(cms.Abs2())<<":\n";
      for (int i=0;i<n;i++) {
	msg_Error()<<"   "<<i<<"th mass = "<<masses[i]<<"\n";
      }
      msg_Error()<<"   Will possibly lead to retrying the event.\n";
      if (boost) {
	for (int i=0;i<n;i++) rest.BoostBack(moms[i]);
      }
      return false;
    }
    if (prepare) success = success && stretcher.ZeroThem(0,n,moms,1.e-10);
    if (!success) std::cout<<METHOD<<" failed for ZeroThem(0,"<<n<<").\n";
    success = success && stretcher.MassThem(0,n,moms,masses);
    if (!success) std::cout<<METHOD<<" failed for MassThem(0,"<<n<<").\n";
    if (boost) {
      for (int i=0;i<n;i++) rest.BoostBack(moms[i]);
    }
  }
  else {
    success = stretcher.MassThem(0,n,moms,masses,1.e-10);
    if (!success) std::cout<<METHOD<<" failed for MassThem(0,"<<n<<"), 2nd.\n";
  }
  if (!success && msg->LevelIsDebugging()) {
    msg_Debugging()<<"Error in "<<METHOD<<" : "<<"\n"
		  <<"   Could not shift particles on new shells.\n";
    for (int i=0;i<n;i++) {
      msg_Debugging()<<"   "<<i<<"th mass = "<<masses[i]<<"\n";
    }
    msg_Debugging()<<"   Will lead to retrying the event.\n";
  }
  return success;
}
