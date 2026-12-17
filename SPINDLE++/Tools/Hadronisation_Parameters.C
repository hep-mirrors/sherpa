#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Constituents.H"
#include "SPINDLE++/Tools/Multiplet_Constructor.H"
#include "ATOOLS/Phys/Momenta_Stretcher.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Scoped_Settings.H"

#include <tuple>
#include "SPINDLE++/Tools/Multiplet_Table.H"
using namespace SPINDLE;
using namespace ATOOLS;
using namespace std;

Hadronisation_Parameters* SPINDLE::hadpars = NULL;

Hadronisation_Parameters::Hadronisation_Parameters() :
  m_shower(0), p_constituents(nullptr), p_multipletconstructor(nullptr),
  p_stransitions(nullptr), p_dtransitions(nullptr) {}

Wave_Functions * Hadronisation_Parameters::GetWaveFunctions() {
  return p_multipletconstructor ?
    p_multipletconstructor->GetWaveFunctions() : NULL;
}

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

void Hadronisation_Parameters::Init(string shower)
{
  if (shower=="Dire")     m_shower = 0;
  else if (shower=="CSS") m_shower = 1;
  ReadParameters();

  bool diquarks  = true;
  p_constituents = new Constituents(diquarks);
  p_multipletconstructor = new Multiplet_Constructor(false);
  Wave_Functions * wavefunctions = p_multipletconstructor->GetWaveFunctions();
  p_stransitions = new Single_Transitions(wavefunctions);
  p_dtransitions = new Double_Transitions(p_stransitions);
}

/*!
  Register one parameter with its default.  Every key the code reads must pass
  through here: a key that is never registered makes Get() fall back on 0, and
  0 is a legitimate value for most switches, so the failure is silent.
*/
bool Hadronisation_Parameters::Taken(const string & key,const string & tag,
                                     const char * what) const {
  /*!
    A key or a tag may be registered once, whatever its type.  Two
    registrations of one tag are a bug in either direction: with different
    defaults Sherpa's Scoped_Settings rejects the second SetDefault outright.
    The check spans all three maps, so registering a key as a switch and
    again as a parameter is caught, too.
  */
  bool known = m_switches.find(key)!=m_switches.end() ||
               m_options.find(key)!=m_options.end() ||
               m_parametermap.find(key)!=m_parametermap.end() ||
               m_regtags.find(tag)!=m_regtags.end();
  if (known)
    msg_Error()<<METHOD<<": '"<<key<<"' (tag "<<tag<<") is already registered;"
               <<" the second registration, as a "<<what<<", is IGNORED.\n"
               <<"   Remove it: a setting has exactly one type and one"
               <<" default.\n";
  return known;
}

void Hadronisation_Parameters::RegSwitch(const string & key,const string & tag,
                                         const bool & def) {
  if (Taken(key,tag,"switch")) return;
  auto s = Settings::GetMainSettings()["SPINDLE"];
  m_switches[key] = s[tag].SetDefault(def).Get<bool>();
  m_regtags.insert(tag);
}

void Hadronisation_Parameters::RegOption(const string & key,const string & tag,
                                         const int & def) {
  if (Taken(key,tag,"option")) return;
  auto s = Settings::GetMainSettings()["SPINDLE"];
  m_options[key] = s[tag].SetDefault(def).Get<int>();
  m_regtags.insert(tag);
}

/*!
  An option that selects one of a fixed set of behaviours.  The value is the
  index into names, 0 is the default and is what is registered, and a value
  outside 0 .. names.size()-1 is refused here, once, with the name of what is
  used instead -- so no reader has to range-check or remap it.
*/
void Hadronisation_Parameters::RegChoice(const string & key,const string & tag,
                                         const std::vector<string> & names) {
  if (Taken(key,tag,"option")) return;
  auto s = Settings::GetMainSettings()["SPINDLE"];
  int v = s[tag].SetDefault(0).Get<int>();
  if (v<0 || v>=int(names.size())) {
    msg_Error()<<METHOD<<": "<<tag<<" = "<<v<<" is not 0 to "
               <<names.size()-1<<"; using 0 ("<<names[0]<<").\n";
    v = 0;
  }
  m_options[key] = v;
  m_choicenames[key] = names;
  m_regtags.insert(tag);
}

void Hadronisation_Parameters::RegParam(const string & key,const string & tag,
                                        const double & def) {
  if (Taken(key,tag,"parameter")) return;
  auto s = Settings::GetMainSettings()["SPINDLE"];
  m_parametermap[key] = s[tag].SetDefault(def).Get<double>();
  m_regtags.insert(tag);
}

namespace {
  //! key, tag, default
  typedef std::tuple<std::string,std::string,double> Param_Row;
  typedef std::tuple<std::string,std::string,bool>   Switch_Row;
}

/*!
  Every setting, by stage, with its default; the meaning of each is in
  Sherpa.yaml and in spindle_algorithms.tex.  The flavour and multiplet
  tables are read first, because Constituents and Multiplet_Table are built
  from them in Init; sigma_perp = sqrt(kappa/pi) is derived from the string
  tension once it is read.
*/
void Hadronisation_Parameters::ReadParameters() {
  ReadPoppingParameters();
  ReadMesonWeights();
  RegSwitch("analysis","ANALYSIS",false);
  ReadFormationParameters();
  ReadOrbitalParameters();
  ReadSplittingParameters();
  ReadHadronClusterParameters();
  ReadDecayParameters();
  ReadResonanceParameters();
  m_sigmaperp = sqrt(Max(m_parametermap["string_tension"],1.e-6)/M_PI);
}

/*!
  The clusters' orbital angular momentum: the largest l tabulated and the
  cap from the cluster's size.
*/
void Hadronisation_Parameters::ReadOrbitalParameters() {
  RegOption("l_max","L_MAX",100);
  RegChoice("orbital_cap","ORBITAL_CAP",{"off","radius"});
  RegParam("orbital_cap_radius","ORBITAL_CAP_RADIUS",1.0);
}

//! singlets, formation times and placement, the mass shift and rescue
void Hadronisation_Parameters::ReadFormationParameters() {
  for (const Param_Row & p : std::vector<Param_Row>{
         {"formation_scale","FORMATION_SCALE",1.0},
         {"position_smearing","POSITION_SMEARING",1.0},
       }) RegParam(std::get<0>(p),std::get<1>(p),std::get<2>(p));
  RegSwitch("randomise_helicities","RANDOMISE_HELICITIES",true);
  RegChoice("formation_mode","FORMATION_MODE",
            {"scale_times_mass","lambda_times_mass","lambda","max_scale"});
  RegChoice("position_smearing_scale","POSITION_SMEARING_SCALE",
            {"virtuality_plus_kappa","virtuality","none",
             "system_mass","kappa","kt2_plus_kappa"});
  RegChoice("position_smearing_mode","POSITION_SMEARING_MODE",
            {"transverse","isotropic"});
  RegChoice("massification_donors","MASSIFICATION_DONORS",
            {"grouped","democratic","per_singlet"});
  RegChoice("singlet_rescue_donor","SINGLET_RESCUE_DONOR",
            {"whole_remainder","nearest_singlet"});
}

//! gluon splitting, pair spins, the formation walk
void Hadronisation_Parameters::ReadSplittingParameters() {
  for (const Param_Row & p : std::vector<Param_Row>{
         {"gluon_t0","GLUON_T0",1.0},
         {"gluon_kt2max","GLUON_KT2MAX",4.0},
         {"pair_3p0_kt2","PAIR_3P0_KT2",1.0},
         {"string_tension","STRING_TENSION",0.18}
       }) RegParam(std::get<0>(p),std::get<1>(p),std::get<2>(p));
  for (const Switch_Row & p : std::vector<Switch_Row>{
         {"linear_gluon_polarisation","LINEAR_GLUON_POLARISATION",true},
         {"spin_recoil_rotation","SPIN_RECOIL_ROTATION",true},
         {"gluon_pol_guess","GLUON_POL_GUESS",true},
         {"pair_entanglement","PAIR_ENTANGLEMENT",true}
       }) RegSwitch(std::get<0>(p),std::get<1>(p),std::get<2>(p));
  RegOption("gluon_trials","GLUON_TRIALS",200);
  RegChoice("pair_spin_model","PAIR_SPIN_MODEL",
            {"perturbative","three_p_zero","below_scale"});
}

//! the decays of clusters above their critical mass into a hadron and a cluster
void Hadronisation_Parameters::ReadHadronClusterParameters() {
  for (const Param_Row & p : std::vector<Param_Row>{
         {"decay_delta","DECAY_DELTA",1.0},
         {"decay_delta_heavy","DECAY_DELTA_HEAVY",1.0},
         {"decay_kt_width","DECAY_KT_WIDTH",0.35},
         {"decay_kt_max","DECAY_KT_MAX",1.0},
         {"decay_kt_m0","DECAY_KT_M0",2.0}
       }) RegParam(std::get<0>(p),std::get<1>(p),std::get<2>(p));
  RegOption("decay_trials","DECAY_TRIALS",50);
  RegOption("decay_maxdepth","DECAY_MAXDEPTH",20);
  RegChoice("decay_z","DECAY_Z",{"splitting_function","two_step",
                                "two_step_zeta"});
  RegChoice("decay_kt","DECAY_KT",{"none","gaussian","inverse_square"});
  RegChoice("decay_kt_scaling","DECAY_KT_SCALING",{"fixed","sqrt_mass"});
  RegChoice("decay_end","DECAY_END",{"inside_out","random","weighted","mixed"});
}

//! cluster decays
void Hadronisation_Parameters::ReadDecayParameters() {
  for (const Param_Row & p : std::vector<Param_Row>{
         {"decay_3p0_beta","DECAY_3P0_BETA",0.4},
         {"decay_radius","DECAY_RADIUS",1.0},
         {"decay_radius_m0","DECAY_RADIUS_M0",1.0}
       }) RegParam(std::get<0>(p),std::get<1>(p),std::get<2>(p));
  for (const Switch_Row & p : std::vector<Switch_Row>{
         {"hadron_spin_density","HADRON_SPIN_DENSITY",true},
         {"decay_ls_recoupling","DECAY_LS_RECOUPLING",false}
       }) RegSwitch(std::get<0>(p),std::get<1>(p),std::get<2>(p));
}

//! a cluster that becomes one hadron of its J^PC
void Hadronisation_Parameters::ReadResonanceParameters() {
  RegParam("resonance_weight","RESONANCE_WEIGHT",1.e-4);
  RegParam("resonance_width_min","RESONANCE_WIDTH_MIN",0.1);
  RegParam("resonance_width_min_ss","RESONANCE_WIDTH_MIN_SS",0.1);
  RegParam("resonance_reach","RESONANCE_REACH",1.0);
}

double Hadronisation_Parameters::KinMass(const Flavour & fl) const {
  if (fl.IsGluon()) return 0.;
  return p_constituents ? p_constituents->Mass(fl) : fl.Mass();
}

double Hadronisation_Parameters::DressMass(const Flavour & fl) const {
  return p_constituents ? p_constituents->DressedMass(fl) : fl.HadMass();
}

const double Hadronisation_Parameters::Get(string keyword) const
{
  map<string,double>::const_iterator piter = m_parametermap.find(keyword);
  if (piter!=m_parametermap.end()) return piter->second;
  msg_Error()<<METHOD<<": no PARAMETER '"<<keyword<<"' is registered"
             <<" ("<<m_parametermap.size()<<" are). Returning 0.\n"
             <<"   Either the key is misspelt or it is a switch or an option;"
             <<" this is not a place to fall back on a default.\n";
  return 0.;
}

bool Hadronisation_Parameters::Switch(string keyword) const
{
  map<string,bool>::const_iterator siter = m_switches.find(keyword);
  if (siter!=m_switches.end()) return siter->second;
  msg_Error()<<METHOD<<": no SWITCH '"<<keyword<<"' is registered"
             <<" ("<<m_switches.size()<<" are). Returning false.\n";
  return false;
}

int Hadronisation_Parameters::Option(string keyword) const
{
  map<string,int>::const_iterator oiter = m_options.find(keyword);
  if (oiter!=m_options.end()) return oiter->second;
  msg_Error()<<METHOD<<": no OPTION '"<<keyword<<"' is registered"
             <<" ("<<m_options.size()<<" are). Returning 0.\n";
  return 0;
}

void Hadronisation_Parameters::ReadMesonWeights() {
  RegParam("Singlet_Weight","SINGLET_WEIGHT",2.0);
  RegParam("Mixing_Angle_0+","Mixing_0+",-14.1/180.0*M_PI);
  RegParam("Mixing_Angle_0++","Mixing_0++",atan(1./sqrt(2.)));
  RegParam("Mixing_Angle_1-","Mixing_1-",36.4/180.0*M_PI);
  RegParam("Mixing_Angle_2+","Mixing_2+",27.0/180.0*M_PI);
  RegParam("Mixing_Angle_3-","Mixing_3-",0.5411);
  RegParam("Mixing_Angle_4+","Mixing_4+",0.6283);
  ReadMultipletWeights();
  ReadHadronModifiers();
}

/*!
  Each multiplet is switched and weighted by one member, its anchor:

    111     pi          M_R0_L0_S0_J0  2112   n         B_R0_L0_2J1
    113     rho         M_R0_L0_S1_J1  1114   Delta-    B_R0_L0_2J3
    115     a_2         M_R0_L1_S1_J2  102112 N(1440)   B_R1_L0_2J1
    117     rho_3       M_R0_L2_S1_J3  202112 N(1520)   B_R2_L0_2J1
    9000111 a_0(980)    M_I1_R0_L0_J0
    10111   a_0(1450)   M_R0_L1_S1_J0
    10113   b_1(1235)   M_R0_L1_S0_J1
    20113   a_1(1260)   M_R0_L1_S1_J1

  Weight 0 removes the multiplet (DefaultWeight).  9000111, the light
  scalars, is 0 by default; its isoscalars are f_0(500) and f_0(980)
  (IsSecondScalar), at Mixing_0++, ideal mixing by default.
*/
/*!
  1, except 0 for the light scalars (9000111) and for the multiplets that
  have not been tuned against data: the 0++ (10111) and 1+- (10113) of
  n_L = 1.
*/
double Hadronisation_Parameters::DefaultWeight(const long & anchor) {
  return (anchor==9000111 || anchor==10111 || anchor==10113) ? 0. : 1.;
}

void Hadronisation_Parameters::ReadMultipletWeights() {
  for (long a : Multiplet_Table::Anchors()) {
    const std::string kf = std::to_string(a);
    RegParam("Multiplet_"+kf,"MULTI_WEIGHT_"+kf,DefaultWeight(a));
    m_multipletweight[Multiplet_Table::MultipletNameOf(a)] =
      Get("Multiplet_"+kf);
  }
}

//! individual hadrons and heavy-flavour groups
void Hadronisation_Parameters::ReadHadronModifiers() {
  RegParam("eta_modifier","ETA_MODIFIER",1.0);
  RegParam("eta_prime_modifier","ETA_PRIME_MODIFIER",1.0);
  RegParam("Singlet_Baryon_modifier","SINGLETBARYON_MODIFIER",1.0);
  RegParam("CharmBaryon_Enhancement","CHARMBARYON_ENHANCEMENT",1.0);
  RegParam("BeautyBaryon_Enhancement","BEAUTYBARYON_ENHANCEMENT",1.0);
  RegParam("CharmStrange_Enhancement","CHARMSTRANGE_ENHANCEMENT",1.0);
  RegParam("BeautyStrange_Enhancement","BEAUTYSTRANGE_ENHANCEMENT",1.0);
  RegParam("BeautyCharm_Enhancement","BEAUTYCHARM_ENHANCEMENT",1.0);
}

void Hadronisation_Parameters::ReadPoppingParameters()
{
  auto s = Settings::GetMainSettings()["SPINDLE"];
  double strange;
  RegParam("Strange_fraction","STRANGE_FRACTION",0.7);
  strange = m_parametermap["Strange_fraction"];
  RegParam("Baryon_fraction","BARYON_FRACTION",0.4);
  m_parametermap[string("P_qs_by_P_qq")]           =
    (s["P_QS_by_P_QQ_norm"].SetDefault(0.56).Get<double>())*strange;
  m_parametermap[string("P_ss_by_P_qq")]           =
    (s["P_SS_by_P_QQ_norm"].SetDefault(0.056).Get<double>())*sqr(strange);
  RegParam("P_di_1_by_P_di_0","P_QQ1_by_P_QQ0",0.60);
}

