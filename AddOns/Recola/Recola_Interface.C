#include "ATOOLS/Org/CXXFLAGS_PACKAGES.H"
#include "MODEL/Main/Model_Base.H"
#include "MODEL/Main/Running_AlphaS.H"
#include "MODEL/Main/Running_AlphaQED.H"
#include "PHASIC++/Main/Phase_Space_Handler.H"
#include "PHASIC++/Process/Process_Base.H"
#include "PHASIC++/Process/External_ME_Args.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Library_Loader.H"
#include "ATOOLS/Org/My_MPI.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include <algorithm>
#include <sys/stat.h>

#include "Recola_Interface.H"

// recola.h defines non-inline function bodies (in Recola 2.x), so it must only
// ever be included in this single translation unit; all other files go through
// the Recola_Interface wrappers.
#ifdef USING__RECOLA2
// Recola 2.x ships a plain C header without an extern "C" guard; without it the
// declarations of the Fortran symbols get C++-mangled and resolve to null at
// runtime instead of finding the library's C symbols.
#include <cstring>
extern "C" {
#include "recola.h"
}
#else
#include "recola.h"
#endif

using namespace PHASIC;
using namespace MODEL;
using namespace ATOOLS;
using namespace std;

#ifdef USING__RECOLA2
namespace Recola {
  // Recola 2.x renamed/changed the signatures of a few functions relative to
  // Recola 1.x; these shims restore the Recola 1.x call signatures used below.
  inline void set_alphas_rcl(double a, double s, int nf)
  {
    ::set_alphas_rcl(&a, &s, &nf);
  }
  inline void use_alpha0_scheme_rcl(double a)
  {
    ::use_alpha0_scheme_and_set_alpha_rcl(a);
  }
  inline void use_alphaz_scheme_rcl(double a)
  {
    ::use_alphaz_scheme_and_set_alpha_rcl(a);
  }
  inline void compute_process_rcl(int npr, double p[][4], const char* order,
                                  double A2[2])
  {
    int momcheck;
    ::compute_process_rcl(npr, p, order, A2, &momcheck);
  }
  inline void compute_process_rcl(int npr, double p[][4], const char* order,
                                  double A2[2], bool& momenta_check)
  {
    int momcheck;
    ::compute_process_rcl(npr, p, order, A2, &momcheck);
    momenta_check = momcheck;
  }
  inline void get_squared_amplitude_rcl(int npr, int pow, const char* order,
                                        double& A2)
  {
    ::get_squared_amplitude_r1_rcl(npr, pow, order, &A2);
  }
  inline void get_polarized_squared_amplitude_rcl(int npr, int pow,
                                                  const char* order,
                                                  const int hel[], double& A2h)
  {
    ::get_polarized_squared_amplitude_r1_rcl(npr, pow, order, hel, &A2h);
  }
  inline Complex get_amplitude_rcl(int npr, int pow, const char* order,
                                   int colour[], int hel[])
  {
    dcomplex a;
    a.dr = a.di = 0.;
    ::get_amplitude_r1_rcl(npr, pow, order, colour, hel, &a);
    return Complex(a.dr, a.di);
  }
}
#endif

bool Recola::Recola_Interface::HelicityAmplitudes(int id, std::vector<Complex> &a0,
                                                  std::vector<Complex> &a1,
                                                  std::vector<std::vector<int> > &hel)
{
  a0.clear(); a1.clear(); hel.clear();
#ifndef USING__RECOLA2
  return false;
#else
  if (s_procmap.find(id) == s_procmap.end()) return false;
  const PHASIC::Process_Info &pi(s_procmap[id]);
  const ATOOLS::Flavour_Vector flavs(pi.ExtractFlavours());
  const size_t n(flavs.size());
  if (n < 3) return false;
  const int boqcd(pi.m_maxcpl[0]-pi.m_fi.m_nlocpl[0]);
  const int voqcd(pi.m_maxcpl[0]);

  { static bool warned(false);
    if (!warned) {
      warned = true;
      bool photon(false);
      for (size_t l(0); l < n; ++l) if (flavs[l].IsPhoton()) photon = true;
      if (photon && Flavour(kf_h0).Width() != 0.)
        msg_Error()<<METHOD<<"(): external photon with a non-zero Higgs width;"
                   <<" Recola 2.3.0 returns NaN loop amplitudes there. Set"
                   <<" PARTICLE_DATA: 25: Width: 0.\n";
      Settings& s = Settings::GetMainSettings();
      if (s["EW_SCHEME"].Get<ew_scheme::code>() == 1 &&
          (Flavour(kf_u).Mass() == 0. || Flavour(kf_d).Mass() == 0. ||
           Flavour(kf_s).Mass() == 0.))
        msg_Error()<<METHOD<<"(): alpha(0) scheme with massless light quarks;"
                   <<" the Recola loop then depends on mu_IR through the"
                   <<" photon vacuum polarisation.\n";
    } }
  // Per-leg helicity lists, as in EvaluatePolarised.
  std::vector<std::vector<int> > hels(n);
  for (size_t l(0); l < n; ++l) {
    const ATOOLS::Flavour &fl(flavs[l]);
    if (fl.IsFermion())                      hels[l] = {-1, +1};
    else if (fl.IsVector() && fl.Mass()==0.) hels[l] = {-1, +1};
    else if (fl.IsVector())                  hels[l] = {-1, 0, +1};
    else if (fl.IsScalar())                  hels[l] = {0};
    else return false;
  }
  /*
    Colour: zero for colourless legs, incoming quarks and outgoing
    antiquarks; an outgoing quark or incoming antiquark points (1-based) to
    its partner. Only a single colour flow is supported: with two quark lines
    EW loops mix the flows and a per-helicity ratio needs a colour index too.
  */
  std::vector<int> col(n, 0);
  int nq(0), qsrc(-1), qsnk(-1);
  for (size_t l(0); l < n; ++l) {
    const ATOOLS::Flavour &fl(flavs[l]);
    if (fl.IsGluon()) return false;
    if (!fl.IsQuark()) continue;
    ++nq;
    const bool in(l < 2);
    // outgoing quark or incoming antiquark: colour source
    if ((!in && !fl.IsAnti()) || (in && fl.IsAnti())) qsrc = l;
    else qsnk = l;
  }
  if (nq != 0 && nq != 2) return false;
  if (nq == 2) {
    if (qsrc < 0 || qsnk < 0) return false;
    col[qsrc] = qsnk + 1;
  }
  size_t ncfg(1);
  for (size_t l(0); l < n; ++l) ncfg *= hels[l].size();
  if (ncfg > s_pol_maxcfg) return false;
  a0.reserve(ncfg); a1.reserve(ncfg); hel.reserve(ncfg);
  std::vector<int> h(n, 0);
  for (size_t c(0); c < ncfg; ++c) {
    size_t r(c);
    for (size_t l(0); l < n; ++l) {
      h[l] = hels[l][r % hels[l].size()]; r /= hels[l].size();
    }
    const Complex A0(get_amplitude_rcl(id, boqcd, "LO",  &col[0], &h[0]));
    const Complex A1(get_amplitude_rcl(id, voqcd, "NLO", &col[0], &h[0]));
    a0.push_back(A0); a1.push_back(A1); hel.push_back(h);
  }
  return true;
#endif
}

void Recola::Recola_Interface::SetAlphas(double alphas, double scale, int nflavour)
{
  set_alphas_rcl(alphas, scale, nflavour);
}

std::string    Recola::Recola_Interface::s_recolaprefix = std::string("");
bool           Recola::Recola_Interface::s_polarised     = false;
double         Recola::Recola_Interface::s_pol1          = 0.0;
double         Recola::Recola_Interface::s_pol2          = 0.0;
double         Recola::Recola_Interface::s_pvasym_lo     = 0.0;
double         Recola::Recola_Interface::s_pvasym_nlo    = 0.0;
bool           Recola::Recola_Interface::s_pvasym_valid  = false;
double         Recola::Recola_Interface::s_polwgt_lo     = 1.0;
double         Recola::Recola_Interface::s_polwgt_nlo    = 1.0;
size_t         Recola::Recola_Interface::s_pol_maxcfg    = 4096;

void Recola::Recola_Interface::EvaluatePolarised(int id, int boqcd, int voqcd,
                                                 const ATOOLS::Flavour_Vector &flavs,
                                                 bool with_nlo)
{
  s_pvasym_valid = false;
  s_pvasym_lo = s_pvasym_nlo = 0.0;
  s_polwgt_lo = s_polwgt_nlo = 1.0;
  if (!s_polarised) return;

  const size_t n(flavs.size());
  if (n < 3) return;

  /*
    Allowed helicities per leg, in Recola's convention
    (process_computation_rcl.f90):
      left-handed fermions/antifermions -> -1
      right-handed fermions/antifermions -> +1
      transverse vector bosons          -> -1, +1
      longitudinal vector bosons        ->  0
      scalar particles                  ->  0
    A plain +-1 scan is only correct when every leg is a fermion. For a general
    2->N a massive vector also has a longitudinal state and a scalar has only
    one, so the per-leg lists must come from the flavours or the helicity sum
    silently omits configurations and the denominator comes out wrong.
  */
  std::vector<std::vector<int> > hels(n);
  for (size_t l(0); l < n; ++l) {
    const ATOOLS::Flavour &fl(flavs[l]);
    if (fl.IsFermion())                      hels[l] = {-1, +1};
    else if (fl.IsVector() && fl.Mass()==0.) hels[l] = {-1, +1};
    else if (fl.IsVector())                  hels[l] = {-1, 0, +1};
    else if (fl.IsScalar())                  hels[l] = {0};
    else {
      msg_Error()<<METHOD<<"(): no helicity list for "<<fl
                 <<", refusing to build a polarised sum.\n";
      return;
    }
  }

  size_t ncfg(1);
  for (size_t l(0); l < n; ++l) ncfg *= hels[l].size();
  const size_t maxcfg(s_pol_maxcfg);
  if (ncfg > maxcfg) {
    msg_Error()<<METHOD<<"(): "<<ncfg<<" helicity configurations exceeds "
               <<"RECOLA_POL_MAX_CONFIGS="<<maxcfg<<"; no polarised sum. "
               <<"Raise the setting if this is really wanted.\n";
    return;
  }

  // Beam-2 helicity is defined about its own momentum, so the physical
  // longitudinal weight is (1+l1*P1)(1+l2*P2). Note this is NOT the form in
  // AMEGIC Helicity.C:85, which uses s[0] for both factors and a minus sign --
  // correct only when beam 2 is unpolarised, as it is for MOLLER.
  double den_lo(0.), num_lo(0.), den_nlo(0.), num_nlo(0.);
  double pol_lo(0.), pol_nlo(0.);
  std::vector<int> hel(n, 0), idx(n, 0);
  for (size_t c(0); c < ncfg; ++c) {
    size_t r(c);
    for (size_t l(0); l < n; ++l) { idx[l] = r % hels[l].size(); r /= hels[l].size(); }
    for (size_t l(0); l < n; ++l) hel[l] = hels[l][idx[l]];

    double a2lo(0.), a2nlo(0.);
    get_polarized_squared_amplitude_rcl(id, boqcd, "LO",  &hel[0], a2lo);
    if (with_nlo)
      get_polarized_squared_amplitude_rcl(id, voqcd, "NLO", &hel[0], a2nlo);

    const double l1(static_cast<double>(hel[0]));
    const double l2(static_cast<double>(hel[1]));
    const double w((1.+l1*s_pol1)*(1.+l2*s_pol2));
    den_lo  += a2lo;   num_lo  += l1*a2lo;   pol_lo  += w*a2lo;
    den_nlo += a2nlo;  num_nlo += l1*a2nlo;  pol_nlo += w*a2nlo;
  }

  if (den_lo != 0.) {
    s_pvasym_lo = num_lo/den_lo;
    s_polwgt_lo = pol_lo/den_lo;
    s_pvasym_valid = true;
  }
  // NLO asymmetry is the corrected numerator over the corrected denominator,
  // i.e. B+V in both -- not the virtual alone.
  if (den_lo+den_nlo != 0.) {
    s_pvasym_nlo = (num_lo+num_nlo)/(den_lo+den_nlo);
    s_polwgt_nlo = (pol_lo+pol_nlo)/(den_lo+den_nlo);
  }
  msg_Debugging()<<METHOD<<"(): "<<ncfg<<" configs, A_PV(LO)="<<s_pvasym_lo
                 <<" A_PV(NLO)="<<s_pvasym_nlo<<" polwgt(LO)="<<s_polwgt_lo
                 <<std::endl;
}

bool           Recola::Recola_Interface::s_ignore_model = false;
bool           Recola::Recola_Interface::s_exit_on_error= true;
double         Recola::Recola_Interface::s_light_fermion_threshold=0.1;
size_t         Recola::Recola_Interface::s_recolaProcIndex = 0;
bool           Recola::Recola_Interface::s_processesGenerated = false;
size_t         Recola::Recola_Interface::s_getPDF_default = 0;
size_t         Recola::Recola_Interface::s_default_flav = 6;
size_t         Recola::Recola_Interface::s_fixed_flav = 0;
double         Recola::Recola_Interface::s_default_alphaqcd = 0;
double         Recola::Recola_Interface::s_default_scale = 0;
std::vector<double> Recola::Recola_Interface::s_pdfmass(6);
bool           Recola::Recola_Interface::s_compute_poles = false;
size_t         Recola::Recola_Interface::s_vmode = 0;
int            Recola::Recola_Interface::s_ewscheme = 3;
int            Recola::Recola_Interface::s_amptype = 1;
bool           Recola::Recola_Interface::s_use_decay = 0;
bool           Recola::Recola_Interface::s_mass_reg = 0;
double         Recola::Recola_Interface::s_photon_mass = 0.1;

  
std::map<size_t,PHASIC::Process_Info> Recola::Recola_Interface::s_procmap;
std::map<size_t,ATOOLS::asscontrib::type> Recola::Recola_Interface::s_asscontribs;

std::map<size_t, bool> Recola::Recola_Interface::s_interference;
size_t Recola::Recola_Interface::s_doint = 1;

Recola::Recola_Interface::Recola_Interface() :
      ME_Generator_Base("Recola") {RegisterDefaults();}

Recola::Recola_Interface::~Recola_Interface() {}



std::string Recola::Recola_Interface::particle2Recola(const int p){
  if(p==1)  return "d";
  if(p==-1) return "d~";
  if(p==2)  return "u";
  if(p==-2) return "u~";
  if(p==3)  return "s";
  if(p==-3) return "s~";
  if(p==4)  return "c";
  if(p==-4) return "c~";
  if(p==5)  return "b";
  if(p==-5) return "b~";
  if(p==6)  return "t";
  if(p==-6) return "t~";

  if(p==11) return "e-";
  if(p==-11)return "e+";
  if(p==12) return "nu_e";
  if(p==-12)return "nu_e~";

  if(p==13) return "mu-";
  if(p==-13)return "mu+";
  if(p==14) return "nu_mu";
  if(p==-14)return "nu_mu~";

  if(p==15) return "tau-";
  if(p==-15)return "tau+";
  if(p==16) return "nu_tau";
  if(p==-16)return "nu_tau~";

  if(p==21) return "g";
  if(p==22) return "A";
  if(p==23) return "Z";
  if(p==24) return "W+";
  if(p==-24)return "W-";
  if(p==25) return "H";
  
  THROW(fatal_error, "Unknown particle id "+ToString(p));
}

std::string Recola::Recola_Interface::particle2Recola(const std::string p){
  if(p=="d")     return "d";
  if(p=="db")    return "d~";
  if(p=="u")     return "u";
  if(p=="ub")    return "u~";
  if(p=="s")     return "s";
  if(p=="sb")    return "s~";
  if(p=="c")     return "c";
  if(p=="cb")    return "c~";
  if(p=="b")     return "b";
  if(p=="bb")    return "b~";
  if(p=="t")     return "t";
  if(p=="tb")    return "t~";

  if(p=="e-")    return "e-";
  if(p=="e+")    return "e+";
  if(p=="ve")     return "nu_e";
  if(p=="veb")   return "nu_e~";

  if(p=="mu-")   return "mu-";
  if(p=="mu+")   return "mu+";
  if(p=="vmu")   return "nu_mu";
  if(p=="vmub")  return "nu_mu~";


  if(p=="tau-")  return "tau-";
  if(p=="tau+")  return "tau+";
  if(p=="vtau")  return "nu_tau";
  if(p=="vtaub") return "nu_tau~";

  if(p=="G")     return "g";
  if(p=="P")     return "A";
  if(p=="Z")     return "Z";
  if(p=="W+")    return "W+";
  if(p=="W-")    return "W-";
  if(p=="h0")    return "H";

  THROW(fatal_error, "Unknown particle id "+ToString(p));
}

std::string Recola::Recola_Interface::process2Recola(const Flavour_Vector& fl)
{
  std::string process = particle2Recola(fl[0].IDName())
    + " " + particle2Recola(fl[1].IDName()) + " -> ";
  for(size_t i=2; i<fl.size(); ++i)
    process += particle2Recola(fl[i].IDName())+" ";
  return process;
}


void Recola::Recola_Interface::RegisterDefaults() const
{
  Settings& s = Settings::GetMainSettings();
  s["RECOLA_VERBOSITY"].SetDefault(0);
  s["RECOLA_IGNORE_MODEL"].SetDefault(0);
  s["RECOLA_EXIT_ON_ERROR"].SetDefault(1);
  s["RECOLA_USE_I_IN_EWAPPROX"].SetDefault(false);
  s["RECOLA_GETPDF_DEFAULT"].SetDefault(0);
  s["RECOLA_IR_SCALE"].SetDefault(100);
  s["RECOLA_UV_SCALE"].SetDefault(100);
  s["RECOLA_LIGHT_FERMION_THRESHOLD"].SetDefault(1e-20);
  s["RECOLA_OUTPUT"].SetDefault("*");
  s["RECOLA_INTERFERENCE"].SetDefault(1);
  s["RECOLA_ONSHELLZW"].SetDefault(0);
  s["RECOLA_COMPUTE_POLES"].SetDefault(0);
  s["RECOLA_COLLIER_CACHE"].SetDefault(-1);
  s["RECOLA_COLLIER_MODE"].SetDefault(1);
  s["RECOLA_VMODE"].SetDefault(0);
  s["RECOLA_AMPTYPE"].SetDefault(1);
  s["RECOLA_PHOTON_MASS"].SetDefault(0.1);
  s["RECOLA_MASS_REG"].SetDefault(false);
  s["RECOLA_USE_DECAY"].SetDefault(false);
  // find RECOLA installation prefix with several overwrite options
  char *var=NULL;
  s_recolaprefix = rpa->gen.Variable("SHERPA_CPP_PATH")+"/Process/Recola";
  s_recolaprefix = string(((var=getenv("RECOLA_PREFIX"))==NULL ? s_recolaprefix : var));
  struct stat st;
  if(stat(s_recolaprefix.c_str(), &st) != 0)
      s_recolaprefix = RECOLA_PREFIX;
  s["RECOLA_PREFIX"].SetDefault(s_recolaprefix);
  s_recolaprefix = s["RECOLA_PREFIX"].Get<string>();
}



bool Recola::Recola_Interface::Initialize(MODEL::Model_Base *const model,
          BEAM::Beam_Spectra_Handler *const beam,
          PDF::ISR_Handler *const isr,
          YFS::YFS_Handler *const yfs)
{
  rpa->gen.AddCitation(
      1, "The Recola library is described in \\cite{Denner:2017wsf}.");
  msg_Info()<<"Initialising Recola generator from "<<s_recolaprefix<<endl;
  Settings& s = Settings::GetMainSettings();
  //This check could be added if a different model from the SM wants to be used
  s_ignore_model = s["RECOLA_IGNORE_MODEL"].Get<bool>();
  if (s_ignore_model) {
    msg_Info()<<METHOD<<"(): Recola will use the "
                      <<"Standard Model even if you set a "
                      <<"different model without warning."
                      <<std::endl;
  }

#ifdef USING__RECOLA2
  // Recola prints its banner on every MPI rank; only keep it on rank 0.
  if (mpi->Rank()!=0) set_print_recola_logo_rcl(0);
#endif

  // VERBOSITY
  int recolaVerbosity=s["RECOLA_VERBOSITY"].Get<int>();
  if(recolaVerbosity<0 || recolaVerbosity >2)
    THROW(fatal_error, "Invalid value for RECOLA_VERBOSITY");
  set_print_level_squared_amplitude_rcl(recolaVerbosity);
  set_print_level_amplitude_rcl(recolaVerbosity);
  set_print_level_correlations_rcl(recolaVerbosity);

  string recolaOutput = s["RECOLA_OUTPUT"].Get<std::string>();
  s_amptype           = s["RECOLA_AMPTYPE"].Get<int>();

  // Beam polarisation. Deliberately the SAME settings block AMEGIC reads
  // (AMEGIC++/Main/Pol_Info.C), so one card drives both and the two cannot
  // silently disagree about whether the beam is polarised.
  {
    Scoped_Settings pol{ s["POLARIZATIONS"] };
    s_pol1      = pol["BEAM_1"].SetDefault(0.).Get<double>();
    s_pol2      = pol["BEAM_2"].SetDefault(0.).Get<double>();
    if (std::abs(s_pol1) > 1 && std::abs(s_pol1) <= 100) s_pol1 /= 100;
    if (std::abs(s_pol2) > 1 && std::abs(s_pol2) <= 100) s_pol2 /= 100;
    s_polarised = pol["PV_ASYMMETRY"].SetDefault(false).Get<bool>();
    s_pol_maxcfg = s["RECOLA_POL_MAX_CONFIGS"].SetDefault(4096).Get<size_t>();
    if (s_polarised)
      msg_Info()<<"Recola: PV_ASYMMETRY on -- helicity-resolved squared "
                <<"amplitudes will be evaluated (beam pol "<<s_pol1<<", "
                <<s_pol2<<").\n";
  }
  set_output_file_rcl(recolaOutput.c_str());
  int recolaCollierMode = s["RECOLA_COLLIER_MODE"].Get<int>();
  if (recolaCollierMode<1 || recolaCollierMode>3)
    THROW(fatal_error, "Invalid value for RECOLA_COLLIER_MODE"
                       " (1=COLI, 2=DD, 3=COLI+DD check)");
#ifdef USING__RECOLA2
  set_reduction_mode_rcl(recolaCollierMode);
#endif
  s_vmode = s["RECOLA_VMODE"].Get<int>();
  msg_Tracking()<<METHOD<<"(): Set V-mode to "<<s_vmode<<endl;
  s_use_decay   = s["RECOLA_USE_DECAY"].Get<bool>();
  s_mass_reg    = s["RECOLA_MASS_REG"].Get<bool>();
  if (s_mass_reg) {
#ifdef USING__RECOLA2
    THROW(fatal_error, "RECOLA_MASS_REG cannot be honoured by Recola 2:"
                       " use_mass_reg_soft_rcl is a deprecated no-op, so the"
                       " run would be dimensionally regularised while claiming"
                       " otherwise. It remains available against Recola 1.");
#else
    s_photon_mass = s["RECOLA_PHOTON_MASS"].Get<double>();
    if (s_photon_mass != yfs->m_photonMass) {
      msg_Error()<<"Mismatch between YFS and Recola photon mass"
                 <<"\n mass in YFS = "<<yfs->m_photonMass
                 <<"\n mass in RECOLA = "<<s_photon_mass<<endl;
      THROW(fatal_error, "Mismatch in photon mass regulator");
    }
    set_dynamic_settings_rcl(1);
    use_mass_reg_soft_rcl(s_photon_mass);
#endif
  }
  if (yfs->Mode() != YFS::yfsmode::off && yfs->m_dim_reg == s_mass_reg)
    THROW(fatal_error, yfs->m_dim_reg
          ? std::string("YFS: Dim_Reg = 1 subtracts the loop's infrared piece"
                        " dimensionally, so the loop must not be mass"
                        " regularised. Drop RECOLA_MASS_REG.")
          : std::string("YFS: Dim_Reg = 0 subtracts the loop's infrared piece"
                        " with a photon mass, so the loop must be mass"
                        " regularised too. Set RECOLA_MASS_REG: 1 (Recola 1"
                        " only), or use YFS: Dim_Reg: 1."));
  
  if (s_vmode&2) THROW(fatal_error,"Inclusion of I operator not implemented.");

  // Compute poles
  int cp(0);
  s_compute_poles = s["RECOLA_COMPUTE_POLES"].Get<int>();
  if (s_compute_poles) {
    msg_Info()<<METHOD<<"(): Instructing Recola to compute poles."<<std::endl;
  }


  if(MODEL::s_model->Name() != "SM")
    THROW(not_implemented, "ONLY Standard Model so far supported in RECOLA");
  


  bool recolaOnShellZW = s["RECOLA_ONSHELLZW"].Get<bool>();
  // set particle masses/widths
  if(recolaOnShellZW != 0){
    set_onshell_mass_z_rcl(Flavour(kf_Z).Mass(),Flavour(kf_Z).Width());
    set_onshell_mass_w_rcl(Flavour(kf_Wplus).Mass(),Flavour(kf_Wplus).Width());
  }
  else{
    set_pole_mass_z_rcl(Flavour(kf_Z).Mass(),Flavour(kf_Z).Width());
    set_pole_mass_w_rcl(Flavour(kf_Wplus).Mass(),Flavour(kf_Wplus).Width());
  }
  set_pole_mass_h_rcl(Flavour(kf_h0).Mass(),Flavour(kf_h0).Width());
  set_pole_mass_electron_rcl(Flavour(kf_e).Mass());
  set_pole_mass_muon_rcl(Flavour(kf_mu).Mass(),Flavour(kf_mu).Width());
  set_pole_mass_tau_rcl(Flavour(kf_tau).Mass(),Flavour(kf_tau).Width());
  set_pole_mass_up_rcl(Flavour(kf_u).Mass());
  set_pole_mass_down_rcl(Flavour(kf_d).Mass());
  set_pole_mass_strange_rcl(Flavour(kf_s).Mass());
  set_pole_mass_charm_rcl(Flavour(kf_c).Mass(),Flavour(kf_c).Width());
  set_pole_mass_bottom_rcl(Flavour(kf_b).Mass(),Flavour(kf_b).Width());
  set_pole_mass_top_rcl(Flavour(kf_t).Mass(),Flavour(kf_t).Width());
  s_light_fermion_threshold = s["RECOLA_LIGHT_FERMION_THRESHOLD"].Get<double>();
  set_light_fermions_rcl(s_light_fermion_threshold);
  set_delta_ir_rcl(0.0,M_PI*M_PI/6.0); // adapts the conventions from COLLIER to Catani-Seymour
  
  auto pdfnf = -1;
  auto cmass = 0.0;
  auto bmass = 0.0;
  auto tmass = 0.0;
  bool hadronic_beam1 = beam->GetBeam(0)->Beam().IsHadron();
  bool hadronic_beam2 = beam->GetBeam(1)->Beam().IsHadron();
  // the strong-coupling and quark-mass inputs come from the PDF of a hadron
  // beam; in lepton-hadron collisions (DIS) that is the one hadron beam
  bool hadronic_beam = hadronic_beam1 || hadronic_beam2;
  PDF::PDF_Base *pdf=isr->PDF(hadronic_beam1 || !hadronic_beam2 ? 0 : 1);
  if (hadronic_beam && pdf==nullptr)
    THROW(fatal_error,"Recola interface: the hadron beam has no PDF.");

  if (hadronic_beam) {
    pdfnf=pdf->ASInfo().m_flavs.size();
    s_default_alphaqcd=pdf->ASInfo().m_asmz;
    s_default_scale=pdf->ASInfo().m_mz2;
    s_default_flav=pdfnf;
    if (pdfnf>10) pdfnf-=10;
    if (pdfnf==-1) pdfnf=6;
    cmass=pdf->ASInfo().m_flavs[3].m_mass;
    bmass=pdf->ASInfo().m_flavs[4].m_mass;
    tmass=pdf->ASInfo().m_flavs[5].m_mass;
    if(pdf->ASInfo().m_flavs.size()<6) tmass=Flavour(kf_t).Mass();
  } 
    else {
    pdfnf = MODEL::as->Nf(1.e20);
    s_default_alphaqcd=MODEL::as->AsMZ();
    s_default_scale=Flavour{kf_Z}.Mass();
    s_default_flav=pdfnf;
    const auto thresholds = MODEL::as->Thresholds(0.0, 1e20);
    tmass = sqrt(thresholds[thresholds.size() - 1]);
    bmass = sqrt(thresholds[thresholds.size() - 2]);
    cmass = sqrt(thresholds[thresholds.size() - 3]);
  }


  if (hadronic_beam) {
    for (int i=0; i<3; i++){
      if (i<pdfnf) s_pdfmass[i]=pdf->ASInfo().m_flavs[i].m_thres;
    }
  } 
  else {
    for (int i{0}; i < 3; ++i) s_pdfmass[i] = Flavour{i+1}.Mass(1);
  }

  s_pdfmass[3]=cmass;
  s_pdfmass[4]=bmass;
  s_pdfmass[5]=tmass;
  set_alphas_masses_rcl(cmass,bmass,tmass,
                        Flavour(kf_c).Width(),Flavour(kf_b).Width(),
                        Flavour(kf_t).Width()); 
  
  s_fixed_flav=Recola_Interface::GetDefaultFlav()+10;
  return true;
}



// This function is specific for LO or Born processes since they read 
// settings from External_ME_Args... 
int Recola::Recola_Interface::RegisterProcess(const External_ME_Args& args,
            const int& amptype)
{
  DEBUG_FUNC("");
  increaseProcIndex();
  msg_Debugging()<<"Recola_Interface::RegisterProcess called\n";
  int procIndex(getProcIndex());
  msg_Debugging()<<"ProcIndex = " <<procIndex <<"\n"; 
  msg_Debugging()<<"process string = "<<process2Recola(args.Flavours())<<"\n";
  
  string procstring(process2Recola(args.Flavours()));
  define_process_rcl(procIndex, procstring.c_str(), "LO");
  
  
  Settings& s = Settings::GetMainSettings();

  /* Set coupling orders */
  unselect_all_gs_powers_BornAmpl_rcl(procIndex);
  unselect_all_gs_powers_LoopAmpl_rcl(procIndex);
  if (amptype==12)
  {
    // set collier caching level
    int cc=s["RECOLA_COLLIER_CACHE"].Get<int>();
    if (cc>=0) split_collier_cache_rcl(procIndex,cc);
    select_gs_power_LoopAmpl_rcl(procIndex,args.m_orders[0]);
  }
  else
    select_gs_power_BornAmpl_rcl(procIndex,args.m_orders[0]);
  return procIndex;
}
    
size_t Recola::Recola_Interface::RegisterProcess(const Process_Info& pi,
        int amptype)
{
  DEBUG_FUNC("");
  std::string decayprocess;
    if(s_use_decay) {
      decayprocess = particle2Recola(pi.m_ii.m_ps[0].m_fl.IDName())
                    + " " + particle2Recola(pi.m_ii.m_ps[1].m_fl.IDName()) + " -> ";
      for(auto dec: pi.m_fi.m_ps ){
        if(dec.m_ps.size() != 0){
          decayprocess+= particle2Recola(dec.m_fl.IDName());
          decayprocess+="(";
          for (int i = 0; i < dec.m_ps.size(); ++i)
          {
            decayprocess+= particle2Recola(dec.m_ps[i].m_fl);
            if(i==0) decayprocess+=" ";
          }
          decayprocess+=")";
        }
        else{
          decayprocess+= particle2Recola(dec.m_fl.IDName())+" ";
        }
      }
    }
  increaseProcIndex();
  msg_Debugging()<<"Recola_Interface::RegisterProcess called\n";
  int procIndex(getProcIndex());
  msg_Debugging()<<"ProcIndex = " <<procIndex <<"\n"; 
  msg_Debugging()<<"process string = "<<process2Recola(pi)<<"\n";
  
  // set procIndex to map with flavours
  s_procmap[procIndex]=pi;
  if (pi.m_nlomode && amptype==12) {
    msg_Debugging() << "Recola cannot do looploop NLO!\n";
    return 0;
  }

  // define process in Recola, at this stage always 'NLO'
  if(s_use_decay) define_process_rcl(procIndex,decayprocess.c_str(),"NLO");
  else define_process_rcl(procIndex,process2Recola(pi).c_str(),"NLO");
  s_interference[procIndex]=false;
  Settings& s = Settings::GetMainSettings();
  
  s_doint=s["RECOLA_INTERFERENCE"].Get<int>();
  
  // set collier caching level
  int cc=s["RECOLA_COLLIER_CACHE"].Get<int>();
  if (cc>=0) split_collier_cache_rcl(procIndex,cc);

  // find out whether we need multiple orders or not
  s_asscontribs[procIndex]=pi.m_fi.m_asscontribs;
  
  // if we only need specific orders, set them
  if (s_asscontribs[procIndex]==asscontrib::none) {
    // unset all powers of the amplitude
    unselect_all_gs_powers_BornAmpl_rcl(procIndex);
    unselect_all_gs_powers_LoopAmpl_rcl(procIndex);
    
    int quarkcount(0), gluoncount(0);
    int tempQCD(pi.m_maxcpl[0]), tempEW(pi.m_maxcpl[1]);
    
    if(pi.m_fi.m_nlotype==nlo_type::loop || pi.m_fi.m_nlotype==nlo_type::rvirt){
      
      // Check whether for this process any interference 
      // diagram is present
      if (s_doint){
        Flavour_Vector inflavs(pi.m_ii.GetExternal());
        Flavour_Vector outflavs(pi.m_fi.GetExternal());
          for (int i=0; i<inflavs.size(); i++){
            if (inflavs[i].IsQuark()) quarkcount++;
            else if (inflavs[i].IsGluon()) gluoncount++;
          }

        for (int i=0; i<outflavs.size(); i++){
          if (outflavs[i].IsQuark()) quarkcount++;
          else if (outflavs[i].IsGluon()) gluoncount++;
        }
        tempQCD-=gluoncount;
        if ((pi.m_fi.m_nlocpl[1]==1) && (quarkcount>=4) && (pi.m_maxcpl[0]>=2)){
          s_interference[procIndex]=true;
        }
        if ((pi.m_fi.m_nlocpl[0]==1) && (quarkcount>=4) && (pi.m_maxcpl[1]>=2)){    
          s_interference[procIndex]=true;
          tempQCD-=1;
        }
        tempEW=quarkcount-2-tempQCD;
      }

      // If interference is present set orders properly
      if (s_interference[procIndex]){
        int maxBqcd, minBqcd;

        if ((tempQCD+2*pi.m_fi.m_nlocpl[0])>tempEW)
          maxBqcd=pi.m_maxcpl[0]+tempEW-pi.m_fi.m_nlocpl[0];
        else
          maxBqcd=pi.m_maxcpl[0]+tempQCD+pi.m_fi.m_nlocpl[0];
        if ((tempEW+2*pi.m_fi.m_nlocpl[1])>tempQCD)
          minBqcd=pi.m_maxcpl[0]-tempQCD-pi.m_fi.m_nlocpl[0];
        else
          minBqcd=pi.m_maxcpl[0]-tempEW-pi.m_fi.m_nlocpl[0]-2*pi.m_fi.m_nlocpl[1];

        while (quarkcount>=2 && maxBqcd>=minBqcd){
          select_gs_power_LoopAmpl_rcl(procIndex,2.*pi.m_maxcpl[0]-maxBqcd);
          select_gs_power_BornAmpl_rcl(procIndex,maxBqcd);
          quarkcount-=2;
          maxBqcd-=2;
        }
      }

      // If there is no interference set orders normally checking for 
      // EW or QCD NLO
      else{
        // now set the requested powers for the amplitude
        if (pi.m_fi.m_nlocpl[0]==1) {
          double borngspower=pi.m_maxcpl[0]-pi.m_fi.m_nlocpl[0];
          double loopgspower=pi.m_maxcpl[0]+pi.m_fi.m_nlocpl[0];
          
          msg_Debugging()<<"QCD Tree gs-power = "<<borngspower<<std::endl
                        <<"    Loop gs-power = "<<loopgspower<<std::endl;
          
          select_gs_power_BornAmpl_rcl(procIndex,borngspower);
          select_gs_power_LoopAmpl_rcl(procIndex,loopgspower);
        }
      
        else if (pi.m_fi.m_nlocpl[1]==1) {
          msg_Debugging()<<"EW Tree gs-power = "<<pi.m_maxcpl[0]<<std::endl
                          <<"   Loop gs-power = "<<pi.m_maxcpl[0]<<std::endl;
          select_gs_power_BornAmpl_rcl(procIndex,pi.m_maxcpl[0]);
          select_gs_power_LoopAmpl_rcl(procIndex,pi.m_maxcpl[0]);
        }
      }
    }
    else {
      msg_Debugging()<<"Born gs-power = "<<pi.m_maxcpl[0]<<std::endl;
      if(amptype==12)
        select_gs_power_LoopAmpl_rcl(procIndex,pi.m_maxcpl[0]);
      else
        select_gs_power_BornAmpl_rcl(procIndex,pi.m_maxcpl[0]);
    }
  }
  
  // If ass contributions are needed just initialize with every power
  else {
    msg_Debugging()<<"Initialise Tree and Loop with all gs-powers"<<std::endl;
  }
  msg_Debugging()<<"procIndex "<<procIndex<<" returned\n";
  return procIndex;
}


void Recola::Recola_Interface::GenerateProcesses(const double& alpha, const double& alphas,
                                          const double& muIR, const double& muUV,
                                          const double& muR2)
{
  DEBUG_FUNC("");
  Settings& s = Settings::GetMainSettings();
  ew_scheme::code ewscheme = s["EW_SCHEME"].Get<ew_scheme::code>();
  ew_scheme::code ewrenscheme = s["EW_REN_SCHEME"].Get<ew_scheme::code>();
  if (ewscheme!=ewrenscheme) THROW(fatal_error,"Inconsistent input scheme.");
  switch (ewscheme) {
    case 1:
      // use_alpha0_scheme_and_set_alpha_rcl(AlphaQED());
      use_alpha0_scheme_rcl(alpha);
      break;
    case 2:
      // use_alphaz_scheme_and_set_alpha_rcl(AlphaQED());
      use_alphaz_scheme_rcl(alpha);
      break;
    case 3:
      use_gfermi_scheme_and_set_alpha_rcl(alpha);
      break;
    default:
      msg_Error()<<"The EW scheme "<<ewscheme<<" is not available with the "
                  <<"Sherpa+Recola interface. Valid options are:\n"
                  <<"  1) alpha(0)\n"
                  <<"  2) alpha(M_Z)\n"
                  <<"  3) GFermi"<<std::endl;
      THROW(fatal_error,"Unknown EW_SCHEME setting.");
  }


  int nlight=0;
  set_mu_ir_rcl(muIR);
  set_mu_uv_rcl(muUV);
  size_t fflav(Recola_Interface::GetFixedFlav());
  double alpha_mat;
  int default_flavscheme(fflav);
  if (default_flavscheme==16) default_flavscheme=-1;
  if (fflav>0 && fflav<10) nlight=fflav;
  else {
    if (default_flavscheme>10)
      nlight=Recola_Interface::PDFnf(muR2,default_flavscheme-10);
    if (default_flavscheme==-1)
      nlight=-1;
    if (default_flavscheme==-2 || default_flavscheme==0) {
      if (Flavour(kf_c).Mass()!=0)
        nlight=3;
      else if (Flavour(kf_b).Mass()!=0)
        nlight=4;
      else if (Flavour(kf_t).Mass()!=0)
        nlight=5;
      else {
        msg_Out()<<"WARNING: 6 light flavours detected.\n";
        nlight=6;
      }
    }
  }
  if (nlight==0) {
    msg_Error()<<METHOD<<"(): Cannot determine number of flavours."<<std::endl;
  }
  if (nlight>6) {
    msg_Error()<<METHOD<<"(): Too many light flavours: "<<nlight
                        <<",  maximum is 6"<<std::endl;
  }
  double default_alphaQCD=Recola_Interface::GetDefaultAlphaQCD();
  double default_scale=Recola_Interface::GetDefaultScale();
  set_alphas_rcl(default_alphaQCD,sqrt(default_scale),nlight);
  msg_Debugging()<<"use \\alpha_s="<<alphas<<" at \\mu_R="<<sqrt(muR2)
                  <<std::endl;

  msg_Out()<<"Processes in Recola are being generated..." << endl;
  generate_processes_rcl();
  Recola_Interface::setProcGenerationTrue();
  msg_Out()<<"Process generation in Recola completed..." << endl;
}

void Recola::Recola_Interface::EvaluateLoop(int id, const Vec4D_Vector& momenta, double& bornres, 
                                    METOOLS::DivArrD& virt, std::vector<double> &asscontribs)
{
  vector<double> pp(4*momenta.size());

  const int NN = momenta.size();
  double fpp[NN][4];
  
  for (int i=0; i<NN; i++){
    for (int mu=0; mu<4; mu++){
    fpp[i][mu] = momenta[i][mu];
    }
  }

  double fA2[2]={0.0};
  
  bool momcheck(0);
  //    compute_process_rcl(id,fpp,NN,"NLO",fA2);
  compute_process_rcl(id,fpp,"NLO",fA2,momcheck); // Change discussed in meeting. Mathieu 12/04/2017
  
  PHASIC::Process_Info pi(s_procmap[id]);
  
  /*
  if (s_interference[id]){
    get_squared_amplitude_rcl(id,pi.m_maxcpl[0]-pi.m_fi.m_nlocpl[0],"LO",fA2[0]);
    get_squared_amplitude_rcl(id,pi.m_maxcpl[0],"NLO",fA2[1]);
  }
  */

  double boqcd = pi.m_maxcpl[0]-pi.m_fi.m_nlocpl[0];
  double voqcd = pi.m_maxcpl[0];


  msg_Debugging()<<"Getting Born ..."<<std::endl;
  get_squared_amplitude_rcl(id,boqcd,"LO",fA2[0]);
  msg_Debugging()<<"... B="<<fA2[0]<<std::endl;
  msg_Debugging()<<"Getting V ..."<<std::endl;
  get_squared_amplitude_rcl(id,voqcd,"NLO",fA2[1]);
  msg_Debugging()<<"... V="<<fA2[1]<<std::endl;
  bornres = fA2[0];
  virt.Finite()=fA2[1];

  // Helicity-resolved asymmetry from the same computed process. Costs 2^nlegs
  // extra getter calls and no extra amplitude evaluation, since
  // compute_process_rcl above has already done the work.
  if (s_polarised) EvaluatePolarised(id, boqcd, voqcd, pi.ExtractFlavours());


  if (s_asscontribs[id]) {
    if (s_asscontribs[id]&asscontrib::EW) {
      if (!(asscontribs.size()>0)) THROW(fatal_error,"Inconsistent state.");
      msg_Debugging()<<"Getting V_EW ..."<<std::endl;
      get_squared_amplitude_rcl(id,boqcd,"NLO",asscontribs[0]);
      msg_Debugging()<<"... V_EW="<<asscontribs[0]<<std::endl;
    }
    if (s_asscontribs[id]&asscontrib::LO1) {
      if (!(asscontribs.size()>1)) THROW(fatal_error,"Inconsistent state.");
      msg_Debugging()<<"Getting BsubLO1 ..."<<std::endl;
      if (boqcd>=1) get_squared_amplitude_rcl(id,boqcd-1,"LO",asscontribs[1]);
      msg_Debugging()<<"... BsubLO1="<<asscontribs[1]<<std::endl;
    }
    if (s_asscontribs[id]&asscontrib::LO2) {
      if (!(asscontribs.size()>2)) THROW(fatal_error,"Inconsistent state.");
      msg_Debugging()<<"Getting BsubLO2 ..."<<std::endl;
      if (boqcd>=2) get_squared_amplitude_rcl(id,boqcd-2,"LO",asscontribs[2]);
      msg_Debugging()<<"... BsubLO2="<<asscontribs[2]<<std::endl;
    }
    if (s_asscontribs[id]&asscontrib::LO3) {
      if (!(asscontribs.size()>3)) THROW(fatal_error,"Inconsistent state.");
      msg_Debugging()<<"Getting BsubLO3 ..."<<std::endl;
      if (boqcd>=3) get_squared_amplitude_rcl(id,boqcd-3,"LO",asscontribs[3]);
      msg_Debugging()<<"... BsubLO3="<<asscontribs[3]<<std::endl;
    }
  }

  if (s_compute_poles) {
    double fE12[2]={0.};
      double fE22[2]={0.};
    // compute 1/eps^2
    set_delta_ir_rcl(0.,100.+M_PI*M_PI/6.);
    compute_process_rcl(id,fpp,"NLO",fE22);
    msg_Info()<<"B = "<<fE22[0]<<" <==> "<<fA2[0]<<std::endl;
    // compute 1/eps
    set_delta_uv_rcl(100.);
    compute_process_rcl(id,fpp,"NLO",fE12);
    msg_Info()<<"B = "<<fE12[0]<<" <==> "<<fA2[0]<<std::endl;
    // reset
    set_delta_ir_rcl(0.,M_PI*M_PI/6.);
    set_delta_uv_rcl(0.);
  }
}

void Recola::Recola_Interface::EvaluateBorn(int id, const Vec4D_Vector& momenta, double& bornres, int amptype)
{
  const int NN = momenta.size();
  double fpp[NN][4];
  
  for (int i=0; i<NN; i++){
    for (int mu=0; mu<4; mu++){
      fpp[i][mu] = momenta[i][mu];
    }
  }
  double fA2[2]={0.0};
  
  bool momcheck(0);
  int procIndex(id);
  PHASIC::Process_Info pi(s_procmap[id]);
  
  /*if (s_interference[procIndex]){
    get_squared_amplitude_rcl(id,pi.m_maxcpl[0],"LO",fA2[0]);
    }*/
  const int boqcd(pi.m_maxcpl[0]-pi.m_fi.m_nlocpl[0]);
  const int voqcd(pi.m_maxcpl[0]);
  if(amptype==12)
  {
    compute_process_rcl(id,fpp,"NLO",fA2,momcheck);
    bornres = fA2[1];
    if (s_polarised) EvaluatePolarised(id,boqcd,voqcd,pi.ExtractFlavours(),true);
  }
  else if (amptype==1)
  {
    compute_process_rcl(id,fpp,"LO",fA2,momcheck);
    bornres = fA2[0];
    // Only 'LO' has been computed, so no NLO polarised amplitudes exist.
    if (s_polarised) EvaluatePolarised(id,boqcd,voqcd,pi.ExtractFlavours(),false);
  } 
}

size_t Recola::Recola_Interface::PDFnf(double scale, size_t maxn){
  size_t nf(0);
  double sqrtscale(sqrt(scale));
  for (size_t i(0);i<=maxn;++i) {
    nf=i;
    if (sqrtscale<s_pdfmass[i]) break;
  }
  return nf;
}

int Recola::Recola_Interface::PerformTests()
{
  return 1;
}

void Recola::Recola_Interface::PrepareTerminate()
{
  
}


DECLARE_GETTER(Recola::Recola_Interface,"Recola",PHASIC::ME_Generator_Base,PHASIC::ME_Generator_Key);

ME_Generator_Base *ATOOLS::Getter<PHASIC::ME_Generator_Base,PHASIC::ME_Generator_Key,
                                  Recola::Recola_Interface>::
operator()(const PHASIC::ME_Generator_Key &key) const
{
  return new Recola::Recola_Interface();
}

void ATOOLS::Getter<PHASIC::ME_Generator_Base,PHASIC::ME_Generator_Key,Recola::Recola_Interface>::
PrintInfo(std::ostream &str,const std::size_t width) const
{
  str<<"Interface to the Recola loop ME generator";
}
