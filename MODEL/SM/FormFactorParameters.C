#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Org/Settings.H"
#include "MODEL/SM/FormFactorParameters.H"
#include <iomanip>
#include <sstream>

using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

namespace METOOLS {

  const int s_ffwidth = 80;

  // ------------------------------------------------------------------
  // ResonanceParameters implementation
  // ------------------------------------------------------------------
  ResonanceParameters::ResonanceParameters(const string& block,
                                           const string& tag, double m,
                                           double Gamma, double c, double phi,
                                           ResonanceType type, kf_code flav)
      : m_block(block), m_sub(""), m_tag(tag), m_m0(m), m_G0(Gamma), m_c0(c),
        m_phi0(phi), m_m(m), m_G(Gamma), m_c(c), m_phi(phi), m_type(type),
        m_flav(flav), m_shown(false)
  {
  }

  ResonanceParameters::ResonanceParameters(const string& block,
                                           const string& sub, const string& tag,
                                           double m, double Gamma, double c,
                                           double phi, ResonanceType type,
                                           kf_code flav)
      : m_block(block), m_sub(sub), m_tag(tag), m_m0(m), m_G0(Gamma), m_c0(c),
        m_phi0(phi), m_m(m), m_G(Gamma), m_c(c), m_phi(phi), m_type(type),
        m_flav(flav), m_shown(false)
  {
  }

  void ResonanceParameters::Read()
  {
    Settings& main = Settings::GetMainSettings();
    Scoped_Settings s =
        m_sub.empty() ? main[m_block][m_tag] : main[m_block][m_sub][m_tag];
    m_m = s["Mass"].SetDefault(m_m0).Get<double>();
    m_G = s["Width"].SetDefault(m_G0).Get<double>();
    m_c = s["Amplitude"].SetDefault(m_c0).Get<double>();
    m_phi = s["Phase"].SetDefault(m_phi0).Get<double>();
    if (m_shown) return;
    m_shown = true;
    PrintLine();
  }

  void ResonanceParameters::PrintLine() const
  {
    ostringstream line;
    line << setw(16) << m_tag << setw(14) << m_m << setw(14) << m_G << setw(16)
         << m_c << setw(14) << m_phi;
    msg_Out() << Frame_Line(line.str(), s_ffwidth);
  }

  // ------------------------------------------------------------------
  // ParameterRegistry
  // ------------------------------------------------------------------
  ParameterRegistry& ParameterRegistry::Instance()
  {
    static ParameterRegistry inst;
    return inst;
  }

  
void ParameterRegistry::Add(const std::string& sector,
                            ResonanceParameters* params)
{
  if (params != nullptr)
    m_data[sector].push_back(params);
}

const std::vector<ResonanceParameters*>&
ParameterRegistry::Get(const std::string& sector) const
{
  static const std::vector<ResonanceParameters*> empty;

  auto it = m_data.find(sector);

  if (it == m_data.end())
    return empty;

  return it->second;
}

#define DEFINE_PARAM(name, block, sub, tag, m, G, c, phi, type, flav) \
    static ResonanceParameters s_##name(block, sub, tag, m, G, c, phi, type, flav)
  // ---------- Pion form factor ----------
// our own Gounaris-Sakurai tune to e+e- -> pi+ pi- data
// (doc/examples/Soft_QCD/LowEnergy/tune_pion)
DEFINE_PARAM(rho,        "PION_FORM_FACTOR", "",               "rho(770)",   0.77456, 0.14832, 1.0,     0.0,     ResonanceType::GounarisSakurai, kf_rho_770);
DEFINE_PARAM(rho1450,    "PION_FORM_FACTOR", "",               "rho(1450)",  1.4859,  0.37360, 0.14104, 3.7797,  ResonanceType::GounarisSakurai, kf_rho_1450);
DEFINE_PARAM(rho1700,    "PION_FORM_FACTOR", "",               "rho(1700)",  1.8668,  0.30334, 0.0614,  1.429,   ResonanceType::GounarisSakurai, kf_rho_1700);
DEFINE_PARAM(rho2150,    "PION_FORM_FACTOR", "",               "rho(2150)",  2.2645,  0.11327, 0.0047,  0.921,   ResonanceType::GounarisSakurai, kf_rho_2150);
DEFINE_PARAM(omega782,   "PION_FORM_FACTOR", "",               "omega(782)", 0.78248, 0.00855, 0.00158, 0.075,   ResonanceType::FixedBreitWigner, kf_omega_782);
DEFINE_PARAM(phi1020,    "PION_FORM_FACTOR", "",               "phi(1020)",  1.01947, 0.00425, 0.00045, 2.888,   ResonanceType::FixedBreitWigner, kf_phi_1020);

// ---------- Kaon form factors ----------
// F_K+ and F_K0 of the joint fit to e+e- -> K+K- and K_S K_L, in the structure
// of arXiv:hep-ph/0409080:
//   F_K+ = 1/2 sum_rho c BW + 1/6 sum_omega c BW + 1/3 sum_phi c BW,
//   F_K0 = -1/2 sum_rho c BW + 1/6 sum_omega c BW + 1/3 sum_phi c' BW,
// c' = eta_phi c for the phi(1020) (isospin breaking), c' = c otherwise. The
// rho and phi states have the P-wave running width (thresholds 4 m_pi^2 and
// 4 m_K^2 of the channel's kaon), the omega states a constant one. The
// rho(770) and omega(782) couplings are not parameters: F_K+(0) = 1 and
// F_K0(0) = 0 fix them with every line shape at s = 0, where the constant
// omega widths leave BW(0) = 1/(1 - i Gamma/M) (FFVMD::ConstructKaonFormFactor).
// Values: our fit to the K+K- and K_S K_L data up to 3 GeV, complex couplings,
// rho(770), omega(782) and rho(1700) masses and widths PDG, the other states'
// masses and widths fitted with Gaussian constraints to PDG for the
// established states below 2 GeV and free for the three near 2.2 GeV.
// sub = "" so that a run card overrides as KAON_FORM_FACTOR: {phi(1020): {...}}.
DEFINE_PARAM(K_rho,       "KAON_FORM_FACTOR", "", "rho(770)",    0.77526,  0.1491,   1.000000, 0.000000,  ResonanceType::RunningWidth,    kf_rho_770);
DEFINE_PARAM(K_rho1450,   "KAON_FORM_FACTOR", "", "rho(1450)",   1.47190,  0.43810,  0.144468, 2.048389,  ResonanceType::RunningWidth,    kf_rho_1450);
DEFINE_PARAM(K_rho1700,   "KAON_FORM_FACTOR", "", "rho(1700)",   1.72000,  0.25000,  0.020177, 0.230331,  ResonanceType::RunningWidth,    kf_rho_1700);
DEFINE_PARAM(K_rho2150,   "KAON_FORM_FACTOR", "", "rho(2150)",   2.18781,  0.09835,  0.016249, -1.114574, ResonanceType::RunningWidth,    kf_rho_2150);
DEFINE_PARAM(K_omega,     "KAON_FORM_FACTOR", "", "omega(782)",  0.78266,  0.00868,  1.000000, 0.000000,  ResonanceType::FixedBreitWigner, kf_omega_782);
DEFINE_PARAM(K_omega1420, "KAON_FORM_FACTOR", "", "omega(1420)", 1.45239,  0.56575,  0.563650, 2.237869,  ResonanceType::FixedBreitWigner, kf_omega_1420);
DEFINE_PARAM(K_omega1650, "KAON_FORM_FACTOR", "", "omega(1650)", 1.79333,  0.31590,  0.513817, -0.757925, ResonanceType::FixedBreitWigner, kf_omega_1600);
DEFINE_PARAM(K_omega2205, "KAON_FORM_FACTOR", "", "omega(2205)", 2.31521,  0.10349,  0.016584, 2.612837,  ResonanceType::FixedBreitWigner, kf_none);
DEFINE_PARAM(K_phi,       "KAON_FORM_FACTOR", "", "phi(1020)",   1.01924590, 0.00421650, 0.975636, 0.000000,  ResonanceType::RunningWidth,    kf_phi_1020);
DEFINE_PARAM(K_phi1680,   "KAON_FORM_FACTOR", "", "phi(1680)",   1.65032,  0.25614,  0.278627, 1.842691,  ResonanceType::RunningWidth,    kf_phi_1680);
DEFINE_PARAM(K_phi2170,   "KAON_FORM_FACTOR", "", "phi(2170)",   2.17175,  0.10977,  0.053584, -1.534150, ResonanceType::RunningWidth,    kf_none);
static double s_K_eta_phi(1.019149);

// ---------- Three-pion form factor ----------
// sub="" (not the resonance name) - a non-empty sub requires a doubly-nested
// YAML block (THREE_PION_FORM_FACTOR: <sub>: <tag>: {...}), which none of
// this project's example cards write, so a non-empty sub here silently
// discards every card-level override (the same holds for KAON_FORM_FACTOR).
DEFINE_PARAM(v_omega782,  "THREE_PION_FORM_FACTOR", "", "omega(782)", 0.78266,  0.00868, 1.0,    0.0,   ResonanceType::FixedBreitWigner, kf_omega_782);
DEFINE_PARAM(v_phi1020,   "THREE_PION_FORM_FACTOR", "", "phi(1020)",  1.019461, 0.004249,0.042,  M_PI,  ResonanceType::FixedBreitWigner, kf_phi_1020);
DEFINE_PARAM(v_jpsi,      "THREE_PION_FORM_FACTOR", "", "J/psi",      3.0969,   0.0000926,0.001, 0.0,   ResonanceType::FixedBreitWigner, kf_J_psi_1S);
// The two higher isoscalars of hep-ph/0512180 Eq. (10), which carry the
// structure between roughly 1.1 and 2 GeV - without them the three-pion form
// factor has nothing above the phi until the J/psi.
//
// Masses and widths are that paper's Table 1. Its omega(1375) and omega(1631)
// are PDG's omega(1420) and omega(1650), whose kf codes are kf_omega_1420 and
// kf_omega_1600 (30223 - registered in Hadron_Init.C under the name
// "omega(1650)"; the symbol is the older omega(1600) spelling). The kaon
// sector's own omega(1650) line above uses the same kf_omega_1600 - an
// earlier version reached for a kf_omega_1650 that does not exist, which is
// commented-out dead code declaring KaonFF::Omega1650() with no definition;
// KaonFF::ReadAll() called it anyway, an undefined-symbol call that only
// failed at runtime (segfault) since this builds as a dynamically loaded
// plugin, not at link time.
//
// The flavour is only a label here: these are built as
// FixedBreitWigner(NULL, m, Gamma), so the mass and width come from this table
// and not from the particle entry, which differs slightly (1.670/0.31 there
// against this fit's 1.631/0.245) and must not be substituted - the amplitudes
// only mean anything with the masses they were fitted against.
//
// The amplitudes are ITS coefficients C and D divided by its A, because Eq.
// (10) normalises to an absolute A = 18.20 whereas this block is relative to
// omega(782) = 1:
//     C/A = -0.77/18.20 = -0.0423     D/A = -1.12/18.20 = -0.0615
// and, following phi(1020) above, a negative coefficient is written as a
// positive amplitude with phase pi.
//
// Sanity check on the convention: the same reduction applied to that paper's
// B gives B/A = -0.87/18.20 = -0.0478 for phi(1020), against the 0.042 tuned
// here - so the two normalisations do line up.
DEFINE_PARAM(v_omega1375, "THREE_PION_FORM_FACTOR", "","omega(1375)",1.3750,   0.2500,  0.042308, M_PI, ResonanceType::FixedBreitWigner, kf_omega_1420);
DEFINE_PARAM(v_omega1631, "THREE_PION_FORM_FACTOR", "","omega(1631)",1.6310,   0.2450,  0.061538, M_PI, ResonanceType::FixedBreitWigner, kf_omega_1600);

DEFINE_PARAM(v_phi1020_rhoE,   "THREE_PION_FORM_FACTOR", "", "phi(1020)-rho(1450)",  1.019461, 0.004249, 0.039560, M_PI, ResonanceType::FixedBreitWigner, kf_phi_1020);
DEFINE_PARAM(v_omega1631_rhoF, "THREE_PION_FORM_FACTOR", "", "omega(1631)-rho(1700)",1.6310,   0.2450,   0.032418, M_PI, ResonanceType::FixedBreitWigner, kf_omega_1600);

// ---------- Two-photon transition ----------
// pi0 and eta: fits to the e+e- -> pi0 gamma and eta gamma cross sections of
// SND and CMD-2 between 0.6 and 2 GeV, with the propagators of
// VMDTransitionPoles (Meson_FormFactors.C): the omega and phi weights, masses
// and widths and the rho(1450), omega(1420), phi(1680) weights free, the rho
// fixed to PDG; rho(1700) and omega(1650) are not used (weight 0).  Above about
// 1.1 GeV (pi0) and 1.55 GeV (eta) the data leave the excited weights
// ambiguous: other minima of nearly the same chi2 give cross sections that
// differ by factors there.
// pi0
DEFINE_PARAM(T_pi0_rho,   "TWO_PHOTON_FORM_FACTOR", "pi0",        "rho(770)",   0.77526,  0.1474,  1.0,     0.0,     ResonanceType::FixedBreitWigner, kf_rho_770);
DEFINE_PARAM(T_pi0_omega, "TWO_PHOTON_FORM_FACTOR", "pi0",        "omega(782)", 0.78245739, 0.00862403, 1.0206291, 0.19176414,  ResonanceType::FixedBreitWigner, kf_omega_782);
DEFINE_PARAM(T_pi0_phi,   "TWO_PHOTON_FORM_FACTOR", "pi0",        "phi(1020)",  1.01900278, 0.00401069, 0.066399865, 2.7703289, ResonanceType::FixedBreitWigner, kf_phi_1020);
DEFINE_PARAM(T_pi0_rho1450,  "TWO_PHOTON_FORM_FACTOR", "pi0", "rho(1450)",   1.46500000, 0.40000000, 0.5, -0.13276912, ResonanceType::FixedBreitWigner, kf_rho_1450);
DEFINE_PARAM(T_pi0_rho1700,  "TWO_PHOTON_FORM_FACTOR", "pi0", "rho(1700)",   1.720, 0.250, 0.0, 0.0, ResonanceType::FixedBreitWigner, kf_rho_1700);
DEFINE_PARAM(T_pi0_omega1420,"TWO_PHOTON_FORM_FACTOR", "pi0", "omega(1420)", 1.41000000, 0.29000000, 0.46510079, 2.8208107, ResonanceType::FixedBreitWigner, kf_omega_1420);
DEFINE_PARAM(T_pi0_omega1650,"TWO_PHOTON_FORM_FACTOR", "pi0", "omega(1650)", 1.670, 0.315, 0.0, 0.0, ResonanceType::FixedBreitWigner, kf_omega_1600);
DEFINE_PARAM(T_pi0_phi1680,  "TWO_PHOTON_FORM_FACTOR", "pi0", "phi(1680)",   1.68000000, 0.15000000, 0.032726299, 2.0628079, ResonanceType::FixedBreitWigner, kf_phi_1680);
// eta (the fit started from omega and phi weights fixed by their pole residues,
// the PDG 2024 B(V -> e+e-) B(V -> eta gamma), with the quark-model signs
// (rho, omega, phi) = (+, +, -) of arXiv:1711.00820)
DEFINE_PARAM(T_eta_rho,   "TWO_PHOTON_FORM_FACTOR", "eta",        "rho(770)",   0.77526,  0.1474,  1.0,     0.0,     ResonanceType::FixedBreitWigner, kf_rho_770);
DEFINE_PARAM(T_eta_omega, "TWO_PHOTON_FORM_FACTOR", "eta",        "omega(782)", 0.78202573, 0.00948533, 0.10157318, 0.17639913,     ResonanceType::FixedBreitWigner, kf_omega_782);
DEFINE_PARAM(T_eta_phi,   "TWO_PHOTON_FORM_FACTOR", "eta",        "phi(1020)",  1.01890691, 0.00413135, 0.17258195, -2.6107153,    ResonanceType::FixedBreitWigner, kf_phi_1020);
DEFINE_PARAM(T_eta_rho1450,  "TWO_PHOTON_FORM_FACTOR", "eta", "rho(1450)",   1.46500000, 0.40000000, 0.24326396, 1.2972568, ResonanceType::FixedBreitWigner, kf_rho_1450);
DEFINE_PARAM(T_eta_rho1700,  "TWO_PHOTON_FORM_FACTOR", "eta", "rho(1700)",   1.720, 0.250, 0.0, 0.0, ResonanceType::FixedBreitWigner, kf_rho_1700);
DEFINE_PARAM(T_eta_omega1420,"TWO_PHOTON_FORM_FACTOR", "eta", "omega(1420)", 1.41000000, 0.29000000, 0.36805633, -1.8544679, ResonanceType::FixedBreitWigner, kf_omega_1420);
DEFINE_PARAM(T_eta_omega1650,"TWO_PHOTON_FORM_FACTOR", "eta", "omega(1650)", 1.670, 0.315, 0.0, 0.0, ResonanceType::FixedBreitWigner, kf_omega_1600);
DEFINE_PARAM(T_eta_phi1680,  "TWO_PHOTON_FORM_FACTOR", "eta", "phi(1680)",   1.68000000, 0.15000000, 0.033044598, 3.1332608, ResonanceType::FixedBreitWigner, kf_phi_1680);
// eta': not fitted, PDG masses and widths and equal weights
DEFINE_PARAM(T_etap_rho,  "TWO_PHOTON_FORM_FACTOR", "eta'",       "rho(770)",   0.77526,  0.1474,  1.0,     0.0,     ResonanceType::FixedBreitWigner, kf_rho_770);
DEFINE_PARAM(T_etap_omega,"TWO_PHOTON_FORM_FACTOR", "eta'",       "omega(782)", 0.78266,  0.00868, 1.0,     0.0,     ResonanceType::FixedBreitWigner, kf_omega_782);
DEFINE_PARAM(T_etap_phi,  "TWO_PHOTON_FORM_FACTOR", "eta'",       "phi(1020)",  1.019461, 0.004249,1.0,     0.0,     ResonanceType::FixedBreitWigner, kf_phi_1020);

// ---------- Baryon form factor ----------
DEFINE_PARAM(N1440,    "BARYON_FORM_FACTOR", "N(1440)",      "N(1440)",   1.44,  0.35, 1.0, 0.0, ResonanceType::FixedBreitWigner, kf_none);
DEFINE_PARAM(N1520,    "BARYON_FORM_FACTOR", "N(1520)",      "N(1520)",   1.52,  0.12, 1.0, 0.0, ResonanceType::FixedBreitWigner, kf_none);
DEFINE_PARAM(N1535,    "BARYON_FORM_FACTOR", "N(1535)",      "N(1535)",   1.535, 0.15, 1.0, 0.0, ResonanceType::FixedBreitWigner, kf_none);
DEFINE_PARAM(Delta1232,"BARYON_FORM_FACTOR", "Δ(1232)",      "Δ(1232)",   1.232, 0.118,1.0, 0.0, ResonanceType::FixedBreitWigner, kf_none);
DEFINE_PARAM(Delta1600,"BARYON_FORM_FACTOR", "Δ(1600)",      "Δ(1600)",   1.60,  0.35, 1.0, 0.0, ResonanceType::FixedBreitWigner, kf_none);
// ------------------------------------------------------------------
// Sector accessor implementations
// ------------------------------------------------------------------
#define DEFINE_SECTOR_ACCESSORS(Sector, prefix)                                \
  namespace Sector {                                                           \
    ResonanceParameters& prefix##Rho() { return s_##prefix##rho; }             \
    ResonanceParameters& prefix##Rho1450() { return s_##prefix##rho1450; }     \
    ResonanceParameters& prefix##Rho1700() { return s_##prefix##rho1700; }     \
    ResonanceParameters& prefix##Rho2150() { return s_##prefix##rho2150; }     \
    ResonanceParameters& prefix##Omega782() { return s_##prefix##omega782; }   \
    ResonanceParameters& prefix##Phi1020() { return s_##prefix##phi1020; }     \
    void ReadAll()                                                             \
    {                                                                          \
      prefix##Rho().Read();                                                    \
      prefix##Rho1450().Read();                                                \
      prefix##Rho1700().Read();                                                \
      prefix##Rho2150().Read();                                                \
      prefix##Omega782().Read();                                               \
      prefix##Phi1020().Read();                                                \
    }                                                                          \
  }

  // Pion sector (already has specific names)
  namespace PionFF {
    ResonanceParameters& Rho() { return s_rho; }
    ResonanceParameters& Rho1450() { return s_rho1450; }
    ResonanceParameters& Rho1700() { return s_rho1700; }
    ResonanceParameters& Rho2150() { return s_rho2150; }
    ResonanceParameters& Omega782() { return s_omega782; }
    ResonanceParameters& Phi1020() { return s_phi1020; }
    void ReadAll()
    {
      Rho().Read();
      Rho1450().Read();
      Rho1700().Read();
      Rho2150().Read();
      Omega782().Read();
      Phi1020().Read();
    }
  } // namespace PionFF

  // Kaon sector
  namespace KaonFF {
    ResonanceParameters& Rho() { return s_K_rho; }
    ResonanceParameters& Rho1450() { return s_K_rho1450; }
    ResonanceParameters& Rho1700() { return s_K_rho1700; }
    ResonanceParameters& Rho2150() { return s_K_rho2150; }
    ResonanceParameters& Omega() { return s_K_omega; }
    ResonanceParameters& Omega1420() { return s_K_omega1420; }
    ResonanceParameters& Omega1650() { return s_K_omega1650; }
    ResonanceParameters& Omega2205() { return s_K_omega2205; }
    ResonanceParameters& Phi() { return s_K_phi; }
    ResonanceParameters& Phi1680() { return s_K_phi1680; }
    ResonanceParameters& Phi2170() { return s_K_phi2170; }
    double EtaPhi() { return s_K_eta_phi; }
    void ReadAll()
    {
      // the rho(770) and omega(782) couplings follow from F_K+(0) = 1 and
      // F_K0(0) = 0, so they cannot be set
      Settings& main = Settings::GetMainSettings();
      for (const char* tag : {"rho(770)", "omega(782)"})
        if (main["KAON_FORM_FACTOR"][tag]["Amplitude"].IsSetExplicitly() ||
            main["KAON_FORM_FACTOR"][tag]["Phase"].IsSetExplicitly())
          THROW(fatal_error, std::string("KAON_FORM_FACTOR: the ") + tag +
                " coupling is fixed by F_K+(0) = 1 and F_K0(0) = 0.");
      s_K_eta_phi =
          main["KAON_FORM_FACTOR"]["eta_phi"].SetDefault(s_K_eta_phi).Get<double>();
      Rho().Read();
      Rho1450().Read();
      Rho1700().Read();
      Rho2150().Read();
      Omega().Read();
      Omega1420().Read();
      Omega1650().Read();
      Omega2205().Read();
      Phi().Read();
      Phi1680().Read();
      Phi2170().Read();
    }
  } // namespace KaonFF

  // Three-pion sector
  namespace ThreePionFF {
    ResonanceParameters& Omega782() { return s_v_omega782; }
    ResonanceParameters& Phi1020() { return s_v_phi1020; }
    ResonanceParameters& Jpsi() { return s_v_jpsi; }
    ResonanceParameters& Omega1375() { return s_v_omega1375; }
    ResonanceParameters& Omega1631() { return s_v_omega1631; }
    ResonanceParameters& Phi1020RhoE() { return s_v_phi1020_rhoE; }
    ResonanceParameters& Omega1631RhoF() { return s_v_omega1631_rhoF; }
    void ReadAll()
    {
      Omega782().Read();
      Phi1020().Read();
      Jpsi().Read();
      Omega1375().Read();
      Omega1631().Read();
      Phi1020RhoE().Read();
      Omega1631RhoF().Read();
    }
  } // namespace ThreePionFF

  // Two-photon sector
  namespace TwoPhotonFF {
    // pi0
    ResonanceParameters& Pi0Rho() { return s_T_pi0_rho; }
    ResonanceParameters& Pi0Omega() { return s_T_pi0_omega; }
    ResonanceParameters& Pi0Phi() { return s_T_pi0_phi; }
    ResonanceParameters& Pi0Rho1450() { return s_T_pi0_rho1450; }
    ResonanceParameters& Pi0Rho1700() { return s_T_pi0_rho1700; }
    ResonanceParameters& Pi0Omega1420() { return s_T_pi0_omega1420; }
    ResonanceParameters& Pi0Omega1650() { return s_T_pi0_omega1650; }
    ResonanceParameters& Pi0Phi1680() { return s_T_pi0_phi1680; }
    // eta
    ResonanceParameters& EtaRho() { return s_T_eta_rho; }
    ResonanceParameters& EtaOmega() { return s_T_eta_omega; }
    ResonanceParameters& EtaPhi() { return s_T_eta_phi; }
    ResonanceParameters& EtaRho1450() { return s_T_eta_rho1450; }
    ResonanceParameters& EtaRho1700() { return s_T_eta_rho1700; }
    ResonanceParameters& EtaOmega1420() { return s_T_eta_omega1420; }
    ResonanceParameters& EtaOmega1650() { return s_T_eta_omega1650; }
    ResonanceParameters& EtaPhi1680() { return s_T_eta_phi1680; }
    // eta'
    ResonanceParameters& EtapRho() { return s_T_etap_rho; }
    ResonanceParameters& EtapOmega() { return s_T_etap_omega; }
    ResonanceParameters& EtapPhi() { return s_T_etap_phi; }
    void ReadAll()
    {
      Pi0Rho().Read();
      Pi0Omega().Read();
      Pi0Phi().Read();
      Pi0Rho1450().Read();
      Pi0Rho1700().Read();
      Pi0Omega1420().Read();
      Pi0Omega1650().Read();
      Pi0Phi1680().Read();
      EtaRho().Read();
      EtaOmega().Read();
      EtaPhi().Read();
      EtaRho1450().Read();
      EtaRho1700().Read();
      EtaOmega1420().Read();
      EtaOmega1650().Read();
      EtaPhi1680().Read();
      EtapRho().Read();
      EtapOmega().Read();
      EtapPhi().Read();
    }
  } // namespace TwoPhotonFF

  // Baryon sector
  namespace BaryonFF {
    ResonanceParameters& N1440() { return s_N1440; }
    ResonanceParameters& N1520() { return s_N1520; }
    ResonanceParameters& N1535() { return s_N1535; }
    ResonanceParameters& Delta1232() { return s_Delta1232; }
    ResonanceParameters& Delta1600() { return s_Delta1600; }
    void ReadAll()
    {
      N1440().Read();
      N1520().Read();
      N1535().Read();
      Delta1232().Read();
      Delta1600().Read();
    }
  } // namespace BaryonFF

  // ------------------------------------------------------------------
  // Utility functions (identical to before, but using s_ffwidth)
  // ------------------------------------------------------------------
  void FFTableHead(const string& title)
  {
    msg_Out() << Frame_Header(s_ffwidth) << Frame_Line(title, s_ffwidth)
              << Frame_Separator(s_ffwidth);
    ostringstream line;
    line << setw(16) << "Resonance" << setw(14) << "Mass [GeV]" << setw(14)
         << "Width [GeV]" << setw(16) << "Amplitude" << setw(14) << "Phase";
    msg_Out() << Frame_Line(line.str(), s_ffwidth)
              << Frame_Separator(s_ffwidth);
  }

  void FFTableFoot(const string& label, const Complex& f0)
  {
    ostringstream line;
    line << label << " = " << f0;
    msg_Out() << Frame_Separator(s_ffwidth) << Frame_Line(line.str(), s_ffwidth)
              << Frame_Footer(s_ffwidth);
  }

  void CheckFFNormalisation(const string& tag, const Complex& f0,
                            bool requireunity)
  {
    if (IsNan(f0)) {
      msg_Error() << om::red << "Warning in " << tag << ": F(0) = " << f0
                  << " is not a number." << om::reset << "\n";
      return;
    }
    if (!requireunity) {
      msg_Debugging() << "  " << tag << ": F(0) = " << f0
                      << " (not a charge form factor, F(0)=1 not required)\n";
      return;
    }
    const double dev = std::abs(f0 - Complex(1., 0.));
    if (dev > 1e-9)
      msg_Error() << om::red << "Warning in " << tag << ": F(0) = " << f0
                  << ", expected 1 (off by " << dev << ").\n"
                  << "  Charge normalisation is violated, which breaks gauge\n"
                  << "  invariance in processes with a radiated photon."
                  << om::reset << "\n";
  }

} // namespace METOOLS