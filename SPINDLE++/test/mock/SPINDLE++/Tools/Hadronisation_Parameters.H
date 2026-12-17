#ifndef SPINDLE_Tools_Hadronisation_Parameters_H
#define SPINDLE_Tools_Hadronisation_Parameters_H
#include <string>
#include <cmath>   // sqrt, M_PI for SigmaPerp
#include <map>
#include "SPINDLE++/Tools/Single_Transitions.H"
#include "SPINDLE++/Tools/Wave_Function.H"
#include "ATOOLS/Phys/Flavour.H"
#include "SPINDLE++/Tools/Constituents.H"
// production Hadronisation_Parameters.C includes this, and
// Multiplet_Constructor.C reaches Scoped_Settings through it
#include "ATOOLS/Org/Scoped_Settings.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
namespace SPINDLE {
  class Hadronisation_Parameters {
    std::map<std::string,double> m_p;
    std::map<long,double> m_kin, m_dress;
  public:
    Hadronisation_Parameters(){
      /*!
        The registered defaults, mirrored.

        The typed accessors have no fallback -- hadpars->Option("l_max") on an
        unregistered key is 0, not 100 -- so an empty mock would not run the
        code's own defaults but zeros, and the harness would stop testing the
        model the production build has.

        Generated from the RegSwitch/RegOption/RegParam calls in
        Hadronisation_Parameters.C.  Switches are +-1 because the mock keeps one
        double map.  A test that wants another value must Set() it, which is
        visible in the test.
      */
      m_p["decay_ls_recoupling"] = -1.;
      m_p["massification_donors"] = 0.;   // 0 grouped, 1 democratic, 2 per singlet
      m_p["singlet_rescue_donor"]  = 0.;  // 0 whole remainder, 1 nearest
      m_p["decay_trials"]        = 50.;
      m_p["gluon_pol_guess"]       = 1.;  // guessed from the neighbours
      m_p["gluon_t0"] = 1.0;
      m_p["string_tension"] = 0.18;
      m_p["gluon_trials"] = 200;
      m_p["formation_scale"] = 1.0;
      m_p["formation_mode"] = 0;          // scale times mass
      // the mock mirrors every key production registers, or check_settings
      // cannot compare defaults
      m_p["resonance_weight"] = 1.e-4;
      m_p["resonance_width_min"] = 0.1;
      m_p["resonance_width_min_ss"] = 0.1;
      m_p["resonance_reach"] = 1.0;
      m_p["position_smearing"] = 1.0;
      m_p["position_smearing_mode"] = 0;
      m_p["position_smearing_scale"] = 0;         // max(t,0) + kappa
      m_p["randomise_helicities"] = 1.;
      m_p["linear_gluon_polarisation"] = 1.;
      m_p["spin_recoil_rotation"] = 1.;
      m_p["gluon_kt2max"] = 4.0;
      m_p["pair_entanglement"] = 1.;
      m_p["decay_3p0_beta"] = 0.4;        // GeV
      m_p["hadron_spin_density"] = 1.;
      m_p["pair_spin_model"] = 0;         // perturbative
      m_p["pair_3p0_kt2"] = 1.0;           // GeV^2
      m_p["l_max"] = 100;
      m_p["orbital_cap"] = 0;             // off
      m_p["orbital_cap_radius"] = 1.0;
      m_p["decay_z"] = 0;                  // splitting_function
      m_p["decay_kt"] = 0;                 // none
      m_p["decay_kt_width"] = 0.35;
      m_p["decay_kt_max"] = 1.0;
      m_p["decay_kt_scaling"] = 0;         // fixed
      m_p["decay_kt_m0"] = 2.0;
      m_p["decay_end"] = 0;                // inside_out
      m_p["decay_delta"] = 1.0;
      m_p["decay_delta_heavy"] = 1.0;
      m_p["decay_trials"] = 50.;
      m_p["decay_maxdepth"] = 20;
      m_p["decay_radius"] = 1.0;
      // BARRIER_NORMALISED=-1 restores the raw von Hippel-Quigg constants
      m_p["decay_radius_m0"] = 1.0;
      m_p["analysis"] = -1.;
      m_p["Singlet_Weight"] = 2.0;
      m_p["Mixing_Angle_0+"] = -14.1/180.0*M_PI;
      m_p["Mixing_Angle_0++"] = atan(1./sqrt(2.));
      m_p["Mixing_Angle_1-"] = 36.4/180.0*M_PI;
      m_p["Mixing_Angle_2+"] = 27.0/180.0*M_PI;
      m_p["Mixing_Angle_3-"] = 0.5411;
      m_p["Mixing_Angle_4+"] = 0.6283;
      m_p["Multiplet_Meson_R0L0S0"] = 1.0;
      m_p["Multiplet_Meson_R0L0S1"] = 1.0;   // m_shower = 0 (Dire)
      m_p["Multiplet_Meson_R0L0S2"] = 0.0;
      m_p["Multiplet_Meson_R0L1S0"] = 0.0;
      m_p["Multiplet_Meson_R0L1S1"] = 0.0;
      m_p["Multiplet_Meson_R0L2S2"] = 0.0;
      m_p["Multiplet_Baryon_R0L0S1/2"] = 1.0;
      m_p["Multiplet_Baryon_R1L0S1/2"] = 0.0;
      m_p["Multiplet_Baryon_R2L0S1/2"] = 0.0;
      m_p["Multiplet_Baryon_R1_1L0S1/2"] = 0.0;
      m_p["Multiplet_Baryon_R0L0S3/2"] = 1.0;
      m_p["eta_modifier"] = 1.0;
      m_p["eta_prime_modifier"] = 1.0;
      m_p["Singlet_Baryon_modifier"] = 1.0;
      m_p["CharmBaryon_Enhancement"] = 1.0;
      m_p["BeautyBaryon_Enhancement"] = 1.0;
      m_p["CharmStrange_Enhancement"] = 1.0;
      m_p["BeautyStrange_Enhancement"] = 1.0;
      m_p["BeautyCharm_Enhancement"] = 1.0;
      m_p["Strange_fraction"] = 0.7;
      m_p["Baryon_fraction"] = 0.4;
      m_p["P_di_1_by_P_di_0"] = 0.60;
      // Sec. 2.7 masses: kf -> (current, dressed)
      long kf[] = {1,2,3,4,5,21,2101,2103,2203,1103,3201,3101,3203,3103,3303};
      double mk[] = {0.0047,0.0022,0.0930,1.2700,4.1800,0.,
                     0.5793,0.7713,0.7713,0.7713,0.8047,0.8047,
                     0.9295,0.9295,1.0936};
      double md[] = {0.325,0.325,0.450,1.500,4.800,0.,
                     0.500,0.700,0.700,0.700,0.700,0.700,
                     0.900,0.900,1.100};
      for (size_t i=0;i<sizeof(kf)/sizeof(long);i++)
        { m_kin[kf[i]] = mk[i]; m_dress[kf[i]] = md[i]; }
    }
    /*!
      Production exposes every kinematic mass as MASS_KIN_<TAG>; this sets
      one in the mock, so the diquark production threshold can be scanned
      from the harness.
    */
    void SetKinMass(long kf,double m) { m_kin[kf] = m; }
    /*!
      The real Constituents, built once from these parameters.  The production
      class reads Settings directly, which the mock supports, so this is the
      same table production builds rather than a stand-in -- and a stand-in
      would be the second source for the masses that has already been wrong.
    */
    Constituents * GetConstituents() {
      static Constituents * cons(NULL);
      if (!cons) cons = new Constituents(true);
      return cons;
    }
    double KinMass(const ATOOLS::Flavour & f) const {
      if (f.IsGluon()) return 0.;
      auto it(m_kin.find(long(f.Kfcode())));
      return it!=m_kin.end()?it->second:f.Mass();
    }
    double DressMass(const ATOOLS::Flavour & f) const {
      auto it(m_dress.find(long(f.Kfcode())));
      return it!=m_dress.end()?it->second:f.Mass();
    }
    /*!
      Built on first use from the wave functions, exactly as production builds
      them in Hadronisation_Parameters -- a mock that hands back an empty table
      would let Cluster_To_Hadrons select from nothing and call it a physics
      result.
    */
    Single_Transitions * GetSingleTransitions(){
      static Single_Transitions t; t.Build(GetWaveFunctions()); return &t; }
    Double_Transitions * GetDoubleTransitions(){
      static Double_Transitions t; t.Build(GetSingleTransitions()); return &t; }
    Wave_Functions * GetWaveFunctions();
    /*!
      The anchor-keyed multiplet weights, mirroring production.  The mock
      answers 1 for every multiplet the default anchor set claims and 0
      otherwise, which is the default configuration; it cannot be overridden
      here because the mock has no run card.
    */
    std::map<std::string,double> m_multipletweight;
    void RegisterAnchors() {
      for (long a : Multiplet_Table::Anchors())
        // the production defaults: 9000111 (a_0(980)/sigma), 10111 and 10113
        // are zero there; a mock that gave them 1 would exercise a
        // configuration the run never has
        m_multipletweight[Multiplet_Table::MultipletNameOf(a)] =
          (a==9000111 || a==10111 || a==10113) ? 0. : 1.;
    }
    double MultipletWeight(const std::string & n) {
      if (m_multipletweight.empty()) RegisterAnchors();
      std::map<std::string,double>::const_iterator it(m_multipletweight.find(n));
      return (it!=m_multipletweight.end()) ? it->second : 0.;
    }
    //! a test switching a multiplet on or off
    void SetMultipletWeight(const std::string & n,const double & w) {
      if (m_multipletweight.empty()) RegisterAnchors();
      m_multipletweight[n] = w;
    }
    bool IsAnchored(const std::string & n) {
      if (m_multipletweight.empty()) RegisterAnchors();
      return m_multipletweight.find(n)!=m_multipletweight.end();
    }
    //! as production: sigma_perp = sqrt(kappa/pi) from the string tension
    double SigmaPerp() {
      const double kappa(Get("string_tension"));
      return sqrt((kappa>1.e-6 ? kappa : 1.e-6)/M_PI);
    }
    //! as production: the strange diquark suppressions follow Strange_fraction
    double Get(const std::string&k){
      const double sf(m_p.count("Strange_fraction")?m_p["Strange_fraction"]:1.);
      if (k=="P_qs_by_P_qq" && !m_p.count(k))
        return (m_p.count("P_QS_by_P_QQ_norm") ?
                m_p["P_QS_by_P_QQ_norm"] : 0.56)*sf;
      if (k=="P_ss_by_P_qq" && !m_p.count(k))
        return (m_p.count("P_SS_by_P_QQ_norm") ?
                m_p["P_SS_by_P_QQ_norm"] : 0.056)*sf*sf;
      return m_p.count(k)?m_p[k]:0.;
    }
    void   Set(const std::string&k,double v){m_p[k]=v;}
    /*!
      The harness keeps one map and reads the three types out of it, because a
      mock that is more permissive than the real class is worse than no mock:
      here an unregistered key still reads 0, and any test that depends on a
      default must set it explicitly.  Production registers every key with its
      type and refuses a second registration; that is checked in check_mock.sh,
      not here.
    */
    bool   Switch(const std::string&k){return Get(k)>0.;}
    int    Option(const std::string&k){return int(Get(k));}
    //! production names each choice; the mock has only the numbers
    std::string ChoiceName(const std::string&k){return std::to_string(Option(k));}
  };
  extern Hadronisation_Parameters * hadpars;
}
#endif
