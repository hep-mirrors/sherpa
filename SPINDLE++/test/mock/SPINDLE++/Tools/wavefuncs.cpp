#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Phys/KF_Table.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include <set>
#include <map>
#include <cmath>
using namespace SPINDLE; using namespace ATOOLS;
namespace {
  Wave_Functions g_waves;
  void Q(long kf,kf_code a,bool aa,kf_code b,bool ba,double c){
    Flavour h(kf);
    if (!g_waves.count(h)) g_waves[h] = new Wave_Function(h);
    g_waves[h]->Add(Flavour(a,aa),Flavour(b,ba),c);
  }
  const double r2(1./std::sqrt(2.)), r6(1./std::sqrt(6.)), r3(1./std::sqrt(3.));
  bool init(){
    // charged / strange states: single component, coefficient 1
    Q(211,kf_u,false,kf_d,true,1.);   Q(321,kf_u,false,kf_s,true,1.);
    Q(311,kf_d,false,kf_s,true,1.);   Q(411,kf_c,false,kf_d,true,1.);
    Q(421,kf_c,false,kf_u,true,1.);   Q(431,kf_c,false,kf_s,true,1.);
    Q(521,kf_u,false,kf_b,true,1.);   Q(511,kf_d,false,kf_b,true,1.);
    Q(531,kf_s,false,kf_b,true,1.);
    Q(213,kf_u,false,kf_d,true,1.);   Q(323,kf_u,false,kf_s,true,1.);
    Q(313,kf_d,false,kf_s,true,1.);   Q(413,kf_c,false,kf_d,true,1.);
    Q(423,kf_c,false,kf_u,true,1.);   Q(433,kf_c,false,kf_s,true,1.);
    // the neutral mixtures -- the whole point of using wave functions
    Q(111,kf_u,false,kf_u,true, r2);  Q(111,kf_d,false,kf_d,true,-r2); // pi0
    Q(221,kf_u,false,kf_u,true, r6);  Q(221,kf_d,false,kf_d,true, r6);
    Q(221,kf_s,false,kf_s,true,-2.*r6);                               // eta
    Q(331,kf_u,false,kf_u,true, r3);  Q(331,kf_d,false,kf_d,true, r3);
    Q(331,kf_s,false,kf_s,true, r3);                                  // eta'
    Q(113,kf_u,false,kf_u,true, r2);  Q(113,kf_d,false,kf_d,true,-r2); // rho0
    Q(223,kf_u,false,kf_u,true, r2);  Q(223,kf_d,false,kf_d,true, r2); // omega
    Q(333,kf_s,false,kf_s,true, 1.);                                  // phi
    Q(441,kf_c,false,kf_c,true, 1.);  Q(443,kf_c,false,kf_c,true, 1.);
    Q(551,kf_b,false,kf_b,true, 1.);  Q(553,kf_b,false,kf_b,true, 1.);
    Q(225,kf_u,false,kf_u,true, r2);  Q(225,kf_d,false,kf_d,true, r2); // f2
    Q(115,kf_u,false,kf_u,true, r2);  Q(115,kf_d,false,kf_d,true,-r2); // a2
    Q(215,kf_u,false,kf_d,true,1.);   Q(325,kf_u,false,kf_s,true,1.);
    Q(315,kf_d,false,kf_s,true,1.);   Q(335,kf_s,false,kf_s,true,1.);
    // baryons: quark + diquark
    // SU(6) nucleon decomposition: a nucleon is not just q + [qq]_0.  Writing
    // only that component left clusters like [u, [dd]_1] with no wave function
    // at all, so they could not become a hadron by any route and were dropped --
    // taking their charge with them.  The real Multiplet_Constructor supplies
    // the full set; this mirrors it for the octet and decuplet.
    Q(2212,kf_u,false,kf_ud_0,false, r2);          // p
    Q(2212,kf_u,false,kf_ud_1,false, r6);
    Q(2212,kf_d,false,kf_uu_1,false,-r3);
    Q(2112,kf_d,false,kf_ud_0,false, r2);          // n
    Q(2112,kf_d,false,kf_ud_1,false, r6);
    Q(2112,kf_u,false,kf_dd_1,false,-r3);
    // decuplet: spin-1 diquarks only
    Q(2224,kf_u,false,kf_uu_1,false,1.);           // Delta++
    Q(1114,kf_d,false,kf_dd_1,false,1.);           // Delta-
    Q(2214,kf_u,false,kf_ud_1,false, std::sqrt(2./3.));   // Delta+
    Q(2214,kf_d,false,kf_uu_1,false, std::sqrt(1./3.));
    Q(2114,kf_d,false,kf_ud_1,false, std::sqrt(2./3.));   // Delta0
    Q(2114,kf_u,false,kf_dd_1,false, std::sqrt(1./3.));
    // strange octet, same story: a uds cluster reaches Lambda or Sigma0 through
    // s[ud], u[sd] and d[su] components, not s[ud] alone
    /*!
      The spin-1 strange diquarks belong here too.

      This block used to build every strange baryon out of su_0, sd_0 and ss_1
      alone, because su_1 and sd_1 had no kf code in the mock and the splitter
      could not pop them anyway.  That made the mock agree with the bug instead
      of exposing it: Multiplet_Constructor gives Lambda a 1/2 [d (su)_1] +
      1/2 [u (sd)_1] pair of components and Sigma a 1/sqrt(12) pair, and
      Sigma*(3214) is 1/sqrt(3) each of s(ud)_1, d(su)_1, u(sd)_1 with no
      spin-0 component at all.  The coefficients below are the real ones, so a
      missing popping flavour now shows up here as a missing hadron.
    */
    // Lambda: 1/sqrt(3)[s (ud)_0] + 1/sqrt(12)[d (su)_0] + 1/2[d (su)_1]
    //                             + 1/sqrt(12)[u (sd)_0] + 1/2[u (sd)_1]
    Q(3122,kf_s,false,kf_ud_0,false, 1./std::sqrt(3.));
    Q(3122,kf_d,false,kf_su_0,false, 1./std::sqrt(12.));
    Q(3122,kf_d,false,kf_su_1,false, 0.5);
    Q(3122,kf_u,false,kf_sd_0,false, 1./std::sqrt(12.));
    Q(3122,kf_u,false,kf_sd_1,false, 0.5);
    // Sigma0: 1/sqrt(3)[s (ud)_1] + 1/sqrt(12)[d (su)_1] + 1/2[d (su)_0]
    //                             + 1/sqrt(12)[u (sd)_1] + 1/2[u (sd)_0]
    Q(3212,kf_s,false,kf_ud_1,false, 1./std::sqrt(3.));
    Q(3212,kf_d,false,kf_su_1,false, 1./std::sqrt(12.));
    Q(3212,kf_d,false,kf_su_0,false, 0.5);
    Q(3212,kf_u,false,kf_sd_1,false, 1./std::sqrt(12.));
    Q(3212,kf_u,false,kf_sd_0,false, 0.5);
    // Sigma+ / Sigma-: the proton pattern with (uu)_1 / (dd)_1 as the like pair
    Q(3222,kf_s,false,kf_uu_1,false, r3);          // Sigma+
    Q(3222,kf_u,false,kf_su_1,false, r6);
    Q(3222,kf_u,false,kf_su_0,false, r2);
    Q(3112,kf_s,false,kf_dd_1,false, r3);          // Sigma-
    Q(3112,kf_d,false,kf_sd_1,false, r6);
    Q(3112,kf_d,false,kf_sd_0,false, r2);
    // Xi: the same, with the strange pair playing the like-flavour role
    Q(3322,kf_u,false,kf_ss_1,false, r3);          // Xi0 = ssu
    Q(3322,kf_s,false,kf_su_1,false, r6);
    Q(3322,kf_s,false,kf_su_0,false, r2);
    Q(3312,kf_d,false,kf_ss_1,false, r3);          // Xi- = ssd
    Q(3312,kf_s,false,kf_sd_1,false, r6);
    Q(3312,kf_s,false,kf_sd_0,false, r2);
    // decuplet: spin-1 diquarks only, so su_1/sd_1/ss_1 are not optional here
    Q(3224,kf_s,false,kf_uu_1,false, 1./std::sqrt(3.));   // Sigma*+
    Q(3224,kf_u,false,kf_su_1,false, std::sqrt(2./3.));
    Q(3114,kf_s,false,kf_dd_1,false, 1./std::sqrt(3.));   // Sigma*-
    Q(3114,kf_d,false,kf_sd_1,false, std::sqrt(2./3.));
    Q(3214,kf_s,false,kf_ud_1,false, 1./std::sqrt(3.));   // Sigma*0
    Q(3214,kf_d,false,kf_su_1,false, 1./std::sqrt(3.));
    Q(3214,kf_u,false,kf_sd_1,false, 1./std::sqrt(3.));
    Q(3324,kf_u,false,kf_ss_1,false, 1./std::sqrt(3.));   // Xi*0
    Q(3324,kf_s,false,kf_su_1,false, std::sqrt(2./3.));
    Q(3314,kf_d,false,kf_ss_1,false, 1./std::sqrt(3.));   // Xi*-
    Q(3314,kf_s,false,kf_sd_1,false, std::sqrt(2./3.));
    Q(3334,kf_s,false,kf_ss_1,false,1.);                  // Omega-: one component
    Q(4122,kf_c,false,kf_ud_0,false,1.);
    Q(5122,kf_b,false,kf_ud_0,false,1.);
    Q(5132,kf_b,false,kf_sd_0,false,1.);  Q(5232,kf_b,false,kf_su_0,false,1.);
    Q(5112,kf_b,false,kf_dd_1,false,1.);  Q(5222,kf_b,false,kf_uu_1,false,1.);
    Q(5212,kf_b,false,kf_ud_1,false,1.);
    Q(4132,kf_c,false,kf_sd_0,false,1.);  Q(4232,kf_c,false,kf_su_0,false,1.);
    Q(4112,kf_c,false,kf_dd_1,false,1.);  Q(4222,kf_c,false,kf_uu_1,false,1.);
    Q(4212,kf_c,false,kf_ud_1,false,1.);
    // and the anti-hadrons, exactly as Multiplet_Constructor does in the real
    // build (it registers m_wavefunctions[flav.Bar()] alongside flav)
    std::vector<std::pair<Flavour,Wave_Function*> > add;
    for (auto & kv : g_waves) {
      Flavour b(kv.first.Bar());
      if (b==kv.first || g_waves.count(b)) continue;
      Wave_Function * w = new Wave_Function(b);
      for (auto & c : kv.second->Components())
        w->Add(c.first.first.Bar(),c.first.second.Bar(),c.second);
      add.push_back(std::make_pair(b,w));
    }
    for (auto & a : add) g_waves[a.first] = a.second;
    return true;
  }
  bool g_done(init());

  /*!
    Set the multiplet weight, as Multiplet_Constructor does in the real build.

    Without it MultipletWeight() was a hard-coded 1, so
    Single_Transitions::FillMap's `weight < 1e-6` cut could never fire and the
    mock's transition tables held every hadron registered above while
    Multiplet_Table held only the requested multiplets -- two tables in one run
    disagreeing about which hadrons exist.

    Multiplet_Table decides membership and is asked here rather than
    re-implemented, so there is one classification of the PDG code in the
    harness and it is the production one.

    Done on first use, not in init().  Multiplet_Table::Init() reads the
    Multiplet_* parameters through hadpars->Get(), which dereferences `hadpars` with no
    guard, and `hadpars` is constructed by a static initialiser in a different
    translation unit -- each test's own .cpp.  The order of those two is
    unspecified, so doing this from the static initialiser here works only by
    the accident of link order: relinking weight_test with wavefuncs.cpp first,
    same objects and same flags, segfaults before main().  GetWaveFunctions is
    called from Hadronisation_Parameters' own methods, so by then hadpars
    exists.
  */
  /*!
    The weight's value, not just whether the multiplet is loaded.

    This used to set 1 or 0 -- present or absent -- which made the mock
    silently ignore the magnitude of every MULTI_WEIGHT_* setting.  A harness
    scan of MULTI_WEIGHT_R0L0_VECTORS from 1 to 20 therefore produced
    identical tables, which looks exactly like the weight failing to reach the
    code in production and is not the same statement at all.

    The map from (R,L,S) to the parameter mirrors Multiplet_Constructor; a
    mock that answers a weight question at all has to answer it with the
    number the run card gave.
  */
  double MultipletWeightOf(const Hadron_Entry & e) {
    if (e.q3!=0) return hadpars->Get(e.twoJ==1 ? "Multiplet_Baryon_R0L0S1/2"
                                               : "Multiplet_Baryon_R0L0S3/2");
    if (e.twoJ==0) return hadpars->Get("Multiplet_Meson_R0L0S0");
    if (e.twoJ==2) return hadpars->Get("Multiplet_Meson_R0L0S1");
    if (e.twoJ==4) return hadpars->Get("Multiplet_Meson_R0L0S2");
    return 1.;
  }
  void SetMultipletWeights() {
    Multiplet_Table mt; mt.Init();
    std::map<Flavour,double> wanted;
    for (const Hadron_Entry & e : mt.Entries()) {
      double w(MultipletWeightOf(e));
      wanted[e.flav] = w;
      wanted[e.flav.Bar()] = w;
    }
    for (auto & kv : g_waves)
      kv.second->SetMultipletWeight(wanted.count(kv.first) ? wanted[kv.first]
                                                           : 0.);
  }
}
namespace SPINDLE {
  Wave_Functions * Hadronisation_Parameters::GetWaveFunctions(){
    static bool once(false);
    if (!once) { once = true; SetMultipletWeights(); }
    return &g_waves;
  }
}
