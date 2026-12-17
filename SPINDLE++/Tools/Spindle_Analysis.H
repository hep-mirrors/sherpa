#ifndef SPINDLE_Tools_Spindle_Analysis_H
#define SPINDLE_Tools_Spindle_Analysis_H

#include "ATOOLS/Math/Vector.H"
#include <map>
#include <string>
#include <vector>

namespace SPINDLE {
  /*!
    A few distributions of the hadronisation itself, filled when ANALYSIS is
    on and written to Spindle_Analysis/<name>.dat at the end of the run:

      M_primary            cluster masses after formation
      M_secondary          masses of the C' the decays C -> h C' make
      M_final              cluster masses just before they decay
      z_split_formation    z and kT of formation's g -> f fbar
      kT_split_formation
      l_<stage>            the orbital angular momentum l of the clusters
                           M_primary and M_secondary count
      x_c_<r>, x_b_<r>     the momentum fraction x = 2|p|/E of the c and b
                           quarks the hard process's shower hands over, E
                           the coloured system's energy: r = incl every
                           one, 1st the hardest, 2nd the second hardest of
                           the flavour
      x_bhad_<origin>      x of every b hadron when it is made, by origin
                           (decay_hh, exit, singlet_rescue, single,
                           decay_hc), and x_bhad_all
      x_lhad_<origin>      the same for every hadron without c or b made in
                           the hard process's blob, and x_lhad_all
      x_bcl_<stage>        x of a cluster with b when it decays to two
                           hadrons (decay_hh) and to a hadron and a cluster
                           (decay_hc)
      M_V_<outcome>        mass of a light 1- cluster at its decay, by
      M_P_<outcome>        outcome, and of a 0- one: hadron (it became one
                           hadron of its J^PC), res (a rho, omega, eta
                           or eta' is in its decay pair), none;
                           M_P0_<outcome> the neutral self-conjugate 0-
                           clusters alone
      M_hc_<which>         mass of a cluster decaying into a hadron and a
                           cluster: all, or those whose hadron is a rho,
                           omega, eta
      E_budget, N_budget   the energy and the number of every hadron and
                           photon SPINDLE makes, by class: 0 pi, 1 K, 2 eta
                           and eta', 3 light vector, 4 other light meson,
                           5 octet baryon, 6 decuplet baryon, 7 other baryon,
                           8 with c or b, 9 photon
      endpoint_msys        the endpoint trio's mass and x = 2|P|/E_sys, the
      endpoint_xsys        hard blob only
      gluon_outcome        every gluon the decayer walks to: 0 a cluster,
                           1 absorbed, 3 split in place
      attempt_result       every attempt at a blob: 0 success, or the stage
                           it failed in -- 1 singlets, 2 massification and
                           rescue, 3 gluon decays, 4 cluster decays,
                           5 the output check
      massification_group  the number of singlets put on shell together,
                           for every group the grouped scheme needed
      singlet_rescue       the method of every singlet rescue, as
                           Rescue_Method: 1 annihilate, 2 transit,
                           4 radiate
      dphi_split_formation the angle between a polarised gluon's emission
                           plane (its linear-polarisation axis) and its split
                           plane, both perpendicular to the gluon, in
                           [0, pi/2]: flat without spin correlations

    The decays of light clusters (no c or b) below their critical mass,
    one entry per cluster, with the J^PC the decay drew:

      decay_light          what it became: 0 two hadrons, 1 a resonance of
                           its J^PC in the same draw, 2 one hadron of its
                           J^PC below every pair, 3 the lightest hadron of
                           its content (no hadron had its J^PC), 4 the
                           lightest pair of a content without a hadron,
                           5 a hadron and a photon (nothing to recoil)
      M_light_<route>      its mass for each route, <route> = pair,
                           resonance, single, lightest, lightpair, exit
      dl_light             the l the decay drew minus formation's, for a
                           cluster with a packet
      J_redraw             0 the decay kept the cluster's J, 1 no state at
                           its J had an outcome and J was redrawn, 2 not
                           even then (the lightest routes)
      JPC_light_<route>    its J^PC for each route, coded 6 J + 3 [P = +] +
                           (C + 1), C = 0 where it is not defined
      channel_light        the class of a two-body decay: 0 PP, 1 PV, 2 VV,
                           3 with any other meson or a photon, 4 baryons;
                           P and V the ground-state pseudoscalars and vectors
      M_light_<class>      its mass for each class, <class> = PP, PV, VV,
                           other, baryons
      M_light_primary      the mass at decay of formation's clusters, and of
      M_light_secondary    the C' of the decays C -> h C'
      Mcrit_light          the critical mass of its content, and its mass
      M_over_crit_light    over it: above 1 a decay C -> h C' was refused

    How every cluster's l is set, <stage> = formation or decay (the C' of
    the decays C -> h C'):

      orbital_<stage>      0 drawn from its wave packet, 1 an S-wave (the
                           packet has no width), 2 l = 0 (no orientation),
                           3 drawn, the packet truncated at L_MAX, 4 l = 0,
                           the packet beyond the precision of Prob(l)
      log_bperp_<stage>    for an oriented cluster: log10 of b_perp in GeV^-1
      log_lbar_<stage>     and of lbar = b_perp p*, which the l distribution
                           is centred on
      pstar_<stage>        p* in GeV and the packet's sigma in GeV^-1
      sigma_<stage>
      log_position_<stage> log10 of each constituent's distance from the
                           event's origin, GeV^-1

    Where the hadrons come from: one entry for every pi, rho, omega, eta and
    eta' made,

      origin_<species>     0 a two-body cluster decay, 1 the hadron-photon
                           exit, 2 a singlet rescue, 3 a cluster that
                           became one hadron, 4 a decay C -> h C';
                           <species> = pi, rho, omega, eta, etaprime
      z_hc                 the light-cone fraction the hadron of a decay
                           C -> h C' takes
      kt_hc                with decay_kt, its transverse momentum in GeV

    Where each blob comes from, and its partons as SPINDLE receives them:

      source               every attempt at a blob: 0 the hard process, 1 a
                           b-hadron decay, 2 a c-hadron decay, 3 any other
                           hadron decay
      blob_mass            the invariant mass of its coloured partons, GeV,
                           to 10 GeV (the hard process in the overflow)
      blob_npartons        how many coloured partons it holds, and how many
      blob_ngluons         of them are gluons
      parton_estar         each parton's energy in the blob's rest frame, GeV
      parton_log_tprod     log10 of each parton's production scale t in
                           GeV^2; t <= 0 (none given) in the underflow
      parton_log_spread    log10 of the distance in fm of each parton's
                           production point from the blob's mean one
      parton_log_dx        log10 of the formation displacement in fm, its
      parton_log_dt        spatial length and its time component
      parton_sigma         the width in fm of the position smearing

    The blobs from b- and c-hadron decays also fill, besides every histogram,
    its twin <name>_decb or <name>_decc, for: M_primary, M_secondary, M_final,
    l_formation, l_decay, z_split_formation, kT_split_formation,
    gluon_outcome, singlet_rescue,
    attempt_result, decay_light, channel_light, N_budget, E_budget,
    Mcrit_light, M_over_crit_light, M_light_primary, M_light_secondary,
    z_hc, M_hc_all, origin_pi, sigma_formation, and the blob_ and parton_
    histograms above.  The hard process is the untwinned histogram minus
    the twins and the other decays.

    The light clusters' masses run to 5 GeV in 25 MeV bins, their J^PC to
    J = 10; the rest is in the overflow.

    Masses and kT are in GeV.  Each file opens with a comment line giving the
    entries, the underflow and the overflow, then one line per bin: lower
    edge, upper edge, entries.  Write first clears the directory, so it holds
    this run's histograms only.
  */
  class Spindle_Analysis {
  public:
    enum class Stage { formation, decay };
    //! how a light cluster decays, in the order of decay_light's bins
    enum class Route { pair, resonance, single, lightest, lightpair, exit };
    //! where a hadron is made, in the order of origin_<species>'s bins
    enum class Origin { decay_hh, exit, singlet_rescue, single, decay_hc };
    //! where a blob comes from, in the order of source's bins
    enum class Source { hard, b_decay, c_decay, other_decay };
    static Spindle_Analysis & Instance();
    void Init(const bool & active);
    bool Active() const { return m_active; }
    void SetStage(const Stage & s) { m_stage = s; }
    void Fill(const std::string & name,const double & x,const double & w=1.);

    /*!
      The source of the blob now being hadronised: fills source, and sends
      every following fill of a twinned histogram to its twin as well.
    */
    void SetSource(const Source & s);

    /*!
      The source of a blob whose decaying hadron has code kf; 0 is the hard
      process.
    */
    static Source SourceOf(const long & kf);

    /*!
      The energy-budget class of a hadron or photon code.
    */
    static int BudgetClass(const long & kf);
    //! a split's z and kT, booked under the current stage
    void FillSplit(const double & z,const double & kt);
    //! x into base_<stage>, the current stage's histogram of that name
    void FillStaged(const std::string & base,const double & x);
    //! the angle between the gluon's polarisation axis lpol and the plane of
    //! its daughter b, booked under the current stage; nothing for an
    //! unpolarised gluon
    void FillSplitPlane(const ATOOLS::Vec4D & pg,const ATOOLS::Vec3D & lpol,
                        const ATOOLS::Vec4D & pb);

    /*!
      A light cluster's decay: its mass and its content's critical mass,
      whether it is primary, its 2J, P and C, the route, and the kf codes
      of a two-body decay's hadrons (0 for one hadron).
    */
    void FillClusterDecay(const double & mass,const double & mcrit,
                          const bool & primary,const int & twoJ,
                          const int & P,const int & C,const Route & route,
                          const long & kf1,const long & kf2);

    /*!
      How a cluster's l is set (the bins of orbital_<stage>), and for an
      oriented cluster its b_perp, p*, the packet's sigma, lbar and its two
      constituents' distances from the origin.
    */
    void FillOrbital(const int & how,const double & bperp,const double & pstar,
                     const double & sigma,const double & lbar,
                     const double & xa,const double & xb);

    /*!
      A hadron made at origin with momentum p: origin_<species> for the
      tracked species, x_bhad_<origin> and x_bhad_all for a b hadron,
      x_lhad_<origin> and x_lhad_all for one without c or b in the hard
      process's blob.
    */
    void FillHadron(const long & kf,const Origin & origin,
                    const ATOOLS::Vec4D & p);

    /*!
      A cluster's x = 2|P|/E at a stage (x_bcl_<stage>), if one of its two
      constituents carries b.
    */
    void FillBCluster(const std::string & stage,const ATOOLS::Vec4D & P,
                      const long & kf1,const long & kf2);

    /*!
      A light cluster at its decay, if it is 1- or 0-, by what became of it
      (M_V_<outcome>, M_P_<outcome>).
    */
    void FillResonance(const double & mass,const int & twoJ,const int & P,
                       const int & C,const Route & route,const long & kf1,
                       const long & kf2);

    /*!
      The mass of a cluster decaying into a hadron and a cluster, for all
      such decays and by the hadron when it is a rho, omega or
      eta (M_hc_<which>).
    */
    void FillHadronCluster(const double & mass,const long & kf);

    /*!
      The coloured system's energy, E in every x = 2|p|/E.
    */
    void SetSystemEnergy(const double & E) { m_esys = E; }
    /*!
      The endpoint trio (Gluon_Decayer::LastGluon): its mass and
      x = 2|P|/E_sys in endpoint_msys and endpoint_xsys.
    */
    void FillEndpoint(const ATOOLS::Vec4D & Q);

    /*!
      Whether a quark, diquark or hadron code carries b.
    */
    static bool HasB(const long & kf);

    /*!
      Whether a quark, diquark or hadron code carries c.
    */
    static bool HasC(const long & kf);

    /*!
      The class of a hadron pair by its kf codes: 0 PP, 1 PV, 2 VV, 3 with
      any other meson or a photon, 4 a baryon in it.
    */
    static int PairClass(const long & kf1,const long & kf2);

    void Write() const;
  private:
    //! the names the histograms carry: the light clusters' routes and decay
    //! classes, the tracked species, and the hadrons' origins
    static const char * const s_routes[6];
    static const char * const s_classes[5];
    static const char * const s_species[5];
    static const char * const s_origins[5];
    //! the species origin_<species> tracks, by kf code; -1 for any other
    static int Species(const long & kf);

    //! the coloured system's energy, set where the c and b x are filled
    double m_esys;
    struct Histogram {
      double lo, hi;
      std::vector<double> bins;
      double under = 0., over = 0.;
    };
    /*!
      Off, at the formation stage, until Init says otherwise.
    */
    Spindle_Analysis();

    bool  m_active;
    Stage m_stage;
    //! the twins' suffix for the blob now being hadronised, empty if none
    std::string m_suffix;
    std::map<std::string,Histogram> m_histos;

    /*!
      One histogram filled, if it is booked.
    */
    void FillOne(const std::string & name,const double & x,const double & w);
    void Book(const std::string & name,const double & lo,const double & hi,
              const size_t & n);

    /*!
      Books the light clusters' and the hadrons' histograms.
    */
    void BookLight();
    /*!
      Books the leading-hadron histograms: x_lhad_<origin> and the endpoint
      trio's.
    */
    void BookLeading();

    /*!
      Books the z, kT and masses of the decays C -> h C'.
    */
    void BookHadronCluster();

    /*!
      Books the source, blob_ and parton_ histograms, and the _decb and _decc
      twins of the histograms the header's list names.
    */
    void BookSources();
  };
}
#endif
