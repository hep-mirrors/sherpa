#ifndef SPINDLE_Decays_Cluster_To_Hadrons_H
#define SPINDLE_Decays_Cluster_To_Hadrons_H

#include "SPINDLE++/Tools/Cluster.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include <vector>
#include <complex>
#include <map>
#include <string>

namespace SPINDLE {
  /*!
    What a cluster C(M, J, P, C) can become: two hadrons, through channels
    that conserve J, P and C with (L', S') from the selection rules, or one
    hadron of its content and J^PC.  A quark pair popped between S-wave
    hadrons has the 3P0 amplitudes, every other channel the Blatt-Weisskopf
    barrier.  The helicities and the decay angle follow from the amplitudes,
    and the hadrons get their density matrices.
  */
  class Cluster_To_Hadrons {
  public:
    //! one hadron the cluster can become, with its weight
    struct Hadron_Candidate {
      ATOOLS::Flavour      fl;
      const Hadron_Entry * h = NULL;
      double               weight = 0.;
    };
    struct Channel {
      const Hadron_Entry *h1, *h2;
      //! the flavours actually emitted: either entry may be conjugated, since
      //! the multiplet table holds particle codes only (there is no pi- in it)
      ATOOLS::Flavour fl1, fl2;
      std::vector<std::pair<int,int> > LS;   //!< allowed (L', 2S')
      //! A_{L'S'}, the reduced amplitude of each entry of LS, same order
      std::vector<double> A;
      /*!
        The cluster's internal structure, for the 3P0 amplitudes
        (ThreePZero): whether they apply, its orbital 2l and spin 2S, and its
        constituents' 2s -- constituent [0] goes into h1, [1] into h2.
      */
      bool tpz = false;
      int  twolA = 0, twoSA = 0, twos1 = 1, twos2 = 1;
      //! the cluster's 2J, and 2M of its drawn m, for the record
      int twoJ, twoM;
      /*!
        The cluster's state a_M on its triad, 2M = 2J - 2i (Cluster_Spin::
        StateAmplitudes), which the decay proceeds from; empty for the
        eigenstate 2M = twoM.
      */
      std::vector<std::complex<double> > aM;
      //! per (L', S'): the fraction of the isospin content kept (Isospin)
      std::vector<double> iso;
      /*!
        |H_{lam1 lam2}|^2 on the (2j1+1) x (2j2+1) helicity grid, row-major,
        with lam1 = 2j1 - 2*row and lam2 = 2j2 - 2*col (all doubled).  hsum is
        its total, which is the channel's spin-summed width factor, computed
        from the same amplitude that fixes the helicity distribution.
      */
      std::vector<double> hw;
      //! the signed H_{lam1 lam2} on the same grid
      std::vector<double> H;
      int    n1, n2;
      double hsum;
      double qstar, weight;
    };

  private:
    /*!
      Not owned.  One Multiplet_Table for the whole module, as with
      Formation_Time, so the kf table is scanned and the Multiplet_* weights
      applied once.
    */
    Multiplet_Table * p_table;
    Wave_Functions * p_waves;
    /*!
      Hadrons indexed by flavour, both charges, so a hadron named by the
      transition tables can be given its mass, 2J, P and C.
    */
    void BuildIndex();

    /*!
      Reads the decay settings; Init calls it once the tables are in place.
    */
    void ReadSettings();
    std::map<ATOOLS::Flavour,const Hadron_Entry *> m_byflav;
    const Hadron_Entry * Entry_Of(const ATOOLS::Flavour & h) const;
    Single_Transitions * p_stransitions;
    Double_Transitions * p_dtransitions;
    //! the double-transition list for a content, or NULL; see the definition
    Double_Transition_List * PairList(const Flavour_Pair & cpair) const;
    /*!
      A cluster of a diquark and an antidiquark carries four quarks, so it is
      not a baryon-antibaryon candidate at low mass and the ordinary
      (cluster + popped pair -> two hadrons) route does not describe it at all.
      Break both diquarks into their quarks and recombine crosswise into two
      mesons.  Both pairings are enumerated,

          [q1 q2] [q3bar q4bar]  ->  (q1 q3bar)(q2 q4bar)
                                 or  (q1 q4bar)(q2 q3bar)

      each weighted by the same wave-function times phase-space factor as every
      other channel -- no new parameter, and no pair is popped, so nothing extra
      needs suppressing.
    */
    std::vector<Channel> DiquarkChannels(Cluster * cl) const;

    /*!
      A candidate hadron pair of weight fw made a channel and appended to
      out, if C-parity and the channel's own amplitude allow it.
    */
    void MakeChannel(Cluster * cl,const double & M,
                     const double & Rcl,const Hadron_Entry * h1,
                     const ATOOLS::Flavour & fl1,const Hadron_Entry * h2,
                     const ATOOLS::Flavour & fl2,const double & fw,
                     std::vector<Channel> & out) const;
    static bool SplitDiQuark(const ATOOLS::Flavour & dq,
                             ATOOLS::Flavour & a,ATOOLS::Flavour & b);
    //! decay_radius R_0, in 1/GeV
    double m_Rbw;

    /*!
      The Blatt-Weisskopf radius of the cluster, in 1/GeV: R_0 grown by its
      excitation (see the definition); R_0 without a cluster.
    */
    double Radius(Cluster * cl) const;
    //! M_0 in R = R_0 (M* + M_0)/M_0, GeV
    double m_R0mass;

    /*!
      The helicity amplitudes H_{lam1 lam2} from the (L', S') couplings
      (Jacob-Wick), so the hadrons' alignment follows from the cluster's
      state.
    */
    void BuildHelicityAmplitudes(Channel & ch,const double & R) const;
    /*!
      A_{L'S'}: the 3P0 amplitude for a 3P0 channel, the square root of the
      normalised barrier F_{L'}(qstar R) otherwise.
    */
    double LSAmplitude(const Channel & ch,const int & L,const int & twoS,
                       const double & R) const;
    //! common tail of Channels and DiquarkChannels: q*, H, weight
    bool FinishChannel(Channel & ch,Cluster * cl,const double & M,
                       const double & fw,const double & R) const;
    bool m_lsrecoupling;
    //! the largest sqrt(f_{l-1}^2 + f_{l+1}^2) over q, by the cluster's l
    mutable std::map<int,double> m_radialpeak;

    /*!
      The largest sqrt(f_{l-1}(q)^2 + f_{l+1}(q)^2) over q of the oscillator
      overlap for a cluster of orbital l, computed once per l.
    */
    double RadialPeak(const int & l) const;
    //! decay_3p0_beta: the oscillator width of cluster and hadrons, GeV
    double m_beta3p0;
    //! helicities of the last decay, doubled; the helicity-frame projections
    int  m_lam1, m_lam2;
    Spin_Density m_rho1, m_rho2;
    //! hadron_spin_density: compute the decay hadrons' density matrices
    bool m_densities;
    //! resonance_width_min and resonance_reach: the smallest width a
    //! resonance's distance is measured in, GeV, and how many of them reach
    //! resonance_width_min_ss: the floor for an s sbar cluster, phi's own
    double m_widthmin, m_widthminss, m_reach;
    //! resonance_weight: the normalisation of one hadron against the pairs
    double m_resweight;

    /*!
      Whether the hadron has the cluster's J and P, its C where both
      define one, and an isospin and G-parity the cluster can have
      (Isospin::SingleAllowed).
    */
    static bool SameJPC(Cluster * cl,const Hadron_Entry * h,
                        const ATOOLS::Flavour & fl);

    /*!
      The Breit-Wigner density in M of a hadron of mass m and width Gamma for
      a cluster of mass M, 1/(pi w) 1/(1 + d^2) with d = |M - m|/w and w =
      max(Gamma, the floor), in 1/GeV like a channel's weight.
    */
    double BreitWigner(Cluster * cl,const ATOOLS::Flavour & fl,
                       const double & m,double & d) const;

    double Barrier(const int & L,const double & q,const double & R) const;

    /*!
      A channel drawn by weight; false if none is open.
    */
    bool SelectChannel(Cluster * cl,Channel & C) const;
    /*!
      The 3P0 amplitudes, which carry the cluster's (l, S) and its
      constituents' spins, apply to a quark pair popped between S-wave
      hadrons; elsewhere the barrier alone remains.
    */
    void SetThreePZero(Channel & ch,Cluster * cl) const;
  public:
    /*!
      The 3P0 spin-angular factor of A_{L'S'}: the cluster |(l S)J M>
      creating a quark pair in |(1 1)0>, both hadrons in S waves, so that all
      of l (+) 1 goes into the relative L', and the four spins recouple from
      ((s1 s2)S, (sbar3 s3)1) to ((s1 sbar3)j1, (s2 s3)j2):

        O = sqrt((2J+1)(2L'+1)(2S'+1)) 9j{ l S J ; 1 1 0 ; L' S' J }
        Q = sqrt((2S+1) 3 (2j1+1)(2j2+1)) 9j{ s1 s2 S ; 1/2 1/2 1 ; j1 j2 S' }

      Only the relative signs within a channel matter; a channel-wide phase
      from the order of the partons in each hadron drops out.
    */
    static double ThreePZero(const Channel & ch,const int & L,const int & twoS);
    //! the 3P0 radial overlaps f_{l-1}, f_{l+1} for oscillator states
    static void PartialWaves(const int & l,const double I[2],double & fm,double & fp);
    static void ThreePZeroRadial(const int & l,const double & bA,
                                 const double & bB,const double & bC,
                                 const double & q,double & fm,double & fp);
    //! does the decay pop a quark pair, with both hadrons in S waves?
    static bool PopsQuarkPair(const Channel & ch,Cluster * cl);
    Cluster_To_Hadrons();
    //! the table is not owned; Spindle owns one
    void Init(Multiplet_Table * table);

    /*!
      The channels open for the cluster at its J, P and C, with weights;
      empty if none.
    */
    std::vector<Channel> Channels(Cluster * cl) const;

    /*!
      The two-body decay through channel C: the helicity pair from
      |H_{lam1 lam2}|^2 -- the exact marginal, because the integral of
      |f_lam|^2 over the sphere is the same for every lam -- then (theta,
      phi) from |f_lam|^2 at that helicity difference (DrawAngles), then the
      kinematics in the cluster's own momentum.
    */
    void Decay(Cluster * cl,const Channel & C,ATOOLS::Flavour & f1,
               ATOOLS::Vec4D & p1,ATOOLS::Flavour & f2,ATOOLS::Vec4D & p2);

    /*!
      A channel drawn by weight and the decay through it; false if no
      channel is open.
    */
    bool operator()(Cluster * cl,ATOOLS::Flavour & f1,ATOOLS::Vec4D & p1,
                    ATOOLS::Flavour & f2,ATOOLS::Vec4D & p2);

    /*!
      The hadrons of the cluster's content with its J^PC (SameJPC), each
      weighted by its transition weight times its Breit-Wigner density.
      With `resonances` only those above the content's lightest two-hadron
      mass (PairThreshold) and within resonance_reach floored widths, so a
      ground state never takes a cluster that can decay into two hadrons,
      and with resonance_weight, which sets them against the two-hadron
      channels.
    */
    std::vector<Hadron_Candidate> Hadrons(Cluster * cl,
                                          const bool & resonances) const;

    /*!
      The lightest hadron of the cluster's content, whatever its J^PC; false
      if the content has none.
    */
    bool Lightest(Cluster * cl,Hadron_Candidate & hc) const;

    /*!
      The lightest hadron pair of the cluster's content, whatever its J^PC:
      for a diquark-antidiquark cluster the lightest mesons its four quarks
      make over both crosswise pairings.  False if there is none.
    */
    bool LightestPair(Cluster * cl,ATOOLS::Flavour & f1,
                      ATOOLS::Flavour & f2) const;

    /*!
      The cluster's own momentum into the hadron hf and a photon, isotropic
      in its rest frame; false unless the cluster is heavier than the hadron.
    */
    bool HadronPhoton(Cluster * cl,const ATOOLS::Flavour & hf,
                      ATOOLS::Flavour & f1,ATOOLS::Vec4D & p1,
                      ATOOLS::Flavour & f2,ATOOLS::Vec4D & p2) const;

    /*!
      The lightest two-hadron mass of the cluster's content, 0 without one.
    */
    double PairThreshold(Cluster * cl) const;

    //! the helicity amplitude H_{lam1 lam2} from the (L', S') amplitudes
    double HelicityAmplitude(const Channel & ch,const int & lam1,
                             const int & lam2,const double & acut) const;
    bool HelicityDensities(const Channel & C,const double & ct,const double & phi,
                           std::vector<std::complex<double> > & r1,
                           std::vector<std::complex<double> > & r2) const;
    double Recoupling(const Channel & ch,const int & twoS) const;
    /*!
      The channel's state a_M, or the eigenstate at twoM when it has none.
    */
    static std::vector<std::complex<double> > State(const Channel & C);
    /*!
      The angular amplitude f_lam(theta, phi) = sum_M a_M e^{i M phi}
      d^J_{M lam}(theta) of the state a_M at helicity 2lam.
    */
    static std::complex<double> Angular(const std::vector<std::complex<double> > & a,
                                        const int & twoJ,const int & twolam,
                                        const double & theta,const double & phi);
    /*!
      cos(theta) and phi from |f_lam(theta, phi)|^2 at the drawn helicity, by
      hit-or-miss on the sphere against the bound (sum_M |a_M|)^2.
    */
    void DrawAngles(const std::vector<std::complex<double> > & a,const int & twoJ,
                    const int & twolam,double & ct,double & phi) const;
    /*!
      The direction of hadron 1, (theta, phi) on the cluster's triad, the
      canonical axes without one.
    */
    ATOOLS::Vec3D DecayDirection(Cluster * cl,const double & ct,const double & phi,
                                 ATOOLS::Vec3D & e1,ATOOLS::Vec3D & e2,
                                 ATOOLS::Vec3D & e3) const;
    int    DrawHelicities(const Channel & C,int & lam1,int & lam2);
    //! the two hadrons' spin density matrices of the last decay, in the
    //! canonical event basis; invalid when the decay made none
    void LastDensities(Spin_Density & r1,Spin_Density & r2) const
    { r1 = m_rho1; r2 = m_rho2; }
    /*!
      The two hadrons' density matrices at the drawn direction.  The pair
      is in the pure state A_{lam1 lam2} = H_{lam1 lam2} f_{lam1-lam2}(theta,
      phi), f the angular amplitude of the cluster's state (Angular), and
      tracing out the partner gives each one's matrix in its Jacob-Wick
      helicity frame: hadron 1 along dir with x along R(phi,theta,0) x,
      hadron 2 along -dir, rotated by pi about y, with the phases
      (-1)^{j2-lam2}.  The frames are carried from the cluster frame to the
      event frame's canonical axes (Spin_Transport) and the matrices rotated
      there.
    */
    void Densities(const Channel & C,const double & ct,const double & phi,
                   const ATOOLS::Vec3D & dir,
                   const ATOOLS::Vec3D & e1,const ATOOLS::Vec3D & e2,
                   const ATOOLS::Vec3D & e3,const ATOOLS::Vec4D & p1,
                   const ATOOLS::Vec4D & p2,const ATOOLS::Vec4D & P);
    const Multiplet_Table & Table() const { return *p_table; }
  };
}
#endif
