#ifndef SPINDLE_Decays_Cluster_To_Hadron_Cluster_H
#define SPINDLE_Decays_Cluster_To_Hadron_Cluster_H

#include "SPINDLE++/Tools/Cluster.H"
#include "SPINDLE++/Tools/Cluster_Spin.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Single_Transitions.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include <list>
#include <vector>

namespace SPINDLE {
  /*!
    The decay of a cluster above its critical mass into a hadron and a
    lighter cluster, C -> h C'.

    The critical mass is m_crit = m_low + delta, m_low the lightest two
    hadrons of the cluster's content and delta = decay_delta, or
    decay_delta_heavy with c or b.  A cluster above it decays into h C', and
    C' is offered the same decay again, pass after pass up to
    decay_maxdepth; what ends below m_crit is left to the two-body decays.

    One end of C, chosen by decay_end, takes a popped flavour x into h; the
    other end and xbar form C'.  In C's rest frame h takes the light-cone
    fraction z of the end's axis, inside the window where C' still reaches
    its own lightest two hadrons.  z comes from z^2 + (1-z)^2 in the window
    (decay_z 0), or from two steps, a gluon from 1/z_g split by
    z^2 + (1-z)^2, the flavour left in C' taking zeta = z z_g of the end's
    light cone: the gluon cut at z_g >= 2 m_x/e+ (decay_z 1), or zeta cut
    at zeta >= m_x/e+ with the gluon uncut (decay_z 2).  h may take a
    transverse momentum (decay_kt).  C' is opened back to back along the
    end's axis in its own rest frame and gets its quantum numbers from
    Cluster_Spin; the spins of the end and of a 3P0 pair along that axis
    give an S-wave meson its spin state (Spins).  C' takes its total J' from
    its own geometry, as formation does (Cluster_Spin): the relative orbital
    angular momentum of h and C', which the model does not follow, carries
    the difference to the parent's J.
  */
  class Cluster_To_Hadron_Cluster {
  private:
    //! one popped flavour and species, its z window and weight
    struct Candidate {
      ATOOLS::Flavour popped, partner, hadron;
      //! the hadron's z window, the cut (on z_g for decay_z 1, on zeta for
      //! decay_z 2) and the zeta window
      double zlo, zhi, zg, zea, zeb, weight;
      //! the floor R of C', its lightest two-hadron mass
      double rem;
    };
    Single_Transitions * p_stransitions;
    Double_Transitions * p_dtransitions;
    std::vector<ATOOLS::Flavour> m_flavs;
    Cluster_Spin m_spin;
    //! the hadrons' quantum numbers, for SWave; not owned, may be NULL
    Multiplet_Table * p_table;
    //! decay_z: 0 the splitting function in the window, 1 two steps, a
    //! gluon from 1/z_g split by z^2 + (1-z)^2, cut on z_g, 2 the same cut
    //! on zeta
    int    m_zmode;
    //! decay_kt: 0 none, 1 Gaussian of width decay_kt_width, 2 dk^2/(k^2 +
    //! decay_kt_width^2) up to decay_kt_max, per step, in GeV
    int    m_kt;
    double m_ktwidth, m_ktmax;
    //! decay_kt_scaling: 0 fixed, 1 width and maximum times sqrt(M/M_0),
    //! M the decaying cluster's mass and M_0 = decay_kt_m0 in GeV
    int    m_ktscaling;
    double m_ktm0;
    //! decay_end: 0 inside_out, 1 random, 2 weighted, 3 weighted when an
    //! end is heavy, random otherwise
    int    m_endmode;
    //! spin_recoil_rotation, for the other end's spin when it moves
    bool   m_spinrot;
    //! formation_scale Lambda, for E/max(m, Lambda)
    double m_lambda;
    //! the event's total momentum, in whose rest frame the ends' Lorentz
    //! factors are taken; the lab without it
    ATOOLS::Vec4D m_event;
    //! decay_delta, decay_delta_heavy, decay_trials, decay_maxdepth
    double m_delta, m_deltaheavy;
    size_t m_maxtrials, m_maxdepth;

    /*!
      The end whose flavour goes into the hadron, by decay_end: the one that
      hadronises first, either at 50/50, the slower with probability
      gamma_fast/(gamma_0 + gamma_1), or that when an end carries c or b
      and 50/50 otherwise.
    */
    size_t HadronEnd(Cluster * cl) const;

    /*!
      An end's effective Lorentz factor E/max(m, Lambda) in the event's
      rest frame: the smaller, the earlier it hadronises.
    */
    double Gamma(const Proto_Particle * p) const;

    /*!
      The z window of a hadron of mass m from a cluster of mass M, C' at
      least R; false if it is closed.
    */
    static bool Window(const double & M,const double & m,const double & R,
                       double & zlo,double & zhi);

    /*!
      A candidate's weight in z: the splitting function's integral over its
      window, or g's over its zeta window.
    */
    double Measure(const Candidate & c) const;

    /*!
      A candidate by its weight; the list's size if none has any.
    */
    static size_t Pick(const std::vector<Candidate> & cands);

    /*!
      The two-step density g(zeta) of zeta = z z_g with the gluon's cut zc,
      and its antiderivative.
    */
    static double Two(const double & ze,const double & zc);
    static double G(const double & ze,const double & zc);

    /*!
      The hadron's light-cone fraction for a candidate, s the end's share
      of the cluster's.
    */
    double DrawZ(const Candidate & c,const double & s) const;

    /*!
      The end's light-cone momentum in the cluster's rest frame and its
      share of the cluster's.
    */
    void EndShare(Cluster * cl,const Proto_Particle * end,double & s,
                  double & eplus) const;

    /*!
      A candidate's cut and zeta window, from its z window, the end's share
      s and light-cone momentum eplus.
    */
    void ZetaWindow(Candidate & c,const double & s,const double & eplus) const;

    /*!
      Every popped flavour and species the end can make a hadron with while
      the other end is left a valid C', with its window and weight.
    */
    std::vector<Candidate> Candidates(const Proto_Particle * end,
                                      const Proto_Particle * other,
                                      const double & M,const double & s,
                                      const double & eplus) const;

    /*!
      C' with momentum pr opened into its daughter (mass md) and the other
      end (mo), back to back along n in its rest frame; false below md + mo.
    */
    static bool Open(const ATOOLS::Vec4D & pr,const ATOOLS::Vec3D & n,
                     const double & md,const double & mo,ATOOLS::Vec4D & pd,
                     ATOOLS::Vec4D & po);

    /*!
      The end's spin projection (twice) along n: +1 or -1.
    */
    int EndProjection(Proto_Particle * end,const ATOOLS::Vec3D & n) const;

    /*!
      The hadron's and the daughter's spin states from the end's and the
      popped pair's, along the end's direction n in the rest frame of the
      decaying cluster cl, carried to each particle's canonical frame.
    */
    void Spins(Cluster * cl,Proto_Particle * end,Proto_Particle * hadron,
               Proto_Particle * daughter,const Candidate & c) const;

    /*!
      An S-wave meson of a quark end and a popped quark: the hadrons whose
      spin is coupled from the end's and the popped partner's.  Read from
      the hadron's table entry (L = 0, ground radial state); without a
      table, from the code's digits.
    */
    bool SWave(const Proto_Particle * end,const Candidate & c) const;


    /*!
      A vector's pure state |1, m> along n, twice m = m2, as its density
      matrix.
    */
    static void SetVector(Proto_Particle * hadron,const ATOOLS::Vec3D & n,
                          const int & m2);

    /*!
      The decay into the analysis: z, kT, the cluster's x if it carries b,
      the hadron's origin and the decaying cluster's mass.
    */
    void Record(Cluster * cl,Proto_Particle * hadron,const double & z,
                const ATOOLS::Vec3D & kt) const;

    /*!
      The hadron and the two constituents of C' for a drawn candidate and z,
      in the cluster's rest frame, then boosted back.
    */
    bool Build(Cluster * cl,Proto_Particle * end,Proto_Particle * other,
               const Candidate & c,const double & z,const ATOOLS::Vec3D & k,
               Proto_Particle * & hadron,Proto_Particle * & daughter) const;

    /*!
      The hadron's transverse momentum with decay_kt: one step, or for the
      two-step z the gluon's emission and its split.
    */
    ATOOLS::Vec3D HadronKT(Cluster * cl,const Proto_Particle * end,
                           const Candidate & c,const double & z,
                           const double & s) const;

    //! the largest k^2 that keeps C' at its floor
    static double KT2Max(const Candidate & c,const double & z,
                         const double & M);

    //! the pair's share u of the gluon, from u^2 + (1-u)^2 in [lo, hi]
    static double DrawSplitShare(const double & lo,const double & hi);

    //! one step's transverse vector, Gaussian or ~1/k^2, flat azimuth, for
    //! a cluster of mass M
    ATOOLS::Vec3D StepKT(const ATOOLS::Vec3D & n,const double & M) const;

    /*!
      Up to decay_trials attempts at the decay; true if one succeeded.
    */
    bool Decay(Cluster * cl,Cluster_List & out,
               std::list<Proto_Particle *> & hadrons);

    /*!
      The clusters a decay made, from position nc of out on: their
      generation, and their masses and l into the analysis.
    */
    void Mark(Cluster * cl,Cluster_List & out,const size_t & nc) const;
  public:
    Cluster_To_Hadron_Cluster();

    /*!
      Reads the transition tables, the break-up flavours and the settings;
      the multiplet table, not owned, gives the hadrons' L for SWave.
    */
    void Init(Multiplet_Table * table=NULL);

    /*!
      m_low + delta, the heavy margin for c or b; -1 without a two-hadron
      mass.
    */
    double CriticalMass(Cluster * cl) const;

    /*!
      Whether the cluster lies above its critical mass.
    */
    bool AboveCritical(Cluster * cl) const;

    /*!
      The event's total momentum, for the ends' Lorentz factors.
    */
    void SetEvent(const ATOOLS::Vec4D & P) { m_event = P; }

    /*!
      One decay C -> h C': the hadron into hadrons, C' into out, the end
      that went into the hadron deleted.  False, and nothing changed, if no
      flavour and species fits.
    */
    bool DecayOnce(Cluster * cl,std::list<Cluster *> & out,
                   std::list<Proto_Particle *> & hadrons) const;

    /*!
      Every cluster above its critical mass decayed into h C', pass after
      pass; a cluster for which no decay works is left to the two-body
      decays.
    */
    void operator()(std::list<Cluster *> * clusters,
                    std::list<Proto_Particle *> * hadrons);
  };
}
#endif
