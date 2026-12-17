#ifndef SPINDLE_Decays_Cluster_Fission_H
#define SPINDLE_Decays_Cluster_Fission_H

#include "SPINDLE++/Tools/Cluster.H"
#include "SPINDLE++/Tools/Cluster_Spin.H"
#include "SPINDLE++/Tools/Single_Transitions.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include <list>
#include <vector>

namespace SPINDLE {
  /*!
    Fission of heavy clusters, by peeling.

    A cluster above its critical mass m_crit = m_low + delta must split,
    m_low the lightest way its content can become two hadrons, delta =
    fission_delta, or fission_delta_heavy with c or b.  It sheds a hadron h,
    and the remainder C' is offered to fission again, the passes repeating to
    fission_maxdepth.

    The peeling end, the one with the smaller E/max(m, Lambda) in the event's
    rest frame, takes a popped flavour x into h; the other
    end and the flavour left over form C'.  In the cluster's rest frame h
    takes the light-cone fraction z, confined to the window in which C'
    reaches its lightest two-hadron mass.  z comes from
    z^2 + (1-z)^2 in the window (peel_z 0), or from two steps, a gluon from
    1/z_g split by z^2 + (1-z)^2, the flavour left in the remainder taking
    zeta = z z_g of the end's light cone: with the gluon cut at
    z_g >= 2 m_x/e+ (peel_z 1), or with zeta itself cut at zeta >= m_x/e+ and
    the gluon uncut (peel_z 2).  h moves along the end's axis, and C' is
    opened back to back along it in its own rest frame and gets its quantum
    numbers from Cluster_Spin.  The spins of the end and a 3P0 pair along the
    end give an S-wave meson its spin state (Spins).
  */
  class Cluster_Fission {
  private:
    //! one popped flavour and species, its z window and weight
    struct Candidate {
      ATOOLS::Flavour popped, partner, hadron;
      //! the hadron's z window, the cut (on z_g for peel_z 1, on zeta for
      //! peel_z 2) and the zeta window
      double zlo, zhi, zg, zea, zeb, weight;
      //! the remainder's floor R, its lightest two-hadron mass
      double rem;
    };
    Single_Transitions * p_stransitions;
    Double_Transitions * p_dtransitions;
    std::vector<ATOOLS::Flavour> m_flavs;
    Cluster_Spin m_spin;
    //! peel_z: 0 the splitting function in the window, 1 two steps, a gluon
    //! from 1/z_g split by z^2 + (1-z)^2, cut on z_g, 2 the same cut on zeta
    int  m_zmode;
    //! peel_kt: 0 none, 1 Gaussian of width peel_kt_width, 2 dk^2/(k^2 +
    //! peel_kt_width^2) up to peel_kt_max, per step, in GeV
    int    m_kt;
    double m_ktwidth, m_ktmax;
    //! peel_end: 0 inside_out, 1 random, 2 weighted
    int    m_endmode;

    //! spin_recoil_rotation, for the other end's spin when it moves
    bool m_spinrot;

    //! formation_scale Lambda, for E/max(m, Lambda)
    double m_lambda;
    //! the event's total momentum, whose rest frame inside-out is judged in,
    //! the lab without it
    ATOOLS::Vec4D m_event;
    //! fission_delta, fission_delta_heavy, fission_trials, fission_maxdepth
    double m_delta, m_deltaheavy;
    size_t m_maxtrials, m_maxdepth;

    /*!
      The end that peels, by peel_end: the one that hadronises first, either
      at 50/50, or the slower with probability gamma_fast/(gamma_0 + gamma_1).
    */
    size_t PeelingEnd(Cluster * cl) const;

    /*!
      An end's effective Lorentz factor E/max(m, Lambda) in the event's
      rest frame: the smaller, the earlier it hadronises.
    */
    double Gamma(const Proto_Particle * p) const;

    /*!
      The z window of a hadron of mass m off a cluster of mass M, the
      remainder at least R; false if it is closed.
    */
    static bool Window(const double & M,const double & m,const double & R,
                       double & zlo,double & zhi);

    /*!
      The candidate's weight in z: the splitting function's integral over
      its window, or g's over its zeta window.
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
      The hadron's light-cone fraction for a candidate, s the emitter's
      share of the cluster's.
    */
    double DrawZ(const Candidate & c,const double & s) const;

    /*!
      The emitter's light-cone momentum in the cluster's rest frame and its
      share of the cluster's.
    */
    void EmitterShare(Cluster * cl,const Proto_Particle * end,double & s,
                      double & eplus) const;

    /*!
      A candidate's cut and zeta window, from its z window, the end's share
      s and light-cone momentum eplus.
    */
    void ZetaWindow(Candidate & c,const double & s,const double & eplus) const;

    /*!
      Every popped flavour and species the end can make with the other end
      left a valid remainder, with its window and weight.
    */
    std::vector<Candidate> Candidates(const Proto_Particle * end,
                                      const Proto_Particle * other,
                                      const double & M,const double & s,
                                      const double & eplus) const;

    /*!
      The remainder pr opened into its daughter (mass md) and the other end
      (mo), back to back along n in its rest frame; false below md + mo.
    */
    static bool Open(const ATOOLS::Vec4D & pr,const ATOOLS::Vec3D & n,
                     const double & md,const double & mo,ATOOLS::Vec4D & pd,
                     ATOOLS::Vec4D & po);

    /*!
      The peeled end's spin projection (twice) along n: +1 or -1.
    */
    int EndProjection(Proto_Particle * end,const ATOOLS::Vec3D & n) const;

    /*!
      The peeled hadron's and the daughter's spin states from the end's and
      the popped pair's.
    */
    void Spins(Proto_Particle * end,Proto_Particle * hadron,
               Proto_Particle * daughter,const Candidate & c) const;

    /*!
      An S-wave meson of a quark end and a popped quark: the hadrons whose
      spin is coupled from the end's and the popped partner's.
    */
    static bool SWave(const Proto_Particle * end,const Candidate & c);

    /*!
      A vector's pure state |1, m> along n, twice m = m2, as its density
      matrix.
    */
    static void SetVector(Proto_Particle * hadron,const ATOOLS::Vec3D & n,
                          const int & m2);

    /*!
      The analysis of a peel: z, the cluster's x if it carries b, and the
      peeled hadron's origin.
    */
    void Record(Cluster * cl,Proto_Particle * hadron,const double & z,
                const ATOOLS::Vec3D & kt) const;

    /*!
      The hadron and the remainder's two constituents for a drawn candidate
      and z, in the cluster's rest frame, then boosted back.
    */
    bool Build(Cluster * cl,Proto_Particle * end,Proto_Particle * other,
               const Candidate & c,const double & z,const ATOOLS::Vec3D & k,
               Proto_Particle * & hadron,Proto_Particle * & daughter) const;

    /*!
      The peeled hadron's transverse momentum with peel_kt, in two steps for
      the two-step peels: the gluon's emission and its split, each Gaussian.
    */
    ATOOLS::Vec3D PeelKT(Cluster * cl,const Proto_Particle * end,
                         const Candidate & c,const double & z,
                         const double & s) const;

    //! the largest k^2 that keeps the remainder at its floor
    static double KT2Max(const Candidate & c,const double & z,
                         const double & M);

    //! the pair's share u of the gluon, from u^2 + (1-u)^2 in [lo, hi]
    static double DrawSplitShare(const double & lo,const double & hi);

    //! one step's transverse vector, Gaussian or ~1/k^2, flat azimuth
    ATOOLS::Vec3D StepKT(const ATOOLS::Vec3D & n) const;

    /*!
      Up to fission_trials attempts to peel a hadron off the cluster; true
      if one succeeded.
    */
    bool Peel(Cluster * cl,Cluster_List & out,
              std::list<Proto_Particle *> & hadrons);

    /*!
      What a fission made from position nc of out on: its generation, and
      the analysis' masses and l.
    */
    void Mark(Cluster * cl,Cluster_List & out,const size_t & nc) const;
  public:
    Cluster_Fission();

    /*!
      Reads the transition tables, the break-up flavours and the settings.
    */
    void Init();

    /*!
      m_low + delta, the heavy margin for c or b; -1 without a two-hadron
      mass.
    */
    double CriticalMass(Cluster * cl) const;

    /*!
      Whether the cluster lies above its critical mass.
    */
    bool NeedsFission(Cluster * cl) const;

    /*!
      The event's total momentum, for the inside-out choice of the end.
    */
    void SetEvent(const ATOOLS::Vec4D & P) { m_event = P; }

    /*!
      Peel one hadron off the cluster: the hadron into hadrons, the remainder
      into out, the peeled end deleted.  False, and nothing changed, if no
      flavour and species fits.
    */
    bool PeelOnce(Cluster * cl,std::list<Cluster *> & out,
                  std::list<Proto_Particle *> & hadrons) const;

    /*!
      Every cluster above its critical mass peeled, pass after pass; a
      cluster no peel works for is left to its decay.
    */
    void operator()(std::list<Cluster *> * clusters,
                    std::list<Proto_Particle *> * hadrons);
  };
}
#endif
