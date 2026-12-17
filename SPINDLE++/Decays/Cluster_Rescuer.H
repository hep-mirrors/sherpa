#ifndef SPINDLE_Decays_Cluster_Rescuer_H
#define SPINDLE_Decays_Cluster_Rescuer_H

#include "SPINDLE++/Decays/Cluster_To_Hadrons.H"
#include <vector>
#include <list>
#include <utility>
#include <string>

namespace SPINDLE {
  class Cluster;

  /*!
    What happens to a cluster that cannot decay: which of the options below
    is tried, in which order, and with which partner.  IsStuck decides which
    clusters borrow a partner's momentum first.
  */
  class Cluster_Rescuer {
  public:
    /*!
      The rescue options of a cluster that cannot decay to two hadrons.  One
      that can become one hadron alone: redistribute to a partner (C -> h),
      C -> h gamma, or borrow to decay.  One that cannot: borrow and transit,
      or annihilate into two mesons or a hadron and a photon.
    */
    enum class Option {
      t_redistribute = 0, t_photon = 1, t_borrow_decay = 2,
      s_annihilate_mesons = 0, s_borrow_transit = 1,
      /*!
        The options of a two-gluon ring too light to split: borrow and split, a
        neutral or a charged hadron pair, or photons.
      */
      g_borrow_split = 0, g_neutral = 1, g_charged = 2, g_photons = 3
    };

  private:
    Cluster_To_Hadrons * p_tohadrons;   //!< Not owned
    //! Not owned; the pair transitions, for the lightest pair a cluster's J
    //! and parity allow (PairMass)
    Double_Transitions * p_dtrans;
    //! Not owned; the transition tables the annihilation routes need
    Single_Transitions * p_strans;
    //! rescue_local_partner: the colour-connected neighbour is preferred
    //! over the heaviest pair
    bool m_localpartner;

  public:
    Cluster_Rescuer();
    /*!
      Stuck: below both the lightest single hadron of its content and the
      lightest hadron pair its J and parity allow, so it cannot become
      anything without a partner's momentum.
    */
    double MesonPairs(Cluster * cl,const ATOOLS::Flavour & a1,
                      const ATOOLS::Flavour & a2,const ATOOLS::Flavour & b1,
                      const ATOOLS::Flavour & b2,
                      std::vector<std::pair<double,std::pair<ATOOLS::Flavour,
                        ATOOLS::Flavour> > > & cand) const;
    ATOOLS::Flavour HeaviestBelow(const Flavour_Pair & res,const double & M) const;
    bool HadronPhoton(std::vector<Cluster *> & live,std::vector<char> & done,
                      const size_t & k,std::list<Proto_Particle *> & hadrons) const;
    bool BorrowDecay(std::vector<Cluster *> & live,std::vector<char> & done,
                     const size_t & k,std::list<Proto_Particle *> & hadrons,
                     bool & borrowed) const;
    bool BorrowSingle(std::vector<Cluster *> & live,std::vector<char> & done,
                      const size_t & k,std::list<Proto_Particle *> & hadrons,
                      bool & borrowed) const;
    bool   IsStuck(Cluster * cl) const;
    double TransitMass(Cluster * cl) const;
    double PairMass(Cluster * cl) const;

    /*!
      Takes the decayer and whether the colour-connected partner is
      preferred, and the transition tables.
    */
    void Init(Cluster_To_Hadrons * tohadrons,const bool & localpartner);

    /*!
      Partners in order of preference: the colour-connected neighbour first
      (m_cluster_list is in chain order and fission inserts daughters in
      place), heavier pair as the tie-break.  Every candidate is kept --
      taking only the best and giving up would leave a residual that could not
      be hadronised at all.  Chain order first, not the heaviest pair, because
      the heaviest pair containing any cluster is the one with the most
      energetic cluster in the event; in a b event every rescue would drain
      the b.
    */
    std::vector<std::pair<double,size_t> >
    Partners(const std::vector<Cluster *> & live,
             const std::vector<char> & done,const size_t & k) const;

    /*!
      Rescue live[k], appending whatever it produces to `hadrons`.  Returns
      false only when nothing worked at all.  `borrowed` reports whether a
      partner's four-momentum was spent.
    */
    bool Rescue(std::vector<Cluster *> & live,std::vector<char> & done,
                const size_t & k,std::list<Proto_Particle *> & hadrons,
                bool & borrowed) const;

  private:
    bool TryTransit(const Option & o,std::vector<Cluster *> & live,
                    std::vector<char> & done,const size_t & k,
                    std::list<Proto_Particle *> & hadrons,bool & borrowed) const;
    bool TryStuck(const Option & o,std::vector<Cluster *> & live,
                  std::vector<char> & done,const size_t & k,
                  std::list<Proto_Particle *> & hadrons,bool & borrowed) const;
    /*!
      One option of the two-gluon branch.  `Pair` makes two particles of the
      given flavours back to back in the cluster rest frame, which is all any
      of the imposed-flavour options need.
    */
    bool TryGluonic(const Option & o,std::vector<Cluster *> & live,
                    std::vector<char> & done,const size_t & k,
                    std::list<Proto_Particle *> & hadrons,bool & borrowed) const;
    bool Pair(Cluster * cl,const ATOOLS::Flavour & f1,
              const ATOOLS::Flavour & f2,
              std::list<Proto_Particle *> & hadrons) const;
    //! both constituents gluons: no flavour content, so its own branch
    static bool TwoGluons(Cluster * cl);
    //! a diquark as its two quarks, from the kf digits
    static bool DiQuarkToQuarks(const ATOOLS::Flavour & di,
                                ATOOLS::Flavour & q1,ATOOLS::Flavour & q2);
    /*!
      (q1 q2)(q3bar q4bar) annihilating to two mesons.  Both crosswise quark
      assignments, every hadron pair the transition tables offer for each, and
      a sample over w1 x w2 x PairWeight -- the wave-function content times q*
      times the Blatt-Weisskopf barriers the cluster's J and parity allow.

      Not simply the lightest pair: that ignores the wave functions and always
      gives the softest outcome, which is exactly the one the barrier
      suppresses hardest.
    */
    bool AnnihilateToMesons(Cluster * cl,
                            std::list<Proto_Particle *> & hadrons) const;
    /*!
      Not two mesons: it annihilates a shared quark and makes the residual
      pair into one hadron plus a photon.  The fallback when no crosswise
      meson assignment fits.
    */
    bool AnnihilateToHadronPhoton(Cluster * cl,
                                  std::list<Proto_Particle *> & hadrons) const;
  public:
  };
}
#endif
