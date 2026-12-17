#ifndef SPINDLE_Formation_Singlet_Mass_Shifter_H
#define SPINDLE_Formation_Singlet_Mass_Shifter_H

#include "SPINDLE++/Tools/Singlet_Tools.H"
#include "SPINDLE++/Tools/Mass_Shifter.H"
#include "SPINDLE++/Tools/Single_Transitions.H"
#include <list>
#include <map>
#include <string>
#include <vector>

namespace SPINDLE {
  /*!
    The recoil strategy compensating four-momenta shifts in the massification:
    grouped       (default) every singlet on its own first; the singlets
                  that cannot compensate (M <= sum_i m_i, "dead") are then
		  treated collectively.  If necessary, the nearest "healthy"
		  singlets are added, one at a time, until massification can
		  be achieved.
    democratic    the whole event recoils as one system.  This changes the
                  invariant masses of individual singlets.
    per_singlet   every singlet compensates four-momenta internally,
                  "dead" singlets go to the rescue system.
  */
  enum class Donors { grouped = 0, democratic = 1, per_singlet = 2 };

  /*!
    What is done to a singlet that cannot go on, one name per method; the
    numbers are the analysis' bins.
  */
  enum class Rescue_Method {
    none          = 0,  //!< nothing to do
    annihilate    = 1,  //!< flavour-neutral: two pions, or two photons
    transit       = 2,  //!< one hadron, its mass balanced against donors
    radiate       = 4   //!< one hadron and a photon carrying the surplus
  };

  /*!
    The stage between Singlet_Former and Gluon_Decayer: every parton put on
    its current-mass shell, and the singlets that cannot be rescued.

    It runs in two phases:
    1. shift: every parton onto its current-mass shell, according to Donors;
       a broken momentum or a failed solution ends the event;
    2. rescue: a singlet that stays dead, its mass at or below the sum of
       its partons' masses, cannot reach formation and becomes hadrons:
       - a flavour-neutral one annihilates into two pions, or two photons
         below 2 m_pi, from its own momentum;
       - a flavoured one becomes the lightest hadron of its content: at or
         above the hadron's mass with a photon carrying the surplus, from its
         own momentum, below it with its mass balanced against donor
         singlets (Mass_Shifter::Rebalance).
    Every other singlet goes on to formation, however light; one too light
    for two hadrons ends as a light cluster for the cluster stage.
  */
  class Singlet_Mass_Shifter {
  private:
    std::list<Singlet *>        * p_singlets;
    std::list<Proto_Particle *> * p_hadrons;
    //! the products of the hadron decay that made the blob, if any
    std::list<Proto_Particle *> * p_recoil = nullptr;

    Mass_Shifter          m_shifter;
    //! the hadrons of a content, and the pion the thresholds are measured on
    Single_Transitions  * p_stransitions;
    ATOOLS::Flavour       m_pion;
    double                m_mpi0;
    //! the massification scheme
    Donors                m_donors;
    //! singlet_rescue_donor, the transit's recoil partners:
    //! 0 every other singlet, 1 the nearest that can pay
    int                   m_donor;

    /*!
      Phase 1: massify the partons, i.e. put them onto their mass shells.
      Three options, selected by the scheme m_donors, see above.
      Returns "false" only for a broken momentum or a failed solve,
      ultimately triggering a new event.
    */
    bool ShiftAll();
    /*!
      Each singlet on its own; with the dead ones collected in the list.
    */
    bool ShiftEach(std::list<Singlet *> & dead);
    /*!
      Massification with several singlets acting together as a whole
      ensemble: all singlets for the "democratic" scheme, a group of dead
      singlets and their neighbours for the "grouped" one.
    */
    bool ShiftTogether(const std::list<Singlet *> & singlets);
    /*!
      The dead singlets as a group, grown by the nearest healthy singlet
      until all partons can be put on-shell; if even the whole event cannot
      achieve that, the dead singlets stay dead and go to the rescue.
    */
    void ShiftGroup(const std::list<Singlet *> & dead);

    /*!
      The singlet not in the group with the smallest (P_group + P_j)^2; with
      mh > 0 only one that can pay for a hadron of that mass.
    */
    Singlet * NearestTo(const std::list<Singlet *> & group,
                        const double & mh=-1.) const;

    /*!
      Phase 2: every dead singlet rescued.
    */
    bool RescueAll();
    /*!
      One single rescue; the rescued (resolved) singlet leaves the list.
    */
    bool Rescue(Singlet * s,const Rescue_Method & m);
    /*!
      The singlet, below its lightest hadron's mass, becomes that hadron,
      the momentum compensated through Mass_Shifter::Rebalance by the other
      singlets, and, where they cannot, by them and the recoil donors.
    */
    bool Transit(Singlet * s,std::vector<ATOOLS::Flavour> & fl,
                 std::vector<ATOOLS::Vec4D> & p);
    /*!
      The recoil partners for a transit, as singlet_rescue_donor says: every
      other singlet (0), or the nearest singlet that can solve the momentum
      balance (1).
    */
    std::list<Singlet *> DonorsFor(Singlet * s,const double & mh) const;
    /*!
      The rescue's hadrons into the hadron list, starting at the singlet's
      ends and continuing their lines.
    */
    void MakeHadrons(Singlet * s,const std::vector<ATOOLS::Flavour> & fl,
                     const std::vector<ATOOLS::Vec4D> & p);

    /*!
      Mass squared at or below zero, or mass at or below the sum of the
      partons' current masses: no shift can put the partons on shell.
    */
    static bool Dead(Singlet * s);

    /*!
      True when the ends are a flavour and its antiflavour, or gluons.
    */
    static bool Neutral(Singlet * s);

  public:
    //! the donor scheme by name, for messages
    static std::string ToString(const Donors & d);

    /*!
      Acts on the singlets of the list given, and puts the hadrons a rescue
      makes into the hadron list.
    */
    Singlet_Mass_Shifter(std::list<Singlet *> * singlets,
                         std::list<Proto_Particle *> * hadrons);

    /*!
      The particles that pay a dead singlet's transit when the blob's other
      singlets cannot: the colourless products of the hadron decay that made
      the blob (Recoil_Donors).  NULL or empty for none.
    */
    void SetRecoilDonors(std::list<Proto_Particle *> * donors) {
      p_recoil = donors;
    }

    /*!
      Initialises the shifter, reads massification_donors and
      singlet_rescue_donor, and takes the pion from the transitions.
    */
    void Init();

    /*!
      Which method a singlet gets, without side effects: none unless it is
      dead; then annihilate if flavour-neutral, else radiate at or above
      the lightest hadron's mass and transit below it.
    */
    Rescue_Method Method(Singlet * s) const;

    /*!
      The flavour-neutral exit: two pions, or two photons below 2 m_pi,
      appended to fl and p.
    */
    bool Annihilate(Singlet * s,std::vector<ATOOLS::Flavour> & fl,
                    std::vector<ATOOLS::Vec4D> & p) const;

    /*!
      The flavoured exit with a surplus: the lightest hadron and a photon,
      an isotropic two-body decay of the singlet's own momentum, appended to
      fl and p.
    */
    bool Radiate(Singlet * s,std::vector<ATOOLS::Flavour> & fl,
                 std::vector<ATOOLS::Vec4D> & p) const;

    /*!
      The lightest hadron of the singlet's content, kf_none if there is none.
    */
    ATOOLS::Flavour Hadron(Singlet * s) const;

    /*!
      The two phases: the mass shifts, then the rescue of dead singlets.
    */
    bool operator()();
  };
}
#endif
