#ifndef SPINDLE_Tools_Single_Transitions_H
#define SPINDLE_Tools_Single_Transitions_H

#include "SPINDLE++/Tools/Wave_Function.H"
#include "SPINDLE++/Tools/Flavour_Tools.H"
#include <cstdlib>
#include <map>

namespace SPINDLE {
  /*!
    Ordering of hadrons: heaviest first, ties broken by the flavour, so each
    hadron has one place in a Single_Transition_List.
  */
  class Flavour_Sorting_Mass {
  public :
    bool operator() (const ATOOLS::Flavour & fl1,
		     const ATOOLS::Flavour & fl2) const {
      if (fl1==fl2) return false;
      if (!ATOOLS::IsEqual(fl1.HadMass(),fl2.HadMass()))
	return fl1.HadMass()>fl2.HadMass();
      return fl1<fl2;
    }
  };

  //! the hadrons a flavour pair can become, with their weights
  typedef std::map<ATOOLS::Flavour,double,Flavour_Sorting_Mass>
  Single_Transition_List;

  //! the lists for all flavour pairs
  typedef std::map<Flavour_Pair,Single_Transition_List *>
  Single_Transition_Map;

  /*!
    Administering the transition probability of a triplet-antitriplet
    pair into a hadron, based on a product of
    - the flavour wave function of the hadron
    - hadron multiplet weight
    - specific hadron modifiers.
  */
  class Single_Transitions {
  private:
    //! the map of all transitions of \f$f_1\bar{f}_2\to h\f$:
    //! indexed by flavour pairs giving lists of possible hadrons and their
    //! static, phase-space independent weights.
    Single_Transition_Map m_transitions;
    //! the mass of the lightest hadron
    double m_lightest;
    //! The per-pair total that Normalise divided out, kept so the raw
    //! weights can be recovered.
    std::map<Flavour_Pair,double> m_norms;

    /*!
      Filling the Single_Transition_Map, by iterating over all allowed
      flavours, quarks and diquarks, organising them in colour singlets
      and then calculating the weights.
    */
    void FillMap(Wave_Functions * wavefunctions);

    /*!
      Calculating the sums of all weights for the transitions of a flavour
      pair into a single hadron and normalising them accordingly, to
      facilitate direct probabilistic treatment.  The sums are stored in
      m_norms.
    */
    void Normalise();
  public:
    /*!
      Builds all transitions from the hadrons' wave functions, and
      normalises them.
    */
    Single_Transitions(Wave_Functions * wavefunctions);

    /*!
      Deletes the lists.
    */
    ~Single_Transitions();

    /*!
      The lightest and the heaviest hadron a flavour pair can become;
      kf_none if the pair has no transitions.
    */
    ATOOLS::Flavour          GetLightestTransition(const Flavour_Pair &);
    ATOOLS::Flavour          GetHeaviestTransition(const Flavour_Pair &);

    /*!
      Their masses.  For a pair without transitions the lightest is minus
      the sum of the two constituent masses, the heaviest -1.
    */
    double                   GetLightestMass(const Flavour_Pair &);
    double                   GetHeaviestMass(const Flavour_Pair &);

    /*!
      The lightest hadron in the full table, over every content.
    */
    double                   LightestHadron();

    /*!
      Returns the map of all possible mappings \f$f_1\bar{f}_2\to h\f$
      for all flavour pairs.
    */
    Single_Transition_Map *  GetMap() { return &m_transitions; }

    /*!
      Returns the list of all possible hadrons \f$f_1\bar{f}_2\to h\f$
      for a given flavour pair.
    */
    Single_Transition_List * operator[](const Flavour_Pair & flavs);

    /*!
      The list for a given flavour pair if one exists, NULL otherwise.
    */
    Single_Transition_List * Known(const Flavour_Pair & flavs);

    /*!
      The total this pair had before normalisation, or 0 if unknown.
    */
    double                   Norm(const Flavour_Pair & flavs);

    /*!
      The un-normalised weight of one outcome: the normalised entry times
      the pair's own total.  Use this when summing over popped flavours.
    */
    double                   RawWeight(const Flavour_Pair & flavs,
				       const ATOOLS::Flavour & hadron);
  };
}
#endif
