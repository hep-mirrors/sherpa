#ifndef SPINDLE_Tools_Double_Transitions_H
#define SPINDLE_Tools_Double_Transitions_H

#include "SPINDLE++/Tools/Single_Transitions.H"
#include <map>

namespace SPINDLE {
  /*!
    Ordering of hadron pairs: heaviest summed mass first, ties broken by the
    flavours, so each pair has one place in a Double_Transition_List.
  */
  class Flavour_Pair_Sorting_Mass {
  public :
    bool operator() (const Flavour_Pair & flpair1,
		     const Flavour_Pair & flpair2) const {
      if (flpair1.first==flpair2.first &&
	  flpair1.second==flpair2.second) return false;
      double m1 = flpair1.first.HadMass()+flpair1.second.HadMass();
      double m2 = flpair2.first.HadMass()+flpair2.second.HadMass();
      if (!ATOOLS::IsEqual(m1,m2)) return m1>m2;
      if (!(flpair1.first==flpair2.first)) return flpair1.first<flpair2.first;
      return flpair1.second<flpair2.second;
    }
  };

  //! the hadron pairs a flavour pair can become, with their weights
  typedef std::map<Flavour_Pair,double,
  		   Flavour_Pair_Sorting_Mass>         Double_Transition_List;

  //! the lists for all flavour pairs
  typedef std::map<Flavour_Pair,
		   Double_Transition_List *>          Double_Transition_Map;

  /*!
    Administering the mapping of a flavour-pair in a colour
    triplet--anti-triplet configuration onto a pair of hadrons.
    Relative probabilities are given by products of:
    - the "popping" weights related to the creation of the additional
      flavour--anti-flavour pair,
    - the respective flavour wave-functions of the two hadrons,
    - their multiplet weights,
    - and some hadron-specific additional weights.
    Some of these weights (wave-functions and hadron-multiplet and specific
    weights) are already encoded in the single transitions.
  */
  class Double_Transitions {
  private:
    //! the map of all transitions of \f$f_1\bar{f}_2\to h_1h_2\f$:
    //! indexed by flavour pairs giving lists of possible hadrons and their
    //! static, phase-space independent weights.
    Double_Transition_Map m_transitions;
    //! minimal weight to keep a hadron pair as viable outcome for the
    //! transition \f$f_1\bar{f}_2\to h_1h_2\f$.
    double m_wtthres;
    //! The per-pair total that Normalise divided out, kept so the raw weights
    //! can be recovered.  The normalised map answers "this pair becomes
    //! which hadrons?".  A caller that sums over popped flavours needs that
    //! rate back from here rather than re-deriving it.
    std::map<Flavour_Pair,double> m_norms;

    /*!
      Iterating over all pairs of Single_Transitions, where the anti-triplet
      of the first flavour pair equals the triplet of the second pair.
      This mimicks the "popping" of this flavour and allows multiplying its
      weight with the Single_Transition weights (i.e. wave function,
      multiplet, and other hadron species weights).  Only weights (and
      hadron pairs) that are larger than some minimal threshold m_wtthres
      are kept.
    */
    void FillMap(Single_Transitions * singles);

    /*!
      The popping weight of the flavour popped for the pair; the heavy
      modifiers are in the hadrons' weights already.
    */
    double PairWeight(const ATOOLS::Flavour & popped,
		      const Flavour_Pair & pair) const;

    /*!
      Every product of a hadron from l1 and one from l2, weighted by weight
      times their own weights, into the pair's list; products below
      m_wtthres are dropped.
    */
    void   AddPairs(const Flavour_Pair & pair,
		    const Single_Transition_List & l1,
                    const Single_Transition_List & l2,const double & weight);

    /*!
      Calculating the sums of all weights for the transitions of a flavour
      pair into hadrons and normalising them accordingly, to facilitate
      direct probabilistic treatment.  The sums are stored in m_norms.
    */
    void Normalise();

  public:
    /*!
      Builds all transitions from the single ones, and normalises them.
    */
    Double_Transitions(Single_Transitions * singles);

    /*!
      Deletes the lists.
    */
    ~Double_Transitions();

    /*!
      The lightest and the heaviest hadron pair a flavour pair can become, by
      summed mass; kf_none if the pair has no transitions.
    */
    Flavour_Pair             GetLightestTransition(const Flavour_Pair & flavs);
    Flavour_Pair             GetHeaviestTransition(const Flavour_Pair & flavs);

    /*!
      The summed masses of those two pairs; -1 if there is none.
    */
    double                   GetLightestMass(const Flavour_Pair & flavs);
    double                   GetHeaviestMass(const Flavour_Pair & flavs);

    /*!
      The list of all transitions into two hadrons for a given flavour pair.
    */
    Double_Transition_List * operator[](const Flavour_Pair & flavs);

    /*!
      The total this pair had before normalisation, or 0 if unknown.
    */
    double                   Norm(const Flavour_Pair & flavs);

    /*!
      The un-normalised weight of one outcome: the normalised entry times the
      pair's own total.  Use this when summing over popped flavours; use
      operator[] when choosing among the outcomes of one fixed pair.
    */
    double                   RawWeight(const Flavour_Pair & flavs,
                                       const Flavour_Pair & hadrons);
  };
}
#endif
