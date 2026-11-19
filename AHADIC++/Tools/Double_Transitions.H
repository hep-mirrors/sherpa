#ifndef AHADIC_Tools_Double_Transitions_H
#define AHADIC_Tools_Double_Transitions_H

#include "AHADIC++/Tools/Single_Transitions.H"
#include "ATOOLS/Org/Message.H"


namespace AHADIC {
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

  typedef std::map<Flavour_Pair,std::vector<double>,
  		   Flavour_Pair_Sorting_Mass>         Double_Transition_List;

  typedef std::map<Flavour_Pair,
		   Double_Transition_List *>          Double_Transition_Map;
  
  class Hadronisation_Reweighting;

  class Double_Transitions {
  private:
    Double_Transition_Map m_transitions;
    double m_wtthres;
    std::vector<double> m_charm_strange_modifier, m_beauty_strange_modifier;
    std::vector<double> m_charm_baryon_modifier, m_beauty_baryon_modifier;

    void FillMap(Single_Transitions * singles,
		 Hadronisation_Reweighting * reweighting);
    void Normalise();
    size_t m_n_soft_variations {0};
  public:
    Double_Transitions(Single_Transitions * singles,
		       Hadronisation_Reweighting * reweighting);
    ~Double_Transitions();
    
    Flavour_Pair             GetLightestTransition(const Flavour_Pair & flavs);
    Flavour_Pair             GetHeaviestTransition(const Flavour_Pair & flavs);
    double                   GetLightestMass(const Flavour_Pair & flavs);
    double                   GetHeaviestMass(const Flavour_Pair & flavs);
    Double_Transition_Map  * GetTransitions() { return &m_transitions; }
    Double_Transition_List * operator[](const Flavour_Pair & flavs);
    void                     Print(const bool& full=false);
  };
}
#endif
