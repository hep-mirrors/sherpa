#include "SPINDLE++/Tools/Double_Transitions.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Exception.H"

#include <cmath>
#include "SPINDLE++/Tools/Constituents.H"

using namespace SPINDLE;
using namespace ATOOLS;
using namespace std;

/*!
  FillMap builds the lists and Normalise turns them into probabilities,
  keeping the totals.
*/
Double_Transitions::Double_Transitions(Single_Transitions * singles) :
  m_wtthres(1.e-6)
{
  FillMap(singles);
  Normalise();
}

/*!
  Every pair of single transitions joined by a popped flavour: (a, f) and
  (fbar, b) give the content (a, b) with every product of their hadrons.
*/
void Double_Transitions::FillMap(Single_Transitions * singletransitions) {
  Single_Transition_Map * singles = singletransitions->GetMap();
  for (auto & t1 : *singles) {
    const Flavour popped = t1.first.second;
    for (auto & t2 : *singles) {
      if (t2.first.first!=popped.Bar()) continue;
      const Flavour_Pair pair(t1.first.first,t2.first.second);
      const double weight = PairWeight(popped,pair);
      if (weight<1.e-6) continue;
      if (m_transitions.find(pair)==m_transitions.end())
        m_transitions[pair] = new Double_Transition_List;
      AddPairs(pair,*t1.second,*t2.second,weight);
    }
  }
}

/*!
  The popping weight of popped's antiparticle from the constituents.  The
  heavy-baryon and heavy-strange modifiers are in the hadrons' own weights
  (Multiplet_Constructor::BaryonEnhancement, HeavyEnhancement), which the
  pair's weight multiplies, and do not enter a second time here.
*/
double Double_Transitions::PairWeight(const Flavour & popped,
                                      const Flavour_Pair & pair) const {
  (void)pair;
  return hadpars->GetConstituents()->TotWeight(popped.Bar());
}

/*!
  Products of the two lists' weights with the popping weight; a product
  below m_wtthres is not entered.
*/
void Double_Transitions::AddPairs(const Flavour_Pair & pair,
                                  const Single_Transition_List & l1,
                                  const Single_Transition_List & l2,
                                  const double & weight) {
  for (const auto & h1 : l1)
    for (const auto & h2 : l2) {
      const double wt = weight*h1.second*h2.second;
      if (wt<m_wtthres) continue;
      (*m_transitions[pair])[Flavour_Pair(h1.first,h2.first)] = wt;
    }
}

/*!
  The total Normalise divided out, 0 for a pair it never saw.
*/
double Double_Transitions::Norm(const Flavour_Pair & flavs) {
  std::map<Flavour_Pair,double>::iterator it(m_norms.find(flavs));
  return (it!=m_norms.end()) ? it->second : 0.;
}

/*!
  Each list divided by its sum, which is kept in m_norms; a list summing to
  zero is left as it is.
*/
void Double_Transitions::Normalise() {
  for (Double_Transition_Map::iterator dtmit=m_transitions.begin();
       dtmit!=m_transitions.end();dtmit++) {
    double totweight = 0.;
    for (Double_Transition_List::iterator dtlit=dtmit->second->begin();
	 dtlit!=dtmit->second->end();dtlit++)
      totweight += dtlit->second;
    if (totweight<=0.) continue;      // an empty pair must not divide by zero
    m_norms[dtmit->first] = totweight;   // keep it: RawWeight needs it back
    for (Double_Transition_List::iterator dtlit=dtmit->second->begin();
	 dtlit!=dtmit->second->end();dtlit++)
      dtlit->second /= totweight;
  }
}

/*!
  The normalised entry times its pair's total; 0 for an unknown pair or
  hadron pair.
*/
double Double_Transitions::RawWeight(const Flavour_Pair & flavs,
                                     const Flavour_Pair & hadrons) {
  Double_Transition_Map::iterator it = m_transitions.find(flavs);
  if (it==m_transitions.end() || it->second==NULL) return 0.;
  Double_Transition_List::iterator h = it->second->find(hadrons);
  if (h==it->second->end()) return 0.;
  return h->second*Norm(flavs);
}

/*!
  The lists are owned here.
*/
Double_Transitions::~Double_Transitions() {
  while (!m_transitions.empty()) {
    delete (m_transitions.begin()->second);
    m_transitions.erase(m_transitions.begin());
  }
  m_transitions.clear();
}

/*!
  An unknown pair is a fatal error: every caller asks for a content that
  must have transitions.
*/
Double_Transition_List *
Double_Transitions::operator[](const Flavour_Pair & flavs) {
  if (m_transitions.find(flavs)==m_transitions.end()) {
    msg_Error()<<"Error in "<<METHOD<<"["<<m_transitions.size()<<"] for "
	       <<"["<<flavs.first<<", "<<flavs.second<<"]:\n";
    THROW(fatal_error,"Illegal flavour combination.");
  }
  return m_transitions.find(flavs)->second;
}

/*!
  The lists are ordered heaviest first, so the lightest pair is the last
  entry and the heaviest the first; an unknown pair or an empty list gives
  (kf_none, kf_none).
*/
Flavour_Pair Double_Transitions::
GetLightestTransition(const Flavour_Pair & fpair) {
  Flavour_Pair pair;
  pair.first = pair.second = Flavour(kf_none);
  Double_Transition_Map::iterator dtiter = m_transitions.find(fpair);
  if (dtiter==m_transitions.end())  return pair;
  Double_Transition_List * dtl  = dtiter->second;
  if (dtl->empty()) return pair;
  return (--dtl->end())->first;
}

Flavour_Pair Double_Transitions::
GetHeaviestTransition(const Flavour_Pair & fpair) {
  Flavour_Pair pair;
  pair.first = pair.second = Flavour(kf_none);
  Double_Transition_Map::iterator dtiter = m_transitions.find(fpair);
  if (dtiter==m_transitions.end() || dtiter->second->empty()) return pair;
  return dtiter->second->begin()->first;
}

/*!
  The summed hadron masses of the lightest and the heaviest pair; -1 if
  there is none.
*/
double Double_Transitions::GetLightestMass(const Flavour_Pair & fpair) {
  Flavour_Pair pair = GetLightestTransition(fpair);
  if (pair.first==Flavour(kf_none) || pair.second==Flavour(kf_none)) return -1.;
  return pair.first.HadMass()+pair.second.HadMass();
}

/*!
  The mass the lightest pair -- or the heaviest, if asked and there is one --
  needs for a decay momentum qstar, but at least margin times the lightest
  pair's summed mass; -1 if the content has no pair at all.
*/

double Double_Transitions::GetHeaviestMass(const Flavour_Pair & fpair) {
  Flavour_Pair pair = GetHeaviestTransition(fpair);
  if (pair.first==Flavour(kf_none) || pair.second==Flavour(kf_none)) return -1.;
  return pair.first.HadMass()+pair.second.HadMass();
}

