#include "SPINDLE++/Tools/Single_Transitions.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "SPINDLE++/Tools/Constituents.H"

using namespace SPINDLE;
using namespace ATOOLS;
using namespace std;

/*!
  FillMap builds the lists from the wave functions and Normalise turns them
  into probabilities, keeping the totals.
*/
Single_Transitions::Single_Transitions(Wave_Functions * wavefunctions)
  : m_lightest(-1.)
{
  FillMap(wavefunctions);
  Normalise();
}

/*!
  The lists are owned here.
*/
Single_Transitions::~Single_Transitions()
{
  for (Single_Transition_Map::iterator stiter=m_transitions.begin();
       stiter!=m_transitions.end();stiter++) {
    delete stiter->second;
  }
  m_transitions.clear();
}

/*!
  Go through the wave functions of all hadrons, extract their components
  (Flavour_Pairs) and make a list of all transitions for a single pair,
  consisting of the hadron and its weight: the hadron's multiplet, spin and
  extra weights times the squared amplitude of the component.
*/
void Single_Transitions::FillMap(Wave_Functions * wavefunctions) {
  for (Wave_Functions::iterator wfit=wavefunctions->begin();
       wfit!=wavefunctions->end();wfit++) {
    Flavour hadron = wfit->first;
    double  weight = (wfit->second->MultipletWeight() *
		      wfit->second->SpinWeight() *
		      wfit->second->ExtraWeight());
    if (weight<1.e-6) continue;
    WaveComponents * singlewaves = wfit->second->GetWaves();
    for (WaveComponents::iterator cit=singlewaves->begin();
	 cit!=singlewaves->end();cit++) {
      Flavour_Pair pair = (*cit->first);
      double wt = weight * sqr(cit->second);
      if (m_transitions.find(pair)==m_transitions.end()) {
	m_transitions[pair] = new Single_Transition_List;
      }
      (*m_transitions[pair])[hadron] = wt;
    }
  }
}

/*!
  The total Normalise divided out, 0 for a pair it never saw.
*/
double Single_Transitions::Norm(const Flavour_Pair & flavs) {
  std::map<Flavour_Pair,double>::iterator it(m_norms.find(flavs));
  return (it!=m_norms.end()) ? it->second : 0.;
}

/*!
  Each list divided by its sum, which is kept in m_norms; a list summing to
  zero is left as it is.
*/
void Single_Transitions::Normalise() {
  double totwt;
  for (Single_Transition_Map::iterator stmit=m_transitions.begin();
       stmit!=m_transitions.end();stmit++) {
    totwt = 0.;
    for (Single_Transition_List::iterator stlit=stmit->second->begin();
	 stlit!=stmit->second->end();stlit++) totwt += stlit->second;
    if (totwt<=0.) continue;
    m_norms[stmit->first] = totwt;     // keep it: RawWeight needs it back
    for (Single_Transition_List::iterator stlit=stmit->second->begin();
	 stlit!=stmit->second->end();stlit++) stlit->second/=totwt;
  }
}

/*!
  The normalised entry times its pair's total; 0 for an unknown pair or
  hadron.
*/
double Single_Transitions::RawWeight(const Flavour_Pair & flavs,
                                     const Flavour & hadron) {
  Single_Transition_Map::iterator it = m_transitions.find(flavs);
  if (it==m_transitions.end() || it->second==NULL) return 0.;
  Single_Transition_List::iterator h = it->second->find(hadron);
  if (h==it->second->end()) return 0.;
  return h->second*Norm(flavs);
}

/*!
  The list, or NULL without a message: for callers that ask whether a
  content has transitions at all.
*/
Single_Transition_List *
Single_Transitions::Known(const Flavour_Pair & flavs) {
  Single_Transition_Map::iterator it = m_transitions.find(flavs);
  return (it==m_transitions.end()) ? NULL : it->second;
}

/*!
  The list; an unknown pair is reported and gives NULL.
*/
Single_Transition_List *
Single_Transitions::operator[](const Flavour_Pair & flavs) {
  if (m_transitions.find(flavs)==m_transitions.end()) {
    msg_Error()<<"Error in "<<METHOD<<" for "
	       <<"["<<flavs.first<<", "<<flavs.second<<"]:\n"
	       <<"   Illegal flavour combination, will return 0.\n";
    return 0;
  }
  return m_transitions.find(flavs)->second;
}

/*!
  The lists are ordered heaviest first, so the lightest hadron is the last
  entry and the heaviest the first; an unknown pair or an empty list gives
  kf_none.
*/
Flavour Single_Transitions::GetLightestTransition(const Flavour_Pair & fpair) {
  Single_Transition_Map::iterator stmit = m_transitions.find(fpair);
  if (stmit==m_transitions.end() || stmit->second->empty()) return Flavour(kf_none);
  return stmit->second->rbegin()->first;
}

Flavour Single_Transitions::GetHeaviestTransition(const Flavour_Pair & fpair) {
  Single_Transition_Map::iterator stmit = m_transitions.find(fpair);
  if (stmit==m_transitions.end() || stmit->second->empty()) return Flavour(kf_none);
  return stmit->second->begin()->first;
}

/*!
  The lightest hadron's mass; without one, minus the two constituent
  masses, so the caller still has the content's scale.
*/
double Single_Transitions::GetLightestMass(const Flavour_Pair & fpair) {
  Flavour had = GetLightestTransition(fpair);
  if (had==Flavour(kf_none)) {
    return -(hadpars->GetConstituents()->Mass(fpair.first)+
	     hadpars->GetConstituents()->Mass(fpair.second));
  }
  return had.HadMass();
}

/*!
  The heaviest hadron's mass; -1 if there is none.
*/
double Single_Transitions::GetHeaviestMass(const Flavour_Pair & fpair) {
  Flavour had = GetHeaviestTransition(fpair);
  if (had==Flavour(kf_none)) return -1.;
  return had.HadMass();
}

/*!
  Found once, over every list, and kept in m_lightest.
*/
double Single_Transitions::LightestHadron() {
  if (m_lightest>0.) return m_lightest;
  for (Single_Transition_Map::iterator it=m_transitions.begin();
       it!=m_transitions.end();it++) {
    if (it->second==NULL) continue;
    for (Single_Transition_List::iterator h=it->second->begin();
         h!=it->second->end();h++)
      if (m_lightest<0. || h->first.HadMass()<m_lightest)
        m_lightest = h->first.HadMass();
  }
  return m_lightest;
}
