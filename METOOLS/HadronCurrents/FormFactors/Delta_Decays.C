#include "METOOLS/HadronCurrents/FormFactors/Delta_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/NStar_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Line_Shapes.H"
#include "ATOOLS/Math/MathTools.H"


using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
//
// Below for the Delta(1232)'s, 3/2+
//
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
// Overall approximate BR's (from PDG, all in %):
// -   N pi           99.4
// -   N gamma         0.55-0.65
// I will assume N pi = 100% (N gamma neglected), split by isospin
// (CG_piNR^2 of Isospin.H): Delta+ -> p pi0 : n pi+ = 2:1,
// Delta0 -> n pi0 : p pi- = 2:1; Delta++, Delta- have one channel.
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
Delta_1232_minus_Lineshape::Delta_1232_minus_Lineshape() :
  Total_Width_Base(Flavour(kf_Delta_1232_minus)) {
  Flavour pi_minus(Flavour(kf_pi_plus).Bar()), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 100%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_minus };
  Partial_Width_Base * D2npi = new R_FP(m_inflav,outflavs,1.,true);
  m_channels.insert(D2npi);
}

Delta_1232_0_Lineshape::Delta_1232_0_Lineshape() :
  Total_Width_Base(Flavour(kf_Delta_1232)) {
  Flavour pi_0(kf_pi), pi_minus(Flavour(kf_pi_plus).Bar());
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 100%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0 };
  Partial_Width_Base * D2npi = new R_FP(m_inflav,outflavs,0.66667,true);
  m_channels.insert(D2npi);
  outflavs = { p, pi_minus };
  Partial_Width_Base * D2ppi = new R_FP(m_inflav,outflavs,0.33333,true);
  m_channels.insert(D2ppi);
}

Delta_1232_plus_Lineshape::Delta_1232_plus_Lineshape() :
  Total_Width_Base(Flavour(kf_Delta_1232_plus)) {
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus);
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 100%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0 };
  Partial_Width_Base * D2ppi = new R_FP(m_inflav,outflavs,0.66667,true);
  m_channels.insert(D2ppi);
  outflavs = { n, pi_plus };
  Partial_Width_Base * D2npi = new R_FP(m_inflav,outflavs,0.33333,true);
  m_channels.insert(D2npi);
}

Delta_1232_plus_plus_Lineshape::Delta_1232_plus_plus_Lineshape() :
  Total_Width_Base(Flavour(kf_Delta_1232_plus_plus)) {
  Flavour pi_plus(kf_pi_plus), p(kf_p_plus);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 100%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_plus };
  Partial_Width_Base * D2ppi = new R_FP(m_inflav,outflavs,1.,true);
  m_channels.insert(D2ppi);
}
