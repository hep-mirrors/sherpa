#include "METOOLS/HadronCurrents/FormFactors/NStar_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Scalar_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Line_Shapes.H"
#include "ATOOLS/Math/MathTools.H"


using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

F_FP::F_FP(const Flavour & inflav,const vector<Flavour> & outflavs,
	   const double & BR,const bool & pos) :
  Partial_Width_Base(inflav,outflavs,BR), m_pos(pos)
{
  FixPrefactor();
}

const double F_FP::Calculate(const double & s) {
  const double mN(m_decmasses[0]), mP2(m_decmasses2[1]), sq(sqrt(s));
  const double k(sqrt((s-sqr(mN+m_decmasses[1]))*(s-sqr(mN-m_decmasses[1])))/(2.*sq));
  return k/(8.*M_PI*s)*m_prefactor*(sqr(sq+(m_pos?-mN:mN))-mP2);
}

R_FP::R_FP(const Flavour & inflav,const vector<Flavour> & outflavs,
	   const double & BR,const bool & pos) :
  Partial_Width_Base(inflav,outflavs,BR), m_pos(pos)
{
  FixPrefactor();
}

const double R_FP::Calculate(const double & s) {
  const double mN(m_decmasses[0]), sq(sqrt(s));
  const double k(sqrt((s-sqr(mN+m_decmasses[1]))*(s-sqr(mN-m_decmasses[1])))/(2.*sq));
  const double EN((s+sqr(mN)-m_decmasses2[1])/(2.*sq));
  return k/(8.*M_PI*s)*m_prefactor*sqr(k)*(EN+(m_pos?mN:-mN));
}


///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
//
// Below for the N(1440)'s, 1/2+
//
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
// Overall approximate BR's (from PDG, all in %):
// -   N pi           55-75
// -   N pi pi        17-50  (Delta pi, N sigma)
// For the moment I will assume N pi = 65% (read by VA_N_NPi from these channels), split 1:2 by
// isospin (c_pi^2) into N pi0 : N' pi+-, and N pi pi = 35% as a constant
// width above its threshold (Constant_PW, not a dynamical model).
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
N_1440_0_Lineshape::N_1440_0_Lineshape() :
  Total_Width_Base(Flavour(kf_N_1440)) {
  ///////////////////////////////////////////////////////////////////////////////////
  // Declaration of basic flavours and propagators to increase
  // readability
  ///////////////////////////////////////////////////////////////////////////////////
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus), pi_minus(pi_plus.Bar());
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 65%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0 };
  Partial_Width_Base * N2npi = new F_FP(m_inflav,outflavs,0.21667,true);
  m_channels.insert(N2npi);
  outflavs = { p, pi_minus };
  Partial_Width_Base * N2ppi = new F_FP(m_inflav,outflavs,0.43333,true);
  m_channels.insert(N2ppi);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi pi, BR = 35%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0, pi_0 };
  Partial_Width_Base * N2npipi = new Constant_PW(m_inflav,outflavs,0.35);
  m_channels.insert(N2npipi);
}

N_1440_plus_Lineshape::N_1440_plus_Lineshape() :
  Total_Width_Base(Flavour(kf_N_1440_plus)) {
  ///////////////////////////////////////////////////////////////////////////////////
  // Declaration of basic flavours and propagators to increase
  // readability
  ///////////////////////////////////////////////////////////////////////////////////
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus);
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 65%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0 };
  Partial_Width_Base * N2ppi = new F_FP(m_inflav,outflavs,0.21667,true);
  m_channels.insert(N2ppi);
  outflavs = { n, pi_plus };
  Partial_Width_Base * N2npi = new F_FP(m_inflav,outflavs,0.43333,true);
  m_channels.insert(N2npi);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi pi, BR = 35%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0, pi_0 };
  Partial_Width_Base * N2ppipi = new Constant_PW(m_inflav,outflavs,0.35);
  m_channels.insert(N2ppipi);
}


///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
//
// Below for the N(1535)'s, 1/2-
//
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
// Overall approximate BR's (from PDG, all in %):
// -   N pi           32-52
// -   N eta          30-55
// -   N pi pi         4-31
// For the moment I will assume N pi = 42% (read by VA_N_NPi from these channels), split 1:2 by
// isospin into N pi0 : N' pi+-, N eta = 42% (s wave, F_FP, opens at
// 1.486 GeV), and N pi pi = 16% as a constant width (Constant_PW).
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
N_1535_0_Lineshape::N_1535_0_Lineshape() :
  Total_Width_Base(Flavour(kf_N_1535)) {
  ///////////////////////////////////////////////////////////////////////////////////
  // Declaration of basic flavours and propagators to increase
  // readability
  ///////////////////////////////////////////////////////////////////////////////////
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus), pi_minus(pi_plus.Bar()), eta(kf_eta);
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 42%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0 };
  Partial_Width_Base * N2npi = new F_FP(m_inflav,outflavs,0.14,false);
  m_channels.insert(N2npi);
  outflavs = { p, pi_minus };
  Partial_Width_Base * N2ppi = new F_FP(m_inflav,outflavs,0.28,false);
  m_channels.insert(N2ppi);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N eta, BR = 42%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, eta };
  Partial_Width_Base * N2neta = new F_FP(m_inflav,outflavs,0.42,false);
  m_channels.insert(N2neta);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi pi, BR = 16%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0, pi_0 };
  Partial_Width_Base * N2npipi = new Constant_PW(m_inflav,outflavs,0.16);
  m_channels.insert(N2npipi);
}

N_1535_plus_Lineshape::N_1535_plus_Lineshape() :
  Total_Width_Base(Flavour(kf_N_1535_plus)) {
  ///////////////////////////////////////////////////////////////////////////////////
  // Declaration of basic flavours and propagators to increase
  // readability
  ///////////////////////////////////////////////////////////////////////////////////
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus), eta(kf_eta);
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 42%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0 };
  Partial_Width_Base * N2ppi = new F_FP(m_inflav,outflavs,0.14,false);
  m_channels.insert(N2ppi);
  outflavs = { n, pi_plus };
  Partial_Width_Base * N2npi = new F_FP(m_inflav,outflavs,0.28,false);
  m_channels.insert(N2npi);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N eta, BR = 42%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, eta };
  Partial_Width_Base * N2peta = new F_FP(m_inflav,outflavs,0.42,false);
  m_channels.insert(N2peta);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi pi, BR = 16%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0, pi_0 };
  Partial_Width_Base * N2ppipi = new Constant_PW(m_inflav,outflavs,0.16);
  m_channels.insert(N2ppipi);
}


///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
//
// Below for the N(1520)'s, 3/2-
//
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
// Overall approximate BR's (from PDG, all in %):
// -   N pi           55-65
// -   N pi pi        25-35  (Delta pi, N rho, N sigma)
// -   N eta           0.07-0.09
// For the moment I will assume N pi = 60% (read by VA_N_NPi from these
// channels), split 1:2 by isospin into N pi0 : N' pi+- (D wave, R_FP), and
// N pi pi = 40% as a constant width above its threshold (Constant_PW).
///////////////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////////////
N_1520_0_Lineshape::N_1520_0_Lineshape() :
  Total_Width_Base(Flavour(kf_N_1520)) {
  ///////////////////////////////////////////////////////////////////////////////////
  // Declaration of basic flavours and propagators to increase
  // readability
  ///////////////////////////////////////////////////////////////////////////////////
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus), pi_minus(pi_plus.Bar());
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 60%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0 };
  Partial_Width_Base * N2npi = new R_FP(m_inflav,outflavs,0.2,false);
  m_channels.insert(N2npi);
  outflavs = { p, pi_minus };
  Partial_Width_Base * N2ppi = new R_FP(m_inflav,outflavs,0.4,false);
  m_channels.insert(N2ppi);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi pi, BR = 40%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { n, pi_0, pi_0 };
  Partial_Width_Base * N2npipi = new Constant_PW(m_inflav,outflavs,0.4);
  m_channels.insert(N2npipi);
}

N_1520_plus_Lineshape::N_1520_plus_Lineshape() :
  Total_Width_Base(Flavour(kf_N_1520_plus)) {
  ///////////////////////////////////////////////////////////////////////////////////
  // Declaration of basic flavours and propagators to increase
  // readability
  ///////////////////////////////////////////////////////////////////////////////////
  Flavour pi_0(kf_pi), pi_plus(kf_pi_plus);
  Flavour p(kf_p_plus), n(kf_n);
  vector<Flavour> outflavs;
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi, BR = 60%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0 };
  Partial_Width_Base * N2ppi = new R_FP(m_inflav,outflavs,0.2,false);
  m_channels.insert(N2ppi);
  outflavs = { n, pi_plus };
  Partial_Width_Base * N2npi = new R_FP(m_inflav,outflavs,0.4,false);
  m_channels.insert(N2npi);
  ///////////////////////////////////////////////////////////////////////////////////
  // Channel: N pi pi, BR = 40%
  ///////////////////////////////////////////////////////////////////////////////////
  outflavs = { p, pi_0, pi_0 };
  Partial_Width_Base * N2ppipi = new Constant_PW(m_inflav,outflavs,0.4);
  m_channels.insert(N2ppipi);
}
