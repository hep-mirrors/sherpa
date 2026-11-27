/*!
  \file Dyson_VP.C

  YFS: DYSON_VP - see Dyson_VP.H for the formulas and the scheme bookkeeping.
*/

#include "YFS/Main/Dyson_VP.H"
#include "YFS/Main/YFS_Options.H"
#include "ATOOLS/Org/CXXFLAGS_PACKAGES.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "MODEL/Main/Model_Base.H"

#include <algorithm>
#include <cmath>
#include <sstream>

using namespace YFS;
using namespace ATOOLS;

#ifdef USING__HADALPHAQED
extern "C" {
  // MODEL/Main/hadr5x<version>.f, built with -fdefault-real-8 (see
  // MODEL/Main/Running_AlphaQED.C): E is the signed ENERGY, E < 0 spacelike
  void hadr5x_(double *e, double *st2, double *der, double *errdersta,
               double *errdersys, double *deg, double *errdegsta,
               double *errdegsys);
}
#endif

namespace {

  Settings &Main() { return Settings::GetMainSettings(); }

  //! the configurations of a massless neutral-current 2 -> 2 fermion Born
  enum class nc_config { s_same, s_flip, bhabha_same, bhabha_flip, t_only };

  /*
    The O(alpha) correction to R of a massive fermion pair, in units of alpha/pi
    (the fourth-order vacuum polarisation \cite{Kallen:1955fb}; in the form of
    \cite{Chetyrkin:1996cf} with C_F alpha_s -> alpha), v the fermion velocity:
    rho -> 3/4 for v -> 1 and -> 3 pi^2/4 for v -> 0 (the Sommerfeld factor
    pi^2/(2v) on R_0 = 3v/2).
  */
  double TwoLoopSpectralRho(double oneminusv)
  {
    // 1 - v is the argument: v itself rounds to 1 at the nodes nearest v = 1
    const double u(oneminusv), v(1. - u);
    const double p(u/(2. - u)), lp(log(p));
    const double logs(2.*log(1. - p) + log(1. + p));
    return (3. - v*v)*(1. + v*v)/2.*(2.*DiLog(p) + DiLog(p*p) + lp*logs)
           - v*(3. - v*v)*logs
           - u*(33. - 39.*v - 17.*v*v + 7.*v*v*v)/16.*lp
           + 3.*v*(5. - 3.*v*v)/8.;
  }

  //! The nodes of the dispersion integral of the two-loop lepton loop in v.
  struct Two_Loop_Nodes {
    std::vector<double> omv2;   //!< 1 - v^2 = 4 m^2/s
    std::vector<double> g;      //!< weight * 2 v rho(v)
  };

  //! Gauss-Legendre on (0, 1) mapped to v; the spectral function is evaluated once.
  Two_Loop_Nodes BuildTwoLoopNodes(int n)
  {
    Two_Loop_Nodes nodes;
    for (int i(0); i < n; ++i) {
      // root i of P_n by Newton iteration from the Chebyshev guess
      double z(cos(M_PI*(i + 0.75)/(n + 0.5))), dp(0.);
      for (int it(0); it < 100; ++it) {
        double p0(1.), p1(z);
        for (int k(2); k <= n; ++k) {
          const double pk(((2.*k - 1.)*z*p1 - (k - 1.)*p0)/k);
          p0 = p1; p1 = pk;
        }
        dp = n*(z*p1 - p0)/(z*z - 1.);
        const double dz(p1/dp);
        z -= dz;
        if (std::abs(dz) < 1.e-15) break;
      }
      // v = 1 - y^4 with y on (0, 1): resolves the region v -> 1 that dominates at
      // large |x|/m^2
      const double y(0.5*(1. + z)), wy(1./((1. - z*z)*dp*dp));
      const double u(y*y*y*y), v(1. - u), w(wy*4.*y*y*y);
      nodes.omv2.push_back(u*(2. - u));
      nodes.g.push_back(w*2.*v*TwoLoopSpectralRho(u));
    }
    return nodes;
  }

}


double Dyson_VP::TwoLoopLeptonSpacelike(double T)
{
  /*
    Delta alpha^(2)(x) (alpha/pi)^-2 = (1/3) int_{4m^2}^inf ds/s |x|/(s + |x|) rho(s)
    for x < 0, T = |x|/m^2. With s = 4 m^2/(1 - v^2):
    (T/12) int_0^1 dv 2 v rho(v)/(1 + (T/4)(1 - v^2)).
    Limits: (41/162) T for T -> 0, ln(T)/4 + zeta3 - 5/24 for T -> inf
    (Eq. 6 of \cite{Steinhauser:1998rq}).
  */
  static const Two_Loop_Nodes nodes(BuildTwoLoopNodes(256));
  if (!(T > 0.)) return 0.;
  double sum(0.);
  for (size_t i(0); i < nodes.g.size(); ++i)
    sum += nodes.g[i]/(1. + 0.25*T*nodes.omv2[i]);
  return T/12.*sum;
}


Dyson_VP::Dyson_VP(bool complete) : m_complete(complete)
{
  m_alpha0 = 1./Main()["YFS"]["1/ALPHAQED(0)"].SetDefault(137.03599976).Get<double>();
  const double amodel(MODEL::s_model->ScalarConstant("alpha_QED"));
  m_deltar = 1. - m_alpha0/amodel;
  m_mz = Flavour(kf_Z).Mass();
  m_gz = Flavour(kf_Z).Width();
  m_sw2 = MODEL::s_model->ComplexConstant("csin2_thetaW");
  m_alphas = 0.118;
  m_twoloop = (Main()["YFS"]["DYSON_VP_LEPTONS"].Get<dysonvpleptons::code>()
               == dysonvpleptons::two_loop);
#ifndef USING__HADALPHAQED
  THROW(fatal_error, "YFS: DYSON_VP needs the hadronic Delta alpha of hadr5x"
        " (SHERPA_ENABLE_ALPHAQEDHAD).");
#endif
  rpa->gen.AddCitation(1, "The Dyson-resummed vacuum polarisation of YFS: DYSON_VP takes the hadronic"
                       " Delta alpha from hadr5x \\cite{Jegerlehner:2017zsb}.");
  if (m_twoloop)
    rpa->gen.AddCitation(1, "The two-loop leptonic Delta alpha of YFS: DYSON_VP_LEPTONS two_loop is"
                         " from \\cite{Steinhauser:1998rq} for |q^2| > 100 m^2 and, below that for"
                         " spacelike q^2, from the dispersion integral over the spectral function of"
                         " \\cite{Kallen:1955fb} in the form of \\cite{Chetyrkin:1996cf}.");
}


Complex Dyson_VP::FermionLoop(double x, double m, double nc, double q) const
{
  /*
    (alpha0/3pi) N_c Q^2 G(x), G = 1/3 - (1 + 2m^2/x)[2 + beta ln((beta-1)/(beta+1))],
    beta = sqrt(1 - 4m^2/x), x + i0: the on-shell one-loop fermion
    vacuum polarisation (G -> ln(|x|/m^2) - 5/3 for |x| >> m^2, Im G = -pi
    (1 + 2m^2/x) beta above threshold, G(0) = 0).
  */
  if (x == 0.) return Complex(0., 0.);
  const double r(m*m/x);
  Complex bl;
  if (x < 0.) {                       // spacelike, beta > 1
    const double b(sqrt(1. - 4.*r));
    bl = Complex(b*log((b - 1.)/(b + 1.)), 0.);
  }
  else if (4.*r < 1.) {               // timelike above threshold, 0 < beta < 1
    const double b(sqrt(1. - 4.*r));
    bl = b*Complex(log((1. - b)/(1. + b)), M_PI);
  }
  else {                              // timelike below threshold, beta = i b
    const double b(sqrt(4.*r - 1.));
    bl = Complex(-2.*b*atan(1./b), 0.);
  }
  const Complex G(1./3. - (1. + 2.*r)*(2. + bl));
  return m_alpha0/(3.*M_PI)*nc*q*q*G;
}


double Dyson_VP::TwoLoopLepton(double x, double m) const
{
  /*
    The two-loop lepton loop. For |x| > 100 m^2 the expansion Delta alpha^(2) =
    -(alpha/4pi)(alpha/pi) Re Pi^(1), Pi^(1) = 5/6 - 4 zeta3 - L - 12 (m^2/q^2) L,
    L = ln(-q^2/m^2) (eqs. 1, 6 of hep-ph/9803313; its Table 1 is reproduced), the
    real part for either sign of x. Below that, where the expansion fails (the
    muon loop at MUonE |t|), the exact function for spacelike x from the
    dispersion integral over the two-loop spectral function; the two agree to
    0.4% at |x| = 100 m^2. Timelike |x| < 100 m^2 (near the pair threshold) is
    left out.
  */
  const double a(m_alpha0/M_PI);
  if (std::abs(x) < 100.*m*m) return x < 0. ? a*a*TwoLoopLeptonSpacelike(-x/(m*m)) : 0.;
  const double L(log(std::abs(x)/(m*m)));
  return a*a*(0.25*L + 1.2020569031595942 - 5./24. + 3.*(m*m/x)*L);
}


Complex Dyson_VP::Hadronic(double x) const
{
  double re(0.);
#ifdef USING__HADALPHAQED
  double e(x < 0. ? -sqrt(-x) : sqrt(x)), st2(0.23153);
  double errsta, errsys, deg, degsta, degsys;
  hadr5x_(&e, &st2, &re, &errsta, &errsys, &deg, &degsta, &degsys);
#endif
  // Im Delta alpha_had = -(alpha0/3) R(s), perturbative R of the open quarks
  double im(0.);
  if (x > 0.) {
    const double E(sqrt(x));
    double rq(0.);
    if (E > 0.3)  rq += 3.*(4./9. + 1./9. + 1./9.);
    if (E > 3.0)  rq += 3.*4./9.;
    if (E > 10.5) rq += 3.*1./9.;
    im = -m_alpha0/3.*rq*(1. + m_alphas/M_PI);
  }
  return Complex(re, im);
}


Complex Dyson_VP::DeltaAlpha(double x) const
{
  Complex pi(Hadronic(x));
  for (kf_code kf : {kf_e, kf_mu, kf_tau}) {
    pi += FermionLoop(x, Flavour(kf).Mass(true), 1., 1.);
    if (m_twoloop) pi += TwoLoopLepton(x, Flavour(kf).Mass(true));
  }
  pi += FermionLoop(x, Flavour(kf_t).Mass(true), 3., 2./3.);
  return pi;
}


Complex Dyson_VP::DysonFactor(double x) const
{
  const Complex pi(DeltaAlpha(x));
  const Complex all((1. - m_deltar)/(1. - pi) - 1.);
  return m_complete ? all : all - (pi - m_deltar);
}


Complex Dyson_VP::ZCoupling(const Flavour &f, int l) const
{
  // e^2 units: L (l = -1) (T3 - Q sw^2)/(sw cw), R (l = +1) -Q sw^2/(sw cw);
  // f the particle, so an antiparticle line passes the particle's coupling
  const Complex swcw(sqrt(m_sw2*(1. - m_sw2)));
  const double Q(f.IsAnti() ? -f.Charge() : f.Charge());
  const double T3(f.IsAnti() ? -f.IsoWeak() : f.IsoWeak());
  return (l < 0 ? T3 - Q*m_sw2 : -Q*m_sw2)/swcw;
}


Complex VP_Factors::Share(int l1, int l2, int l3, int l4) const
{
  for (const VP_Helicity &h : hel)
    if (h.l[0] == l1 && h.l[1] == l2 && h.l[2] == l3 && h.l[3] == l4) return h.r;
  return rbar;
}


namespace {

  bool DifferentChargedLeptons(const Flavour &a, const Flavour &b)
  {
    return a.IsLepton() && b.IsLepton() && a.Charge() != 0. && b.Charge() != 0.
           && a.Kfcode() != b.Kfcode();
  }

  //! The legs of a b -> a b gamma (outgoing legs in any order), -1 if it is not one.
  struct Radiative_Legs {
    int a = -1, b = -1, photon = -1;
    bool Found() const { return a >= 0 && b >= 0 && photon >= 0; }
  };

  Radiative_Legs FindRadiativeLegs(const Flavour_Vector &fl)
  {
    Radiative_Legs legs;
    if (fl.size() != 5 || !DifferentChargedLeptons(fl[0], fl[1])) return legs;
    for (int i(2); i < 5; ++i) {
      if (fl[i].IsPhoton() && legs.photon < 0) legs.photon = i;
      else if (fl[i] == fl[0] && legs.a < 0) legs.a = i;
      else if (fl[i] == fl[1] && legs.b < 0) legs.b = i;
    }
    return legs;
  }

  //! the eikonal current of one fermion line radiating the photon k
  Vec4D LineCurrent(double charge, const Vec4D &in, const Vec4D &out, const Vec4D &k)
  {
    return charge*(out/(out*k) - in/(in*k));
  }

}


VP_Factors Dyson_VP::RadiativeLeptonScattering(const Flavour_Vector &fl,
                                               const Vec4D_Vector &p) const
{
  /*
    a b -> a b gamma with two different charged leptons. A photon radiated off
    line b leaves the exchanged photon at t_a = (p_a - p_a')^2, one radiated off
    line a leaves it at t_b = (p_b - p_b')^2. The two amplitudes are not available
    separately here, so their shares are taken from the eikonal form
    M ~ J_b M_0(t_a) + J_a M_0(t_b), M_0(t) ~ 1/t, J the eikonal current of a line:
    w_b = (c_b^2 + c_a c_b)/(c_a + c_b)^2 with c_b = J_b/t_a, c_a = J_a/t_b (the
    interference shared equally, w_b limited to [0, 1]). The factor is
    r = w_b D(t_a) + (1 - w_b) D(t_b). It is exact in the soft limit and in the
    limits collinear to either line, and a model for hard wide-angle photons,
    where the two virtualities differ most.
  */
  VP_Factors out;
  const Radiative_Legs legs(FindRadiativeLegs(fl));
  if (!legs.Found() || p.size() < 5) return out;
  const Vec4D &k(p[legs.photon]);
  const double ta((p[0] - p[legs.a]).Abs2()), tb((p[1] - p[legs.b]).Abs2());
  if (!(ta < 0.) || !(tb < 0.)) return out;
  const Vec4D ca(LineCurrent(fl[0].Charge(), p[0], p[legs.a], k)/tb);
  const Vec4D cb(LineCurrent(fl[1].Charge(), p[1], p[legs.b], k)/ta);
  const double total((ca + cb).Abs2());
  double wb(total != 0. ? (cb.Abs2() + ca*cb)/total : 0.5);
  if (IsBad(wb)) wb = 0.5;
  wb = std::min(1., std::max(0., wb));
  out.t = ta;
  out.s = (p[0] + p[1]).Abs2();
  out.Dt = wb*DysonFactor(ta) + (1. - wb)*DysonFactor(tb);
  out.rbar = out.Dt;
  out.v2 = std::norm(1. + out.Dt) - 1.;
  out.ok = true;
  return out;
}


VP_Factors Dyson_VP::Factors(const Flavour_Vector &fl, const Vec4D_Vector &p) const
{
  VP_Factors out;
  if (fl.size() == 5) return RadiativeLeptonScattering(fl, p);
  if (fl.size() != 4 || p.size() < 4) return out;
  /*
    Two different charged leptons in t-channel scattering, a b -> a b (mu e, tau e,
    either charge): one photon in the t channel, so every helicity gets r = D(t)
    at the Born's t = (p_a - p_a')^2. The Z exchange is left undressed only to
    O(Pi |t|/M_Z^2): the whole Born is treated as photon exchange.
  */
  if (fl[2] == fl[0] && fl[3] == fl[1] && fl[0].IsLepton() && fl[1].IsLepton()
      && fl[0].Charge() != 0. && fl[1].Charge() != 0.
      && fl[0].Kfcode() != fl[1].Kfcode()) {
    out.t = (p[0] - p[2]).Abs2();
    out.s = (p[0] + p[1]).Abs2();
    out.Dt = DysonFactor(out.t);
    out.rbar = out.Dt;
    out.v2 = std::norm(1. + out.Dt) - 1.;
    out.ok = true;
    return out;
  }
  const Flavour &e(fl[0]), &f(fl[2]);
  // one neutral-current pair: e- e+ -> f fbar (particle first in each pair)
  if (!e.IsLepton() || e.Charge() == 0. || e.IsAnti() || fl[1] != e.Bar() ||
      f.IsAnti() || fl[3] != f.Bar() || !f.IsFermion()) return out;
  const bool bhabha(f == e);
  const double Qe(e.Charge()), Qf(f.Charge());
  out.s = (p[0] + p[1]).Abs2();
  out.t = (p[0] - p[2]).Abs2();
  const double u((p[0] - p[3]).Abs2());
  out.Ds = DysonFactor(out.s);
  out.Dt = bhabha ? DysonFactor(out.t) : Complex(0., 0.);
  const Complex pzs(1./Complex(out.s - m_mz*m_mz, m_gz*m_mz));
  const Complex pzt(1./Complex(out.t - m_mz*m_mz, m_gz*m_mz));
  auto Fs = [&](int le, int lf, bool photon) {
    return photon ? Complex(Qe*Qf/out.s, 0.)
                  : Qe*Qf/out.s + ZCoupling(e, le)*ZCoupling(f, lf)*pzs; };
  auto Ft = [&](int le, int lep, bool photon) {
    return photon ? Complex(Qe*Qe/out.t, 0.)
                  : Qe*Qe/out.t + ZCoupling(e, le)*ZCoupling(e, lep)*pzt; };
  double norm(0.);
  for (int l1 : {-1, 1}) for (int l2 : {-1, 1}) for (int l3 : {-1, 1}) for (int l4 : {-1, 1}) {
    Complex A(0., 0.), Ag(0., 0.);
    double kin(0.);
    if (l2 == -l1 && l4 == -l3) {
      // s channel, e-(l1) e+(-l1) -> f(l3) fbar(-l3); Bhabha adds the t
      // channel when the e- keeps its helicity (both lines conserve it)
      kin = (l3 == l1 ? u : out.t);
      A  = Fs(l1, l3, false);
      Ag = out.Ds*Fs(l1, l3, true);
      if (bhabha && l3 == l1) { A += Ft(l1, l1, false); Ag += out.Dt*Ft(l1, l1, true); }
    }
    else if (bhabha && l2 == l1 && l3 == l1 && l4 == l2) {
      // t channel only: e-(l1) -> e-(l1), e+(l1) -> e+(l1)
      kin = out.s;
      A  = Ft(l1, -l1, false);
      Ag = out.Dt*Ft(l1, -l1, true);
    }
    else continue;
    VP_Helicity h;
    h.l[0] = l1; h.l[1] = l2; h.l[2] = l3; h.l[3] = l4;
    h.w = kin*kin*std::norm(A);
    h.r = std::abs(A) > 0. ? Ag/A : Complex(0., 0.);
    norm += h.w;
    out.hel.push_back(h);
  }
  if (!(norm > 0.)) return VP_Factors();
  for (VP_Helicity &h : out.hel) {
    h.w /= norm;
    out.rbar += h.w*h.r;
    out.v2   += h.w*(std::norm(1. + h.r) - 1.);
  }
  out.ok = true;
  return out;
}


std::string Dyson_VP::Describe() const
{
  std::ostringstream o;
  const Complex pz(DeltaAlpha(m_mz*m_mz)), p250(DeltaAlpha(250.*250.)),
                pt(DeltaAlpha(-10.));
  o<<(m_complete ? "complete (provider without the photon self-energy)"
                  : "resummed beyond the provider's first order")
   <<"; lepton loops "<<(m_twoloop ? "one + two loop" : "one loop")
   <<"; exact two-loop lepton loop F(T), T = |x|/m^2: F(1e-4)/((41/162) 1e-4) = "
   <<TwoLoopLeptonSpacelike(1.e-4)/(41./162.*1.e-4)<<", F(1e4)/(ln(1e4)/4 + zeta3 - 5/24) = "
   <<TwoLoopLeptonSpacelike(1.e4)/(0.25*log(1.e4) + 1.2020569031595942 - 5./24.)
   <<" (0.99916), F(1) = "<<TwoLoopLeptonSpacelike(1.)<<" (0.218067041), F(12.8) = "
   <<TwoLoopLeptonSpacelike(12.8)<<" (1.154897440), F(100) = "
   <<TwoLoopLeptonSpacelike(100.)<<" (2.013783842)"
   <<"; Pi(-0.001 GeV^2) = "<<DeltaAlpha(-0.001)<<", Pi(-0.1 GeV^2) = "<<DeltaAlpha(-0.1)
   <<"; Delta r = 1 - alpha(0)/alpha_model = "<<m_deltar
   <<"; Pi(M_Z^2) = "<<pz<<", Pi(250^2) = "<<p250<<", Pi(-10 GeV^2) = "<<pt
   <<"; D(M_Z^2) = "<<DysonFactor(m_mz*m_mz)<<", D(250^2) = "
   <<DysonFactor(250.*250.)<<", D(-10) = "<<DysonFactor(-10.);
  return o.str();
}
