// e+ e- -> pi+ pi-: one-loop QED virtual for point-like pions, written out
// exactly as in the paper (paper/overleaf/virtual-2to2.tex, Eqs. (virt-isr),
// (virt-fsr), (virt-ifi) and the field renormalisation constants above them).
// Shared verbatim by Sherpa (EXTRA_XS/NLO/PionPionVirtual.C) and KKMC
// (SRCee/KKpionVirt.cxx); edit the master copy in yfs-helpers
// (pion-virtual/virt22/PiPiVirtualPaper.H) and copy it to both.
//
// Conventions (paper Sect. "One-loop corrections for point-like pions"):
//   t = (p_e- - p_pi-)^2, u = (p_e- - p_pi+)^2 = 2 me^2 + 2 mpi^2 - s - t
//   (KKMC's Qf1 is the pi+, so KKMC's own t(e-, Qf1) is this u),
//   alpha = alpha(0), no vacuum polarisation, on-shell field renormalisation,
//   scalar integrals in the LoopTools normalisation, D = 4 - 2 eps kept in the
//   coefficients (the rational terms O(eps) x UV pole are retained).
// Regulators, as LoopTools: lam2 > 0 photon mass (pole = UV only, ~0);
// lam2 = 0 dimensional regularisation, pole = the 1/eps coefficient. The finite
// parts are at LoopTools' current mudim.
// Checked against the generated tables (PiPiVirtualGen.H) and the kernels of
// arXiv:2409.03469: see yfs-helpers pion-virtual/virt22/check_paper_virtual.cc.
#ifndef PIPIPAPER_VIRTUAL_H
#define PIPIPAPER_VIRTUAL_H
#include <cmath>
#include <complex>
#include "clooptools.h"

namespace PIPIPAPER {

  typedef std::complex<double> CX;

  struct Delta {
    double isr = 0., fsr = 0., ifi = 0.;
    double isr_pole = 0., fsr_pole = 0., ifi_pole = 0.;
  };

  struct Master { CX fin = 0., pole = 0., irpole = 0.; };

  //! c0 + c1 eps: a D-dependent coefficient (D = 4 - 2 eps)
  struct Coef { double c0, c1; };
  inline Coef InD(double a, double b) { return {a + 4.*b, -2.*b}; }   // a + b D

  //! c(D) x I: finite c0 I_fin + c1 (UV pole of I); pole c0 x (the whole 1/eps
  //! in dimensional regularisation, the UV pole only with a photon mass)
  inline void Add(const Coef &c, const Master &m, bool photonmass, CX &fin, CX &pole)
  {
    const CX uvpole(photonmass ? m.pole - m.irpole : m.pole);
    fin += c.c0*m.fin + c.c1*uvpole;
    pole += c.c0*uvpole;
  }

  //! evaluate one LoopTools integral under the regulator (lam2 > 0: photon mass).
  //! The 1/eps coefficient is always computed with a photon mass, and in dim. reg.
  //! when the poles are asked for or the integral has a D-dependent coefficient
  //! (needpole): its UV pole times the O(eps) coefficient is a finite rational term.
  template <class F>
  inline Master Eval(F f, double lam2, bool poles, bool needpole = false)
  {
    Master m;
    const double oldl(getlambda());
    clearcache(); setuvdiv(1); setlambda(lam2 > 0. ? lam2 : 0.);
    m.fin = f();
    if (poles || needpole || lam2 > 0.) {
      clearcache(); setlambda(-1.); m.pole = f();
      if (lam2 > 0.) { clearcache(); setuvdiv(0); m.irpole = f(); setuvdiv(1); }
    }
    clearcache(); setlambda(oldl);
    return m;
  }

  /*!
    The paper's delta_ISR, delta_FSR, delta_IFI (counterterms included).
    s, t as above; alpha = alpha(0); me, mpi the masses; lam2 the photon mass
    squared (0: dimensional regularisation); poles: also return the 1/eps
    coefficients (always computed with a photon mass, where they must vanish).
  */
  inline Delta Evaluate(double s, double t, double alpha, double me, double mpi,
                        double lam2, bool poles = true)
  {
    const bool pm(lam2 > 0.);
    const double me2(me*me), m2(mpi*mpi), M2(me2 + m2), u(2.*M2 - s - t);
    const double be(std::sqrt(1. - 4.*me2/s)), bp(std::sqrt(1. - 4.*m2/s));
    const double c((t - u)/(s*be*bp));                       // cos theta(e-, pi-)
    const double K((t - M2)*(u - M2) - s*m2);                // = s^2/4 bp^2 (1 - be^2 c^2)
    const double a2pi(alpha/(2.*M_PI)), a4pi(alpha/(4.*M_PI));

    // ---- scalar integrals (LoopTools argument order)
    const Master A0e   = Eval([&]{ return CX(A0(me2)); }, lam2, poles, true);
    const Master B0se  = Eval([&]{ return CX(B0(s, me2, me2)); }, lam2, poles, true);
    const Master B0me  = Eval([&]{ return CX(B0(me2, 0., me2)); }, lam2, poles, true);
    const Master DB0e  = Eval([&]{ return CX(DB0(me2, me2, 0.)); }, lam2, poles);
    const Master C0eeg = Eval([&]{ return CX(C0(s, me2, me2, me2, me2, 0.)); }, lam2, poles);
    const Master B0sp  = Eval([&]{ return CX(B0(s, m2, m2)); }, lam2, poles);
    const Master B0mp  = Eval([&]{ return CX(B0(m2, 0., m2)); }, lam2, poles);
    const Master DB0p  = Eval([&]{ return CX(DB0(m2, 0., m2)); }, lam2, poles);
    const Master C0ppg = Eval([&]{ return CX(C0(s, m2, m2, m2, m2, 0.)); }, lam2, poles);
    const Master B0s00 = Eval([&]{ return CX(B0(s, 0., 0.)); }, lam2, poles, true);
    const Master C0gge = Eval([&]{ return CX(C0(s, me2, me2, 0., 0., me2)); }, lam2, poles, true);
    const Master C0ggp = Eval([&]{ return CX(C0(s, m2, m2, 0., 0., m2)); }, lam2, poles);
    const Master C0t   = Eval([&]{ return CX(C0(t, me2, m2, m2, me2, 0.)); }, lam2, poles);
    const Master C0u   = Eval([&]{ return CX(C0(me2, m2, u, me2, 0., m2)); }, lam2, poles);
    const Master D0t   = Eval([&]{ return CX(D0(s, me2, t, m2, me2, m2, 0., 0., me2, m2)); }, lam2, poles);
    const Master D0u   = Eval([&]{ return CX(D0(s, me2, u, m2, me2, m2, 0., 0., me2, m2)); }, lam2, poles);

    // ---- field renormalisation constants (rational terms: finite part only)
    auto P = [&](const Master &m) { return pm ? m.pole - m.irpole : m.pole; };
    const CX dZe_fin(a4pi*(1. - A0e.fin/me2 + 4.*me2*DB0e.fin));
    const CX dZe_pole(a4pi*(-P(A0e)/me2 + 4.*me2*P(DB0e)));
    const CX dZp_fin(a4pi*(2.*B0mp.fin + 4.*m2*DB0p.fin));
    const CX dZp_pole(a4pi*(2.*P(B0mp) + 4.*m2*P(DB0p)));

    Delta d;
    // ---- Eq. (virt-isr)
    {
      CX fin(0.), pole(0.);
      const double w((1. - c*c)/(1. - be*be*c*c));
      Add(InD(-4.*c*c/(s*(1. - be*be*c*c)), 2.*c*c/(s*(1. - be*be*c*c))), A0e, pm, fin, pole); // 2(D-2)c^2/(s(1-be^2c^2))
      Add(InD(-5.*w - 2., w), B0se, pm, fin, pole);                                         // (D-5)w - 2
      Add({2. + 2.*w, 0.}, B0me, pm, fin, pole);
      Add({-2.*(s - 2.*me2), 0.}, C0eeg, pm, fin, pole);
      d.isr = (a2pi*fin + 2.*dZe_fin).real();
      d.isr_pole = (a2pi*pole + 2.*dZe_pole).real();
    }
    // ---- Eq. (virt-fsr), the counterterm 2 dZ_pi combined with the loop
    {
      CX fin(0.), pole(0.);
      const double f(1. + bp*bp);
      Add({2.*f/(bp*bp), 0.}, B0mp, pm, fin, pole);
      Add({-2.*f/(bp*bp), 0.}, B0sp, pm, fin, pole);
      Add({-s*f, 0.}, C0ppg, pm, fin, pole);
      Add({4.*m2, 0.}, DB0p, pm, fin, pole);
      d.fsr = (a2pi*fin).real();
      d.fsr_pole = (a2pi*pole).real();
      (void)dZp_fin; (void)dZp_pole;   // = (a/4pi)(2 B0 + 4 m^2 B0'), folded in above
    }
    // ---- Eq. (virt-ifi)
    {
      CX fin(0.), pole(0.);
      const double tu(t - u), pre(s/K);
      const double cb(2.*me2*tu/(s - 4.*me2));                                    // x (D-2)
      Add(InD(-2.*cb, cb), B0me, pm, fin, pole);
      Add(InD(2.*cb, -cb), B0s00, pm, fin, pole);
      Add(InD(tu*(s*s - 4.*s*me2 + 8.*me2*me2)/(s - 4.*me2), -tu*s*me2/(s - 4.*me2)), C0gge, pm, fin, pole); // s^2-(D+4)s me^2+8me^4
      Add({tu*(s - 2.*m2), 0.}, C0ggp, pm, fin, pole);
      Add({2.*(t - me2)*(t - M2), 0.}, C0t, pm, fin, pole);
      Add({-2.*(u - me2)*(u - M2), 0.}, C0u, pm, fin, pole);
      Add({(t - M2)*(2.*(t - M2)*(t - M2) + s*(t - me2)), 0.}, D0t, pm, fin, pole);
      Add({-(u - M2)*(2.*(u - M2)*(u - M2) + s*(u - me2)), 0.}, D0u, pm, fin, pole);
      d.ifi = (a2pi*pre*fin).real();
      d.ifi_pole = (a2pi*pre*pole).real();
    }
    return d;
  }

} // namespace PIPIPAPER
#endif
