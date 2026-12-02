// One-loop photonic ISR of l+ l- -> X for any X, relative to the Born, at x = |n.J|^2/|J|^2.
// Used by ISRVirtual.C.
#ifndef ISR_DELTA_H
#define ISR_DELTA_H
#include <cmath>
#include <complex>
#include <utility>
#include "clooptools.h"
namespace ISRDELTA {

  typedef std::complex<double> CX;

  struct Master { CX fin = 0., pole = 0., irpole = 0.; };

  //! c0 + c1 eps: a coefficient in D = 4 - 2 eps
  struct Coef { double c0, c1; };
  inline Coef InD(double a, double b) { return {a + 4.*b, -2.*b}; }

  inline void Add(const Coef &c, const Master &m, bool photonmass, CX &fin, CX &pole)
  {
    const CX uvpole(photonmass ? m.pole - m.irpole : m.pole);
    fin += c.c0*m.fin + c.c1*uvpole;
    pole += c.c0*uvpole;
  }

  //! one LoopTools integral under the regulator (lam2 > 0: photon mass)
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

  //! delta_ISR and its 1/eps coefficient, counterterm included
  inline std::pair<double, double> DeltaISR(double s, double x, double alpha, double ml,
                                     double lam2, bool poles)
  {
    const bool pm(lam2 > 0.);
    const double ml2(ml * ml), be2(1. - 4. * ml2 / s);
    const double a2pi(alpha / (2. * M_PI)), a4pi(alpha / (4. * M_PI));
    const Master A0e  = Eval([&]{ return CX(A0(ml2)); }, lam2, poles, true);
    const Master B0se = Eval([&]{ return CX(B0(s, ml2, ml2)); }, lam2, poles, true);
    const Master B0me = Eval([&]{ return CX(B0(ml2, 0., ml2)); }, lam2, poles, true);
    const Master DB0e = Eval([&]{ return CX(DB0(ml2, ml2, 0.)); }, lam2, poles);
    const Master C0eeg = Eval([&]{ return CX(C0(s, ml2, ml2, ml2, ml2, 0.)); }, lam2, poles);
    auto P = [&](const Master& m) { return pm ? m.pole - m.irpole : m.pole; };
    const CX dZe_fin(a4pi * (1. - A0e.fin / ml2 + 4. * ml2 * DB0e.fin));
    const CX dZe_pole(a4pi * (-P(A0e) / ml2 + 4. * ml2 * P(DB0e)));
    CX fin(0.), pole(0.);
    const double w((1. - x) / (1. - be2 * x));
    Add(InD(-4. * x / (s * (1. - be2 * x)), 2. * x / (s * (1. - be2 * x))), A0e, pm, fin, pole);
    Add(InD(-5. * w - 2., w), B0se, pm, fin, pole);
    Add({2. + 2. * w, 0.}, B0me, pm, fin, pole);
    Add({-2. * (s - 2. * ml2), 0.}, C0eeg, pm, fin, pole);
    return {(a2pi * fin + 2. * dZe_fin).real(), (a2pi * pole + 2. * dZe_pole).real()};
  }
}
#endif
