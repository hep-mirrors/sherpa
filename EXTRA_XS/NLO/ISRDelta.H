// One-loop photonic ISR of l+ l- -> X for any X, relative to the Born, at x = |n.J|^2/|J|^2:
// eq. (virt-isr) of PiPiVirtualPaper.H with cos^2 theta -> x. Used by ISRVirtual.C; checked
// against PiPiVirtualPaper.H and PGammaISR.H by yfs-helpers/lowenergy-virtual/isr/generic-check.
#ifndef ISR_DELTA_H
#define ISR_DELTA_H
#include <utility>
#include "PiPiVirtualPaper.H"
namespace ISRDELTA {
  //! delta_ISR and its 1/eps coefficient at x = cos^2 theta: eq. (virt-isr) of
  //! PiPiVirtualPaper.H (counterterm included)
  inline std::pair<double, double> DeltaISR(double s, double x, double alpha, double ml,
                                     double lam2, bool poles)
  {
    using namespace PIPIPAPER;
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
