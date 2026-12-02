#ifndef METOOLS_Current_Library_VA_P_P_H
#define METOOLS_Current_Library_VA_P_P_H

#include "METOOLS/HadronCurrents/VA_P_X_Base.H"

namespace METOOLS {
  //////////////////////////////////////////////////////////////////////////
  //
  // D -> P l nu, with P a pseudoscalar (J^P = 0^-): K, pi, eta, eta'.
  //
  // START HERE if you are new to the D-decay currents. This is the
  // simplest member of the VA_P_X family, and every other member
  // (VA_P_S/V/A/T/PP) follows the same pattern. "The note" is
  // charm_semileptonic.tex; equation numbers are those printed in its
  // PDF (see the map in VA_P_X_Base.H).
  //
  // WHAT IS COMPUTED. Take D0(p) -> K-(p_K) e+ nu_e. The amplitude is
  //
  //   M = G_F/sqrt(2) V_cs H_mu L^mu                          (note Sec. 1)
  //
  // with L^mu the lepton current and H^mu the hadronic one. This class
  // returns V_cs H^mu: the CKM element is included, G_F/sqrt(2) is not.
  // A 0^- -> 0^- transition has no axial part (parity), so H^mu is the
  // vector current alone, note Eq. (1):
  //
  //   H^mu = f+(q^2) [P^mu - (Delta/q^2) q^mu] + f0(q^2) (Delta/q^2) q^mu
  //
  //   q = p - p_K   (the four-momentum carried off by the e+ nu pair)
  //   P = p + p_K,  Delta = M_D^2 - m_K^2.
  //
  // f+ and f0 are the two FORM FACTORS. They contain all of the QCD -
  // nothing else in the amplitude is unknown - and they are what the
  // experiments measure and what we tune. Each is one FF_P_X object
  // whose q^2 dependence ("shape") is picked in the run card.
  //
  // WHO DOES WHAT
  //   lepton current L^mu = ubar(nu) gamma^mu (1-gamma_5) v(e+)
  //                                    VA_0_FF (J1 in the Currents block)
  //   G_F/sqrt(2), and H_mu L^mu       Exchange_ME
  //   the Lorentz structure above      VA_P_X_Base::ScalarKernel
  //   the q^2 shapes of f+ and f0      FF_P_X::Value (FormFactors/)
  //   this class                       owns f+ and f0, ties f0(0)=f+(0),
  //                                    multiplies by V_cs
  //   sum over spins, phase space      the decay channel, not METOOLS
  //
  // WHICH PARAMETER MOVES WHICH PART OF THE q^2 SPECTRUM. For a massless
  // charged lepton the rate is
  //
  //   dGamma/dq^2 = G_F^2 |V_cs|^2 / (24 pi^3) * |p_K|^3 * |f+(q^2)|^2,
  //
  // |p_K| being the kaon momentum in the D rest frame. Hence, for e+:
  //   - Only f+ matters. The f0 term is suppressed by m_l^2/q^2, which
  //     is negligible for an electron. For a muon it is visible at low
  //     q^2, which is why D -> K mu nu is where f0 can be probed at all.
  //   - Vcq and Fplus_F0 only ever appear as the product |V_cs| f+(0),
  //     i.e. the overall height. Decay data cannot separate them, which
  //     is why experiments quote "f+(0)|V_cs|". Keep Vcq fixed at the CKM
  //     value and tune Fplus_F0. Never include |V_cs| in both (note Sec.
  //     12.1; CKM_DRESSED: 1 is the switch if F(0) already contains it).
  //   - The remaining Fplus_ keys set the SHAPE: how fast f+ rises from
  //     q^2 = 0 to q^2_max = (M_D - m_K)^2. The |p_K|^3 factor empties
  //     the top of the spectrum, so the shape is pinned mostly by the
  //     low and middle q^2 bins.
  //
  // RUN-CARD KEYS (J2 block): Indices: [D, P]; Vcq; Fplus_SHAPE plus the
  // keys of that shape; Fzero_SHAPE plus its keys; TIE_FZERO; and the
  // common keys of VA_P_X_Base::ReadCommonParameters. Shape numbers and
  // their keys are listed in FF_P_X.H. Every key is prefixed by the form
  // factor it belongs to, so f+ and f0 never share a parameter.
  //
  //////////////////////////////////////////////////////////////////////////
  class VA_P_P : public VA_P_X_Base {
  private:
    FF_P_X * p_fplus, * p_fzero;
    bool     m_tiefzero;   ///< impose f0(0)=f+(0) (on by default)
  public:
    VA_P_P(const ATOOLS::Flavour_Vector& flavs,
           const std::vector<int>& indices,
           const std::string& name);
    ~VA_P_P() {}
    void Calc(const ATOOLS::Vec4D_Vector& moms, bool anti);
    void SetModelParameters(struct GeneralModel model);
  };
}

#endif
