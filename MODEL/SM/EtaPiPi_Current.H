#ifndef MODEL_SM_EtaPiPi_Current_H
#define MODEL_SM_EtaPiPi_Current_H

#include "ATOOLS/Math/MyComplex.H"
#include <iostream>
#include <memory>
#include <string>

namespace METOOLS {

  /*!
    ETA_PI_PI_FORM_FACTOR: Model, which gamma* -> eta pi+ pi- current the
    LowEnergy model uses.
      BaBar2018 - the vector-meson-dominance fit of BaBar, arXiv:1801.02960
                  (default): Model 4 of its Table III, four rho-like states
      Czyz2013  - the current and fit of Czyz, Gunia and Kuhn,
                  arXiv:1306.1985, appendix A
  */
  enum class EtaPiPiModel { babar2018, czyz2013 };
  std::istream & operator>>(std::istream & str,EtaPiPiModel & model);
  std::ostream & operator<<(std::ostream & str,const EtaPiPiModel & model);
  EtaPiPiModel ReadEtaPiPiModel();

  /*!
    The gamma* -> eta pi+ pi- current

      J^mu = eps(mu, p_eta, p_+, p_-) A(q^2; s_+-),

    q^2 the photon virtuality and s_+- the pi+ pi- mass squared, coupled to the
    photon with the bare charge on the contact vertex gamma pi+ pi- eta
    (VPPP_LC.C, form factor "EtaPiPi"). Both models are gamma* -> V -> rho(770)
    eta, rho -> pi+ pi-, and factorise into a production and a rho factor:

    BaBar2018, arXiv:1801.02960 eqs. (1)-(3):
      A = 2 g_rhopipi F(q^2) / (s_+- - m_rho^2 + i sqrt(s_+-) Gamma_rho(s_+-)),
      F(q^2) = sum_V g_V e^{i phi_V} m_V^2 / (q^2 - m_V^2 + i sqrt(q^2) Gamma_V(q^2)),
      Gamma_rho(s) = Gamma_rho (m_rho^2/s) (p_pi(s)/p_pi(m_rho^2))^3, p_pi^2 = s/4 - m_pi^2,
      g_rhopipi^2 = 6 pi m_rho^2 Gamma_rho / p_pi(m_rho^2)^3,
    the running width for the rho(770) term of F as well, constant widths for
    the excited states. This A reproduces the paper's sigma(s) = 4 alpha^2/3
    |F(s)|^2 G(s)/s^{3/2} exactly (the factor 2 g_rhopipi turns the rho -> pi pi
    vertex g eps(mu, Q, p_eta, p_+ - p_-) into the form above). The defaults
    are Model 4 of Table III: rho(770) at PDG (m = 0.77526, Gamma = 0.1491,
    g = 1.7/GeV, phase 0), rho(1450) (1.49, 0.29, 0.46, pi), rho(1700) (1.83,
    0.08, 0.016, 0), rho''' (2.01, 0.42, 0.09, 0).

    Czyz2013, arXiv:1306.1985 appendix A, the chiral (Wess-Zumino-Witten)
    normalisation times a form factor F with F(0; 0) = 1:
      A = 1/(4 sqrt(3) pi^2 f_pi^3) a_0(s_+-) N(q^2),
      N = [a_1(q^2) + e^{i phi'} c' a_2(q^2) + e^{i phi_0} c_0 a_0(q^2)]
          / (1 + e^{i phi'} c' + e^{i phi_0} c_0),
      a_i(s) = m_i^2 / (s - m_i^2 + i sqrt(s) Gamma_i(s)),
      Gamma_0(s) = Gamma_rho(s) above, Gamma_{1,2}(s) = Gamma_i s/m_i^2,
    rho_0 = rho(770) at m = 0.77549, Gamma = 0.1494, rho_1 = rho(1450), rho_2 =
    rho(1700). The paper's Table 2 quotes the fit normalised to the rho_0 term,
    c_1 = 1/c_0, c_2 = c'/c_0, phi_1 = -phi_0, phi_2 = phi' - phi_0; the
    parameters here are the unrounded ones of the authors' implementation, with
    f_pi = 0.0933 GeV (m_1 = 1.47, Gamma_1 = 0.28, m_2 = 1.76, Gamma_2 = 0.35,
    c_0 = -2.600, phi_0 = 5.656, c' = 0.1741, phi' = 1.702).

    In both the pion mass of the rho width is the particle table's pi+ mass.

    Settings, all under ETA_PI_PI_FORM_FACTOR:
      Model: BaBar2018 | Czyz2013
      with BaBar2018, each state replaces any of its defaults:
        rho(770):  {Mass, Width, g}   (also the rho of the pi+ pi- line shape)
        rho(1450), rho(1700), rho''': {Mass, Width, g, Phase}
      g in GeV^-1, Phase in radians.
  */
  class EtaPiPi_Current {
  public:
    //! the one instance, built at first use
    static EtaPiPi_Current & Instance();
    ~EtaPiPi_Current();

    //! A(q^2; s_+-) [GeV^-3]
    Complex operator()(const double & q2,const double & spm) const;
    //! the factor that depends on the photon virtuality: F(q^2) [GeV^-1] for
    //! BaBar2018, N(q^2) for Czyz2013
    Complex Production(const double & q2) const;
    //! the factor that depends on the pi+ pi- mass [GeV^-2]
    Complex RhoFactor(const double & spm) const;

    EtaPiPiModel Model() const;
    std::string Describe() const;

    EtaPiPi_Current(const EtaPiPi_Current &) = delete;
    EtaPiPi_Current & operator=(const EtaPiPi_Current &) = delete;
  private:
    EtaPiPi_Current();
    void ConstructBaBar2018();
    void ConstructCzyz2013();
    struct Impl;
    std::unique_ptr<Impl> p_impl;
  };

}

#endif
