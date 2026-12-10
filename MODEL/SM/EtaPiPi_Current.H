#ifndef MODEL_SM_EtaPiPi_Current_H
#define MODEL_SM_EtaPiPi_Current_H

#include "ATOOLS/Math/MyComplex.H"
#include <iostream>
#include <memory>
#include <string>

namespace METOOLS {

  /*!
    ETA_PI_PI_FORM_FACTOR: Model, which functional form of the
    gamma* -> eta pi+ pi- current the LowEnergy model uses.
      Czyz2013  - the form of Czyz, Gunia and Kuhn, arXiv:1306.1985,
                  appendix A: the Wess-Zumino-Witten normalisation times a
                  form factor N with N(0) = 1 (default)
      BaBar2018 - the vector-meson-dominance form of BaBar, arXiv:1801.02960
                  eqs. (1)-(3), whose normalisation at threshold is free
    The parameters of both are our own fit to e+e- -> eta pi+ pi- data, not
    those of the two papers.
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
    the excited states (the paper does not state theirs). This A reproduces
    the paper's sigma(s) = 4 alpha^2/3 |F(s)|^2 G(s)/s^{3/2} exactly (the
    factor 2 g_rhopipi turns the rho -> pi pi vertex g eps(mu, Q, p_eta, p_+ -
    p_-) into the form above).

    Czyz2013, arXiv:1306.1985 appendix A:
      A = Norm/(4 sqrt(3) pi^2 f_pi^3) a_0(s_+-) N(q^2),
      N = [a_0(q^2) + sum_i w_i a_i(q^2)] / (1 + sum_i w_i),
      a_i(s) = m_i^2 / (s - m_i^2 + i sqrt(s) Gamma_i(s)),
      Gamma_0(s) = Gamma_rho(s) above, Gamma_i(s) = Gamma_i s/m_i^2 (i > 0),
    with complex weights w_i = |w_i| e^{i phi_i} relative to the rho(770).
    Norm = 1 is the chiral limit, A(0; 0) = 1/(4 sqrt(3) pi^2 f_pi^3).

    In both the rho(770) is the same state in q^2 and in s_+-, and the pion
    mass of its width is the particle table's pi+ mass.

    Settings, all under ETA_PI_PI_FORM_FACTOR:
      Model: BaBar2018 | Czyz2013
      BaBar2018: { rho(770): {Mass, Width, g},
                   rho(1450), rho(1700), rho''', rho'''': {Mass, Width, g, Phase} }
      Czyz2013:  { f_pi, Norm, rho(770): {Mass, Width},
                   rho(1450), rho(1700), rho''', rho'''':
                     {Mass, Width, Amplitude, Phase} }
      g in GeV^-1, f_pi, masses and widths in GeV, phases in radians. A state
      whose g or Amplitude is 0 is left out.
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
