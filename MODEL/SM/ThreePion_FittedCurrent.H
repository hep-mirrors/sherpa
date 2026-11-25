#ifndef MODEL_SM_ThreePion_FittedCurrent_H
#define MODEL_SM_ThreePion_FittedCurrent_H

#include "METOOLS/FormFactors/Propagator.H"
#include <memory>
#include <string>

namespace METOOLS {

  /*!
    THREE_PION_FORM_FACTOR: Current, which gamma* -> pi+ pi- pi0 current the
    hep-ph/0512180 eq. (10), with
      BW_V    = M^2/(M^2 - q^2 - i M Gamma), constant width, at the fitted
                masses and widths of omega(782), phi(1020), omega' =
                omega(1375) and omega'' = omega(1631);
      H_k     = the rho_k line shape summed over the three pion pairs, all plus:
                the neutral rho at s_+-, the charged one at s_+0 and s_-0;
      rho(770)  Gounaris-Sakurai with the imaginary part M Gamma(s)
                (GounarisSakuraiM of the fitting branch), M = 0.77,
                Gamma = 0.1507, pi+ mass 0.13957;
      rho(1450), rho(1700)
                M^2/(M^2 - s - i sqrt(s) Gamma(s)) with the running width of
                the line-shape registry (METOOLS/FormFactors/Rho_Decays.C, the
                same code as on the fitting branch).
    Beyond eq. (10) the isoscalar factors can carry further constant-width
    poles (Fit keys):
      G       omega'' on the rho(1450) product (omega(1650) -> rho(1450) pi,
              arXiv:2110.00520), a real number or [Re, Im];
      Extra   a list of isoscalar poles {Name, Mass, Width, rho(770), rho(1450),
              rho(1700)}, each rho key the complex coupling [Re, Im] (or a real
              number) of the pole on that product, e.g. the excited omega near
              2.1 GeV of arXiv:2401.14711.
    Every factor stays a sum of Breit-Wigners.
    Without a Fit block the current is the built-in fit to the e+e- -> pi+ pi-
    pi0 data between 0.62 and 3 GeV: eq. (10) with E = 0, rho-omega mixing, G
    and two Extra poles near 2.07 and 1.65 GeV. A Fit block replaces it: the
    couplings and pole masses and widths it leaves out take the built-in
    values, while RhoOmegaMixing, G and Extra are off unless it gives them.
  */
  class Fitted_ThreePion_Current {
  public:
    //! the three products of hep-ph/0512180 eq. (10), named by their rho
    enum class Tower { rho770 = 0, rho1450 = 1, rho1700 = 2 };

    //! THREE_PION_FORM_FACTOR: Current: Fitted (true) or LowEnergy (false)
    static bool Selected();
    static Fitted_ThreePion_Current & Instance();
    ~Fitted_ThreePion_Current();

    Propagator_Base * NewIsoscalar(const Tower & k,const Complex & scale) const;
    Complex RhoLineShape(const Tower & k,const bool & charged,const double & s);
    Complex operator()(const double & q2,const double & spm,
                       const double & sp0,const double & sm0);

    std::string Describe() const;

    Fitted_ThreePion_Current(const Fitted_ThreePion_Current &) = delete;
    Fitted_ThreePion_Current & operator=(const Fitted_ThreePion_Current &) = delete;
  private:
    Fitted_ThreePion_Current();
    struct Impl;
    std::unique_ptr<Impl> p_impl;
  };

}

#endif
