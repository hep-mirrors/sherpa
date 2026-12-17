#ifndef SPINDLE_Tools_Formation_Time_H
#define SPINDLE_Tools_Formation_Time_H

#include "ATOOLS/Math/Vector.H"

namespace SPINDLE {
  class Proto_Particle;

  /*!
    Where a parton forms: its production point moved along its momentum by
    dx = p/Q^2, and the spread of the process that produced it as a Gaussian
    wavepacket.  Q^2 by formation_mode from the production scale t, the mass
    and Lambda = formation_scale; the width c/sqrt(mu^2), c = position_smearing,
    mu^2 by position_smearing_scale, the variance adding the parent's.  Used
    for shower partons and split daughters.
  */
  class Formation_Time {
  private:
    enum FT_Mode  { ft_scale_times_mass  = 0,
                    ft_lambda_times_mass = 1,
                    ft_lambda            = 2,
                    ft_max_scale         = 3 };
    enum Scale    { virtuality_plus_kappa = 0, virtuality = 1, none = 2,
                    system_mass = 3, kappa = 4, kt2_plus_kappa = 5 };
    //! Lambda, the regulating scale in GeV, and its square
    double m_Lambda, m_Lambda2;
    FT_Mode m_FTmode;
    //! the spread: c, kappa, the scale of mu^2
    double   m_c, m_kappa;
    Scale    m_scale;

    //! sigma = c/sqrt(mu^2), 0 if there is no spread
    double Width(const double & t,const double & kt2,const double & s) const;
  public:
    Formation_Time();
    void Init();
    /*!
      Place q: from its parent's position (or, without a parent, its own
      production point) by the formation displacement for production scale t,
      with the parent's variance plus its own for t, the split's kT^2 and the
      system's s; t <= 0 means the scale is unknown.
    */
    void operator()(Proto_Particle * q,const Proto_Particle * parent,
                    const double & t,const double & kt2,
                    const double & s) const;
    //! the formation displacement alone, of momentum p and mass m
    ATOOLS::Vec4D Displacement(const ATOOLS::Vec4D & p,const double & m,
                               const double & t=-1.) const;
    inline const double & Lambda() const { return m_Lambda; }
  };
}
#endif
