#ifndef AMISIC_Perturbative_MI_Integrator_H
#define AMISIC_Perturbative_MI_Integrator_H
#include <array>
#include <vector>

namespace PDF {
  class ISR_Handler;
}

namespace AMISIC {
  class MI_Processes;
  class Matter_Overlap;
}

namespace AMISIC {
  class MI_Integrator {
  private:
    MI_Processes * p_procs;
    double         m_pt2min, m_xmin[2], m_xmax[2];
    double         m_target_acc;
    double         m_yvol, m_y[2], m_x[2];
    double         m_pt2, m_shat, m_that, m_uhat, m_cost, m_b, m_s, m_mass;
    double         m_xsec, m_uncert, m_xsmax, m_xstriggermax;
    std::array<double,2> m_integPoint;
  public:
    explicit MI_Integrator(MI_Processes * procs);
    void   Initialize(PDF::ISR_Handler * isr);
    double operator()(const double & s,Matter_Overlap * mo,const double & b);
    bool   TrialEvent(const double & s,Matter_Overlap * mo);
    bool   MakeKinematics(const double & pt2, const double & s, const double & mass = 0., std::array<double,2> IntegPoint = {-99,-99});
    std::array<double,2>   GenerateIntegrationPoint();

    inline void SetPT2min(const double & pt2min) { m_pt2min = pt2min; }

    inline const double & Integral()    const { return m_xsec; }
    inline const double & Uncertainty() const { return m_uncert; }

    inline const double & SHat() const { return m_shat; }
    inline const double & THat() const { return m_that; }
    inline const double & UHat() const { return m_uhat; }
    inline const double & Yvol() const { return m_yvol; }
    inline const double & PT2()  const { return m_pt2;  }
    inline const double & X(unsigned short int i) const { return m_x[i]; }
    inline const double & Y(unsigned short int i) const { return m_y[i]; }
    inline const std::array<double,2> & GetIntegrationPoint() const{ return m_integPoint; }
  };
}
#endif
