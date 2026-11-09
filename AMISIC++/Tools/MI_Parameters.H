#ifndef AMISIC_Tools_MI_Parameters_H
#define AMISIC_Tools_MI_Parameters_H

#include <map>
#include <string>
#include <vector>

namespace ATOOLS {
}

namespace AMISIC {
  struct evt_type {
    enum code {
      Perturbative    = 0,
      NonPerturbative = 1,
      Elastic         = 11,
      DiffractiveA    = 12,
      DiffractiveB    = 13,
      DiffractiveAB   = 14,
      QuasiElastic    = 15,
      AllMinimumBias  = 20
    };
  };
  std::ostream &operator<<(std::ostream&, const evt_type::code&);
  std::istream &operator>>(std::istream&, evt_type::code&);

  enum class mitype {
    none          = 0,
    hadron_hadron = 1,
    gamma_hadron  = 2,
    gamma_gamma   = 3
  };

  enum class scale_scheme {
    PT           = 1,
    PT_with_Raps = 2
  };
  std::ostream &operator<<(std::ostream&, const scale_scheme&);
  std::istream &operator>>(std::istream&, scale_scheme&);
  struct two_pions {
    enum code {
      none            = 0,
      rho_only        = 1,
      rho_omega       = 2,
      rho_omega_cont  = 3,
      cont_only       = 4
    };
  };

  class MI_Parameters {
  private:
    double m_pt02ref, m_pt02IR, m_ptmin2ref, m_ptmin2IR;
    std::vector<double> m_pt02ref_variations, m_ptmin2ref_variations, m_eta_variations;
    double m_Sref, m_Scms, m_eta;
    evt_type::code   m_evttype;
    scale_scheme     m_scaleRscheme, m_scaleFscheme;
    two_pions::code  m_twopions;
    std::vector<std::vector<int>> m_triggerflavs;
    std::map<std::string,double> m_parameters;
    std::map<std::string,std::vector<double>> m_parameters_vector;
    std::map<std::string,int>    m_flags;
    std::map<std::string, double> m_efac;
  public:
    MI_Parameters();
    ~MI_Parameters() = default;

    double operator()(const std::string& keyword) const;
    int    operator[](const std::string& keyword) const;
    std::vector<double> GetVariationVector(const std::string& keyword) const;
    double CalculatePT02(const double & s=-1) const;
    double CalculatePT02(const double & s, size_t ivar) const;
    double CalculatePTmin2(const double & s=-1) const;
    double CalculatePTmin2(const double & s, size_t ivar) const;
    double EFac(const std::string &sfk) const;

    const evt_type::code   & GetEvtType()          const { return m_evttype; }
    const scale_scheme     & GetScaleRScheme()     const { return m_scaleRscheme; }
    const scale_scheme     & GetScaleFScheme()     const { return m_scaleFscheme; }
    const two_pions::code  & GetTwoPionTreatment() const { return m_twopions; }
    const std::vector<std::vector<int>> & GetTriggerFlavs()     const { return m_triggerflavs; }
    const std::map<std::string, double> & GetEFac()const { return m_efac;}
  };

  extern const MI_Parameters * mipars;
}
#endif
