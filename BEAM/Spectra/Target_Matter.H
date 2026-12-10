#ifndef BEAM_Main_Target_Matter_H
#define BEAM_Main_Target_Matter_H

#include "BEAM/Main/Beam_Base.H"
#include <memory>
#include <string>
#include <vector>

namespace BEAM {
  class Target_Matter : public Beam_Base {
  private:
    std::vector<double> m_true_fraction;
    std::vector<double> m_probability;
    std::vector<ATOOLS::Flavour> m_flavour;
    std::vector<size_t> m_group;

    std::vector<std::string> m_group_set;
    std::vector<bool> m_group_isospin_swap;
    std::vector<std::unique_ptr<PDF::PDF_Base>> m_group_pdf;

    int m_ibeam;
    size_t m_last;

  public:
    Target_Matter(const std::vector<double>& true_fraction,
                  const std::vector<double>& probability,
                  const std::vector<ATOOLS::Flavour>& flavour,
                  const std::vector<size_t>& group,
                  const std::vector<std::string>& group_set,
                  const std::vector<bool>& group_isospin_swap,
                  int ibeam, const double& energy, const double& polarisation,
                  const int& dir);
    ~Target_Matter();

    Beam_Base * Copy();
    ATOOLS::Flavour Remnant() { return ATOOLS::Flavour(kf_none); }
    bool CalculateWeight(const double, const double);

    bool IsMultiSpecies() const { return true; }
    ATOOLS::Flavour DrawFlavour();
    PDF::PDF_Base * DrawnPDF();
    void InitPDFs();

    const std::string& DrawnGroupName() const { return m_group_set[m_group[m_last]]; }
  };
}
#endif
