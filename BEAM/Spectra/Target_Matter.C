#include "BEAM/Spectra/Target_Matter.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "PDF/Main/PDF_Base.H"

using namespace ATOOLS;
using namespace BEAM;

namespace BEAM { std::string s_last_target_group; }

void Target_Matter::InitPDFs()
{
  for (size_t g = 0; g < m_group_set.size(); ++g) {
    PDF::PDF_Arguments args(Flavour(kf_p_plus), m_ibeam, m_group_set[g], 0);
    PDF::PDF_Base* pdf =
        PDF::PDF_Base::PDF_Getter_Function::GetObject(m_group_set[g], args);
    if (pdf == nullptr)
      THROW(fatal_error, "TARGET_MATTER: could not construct PDF set '" +
                              m_group_set[g] + "'.");
    pdf->SetBounds();
    m_group_pdf[g].reset(pdf);
  }
}

ATOOLS::Flavour Target_Matter::DrawFlavour()
{
  const double r = ran->Get();
  double disc = 0.0;
  m_last = m_probability.size() - 1;
  for (size_t i = 0; i < m_probability.size(); ++i) {
    disc += m_probability[i];
    if (r < disc) { m_last = i; break; }
  }
  s_last_target_group = DrawnGroupName();
  return m_flavour[m_last];
}

PDF::PDF_Base* Target_Matter::DrawnPDF()
{
  const size_t g = m_group[m_last];
  PDF::PDF_Base* pdf = m_group_pdf[g].get();
  PDF::PDF_Id_Maps mapper;
  const Flavour mapflavour =
      m_group_isospin_swap[g] ? m_flavour[m_last] : Flavour(kf_p_plus);
  pdf->SetPartonMap(mapper.GetIdMap(mapflavour));
  return pdf;
}

bool Target_Matter::CalculateWeight(const double, const double)
{
  m_weight = m_true_fraction[m_last] / m_probability[m_last];
  return true;
}

Target_Matter::Target_Matter(const std::vector<double>& true_fraction,
                              const std::vector<double>& probability,
                              const std::vector<ATOOLS::Flavour>& flavour,
                              const std::vector<size_t>& group,
                              const std::vector<std::string>& group_set,
                              const std::vector<bool>& group_isospin_swap,
                              int ibeam, const double& energy,
                              const double& polarisation, const int& dir)
    : Beam_Base(beamspectrum::monochromatic, flavour.front(), energy,
                polarisation, dir),
      m_true_fraction(true_fraction), m_probability(probability),
      m_flavour(flavour), m_group(group), m_group_set(group_set),
      m_group_isospin_swap(group_isospin_swap),
      m_group_pdf(m_group_set.size()), m_ibeam(ibeam), m_last(0)
{
  if (m_flavour.empty())
    THROW(fatal_error, "Target_Matter: no species configured.");
}

Target_Matter::~Target_Matter() = default;

Beam_Base * Target_Matter::Copy()
{
  return new Target_Matter(m_true_fraction, m_probability, m_flavour, m_group,
                            m_group_set, m_group_isospin_swap, m_ibeam,
                            m_energy, m_polarisation, m_dir);
}
