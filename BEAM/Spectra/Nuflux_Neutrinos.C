#include "BEAM/Spectra/Nuflux_Neutrinos.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Math/MathTools.H"

using namespace BEAM;
using namespace ATOOLS;

Nuflux_Neutrinos::
Nuflux_Neutrinos(const ATOOLS::Flavour & flav,const double & energy,const int dir) :
  Beam_Base(beamspectrum::neutrinos_nuflux,flav,energy,0,dir),
  m_ptype(nuflux::NuMu), m_coszenith(0.), m_normfactor(1.),
  m_emin(0.), m_emax(0.), m_xmin(0.), m_xmax(1.)
{
  m_on = true;
  Initialise();
}

void Nuflux_Neutrinos::Initialise() {
  const auto& s = Settings::GetMainSettings()["NEUTRINO_BEAM"];

  std::string model = s["Model"].SetDefault("honda2006").Get<std::string>();
  p_flux = nuflux::makeFlux(model);

  m_ptype = static_cast<nuflux::ParticleType>(static_cast<long int>(m_beam));

  m_coszenith = s["CosZenith"].SetDefault(-100.).Get<double>();
  if (m_coszenith<-1. || m_coszenith>1.)
    THROW(fatal_error,"NEUTRINO_BEAM: CosZenith must be set, in [-1,1].");

  m_normfactor = s["Luminosity"].SetDefault(-1.).Get<double>();
  if (m_normfactor<=0.)
    THROW(fatal_error,"NEUTRINO_BEAM: Luminosity must be set (>0) to fix "
	  "the normalisation of the live nuflux evaluation.");

  m_emin = p_flux->getMinEnergy();
  m_emax = p_flux->getMaxEnergy();
  // can be nan if not supported by model
  if (!(m_emin==m_emin)) {
    m_emin = s["EnuMin"].SetDefault(-1.).Get<double>();
    if (m_emin<=0.)
      THROW(fatal_error,"NEUTRINO_BEAM: model '"+model+"' does not provide "
	    "its own minimum energy; EnuMin [GeV] must be set explicitly.");
  }
  if (!(m_emax==m_emax)) {
    m_emax = s["EnuMax"].SetDefault(-1.).Get<double>();
    if (m_emax<=0.)
      THROW(fatal_error,"NEUTRINO_BEAM: model '"+model+"' does not provide "
	    "its own maximum energy; EnuMax [GeV] must be set explicitly.");
  }
  m_xmin = Max(m_emin/m_energy, 0.);
  m_xmax = Min(m_emax/m_energy, 1.);
}

Beam_Base * Nuflux_Neutrinos::Copy() {
  return new Nuflux_Neutrinos(m_beam,m_energy,m_dir);
}

bool Nuflux_Neutrinos::
CalculateWeight(const double x,const double Q2) {
  m_x  = x;
  m_Q2 = Q2;
  double enu = x*m_energy;
  if (enu<m_emin || enu>m_emax) {
    m_weight = 0.;
    return true;
  }
  double flux = p_flux->getFlux(m_ptype, enu, m_coszenith);
  // Cancels the dx=dEnu/m_energy Jacobian from PHASIC's integration over x
  m_weight = m_normfactor * flux * m_energy;
  if (m_weight<0. || IsNan(m_weight)) m_weight = 0.;
  return true;
}
