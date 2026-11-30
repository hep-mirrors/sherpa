#ifndef BEAM_Main_Nuflux_Neutrinos_H
#define BEAM_Main_Nuflux_Neutrinos_H

#include "BEAM/Main/Beam_Base.H"
#include <nuflux/nuflux.h>

namespace BEAM {
  class Nuflux_Neutrinos : public Beam_Base {
  private:
    boost::shared_ptr<nuflux::FluxFunction> p_flux;
    nuflux::ParticleType m_ptype;
    double m_coszenith;
    double m_normfactor;
    double m_emin, m_emax;
    double m_xmin, m_xmax;
    void Initialise();
  public:
    Nuflux_Neutrinos(const ATOOLS::Flavour & flav,
                      const double & energy,const int dir);
    Beam_Base     * Copy();
    bool CalculateWeight(const double,const double);
    double Xmin() const { return m_xmin; }
    double Xmax() const { return m_xmax; }
  };
}

#endif
