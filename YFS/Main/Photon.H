#ifndef YFS_Tools_Photon_H
#define YFS_Tools_Photon_H

#include "YFS/Main/Dipole.H"

#include <vector>

namespace YFS {

  class Photon {
  public:
    Photon() = default;
    Photon(const ATOOLS::Vec4D &k, const Dipole *dip) : m_k(k), p_dipole(dip) {}

    // -- kinematics ---------------------------------------------------------
    const ATOOLS::Vec4D &K() const { return m_k; }
    ATOOLS::Vec4D       &K()       { return m_k; }
    double E() const { return m_k[0]; }

    // -- origin -------------------------------------------------------------
    const Dipole *Dip() const { return p_dipole; }
    bool IsISR() const { return p_dipole->m_type == dipoletype::initial; }
    bool IsFSR() const { return p_dipole->m_type == dipoletype::final;   }

    // -- generation record --------------------------------------------------
    double m_scale   = 1.;

    double m_beta10    = 0.;
    double m_beta11    = 0.;

    double beta10() const { return m_beta10; }
    double beta11() const { return m_beta11; }

  private:
    ATOOLS::Vec4D  m_k;
    const Dipole  *p_dipole = nullptr;
  };

  typedef std::vector<Photon> Photon_Vector;

}// end of namespace YFS

#endif
