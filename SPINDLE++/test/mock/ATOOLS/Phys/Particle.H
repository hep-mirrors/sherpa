#ifndef MOCK_ATOOLS_Phys_Particle_H
#define MOCK_ATOOLS_Phys_Particle_H
/*!
  The little of ATOOLS::Particle that SPINDLE's headers need to be parsed.

  Production Proto_Particle.H includes ATOOLS/Phys/Particle.H, so any source
  reaching that header could not be syntax-checked without this -- which kept
  Cluster_Classifier.C, a brand-new file, outside the checks on the day it was
  written.  Enough for -fsyntax-only, no more: a harness that linked against it
  would get a particle that knows nothing.
*/
#include <ostream>
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Math/Vector.H"
namespace ATOOLS {
  class Blob;
  /*!
    One definition, here.  Blob.H carried a second, richer Particle of its own,
    so a source that reached both got "redefinition of class Particle" -- the
    same duplicate-in-two-mock-headers trap the transition headers had.  The
    union of the two lives here and Blob.H includes it.
  */
  class Particle {
    Flavour m_flav; Vec4D m_mom, m_pos; double m_t=0.;
    unsigned int m_c1=0, m_c2=0;
    int m_status=1, m_beam=-1;
    Blob * p_prod=nullptr, * p_dec=nullptr;
  public:
    Particle() {}
    Particle(const Flavour & fl,const Vec4D & p=Vec4D())
      : m_flav(fl), m_mom(p) {}
    Particle(int,const Flavour & fl,const Vec4D & p=Vec4D())
      : m_flav(fl), m_mom(p) {}
    Particle(int,const Flavour & fl,const Vec4D & p,char)
      : m_flav(fl), m_mom(p) {}
    const Flavour & Flav()     const { return m_flav; }
    const Vec4D   & Momentum() const { return m_mom; }
    const Vec4D   & XProd()    const { return m_pos; }
    double          tProd()    const { return m_t; }   // scale squared, GeV^2
    char            Info()     const { return ' '; }
    void SetMomentum(const Vec4D & p) { m_mom = p; }
    void SetFlav(const Flavour & f)   { m_flav = f; }
    void SetXProd(const Vec4D & x)    { m_pos = x; }
    void SetTProd(const double & t)   { m_t = t; }
    void SetNumber()                  {}
    // --- colour flow and status, enough for Singlet_Former ---
    unsigned int GetFlow(int i) const { return i==1?m_c1:m_c2; }
    void SetFlow(int i,unsigned int c){ if (i==1) m_c1=c; else m_c2=c; }
    int  Status() const { return m_status; }
    void SetStatus(int s) { m_status = s; }
    int  Beam() const { return m_beam; }
    void SetBeam(int b) { m_beam = b; }
    Blob * ProductionBlob() const { return p_prod; }
    void SetProductionBlob(Blob * b) { p_prod = b; }
    Blob * DecayBlob() const { return p_dec; }
    void SetDecayBlob(Blob * b) { p_dec = b; }
  };
  //! the values are Sherpa's
  namespace part_status { enum code { active=1, decayed=2, fragmented=4 }; }
  inline std::ostream & operator<<(std::ostream & s,const Particle & p) {
    return s<<"Particle["<<p.Flav().Kfcode()<<"]";
  }
}
#endif
