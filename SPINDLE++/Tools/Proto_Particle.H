#ifndef SPINDLE_Tools_Proto_Particle_H
#define SPINDLE_Tools_Proto_Particle_H

#include "SPINDLE++/Tools/Spin_State.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Math/Vector.H"
#include <vector>

namespace SPINDLE {
  /*!
    A parton or hadron as SPINDLE++ handles it: flavour, momentum, current
    mass, the production point -- the centre of a wavepacket -- with its
    spread, the production scale, two flags, and its spin state.
  */
  class Proto_Particle {
  private:
    ATOOLS::Flavour m_flav;
    ATOOLS::Vec4D   m_momentum, m_position;
    //! leading: a quark from the parton shower; beam: a beam particle.
    bool            m_isleading, m_isbeam;
    //! the kinematic mass the particle is put on
    double          m_curmass;
    //! the squared scale it was produced at, from the shower or the split
    //! that made it; <= 0 if unknown
    double          m_tprod;
    /*!
      The variance per component of the particle's position: its position is
      the centre of a Gaussian wavepacket of this spread, the uncertainty its
      production leaves.  A particle made at
      another's position adds its own spread to its parent's.
    */
    double          m_xvar;
    Spin_State      m_spin;
  public:
    /*!
      A particle of flavour and momentum, leading or beam if flagged, at the
      origin, with no spread, an unknown production scale and no spin.
    */
    Proto_Particle(const ATOOLS::Flavour & flav=ATOOLS::Flavour(kf_none),
                   const ATOOLS::Vec4D & mom=ATOOLS::Vec4D(0.,0.,0.,0.),
                   bool leading=false,bool beam=false);

    /*!
      Not copyable: a copy must not take over a spin link.
    */
    Proto_Particle(const Proto_Particle &) = delete;
    Proto_Particle & operator=(const Proto_Particle &) = delete;

    /*!
      Breaks any spin link, through the Spin_State's destructor.
    */
    ~Proto_Particle();

    /*!
      The particle's data, as described for the members above.
    */
    const ATOOLS::Flavour & Flavour()     const { return m_flav;     }
    const ATOOLS::Vec4D   & Momentum()    const { return m_momentum; }
    const ATOOLS::Vec4D   & Position()    const { return m_position; }
    bool                    IsLeading()   const { return m_isleading;  }
    bool                    IsBeam()      const { return m_isbeam;  }
    double                  CurrentMass() const { return m_curmass; }
    double                  TProd()       const { return m_tprod; }

    /*!
      Variance per component of the position, around the packet centre.
    */
    double                  SmearVariance() const { return m_xvar; }

    /*!
      The spin state, to read and to change.
    */
    Spin_State            & Spin()              { return m_spin; }
    const Spin_State      & Spin()        const { return m_spin; }

    /*!
      Setting the momentum, position, current mass and production scale.
    */
    void SetMomentum(const ATOOLS::Vec4D & mom)   { m_momentum  = mom; }
    void SetPosition(const ATOOLS::Vec4D & x)     { m_position  = x; }
    void SetCurrentMass(const double & m)         { m_curmass   = m; }
    void SetTProd(const double & t)               { m_tprod     = t; }

    /*!
      A helicity on the direction of the present momentum; ends any link.
    */
    void SetHelicity(const int & h) {
      m_spin.SetHelicity(h,ATOOLS::Vec3D(m_momentum));
    }

    /*!
      The flags of the particles this one continues: leading and/or beam.
    */
    void Inherit(const Proto_Particle * a,const Proto_Particle * b=NULL);

    /*!
      The variance per component of the position.
    */
    void SetSmearVariance(const double & v)       { m_xvar      = v; }

    /*!
      The mean of the parents' positions, those with every component finite;
      the origin if none is.  Where a hadron made of these parents starts.
    */
    static ATOOLS::Vec4D MeanPosition(
      const std::vector<const Proto_Particle *> & parents);
  };

  /*!
    One line: flavour, momentum, mass and rapidity.
  */
  std::ostream & operator<<(std::ostream &,const Proto_Particle &);
}
#endif
