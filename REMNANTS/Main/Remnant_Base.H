#ifndef REMNANTS_Main_Remnant_Base_H
#define REMNANTS_Main_Remnant_Base_H

#include "REMNANTS/Tools/Form_Factor.H"
#include "BEAM/Main/Beam_Base.H"
#include "ATOOLS/Phys/Particle_List.H"
#include "ATOOLS/Phys/Blob.H"
#include <vector>

namespace ATOOLS { class Poincare; }
namespace BEAM { class Beam_Base; }

namespace REMNANTS {
  struct rtp {
    enum code {
      none   = 0,
      intact = 1,
      lepton = 2,
      hadron = 3,
      photon = 4,
      pomeron = 5,
      reggeon = 6
    };
  };

  std::ostream &operator<<(std::ostream &ostr,rtp::code code);
}

namespace REMNANTS {
  typedef std::list<ATOOLS::Flavour> FlavourList;

  class Colour_Generator;

  class Remnant_Base {
  protected:
    ATOOLS::Flavour    m_beamflav;
    rtp::code          m_type;
    size_t             m_beam, m_tag;
    BEAM::Beam_Base  * p_beam;
    Form_Factor      * p_ff;
    ATOOLS::Blob     * p_beamblob;
    ATOOLS::Vec4D      m_position;
    ATOOLS::Part_List  m_extracted, m_spectators;

    // Frame of the remnant-breakup window, set only by the Frame_Guard
    // bracketing Remnant_Handler::MakeBeamBlobs.  While set, the incoming
    // momentum is read in this frame, consistent with the blob contents.
    const ATOOLS::Poincare* p_window{nullptr};

    double m_scale2, m_GluonMinEnergy;

    rtp::code                 FixType(ATOOLS::Flavour& flav);
    virtual ATOOLS::Particle* MakeParticle(const ATOOLS::Flavour& flav);
    virtual void              CompensateColours(Colour_Generator* colours);

  public:
    // Light-cone component along the own beam direction: beam 0 points in
    // the +z direction, beam 1 in the -z direction.  Ratios of these are
    // invariant under longitudinal boosts.
    double LightCone(const ATOOLS::Vec4D& mom) const {
      return m_beam==0 ? mom.PPlus() : mom.PMinus();
    }

    Remnant_Base(const ATOOLS::Flavour & flav,const size_t & beam,
		 const size_t & tag=0);
    virtual ~Remnant_Base();

    // Owns p_ff (deleted in the destructor) and is used polymorphically via
    // shared_ptr, so it must not be copied: the default copy would alias p_ff
    // and double-free it.
    Remnant_Base(const Remnant_Base &) = delete;
    Remnant_Base & operator=(const Remnant_Base &) = delete;

    virtual bool Extract(ATOOLS::Particle* parton, Colour_Generator* colours,
                         const double& spair);
    virtual bool TestExtract(ATOOLS::Particle* parton, const double& spair);
    // spair is the invariant mass squared of the two colliding (bunch)
    // particles, (IncomingMomentum(0)+IncomingMomentum(1))^2, provided by the
    // caller: a remnant can be shared between the hard-process and the
    // bunch-rescattering handlers and then has a different partner in each.
    virtual bool TestExtract(const ATOOLS::Flavour& flav, const ATOOLS::Vec4D& mom,
                             const double& spair) = 0;

    virtual ATOOLS::Blob* MakeBlob();
    virtual bool FillBlob(Colour_Generator* colours, ATOOLS::ParticleMomMap* ktmap = nullptr,
                          const bool& copy = true) = 0;
    virtual void MakeSpectator(ATOOLS::Particle* parton, Colour_Generator* colours) {}
    virtual ATOOLS::Vec4D IncomingMomentum() const;
    // Momentum still available for extraction, evaluated on demand from the
    // current beam-out momentum minus all extracted partons.  Whole-beam
    // extractions (early return in Extract) never enter m_extracted, so the
    // residual stays at the full beam momentum in that case.
    ATOOLS::Vec4D Residual() const;
    virtual void Output();

    virtual void Reset(const bool & resc=false,const bool & DIS=false);
    // Re-derives flavour-dependent state after the beam species changes.
    virtual void RefreshFlavour() {}

    inline rtp::code                  Type() const       { return m_type; }
    inline size_t                     Beam() const       { return m_beam; }
    inline const ATOOLS::Flavour    & Flav() const       { return m_beamflav; }
    inline const ATOOLS::Vec4D      & Position() const   { return m_position; }
    inline BEAM::Beam_Base          * GetBeam() const    { return p_beam; }
    inline Form_Factor              * GetFF() const      { return p_ff; }
    inline ATOOLS::Blob             * GetBlob()          { return p_beamblob; }
    inline ATOOLS::Vec4D              InMomentum() const { return IncomingMomentum(); }
    inline const ATOOLS::Flavour    & InFlav() const     { return m_beamflav; }
    inline ATOOLS::Part_List        * GetExtracted()     { return &m_extracted; }
    inline ATOOLS::Part_List        * GetSpectators()    { return &m_spectators; }
    inline virtual ATOOLS::Particle * GetRecoiler()      { return nullptr; }
    inline virtual ATOOLS::Particle * GetSpectator()     { return nullptr; }
    inline void SetType(const rtp::code & type)          { m_type = type; }
    inline void SetBeam(BEAM::Beam_Base * beam)          { p_beam = beam; }
    inline void SetWindowFrame(const ATOOLS::Poincare * window) {
      p_window = window;
    }
    inline void SetScale2(const double & scale2)         { m_scale2 = scale2; }
    inline void SetPosition(const ATOOLS::Vec4D & pos)   { m_position = pos; }
  };
}

#endif
