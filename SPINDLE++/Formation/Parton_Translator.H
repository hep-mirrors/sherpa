#ifndef SPINDLE_Formation_Parton_Translator_H
#define SPINDLE_Formation_Parton_Translator_H

#include <list>
#include "SPINDLE++/Tools/Proto_Particle.H"
#include "SPINDLE++/Tools/Formation_Time.H"

#include "ATOOLS/Phys/Particle.H"

namespace SPINDLE {
  //! one GeV^-1 in mm: SPINDLE's positions are in GeV^-1, Sherpa's in mm
  const double MM_PER_INVGEV = 1.973269804e-13;

  /*!
    ATOOLS::Particle -> Proto_Particle, for cluster formation.  It attaches:
    - the production point, x = XProd + formation displacement + smear(tProd).
      A vertex resolved at scale t is localised to ~1/sqrt(t) per parton.
    - a spin: random for every parton unless the blob hands over all of them
      (SpinsGiven), a helicity for quarks and diquarks, a circular
      polarisation for gluons; Singlet_Former then replaces the gluons'
      random polarisation by the one their neighbours suggest.
    - the current mass.  The on-shell projection happens per singlet, in
      Mass_Shifter, the only way to conserve the singlet's momentum exactly.
  */
  class Parton_Translator {
  private:
    Formation_Time    * p_formation;
    bool     m_random_hels;
    long int m_errs;

    /*!
      Shift the Proto_Particle's original position (the Particle's production
      point) by the amount it moves during its formation.  A moving parton
      gets the position smearing on top, recorded with its width sigma.
    */
    void AssignPosition(Proto_Particle * pp) const;
    //! random spins, if randomise_helicities is on
    void AssignInitialSpins(Proto_Particle * pp) const;

    /*!
      The analysis' parton_log_dx, parton_log_dt and parton_sigma for pp,
      placed by formation from its production point x0.
    */
    void FillFormation(const Proto_Particle * pp,
                       const ATOOLS::Vec4D & x0) const;
  public:
    Parton_Translator(Formation_Time * formation);
    ~Parton_Translator();
    void Init();
    /*!
      Whether the partons of a blob arrive with their spins: all of them, or
      none is used.  ATOOLS::Particle carries no helicity, so this is false
      until the shower's spins are handed over; it is the one place to read
      them from.
    */
    bool SpinsGiven(const std::list<ATOOLS::Particle *> & parts) const;
    /*!
      Translate a parton (Particle) from the perturbative phase into a
      Proto_Particle of Spindle:
      - flavour and momentum, leading if it is a quark, assigned to a beam
        where appropriate, and its current mass, KinMass from the
        Constituents through the Hadronisation_Parameters
      - its production point and scale, and from them its formation point
      - random spins unless spinsgiven
    */
    Proto_Particle * operator()(ATOOLS::Particle * part,
                                const bool & spinsgiven=false);
  };
}
#endif
