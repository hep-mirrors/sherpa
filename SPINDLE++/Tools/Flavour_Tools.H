#ifndef SPINDLE_Tools_Flavour_Tools_H
#define SPINDLE_Tools_Flavour_Tools_H

#include "SPINDLE++/Tools/Wave_Function.H"
#include "ATOOLS/Phys/Flavour.H"

namespace SPINDLE {
  /*!
    The rules for a pair of constituent flavours: which is the colour
    triplet, whether two make a colour singlet, the order the transition
    tables are keyed in, and whether a flavour carries c or b.
  */
  class Flavour_Tools {
  public:
    /*!
      A colour triplet: a quark or an antidiquark.
    */
    static bool IsColourTriplet(const ATOOLS::Flavour & f);

    /*!
      Two flavours that make a colour singlet: one triplet, one antitriplet.
    */
    static bool IsColourSinglet(const ATOOLS::Flavour & a,
                                const ATOOLS::Flavour & b);

    /*!
      The pair triplet first, as Cluster orders its constituents, so the
      transition tables can be keyed on it; a pair that is not a colour
      singlet is reported.
    */
    static Flavour_Pair OrderedPair(const ATOOLS::Flavour & a,
                                    const ATOOLS::Flavour & b);

    /*!
      The constituent a popped flavour f gives to a parton spec it pairs
      with: f itself, or its conjugate, whichever makes a colour singlet
      with spec.
    */
    static ATOOLS::Flavour Partner(const ATOOLS::Flavour & spec,
                                   const ATOOLS::Flavour & f);

    /*!
      c or b, directly or inside a diquark.
    */
    static bool IsHeavyFlavour(const ATOOLS::Flavour & fl);
  };
}
#endif
