#ifndef SPINDLE_Formation_Singlet_Classifier_H
#define SPINDLE_Formation_Singlet_Classifier_H

#include "SPINDLE++/Tools/Double_Transitions.H"
#include <string>

namespace SPINDLE {
  class Singlet;
  /*!
    Flag each colour singlet by what it can possibly become.  Boundaries are the
    hadron spectrum, not tuned parameters: a singlet with end
    flavours (a,bbar) must be able to reach at least the lightest hadron of that
    content, and to stay a cluster it must reach the lightest two-hadron
    threshold.  A singlet carrying n_g gluons must in addition be able to pay for
    n_g+1 such hadrons, since every gluon splitting adds one.
  */
  enum class Singlet_Status {
    dead        = 0,   //!< M <= sum of current masses: no on-shell projection exists
    below_hadron= 1,   //!< below the lightest hadron of its flavour content
    single      = 2,   //!< must become exactly one hadron
    light       = 3,   //!< can make two hadrons but cannot afford its gluons
    strained    = 5,   //!< passes the mass tests but needs a violent mass shift
    ok          = 4    //!< proceeds to gluon splitting and cluster formation
  };
  std::string ToString(const Singlet_Status & s);

  /*!
    The verdict on a singlet.  xi is the Mass_Shifter rescaling, -1 if not
    known: a singlet can clear every mass threshold and still need a violent
    rescaling to put its partons on their current-mass shells.
  */
  Singlet_Status ClassifySinglet(Singlet * singlet,const double & xi=-1.);
}
#endif
