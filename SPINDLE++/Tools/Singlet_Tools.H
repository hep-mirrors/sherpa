#ifndef SPINDLE_Tools_Singlet_Tools_H
#define SPINDLE_Tools_Singlet_Tools_H

#include <vector>
#include "SPINDLE++/Tools/Proto_Particle.H"
#include "ATOOLS/Math/Vector.H"
#include <list>

namespace SPINDLE {
  /*!
    The singlet as a colour-ordered list of Proto_Particle's
    and relevant access and modification methods.
  */
  class Singlet : public std::list<Proto_Particle *> {
  public:
    Singlet();
    ~Singlet();

    //! the singlet's invariant mass squared and total momentum
    double        Mass2() const;
    ATOOLS::Vec4D Momentum() const;

    /*!
      The partons of one singlet, or of every singlet in a list, in order:
      what Mass_Shifter is handed.
    */
    static std::vector<Proto_Particle *> Partons(Singlet * singlet);
    static std::vector<Proto_Particle *>
    Partons(const std::list<Singlet *> & singlets);
  };

  std::ostream & operator<<(std::ostream &,const Singlet &);
}

#endif
