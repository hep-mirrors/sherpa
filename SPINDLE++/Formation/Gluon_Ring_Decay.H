#ifndef SPINDLE_Formation_Gluon_Ring_Decay_H
#define SPINDLE_Formation_Gluon_Ring_Decay_H

#include "SPINDLE++/Tools/Singlet_Tools.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include <vector>

namespace SPINDLE {
  /*!
    Last exit for a closed gluon ring that cannot be split.

    A ring carries no net flavour, so it cannot become an ordinary cluster: the
    only hadrons it can reach are the flavour-neutral ones.  If it is also too
    light to pop a q qbar pair, the normal chain has nothing to offer and the
    singlet would simply fail.  Three options, tried in order, each an exact
    two-body decay of the ring's own four-momentum -- no recoil partner needed:

      M >= 2 m_h   ->  two flavour-neutral hadrons   (pi0 pi0, pi0 eta, ...)
      M >= m_h     ->  one hadron plus a photon
      otherwise    ->  two photons

    Preferring hadrons keeps the spurious photon energy as small as possible.

    Health warning: the photon channels are a bookkeeping device, not physics.
    Annihilation to photons is O(alpha^2); using it at hadronic rates would
    manufacture a soft-photon signal that is not there.  The counters exist so
    that rate can be watched, and it should stay small -- if it does not, the
    ring is telling you something upstream is wrong.
  */
  class Gluon_Ring_Decay {
  private:
    /*!
      Not owned.  One Multiplet_Table for the whole module, as with
      Formation_Time, so the kf table is scanned and the Multiplet_* weights
      applied once.
    */
    Multiplet_Table * p_table;
    std::vector<const Hadron_Entry*> m_neutral;   //!< flavour-diagonal mesons
    void TwoBody(const ATOOLS::Vec4D & P,const double & m1,const double & m2,
                 ATOOLS::Vec4D & p1,ATOOLS::Vec4D & p2) const;
    bool HeaviestPair(const double & M,const Hadron_Entry * & a,
                      const Hadron_Entry * & b) const;
    const Hadron_Entry * HeaviestSingle(const double & M) const;
    void Emit(const ATOOLS::Vec4D & P,const ATOOLS::Flavour & f1,const double & m1,
              const ATOOLS::Flavour & f2,const double & m2,
              std::vector<ATOOLS::Flavour> & fl,std::vector<ATOOLS::Vec4D> & p) const;
  public:
    Gluon_Ring_Decay();
    //! neither is owned; Spindle owns them
    void Init(Multiplet_Table * table);
    //! true if every parton of the singlet is a gluon
    static bool IsRing(Singlet * s);
    bool operator()(Singlet * s,std::vector<ATOOLS::Flavour> & fl,
                    std::vector<ATOOLS::Vec4D> & p);
  };
}
#endif
