#ifndef SPINDLE_Tools_Spin_State_H
#define SPINDLE_Tools_Spin_State_H

#include "SPINDLE++/Tools/Pair_State.H"
#include "SPINDLE++/Tools/Spin_Density.H"
#include "ATOOLS/Math/Vector.H"
#include <memory>

namespace SPINDLE {
  /*!
    The spin state of a parton or hadron: a quark's or diquark's definite
    projection on its canonical axis (unset means unpolarised); a gluon's
    Stokes vector, its circular degree and its linear polarisation as an
    event-frame vector; a hadron's density matrix; and, for a parton of an
    entangled pair, its slot in the shared Pair_State and a link to the
    partner.  The link ends on resolution, on any other helicity being set,
    or on destruction, the partner then taking its reduced state.
  */
  class Spin_State {
  public:
    Spin_State();
    Spin_State(const Spin_State & s);
    Spin_State & operator=(const Spin_State &) = delete;
    ~Spin_State();

    int                   Helicity()    const { return m_hel; }
    bool                  HasHelicity() const { return m_set; }
    const ATOOLS::Vec3D & Axis()        const { return m_axis; }
    double                Circular()    const { return m_circ; }
    const ATOOLS::Vec3D & LinearPol()   const { return m_lpol; }
    const Spin_Density  & Density()     const { return m_density; }

    //! projection h/2 on the direction dir; ends any link, the state now
    //! being fixed by something else
    void SetHelicity(const int & h,const ATOOLS::Vec3D & dir);
    //! a pure state on the canonical axis n; leaves any link alone
    void SetSpinState(const int & h,const ATOOLS::Vec3D & n);
    //! back to unpolarised, leaving any link alone
    void Clear() { m_hel = 0; m_set = false; }
    void SetCircular(const double & z)         { m_circ = z; }
    void SetLinearPol(const ATOOLS::Vec3D & e) { m_lpol = e; }
    void SetDensity(const Spin_Density & r)    { m_density = r; }

    //! link this state, in slot `slot` of st, and the partner, in the other
    void Link(Spin_State & partner,const std::shared_ptr<Pair_State> & st,
              const int & slot);
    //! clear the link from both ends, leaving both states as they are
    void Unlink();
    Spin_State       * Partner()     const { return p_partner; }
    const Pair_State * Pair()        const { return m_pair.get(); }
    Pair_State       * PairMutable()       { return m_pair.get(); }
    int                Slot()        const { return m_slot; }
    //! the pair state's quantisation axis: for 3P0, the relative direction
    ATOOLS::Vec3D PairAxis() const;

    //! a copy to restore later: unlinked, with its own copy of the pair state
    Spin_State Save() const { return Spin_State(*this); }
    //! the saved values back, and the pair state's content if both are linked
    void Restore(const Spin_State & s);
  private:
    int           m_hel;
    bool          m_set;
    ATOOLS::Vec3D m_axis;
    double        m_circ;
    ATOOLS::Vec3D m_lpol;
    Spin_Density  m_density;
    Spin_State                * p_partner;
    std::shared_ptr<Pair_State> m_pair;
    int                         m_slot;
    /*!
      End the link without a resolution: the partner, if still unpolarised,
      takes its own reduced state, unravelled -- spin along its Bloch vector
      b with probability (1+|b|)/2, against it otherwise; an unpolarised
      marginal leaves it unpolarised.
    */
    void BreakPair();
  };
}
#endif
