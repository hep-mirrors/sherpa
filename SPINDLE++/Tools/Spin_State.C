#include "SPINDLE++/Tools/Spin_State.H"
#include "ATOOLS/Math/Random.H"

using namespace SPINDLE;
using namespace ATOOLS;

Spin_State::Spin_State() :
  m_hel(0), m_set(false), m_axis(0.,0.,0.), m_circ(0.), m_lpol(0.,0.,0.),
  p_partner(NULL), m_pair(), m_slot(0) {}

Spin_State::Spin_State(const Spin_State & s) :
  m_hel(s.m_hel), m_set(s.m_set), m_axis(s.m_axis), m_circ(s.m_circ),
  m_lpol(s.m_lpol), m_density(s.m_density), p_partner(NULL),
  m_pair(s.m_pair ? std::make_shared<Pair_State>(*s.m_pair) : nullptr),
  m_slot(s.m_slot) {}

Spin_State::~Spin_State() { BreakPair(); }

void Spin_State::SetHelicity(const int & h,const Vec3D & dir) {
  m_hel = h; m_set = true;
  const double a = dir.Abs();
  m_axis = (a>0.) ? dir/a : Vec3D(0.,0.,0.);
  BreakPair();
}

void Spin_State::SetSpinState(const int & h,const Vec3D & n) {
  m_hel = h; m_set = true;
  const double a = n.Abs();
  m_axis = (a>0.) ? n/a : Vec3D(0.,0.,0.);
}

void Spin_State::Link(Spin_State & partner,const std::shared_ptr<Pair_State> & st,
                      const int & slot) {
  Unlink();
  if (&partner==this || !st) return;
  partner.Unlink();
  p_partner = &partner;  m_pair = st;         m_slot = slot;
  partner.p_partner = this; partner.m_pair = st; partner.m_slot = 1-slot;
}

void Spin_State::Unlink() {
  if (p_partner!=NULL && p_partner->p_partner==this) {
    p_partner->p_partner = NULL;
    p_partner->m_pair.reset();
  }
  p_partner = NULL;
  m_pair.reset();
}

Vec3D Spin_State::PairAxis() const {
  return m_pair ? m_pair->ez : Vec3D(0.,0.,0.);
}

void Spin_State::Restore(const Spin_State & s) {
  m_hel = s.m_hel; m_set = s.m_set; m_axis = s.m_axis;
  m_circ = s.m_circ; m_lpol = s.m_lpol; m_density = s.m_density;
  if (m_pair && s.m_pair) *m_pair = *s.m_pair;
}

void Spin_State::BreakPair() {
  Spin_State * q = p_partner;
  std::shared_ptr<Pair_State> st = m_pair;
  const int slot = m_slot;
  Unlink();
  if (q==NULL || !st || q->HasHelicity()) return;
  const Vec3D b = st->Marginal(1-slot);
  const double r = b.Abs();
  if (r<1.e-9) return;
  q->SetSpinState(ran->Get()<0.5*(1.+r) ? 1 : -1,b);
}
