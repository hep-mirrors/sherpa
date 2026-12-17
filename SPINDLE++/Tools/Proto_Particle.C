#include "SPINDLE++/Tools/Proto_Particle.H"
#include <cmath>

using namespace SPINDLE;
using namespace ATOOLS;

/*!
  At the origin, with no spread and an unknown production scale.
*/
Proto_Particle::Proto_Particle(const ATOOLS::Flavour & flav,
                               const ATOOLS::Vec4D & mom,
                               bool leading,bool beam) :
  m_flav(flav), m_momentum(mom), m_position(0.,0.,0.,0.),
  m_isleading(leading), m_isbeam(beam), m_curmass(0.), m_tprod(-1.),
  m_xvar(0.) {}

/*!
  Nothing to do here: the Spin_State member breaks any link itself.
*/
Proto_Particle::~Proto_Particle() {}

/*!
  The union of the flags: a flag of either parent is set here too, and one
  already set stays.
*/
void Proto_Particle::Inherit(const Proto_Particle * a,const Proto_Particle * b) {
  for (const Proto_Particle * p : {a,b}) {
    if (p==NULL) continue;
    m_isleading = m_isleading || p->m_isleading;
    m_isbeam    = m_isbeam    || p->m_isbeam;
  }
}

/*!
  A parent with a non-finite component is left out, so a single bad
  position cannot spoil the mean.
*/
Vec4D Proto_Particle::MeanPosition(const std::vector<const Proto_Particle *> & parents) {
  Vec4D x(0.,0.,0.,0.);
  int n = 0;
  for (const Proto_Particle * p : parents) {
    if (p==NULL) continue;
    const Vec4D & y = p->Position();
    if (std::isfinite(y[0]) && std::isfinite(y[1]) &&
        std::isfinite(y[2]) && std::isfinite(y[3])) { x += y; n++; }
  }
  return n>0 ? x/double(n) : x;
}

/*!
  Flavour, momentum, its mass and its rapidity, on one line.
*/
std::ostream & SPINDLE::operator<<(std::ostream & str,const Proto_Particle & proto) {
  str<<"Proto_Particle ["<<proto.Flavour()<<"] "
     <<"("<<proto.Momentum()<<", "
     <<"mass = "<<sqrt(proto.Momentum().Abs2())<<", "
     <<"y = "<<proto.Momentum().Y()<<")\n";
  return str;
}
