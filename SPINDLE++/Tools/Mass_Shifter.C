#include "SPINDLE++/Tools/Mass_Shifter.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include <list>

using namespace SPINDLE;
using namespace ATOOLS;

std::string Mass_Shifter::ToString(const Shift_Status & s) {
  switch (s) {
  case Shift_Status::ok:             return "ok";
  case Shift_Status::spacelike:      return "spacelike";
  case Shift_Status::dead:           return "dead";
  case Shift_Status::no_momentum:    return "no_momentum";
  case Shift_Status::no_convergence: return "no_convergence";
  }
  return "unknown";
}

Mass_Shifter::Mass_Shifter() :
  m_maxiter(100), m_accu(1.e-12), m_spinrot(true) {}

void Mass_Shifter::Init() {
  m_spinrot = hadpars->Switch("spin_recoil_rotation");
}

/*!
  To the rest frame, check, solve, write back.
*/
Shift_Result Mass_Shifter::
operator()(const std::vector<Proto_Particle *> & parts) const {
  Shift_Result r;
  if (parts.empty()) { r.status = Shift_Status::no_momentum; return r; }
  Vec4D Q; double M = 0., msum = 0.;
  std::vector<Vec4D> prest; std::vector<double> p2, m2;
  ToRestFrame(parts,Q,M,msum,prest,p2,m2);
  r.status = Check(Q,M,msum,p2);
  if (!r.ok()) return r;
  const double x = Solve(M,p2,m2,r.status);
  if (!r.ok() || x<=0.) {
    if (r.ok()) r.status = Shift_Status::no_convergence;
    return r;
  }
  r.status = WriteBack(parts,prest,m2,Q,x);
  if (r.ok()) r.xi = x;
  return r;
}

void Mass_Shifter::ToRestFrame(const std::vector<Proto_Particle *> & parts,
                          Vec4D & Q,double & M,double & msum,
                          std::vector<Vec4D> & prest,
                          std::vector<double> & p2,
                          std::vector<double> & m2) const {
  prest.clear(); p2.clear(); m2.clear();
  msum = 0.;
  Q = Vec4D(0.,0.,0.,0.);
  for (size_t i=0;i<parts.size();i++) Q += parts[i]->Momentum();
  double M2 = Q.Abs2();
  M = (M2>0.) ? sqrt(M2) : -1.;
  // one Poincare for the whole system
  Poincare rest(Q);
  for (size_t i=0;i<parts.size();i++) {
    Vec4D p = parts[i]->Momentum();
    rest.Boost(p);
    prest.push_back(p);
    p2.push_back(Vec3D(p).Sqr());
    double m = parts[i]->CurrentMass();
    m2.push_back(m*m); msum += m;
  }
}

Shift_Status Mass_Shifter::Check(const Vec4D & Q,const double & M,
                                 const double & msum,
                                 const std::vector<double> & p2) const {
  if (M<0.) {
    msg_Error()<<METHOD<<": the system's momentum is not timelike, p = "<<Q
               <<" (p^2 = "<<Q.Abs2()<<", "<<p2.size()<<" partons).\n";
    return Shift_Status::spacelike;
  }
  if (msum>=M) {
    //! Not an error: this is the case the rescue system is built for.
    return Shift_Status::dead;
  }
  /*!
    f is monotonic only where there is spatial momentum to rescale.  If every
    parton sits at rest in the system's frame -- a one-parton singlet is the
    obvious case -- then f is constant and the target is unreachable.
  */
  double psum2 = 0.;
  for (size_t i=0;i<p2.size();i++) psum2 += p2[i];
  if (psum2<=1.e-20) {
    msg_Error()<<METHOD<<": no spatial momentum to rescale in the system ("
               <<p2.size()<<" partons, M = "<<M<<", sum m = "<<msum<<").\n";
    return Shift_Status::no_momentum;
  }
  return Shift_Status::ok;
}

double Mass_Shifter::Solve(const double & M,const std::vector<double> & p2,
                           const std::vector<double> & m2,
                           Shift_Status & st) const {
  st = Shift_Status::ok;
  return p2.size()==2 ? SolveTwo(M,p2,m2,st) : SolveMany(M,p2,m2,st);
}

double Mass_Shifter::SolveTwo(const double & M,const std::vector<double> & p2,
                              const std::vector<double> & m2,
                              Shift_Status & st) const {
  const double M2 = M*M, lam = sqr(M2-m2[0]-m2[1])-4.*m2[0]*m2[1];
  if (lam<=0.) { st = Shift_Status::dead; return -1.; }
  const double pold = 0.5*(sqrt(p2[0])+sqrt(p2[1]));
  if (pold<=0.) { st = Shift_Status::no_momentum; return -1.; }
  return sqrt(lam)/(2.*M*pold);
}

/*!
  More partons, in two steps: the massless solution x0 = M / sum |p_i|, then
  back onto the masses, xi = x0 y with g(y) = 0 bracketed by [0,1] because
  g(0) = sum m_i - M < 0 and g(1) >= 0.
*/
double Mass_Shifter::SolveMany(const double & M,const std::vector<double> & p2,
                               const std::vector<double> & m2,
                               Shift_Status & st) const {
  double sump = 0., msum = 0.;
  for (size_t i=0;i<p2.size();i++) {
    sump += sqrt(p2[i]); msum += sqrt(m2[i]);
  }
  if (sump<=0.) { st = Shift_Status::no_momentum; return -1.; }
  const double x0 = M/sump;
  double y = sqrt(Max(1.-sqr(msum/M),0.));
  if (!(y>0. && y<1.)) y = 0.5;
  y = Iterate(M,x0,p2,m2,y);
  if (dabs(EnergyExcess(y,x0,p2,m2,M))>1.e-10*M) {
    msg_Error()<<METHOD<<": the solver did not converge -- y = "<<y
               <<", f-M = "<<EnergyExcess(y,x0,p2,m2,M)
               <<" against M = "<<M<<".\n";
    st = Shift_Status::no_convergence;
    return -1.;
  }
  return x0*y;
}

/*!
  Newton where it helps, bisection where a step would leave the bracket: a
  convex g can send an unguarded Newton step below zero from above the root,
  and a negative xi is a mirrored singlet, not a solution.
*/
double Mass_Shifter::Iterate(const double & M,const double & x0,
                             const std::vector<double> & p2,
                             const std::vector<double> & m2,double y) const {
  double lo = 0., hi = 1.;
  for (size_t it=0;it<m_maxiter;it++) {
    const double gy = EnergyExcess(y,x0,p2,m2,M);
    if (dabs(gy)<m_accu*M) break;
    if (gy<0.) lo = y; else hi = y;
    const double d = EnergyExcessSlope(y,x0,p2,m2);
    double ynew = d>0. ? y-gy/d : y;
    if (!(ynew>lo && ynew<hi)) ynew = 0.5*(lo+hi);
    if (dabs(ynew-y)<m_accu*Max(y,1.e-3)) return ynew;
    y = ynew;
  }
  return y;
}

Shift_Status Mass_Shifter::
WriteBack(const std::vector<Proto_Particle *> & parts,
                                 const std::vector<Vec4D> & prest,
                                 const std::vector<double> & m2,
                                 const Vec4D & Q,const double & x) const {
  Poincare rest(Q);
  for (size_t i=0;i<parts.size();i++) {
    Vec3D pv = x*Vec3D(prest[i]);
    Vec4D pnew(sqrt(m2[i]+pv.Sqr()),pv);
    rest.BoostBack(pnew);
    Spin_Transport::Move(parts[i],pnew,Q,m_spinrot);
  }
  // the rescaling is momentum conserving by construction - verify it locally.
  Vec4D sum(0.,0.,0.,0.);
  for (size_t i=0;i<parts.size();i++) sum += parts[i]->Momentum();
  Vec4D d = sum-Q;
  double scale = Max(Q[0],1.);
  if (dabs(d[0])>1.e-8*scale || dabs(d[1])>1.e-8*scale ||
      dabs(d[2])>1.e-8*scale || dabs(d[3])>1.e-8*scale) {
    msg_Error()<<METHOD<<": rescaling lost momentum, dp = "<<d<<"\n";
    return Shift_Status::no_convergence;
  }
  return Shift_Status::ok;
}

/*!
  Both momenta to the common rest frame, A along the axis it already has,
  then back; B's partons go out of the frame of R and back from that of Rf.
*/
Shift_Status Mass_Shifter::Rebalance(const Vec4D & PA,const double & mA,
                                     const std::vector<Proto_Particle *> & B,
                                     Vec4D & PA_new) const {
  Vec4D R(0.,0.,0.,0.);
  for (Proto_Particle * p : B) R += p->Momentum();
  const double R2 = R.Abs2();
  const Vec4D Q = PA+R;
  const double sQ = Q.Abs2();
  if (R2<=0. || sQ<=0.) return Shift_Status::spacelike;
  const double rs = sqrt(sQ);
  if (rs<mA+sqrt(R2)) return Shift_Status::dead;
  Vec4D Ph = PA;
  Poincare toQ(Q);
  toQ.Boost(Ph);
  const double na = Vec3D(Ph).Abs();
  if (na<1.e-12) return Shift_Status::no_momentum;
  const Vec3D n = Vec3D(Ph)/na;
  const double E1 = (sQ+mA*mA-R2)/(2.*rs), q = sqrt(Max(E1*E1-mA*mA,0.));
  Vec4D Pn(E1,q*n), Rf(rs-E1,(-q)*n);
  toQ.BoostBack(Pn); toQ.BoostBack(Rf);
  Poincare out(R), in(Rf);
  for (Proto_Particle * p : B) {
    Vec4D q4 = p->Momentum();
    out.Boost(q4); in.BoostBack(q4);
    p->SetMomentum(q4);
  }
  PA_new = Pn;
  return Shift_Status::ok;
}

/*!
  g(y) = sum_i sqrt(m_i^2 + (x0 y)^2 p_i^2) - M, increasing and convex.
*/
double Mass_Shifter::EnergyExcess(const double & y,const double & x0,
                       const std::vector<double> & p2,
                       const std::vector<double> & m2,const double & M) {
  double s = 0.;
  for (size_t i=0;i<p2.size();i++) s += sqrt(m2[i]+sqr(x0*y)*p2[i]);
  return s-M;
}

/*!
  dg/dy = y x0^2 sum_i p_i^2 / sqrt(m_i^2 + (x0 y)^2 p_i^2).
*/
double Mass_Shifter::EnergyExcessSlope(const double & y,const double & x0,
                            const std::vector<double> & p2,
                            const std::vector<double> & m2) {
  double s = 0.;
  for (size_t i=0;i<p2.size();i++) s += p2[i]/sqrt(m2[i]+sqr(x0*y)*p2[i]);
  return y*sqr(x0)*s;
}

bool Mass_Shifter::TwoBody(const Vec4D & Q,const double & m1,
                           const double & m2,Vec4D & p1,Vec4D & p2) {
  const double s = Q.Abs2();
  if (s<=0.) return false;
  const double rs = sqrt(s);
  if (rs<m1+m2) return false;
  const double E1 = (s+m1*m1-m2*m2)/(2.*rs), pst = sqrt(Max(E1*E1-m1*m1,0.));
  const double ct = 2.*ran->Get()-1., st = sqrt(Max(1.-ct*ct,0.));
  const double phi = 2.*M_PI*ran->Get();
  const Vec3D d(st*cos(phi),st*sin(phi),ct);
  p1 = Vec4D(E1,pst*d);
  p2 = Vec4D(rs-E1,(-pst)*d);
  Poincare boost(Q);
  boost.BoostBack(p1); boost.BoostBack(p2);
  return true;
}
