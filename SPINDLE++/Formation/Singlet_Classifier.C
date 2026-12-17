#include "SPINDLE++/Formation/Singlet_Classifier.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Singlet_Tools.H"
#include <algorithm>

using namespace SPINDLE;
using namespace ATOOLS;

std::string SPINDLE::ToString(const Singlet_Status & s) {
  switch (s) {
  case Singlet_Status::dead:         return "dead";
  case Singlet_Status::below_hadron: return "below_hadron";
  case Singlet_Status::single:       return "single_hadron";
  case Singlet_Status::light:        return "light";
  case Singlet_Status::strained:     return "strained";
  case Singlet_Status::ok:           return "ok";
  }
  return "unknown";
}

namespace {
  const double mmin_default = 0.1396, m2h_default = 0.2746, min_xi = 0.5;
  const double mpi0 = 0.1350;

  //! every open singlet ends on quarks, so a gluon end means a ring
  bool IsRing(Singlet * s) {
    return !s->empty() && s->front()->Flavour().IsGluon();
  }

  /*!
    The lightest hadron and hadron pair of the singlet's end flavours; for a
    ring, which has no net flavour, the neutral pion and two of them.
  */
  void Thresholds(Singlet * s,double & mmin,double & m2h) {
    mmin = mmin_default; m2h = m2h_default;
    if (s->empty()) return;
    if (IsRing(s)) { mmin = mpi0; m2h = 2.*mpi0; return; }
    const Flavour_Pair fp = OrderedPair(s->front()->Flavour(),s->back()->Flavour());
    const double a = hadpars->GetSingleTransitions()->GetLightestMass(fp);
    const double b = hadpars->GetDoubleTransitions()->GetLightestMass(fp);
    if (a>0.) mmin = a;
    m2h = (b>0.) ? b : mmin+0.1350;
  }

  /*!
    What the gluons cost: each end needs its lightest hadron with a light
    partner, and every further gluon one more light hadron.  A ring cut open
    at one gluon leaves a string with one gluon fewer, so ng light hadrons,
    and at least two.
  */
  double GluonCost(Singlet * s,const size_t & ng) {
    if (IsRing(s)) return double(std::max(ng,size_t(2)))*mmin_default;
    Single_Transitions * st = hadpars->GetSingleTransitions();
    const Flavour u = kf_u;
    double e1 = st->GetLightestMass(OrderedPair(s->front()->Flavour(),u.Bar()));
    double e2 = st->GetLightestMass(OrderedPair(u,s->back()->Flavour()));
    if (e1<0.) e1 = mmin_default;
    if (e2<0.) e2 = mmin_default;
    return e1+e2+double(ng-1)*mmin_default;
  }
}

Singlet_Status SPINDLE::ClassifySinglet(Singlet * singlet,const double & xi) {
  const double M2 = singlet->Mass2();
  if (M2<=0.) return Singlet_Status::dead;
  double msum = 0.;
  size_t ng = 0;
  for (Proto_Particle * p : *singlet) {
    msum += p->CurrentMass();
    if (p->Flavour().IsGluon()) ng++;
  }
  const double M = sqrt(M2);
  if (M<=msum) return Singlet_Status::dead;
  double mmin, m2h;
  Thresholds(singlet,mmin,m2h);
  if (ng==0 && M<mmin) return Singlet_Status::below_hadron;
  if (ng==0 && M<m2h)  return Singlet_Status::single;
  if (ng>0 && M<GluonCost(singlet,ng)) return Singlet_Status::light;
  if (xi>=0. && xi<min_xi) return Singlet_Status::strained;
  return Singlet_Status::ok;
}
