#include "SPINDLE++/Formation/Parton_Translator.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Message.H"
#include <cmath>

using namespace SPINDLE;
using namespace ATOOLS;

Parton_Translator::Parton_Translator(Formation_Time * formation) :
  p_formation(formation),
  m_random_hels(true), m_errs(0) {}

Parton_Translator::~Parton_Translator() {}

void Parton_Translator::Init() {
  m_random_hels = hadpars->Switch("randomise_helicities");
}

bool Parton_Translator::SpinsGiven(const std::list<Particle *> &) const {
  return false;
}

Proto_Particle * Parton_Translator::operator()(Particle * part,
                                               const bool & spinsgiven) {
  Proto_Particle * pp = new Proto_Particle(part->Flav(),part->Momentum(),
                                           part->Flav().IsQuark(),
                                           part->Beam()>-1);
  pp->SetCurrentMass(hadpars->KinMass(pp->Flavour()));
  const Vec4D  x = part->XProd();
  const double t = part->tProd();
  const bool xok = (std::isfinite(x[0]) && std::isfinite(x[1]) &&
                    std::isfinite(x[2]) && std::isfinite(x[3]));
  const bool tok = std::isfinite(t);
  if ((!xok || !tok) && m_errs<5) {
    msg_Error()<<"Error in "<<METHOD<<": missing or unphysical information.\n"
               <<"   xok = "<<xok<<", tok = "<<tok<<" from "<<x<<", "<<t<<"\n"
               <<(*part)<<"\n";
    m_errs++;
  }
  pp->SetPosition(xok ? x/MM_PER_INVGEV : Vec4D(0.,0.,0.,0.));
  pp->SetTProd(tok ? t : -1.);
  AssignPosition(pp);
  FillFormation(pp,xok ? x/MM_PER_INVGEV : Vec4D(0.,0.,0.,0.));
  if (!spinsgiven) AssignInitialSpins(pp);
  return pp;
}

void Parton_Translator::AssignPosition(Proto_Particle * pp) const {
  //! a shower parton's production scale serves as both its t and its kT^2
  (*p_formation)(pp,NULL,pp->TProd(),pp->TProd(),0.);
}

/*!
  The displacement from the production point x0 and the smearing width,
  GeV^-1 converted to fm.
*/
void Parton_Translator::FillFormation(const Proto_Particle * pp,
                                      const Vec4D & x0) const {
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  if (!ana.Active()) return;
  const double fm = 0.1973269804;
  const Vec4D dx = pp->Position()-x0;
  const double dr = Vec3D(dx).Abs()*fm, dt = dabs(dx[0])*fm;
  ana.Fill("parton_log_dx",dr>0. ? log10(dr) : -99.);
  ana.Fill("parton_log_dt",dt>0. ? log10(dt) : -99.);
  ana.Fill("parton_sigma",sqrt(Max(pp->SmearVariance(),0.))*fm);
}

void Parton_Translator::AssignInitialSpins(Proto_Particle * pp) const {
  if (!m_random_hels) return;
  //! a gluon: circular polarisation +-1, its only spin information
  if (pp->Flavour().IsGluon()) pp->Spin().SetCircular(ran->Get()<0.5 ? -1. : 1.);
  else {
    const int s2 = Spin_Coupling::TwoSpin(pp->Flavour());
    pp->SetHelicity(s2==0 ? 0 : s2-2*int(ran->Get()*(s2+1)));
  }
}
