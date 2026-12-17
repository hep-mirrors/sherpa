#include "SPINDLE++/Tools/Formation_Time.H"
#include "SPINDLE++/Tools/Proto_Particle.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"

using namespace SPINDLE;
using namespace ATOOLS;

Formation_Time::Formation_Time() :
  m_Lambda(1.), m_Lambda2(1.), m_FTmode(ft_scale_times_mass),
  m_c(1.), m_kappa(0.18), m_scale(virtuality_plus_kappa) {}

void Formation_Time::Init() {
  m_Lambda  = hadpars->Get("formation_scale");
  m_Lambda2 = m_Lambda*m_Lambda;
  m_FTmode  = FT_Mode(hadpars->Option("formation_mode"));
  m_c        = hadpars->Get("position_smearing");
  m_scale    = Scale(hadpars->Option("position_smearing_scale"));
  m_kappa    = hadpars->Get("string_tension");
  if (m_kappa<=0.) {
    msg_Error()<<METHOD<<": STRING_TENSION must be positive; using 0.18.\n";
    m_kappa = 0.18;
  }
}

void Formation_Time::operator()(Proto_Particle * q,const Proto_Particle * parent,
                                const double & t,const double & kt2,
                                const double & s) const {
  const Vec4D start = parent!=NULL ? parent->Position() : q->Position();
  q->SetPosition(start+Displacement(q->Momentum(),q->CurrentMass(),t));
  //! the parent's spread and the particle's own, convoluted
  double var = parent!=NULL ? parent->SmearVariance() : 0.;
  const double sig = Width(t,kt2,s);
  if (sig>0. && Vec3D(q->Momentum()).Abs()>=1.e-12) var += sig*sig;
  q->SetSmearVariance(var);
}

Vec4D Formation_Time::Displacement(const Vec4D & p,const double & m,
                                   const double & t) const {
  double Q2 = m_Lambda2;
  switch (m_FTmode) {
  case ft_max_scale:
    Q2 = Max(Max(t,m*m),m_Lambda2);
    break;
  case ft_scale_times_mass:
    // no production scale known: tau_0 = 1/Lambda, as ft_lambda_times_mass
    Q2 = (t>0. ? sqrt(t) : m_Lambda)*Max(m,m_Lambda);
    break;
  case ft_lambda_times_mass:
    Q2 = m_Lambda*Max(m,m_Lambda);
    break;
  case ft_lambda:
    break;
  }
  return (1./Q2)*p;
}

double Formation_Time::Width(const double & t,const double & kt2,
                             const double & s) const {
  if (m_c<=0.) return 0.;
  double mu2 = 0.;
  switch (m_scale) {
  case virtuality:            mu2 = t;                        break;
  case system_mass:           mu2 = s;                        break;
  case virtuality_plus_kappa: mu2 = Max(t,0.)+m_kappa;        break;
  case kt2_plus_kappa:        mu2 = Max(kt2,0.)+m_kappa;      break;
  case kappa:                 mu2 = m_kappa;                  break;
  case none:                  mu2 = 0.;                       break;
  }
  return mu2>0. ? m_c/sqrt(mu2) : 0.;
}

