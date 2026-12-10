#include "MODEL/SM/EtaPiPi_Current.H"
#include "METOOLS/Explicit/Form_Factor.H"
#include "METOOLS/Explicit/Current.H"
#include "METOOLS/Explicit/Vertex.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include <cmath>
#include <set>
#include <sstream>
#include <vector>

using namespace METOOLS;
using namespace ATOOLS;

std::istream & METOOLS::operator>>(std::istream & str,EtaPiPiModel & model) {
  std::string tag;
  str>>tag;
  if      (tag=="BaBar2018") model = EtaPiPiModel::babar2018;
  else if (tag=="Czyz2013")  model = EtaPiPiModel::czyz2013;
  else THROW(fatal_error,"ETA_PI_PI_FORM_FACTOR: Model must be BaBar2018 or "
             "Czyz2013, not '"+tag+"'.");
  return str;
}

std::ostream & METOOLS::operator<<(std::ostream & str,const EtaPiPiModel & model) {
  switch (model) {
  case EtaPiPiModel::babar2018: return str<<"BaBar2018";
  case EtaPiPiModel::czyz2013:  return str<<"Czyz2013";
  }
  return str;
}

EtaPiPiModel METOOLS::ReadEtaPiPiModel() {
  return Settings::GetMainSettings()["ETA_PI_PI_FORM_FACTOR"]["Model"]
    .SetDefault(EtaPiPiModel::czyz2013).Get<EtaPiPiModel>();
}

// ----------------------------------------------------------------------
// Line shapes
// ----------------------------------------------------------------------

// p_pi^2 = s/4 - m_pi^2 of a pion pair of mass^2 s
static double PionMomentum2(const double & s,const double & mpi) {
  return s/4.-sqr(mpi);
}

// the P-wave rho width of arXiv:1801.02960 eq. (2), identical to
// arXiv:1306.1985 appendix A: Gamma (m^2/s) (p_pi(s)/p_pi(m^2))^3, zero below
// the pi pi threshold
static double RhoRunningWidth(const double & s,const double & m,
                              const double & gamma,const double & mpi) {
  const double p2(PionMomentum2(s,mpi));
  if (s<=0. || p2<=0.) return 0.;
  return gamma*sqr(m)/s*std::pow(p2/PionMomentum2(sqr(m),mpi),1.5);
}

// m^2 / (s - m^2 + i sqrt(s) Gamma(s)); below s = 0 the width vanishes
static Complex BreitWigner(const double & s,const double & m,
                           const double & running_width) {
  return sqr(m)/Complex(s-sqr(m),std::sqrt(std::max(s,0.))*running_width);
}

// g_rhopipi from the rho width: Gamma = g^2 p_pi^3 / (6 pi m^2)
static double RhoPiPiCouplingFromWidth(const double & m,const double & gamma,
                                       const double & mpi) {
  return std::sqrt(6.*M_PI*sqr(m)*gamma/std::pow(PionMomentum2(sqr(m),mpi),1.5));
}

// ----------------------------------------------------------------------
// The parameters
// ----------------------------------------------------------------------

namespace METOOLS {
  //! a rho-like state: mass, width and complex coupling |c| e^{i phase}
  //! (g_V in GeV^-1 for BaBar2018, the weight w_i relative to the rho(770)
  //! for Czyz2013)
  struct EtaPiPi_State {
    std::string name;
    double mass, width, c, phase;
  };
}

// Defaults, both forms: our own fit to e+e- -> eta pi+ pi- between 1 and
// 3 GeV (BaBar 2007 and 2018, SND 2018, CMD-3 2019, ND; statistical errors
// and one normalisation per data set), the rho(1450) and rho(1700) masses and
// widths constrained to PDG within their errors. The rho(770) is PDG in both;
// it is also the rho of the pi+ pi- line shape. rho''' and rho'''' are
// effective: the narrow state near 1.86 GeV describes the change of slope at
// the nucleon-antinucleon threshold, the one near 2.3 GeV the excess there,
// both discussed in arXiv:1801.02960. A state with a zero coupling is left
// out.
static std::vector<EtaPiPi_State> BaBar2018Defaults() {
  return { {"rho(770)",  0.77526, 0.1491,  1.24756,    0.},
           {"rho(1450)", 1.49754, 0.30289, 0.423389,   M_PI},
           {"rho(1700)", 1.76657, 0.32654, 0.0616455,  M_PI},
           {"rho'''",    1.85056, 0.07538, 0.0084886,  0.},
           {"rho''''",   2.31493, 0.09257, 0.00275743, M_PI} };
}

static std::vector<EtaPiPi_State> Czyz2013Defaults() {
  return { {"rho(770)",  0.77526, 0.1491,  1.,          0.},
           {"rho(1450)", 1.54660, 0.37137, 0.38788,    -2.60468},
           {"rho(1700)", 1.72668, 0.19469, 0.0261716,   2.63518},
           {"rho'''",    1.86577, 0.07885, 0.00522786,  0.74256},
           {"rho''''",   2.29420, 0.08016, 0.00184888,  2.89567} };
}

struct EtaPiPi_Current::Impl {
  EtaPiPiModel model = EtaPiPiModel::czyz2013;
  double mpi = 0.;
  // states.front() is the rho(770) in both forms
  std::vector<EtaPiPi_State> states;
  // BaBar2018: g_rhopipi from the rho(770) width
  double grpp = 0.;
  // Czyz2013: Norm/(4 sqrt(3) pi^2 f_pi^3), and 1 + sum_i w_i
  double awzw = 0.;
  Complex wsum = Complex(1.,0.);
  std::string description;
};

// ----------------------------------------------------------------------
// EtaPiPi_Current
// ----------------------------------------------------------------------

EtaPiPi_Current & EtaPiPi_Current::Instance() {
  static EtaPiPi_Current current;
  return current;
}

EtaPiPi_Current::EtaPiPi_Current() : p_impl(new Impl) {
  p_impl->model = ReadEtaPiPiModel();
  p_impl->mpi = Flavour(kf_pi_plus).Mass();
  switch (p_impl->model) {
  case EtaPiPiModel::babar2018: ConstructBaBar2018(); break;
  case EtaPiPiModel::czyz2013:  ConstructCzyz2013();  break;
  }
  msg_Info()<<METHOD<<": "<<Describe()<<"\n";
}

EtaPiPi_Current::~EtaPiPi_Current() {}

// The states of one model's sub-block, ckey naming the coupling ("g" or
// "Amplitude"). The rho(770) phase is the reference; for Czyz2013 its weight
// is 1 by definition as well.
static void ReadStates(Scoped_Settings & s,std::vector<EtaPiPi_State> & states,
                       const std::string & ckey,std::ostringstream & desc) {
  for (size_t i(0); i<states.size(); ++i) {
    EtaPiPi_State & v(states[i]);
    Scoped_Settings vs{ s[v.name] };
    v.mass  = vs["Mass"].SetDefault(v.mass).Get<double>();
    v.width = vs["Width"].SetDefault(v.width).Get<double>();
    if (i==0) {
      if (vs["Phase"].IsSetExplicitly() ||
          (ckey!="g" && vs[ckey].IsSetExplicitly()))
        THROW(fatal_error,"ETA_PI_PI_FORM_FACTOR: the rho(770) term is the "
              "reference; set the other states relative to it.");
      if (ckey=="g") v.c = vs[ckey].SetDefault(v.c).Get<double>();
    }
    else {
      v.c     = vs[ckey].SetDefault(v.c).Get<double>();
      v.phase = vs["Phase"].SetDefault(v.phase).Get<double>();
    }
    desc<<" "<<v.name<<" {m = "<<v.mass<<", Gamma = "<<v.width
        <<", "<<ckey<<" = "<<v.c<<", phase = "<<v.phase<<"}";
  }
}

void EtaPiPi_Current::ConstructBaBar2018() {
  Impl & d(*p_impl);
  Scoped_Settings s{ Settings::GetMainSettings()["ETA_PI_PI_FORM_FACTOR"]["BaBar2018"] };
  d.states = BaBar2018Defaults();
  std::ostringstream desc;
  desc<<"BaBar2018 (the form of arXiv:1801.02960 eqs. (1)-(3)):";
  ReadStates(s,d.states,"g",desc);
  const EtaPiPi_State & rho(d.states.front());
  d.grpp = RhoPiPiCouplingFromWidth(rho.mass,rho.width,d.mpi);
  desc<<", g_rhopipi = "<<d.grpp;
  d.description = desc.str();
  static bool cited(false);
  if (!cited) {
    rpa->gen.AddCitation(1,"The gamma* -> eta pi+ pi- current has the vector-meson-"
                         "dominance form of BaBar \\cite{BaBar:2018erh}.");
    cited = true;
  }
}

void EtaPiPi_Current::ConstructCzyz2013() {
  Impl & d(*p_impl);
  Scoped_Settings s{ Settings::GetMainSettings()["ETA_PI_PI_FORM_FACTOR"]["Czyz2013"] };
  const double fpi(s["f_pi"].SetDefault(0.0921).Get<double>());
  const double norm(s["Norm"].SetDefault(1.).Get<double>());
  d.awzw = norm/(4.*std::sqrt(3.)*sqr(M_PI)*std::pow(fpi,3));
  d.states = Czyz2013Defaults();
  std::ostringstream desc;
  desc<<"Czyz2013 (the form of arXiv:1306.1985, appendix A): f_pi = "<<fpi
      <<", Norm = "<<norm<<",";
  ReadStates(s,d.states,"Amplitude",desc);
  d.wsum = Complex(1.,0.);
  for (size_t i(1); i<d.states.size(); ++i)
    d.wsum += d.states[i].c*std::polar(1.,d.states[i].phase);
  if (std::abs(d.wsum)<1.e-6)
    THROW(fatal_error,"ETA_PI_PI_FORM_FACTOR: the Czyz2013 weights sum to -1, "
          "so N(q^2) has no normalisation.");
  d.description = desc.str();
  static bool cited(false);
  if (!cited) {
    rpa->gen.AddCitation(1,"The gamma* -> eta pi+ pi- current has the form of"
                         " \\cite{Czyz:2013xga}.");
    cited = true;
  }
}

Complex EtaPiPi_Current::Production(const double & q2) const {
  const Impl & d(*p_impl);
  const EtaPiPi_State & rho(d.states.front());
  const Complex a0(BreitWigner(q2,rho.mass,RhoRunningWidth(q2,rho.mass,rho.width,d.mpi)));
  if (d.model==EtaPiPiModel::czyz2013) {
    // N(q^2), the excited states with the width Gamma q^2/m^2
    Complex num(a0);
    for (size_t i(1); i<d.states.size(); ++i) {
      const EtaPiPi_State & v(d.states[i]);
      if (v.c==0.) continue;
      num += v.c*std::polar(1.,v.phase)
        *BreitWigner(q2,v.mass,v.width*q2/sqr(v.mass));
    }
    return num/d.wsum;
  }
  // F(q^2), the excited states with constant widths
  Complex F(rho.c*std::polar(1.,rho.phase)*a0);
  for (size_t i(1); i<d.states.size(); ++i) {
    const EtaPiPi_State & v(d.states[i]);
    if (v.c==0.) continue;
    F += v.c*std::polar(1.,v.phase)*BreitWigner(q2,v.mass,v.width);
  }
  return F;
}

Complex EtaPiPi_Current::RhoFactor(const double & spm) const {
  const Impl & d(*p_impl);
  const EtaPiPi_State & rho(d.states.front());
  const Complex bw(BreitWigner(spm,rho.mass,RhoRunningWidth(spm,rho.mass,rho.width,d.mpi)));
  if (d.model==EtaPiPiModel::czyz2013) return d.awzw*bw;
  // 2 g_rhopipi / (s - m^2 + i sqrt(s) Gamma(s)) = 2 g_rhopipi BW/m^2
  return 2.*d.grpp/sqr(rho.mass)*bw;
}

Complex EtaPiPi_Current::operator()(const double & q2,const double & spm) const {
  return Production(q2)*RhoFactor(spm);
}

EtaPiPiModel EtaPiPi_Current::Model() const { return p_impl->model; }

std::string EtaPiPi_Current::Describe() const { return p_impl->description; }

// ----------------------------------------------------------------------
// FFEtaPiPi: the current on the contact vertex gamma pi+ pi- eta
// ----------------------------------------------------------------------
// A(q^2; s_+-) with q^2 the virtuality of the vertex's photon (s' after
// initial-state radiation, from the photon momentum) and s_+- the mass of the EXTERNAL
// pion pair, found through the current graph as FFThreePionGVMD does (Comix
// may build the vertex with a pion as its outgoing current).
namespace METOOLS {
  class FFEtaPiPi: public Form_Factor {
  private:
    const Current *p_pion[2];
    void FindExternalPions();
  public:
    FFEtaPiPi(const Vertex_Key &key);
    Complex FF();
  };
}

// Comix's own phase space (COMIX::PS_Channel) is built from binary vertices
// and cannot map the four-leg contact vertex
static void CheckRamboIntegrator() {
  Scoped_Settings integ{ Settings::GetMainSettings()["INTEGRATOR"] };
  bool rambo(false);
  // the default of PHASIC++/Channels/FSR_Channels.C
  for (const std::string &i : integ.SetDefault("Default").GetVector<std::string>())
    rambo = rambo || i=="Rambo";
  if (!rambo)
    THROW(fatal_error,"e+e- -> eta pi+ pi- runs on the four-leg contact vertex "
          "gamma pi+ pi- eta, which Comix's phase space cannot map; set "
          "INTEGRATOR: Rambo.");
}

FFEtaPiPi::FFEtaPiPi(const Vertex_Key &key):
  Form_Factor("EtaPiPi",key)
{
  p_pion[0] = p_pion[1] = NULL;
  CheckRamboIntegrator();
  EtaPiPi_Current::Instance();
}

void FFEtaPiPi::FindExternalPions() {
  std::set<const Current*> seen;
  std::vector<const Current*> todo(p_v->J().begin(),p_v->J().end());
  todo.push_back(p_v->JC());
  size_t nc(0);
  while (!todo.empty() && nc<2) {
    const Current *c(todo.back());
    todo.pop_back();
    if (c==NULL || !seen.insert(c).second) continue;
    if (c->Id().size()==1 && c->Flav().Kfcode()==kf_pi_plus) p_pion[nc++] = c;
    for (const Vertex *v : c->In())
      for (const Current *j : v->J()) todo.push_back(j);
    for (const Vertex *v : c->Out()) {
      todo.push_back(v->JC());
      for (const Current *j : v->J()) todo.push_back(j);
    }
  }
  if (nc<2)
    THROW(fatal_error,"EtaPiPi: no external pi+ pi- for the vertex.");
}

Complex FFEtaPiPi::FF() {
  if (p_pion[1]==NULL) FindExternalPions();
  // the vertex's photon
  double q2(0.);
  for (size_t i(0); i<=p_v->J().size(); ++i) {
    const Current *j(i<p_v->J().size() ? p_v->J(i) : p_v->JC());
    if (j->Flav().IsHadron()) continue;
    const double v(j->P().Abs2());
    if (std::abs(v)>std::abs(q2)) q2 = v;
  }
  return EtaPiPi_Current::Instance()(q2,(p_pion[0]->P()+p_pion[1]->P()).Abs2());
}

DECLARE_GETTER(FFEtaPiPi,"EtaPiPi",Form_Factor,Vertex_Key);
Form_Factor *Getter<Form_Factor,Vertex_Key,FFEtaPiPi>::
operator()(const Vertex_Key &args) const { return new FFEtaPiPi(args); }
void ATOOLS::Getter<Form_Factor,Vertex_Key,FFEtaPiPi>::
PrintInfo(std::ostream &str,const size_t width) const
{ str<<"gamma* -> eta pi+ pi-: rho(770) eta current (ETA_PI_PI_FORM_FACTOR)"; }
