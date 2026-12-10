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
    .SetDefault(EtaPiPiModel::babar2018).Get<EtaPiPiModel>();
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
  //! a rho-like state of F(q^2) in the BaBar parametrisation
  struct EtaPiPi_State {
    std::string name;
    double mass, width, g, phase;
    //! the running P-wave width (the rho(770)) instead of a constant one
    bool running;
  };
}

// Table III of arXiv:1801.02960, Model 4 (the rho(770) at PDG)
static std::vector<EtaPiPi_State> BaBar2018Model4() {
  return { {"rho(770)",  0.77526, 0.1491, 1.7,   0.,   true},
           {"rho(1450)", 1.49,    0.29,   0.46,  M_PI, false},
           {"rho(1700)", 1.83,    0.08,   0.016, 0.,   false},
           {"rho'''",    2.01,    0.42,   0.09,  0.,   false} };
}

// arXiv:1306.1985 appendix A: the fit of its Table 2 with the rho(1450) term
// as the reference (see EtaPiPi_Current.H), unrounded
namespace METOOLS {
  struct EtaPiPi_Czyz2013 {
    double fpi;
    double phase_1700, mass_1450, width_1450, mass_1700, width_1700;
    double c_770, phase_770, c_1700;
    double mass_770, width_770;
  };
}

static EtaPiPi_Czyz2013 Czyz2013Fit() {
  return { 0.0933,
           1.70206669568076, 1.46999999975513, 0.280000011730476,
           1.75999994428177, 0.349999997601962,
           -2.60019754855895, 5.65553298596074, 0.174108084233983,
           0.77549, 0.1494 };
}

struct EtaPiPi_Current::Impl {
  EtaPiPiModel model = EtaPiPiModel::babar2018;
  double mpi = 0.;
  // BaBar2018
  std::vector<EtaPiPi_State> states;
  double grpp = 0.;
  // Czyz2013
  EtaPiPi_Czyz2013 czyz = {};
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

void EtaPiPi_Current::ConstructBaBar2018() {
  Impl & d(*p_impl);
  Scoped_Settings s{ Settings::GetMainSettings()["ETA_PI_PI_FORM_FACTOR"] };
  d.states = BaBar2018Model4();
  std::ostringstream desc;
  desc<<"BaBar2018 (arXiv:1801.02960, Table III Model 4):";
  for (EtaPiPi_State & v : d.states) {
    Scoped_Settings vs{ s[v.name] };
    v.mass  = vs["Mass"].SetDefault(v.mass).Get<double>();
    v.width = vs["Width"].SetDefault(v.width).Get<double>();
    v.g     = vs["g"].SetDefault(v.g).Get<double>();
    // the rho(770) phase is the reference
    if (!v.running) v.phase = vs["Phase"].SetDefault(v.phase).Get<double>();
    desc<<" "<<v.name<<" {m = "<<v.mass<<", Gamma = "<<v.width
        <<", g = "<<v.g<<"/GeV, phase = "<<v.phase<<"}";
  }
  const EtaPiPi_State & rho(d.states.front());
  d.grpp = RhoPiPiCouplingFromWidth(rho.mass,rho.width,d.mpi);
  desc<<", g_rhopipi = "<<d.grpp;
  d.description = desc.str();
  static bool cited(false);
  if (!cited) {
    rpa->gen.AddCitation(1,"The gamma* -> eta pi+ pi- current is the vector-meson-"
                         "dominance fit of BaBar \\cite{BaBar:2018erh}.");
    cited = true;
  }
}

void EtaPiPi_Current::ConstructCzyz2013() {
  Impl & d(*p_impl);
  Scoped_Settings s{ Settings::GetMainSettings()["ETA_PI_PI_FORM_FACTOR"] };
  for (const EtaPiPi_State & v : BaBar2018Model4())
    if (s[v.name].IsSetExplicitly())
      THROW(fatal_error,"ETA_PI_PI_FORM_FACTOR: Model: Czyz2013 has the fit of "
            "arXiv:1306.1985; "+v.name+" belongs to Model: BaBar2018.");
  d.czyz = Czyz2013Fit();
  const EtaPiPi_Czyz2013 & c(d.czyz);
  std::ostringstream desc;
  desc<<"Czyz2013 (arXiv:1306.1985, appendix A): f_pi = "<<c.fpi
      <<", rho(770) {m = "<<c.mass_770<<", Gamma = "<<c.width_770<<"}, rho(1450) {"
      <<c.mass_1450<<", "<<c.width_1450<<"}, rho(1700) {"<<c.mass_1700<<", "<<c.width_1700<<"}";
  d.description = desc.str();
  static bool cited(false);
  if (!cited) {
    rpa->gen.AddCitation(1,"The gamma* -> eta pi+ pi- current is that of"
                         " \\cite{Czyz:2013xga}.");
    cited = true;
  }
}

Complex EtaPiPi_Current::Production(const double & q2) const {
  const Impl & d(*p_impl);
  if (d.model==EtaPiPiModel::czyz2013) {
    const EtaPiPi_Czyz2013 & c(d.czyz);
    const Complex w1700(c.c_1700*std::polar(1.,c.phase_1700));
    const Complex w770(c.c_770*std::polar(1.,c.phase_770));
    // the excited states with the width Gamma q^2/m^2
    const Complex a1450(BreitWigner(q2,c.mass_1450,c.width_1450*q2/sqr(c.mass_1450)));
    const Complex a1700(BreitWigner(q2,c.mass_1700,c.width_1700*q2/sqr(c.mass_1700)));
    const Complex a770(BreitWigner(q2,c.mass_770,RhoRunningWidth(q2,c.mass_770,c.width_770,d.mpi)));
    return (a1450+w1700*a1700+w770*a770)/(1.+w1700+w770);
  }
  Complex F(0.,0.);
  for (const EtaPiPi_State & v : d.states) {
    const double width(v.running ? RhoRunningWidth(q2,v.mass,v.width,d.mpi) : v.width);
    F += v.g*std::polar(1.,v.phase)*BreitWigner(q2,v.mass,width);
  }
  return F;
}

Complex EtaPiPi_Current::RhoFactor(const double & spm) const {
  const Impl & d(*p_impl);
  if (d.model==EtaPiPiModel::czyz2013) {
    const EtaPiPi_Czyz2013 & c(d.czyz);
    const double norm(1./(4.*std::sqrt(3.)*sqr(M_PI)*std::pow(c.fpi,3)));
    return norm*BreitWigner(spm,c.mass_770,RhoRunningWidth(spm,c.mass_770,c.width_770,d.mpi));
  }
  const EtaPiPi_State & rho(d.states.front());
  // 2 g_rhopipi / (s - m^2 + i sqrt(s) Gamma(s)) = 2 g_rhopipi BW/m^2
  return 2.*d.grpp/sqr(rho.mass)
    *BreitWigner(spm,rho.mass,RhoRunningWidth(spm,rho.mass,rho.width,d.mpi));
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
