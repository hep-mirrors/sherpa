#include "PHASIC++/Selectors/Selector.H"

#include <cmath>

/*
  MUonE_Tracks: a generation cut for mu e -> mu e (+ pairs) on an electron at rest, built
  from the MUonE event selections of arXiv:2109.14606 (Sec. 5) and arXiv:2401.06077 (Sec. 3.1),
  each set looser than the analysis so that no event passing the analysis is removed.
  An event passes when some muon and some e+- (no charge identification, as in the detector)
  form an elastic-like candidate:
    muon:     THETA_MIN_MUON <= theta_mu <= THETA_MAX_MUON, E_mu >= EMIN_MUON
    electron: THETA_MIN_ELECTRON <= theta_e <= THETA_MAX_ELECTRON, E_e >= EMIN_ELECTRON
    pair:     acoplanarity |pi - |phi_e - phi_mu|| <= ACOPLANARITY_MAX,
              distance from the elastic theta_e - theta_mu curve <= ELASTICITY_MAX
  and, if MAX_VISIBLE_EPM >= 0, at most that many e+- are visible (E >= VISIBLE_EMIN and
  theta <= VISIBLE_THETA_MAX). For a loose two-track cut the visibility thresholds are set
  STRICTER than the detector's, so fewer leptons count as visible.
  Angles are polar angles about the direction of incoming leg 0 (the muon beam), in rad,
  energies in GeV, in the frame of the generated momenta (the target rest frame for
  BEAM_ENERGIES [E, 0]). Negative limits switch a condition off.
*/

namespace PHASIC {

  class MUonE_Tracks_Selector : public Selector_Base {
    double m_thmumin, m_thmumax, m_emumin;
    double m_thelmin, m_thelmax, m_eelmin;
    double m_acopmax, m_elasmax;
    int    m_maxvisible;
    double m_visemin, m_visthmax;

    double PolarAngle(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &axis) const;
    double Acoplanarity(const ATOOLS::Vec4D &pe, const ATOOLS::Vec4D &pmu,
                        const ATOOLS::Vec4D &axis) const;
    double ElasticMuonAngle(double thetae, const ATOOLS::Vec4D &beam,
                            const ATOOLS::Vec4D &target) const;
    double ElasticityDistance(double thetae, double thetamu, const ATOOLS::Vec4D &beam,
                              const ATOOLS::Vec4D &target) const;
    bool IsElectronLike(const ATOOLS::Flavour &fl) const { return fl.Kfcode() == kf_e; }
    bool IsMuonLike(const ATOOLS::Flavour &fl) const { return fl.Kfcode() == kf_mu; }

  public:
    MUonE_Tracks_Selector(const Selector_Key &key);
    bool Trigger(ATOOLS::Selector_List &sl) override;
    void BuildCuts(Cut_Data *) override {}
  };

}

using namespace PHASIC;
using namespace ATOOLS;

MUonE_Tracks_Selector::MUonE_Tracks_Selector(const Selector_Key &key):
  Selector_Base("MUonE_Tracks_Selector", key.p_proc)
{
  auto s = key.m_settings["MUonE_Tracks"];
  m_thmumin    = s["THETA_MIN_MUON"].SetDefault(-1.).Get<double>();
  m_thmumax    = s["THETA_MAX_MUON"].SetDefault(-1.).Get<double>();
  m_emumin     = s["EMIN_MUON"].SetDefault(-1.).Get<double>();
  m_thelmin    = s["THETA_MIN_ELECTRON"].SetDefault(-1.).Get<double>();
  m_thelmax    = s["THETA_MAX_ELECTRON"].SetDefault(-1.).Get<double>();
  m_eelmin     = s["EMIN_ELECTRON"].SetDefault(-1.).Get<double>();
  m_acopmax    = s["ACOPLANARITY_MAX"].SetDefault(-1.).Get<double>();
  m_elasmax    = s["ELASTICITY_MAX"].SetDefault(-1.).Get<double>();
  m_maxvisible = s["MAX_VISIBLE_EPM"].SetDefault(-1).Get<int>();
  m_visemin    = s["VISIBLE_EMIN"].SetDefault(0.2).Get<double>();
  m_visthmax   = s["VISIBLE_THETA_MAX"].SetDefault(0.1).Get<double>();
  m_on = true;
}

double MUonE_Tracks_Selector::PolarAngle(const Vec4D &p, const Vec4D &axis) const
{
  const Vec3D a(axis), q(p);
  const double c = (a*q)/(a.Abs()*q.Abs());
  return std::acos(std::max(-1., std::min(1., c)));
}

double MUonE_Tracks_Selector::Acoplanarity(const Vec4D &pe, const Vec4D &pmu,
                                           const Vec4D &axis) const
{
  // azimuths in the plane transverse to the beam axis
  const Vec3D n(Vec3D(axis)/Vec3D(axis).Abs());
  const Vec3D te(Vec3D(pe) - (Vec3D(pe)*n)*n), tmu(Vec3D(pmu) - (Vec3D(pmu)*n)*n);
  if (te.Abs() == 0. || tmu.Abs() == 0.) return 0.;
  const double c = (te*tmu)/(te.Abs()*tmu.Abs());
  const double dphi = std::acos(std::max(-1., std::min(1., c)));  // |phi_e - phi_mu| in [0, pi]
  return M_PI - dphi;
}

double MUonE_Tracks_Selector::ElasticMuonAngle(double thetae, const Vec4D &beam,
                                               const Vec4D &target) const
{
  // elastic mu e -> mu e on the target at rest: the electron energy at angle theta_e,
  // then the muon recoils against it (three-momentum conservation)
  const double me = target.Mass(), Emu = beam[0], pmu = Vec3D(beam).Abs();
  const double r = pmu/(Emu + me), c2 = std::pow(r*std::cos(thetae), 2);
  const double Ee = me*(1. + c2)/(1. - c2);
  const double pe = std::sqrt(std::max(0., Ee*Ee - me*me));
  return std::atan2(pe*std::sin(thetae), pmu - pe*std::cos(thetae));
}

double MUonE_Tracks_Selector::ElasticityDistance(double thetae, double thetamu,
                                                 const Vec4D &beam, const Vec4D &target) const
{
  // distance in the (theta_e, theta_mu) plane to the elastic curve (arXiv:2109.14606
  // Eq. 5.2), minimised over the curve by golden-section search near theta_e
  auto distance2 = [&](double te) {
    const double dm = ElasticMuonAngle(te, beam, target) - thetamu;
    return (te - thetae)*(te - thetae) + dm*dm;
  };
  const double golden = 0.5*(std::sqrt(5.) - 1.);
  double a = std::max(0., thetae - 0.05), b = thetae + 0.05;
  for (int i = 0; i < 60; ++i) {
    const double x1 = b - golden*(b - a), x2 = a + golden*(b - a);
    if (distance2(x1) < distance2(x2)) b = x2; else a = x1;
  }
  return std::sqrt(distance2(0.5*(a + b)));
}

bool MUonE_Tracks_Selector::Trigger(Selector_List &sl)
{
  if (!m_on) return true;
  const Vec4D beam(sl[0].Momentum()), target(sl[1].Momentum());
  auto inside = [](double v, double lo, double hi) {
    return (lo < 0. || v >= lo) && (hi < 0. || v <= hi);
  };

  if (m_maxvisible >= 0) {
    int nvisible = 0;
    for (size_t i = m_nin; i < sl.size(); ++i)
      if (IsElectronLike(sl[i].Flavour()) && sl[i].Momentum()[0] >= m_visemin
          && PolarAngle(sl[i].Momentum(), beam) <= m_visthmax) ++nvisible;
    if (nvisible > m_maxvisible) return m_sel_log->CountingIdentity(false);
  }

  for (size_t im = m_nin; im < sl.size(); ++im) {
    if (!IsMuonLike(sl[im].Flavour())) continue;
    const Vec4D &pmu = sl[im].Momentum();
    const double thmu = PolarAngle(pmu, beam);
    if (!inside(thmu, m_thmumin, m_thmumax) || !inside(pmu[0], m_emumin, -1.)) continue;
    for (size_t ie = m_nin; ie < sl.size(); ++ie) {
      if (!IsElectronLike(sl[ie].Flavour())) continue;
      const Vec4D &pe = sl[ie].Momentum();
      const double the = PolarAngle(pe, beam);
      if (!inside(the, m_thelmin, m_thelmax) || !inside(pe[0], m_eelmin, -1.)) continue;
      if (m_acopmax >= 0. && Acoplanarity(pe, pmu, beam) > m_acopmax) continue;
      if (m_elasmax >= 0. && ElasticityDistance(the, thmu, beam, target) > m_elasmax) continue;
      return m_sel_log->CountingIdentity(true);
    }
  }
  return m_sel_log->CountingIdentity(false);
}

DECLARE_GETTER(MUonE_Tracks_Selector, "MUonE_Tracks", Selector_Base, Selector_Key);

Selector_Base *ATOOLS::Getter<Selector_Base, Selector_Key, MUonE_Tracks_Selector>::
operator()(const Selector_Key &key) const
{
  return new MUonE_Tracks_Selector(key);
}

void ATOOLS::Getter<Selector_Base, Selector_Key, MUonE_Tracks_Selector>::
PrintInfo(std::ostream &str, const size_t width) const
{
  std::string w(width + 4, ' ');
  str<<"MUonE_Tracks: {\n"
     <<w<<"  THETA_MIN_MUON, THETA_MAX_MUON, EMIN_MUON,\n"
     <<w<<"  THETA_MIN_ELECTRON, THETA_MAX_ELECTRON, EMIN_ELECTRON,\n"
     <<w<<"  ACOPLANARITY_MAX, ELASTICITY_MAX (rad),\n"
     <<w<<"  MAX_VISIBLE_EPM, VISIBLE_EMIN, VISIBLE_THETA_MAX }\n"
     <<w<<"  (negative = off; set each looser than the analysis)";
}
