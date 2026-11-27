#include <sstream>
#include <iomanip>
#include "YFS/ACRAIC/Acraic_Base.H"
#include "ATOOLS/Phys/Cluster_Amplitude.H"
#include "METOOLS/Main/Spin_Structure.H"
#include "PHASIC++/Process/Process_Base.H"

#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "MODEL/Main/Running_AlphaQED.H"
#include "EXTAMP/External_ME_Interface.H"
#include "PHASIC++/Process/External_ME_Args.H"

#include <algorithm>

using namespace YFS;


/*
  Derive the emission stages: one per YFS final-state dipole group, leftover
  charged final legs as one more, the initial state last. Each must be
  charge-neutral, sum_{i in g} Q_i theta_i = 0, or the decomposition is refused.
  Stage legs index m_stagemom (external legs, then W_STAGES resonances).
*/
bool Acraic_Base::BuildStages() {
  // theta = -1 incoming, +1 outgoing: w = Q*theta are Sfactor's weights
  if (m_flavs.size() < 4) return false;
  m_stagemom.clear();
  m_resonances.clear();
  for (size_t i(0); i < m_flavs.size(); ++i)
    m_stagemom.push_back(i < 2 ? m_bornmomenta[i] : m_pacraic[i]);

  // plain leg lists become StageGroups without a resonance
  std::vector<StageGroup> handed(m_wgroups);
  for (size_t g(0); g < m_groups.size(); ++g) {
    StageGroup sg;
    sg.externalLegs = m_groups[g];
    handed.push_back(sg);
  }

  // per handed group: its charged, unused legs and, for a decay stage, its
  // resonance as a new m_stagemom entry
  struct FinalGroup { std::vector<int> legs; int resonance = -1; };
  std::vector<FinalGroup> groups;
  std::vector<char> used(m_flavs.size(), 0);
  for (size_t g(0); g < handed.size(); ++g) {
    FinalGroup grp;
    for (size_t k(0); k < handed[g].externalLegs.size(); ++k) {
      const int l(handed[g].externalLegs[k]);
      if (l < 2 || l >= (int)m_flavs.size() || used[l]) continue;
      if (m_flavs[l].Charge() == 0.) continue;
      grp.legs.push_back(l); used[l] = 1;
    }
    if (handed[g].HasResonance()) {
      Resonance r;
      r.flav = handed[g].resonance;
      r.daughters = handed[g].resonanceDaughters;
      r.stagemomIndex = (int)m_stagemom.size();
      Vec4D pw;
      for (size_t k(0); k < r.daughters.size(); ++k) pw += m_pacraic[r.daughters[k]];
      m_stagemom.push_back(pw);
      m_resonances.push_back(r);
      grp.resonance = (int)m_resonances.size() - 1;
    }
    if (!grp.legs.empty() || grp.resonance >= 0) groups.push_back(grp);
  }
  FinalGroup rest;
  for (size_t l(2); l < m_flavs.size(); ++l)
    if (!used[l] && m_flavs[l].Charge() != 0.) rest.legs.push_back((int)l);
  if (!rest.legs.empty()) groups.push_back(rest);
  if (groups.empty()) groups.push_back(FinalGroup());   // neutral final state
  // A charged group folds everything into one flat final stage; a decay
  // stage counts its resonance as incoming.
  auto charge = [&](const FinalGroup &g) {
    double q(0.);
    for (size_t k(0); k < g.legs.size(); ++k) q += m_flavs[g.legs[k]].Charge();
    if (g.resonance >= 0) q -= m_resonances[g.resonance].flav.Charge();
    return q;
  };
  bool neutral(true);
  for (size_t g(0); g < groups.size(); ++g) if (!IsZero(charge(groups[g]))) neutral = false;
  if (!neutral && groups.size() > 1) {
    static bool warned(false);
    if (!warned) { warned = true;
      msg_Debugging()<<METHOD<<"(): a final-state group carries net charge; using"
                <<" one flat final stage instead.\n"; }
    FinalGroup all;
    for (size_t l(2); l < m_flavs.size(); ++l)
      if (m_flavs[l].Charge() != 0.) all.legs.push_back((int)l);
    groups.assign(1, all);
    m_resonances.clear();
    m_stagemom.resize(m_flavs.size());
  }
  m_stagelegs.clear();
  for (size_t g(0); g < groups.size(); ++g) {
    std::vector<StageLeg> st;
    for (size_t k(0); k < groups[g].legs.size(); ++k)
      st.push_back({groups[g].legs[k], m_flavs[groups[g].legs[k]].Charge()});
    if (groups[g].resonance >= 0) {
      Resonance &r(m_resonances[groups[g].resonance]);
      r.decayStage = (int)m_stagelegs.size();
      st.push_back({r.stagemomIndex, -r.flav.Charge()});   // incoming
    }
    m_stagelegs.push_back(st);
  }
  // Production stage: beams plus every resonance as an outgoing leg (the
  // resonance terms cancel against the decay stages in the total eikonal).
  std::vector<StageLeg> ini;
  for (int i(0); i < 2; ++i) ini.push_back({i, -m_flavs[i].Charge()});
  for (size_t r(0); r < m_resonances.size(); ++r)
    ini.push_back({m_resonances[r].stagemomIndex, m_resonances[r].flav.Charge()});
  m_stagelegs.push_back(ini);
  m_initstage = (int)m_stagelegs.size() - 1;
  for (size_t g(0); g < m_stagelegs.size(); ++g) {
    double qsum(0.);
    for (size_t i(0); i < m_stagelegs[g].size(); ++i) qsum += m_stagelegs[g][i].w;
    if (!IsZero(qsum)) {
      static bool warned(false);
      if (!warned) {
        warned = true;
        msg_Error()<<METHOD<<"(): stage "<<g<<" carries net charge "<<qsum
                   <<", so its soft factor is gauge dependent. A valid stage "
                   <<"decomposition partitions the charged legs into "
                   <<"charge-neutral subsets. Refusing this decomposition."
                   <<std::endl;
      }
      return false;
    }
  }
  m_nstages = (int)m_stagelegs.size();
  m_stagereduces.assign(m_nstages, 0);
  m_stagereduces[m_initstage] = 1;   // only initial-stage photons reduce X
  // YFS: MODE ISR with a charged final state: ISR only (see m_isronly)
  m_isronly = false;
  if (!HasFSR())
    for (int g(0); g < m_nstages; ++g)
      if (g != m_initstage && !m_stagelegs[g].empty()) m_isronly = true;
  if (m_isronly) {
    // final-state eikonal weights vanish; legs stay for shifts and vetoes
    for (int g(0); g < m_nstages; ++g)
      if (g != m_initstage)
        for (size_t l(0); l < m_stagelegs[g].size(); ++l) m_stagelegs[g][l].w = 0.;
    static bool shown(false);
    if (!shown) { shown = true;
      msg_Info()<<"ACRAIC: YFS MODE ISR with a charged final state - ISR only: "
                <<"final-state emission vetoed in M_1/M_2, no initial-final "
                <<"boxes or resonance exponentiation."<<std::endl; }
  }
  // YFS: MODE FSR with a charged initial state: FSR only (see m_fsronly)
  m_fsronly = false;
  if (!HasISR())
    for (size_t l(0); l < m_stagelegs[m_initstage].size(); ++l)
      if (m_stagelegs[m_initstage][l].w != 0.) m_fsronly = true;
  if (m_fsronly) {
    for (size_t l(0); l < m_stagelegs[m_initstage].size(); ++l)
      m_stagelegs[m_initstage][l].w = 0.;
    static bool shown(false);
    if (!shown) { shown = true;
      msg_Info()<<"ACRAIC: YFS MODE FSR with a charged initial state - FSR only: "
                <<"initial-state emission vetoed in M_1/M_2, no initial-final "
                <<"boxes or resonance exponentiation."<<std::endl; }
  }
  { static bool shown(false);
    if (!shown) { shown = true;
      msg_Debugging()<<METHOD<<"(): "<<m_nstages<<" stages:";
      for (size_t g(0); g < m_stagelegs.size(); ++g) {
        msg_Debugging()<<" {";
        for (size_t i(0); i < m_stagelegs[g].size(); ++i) {
          const int leg(m_stagelegs[g][i].leg);
          if (i) msg_Debugging()<<",";
          // braced: msg_Debugging() is itself an if, and would take the else
          if (IsResonanceLeg(leg)) {
            msg_Debugging()<<ResonanceOf(leg).flav
                           <<(m_stagelegs[g][i].w*ResonanceOf(leg).flav.Charge() < 0.
                              ? "(in)" : "(out)");
          }
          else {
            msg_Debugging()<<leg;
          }
        }
        msg_Debugging()<<"}"<<(g==(size_t)m_initstage?"(production)":""); }
      msg_Debugging()<<"\n"; } }
  if (WStagesActive()) {
    static bool shown(false);
    if (!shown) { shown = true;
      msg_Info()<<"ACRAIC: W stages active for "<<m_flavs.size()-2
                <<"-fermion final state: "<<m_nstages<<" stages (production with "
                <<m_resonances.size()<<" W legs, one decay stage per W)."
                <<std::endl; }
  }
  return true;
}


bool Acraic_Base::IsResonanceLeg(int leg) const
{
  return leg >= (int)m_flavs.size() && leg < (int)m_stagemom.size();
}

const Acraic_Base::Resonance &Acraic_Base::ResonanceOf(int leg) const
{
  for (size_t r(0); r < m_resonances.size(); ++r)
    if (m_resonances[r].stagemomIndex == leg) return m_resonances[r];
  THROW(fatal_error, "stage leg "+ToString(leg)+" names no resonance");
}

std::vector<int> Acraic_Base::StageExternalLegs(int stage) const
{
  std::vector<int> legs;
  if (stage < 0 || stage >= (int)m_stagelegs.size()) return legs;
  const std::vector<StageLeg> &L(m_stagelegs[stage]);
  // insertion order, each leg once: keeps the momentum sums bit-identical
  // to the no-resonance ordering
  auto add = [&](int leg) {
    if (std::find(legs.begin(), legs.end(), leg) == legs.end()) legs.push_back(leg); };
  for (size_t l(0); l < L.size(); ++l) {
    if (!IsResonanceLeg(L[l].leg)) { add(L[l].leg); continue; }
    const std::vector<int> &d(ResonanceOf(L[l].leg).daughters);
    for (size_t k(0); k < d.size(); ++k) add(d[k]);
  }
  return legs;
}

// Comix mask of a stage's shift entry: the beams for the production stage
// (a final-leg mask would also shift the W lines), else the external legs.
size_t Acraic_Base::StageShiftMask(int stage) const
{
  size_t mask(0);
  if (stage < 0 || stage >= (int)m_stagelegs.size()) return mask;
  if (stage == m_initstage) {
    for (size_t l(0); l < m_stagelegs[stage].size(); ++l) {
      const int leg(m_stagelegs[stage][l].leg);
      if (leg >= 0 && leg < 2) mask = AddLeg(mask, leg);
    }
    return mask;
  }
  const std::vector<int> legs(StageExternalLegs(stage));
  for (size_t l(0); l < legs.size(); ++l)
    if (legs[l] >= 0 && legs[l] < (int)m_flavs.size()) mask = AddLeg(mask, legs[l]);
  // the mask names the stage's whole system (neutral hadrons in, Born photons out)
  if (SingleFinalSystem(stage))
    for (size_t l(2); l < m_flavs.size(); ++l)
      if (m_flavs[l].Charge() == 0. && !m_flavs[l].IsPhoton()) mask = AddLeg(mask, l);
  return mask;
}

bool Acraic_Base::SingleFinalSystem(int stage) const
{
  if (stage == m_initstage || WStagesActive() || !m_resonances.empty()) return false;
  for (int g(0); g < (int)m_stagelegs.size(); ++g)
    if (g != m_initstage && g != stage && !m_stagelegs[g].empty()) return false;
  return true;
}

namespace {
  // Every non-empty sub-system of the legs in `legs` (a leg set), as leg sets.
  std::vector<size_t> NonEmptySubSystems(const size_t legs, const size_t nlegs)
  {
    std::vector<size_t> members;
    for (size_t l(0); l < nlegs; ++l) if (HasLeg(legs, l)) members.push_back(l);
    std::vector<size_t> subsystems;
    for (size_t pick(1); pick < NumLegSubsets(members.size()); ++pick) {
      size_t sub(0);
      for (size_t j(0); j < members.size(); ++j)
        if (HasLeg(pick, j)) sub = AddLeg(sub, members[j]);
      subsystems.push_back(sub);
    }
    return subsystems;
  }
}

// YFS: IFI false. Vetoes keeping only the Comix diagrams in which each
// explicit photon is emitted from the stage this partition puts it on.
// ISR only (m_isronly): a final state with more than one sub-system (W pairs
// decaying in the process, single-W and t-channel diagrams) has emission inside
// a sub-system that never passes through a current of the whole final stage:
// in e+e- -> W+W- -> 4f the nu_e t-channel diagrams have no such current, so
// the decay photon of W- -> mu nubar gamma would survive with its W back on
// resonance. Every sub-system of the final stage plus the photons is vetoed
// there. For a single pair the extra masks ({q,gamma}, {qbar,gamma}) only sit
// inside diagrams the whole-stage veto removes already.
void Acraic_Base::AddPlacementVetoes(const std::vector<int> &photons,
                                   PropShifts &sh) const
{
  if (m_stage.size() != m_allphotons.size()) return;
  // every placement of the explicit photons: which of them sit on stage g
  std::vector<std::vector<bool> > placements(1, std::vector<bool>(photons.size(), false));
  for (size_t q(0); q < photons.size(); ++q) {
    const size_t n(placements.size());
    for (size_t a(0); a < n; ++a) {
      std::vector<bool> on(placements[a]);
      on[q] = true;
      placements.push_back(on);
    }
  }
  const size_t first(m_flavs.size());   // Comix leg of the first explicit photon
  for (int g(0); g < m_nstages; ++g) {
    if (g == m_initstage) continue;
    const size_t stagelegs(StageShiftMask(g));
    if (stagelegs == 0) continue;
    std::vector<bool> actual(photons.size(), false);
    for (size_t q(0); q < photons.size(); ++q)
      actual[q] = (m_stage[photons[q]] == g);
    const std::vector<size_t> systems(m_isronly ? NonEmptySubSystems(stagelegs, m_flavs.size())
                                                : std::vector<size_t>(1, stagelegs));
    for (size_t a(0); a < placements.size(); ++a) {
      if (placements[a] == actual) continue;
      for (const size_t system : systems) {
        size_t legs(system);
        for (size_t q(0); q < photons.size(); ++q)
          if (placements[a][q]) legs = AddLeg(legs, first + q);
        sh.push_back(PHASIC::Process_Base::VetoEntry(legs));
      }
    }
  }
}

std::string Acraic_Base::NoIFIRefusal()
{
  if (!HasFSR()) return "";   // nothing to interfere with
  if (m_nstages != 2)
    return "it needs exactly one initial and one final stage (e+e- -> f fbar), "
           "this process has "+ToString(m_nstages)+" stages";
  if (m_bhabha || BornHasExchangeLine())
    return "the Born has a t-channel exchange line; the split by emitting "
           "stage is not gauge invariant there";
  if (WStagesActive()) return "W stages are active";
  if (ResonanceExponentiation())
    return "ACRAIC: RESONANCE_EXPONENTIATION exponentiates an initial-final "
           "logarithm";
  static const beta1legs::code legsmode(Settings::GetMainSettings()["ACRAIC"]
                                        ["BETA1_LEGS"].Get<beta1legs::code>());
  if (legsmode == beta1legs::balanced)
    return "ACRAIC: BETA1_LEGS balanced evaluates M_1 without propagator "
           "shifts, which carry the placement vetoes";
  if (m_hasvirtual && !AcraicOwnVirtual()
      && m_acraicvirtsrc != acraicvirt::none)
    msg_Error()<<"YFS: IFI false with an external virtual: its initial-final "
               <<"boxes (IR-subtracted) stay in both columns. For no IFI at "
               <<"all use YFS: ACRAIC_Virtual: acraic (vertices only)."<<std::endl;
  msg_Info()<<"YFS: IFI false - no initial-final interference: incoherent "
            <<"partitions, M_1/M_2 split by emitting stage, no IF form factor, "
            <<"no IF boxes in ACRAIC's own virtual."<<std::endl;
  return "";
}

// ACRAIC: PSEUDOFLUX_MASSIVE: beta(s_pre)/beta(s_Q) of a two-body final stage
std::string Acraic_Base::ProbeN1Line() const
{
  std::ostringstream o; o << std::setprecision(17);
  for (size_t i(0); i < m_pacraic.size(); ++i)
    o << " p" << i << "=" << m_pacraic[i][0] << "," << m_pacraic[i][1] << "," << m_pacraic[i][2] << "," << m_pacraic[i][3];
  for (size_t i(0); i < m_allphotons.size(); ++i)
    o << " k" << i << "=" << m_allphotons[i][0] << "," << m_allphotons[i][1] << "," << m_allphotons[i][2] << "," << m_allphotons[i][3];
  o << " rho0=" << m_result0 << " rho1=" << m_result1 << " rhocrude=" << m_rhocrud
    << " pflux=" << m_pflux << " pfluxmass=" << m_pfluxmass << " svarQ=" << m_svarQ;
  return o.str();
}

double Acraic_Base::StagePairFluxMass(int stage) const
{
  if (!m_pfluxmassive) return 1.;
  const std::vector<int> legs(StageExternalLegs(stage));
  if (legs.size() != 2 || legs[0] < 0 || legs[1] < 0 ||
      legs[0] >= (int)m_flavs.size() || legs[1] >= (int)m_flavs.size()) return 1.;
  const double m1(m_flavs[legs[0]].HadMass()), m2(m_flavs[legs[1]].HadMass());
  if (m1 <= 0. && m2 <= 0.) return 1.;
  const Vec4D q(StageSystemMomentum(stage)), K(StagePhotonSum(stage, -1));
  const double sQ(q.Abs2()), sP((q + K).Abs2());
  if (sQ <= 0. || sP <= 0.) return 1.;
  auto lam = [](double x, double y, double z)
    { return x*x + y*y + z*z - 2.*x*y - 2.*x*z - 2.*y*z; };
  const double lQ(lam(sQ, m1*m1, m2*m2)), lP(lam(sP, m1*m1, m2*m2));
  if (!(lQ > 0.) || !(lP > 0.)) return 1.;
  return sqrt(lP/lQ)*sQ/sP;
}

Vec4D Acraic_Base::StageSystemMomentum(int stage) const
{
  Vec4D q;
  if (stage < 0 || stage >= (int)m_stagelegs.size()) return q;
  const std::vector<int> legs(StageExternalLegs(stage));
  for (size_t l(0); l < legs.size(); ++l)
    if (legs[l] >= 0 && legs[l] < (int)m_pacraic.size()) q += m_pacraic[legs[l]];
  return q;
}

Vec4D Acraic_Base::StagePhotonSum(int stage, int iphot, int lphot) const
{
  Vec4D K;
  if (m_stage.size() != m_allphotons.size()) return K;
  for (size_t i(0); i < m_allphotons.size(); ++i)
    if ((int)i != iphot && (int)i != lphot && m_stage[i] == stage)
      K += m_allphotons[i];
  return K;
}

Acraic_Base::LegMomentum
Acraic_Base::StageLegMomentum(const StageLeg &l, int iphot,
                            const Vec4D_Vector &p) const
{
  LegMomentum m;
  if (!IsResonanceLeg(l.leg)) {
    if (l.leg >= 0 && l.leg < (int)p.size()) m.num = m.pole = p[l.leg];
    return m;
  }
  const Resonance &r(ResonanceOf(l.leg));
  for (size_t k(0); k < r.daughters.size(); ++k)
    if (r.daughters[k] < (int)p.size()) m.num += p[r.daughters[k]];
  m.pole = m.num;
  if (m_weikonal == weikonal::partition && r.decayStage >= 0)
    m.pole += StagePhotonSum(r.decayStage, iphot);
  return m;
}

Complex Acraic_Base::StageCurrent(int stage, int iphot, const Vec4D &k, int hel,
                                const Vec4D_Vector &p)
{
  Complex tot(0., 0.);
  if (stage < 0 || stage >= (int)m_stagelegs.size()) return tot;
  const std::vector<StageLeg> &L(m_stagelegs[stage]);
  for (size_t l(0); l < L.size(); ++l) {
    if (L[l].w == 0.) continue;
    const LegMomentum m(StageLegMomentum(L[l], iphot, p));
    tot += L[l].w * SfactorLeg(m.num, m.pole, k, hel);
  }
  return tot;
}

void Acraic_Base::RecomputeResonanceSfactors()
{
  if (!WStagesActive() || m_weikonal == weikonal::daughters) return;
  if ((int)m_Sfac.size() != m_nstages) return;
  for (int g(0); g < m_nstages; ++g) {
    bool hasres(false);
    for (size_t l(0); l < m_stagelegs[g].size(); ++l)
      if (IsResonanceLeg(m_stagelegs[g][l].leg)) hasres = true;
    if (!hasres) continue;
    for (size_t i(0); i < m_allphotons.size() && i < m_Sfac[g].size(); ++i)
      m_Sfac[g][i] = StageCurrent(g, (int)i, m_allphotons[i], m_PhoHel[i], m_pacraic);
  }
}


void Acraic_Base::CalculateSfactors() {
  if (!BuildStages()) { m_Sfac.clear(); return; }
  m_Sfac.assign(m_nstages, std::vector<Complex>());
  // ACRAIC: TNP_IFI_SPLIT line: the same currents with the reversed line at -w
  const bool line(m_tnpifi && m_tnpifisplit == tnpifisplit::line);
  if (line) {
    TnpIfiLineSetup();
    m_Sfacflip.assign(m_nstages, std::vector<Complex>());
  }
  for (size_t i(0); i < m_allphotons.size(); ++i)
    for (int g(0); g < m_nstages; ++g) {
      // the stage's eikonal current, sum_l w_l S(p_l, k), w = Q*theta
      const std::vector<StageLeg> &L(m_stagelegs[g]);
      Complex sg(0., 0.), sgflip(0., 0.);
      for (size_t l(0); l < L.size(); ++l) {
        const Complex sl(L[l].w * SfactorLeg(m_stagemom[L[l].leg], m_allphotons[i],
                                             m_PhoHel[i]));
        sg += sl;
        if (line) sgflip += TnpIfiLineSign(L[l].leg)*sl;
      }
      m_Sfac[g].push_back(sg);
      if (line) m_Sfacflip[g].push_back(sgflip);
    }
  // a resonance leg sits at its daughters here; under W_EIKONAL 1 the
  // partition loop moves its pole per partition

  // closure: sum_g s_g(k) = sum_{all legs i} w_i S(p_i,k), every emitter once
  // (ISR only: the final legs carry weight 0 on purpose)
  if (m_checkxs && !SingleSided()) {
    for (size_t i(0); i < m_allphotons.size(); ++i) {
      Complex tot(0., 0.), sum(0., 0.);
      for (size_t l(0); l < m_flavs.size() && l < m_stagemom.size(); ++l) {
        const double w(m_flavs[l].Charge() * (l < 2 ? -1. : +1.));
        tot += w * SfactorLeg(m_stagemom[l], m_allphotons[i], m_PhoHel[i]);
      }
      for (int g(0); g < m_nstages; ++g) sum += m_Sfac[g][i];
      const double den(std::abs(tot) + std::abs(sum));
      const double rel(den > 0. ? std::abs(sum - tot)/den : 0.);
      if (rel > 1e-10) {
        static bool warned(false);
        if (!warned) {
          warned = true;
          msg_Error()<<METHOD<<"(): stage closure violated, |sum_g s_g - s| / "
                     <<"scale = "<<rel<<". The stage decomposition is counting "
                     <<"an emitter twice or missing one."<<std::endl;
        }
      }
    }
  }
}


// Exact momentum conservation of what Comix is handed: the final legs and all
// photons projected onto the beams' momentum and onto their mass shells.
bool Acraic_Base::RepairMomentumBalance()
{
  if (m_pacraic.size() < 3) return false;
  std::vector<Vec4D*> v;
  std::vector<double> m2;
  for (size_t i(2); i < m_pacraic.size(); ++i) {
    v.push_back(&m_pacraic[i]);
    m2.push_back(sqr(i < m_flavs.size() ? m_flavs[i].Mass() : 0.));
  }
  for (size_t i(0); i < m_isrphotons.size(); ++i) { v.push_back(&m_isrphotons[i]); m2.push_back(0.); }
  for (size_t i(0); i < m_fsrphotons.size(); ++i) { v.push_back(&m_fsrphotons[i]); m2.push_back(0.); }
  const size_t n(v.size());
  if (n < 2) return false;
  const Vec4D P(m_pacraic[0] + m_pacraic[1]);
  const double scale(P[0] > 0. ? P[0] : 1.);
  for (int pass(0); pass < 3; ++pass) {
    Vec4D R(P);
    for (size_t i(0); i < n; ++i) R -= *v[i];
    double rmax(0.);
    std::vector<double> r(n);
    for (size_t i(0); i < n; ++i) {
      r[i] = m2[i] - v[i]->Abs2();
      rmax = Max(rmax, dabs(r[i]));
    }
    const double rn(sqrt(sqr(R[0]) + sqr(R[1]) + sqr(R[2]) + sqr(R[3])));
    // already at rounding: leave the point alone
    if (rn < 1e-15*scale && rmax < 1e-15*scale*scale) break;
    // A Lambda = b with A = n 1 - sum_i u_i u_i^T / |u_i|^2, u_i = G p_i
    double A[4][4], b[4];
    for (int a(0); a < 4; ++a) {
      b[a] = R[a];
      for (int c(0); c < 4; ++c) A[a][c] = (a == c ? double(n) : 0.);
    }
    std::vector<double> inv(n);
    for (size_t i(0); i < n; ++i) {
      const Vec4D &p(*v[i]);
      const double u[4] = {p[0], -p[1], -p[2], -p[3]};
      const double nn(u[0]*u[0] + u[1]*u[1] + u[2]*u[2] + u[3]*u[3]);
      inv[i] = nn > 0. ? 1./nn : 0.;
      for (int a(0); a < 4; ++a) {
        b[a] -= 0.5*r[i]*u[a]*inv[i];
        for (int c(0); c < 4; ++c) A[a][c] -= u[a]*u[c]*inv[i];
      }
    }
    // Gaussian elimination with partial pivoting
    double L[4] = {0., 0., 0., 0.};
    int piv[4] = {0, 1, 2, 3};
    for (int c(0); c < 4; ++c) {
      int best(c);
      for (int a(c + 1); a < 4; ++a)
        if (dabs(A[piv[a]][c]) > dabs(A[piv[best]][c])) best = a;
      std::swap(piv[c], piv[best]);
      const double d(A[piv[c]][c]);
      if (d == 0.) return false;
      for (int a(c + 1); a < 4; ++a) {
        const double f(A[piv[a]][c]/d);
        if (f == 0.) continue;
        for (int cc(c); cc < 4; ++cc) A[piv[a]][cc] -= f*A[piv[c]][cc];
        b[piv[a]] -= f*b[piv[c]];
      }
    }
    for (int c(3); c >= 0; --c) {
      double x(b[piv[c]]);
      for (int cc(c + 1); cc < 4; ++cc) x -= A[piv[c]][cc]*L[cc];
      L[c] = x/A[piv[c]][c];
    }
    for (size_t i(0); i < n; ++i) {
      Vec4D &p(*v[i]);
      const double u[4] = {p[0], -p[1], -p[2], -p[3]};
      const double mu((0.5*r[i] - (u[0]*L[0] + u[1]*L[1] + u[2]*L[2] + u[3]*L[3]))*inv[i]);
      for (int a(0); a < 4; ++a) p[a] += L[a] + mu*u[a];
    }
  }
  return true;
}


void Acraic_Base::PartitionStart(int &last) {
  const bool fsr(HasFSR());
  static const double softcut(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                              ["SOFT_PARTITION_CUT"].Get<double>());
  // YFS: IFI false: no collapse - a collapsed photon carries the coherent
  // total eikonal, i.e. its soft initial-final interference
  const double cut(m_ifi ? softcut : 0.);
  const size_t n(m_allphotons.size());
  m_stage.assign(n, fsr ? 0 : m_initstage);
  m_fixedstage.assign(n, 0);
  size_t nfree(0);
  for (size_t i(0); i < n; ++i) {
    const double x(m_s > 0. ? 2.*m_allphotons[i][0]/sqrt(m_s) : 1.);
    // FSR only (m_fsronly): nothing to enumerate, as for ISR only
    if (fsr && !m_fsronly && x >= cut && (int)m_Sfac.size() == m_nstages) { ++nfree; continue; }
    // fixed: the stage with the largest eikonal is its natural emitter
    m_fixedstage[i] = 1;
    int best(m_initstage); double bmax(-1.);
    if ((int)m_Sfac.size() == m_nstages)
      for (int g(0); g < m_nstages; ++g)
        if (i < m_Sfac[g].size() && std::abs(m_Sfac[g][i]) > bmax)
          { bmax = std::abs(m_Sfac[g][i]); best = g; }
    m_stage[i] = fsr ? best : m_initstage;
  }
  last = (fsr && nfree > 0) ? 0 : 1;
}


void Acraic_Base::PartitionPlus(int &last) {
  const size_t n(m_stage.size());
  if (n == 0) { last = 2; return; }
  // odometer in base m_nstages over the enumerated photons, least
  // significant photon first
  size_t i(0);
  for (; i < n; ++i) {
    if (m_fixedstage.size() == n && m_fixedstage[i]) continue;
    if (++m_stage[i] < m_nstages) break;
    m_stage[i] = 0;
  }
  if (i == n) { last = 2; return; }   // carried off the top: enumeration done
  // last = 1: final partition, the caller processes it and stops
  bool atmax(true);
  for (size_t j(0); j < n; ++j) {
    if (m_fixedstage.size() == n && m_fixedstage[j]) continue;
    if (m_stage[j] != m_nstages - 1) { atmax = false; break; }
  }
  last = atmax ? 1 : 0;
}


void Acraic_Base::MakePhotonHel() {
  m_PhoHel.clear();
  for (size_t i(0); i < m_allphotons.size(); ++i)
    m_PhoHel.push_back(ran->Get() < 0.5 ? 1 : -1);
}


Acraic_Base::StageTableSwap::StageTableSwap(Acraic_Base &cb) :
  c(cb), legs(cb.m_stagelegs), mom(cb.m_stagemom), res(cb.m_resonances),
  sfac(cb.m_Sfac), stage(cb.m_stage), fixed(cb.m_fixedstage),
  reduces(cb.m_stagereduces), wgroups(cb.m_wgroups), groups(cb.m_groups),
  initstage(cb.m_initstage), nstages(cb.m_nstages) {}

Acraic_Base::StageTableSwap::~StageTableSwap()
{
  c.m_stagelegs = legs; c.m_stagemom = mom; c.m_resonances = res;
  c.m_Sfac = sfac; c.m_stage = stage; c.m_fixedstage = fixed;
  c.m_stagereduces = reduces; c.m_wgroups = wgroups; c.m_groups = groups;
  c.m_initstage = initstage; c.m_nstages = nstages;
}

// Whether photon j is below the beta_1 cut y = 2k.S/S^2 in every partition
// (largest y: all other photons on the initial stage).
bool Acraic_Base::Beta1NeverEvaluated(size_t j) const
{
  static const double xcut(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                           ["BETA1_XCUT"].Get<double>());
  if (j >= m_allphotons.size() || m_pacraic.size() < 2 || WStagesActive())
    return false;
  Vec4D S(m_pacraic[0] + m_pacraic[1]);
  for (size_t i(0); i < m_allphotons.size(); ++i)
    if (i != j) S -= m_allphotons[i];
  if (!(S.Abs2() > 0.)) return false;
  return !(Beta1Softness(m_allphotons[j], S) > xcut);
}

double Acraic_Base::Beta1Softness(const Vec4D &k, const Vec4D &S) const
{
  const double S2(S.Abs2());
  if (!(S2 > 0.)) return 0.;
  const double scale2(m_b1softscale2 > 0. && m_b1softscale2 < S2 ? m_b1softscale2 : S2);
  return 2.*(k*S)/scale2;
}

/*
  BETA1_BELOW_XCUT next_to_soft expands M_1 in the photon momentum against
  every scale of the Born. With BETA1_SOFT_SCALE beams the cut measures
  2 k.S against S^2 only, and a photon below it can still move a small
  invariant of the Born by a factor (peripheral pairs, pairs near threshold:
  in mu e -> mu e e+ e- the eikonal misses M_1 by factors 1 to 14 at
  x = 1e-3). Such a photon gets the exact M_1 instead.
*/
bool Acraic_Base::SoftForEveryBornInvariant(const Vec4D &k, const Vec4D &S) const
{
  static const double xcut(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                           ["BETA1_XCUT"].Get<double>());
  const double S2(S.Abs2());
  if (!(S2 > 0.)) return false;
  const double scale2(m_bornscale2 > 0. && m_bornscale2 < S2 ? m_bornscale2 : S2);
  return !(2.*(k*S)/scale2 > xcut);
}

double Acraic_Base::SmallestBornInvariant(const Vec4D_Vector &p) const
{
  double smallest(-1.);
  auto take = [&smallest](double inv) {
    if (inv > 0. && (smallest < 0. || inv < smallest)) smallest = inv; };
  const size_t n(Min(p.size(), m_flavs.size()));
  for (size_t i(0); i < n; ++i) {
    if (m_flavs[i].Charge() == 0.) continue;
    for (size_t j(Max(i + 1, (size_t)2)); j < n; ++j) {
      const bool beam(i < 2);
      if (beam && m_flavs[j] == m_flavs[i]) take(dabs((p[i] - p[j]).Abs2()));
      if (!beam && m_flavs[j] == m_flavs[i].Bar()) take((p[i] + p[j]).Abs2());
    }
  }
  return smallest;
}

void Acraic_Base::ResolveBeta1SoftScale()
{
  static const beta1softscale::code mode(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                                         ["BETA1_SOFT_SCALE"].Get<beta1softscale::code>());
  m_b1softscale2 = -1.;
  // the physical legs and the Born point the event was generated from
  double inv(SmallestBornInvariant(m_pacraic));
  if (m_bornmomenta.size() == m_flavs.size()) {
    const double born(SmallestBornInvariant(m_bornmomenta));
    if (born > 0. && (inv < 0. || born < inv)) inv = born;
  }
  m_bornscale2 = inv;
  if (mode != beta1softscale::born_invariant) return;
  m_b1softscale2 = inv;
  static bool shown(false);
  if (!shown) { shown = true;
    msg_Info()<<"ACRAIC: BETA1_SOFT_SCALE born_invariant - BETA1_XCUT is taken "
              <<"against the smallest two-leg invariant of the Born (|t| of the "
              <<"charged lines, final pair masses) where that is below s."<<std::endl; }
}

/*
  Next-to-soft flux of photon j without beta_1: X^2/(X + k)^2 on the initial
  stage, (q + K)^2/(q + K - k)^2 on a final stage.
*/
double Acraic_Base::NextToSoftFlux(size_t j) const
{
  if (j >= m_allphotons.size() || j >= m_stage.size()) return 1.;
  const int g(m_stage[j]);
  const Vec4D &k(m_allphotons[j]);
  Vec4D with, without;
  if (g == m_initstage) {
    with = m_pacraic[0] + m_pacraic[1] - StagePhotonSum(g, -1);
    without = with + k;
  } else {
    if (g < 0 || g >= (int)m_stagelegs.size() || m_stagelegs[g].empty()) return 1.;
    without = StageSystemMomentum(g) + StagePhotonSum(g, (int)j);
    with = without + k;
  }
  const double a(with.Abs2()), b(without.Abs2());
  return (a > 0. && b > 0.) ? a/b : 1.;
}

/*
  CRUDE_FROM_GENERATOR: the crude on the generator's flat dipole groups, so
  rho_crude is the generator's density (as InfraredSubtractedME_0_0). Returns
  < 0 if it cannot be built.
*/
double Acraic_Base::CrudeFromGenerator()
{
  static const bool crudeborn(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                             ["CRUDE_BORN"].SetDefault(true).Get<bool>());
  static const pseudoflux::code pfmode(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                          ["NO_PSEUDOFLUX"].Get<pseudoflux::code>());
  if (!crudeborn || !m_comixborn || !m_cxbalignok
      || m_pacraic.size() != m_flavs.size() || m_flavs.size() < 4) return -1.;
  if (m_flavs.size() > 4 && m_prefsr.size() != m_flavs.size()) return -1.;
  if (m_PhoHel.size() != m_allphotons.size()) return -1.;
  StageTableSwap keep(*this);
  // the generator's stages: the flat groups, no resonance
  m_wgroups.clear();
  m_groups = m_crudegroups;
  CalculateSfactors();
  if ((int)m_Sfac.size() != m_nstages
      || (!m_allphotons.empty() && m_Sfac[0].size() != m_allphotons.size()))
    return -1.;
  int last(0);
  PartitionStartCollapsed(last);
  const int nhel(Amplitude::NHel());
  double rho(0.);
  for (;;) {
    Vec4D PX(m_pacraic[0] + m_pacraic[1]);
    Complex sProd(1., 0.);
    double crudeprod(1.);
    bool crudefixed(false);
    for (size_t j(0); j < m_allphotons.size(); ++j) {
      Complex sj(0., 0.);
      if (m_fixedstage.size() == m_allphotons.size() && m_fixedstage[j]) {
        double inc(0.);
        for (int g(0); g < m_nstages; ++g) {
          sj += m_Sfac[g][j]; inc += std::norm(m_Sfac[g][j]); }
        crudeprod *= inc;
        crudefixed = true;
      } else {
        sj = m_Sfac[m_stage[j]][j];
        crudeprod *= std::norm(sj);
      }
      sProd *= sj;
      if (m_stagereduces[m_stage[j]]) PX -= m_allphotons[j];
    }
    const double X2(PX.Abs2());
    if (X2 > 0. && m_svarQ > 0.) {
      double pflux(1.);
      if (pfmode != pseudoflux::neither)
        for (int g(0); g < m_nstages; ++g) {
          if (g == m_initstage || m_stagelegs[g].empty()) continue;
          const Vec4D q(StageSystemMomentum(g)), K(StagePhotonSum(g, -1));
          const double q2(q.Abs2());
          if (q2 > 0.) pflux *= (q + K).Abs2()/q2;
          pflux *= StagePairFluxMass(g);
        }
      // the generator's Born at its own point, as InfraredSubtractedME_0_0
      Vec4D_Vector pb;
      Amplitude Cred;
      // ACRAIC: CRUDE_BORN_LEGS stage beyond 2 -> 2, as InfraredSubtractedME_0_0
      static const crudebornlegs::code cbl(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                                           ["CRUDE_BORN_LEGS"].Get<crudebornlegs::code>());
      const bool legs(m_flavs.size() == 4 ? BornLegsAt(PX, pb)
                      : cbl == crudebornlegs::stage ? StageBornAt(PX, pb)
                                                    : GeneratorBornAt(PX, pb));
      if (!legs || !ComixBornAmplitude(pb, Cred, NULL, -1., -1.)) return -1.;
      const double crudered((pfmode == pseudoflux::neither ? 1. : pflux) * (m_s/X2)
                            * (crudefixed ? crudeprod : std::norm(sProd)));
      double rc(0.);
      for (int f(0); f < nhel; ++f)
        rc += crudered * std::norm(m_cxbalign.m_A[f]
                                   * Cred.m_A[FlipLegs(f, ComixLegFlips(Amplitude::s_nlegs))]);
      rho += rc/4.;
    }
    if (last == 1) break;
    PartitionPlus(last);
    if (last == 2) break;
  }
  return rho;
}

// YFS: BORN_PHOTON_CHANNELS stage: the crude of another assignment of the Born photons
double Acraic_Base::CrudeOfPhotonAssignment(const std::vector<size_t> &slot,
                                            const std::vector<size_t> &pick)
{
  const size_t nb(slot.size()), np(m_allphotons.size());
  if (pick.size() != nb || m_pacraic.size() != m_flavs.size()
      || m_allphotons_lab.size() != np || m_prefsr.size() != m_flavs.size())
    return -1.;
  for (size_t a(0); a < nb; ++a)
    if (slot[a] < 2 || slot[a] >= m_pacraic.size() || pick[a] >= nb + np) return -1.;
  // candidates in the ACRAIC frame and in the lab (GeneratorBornAt reads the
  // lab pre-FSR legs)
  Vec4D_Vector cand, candlab;
  for (size_t a(0); a < nb; ++a) { cand.push_back(m_pacraic[slot[a]]); candlab.push_back(m_prefsr[slot[a]]); }
  for (size_t j(0); j < np; ++j) { cand.push_back(m_allphotons[j]); candlab.push_back(m_allphotons_lab[j]); }
  std::vector<char> inborn(nb + np, 0);
  for (size_t a(0); a < nb; ++a) {
    if (inborn[pick[a]]) return -1.;
    inborn[pick[a]] = 1;
  }
  // Born photons that leave, in slot order, fill the places of the YFS photons
  // that enter, in photon order
  std::vector<size_t> leaving, entering;
  for (size_t a(0); a < nb; ++a) if (!inborn[a]) leaving.push_back(a);
  for (size_t j(0); j < np; ++j) if (inborn[nb + j]) entering.push_back(j);
  if (leaving.size() != entering.size()) return -1.;
  const Vec4D_Vector pac(m_pacraic), pre(m_prefsr), pho(m_allphotons), pholab(m_allphotons_lab);
  for (size_t a(0); a < nb; ++a) {
    m_pacraic[slot[a]] = cand[pick[a]];
    m_prefsr[slot[a]] = candlab[pick[a]];
  }
  for (size_t i(0); i < entering.size(); ++i) {
    m_allphotons[entering[i]] = cand[leaving[i]];
    m_allphotons_lab[entering[i]] = candlab[leaving[i]];
  }
  const double rho(CrudeFromGenerator());
  m_pacraic = pac; m_prefsr = pre; m_allphotons = pho; m_allphotons_lab = pholab;
  return rho;
}

/*
  Photons below SOFT_PARTITION_CUT, and the softest beyond
  MAX_PARTITION_PHOTONS, are not enumerated: they keep a fixed stage and
  carry the total eikonal s_tot(k) (m_sactu).
*/
void Acraic_Base::PartitionStartCollapsed(int &last) {
  static const size_t maxphot(Settings::GetMainSettings()["ACRAIC"]["MAX_PARTITION_PHOTONS"]
                              .SetDefault(100).Get<int>());
  if (m_allphotons.size() > maxphot) {
    static bool warned(false);
    if (!warned) {
      warned = true;
      msg_Error()<<METHOD<<"(): "<<m_allphotons.size()<<" photons would need "
                 <<m_nstages<<"^"<<m_allphotons.size()<<" partitions. Above "
                 <<"ACRAIC: MAX_PARTITION_PHOTONS = "<<maxphot<<" the softest "
                 <<"photons are collapsed (fixed stage, total eikonal, as "
                 <<"below SOFT_PARTITION_CUT) until that many are left to "
                 <<"enumerate. Reported once."
                 <<(m_ifi ? "" : " With YFS: IFI false a collapsed photon "
                    "keeps its soft initial-final interference.")<<std::endl;
    }
    PartitionStart(last);
    size_t nfree(0);
    for (size_t j(0); j < m_allphotons.size(); ++j)
      if (!m_fixedstage[j]) ++nfree;
    while (nfree > maxphot) {
      size_t js(m_allphotons.size()); double emin(-1.);
      for (size_t j(0); j < m_allphotons.size(); ++j)
        if (!m_fixedstage[j] && (emin < 0. || m_allphotons[j][0] < emin))
          { emin = m_allphotons[j][0]; js = j; }
      if (js == m_allphotons.size()) break;
      m_fixedstage[js] = 1;
      int best(m_initstage); double bmax(-1.);
      for (int g(0); g < m_nstages; ++g)
        if (js < m_Sfac[g].size() && std::abs(m_Sfac[g][js]) > bmax)
          { bmax = std::abs(m_Sfac[g][js]); best = g; }
      m_stage[js] = HasFSR() ? best : m_initstage;
      --nfree;
    }
    last = (HasFSR() && nfree > 0) ? 0 : 1;
  } else {
    PartitionStart(last);
  }
}

void Acraic_Base::Calculate() {
  // lab copies first: everything below boosts into the ACRAIC frame
  m_allphotons_lab = m_isrphotons;
  m_allphotons_lab.insert(m_allphotons_lab.end(),
                          m_fsrphotons.begin(), m_fsrphotons.end());
  for (size_t i(0); i < m_isrphotons.size(); ++i) m_cms.Boost(m_isrphotons[i]);
  for (size_t i(0); i < m_fsrphotons.size(); ++i) m_cms.Boost(m_fsrphotons[i]);
  for (size_t i(0); i < m_bornmomenta.size(); ++i) m_cms.Boost(m_bornmomenta[i]);

  m_justdumped = false;
  m_rhocrud = 0.0;
  m_resexp.clear();
  m_resexpdv = 0.;
  m_resexpdh.clear();
  // ACRAIC: IFI 0 sums the partitions incoherently, sum_p |A_p|^2 (KKMC
  // KeyINT = 0), at ORDER 1; collapsed soft photons stay coherent.
  static const bool coh(Settings::GetMainSettings()["ACRAIC"]["IFI"]
                        .SetDefault(true).Get<bool>());
  m_ifi_coherent = coh || m_order == 2;
  // YFS: IFI false: incoherent at every order, with placement vetoes in M_1, M_2
  if (!m_ifi) m_ifi_coherent = false;
  m_inc00 = m_inc11 = m_inc01 = 0.;
  m_inc22 = m_inc12 = m_inc02 = m_incbv = m_incbo = 0.;
  BuildAcraicMomenta();
  RepairMomentumBalance();
  ZerAmplit();
  m_allphotons = m_isrphotons;
  m_allphotons.insert(m_allphotons.end(),
                      m_fsrphotons.begin(), m_fsrphotons.end());
  MakePhotonHel();
  CalculateSfactors();
  // stage decomposition refused (charged stage): no ACRAIC weight
  if ((int)m_Sfac.size() != m_nstages
      || (!m_allphotons.empty() && m_Sfac[0].size() != m_allphotons.size())) {
    m_nparts = 0;
    return;
  }
  BuildResonanceExponents();   // ACRAIC: RESONANCE_EXPONENTIATION
  m_spincache.resize(1);
  m_spinvalid.assign(m_spincache.size(), 0);
  m_realphot.assign(m_allphotons.size(), Amplitude());
  m_realphotM1.assign(RealVirtualMode() == acraicrv::averaged ||
                     RealVirtualMode() == acraicrv::helicity ||
                     RealVirtualMode() == acraicrv::isr_nll ||
                     RealVirtualMode() == acraicrv::hybrid ? m_allphotons.size() : 0,
                      Amplitude());
  // the outgoing fermion pair's invariant, not legs 2 and 3 (e.g. H l+ l-)
  m_svarQ = (m_pacraic[m_if1] + m_pacraic[m_if2]).Abs2();
  m_sQ    = m_svarQ;
  MakePropT(m_pacraic);

  
  BuildComixBornAlignment();
  // YFS: IFI false: refused once per Born process (retried if the
  // exchange-line probe has not resolved yet).
  if (!m_ifi && !m_noifiok.count(p_bornproc)) {
    const std::string why(NoIFIRefusal());
    if (!why.empty()) THROW(fatal_error, "YFS: IFI false is not available: "+why);
    if (!HasFSR() || m_exchline.count(p_bornproc)) m_noifiok[p_bornproc] = true;
  }
  BuildResonanceBornDelta();   // after the alignment: it uses m_comixflip
  // ACRAIC: TCHANNEL_REDUCED_BORN
  ResolveReducedBorn();
  ResolveBeta1SoftScale();

  int last(0), nparts(0);
  PartitionStartCollapsed(last);
  if (m_allphotons.size() > m_maxnphot) m_maxnphot = m_allphotons.size();
  // ACRAIC: ORDER 2 - which photons can form beta_2 pairs (after the collapse)
  const bool dobeta2(m_order == 2 && PrepareBeta2());
  if (dobeta2) ++m_b2events;
  Amplitude snap0, snap1, snap2, snapbv, snapbo;
  // which photons carry their next-to-soft flux (no beta_1 in any partition);
  // none with BETA1_BELOW_XCUT next_to_soft, where they get the soft beta_1
  std::vector<char> nextsoft(m_allphotons.size(), 0);
  const bool softbeta1(NextToSoftBelowCut());
  for (size_t j(0); j < m_allphotons.size(); ++j)
    nextsoft[j] = !softbeta1 && Beta1NeverEvaluated(j);
  for (;;) {
    ++nparts;
    if (!m_ifi_coherent) {
      snap0 = m_AmpExpo0; snap1 = m_AmpExpo1;
      snap2 = m_AmpBeta2; snapbv = m_AmpBornVirt; snapbo = m_AmpBornOnly;
    }
    Vec4D PX(m_pacraic[0] + m_pacraic[1]);
    Complex sProd(1., 0.);
    double crudeprod(1.);
    bool crudefixed(false);
    std::vector<Complex> Sactu(m_allphotons.size(), Complex(1., 0.));
    for (size_t j(0); j < m_allphotons.size(); ++j) {
      // enumerated photon: its stage's eikonal; collapsed one: the total
      if (m_fixedstage.size() == m_allphotons.size() && m_fixedstage[j]) {
        Sactu[j] = Complex(0., 0.);
        double inc(0.);
        for (int g(0); g < m_nstages; ++g) {
          Sactu[j] += m_Sfac[g][j];
          inc += std::norm(m_Sfac[g][j]);
        }
        crudeprod *= inc;
        crudefixed = true;
      } else {
        Sactu[j] = m_Sfac[m_stage[j]][j];
        crudeprod *= std::norm(Sactu[j]);
      }
      // after the crude, which is the generator's density
      if (nextsoft[j]) Sactu[j] *= sqrt(NextToSoftFlux(j));
      sProd   *= Sactu[j];
      if (m_stagereduces[m_stage[j]]) PX -= m_allphotons[j];
    }
    // The crude's soft-factor product is incoherent per photon, sum_g |s_g|^2,
    // never |s_I + s_F|^2: the generator labels each photon initial or final.
    m_sactu = Sactu;
    m_crudeprod = crudeprod;
    m_crudefixed = crudefixed;
    // W_EIKONAL 1: the W pole carries this partition's decay photons, so the
    // resonance stages' soft factors and the products are redone
    if (WStagesActive() && m_weikonal == weikonal::partition) {
      RecomputeResonanceSfactors();
      sProd = Complex(1., 0.); crudeprod = 1.;
      for (size_t j(0); j < m_allphotons.size(); ++j) {
        if (m_fixedstage.size() == m_allphotons.size() && m_fixedstage[j]) {
          Sactu[j] = Complex(0., 0.);
          double inc(0.);
          for (int g(0); g < m_nstages; ++g) {
            Sactu[j] += m_Sfac[g][j]; inc += std::norm(m_Sfac[g][j]); }
          crudeprod *= inc;
        } else {
          Sactu[j] = m_Sfac[m_stage[j]][j];
          crudeprod *= std::norm(Sactu[j]);
        }
        if (nextsoft[j]) Sactu[j] *= sqrt(NextToSoftFlux(j));
        sProd *= Sactu[j];
      }
      m_sactu = Sactu;
      m_crudeprod = crudeprod;
    }
    // ACRAIC: TNP_IFI: this partition's flip of the soft product
    if (m_tnpifi) TnpIfiPartitionFlip();
    const double svarX(PX.Abs2());
    if (svarX <= 0. || m_svarQ <= 0.) {
      if (last) break;
      PartitionPlus(last);
      if (last == 2) break;
      continue;
    }
    m_sp   = svarX;
    m_Sprod = sProd;

    Vec4D PY(PX);
    for (size_t i(2); i < m_pacraic.size(); ++i)
      if (i != m_if1 && i != m_if2) PY -= m_pacraic[i];
    const double svarY(PY.Abs2());
    m_svarY = svarY;          // the decay line's own partition-shifted scale
    m_PXvec = PX;             // and the momentum that realises m_sp
    
    static const pseudoflux::code pfmode(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                            ["NO_PSEUDOFLUX"].Get<pseudoflux::code>());
   
    m_pflux = 1.;
    m_pfluxmass = 1.;
    if (pfmode != pseudoflux::neither)
      for (int g(0); g < m_nstages; ++g) {
        if (g == m_initstage || m_stagelegs[g].empty()) continue;
        // for a W decay stage q is the W's daughters: (P_W + K)^2/P_W^2
        const Vec4D q(StageSystemMomentum(g)), K(StagePhotonSum(g, -1));
        const double q2(q.Abs2());
        if (q2 > 0.) m_pflux *= (q + K).Abs2()/q2;
        m_pfluxmass *= StagePairFluxMass(g);
      }
    m_cfac = sProd * Complex(pfmode == pseudoflux::rho0_and_rho1 ? m_pflux : 1., 0.);   // rho_1 side
    MakeProp();
    // ACRAIC: WEAK form factors at this partition's scale
    MakeEWFF(m_sp, cos(m_pacraic[m_if1].Theta()));
    MakeBoxMandelstams(PX);

    if (dobeta2 || m_treeprobe) ResetBeta1Record();
    InfraredSubtractedME_0_0();
    ResetFactorisedTerms();   // this partition's beta_1 terms (factorised schemes)
    if (AcraicOwnVirtual()) InfraredSubtractedME_0_1();
    for (size_t j(0); j < m_allphotons.size(); ++j) {
      if (m_checkxs && m_stagereduces[m_stage[j]]) {
        CheckSoftFactor(m_allphotons[j]);
        CheckUVDiagonality(m_allphotons[j]);
      }
      // beta_1: Comix's one-photon amplitude less the eikonal
      if (!ComixInfraredSubtracted_1_0(m_allphotons[j], m_PhoHel[j],
                                       (int)j)) {
        static bool warned(false);
        if (!warned) {
          warned = true;
          msg_Error()<<METHOD<<"(): beta_1 unavailable from Comix; it is "
                     <<"being dropped, not replaced.\n";
        }
      }
    }
    // ACRAIC: TCHANNEL_MULTIPHOTON 2: factorised remainder of the beta_1 terms
    AddFactorisedRemainder();
    // ACRAIC: ORDER 2: tree residuals beta_m, 2 <= m <= TREE_BETA_MAX; after
    // this partition's beta_1 loop, whose M_1 and eikonals they subtract
    if (dobeta2 || m_treeprobe) AddTreeBetas(dobeta2);
    // ACRAIC: BETA2_BELOW_XCUT next_to_soft: pairs below BETA2_XCUT
    if (m_order == 2) AddSoftPairCorrelations();
    EmulateKKMCFlux();

    if (!m_ifi_coherent)   // this partition's own contribution, squared
      for (int f(0); f < Amplitude::NHel(); ++f) {
        const Complex d0(m_AmpExpo0.m_A[f] - snap0.m_A[f]);
        const Complex d1(m_AmpExpo1.m_A[f] - snap1.m_A[f]);
        m_inc00 += std::norm(d0); m_inc11 += std::norm(d1);
        m_inc01 += std::real(std::conj(d0)*d1);
        // ORDER 2 (A_2 = A_1 + beta_2) and the Born+virtual, YFS: IFI false
        const Complex d2(d1 + m_AmpBeta2.m_A[f] - snap2.m_A[f]);
        const Complex dbv(m_AmpBornVirt.m_A[f] - snapbv.m_A[f]);
        m_inc22 += std::norm(d2);
        m_inc12 += std::real(std::conj(d1)*d2);
        m_inc02 += std::real(std::conj(d0)*d2);
        m_incbv += std::norm(dbv);
        m_incbo += std::norm(m_AmpBornOnly.m_A[f] - snapbo.m_A[f]);
      }
    if (last == 1) break;
    PartitionPlus(last);
    if (last == 2) break;
  }
  // ACRAIC: CRUDE_FROM_GENERATOR
  const crudegen::code cg(m_crudegen != crudegen::automatic ? m_crudegen
                          : (WStagesActive() ? crudegen::on : crudegen::off));
  if (cg == crudegen::on) {
    const double rg(CrudeFromGenerator());
    if (rg >= 0.) m_rhocrud = rg;
    else {
      static bool warned(false);
      if (!warned) { warned = true;
        msg_Error()<<METHOD<<"(): ACRAIC: CRUDE_FROM_GENERATOR asked for but the "
                   <<"generator crude could not be built; the per-partition "
                   <<"crude is used. Reported once."<<std::endl; }
    }
  }
  m_nparts = nparts;
  CheckPartitionCount(nparts);

  MakeRho();
  if (m_order == 2 && m_treeprobe) TreeBetaClosure();   // ACRAIC: TREE_BETA_PROBE

  static const double dumpxmin(ATOOLS::Settings::GetMainSettings()["ACRAIC"]["DUMP_XMIN"].Get<double>());
  static const size_t dumpn(ATOOLS::Settings::GetMainSettings()["ACRAIC"]["DUMP_NPHOT"].Get<int>());
  const double xgam(!m_allphotons.empty() && m_momenta.size() >= 2 ?
                    2.*m_allphotons[0][0]/(m_momenta[0]+m_momenta[1]).Mass() : 0.);
  if (m_checkxs && !m_acraicdumped && m_allphotons.size() == dumpn &&
      xgam > dumpxmin && m_momenta.size() >= 6 && m_result0 != 0.) {
    
    Vec4D bal(m_momenta[0] + m_momenta[1] - m_momenta[4] - m_momenta[5]);
    for (size_t i(0); i < m_allphotons.size(); ++i) bal -= m_allphotons[i];
    const double worst(Max(Max(dabs(bal[0]), dabs(bal[1])),
                           Max(dabs(bal[2]), dabs(bal[3]))));
    if (worst > 1e-6) {
      msg_Error()<<METHOD<<"(): ACRAIC dump skipped, momentum imbalance "
                 <<worst<<std::endl;
      return;
    }
    m_acraicdumped = true;
    m_justdumped = true;
    std::ofstream pt("acraic_point.dat");
    pt << std::setprecision(17);
    const int idx[5] = {0, 1, 4, 5, -1};
    for (int n(0); n < 4; ++n)
      pt << m_momenta[idx[n]][0] << " " << m_momenta[idx[n]][1] << " "
         << m_momenta[idx[n]][2] << " " << m_momenta[idx[n]][3] << "\n";
    
    pt << m_allphotons[0][0] << " " << m_allphotons[0][1] << " "
       << m_allphotons[0][2] << " " << m_allphotons[0][3] << "\n";
    pt << "NPHOT " << m_allphotons.size() << "\n";
    for (size_t i(0); i < m_allphotons.size(); ++i)
      pt << m_allphotons[i][0] << " " << m_allphotons[i][1] << " "
         << m_allphotons[i][2] << " " << m_allphotons[i][3] << " "
         << m_PhoHel[i] << "\n";
    
    Amplitude bref;
    BornAmplitude(m_pacraic, bref);
    msg_Error() << std::setprecision(10);
    msg_Error() << "@@@ SHMASS nflav=" << m_flavs.size()
              << " m1=" << (m_flavs.size()>0? m_flavs[0].Mass():-1.)
              << " m2=" << (m_flavs.size()>1? m_flavs[1].Mass():-1.)
              << " m3=" << (m_flavs.size()>2? m_flavs[2].Mass():-1.)
              << " m4=" << (m_flavs.size()>3? m_flavs[3].Mass():-1.)
              << " mass_I=" << m_mass_I << " mass_F=" << m_mass_F
              << std::endl;

    msg_Error() << std::setprecision(16) << "@@@ SHPMASS";
    for (size_t i = 0; i < m_pacraic.size(); ++i)
      msg_Error() << " p" << i << "=" << m_pacraic[i].Mass();
    msg_Error() << std::setprecision(10) << std::endl;
    msg_Error() << "@@@ SHCPL sin2tw=" << m_sin2tw << " norm=" << m_norm
              << " ve=" << m_ve << " vf=" << m_vf
              << " ae=" << m_ae << " af=" << m_af
              << " qe=" << m_qe << " qf=" << m_qf
              << " CZ1=" << CouplingZ(1., 1) << " CZ0=" << CouplingZ(1., 0)
              << " CG=" << CouplingG() << std::endl;

    msg_Error() << std::setprecision(16)
              << "@@@ SHVIRT hasfsr=" << (HasFSR() ? 1 : 0)
              << " s=" << m_Sc.real() << " t=" << m_Tc.real()
              << " u=" << m_Uc.real() << " sQ=" << m_sQ
              << " deltI=(" << m_vertexI.real() << "," << m_vertexI.imag() << ")"
              << " deltF=(" << m_vertexF.real() << "," << m_vertexF.imag() << ")"
              << " BoxGGtu=(" << m_BoxGGtu.real() << "," << m_BoxGGtu.imag() << ")"
              << " BoxGZtu=(" << m_BoxGZtu.real() << "," << m_BoxGZtu.imag() << ")"
              << " BoxGGut=(" << m_BoxGGut.real() << "," << m_BoxGGut.imag() << ")"
              << " BoxGZut=(" << m_BoxGZut.real() << "," << m_BoxGZut.imag() << ")"
              << " rawGG=(" << m_rawboxGG.real() << "," << m_rawboxGG.imag() << ")"
              << " rawGZ=(" << m_rawboxGZ.real() << "," << m_rawboxGZ.imag() << ")"
              << " rawSub=(" << m_rawboxSub.real() << "," << m_rawboxSub.imag() << ")"
              << " coef=(" << m_rawcoef.real() << "," << m_rawcoef.imag() << ")"
              << " alpha=" << m_alpha << " MZ=" << m_MZ << " GZ=" << m_gZ
              << std::setprecision(10) << std::endl;
    msg_Error() << "@@@ SHPROP sp=" << m_sp
              << " propG=(" << m_propG.real() << "," << m_propG.imag() << ")"
              << " propZ=(" << m_propZ.real() << "," << m_propZ.imag() << ")"
              << std::endl;
    for (int j = 0; j <= 1; ++j)
      msg_Error() << "@@@ SHFF j=" << j
                << " TC=(" << m_TC[j].real() << "," << m_TC[j].imag() << ")"
                << " UC=(" << m_UC[j].real() << "," << m_UC[j].imag() << ")"
                << std::endl;

    msg_Error() << "@@@ SHPHEL n=" << m_PhoHel.size()
              << " hel0=" << (m_PhoHel.empty()? 0 : m_PhoHel[0])
              << " nisr=" << m_isrphotons.size()
              << " nfsr=" << m_fsrphotons.size()
              << " nparts=" << m_nparts
              << std::endl;
    for (int h = 0; h <= 1; ++h) {
      const Complex sf(Sfactor(m_pacraic[0], m_pacraic[1], m_allphotons[0],
                               h == 0 ? 1 : -1));
      msg_Error() << "@@@ SHSINI h=" << h
                << " S=(" << sf.real() << "," << sf.imag() << ")"
                << " |S|=" << std::abs(sf) << std::endl;
    }
    for (int j1 = 0; j1 <= 1; ++j1)
     for (int j2 = 0; j2 <= 1; ++j2)
      for (int j3 = 0; j3 <= 1; ++j3)
       for (int j4 = 0; j4 <= 1; ++j4) {
         const Complex tt(m_Tamp[j1][j2][j3][j4]);
         const Complex uu(m_Uamp[j1][j2][j3][j4]);
         const Complex bc(bref.m_A[Idx(j1,j2,j3,j4)]);
         if (std::abs(tt)==0. && std::abs(uu)==0. && std::abs(bc)==0.) continue;
         msg_Error() << "@@@ SHSPIN " << j1 << j2 << j3 << j4
                   << " TT=(" << tt.real() << "," << tt.imag() << ")"
                   << " UU=(" << uu.real() << "," << uu.imag() << ")"
                   << " Born=(" << bc.real() << "," << bc.imag() << ")"
                   << std::endl;
       }

    
    msg_Error() << std::setprecision(10);
    for (int j1 = 0; j1 <= 1; ++j1)
      for (int j2 = 0; j2 <= 1; ++j2)
        for (int j3 = 0; j3 <= 1; ++j3)
          for (int j4 = 0; j4 <= 1; ++j4) {
            const Complex a0(m_AmpExpo0.m_A[Idx(j1,j2,j3,j4)]);
            const Complex a1(m_AmpExpo1.m_A[Idx(j1,j2,j3,j4)]);
            if (std::abs(a0) == 0. && std::abs(a1) == 0.) continue;
            const Complex bo(m_snapBorn.m_A[Idx(j1,j2,j3,j4)]);
            const Complex vi(m_snapVirt.m_A[Idx(j1,j2,j3,j4)]);
            const Complex re(m_snapReal.m_A[Idx(j1,j2,j3,j4)]);
            msg_Error() << "@@@ SHPART " << j1 << j2 << j3 << j4
                      << " born=(" << bo.real() << "," << bo.imag() << ")"
                      << " virt=(" << vi.real() << "," << vi.imag() << ")"
                      << " real=(" << re.real() << "," << re.imag() << ")"
                      << " virt/born=" << (std::abs(bo)>0.? std::abs(vi)/std::abs(bo):0.)
                      << " real/born=" << (std::abs(bo)>0.? std::abs(re)/std::abs(bo):0.)
                      << std::endl;
            msg_Error() << "@@@ SHAMP " << j1 << j2 << j3 << j4
                      << " A0=(" << a0.real() << "," << a0.imag() << ")"
                      << " A1=(" << a1.real() << "," << a1.imag() << ")"
                      << " A1/A0=(" << (std::abs(a0)>0.? (a1/a0).real() : 0.)
                      << "," << (std::abs(a0)>0.? (a1/a0).imag() : 0.) << ")"
                      << std::endl;
          }
    msg_Out() << "=== Sherpa ACRAIC point written to acraic_point.dat ===\n"
              << "  rho0 (O(alpha^0)) = " << m_result0 << "\n"
              << "  rho1 (O(alpha^1)) = " << m_result1 << "\n"
              << "  rho1/rho0 - 1     = " << (m_result1/m_result0 - 1.) << "\n"
              << "  compare against the KKMC harness's\n"
              << "    (RhoExp1 - RhoExp0)/RhoExp0 on the same point.\n"
              << "  sqrt(s) of this point = "
              << (m_momenta[0]+m_momenta[1]).Mass()
              << "   (momentum balance " << worst << ")\n"
              << "  m_sp (propagator s used)  = " << m_sp << "\n"
              << "  (P-k)^2 = s-channel momentum for ISR = "
              << (m_momenta[4]+m_momenta[5]).Abs2()
              << "   <-- ACRAIC eq.(one-photon): B(X) with X = P-k_1\n"
              << "  photon x = 2E/sqrt(s) = " << xgam
              << ",  E_gamma = " << m_allphotons[0][0] << " GeV\n";
    if (m_order == 2) {
      // partner of the KKMC harness's KKTREE2 line
      std::cerr<<std::setprecision(12)<<"@@@ SHTREE2 nphot="<<m_allphotons.size()
               <<" rho1/rho0="<<m_result1/m_result0
               <<" rho2/rho0="<<m_result2/m_result0
               <<" rho2/rho1="<<(m_result1 != 0. ? m_result2/m_result1 : 0.)
               <<" ownvirt="<<(AcraicOwnVirtual() ? 1 : 0)
               <<" nisr="<<m_isrphotons.size();
      for (size_t i(0); i < m_allphotons.size(); ++i)
        std::cerr<<" x"<<i<<"="<<2.*m_allphotons[i][0]/(m_momenta[0]+m_momenta[1]).Mass();
      std::cerr<<std::endl;
    }
  }
}

void Acraic_Base::ResolveReducedBorn()
{
  static const tristate::code rb(ATOOLS::Settings::GetMainSettings()["ACRAIC"]
                                 ["TCHANNEL_REDUCED_BORN"].Get<tristate::code>());
  int nrad(0);
  for (size_t g(0); g < m_stagelegs.size(); ++g)
    if (!m_stagelegs[g].empty()) ++nrad;
  m_redborn = rb == tristate::on || (rb == tristate::automatic && m_comixborn && nrad == 1
                         && BornHasExchangeLine());
  // ACRAIC: MULTIPHOTON_SCHEME balanced: the real reduced points for any process
  if (BalancedMultiphoton() && m_comixborn) m_redborn = true;
  // the reduced point is a 2 -> 2 construction: not with W stages
  if (WStagesActive() && m_redborn) {
    static bool warned(false);
    if (!warned) { warned = true;
      msg_Error()<<METHOD<<"(): ACRAIC: TCHANNEL_REDUCED_BORN is not defined "
                 <<"with W stages; ignored."<<std::endl; }
    m_redborn = false;
  }
}
