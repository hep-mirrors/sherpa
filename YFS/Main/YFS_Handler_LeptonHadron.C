/*
  Electron-ion running (YFS_Handler::LeptonHadron()): QED on the lepton line
  only, one spacelike dipole {e_in, e_out}. See ACRAIC-EIC-DESIGN.md.

  Event flow (PHASIC::Phase_Space_Point::DefineLeptonHadronYFSKinematics):
  1. The PDF samples the parton, and the YFS channels sample s'_hat.
  2. MakeLeptonHadronISR replaces the beam electron by the reduced electron
     p~ along the beam with (p~ + p_q)^2 = s'_hat.
  3. PHASIC builds the Born final state from (p~, p_q).
  4. MakeLeptonHadronPhotons runs the ISR set (Spacelike_ISR), then the FSR
     set (Spacelike_FSR). It builds the weight W_I W_F e^Y (1 - v) and the
     real event.
*/
#include "YFS/Main/YFS_Handler.H"
#include "YFS/Main/Spacelike_ISR.H"
#include "YFS/Main/Spacelike_FSR.H"
#include "YFS/Main/YFS_Form_Factor.H"
#include "YFS/Main/Soft_Region.H"
#include "YFS/NLO/NLO_Base.H"
#include "YFS/ACRAIC/Acraic_Base.H"
#include "YFS/NLO/Real_Correction.H"

#include "METOOLS/Main/Spin_Structure.H"
#include "PHASIC++/Process/Process_Base.H"

#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"

#include <iomanip>

using namespace ATOOLS;
using namespace YFS;

namespace {
  double Uniform() { return ran->Get(); }

  // 2 lambda^1/2(s, m_a^2, m_b^2): the inverse flux of a + b
  double FluxFactor(const Vec4D &a, const Vec4D &b)
  {
    const double s((a + b).Abs2()), ma2(std::max(0., a.Abs2()));
    const double mb2(std::max(0., b.Abs2()));
    return 2. * std::sqrt(std::max(0., sqr(s - ma2 - mb2) - 4. * ma2 * mb2));
  }
}

bool YFS_Handler::LeptonHadronNLO() const
{
  return p_nlo && p_nlo->HasReal() && p_nlo->RealProvider(1) != nullptr;
}

bool YFS_Handler::HasLeptonHadronProviderSet(size_t nlegs) const
{
  for (const LeptonHadronProviderSet &s : m_lhsets)
    if (s.nlegs == nlegs) return true;
  return false;
}

void YFS_Handler::AddLeptonHadronProviderSet(PHASIC::Process_Base *born,
                                             PHASIC::Process_Base *real,
                                             YFS::Real *realprov)
{
  if (!LeptonHadron())
    THROW(fatal_error, "YFS: lepton-line provider sets exist for electron-ion "
          "running only.");
  LeptonHadronProviderSet set;
  set.nlegs = born->Flavours().size();
  set.born = born;
  set.real = real;
  set.realprov = realprov;
  if (HasLeptonHadronProviderSet(set.nlegs))
    THROW(fatal_error, "YFS electron-ion running with MC@NLO: a second "
          "lepton-line provider set for " + ToString(set.nlegs) + " legs.");
  m_lhsets.push_back(set);
}

/*
  Only a change of multiplicity switches the set: switching hands ACRAIC the
  set's groups, and the channel inside them is found again only when new
  flavours are set (SetFlavours and SetChannelFlavours return early on the
  flavours they already hold).
*/
bool YFS_Handler::SelectLeptonHadronSet(size_t nlegs)
{
  if (nlegs == m_lhactivelegs) return true;
  for (const LeptonHadronProviderSet &set : m_lhsets) {
    if (set.nlegs != nlegs) continue;
    EnsureNLO()->SetProviders(nullptr, set.realprov, nullptr, nullptr, nullptr);
    SetAcraicProcs(set.born, set.real);
    m_lhactivelegs = nlegs;
    return true;
  }
  return false;
}

/*
  The Born |M|^2 of the channel at this point's reduced Born, evaluated as
  the real provider evaluates the real (Partonic of a colour-summed Comix
  process at the same fixed scale), so the ratio R / (S~ B) of YFS.NLO
  holds no colour or alpha_s factor. The BVI or RS value that MC@NLO hands
  to SetBorn is not a Born.
*/
double YFS_Handler::LeptonHadronBornME() const
{
  if (m_acraicborn == nullptr || m_acraicborn->IsGroup()) return 0.;
  std::vector<METOOLS::Spin_Amplitudes> amps;
  double me2(0.);
  if (!m_acraicborn->BornSpinAmplitudes(m_lh.born, amps, &me2)) return 0.;
  return me2;
}

size_t YFS_Handler::LeptonBeam() const
{
  return m_hadronbeam == 0 ? 1 : 0;
}

size_t YFS_Handler::OutgoingLepton() const
{
  size_t out(0), n(0);
  for (size_t i(2); i < m_flavs.size(); ++i)
    if (m_flavs[i].IsLepton() && m_flavs[i].Charge() != 0.) { out = i; ++n; }
  if (n != 1)
    THROW(not_implemented, "YFS electron-ion running needs exactly one charged "
          "lepton in the final state (neutral-current DIS).");
  return out;
}

bool YFS_Handler::MakeLeptonHadronISR(Vec4D_Vector &p, double sphat)
{
  if (!HasFSR())
    THROW(fatal_error, "YFS electron-ion running radiates from the one dipole "
          "{e_in, e_out}, so it needs MODE: ISRFSR.");
  // MC@NLO: the lepton-line providers of this point's multiplicity
  if (LeptonHadronSetsActive() && !SelectLeptonHadronSet(p.size()))
    THROW(fatal_error, "YFS electron-ion running with MC@NLO: no lepton-line "
          "Born and real for a " + ToString(p.size()) + "-leg phase-space point.");
  // ACRAIC on the lepton line is built from the beta-bar_1 configurations
  if (m_useacraic && !LeptonHadronNLO())
    THROW(not_implemented, "YFS electron-ion running with ACRAIC needs the "
          "lepton-line real: NLO_Part: [B, R].");
  if (p_nlo && p_nlo->HasVirtual())
    THROW(not_implemented, "YFS electron-ion running: the lepton-line virtual "
          "is analytic and comes with NLO_Part R. Use NLO_Part: [B, R], no V.");
  Reset();
  // a fresh event; the soft cut is fixed at initialisation
  const double emin(m_lh.emin);
  m_lh = LeptonHadron_State();
  m_lh.emin = emin;
  const size_t lep(LeptonBeam()), had(m_hadronbeam);
  m_lh.beam = p[lep];
  m_lh.spdf = (p[lep] + p[had]).Abs2();
  m_lh.v = 1. - sphat / m_lh.spdf;
  if (!(m_lh.v >= 0.) || m_lh.v > m_vmax) return false;
  if (!Spacelike_ISR::ReducedIncoming(p[lep], p[had], sphat, m_lh.ptin))
    return false;
  p[lep] = m_lh.ptin;
  return true;
}

bool YFS_Handler::MakeLeptonHadronPhotons(const Vec4D_Vector &p)
{
  m_lh.ok = false;
  m_lh.weight = 0.;
  m_ev.m_yfsweight = 0.;
  const size_t lep(LeptonBeam()), had(m_hadronbeam), out(OutgoingLepton());
  const Vec4D &pe(m_lh.beam), &pq(p[had]), &ptout(p[out]);
  m_lh.pq = pq;
  m_lh.ptout = ptout;
  m_lh.born = p;   // the reduced Born, incoming p~
  Vec4D_Vector hadrons;
  std::vector<size_t> hidx;
  for (size_t i(2); i < p.size(); ++i)
    if (i != out) { hadrons.push_back(p[i]); hidx.push_back(i); }

  // the soft cut is IR_CUTOFF/2 in GeV, as for e+e-, in each set's frame
  const Vec4D Phat(pe + ptout);
  const double epsI(m_lh.emin / (0.5 * Phat.Mass()));
  const double deltaI(m_deltacut / m_isrcut * epsI);
  if (m_lh.v < deltaI) return false;
  const Spacelike_ISR isr(m_alpha, epsI, deltaI, Uniform);
  const Spacelike_ISR_Result ri(isr.Generate(pe, pq, m_lh.ptin, ptout,
                                             m_lh.v, m_lh.spdf));
  if (!ri.ok) return false;
  // a photon the scale lambda pushed below the cut belongs to the exponent
  const Poincare toP(Phat);
  for (Vec4D k : ri.photons) {
    toP.Boost(k);
    if (k[0] < m_lh.emin) return false;
  }

  /*
    Below the cut (v < eps_I, no resolved ISR photon) the Born electron p~
    stays. Its unresolved energy loss p - p~ goes to the final state: the
    pair (e', X) is rebuilt on shell with the total p + p_q, so no photon
    appears in the record. The shift is O(v) < O(eps_I).
  */
  Vec4D pI(ri.pout);
  Vec4D_Vector hadI(hadrons);
  if (ri.photons.empty() && m_lh.v > 0. &&
      !Spacelike_FSR::RecoilPair(ri.pout, hadrons, pe + pq, pI, hadI))
    return false;
  Vec4D Q(pI);
  for (const Vec4D &h : hadI) Q += h;
  const Spacelike_FSR fsr(m_alpha, m_lh.emin / (0.5 * Q.Mass()), Uniform);
  const Spacelike_FSR_Result rf(fsr.Generate(pe, pI, hadI));
  if (!rf.ok) return false;

  // the ISR-set eikonal with the final outgoing electron
  const double ratioI(ri.photons.empty() ? 1. :
    Spacelike_ISR::EikonalRatio(ri.photons, ri.crudedens, pe, rf.pout,
                                m_alpha, Spacelike_ISR::set::isr));
  const double WI(ri.crude * ri.jacobian * ratioI);

  // Y: soft real below Emin in the P^ frame, the frame shift of the FSR
  // set's region, and the spacelike virtual (KKMC's TBvirt)
  p_yfsFormFact->SetCharge(1.);
  const double Breal(p_yfsFormFact->BVR_full(SoftRegion::RestOf(Phat, m_lh.emin, "P^"),
                                             pe, rf.pout, pe.Mass(), rf.pout.Mass(),
                                             m_photonMass, 0));
  const double Bvirt(p_yfsFormFact->BVirtT(pe, rf.pout));
  const double delta(Spacelike_ISR::SoftFrameShift(pe, rf.pout, Phat, Q, m_alpha));
  m_lh.Y = Breal + Bvirt + delta;
  m_lh.pisr = ri.pout;
  m_lh.isrphotons = !ri.photons.empty();
  m_lh.fsryhat = rf.yhat;
  m_lh.nphot = ri.photons.size() + rf.photons.size();
  m_lh.weight = WI * rf.weight * std::exp(m_lh.Y) * (1. - m_lh.v);
  if (IsBad(m_lh.weight)) {
    msg_Error() << METHOD << "(): weight " << m_lh.weight << " (W_I " << WI
                << ", W_F " << rf.weight << ", Y " << m_lh.Y << ")\n";
    return false;
  }

  /*
    beta-bar_1 on the lepton line (NLO_Part R). The O(alpha) weight is
      1 + delta_V + sum_i (R(k_i) / (S~(k_i) B) - 1),
    each R(k_i) the real with photon i ALONE, built with the map that
    generated it: the ISR set's lambda map on the Born q, or the FSR set's
    map on the Born pair (recoiled to the full total p + p_q). The Comix real
    has the lepton-line photon (kf_ISR_photon), so R is the Q_e^2 class.
    delta_V = 2 Re F_1(t) - 2 alpha B_virt(t), the lepton-vertex virtual
    minus its YFS part (BVirtT), is (alpha/pi)(ln(|t|/m^2) - 1) up to
    O(m^2/t). The IR terms (L - 1) ln(m^2/lambda^2) cancel.
  */
  m_lh.nlo = LeptonHadronNLO();
  m_lh.realconf.clear();
  m_lh.realeik.clear();
  m_lh.realflux.clear();
  m_lh.realc.clear();
  m_lh.deltav = 0.;
  if (m_lh.nlo) {
    const double m2(pe.Abs2());
    const Vec4D q(m_lh.ptin - ptout);
    m_lh.deltav = m_alpha / M_PI * (std::log(std::abs(q.Abs2()) / m2) - 1.);
    /*
      Each photon alone on the event's reduced Born (p~, p_q -> p~', X), so
      that the Born B in the denominator of c_i is the Born of the real
      configuration in the photon's soft and collinear limits:
      - ISR-set photon: the incoming electron is p~ plus the photon's own
        energy along the beam, and lambda puts p' on shell with the Born q.
        For a collinear photon this is exactly p~ + k.
      - FSR-set photon: the FSR map with this photon alone on the Born pair,
        with incoming p~.
    */
    auto addconf = [&](const Vec4D &pin, const Vec4D &po,
                       const Vec4D_Vector &had, const Vec4D &k) {
      Vec4D_Vector c(p);
      c[lep] = pin;
      c[out] = po;
      for (size_t j(0); j < hidx.size(); ++j) c[hidx[j]] = had[j];
      c.push_back(k);
      m_lh.realconf.push_back(c);
      m_lh.realeik.push_back(m_alpha / (4. * M_PI * M_PI)
                             * Spacelike_ISR::Eikonal(k, pin, po));
      m_lh.realflux.push_back(FluxFactor(m_lh.ptin, pq) / FluxFactor(pin, pq));
    };
    const Vec3D nbeam(Vec3D(pe) / pe.PSpat());
    for (size_t i(0); i < ri.khat.size(); ++i) {
      /*
        p_in = r p~ along the beam, with r such that the photon k (as in the
        event) leaves p_out = p_in - q - k on shell with the Born q = p~ - p~':
        massless, ((r-1) p~ + p~' - k)^2 = 0 gives
          r = 1 + k.p~' / (p~.(p~' - k)).
        Collinear, k = x p~, this is 1 + x; soft, 1. For an event with this
        photon alone it is the beam itself, so the configuration is the
        generated event. (The lab energy, p_in = p~ + E_k, put p_in far above
        the beam for wide-angle photons at large Q^2.) SinglePhoton below
        re-solves the photon's scale with the massive p_in. Where the
        denominator is not positive, the photon's share of the pair energy in
        the frame of P^ = p + p~', where the set is generated, is used.
      */
      const Vec4D &kev(ri.photons[i]);
      const double den(m_lh.ptin * (ptout - kev));
      const double r(den > 0. ? 1. + (kev * ptout) / den
                              : 1. + (Phat * kev) / (Phat * m_lh.ptin));
      const double Ein(m_lh.ptin[0] * r);
      const Vec4D pin(Ein, std::sqrt(std::max(0., Ein * Ein - m2)) * nbeam);
      Vec4D k, po;
      if (Spacelike_ISR::SinglePhoton(pin, q, ri.khat[i], k, po))
        addconf(pin, po, hadrons, k);
    }
    for (const Vec4D &yh : rf.yhat) {
      Vec4D_Vector ph, hn;
      Vec4D po;
      double sp;
      if (Spacelike_FSR::Map(ptout, hadrons, Vec4D_Vector{yh}, ph, po, hn, sp))
        addconf(m_lh.ptin, po, hn, ph[0]);
    }
  }

  // the event record, in the lab (no internal boost)
  m_ev.m_cmsboost = Poincare();
  m_ev.m_bornMomenta = p;
  m_ev.m_bornMomenta[lep] = pe;
  m_ev.m_ISRPhotons = ri.photons;
  m_ev.m_FSRPhotons = rf.photons;
  Vec4D KI;
  for (const Vec4D &k : m_ev.m_ISRPhotons) KI += k;
  m_ev.m_photonSumISR = KI;
  // after the ISR set, before the FSR set. The hard process keeps the
  // on-shell beam electron: e_in - K_I would be off shell, which the shower
  // cannot start from, so the ISR photons leave the signal blob instead
  // (Signal_Processes::FillYFSBlobs).
  m_ev.m_reallab = p;
  m_ev.m_reallab[lep] = pe;
  m_ev.m_reallab[out] = pI;
  for (size_t j(0); j < hidx.size(); ++j) m_ev.m_reallab[hidx[j]] = hadI[j];
  m_ev.m_plab = m_ev.m_reallab;
  m_ev.m_plab[out] = rf.pout;
  for (size_t j(0); j < hidx.size(); ++j) m_ev.m_plab[hidx[j]] = rf.hadrons[j];
  m_ev.m_outparticles.clear();
  for (size_t i(2); i < m_ev.m_plab.size() && i < m_particles.size(); ++i)
    m_ev.m_outparticles[m_particles[i]] = m_ev.m_plab[i];
  m_lh.ok = true;
  return true;
}

bool YFS_Handler::RemapLeptonHadronRecord(const Flavour_Vector &fl,
                                          const Vec4D_Vector &p)
{
  if (!m_lh.ok || p.size() != fl.size()) return false;
  // the particles of the event record follow the new hard process
  SetFlavours(fl);
  const size_t lep(LeptonBeam()), had(m_hadronbeam), out(OutgoingLepton());
  const Vec4D &pe(m_lh.beam), &pq(p[had]);
  // the emission keeps the electron and the exchange of the reduced Born
  const Vec4D dq(p[lep] - p[out] - (m_lh.ptin - m_lh.ptout));
  if (std::abs(dq[0]) + dq.PSpat() > 1e-8 * pe[0]) {
    msg_Error() << METHOD << "(): the emission moved the exchange momentum by "
                << dq << "; the photons cannot be carried over." << std::endl;
    return false;
  }
  Vec4D_Vector hadrons;
  std::vector<size_t> hidx;
  for (size_t i(2); i < p.size(); ++i)
    if (i != out) { hadrons.push_back(p[i]); hidx.push_back(i); }
  // the ISR set; below its cut the pair takes the unresolved loss, as in
  // MakeLeptonHadronPhotons
  Vec4D pI(m_lh.pisr);
  Vec4D_Vector hadI(hadrons);
  if (!m_lh.isrphotons && m_lh.v > 0. &&
      !Spacelike_FSR::RecoilPair(m_lh.pisr, hadrons, pe + pq, pI, hadI))
    return KeepLeptonSide(p, hidx, hadrons);
  // the FSR set with the same pair-frame photons
  Vec4D_Vector fsrphotons, hadF;
  Vec4D pout;
  double sprime;
  if (!Spacelike_FSR::Map(pI, hadI, m_lh.fsryhat, fsrphotons, pout, hadF, sprime))
    return KeepLeptonSide(p, hidx, hadrons);
  m_ev.m_bornMomenta = p;
  m_ev.m_bornMomenta[lep] = pe;
  m_ev.m_reallab = p;
  m_ev.m_reallab[lep] = pe;
  m_ev.m_reallab[out] = pI;
  for (size_t j(0); j < hidx.size(); ++j) m_ev.m_reallab[hidx[j]] = hadI[j];
  m_ev.m_plab = m_ev.m_reallab;
  m_ev.m_plab[out] = pout;
  for (size_t j(0); j < hidx.size(); ++j) m_ev.m_plab[hidx[j]] = hadF[j];
  m_ev.m_FSRPhotons = fsrphotons;
  m_ev.m_outparticles.clear();
  for (size_t i(2); i < m_ev.m_plab.size() && i < m_particles.size(); ++i)
    m_ev.m_outparticles[m_particles[i]] = m_ev.m_plab[i];
  return true;
}

namespace {
  /*
    Massless partons with total X put onto the total target: in X's rest
    frame every momentum is scaled by M_target/M_X (each stays massless, the
    sum is at rest with mass M_target), then boosted along the target.
  */
  bool RescaleMasslessSystem(const Vec4D_Vector &partons, const Vec4D &target,
                             Vec4D_Vector &out)
  {
    Vec4D X;
    for (const Vec4D &h : partons) {
      if (std::abs(h.Abs2()) > 1e-10 * sqr(h[0])) return false;
      X += h;
    }
    const double M2(X.Abs2()), Mt2(target.Abs2());
    if (!(M2 > 0.) || !(Mt2 > 0.) || !(target[0] > 0.)) return false;
    const double scale(std::sqrt(Mt2 / M2));
    const Poincare fromX(X), toT(target);
    out.clear();
    for (Vec4D h : partons) {
      fromX.Boost(h);
      h *= scale;
      toT.BoostBack(h);
      out.push_back(h);
    }
    return true;
  }
}

/*
  The fallback of RemapLeptonHadronRecord, for an FSR set whose photons do
  not fit into the new pair (a hard photon generated with a massless hadronic
  system, which the emission has given a mass W): the lepton side stays
  exactly as generated (outgoing electron and all photons), and the hadrons
  take what is left, p + p_q' - e' - photons (before the FSR set: with e'
  before it and the ISR photons), by rescaling their rest-frame momenta.
  Massless partons only.
*/
bool YFS_Handler::KeepLeptonSide(const Vec4D_Vector &p,
                                 const std::vector<size_t> &hidx,
                                 const Vec4D_Vector &hadrons)
{
  const size_t lep(LeptonBeam()), had(m_hadronbeam), out(OutgoingLepton());
  Vec4D target(m_lh.beam + p[had] - m_ev.m_plab[out]);
  for (const Vec4D &k : m_ev.m_ISRPhotons) target -= k;
  for (const Vec4D &k : m_ev.m_FSRPhotons) target -= k;
  const Vec4D pout(m_ev.m_plab[out]), pI(m_ev.m_reallab[out]);
  // before the FSR set the hadrons balance the electron before it, so that
  // the signal blob (pre-FSR) and the FSR step each conserve momentum
  Vec4D targetI(m_lh.beam + p[had] - pI);
  for (const Vec4D &k : m_ev.m_ISRPhotons) targetI -= k;
  Vec4D_Vector hadF, hadI;
  if (!RescaleMasslessSystem(hadrons, target, hadF) ||
      !RescaleMasslessSystem(hadrons, targetI, hadI)) return false;
  m_ev.m_bornMomenta = p;
  m_ev.m_bornMomenta[lep] = m_lh.beam;
  m_ev.m_reallab = p;
  m_ev.m_reallab[lep] = m_lh.beam;
  m_ev.m_reallab[out] = pI;
  for (size_t j(0); j < hidx.size(); ++j) m_ev.m_reallab[hidx[j]] = hadI[j];
  m_ev.m_plab = m_ev.m_reallab;
  m_ev.m_plab[out] = pout;
  for (size_t j(0); j < hidx.size(); ++j) m_ev.m_plab[hidx[j]] = hadF[j];
  m_ev.m_outparticles.clear();
  for (size_t i(2); i < m_ev.m_plab.size() && i < m_particles.size(); ++i)
    m_ev.m_outparticles[m_particles[i]] = m_ev.m_plab[i];
  return true;
}

void YFS_Handler::GenerateLeptonHadronWeight()
{
  /*
    MC@NLO: BVI with its DADS terms, every RS subtraction term and the
    shower's local K-factor all ask for the weight of one phase-space point.
    It is made once, with the Born and real of the point's multiplicity.
  */
  if (LeptonHadronSetsActive()) {
    if (m_lh.weightmade) return;
    m_lh.weightmade = true;
    m_born = m_lh.ok ? LeptonHadronBornME() : 0.;
  }
  m_ev.m_yfsweight = m_lh.ok ? m_lh.weight : 0.;
  m_ev.m_formfactor = m_lh.ok ? std::exp(m_lh.Y) : 0.;
  m_ev.m_nlo_weightsmap = Weights_Map{1.0};
  if (!m_lh.nlo && !p_ncweak) return;
  // the same columns in every event (MPI merges custom weights by name)
  Weights wyfs{1.0};
  // filled per event by AddEventOnlyWeights, 1 during the integration
  if (p_ncweak) wyfs["WEAK"] = 1.;
  if (!m_lh.nlo) {
    m_ev.m_nlo_weightsmap["YFS"] = wyfs;
    return;
  }
  wyfs["LO"] = 1.;
  wyfs["NLO"] = 1.;
  double corr(1.);
  if (m_lh.ok && m_born > 0.) {
    Real_Correction *prov(p_nlo->RealProvider(1));
    // Comix's real per photon, in the normalisation of e^2 (-J^2) |M_0|^2
    const double norm(2. * std::pow(2. * M_PI, 3));
    corr += m_lh.deltav;
    m_lh.realc.assign(m_lh.realconf.size(), -1.);
    for (size_t i(0); i < m_lh.realconf.size(); ++i) {
      const double r(prov->Calc_R(m_lh.realconf[i]) / norm);
      // Comix's photon couples with the model's alpha, S~ with YFS's
      const double c(m_rescale_alpha * r * m_lh.realflux[i]
                     / (m_lh.realeik[i] * m_born));
      if (!IsBad(c)) { corr += c - 1.; m_lh.realc[i] = c; }
      // YFS: LH_PROBE_C x: the inputs of every c_i > x (stderr; diagnostic)
      static const double probec(Settings::GetMainSettings()["YFS"]["LH_PROBE_C"]
                                 .SetDefault(0.).Get<double>());
      if (probec > 0. && !(c <= probec)) {
        const Vec4D_Vector &cf(m_lh.realconf[i]);
        const size_t lep(LeptonBeam()), out(OutgoingLepton());
        const Vec4D &k(cf.back());
        const bool isrset(cf[lep] != m_lh.ptin);
        const double q2c(-(cf[lep] - cf[out] - k).Abs2());
        const double q2b(-(m_lh.born[lep] - m_lh.born[out]).Abs2());
        std::cerr << std::setprecision(5) << "@@@ LHPROBE c " << c << " set " << (isrset ? "ISR" : "FSR")
                  << " Ek " << k[0] << " th(k,beam) " << k.Theta(m_lh.beam) * 180. / M_PI
                  << " th(k,eout) " << k.Theta(cf[out]) * 180. / M_PI
                  << " Q2conf " << q2c << " Q2born " << q2b
                  << " Ein_conf " << cf[lep][0] << " Ein_born " << m_lh.ptin[0]
                  << " Eout_conf " << cf[out][0] << " Eout_born " << m_lh.born[out][0]
                  << " r " << r << " eik " << m_lh.realeik[i] << " flux " << m_lh.realflux[i]
                  << " born " << m_born << " nphot " << m_lh.nphot << std::endl;
      }
    }
    if (IsBad(corr)) corr = 1.;
    m_ev.m_yfsweight *= corr;
    wyfs["LO"] = 1. / corr;
  }
  if (m_useacraic) AddLeptonHadronACRAIC(wyfs, corr);
  m_ev.m_nlo_weightsmap["YFS"] = wyfs;
}

/*
  ACRAIC on the lepton line (Acraic_Base::LeptonLine): the nominal weight.
  Its factor over the LO weight, with the lepton-vertex virtual delta_V on the
  Born amplitude (A_0 (1 + delta_V/2)),
    F = (rho_1 + delta_V Re<A_0, A_1> + delta_V^2/4 rho_0) / rho_crude .
  Columns, relative to the nominal: YFS.LO, YFS.NLO (beta-bar_1, factor corr)
  and YFS.ACRAIC_FixedOrder, fixed-order O(alpha) from the same events: on the LO
  weight W_LO = e^Y prod S~(k_i) B,
    0 photons: e^-Y (1 + Y + delta_V),
    1 photon:  e^-Y R / (S~ B),
    more:      0.
  Y holds the soft real below the cut and the YFS virtual, delta_V the vertex
  less that virtual, so 1 + Y + delta_V is the Born's full soft + virtual.
*/
void YFS_Handler::AddLeptonHadronACRAIC(Weights &wyfs, const double corr)
{
  double fac(1.), fo(0.);
  // ACRAIC: TNP_STREAMS, O(alpha) templates relative to the nominal; the same
  // names in every event (0 without an ACRAIC weight), as YFS_Weight_Builder
  const bool tnp(p_acraic && p_acraic->TnpOn());
  std::vector<double> tnpw(Acraic_Base::tnp_multi + 1, 0.);
  if (m_lh.ok && m_born > 0. && p_acraic) {
    p_acraic->SetRealProvider(1, p_nlo->RealProvider(1));
    Acraic_Base::LeptonLineResult r;
    if (p_acraic->LeptonLine(m_lh.born, m_lh.realconf, m_lh.realflux,
                             LeptonBeam(), OutgoingLepton(), r, 0.5 * m_lh.deltav,
                             &m_lh.realc)) {
      m_lh_acraic_unstable += r.nunstable;
      m_lh_acraic_photons += r.ratio.size();
      const double dv(m_lh.deltav);
      fac = (r.rho1 + dv * r.rho01 + 0.25 * dv * dv * r.born) / r.born;
      if (tnp && r.tnp.size() == tnpw.size() && fac > 0. && !IsBad(fac)) {
        double sum(0.);
        for (size_t c(0); c < tnpw.size(); ++c) {
          tnpw[c] = r.tnp[c] / r.born / fac;
          sum += tnpw[c];
        }
        // sum_c T_c = 2 x nominal
        if (std::abs(sum - 2.) > m_lh_tnp_worst) m_lh_tnp_worst = std::abs(sum - 2.);
        for (double &x : tnpw) if (IsBad(x)) x = 0.;
      }
      const double emY(std::exp(-m_lh.Y));
      if (m_lh.nphot == 0) fo = emY * (1. + m_lh.Y + dv);
      // the one photon may have no configuration (map failed): eikonal only
      else if (m_lh.nphot == 1) fo = emY * (r.ratio.empty() ? 1. : r.ratio[0]);
    }
    else {
      ++m_lh_acraic_fail;
      long d(1);
      while (d * 10 <= m_lh_acraic_fail) d *= 10;
      if (m_lh_acraic_fail == d)
        msg_Error() << METHOD << "(): ACRAIC lepton line unavailable for "
                    << m_lh_acraic_fail << " event(s) so far; those keep the "
                    << "YFS.NLO weight." << std::endl;
      fac = corr;
      fo = 0.;
    }
    if (IsBad(fac) || !(fac > 0.)) fac = corr;
    if (IsBad(fo)) fo = 0.;
    // m_yfsweight carries corr (YFS.NLO) already
    m_ev.m_yfsweight *= fac / corr;
  }
  wyfs["LO"] = 1. / fac;
  wyfs["NLO"] = corr / fac;
  wyfs["ACRAIC"] = 1.;
  wyfs["ACRAIC_FixedOrder"] = fo / fac;
  if (tnp)
    for (size_t c(0); c < tnpw.size(); ++c)
      wyfs[std::string("ACRAIC_TNP1_") + Acraic_Base::TnpClassName(c)] = tnpw[c];
  AddLeptonHadronTnpBand(wyfs, tnpw);
}

/*
  ACRAIC: TNP_BAND_STREAMS on the lepton line: the O(alpha) TNP band as
  shifted named weights, so rivet-mkhtml draws it with
    BandComponentEnv=ACRAIC_TNPB_B0_UP,ACRAIC_TNPB_B0_DN ACRAIC_TNPB_ISR_UP,...
  (one component per parameter, added in quadrature). Each weight is the
  nominal times 1 +- N_t T_t, T_t the class template relative to the nominal.
  The sizes are those of yfs-notes sec:tnp-norms for e p, with the spacelike
    g = (alpha(0)/pi) [ln(|t|/m_e^2) - 1]
  at this event's reduced Born |t| (the hadronic Q^2), halved because T_c
  responds to an amplitude rescaling: B0 g^2/4 (beta_0 first misses
  O(alpha^2)), ISR and FSR g/2. The single stage has no MULTI term. The same
  names in every event, 1 (no shift) without an ACRAIC weight.
*/
void YFS_Handler::AddLeptonHadronTnpBand(Weights &wyfs, const std::vector<double> &tnpw)
{
  static const bool on(Settings::GetMainSettings()["ACRAIC"]["TNP_BAND_STREAMS"]
                       .SetDefault(false).Get<bool>());
  if (!on) return;
  if (!(p_acraic && p_acraic->TnpOn()))
    THROW(fatal_error, "ACRAIC: TNP_BAND_STREAMS needs ACRAIC: TNP_STREAMS true.");
  double g(0.);
  if (m_lh.ok) {
    const double m2(m_lh.beam.Abs2()), t(std::abs((m_lh.ptin - m_lh.ptout).Abs2()));
    if (m2 > 0. && t > 0.) g = 1. / 137.035999 / M_PI * (std::log(t / m2) - 1.);
  }
  const struct { const char *name; int cls; double norm; } par[3] = {
    {"B0",  Acraic_Base::tnp_b0,  0.25 * g * g},
    {"ISR", Acraic_Base::tnp_isr, 0.5 * g},
    {"FSR", Acraic_Base::tnp_fsr, 0.5 * g}};
  for (const auto &p : par) {
    double shift(p.norm * tnpw[p.cls]);
    if (IsBad(shift)) shift = 0.;
    wyfs[std::string("ACRAIC_TNPB_") + p.name + "_UP"] = 1. + shift;
    wyfs[std::string("ACRAIC_TNPB_") + p.name + "_DN"] = 1. - shift;
  }
}

double YFS_Handler::LeptonHadronWeakFactor()
{
  if (!m_lh.ok) return 1.;
  const size_t lep(LeptonBeam()), had(m_hadronbeam);
  if (!NC_Weak::Applies(m_flavs, lep, had)) {
    // e.g. g -> Q Qbar: not a 2 -> 2 neutral-current Born
    std::string name;
    for (const Flavour &f : m_flavs) name += f.IDName() + " ";
    if (m_ncweak_skipped.insert(name).second)
      msg_Info() << "YFS: no weak one-loop correction for " << name
                 << "(YFS.WEAK = 1)." << std::endl;
    return 1.;
  }
  const double delta(p_ncweak->Delta(m_flavs[lep], m_flavs[had], m_lh.ptin,
                                     m_lh.pq, m_lh.ptout));
  msg_Debugging() << METHOD << "(): " << long(m_flavs[lep]) << " "
                  << long(m_flavs[had]) << " s " << std::setprecision(12)
                  << 2. * m_lh.ptin * m_lh.pq << " t "
                  << (m_lh.ptin - m_lh.ptout).Abs2() << " delta " << delta
                  << std::endl;
  return 1. + delta;
}

void YFS_Handler::AddEventOnlyWeights()
{
  if (!LeptonHadron() || !p_ncweak) return;
  m_ev.m_nlo_weightsmap["YFS"]["WEAK"] = LeptonHadronWeakFactor();
}
