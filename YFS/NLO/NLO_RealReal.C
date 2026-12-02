#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/My_MPI.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Phys/Flavour.H"
#include "MODEL/Main/Running_AlphaQED.H"
#include "YFS/NLO/NLO_Base.H"
#include "METOOLS/Main/Spin_Structure.H"
#include "PHASIC++/Process/Process_Base.H"
#include "PHASIC++/Selectors/Combined_Selector.H"
#include <functional>
#include <map>
#include <cstdlib>
#include <iostream>
#include "YFS/NLO/Virtual.H"
#include "YFS/NLO/VirtualVirtual.H"
#include "YFS/NLO/Photon_Counterterm.H"
#include "MODEL/Main/Model_Base.H"
#include <cmath>
#include <algorithm>
#include <utility>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include "YFS/NLO/NLO_Base_Internal.H"

using namespace YFS;
using namespace MODEL;
using namespace ATOOLS;
using namespace std;

/*
  The final-state pair (l, r) of ev rebuilt
  as the single real's point does (MapMomentaFSRDipole): at Q_D - K, Q_D the
  pair before it radiated (m_plab), K the kept photons, back to back along the
  event's decay axis. The dipole's other photons are absorbed by this.
*/
static bool RebuildPairAlongDecayAxis(int l, int r, const Vec4D &K,
                                      const Vec4D_Vector &plab, const Vec4D_Vector &postlab,
                                      const ATOOLS::Flavour_Vector &fl, Vec4D_Vector &ev)
{
  if (l < 2 || r < 2 || l == r || l >= (int)fl.size() || r >= (int)fl.size()
      || plab.size() != fl.size() || postlab.size() != fl.size() || ev.size() < fl.size())
    return false;
  const Vec4D Qd(plab[l] + plab[r]);
  const Vec4D Qp(Qd - K);
  const double Mp2(Qp.Abs2());
  if (!(Mp2 > 0.) || !(Qp[0] > 0.)) return false;
  const double Mp(sqrt(Mp2));
  const double m1(fl[l].Mass()), m2(fl[r].Mass());
  if (m1 + m2 >= Mp) return false;
  Vec4D q1(postlab[l]), q2(postlab[r]);
  const Vec4D L(q1 + q2);
  if (!(L.Abs2() > 0.) || !(L[0] > 0.)) return false;
  Poincare boostL(L);
  boostL.Boost(q1); boostL.Boost(q2);
  Vec3D n(Vec3D(q1) - Vec3D(q2));
  if (!(n.Abs() > 0.)) return false;
  n = n/n.Abs();
  const double pcm(0.5*sqrt(Lambda(Mp2, m1*m1, m2*m2)/Mp2));
  Vec4D f1(sqrt(m1*m1 + pcm*pcm),  pcm*n);
  Vec4D f2(sqrt(m2*m2 + pcm*pcm), -pcm*n);
  Poincare boostQp(Qp);
  boostQp.BoostBack(f1); boostQp.BoostBack(f2);
  ev[l] = f1; ev[r] = f2;
  return true;
}

/*
  The beams of pt rebuilt on shell, back to back along their own
  axis in the rest frame of the outgoing momenta, so that pt balances exactly
  (the event balances only to ~1e-9 GeV, the scale of its softest photons).
*/
static bool BalanceOnBeams(Vec4D_Vector &pt, const ATOOLS::Flavour_Vector &fl)
{
  if (pt.size() < 3) return false;
  Vec4D T;
  for (size_t i(2); i < pt.size(); ++i) T += pt[i];
  const double T2(T.Abs2()), m1(fl[0].Mass()), m2(fl[1].Mass());
  if (!(T2 > sqr(m1 + m2)) || !(T[0] > 0.)) return false;
  Poincare rest(T);
  Vec4D a(pt[0]);
  rest.Boost(a);
  Vec3D n(a);
  if (!(n.Abs() > 0.)) return false;
  n = n/n.Abs();
  const double pcm(0.5*sqrt(Lambda(T2, m1*m1, m2*m2)/T2));
  Vec4D pa(sqrt(m1*m1 + pcm*pcm),  pcm*n), pb(sqrt(m2*m2 + pcm*pcm), -pcm*n);
  rest.BoostBack(pa);
  rest.BoostBack(pb);
  pt[0] = pa;
  pt[1] = pb;
  return true;
}

/*
  The point pt with the initial-state photons in `drop` (indices
  into pt) taken out as the single real's scaled point does (MapMomentaScaled):
  the final system F (isfsr[slot] for pt[nlegs + slot]) keeps its mass s', the
  kept ISR photons K and beams P are scaled by x = sqrt(s'/(P - K)^2) and F
  is boosted onto x (P - K). Angles, energy fractions and invariants inside F
  are unchanged. Used for the photons other than the pair (EventPairPoint).
*/
static bool ScaleOutISR(const Vec4D_Vector &pt, size_t nlegs, const std::vector<bool> &isfsr,
                        const std::vector<size_t> &drop, const ATOOLS::Flavour_Vector &fl,
                        Vec4D_Vector &out)
{
  if (nlegs < 3 || pt.size() < nlegs || isfsr.size() != pt.size() - nlegs) return false;
  auto dropped = [&](size_t l) {
    return std::find(drop.begin(), drop.end(), l) != drop.end(); };
  for (size_t l : drop) if (l < nlegs || l >= pt.size() || isfsr[l - nlegs]) return false;
  const Vec4D P(pt[0] + pt[1]);
  Vec4D F, K;
  for (size_t l(2); l < pt.size(); ++l) {
    if (dropped(l)) continue;
    if (l < nlegs || isfsr[l - nlegs]) F += pt[l];
    else K += pt[l];
  }
  const Vec4D R(P - K);
  const double sp(F.Abs2()), R2(R.Abs2());
  if (!(sp > 0.) || !(R2 > 0.) || !(R[0] > 0.) || !(F[0] > 0.)) return false;
  const double x(Min(1., sqrt(sp/R2)));
  const double sj(x*x*P.Abs2()), m1(fl[0].Mass()), m2(fl[1].Mass());
  if (!(x > 0.) || !(sj > sqr(m1 + m2))) return false;
  Poincare toP(P);
  Vec4D a(pt[0]);
  toP.Boost(a);
  Vec3D n(a);
  if (!(n.Abs() > 0.)) return false;
  n = n/n.Abs();
  const double pcm(0.5*sqrt(Lambda(sj, m1*m1, m2*m2)/sj));
  Vec4D pa(sqrt(pcm*pcm + m1*m1), pcm*n), pb(sqrt(pcm*pcm + m2*m2), -pcm*n);
  toP.BoostBack(pa);
  toP.BoostBack(pb);
  const Vec4D Fp(pa + pb - x*K);
  if (!(Fp[0] > 0.) || !(Fp.Abs2() > 0.)) return false;
  Poincare fromF(F), toFp(Fp);
  out.assign({pa, pb});
  for (size_t l(2); l < pt.size(); ++l) {
    if (dropped(l)) continue;
    Vec4D q(pt[l]);
    if (l < nlegs || isfsr[l - nlegs]) { fromF.Boost(q); toFp.BoostBack(q); }
    else q = x*q;
    out.push_back(q);
  }
  return BalanceOnBeams(out, fl);
}

/*
  The (n+2)-body point of the pair (i, j) on
  the single reals' chain. Other final-state photons are taken out by
  rebuilding their dipole's pair at Q_D minus the pair's own photons of that
  dipole along the event's decay axis (RebuildPairAlongDecayAxis), initial-
  state ones by scaling out (ScaleOutISR). As one photon goes soft the point
  tends to the other's single-real point, so rho_ij -> rho_i rho_j. For a
  two-photon event it is the event itself. Recombining the companion with its
  emitter instead would rotate the pair's axis and bias B(P)/B. False when a
  pair photon has no dipole or the reduction fails.
*/
bool NLO_Base::EventPairPoint(size_t i, size_t j, Vec4D_Vector &P)
{
  return EventSetPoint(std::vector<size_t>{i, j}, P);
}

bool NLO_Base::EventSetPoint(const std::vector<size_t> &S, Vec4D_Vector &P)
{
  const size_t nl(m_flavs.size());
  if (m_postlab.size() != nl || m_plab.size() != nl || m_bornMomenta.size() < 2) return false;
  if (p_dipoles && p_dipoles->PoleActive()) return false;
  auto inset = [&](size_t g) { return std::find(S.begin(), S.end(), g) != S.end(); };
  // the generation legs with the full beams
  Vec4D_Vector ev(m_bornMomenta.begin(), m_bornMomenta.begin() + 2);
  for (size_t l(2); l < nl; ++l) ev.push_back(m_plab[l]);
  // the set's final-state photons: their dipole's pair rebuilt without
  // them, which absorbs that dipole's other photons; a dipole with no set
  // photon keeps its generation legs, which absorbs all of its photons
  std::map<std::pair<int,int>, Vec4D> ksel;
  for (size_t g : S) {
    const YFS::Photon &ph(m_photons[g]);
    if (!ph.IsFSR()) continue;
    if (ph.Dip() == nullptr) return false;
    const int l(ph.Dip()->Left()), r(ph.Dip()->Right());
    ksel[std::make_pair(std::min(l, r), std::max(l, r))] += ph.K();
  }
  for (const auto &sel : ksel)
    if (!RebuildPairAlongDecayAxis(sel.first.first, sel.first.second, sel.second,
                                   m_plab, m_postlab, m_flavs, ev)) return false;
  // the set's photons and the initial-state companions, the latter to be
  // scaled out; ordg: the set's photons in m_photons order
  std::vector<bool> isfsr;
  std::vector<size_t> drop, ordg;
  for (size_t g(0); g < m_photons.size(); ++g) {
    const bool mem(inset(g));
    if (!mem && m_photons[g].IsFSR()) continue;
    if (mem) ordg.push_back(g);
    if (!mem) drop.push_back(ev.size());
    isfsr.push_back(m_photons[g].IsFSR());
    ev.push_back(m_photons[g].K());
  }
  Vec4D_Vector out;
  if (!ScaleOutISR(ev, nl, isfsr, drop, m_flavs, out)) return false;
  if (out.size() != nl + S.size() || ordg.size() != S.size()) return false;
  // out carries the set's photons in m_photons order; P in S order
  P.assign(out.begin(), out.begin() + nl);
  for (size_t g : S)
    P.push_back(out[nl + (std::find(ordg.begin(), ordg.end(), g) - ordg.begin())]);
  return true;
}

/*
  The squared-level double real of the pair (i, j). With f_k photon k's factor
  in REAL_COMBINE's product, rho_k = RRPhotonInfo::rho its exact over crude and
  rho_ij = kappa^2 R_2(P) F_ij/(c_i c_j B) the pair's at its point P (F_ij the
  pair's flux), it adds RR_ij = B (rho_ij - rho_i rho_j) prod_{k != i,j} f_k.
  Taken over every generated pair above RR_SOFT_CUT. v x RR and v x R_n are
  O(alpha^3) and left out of the squared-level weight. P is the event's pair point (EventPairPoint; the
  two-photon MapMomenta point when the event does not balance); R_2 is an
  RR_Generator tree call.
*/
double NLO_Base::RealRealRemainder(size_t i, size_t j)
{
  if (i >= m_rrphot.size() || j >= m_rrphot.size()) return 0.;
  const RRPhotonInfo &gi(m_rrphot[i]), &gj(m_rrphot[j]);
  if (!gi.ok || !gj.ok || !(gi.denom > 0.) || !(gj.denom > 0.) || m_born == 0.) return 0.;
  Vec4D ki(m_photons[i].K()), kj(m_photons[j].K());
  const double phemin(PhotonEminNLO());
  if (phemin > 0. && (ki.E() < phemin || kj.E() < phemin)) return 0.;
  if (Min(ki.E(), kj.E()) < m_rr_soft_cut*sqrt(m_s)) {
    m_softRR++;
    return 0.;
  }
  const size_t nl(m_flavs.size());
  Vec4D_Vector P;
  const bool evpt(EventPairPoint(i, j, P));
  if (!evpt) {
    // fall back to the two-photon map
    P = m_plab;
    MapMomenta(P, ki, kj);
    P.push_back(ki);
    P.push_back(kj);
    CheckMasses(P, 2);
  }
  if (!CheckMomentumConservation(P) || !BalanceOnBeams(P, m_flavs)) { m_zeroRR++; return 0.; }
  const double r2(p_realreal->Calc_R(P)/(2.*pow(2.*M_PI, 6))*BornPhotonSym(2));
  if (p_realreal->FailCut()) { m_failcut = true; return 0.; }
  if (IsBad(r2)) { m_zeroRR++; return 0.; }
  /*
    Each photon's density c is that of its own single-real point (for an ISR
    photon of a multi-photon event the scaled point carries the 1/x^2). At P
    it is carried by the ratio of the incoherent crude eikonals, photon and
    legs of P over those of the point. Using the generation legs instead would
    put a collinear FSR photon against legs it was not emitted from
    (SUB8_FSR_LEGS).
  */
  auto carried = [&](const RRPhotonInfo &g, const Vec4D &kP) {
    if (g.pt.size() != m_flavs.size() + 1) return g.denom;
    const double a(CrudeOnLegs(P, kP)), b(CrudeOnLegs(g.pt, g.pt.back()));
    return (a > 0. && b > 0.) ? g.denom*a/b : g.denom; };
  const double ci(carried(gi, P[nl])), cj(carried(gj, P[nl + 1]));
  /*
    The pair's flux: the singles' (Q - k)^2/Q^2 for an initial-state photon
    (full beams Q, FSR photons 1) taken with both initial-state photons of the
    pair, (Q - K_ISR)^2/Q^2, the event's s'/s for two photons. Other flux
    conventions keep F_i F_j.
  */
  double Fij(gi.flux*gj.flux);
  if (m_flux_mode == fluxmode::event) {
    const Vec4D Q(P[0] + P[1]);
    Vec4D K;
    if (!m_photons[i].IsFSR()) K += P[nl];
    if (!m_photons[j].IsFSR()) K += P[nl + 1];
    if (Q.Abs2() > 0.) Fij = (Q - K).Abs2()/Q.Abs2();
  }
  const double kap(m_rescale_alpha);
  const double rhoij(kap*kap*r2*Fij/(ci*cj*m_born));
  double others(1.);
  for (size_t k(0); k < m_rrphot.size(); ++k)
    if (k != i && k != j) others *= m_rrphot[k].factor;
  // the pair's exact over crude is taken beyond the singles' own exact over crude
  const double rem(m_born*(rhoij - gi.rho*gj.rho)*others);
  if (IsBad(rem)) { m_zeroRR++; return 0.; }
  if (!IsZero(rem)) m_nonZeroRR++;
  return rem;
}

bool NLO_Base::RRSinglesProduct() const
{
  return m_rrtool;
}

double NLO_Base::CalculateRealReal() {
  if (!m_rrtool)
    return 0;
  static bool checked(false);
  if (!checked) {
    checked = true;
    if (m_rr_soft_cut > 0.)
      msg_Info()<<"YFS: double real with RR_SOFT_CUT "<<m_rr_soft_cut
                <<": pairs below it keep the product's factorised double real; "
                <<"0 takes every generated pair."<<std::endl;
  }
  double rr(0);
  m_rr_hard2 = 0.;
  const YFS::Photon_Vector &photons(m_photons);
  if (photons.size() == 0)
    return 0;
  const YFS::Photon *h1 = nullptr, *h2 = nullptr;
  for (const YFS::Photon &g : photons) {
    if (!h1 || g.E() > h1->E())      { h2 = h1; h1 = &g; }
    else if (!h2 || g.E() > h2->E()) { h2 = &g; }
  }
  for (size_t i(0); i < photons.size(); ++i)
    for (size_t j(i + 1); j < photons.size(); ++j) {
      const double contrib(RealRealRemainder(i, j));
      rr += contrib;
      const YFS::Photon *pi(&photons[i]), *pj(&photons[j]);
      if ((pi == h1 && pj == h2) || (pi == h2 && pj == h1)) m_rr_hard2 = contrib;
    }
  return rr;
}
