/*
  ACRAIC on the lepton line of e p -> e X (one spacelike stage {e_in, e_out}).

  With one stage there is one partition. Every photon j carries the stage's
  soft factor s_j at the physical legs, and

    A_0 = B prod_i s_i,
    A_1 = A_0 + sum_j beta_1(k_j) prod_{i != j} s_i,
    beta_1(k_j) = s_j (R_j - B),   R_j = M_1(k_j) / s_j(k_j),

  where M_1(k_j) is Comix's one-photon amplitude at the configuration the
  generator built for photon j (the Born legs with photon j alone,
  YFS_Handler_LeptonHadron.C) and s_j(k_j) the stage soft factor on those legs.
  The rescale R_j s_j keeps the subtraction exactly s_j B, as ACRAIC's
  TCHANNEL_MULTIPHOTON one-photon points do. The crude is |B|^2 prod |s_i|^2,
  so the physical soft factors cancel in rho_1 / rho_crude:

    rho_1 / rho_crude = sum_h |B + sum_j (R_j(h_j) - B)|^2 / sum |B|^2 .

  The photon helicities h_j are summed exactly. With D_j(h) = R_j(h) - B,
  <.> the average over h_j and |s_j(+)| = |s_j(-)| (massless photon),
    <|B + sum_j D_j|^2> = |B + sum_j <D_j>|^2 + sum_j (<|D_j|^2> - |<D_j>|^2),
  per fermion helicity f. At one photon this is the beta-bar_1 ratio
  R / (S~ B) of the YFS.NLO column. The flux of the configuration over the
  Born's (YFS_Handler_LeptonHadron.C) multiplies |R_j|^2.

  ACRAIC: TNP_STREAMS (Acraic_Tnp.C) on the lepton line, O(alpha) only. The
  amplitude the nominal squares is F = B (1 + vhalf) + sum_j D_j, vhalf =
  delta_V/2. Its classes: B0 = B (1 + vhalf), and each photon's D_j in ISR
  when its incoming-leg eikonal |s_in(k_j)|^2 is the larger, else FSR (the
  single stage has no MULTI term, its template is 0). With the photon
  helicities summed,
    T_B0 = 2 Re B0^* a,   T_j = 2 Re <D_j>^* a + 2 (<|D_j|^2> - |<D_j>|^2),
  a = B0 + sum_j <D_j>, so sum_c T_c = 2 (|a|^2 + sum_j var_j) = 2 x nominal.
*/
#include "YFS/ACRAIC/Acraic_Base.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"

using namespace YFS;
using namespace ATOOLS;

bool Acraic_Base::LeptonLine(const Vec4D_Vector &born,
                             const std::vector<Vec4D_Vector> &conf,
                             const std::vector<double> &flux,
                             size_t lep, size_t out, LeptonLineResult &res,
                             double vhalf, const std::vector<double> *stable)
{
  res = LeptonLineResult();
  if (born.size() != m_flavs.size() || conf.size() != flux.size()) return false;
  m_pacraic = born;
  BuildComixBornAlignment();   // unit alignment and Comix's flips (no f fbar)
  if (!m_cxbalignok) return false;
  const int nh(Amplitude::NHel());
  const int flips(ComixLegFlips(Amplitude::s_nlegs));
  Amplitude C;
  if (!ComixBornAmplitude(born, C, NULL, -1., -1.)) return false;
  std::vector<Complex> B(nh);
  for (int f(0); f < nh; ++f) {
    B[f] = C.m_A[FlipLegs(f, flips)];
    res.born += std::norm(B[f]);
  }
  if (!(res.born > 0.)) return false;

  const double rn(RealNorm());
  const double q(m_flavs[lep].Charge());
  static const int probe(Settings::GetMainSettings()["ACRAIC"]["LEPTON_LINE_PROBE"]
                         .SetDefault(0).Get<int>());
  static int nprobe(0);
  static const double stabtol(Settings::GetMainSettings()["ACRAIC"]["LEPTON_LINE_STABILITY"]
                              .SetDefault(1e-2).Get<double>());
  // per fermion helicity: sum_j <D_j> and sum_j (<|D_j|^2> - |<D_j>|^2)
  std::vector<Complex> dsum(nh, Complex(0., 0.));
  std::vector<double> dvar(nh, 0.);
  // TNP: per photon its class, <D_j> and variance, per fermion helicity
  std::vector<int> tnpcls;
  std::vector<std::vector<Complex>> tnpmean;
  std::vector<std::vector<double>> tnpvar;
  for (size_t j(0); j < conf.size(); ++j) {
    const Vec4D_Vector &pp(conf[j]);
    if (pp.size() != m_flavs.size() + 1) continue;
    const Vec4D &k(pp.back()), &pin(pp[lep]), &po(pp[out]);
    const double sf(std::sqrt(flux[j]));
    // the configuration conserves momentum, so Comix may project it: without
    // the projection a photon in a lepton's dead cone at large Q^2 gave
    // amplitudes 1e7 too large (see LeptonLine in Acraic_Base.H)
    std::vector<Complex> R[2];
    Amplitude M1[2];
    bool ok(ComixRealProjected(pp, M1));
    for (int ih(0); ih < 2 && ok; ++ih) {
      const int hel(ih == 0 ? 1 : -1);
      const Complex s(q * (SfactorLeg(po, k, hel) - SfactorLeg(pin, k, hel)));
      if (!(std::abs(s) > 0.)) { ok = false; break; }
      R[ih].resize(nh);
      for (int f(0); f < nh; ++f) R[ih][f] = sf * M1[ih].m_A[f] / (rn * s);
    }
    if (!ok) { res.ratio.push_back(1.); continue; }
    double r2(0.);
    std::vector<Complex> mj(nh);
    std::vector<double> vj(nh);
    for (int f(0); f < nh; ++f) {
      const Complex d0(R[0][f] - B[f]), d1(R[1][f] - B[f]);
      mj[f] = 0.5 * (d0 + d1);
      vj[f] = 0.5 * (std::norm(d0) + std::norm(d1)) - std::norm(mj[f]);
      r2 += 0.5 * (std::norm(R[0][f]) + std::norm(R[1][f]));
    }
    // the stability check against the projected squared real (see LeptonLine in Acraic_Base.H)
    const double cstable(stable && j < stable->size() ? (*stable)[j] : -1.);
    if (cstable >= 0. && !(std::abs(r2 / res.born - cstable) <= stabtol * std::max(cstable, 1.))) {
      ++res.nunstable;
      r2 = cstable * res.born;
      for (int f(0); f < nh; ++f) {
        mj[f] = (std::sqrt(cstable) - 1.) * B[f];
        vj[f] = 0.;
      }
    }
    for (int f(0); f < nh; ++f) {
      dsum[f] += mj[f];
      dvar[f] += vj[f];
    }
    if (m_tnp) {
      // beam- or final-collinear: the larger leg eikonal (helicity independent)
      const double ein(std::norm(SfactorLeg(pin, k, 1))), eout(std::norm(SfactorLeg(po, k, 1)));
      tnpcls.push_back(ein >= eout ? tnp_isr : tnp_fsr);
      tnpmean.push_back(mj);
      tnpvar.push_back(vj);
    }
    res.ratio.push_back(r2 / res.born);
    if (probe > 0 && nprobe < probe) {
      ++nprobe;
      // the soft limit: R_j -> B in modulus and phase, per helicity
      int fmax(0);
      for (int f(1); f < nh; ++f) if (std::abs(B[f]) > std::abs(B[fmax])) fmax = f;
      std::cerr << "@@@ LEPTONLINE E_k " << k[0] << " ratio " << r2 / res.born
                << " R+/B " << R[0][fmax] / B[fmax] << " R-/B " << R[1][fmax] / B[fmax]
                << std::endl;
    }
  }
  for (int f(0); f < nh; ++f) {
    const Complex a(B[f] + dsum[f]);
    res.rho1 += std::norm(a) + dvar[f];
    res.rho01 += std::real(std::conj(B[f]) * a);
  }
  if (m_tnp) {
    res.tnp.assign(tnp_multi + 1, 0.);
    for (int f(0); f < nh; ++f) {
      const Complex b0((1. + vhalf) * B[f]);
      const Complex a(b0 + dsum[f]);
      res.tnp[tnp_b0] += 2. * std::real(std::conj(b0) * a);
      for (size_t j(0); j < tnpcls.size(); ++j)
        res.tnp[tnpcls[j]] += 2. * std::real(std::conj(tnpmean[j][f]) * a) + 2. * tnpvar[j][f];
    }
  }
  return true;
}
