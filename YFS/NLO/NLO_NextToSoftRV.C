/*!
  \file NLO_NextToSoftRV.C

  YFS: RV_NEXT_TO_SOFT. The IR-subtracted one-loop over the tree at an
  (n+1)-body point with a soft photon, v_{n+1} = lt_{n+1} - B~(legs), from
  its soft expansion instead of the (n+1)-point loop. Summed over all
  helicities the one-photon amplitudes at tree level and at one loop are, to
  O(x^0) relative to the eikonal, the eikonal times the n-body amplitudes at
  the shifted legs p~ (the subleading soft operator; its spin part drops in
  the sum), plus at one loop the one-loop soft function (arXiv:2112.07570,
  arXiv:2312.11386). So
    lt_{n+1}(p, k) = lt_B(p~) + Delta_S + O(x^2 log),
  and v_{n+1} = lt_B(p~) - B~(p) + Delta_S - c, one Born-loop call, with
  Delta_S from NextToSoftSoftFunction (REPORT-rv-soft-function in
  yfs-helpers/nlp-power-corrections) and c the photon counterterm.
*/

#include "YFS/NLO/NLO_Base.H"
#include "YFS/NLO/Virtual.H"
#include "YFS/NLO/NLO_Base_Internal.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Phys/Flavour.H"

#include <iomanip>
#include <iostream>
#include <sstream>

using namespace YFS;
using namespace ATOOLS;

namespace {

  /*!
    The final legs of q put back on their mass shells m2 with total momentum
    P: boosted to their rest frame, 3-momenta scaled by one factor until the
    energies sum to sqrt(P^2), boosted onto P.
  */
  bool FinalStateOnShell(Vec4D_Vector &q, size_t first, const std::vector<double> &m2,
                         const Vec4D &P)
  {
    Vec4D Q;
    for (size_t i(first); i < q.size(); ++i) Q += q[i];
    if (!(Q.Abs2() > 0.) || !(P.Abs2() > 0.)) return false;
    const double M(P.Mass());
    Poincare rest(Q);
    std::vector<Vec3D> p3;
    for (size_t i(first); i < q.size(); ++i) {
      Vec4D v(q[i]);
      rest.Boost(v);
      p3.push_back(Vec3D(v));
    }
    double xi(1.);
    for (int it(0); it < 50; ++it) {
      double E(0.), dE(0.);
      for (size_t i(0); i < p3.size(); ++i) {
        const double p2(p3[i].Sqr()), e(sqrt(xi*xi*p2 + m2[first + i]));
        E += e;
        dE += xi*p2/e;
      }
      if (!(dE > 0.)) return false;
      const double step((E - M)/dE);
      xi -= step;
      if (std::abs(step) < 1e-15) break;
    }
    Poincare toP(P);
    for (size_t i(0); i < p3.size(); ++i) {
      const Vec3D v3(xi*p3[i]);
      Vec4D v(sqrt(v3.Sqr() + m2[first + i]), v3);
      toP.BoostBack(v);
      q[first + i] = v;
    }
    return true;
  }

}

bool NLO_Base::NextToSoftShiftedLegs(const Vec4D_Vector &p, Vec4D_Vector &pt) const
{
  const size_t n(m_flavs.size());
  if (p.size() != n + 1) return false;
  const Vec4D &k(p.back());
  Vec4D J;
  std::vector<double> m2(n);
  for (size_t l(0); l < n; ++l) {
    m2[l] = sqr(m_flavs[l].Mass());
    const double Q(m_flavs[l].Charge());
    if (Q == 0.) continue;
    const double pk(p[l]*k);
    if (!(pk > 0.)) return false;
    J += ((l < 2 ? -1. : 1.)*Q/pk)*p[l];
  }
  const double J2(J.Abs2());
  if (!(J2 < 0.)) return false;
  pt.assign(p.begin(), p.end() - 1);
  for (size_t l(0); l < n; ++l) {
    const double Q(m_flavs[l].Charge());
    if (Q == 0.) continue;
    pt[l] = p[l] - (Q/J2)*(J - ((p[l]*J)/(p[l]*k))*k);
  }
  // beams on their shells along their own directions, final state onto them
  for (size_t l(0); l < 2; ++l) {
    const Vec3D b(pt[l]);
    pt[l] = Vec4D(sqrt(b.Sqr() + m2[l]), b);
  }
  return FinalStateOnShell(pt, 2, m2, pt[0] + pt[1]);
}

bool NLO_Base::NextToSoftRealVirtualFactor(const Vec4D_Vector &p, double &v1)
{
  if (p_virt == NULL || p_virt->p_loop_me == NULL || p.size() != m_flavs.size() + 1)
    return false;
  Vec4D_Vector pt;
  if (!NextToSoftShiftedLegs(p, pt)) return false;
  // the Born loop over its tree at p~, as the Born virtual (canonical frame)
  const double lt(p_virt->CalcInFrame(pt, CanonicalBeamFrame(pt), 1.));
  if (p_virt->FailCut() || IsBad(lt)) return false;
  double ltb(lt + PhotonMassLoopShift(p_virt->p_loop_me.get(),
                                      p_virt->E1()*p_virt->m_factor, pt));
  // B~ on the (n+1) point's own legs, as RealVirtualFactor
  Vec4D_Vector legs(p.begin(), p.end() - 1);
  p_nlodipoles->MakeDipolesII(m_flavs, legs, legs);
  p_nlodipoles->MakeDipoles(m_flavs, legs, legs);
  p_nlodipoles->MakeDipolesIF(m_flavs, legs, legs);
  p_nlodipoles->p_yfsFormFact->p_virt = p_virt->p_loop_me.get();
  const double sub(p_nlodipoles->CalculateVirtualSub());
  if (IsBad(sub)) return false;
  /*
    The (n+1)-point loop renormalises the emitted photon's coupling in the
    input scheme, the Born loop has no such photon. v_{n+1} - v then tends to
    -c (RV_PHOTON_CT, m_rvct, added back in CalculateRealVirtualRemainder), so
    the soft expansion carries -c as well.
  */
  // the one-loop soft function in the provider's coupling and scale
  double deltas(0.);
  const double mu(p_virt->p_loop_me->IRscale());
  if (!NextToSoftSoftFunction(p, 2.*p_virt->m_factor, mu*mu, deltas)) return false;
  ltb += deltas;
  v1 = ltb - sub/m_rescale_alpha - m_rvct;
  return !IsBad(v1);
}

namespace {

  /*!
    The leg function of the one-loop soft function: 2 - 2 ln(rho) for
    rho << 1 (arXiv:2112.07570 eq. (A.2b)), 5/4 - ln(rho) for rho >> 1 (from
    hep-ph/0109279 eqs. (2.18), (2.36)), and between them the interpolation
    of REPORT-rv-soft-function Section 2.4, which is not derived. theta = -1
    for an incoming leg, +1 for an outgoing one.
  */
  double SoftFunctionLeg(double rho, double theta)
  {
    const double lr(log(rho)), d(1. + theta*rho);
    // ln(rho)/(1 - rho) is regular at rho = 1
    const double t(std::abs(d) < 1e-6 && theta < 0. ? -1. + 0.5*(rho - 1.) : lr/d);
    return 1.25 - lr - t + 0.75/(1. + rho);
  }

  /*!
    The real finite part F_2 of the I_2 integral of arXiv:2112.07570 eq.
    (A.2e), in units where Re I_2 = 4 F_2/(16 pi^2 s_ij v_ij), for emitter i
    with lmu = ln(mu^2/m_i^2), rho = 2|p_i.k|/m_i^2, and the pair's velocity
    v = sqrt(1 - m_i^2 m_j^2/(P_i.P_j)^2), chi = (1 - v)/(1 + v). The Coulomb
    constant is +pi^2 for two incoming legs and -pi^2 for two outgoing legs
    (the Coulomb phase pole times the phase of an outgoing emitter), derived in
    REPORT-rv-soft-function-I2 (yfs-helpers/nlp-power-corrections).
  */
  double SoftFunctionI2(double lmu, double rho, double v, bool bothin, bool bothout)
  {
    const double chi((1. - v)/(1. + v)), lc(log(chi));
    double f(0.5*lc*(lmu - 2.*log(rho)) - M_PI*M_PI/6. - 0.25*lc*lc
             + log(1. - chi)*lc + DiLog(chi));
    if (bothin) f += M_PI*M_PI;
    if (bothout) f -= M_PI*M_PI;
    return f;
  }

}

/*
  Geometric factors of arXiv:2112.07570 eq. (3.31c) with eq. (3.29b), all
  momenta counted incoming, P_l = -theta_l p_l, q_l = -theta_l Q_l,
    a_il = P_i.P_l/((P_i.k)(P_l.k)),  E = -sum_{i,l} q_i q_l a_il,
    G_i  = (1/E) sum_{j != i} q_i^2 q_j [sum_l q_l (a_il - a_jl)]
           (P_j.k)(P_i.P_j)/((P_i.P_j)^2 - m_i^2 m_j^2),
  the I_2 term dropped (suppressed by m_i^2 m_j^2/s_ij^2). Every pair of
  charged legs enters, initial-initial, final-final and initial-final.
*/
bool NLO_Base::NextToSoftSoftFunction(const Vec4D_Vector &p, double alpha_over_pi,
                                      double mu2, double &deltas) const
{
  const size_t n(m_flavs.size());
  if (p.size() != n + 1 || !(mu2 > 0.)) return false;
  const Vec4D &k(p.back());
  std::vector<size_t> charged;
  std::vector<Vec4D> P(n);
  std::vector<double> q(n, 0.), m(n, 0.), pk(n, 0.);
  for (size_t l(0); l < n; ++l) {
    if (m_flavs[l].Charge() == 0.) continue;
    const double theta(l < 2 ? -1. : 1.);
    m[l] = m_flavs[l].Mass();
    if (!(m[l] > 0.)) return false;
    P[l] = -theta*p[l];
    q[l] = -theta*m_flavs[l].Charge();
    pk[l] = P[l]*k;
    if (pk[l] == 0.) return false;
    charged.push_back(l);
  }
  if (charged.size() < 2) return false;
  auto a = [&](size_t i, size_t l) { return (P[i]*P[l])/(pk[i]*pk[l]); };
  double eik(0.);
  for (size_t i : charged)
    for (size_t l : charged) eik -= q[i]*q[l]*a(i, l);
  if (!(std::abs(eik) > 0.)) return false;
  const double rs(sqrt((p[0] + p[1]).Abs2()));
  const double x(2.*(k*(p[0] + p[1]))/(rs*rs));
  static const double vmin(ATOOLS::Settings::GetMainSettings()["YFS"]
                           ["RV_NEXT_TO_SOFT_VMIN"].Get<double>());
  double sum(0.), sumi2(0.), gmax(0.);
  for (size_t i : charged) {
    const double theta(i < 2 ? -1. : 1.);
    const double rho(2.*std::abs(p[i]*k)/sqr(m[i]));
    const double lmu(log(mu2/sqr(m[i])));
    double G(0.);
    for (size_t j : charged) {
      if (j == i) continue;
      double T(0.);
      for (size_t l : charged) T += q[l]*(a(i, l) - a(j, l));
      const double pipj(P[i]*P[j]), det(pipj*pipj - sqr(m[i]*m[j]));
      if (!(det > 0.)) return false;
      const double Gij(q[i]*q[i]*q[j]*T*pk[j]*pipj/det/eik);
      G += Gij;
      // the I_2 term, weighted by (1 - v^2)/v, of order one for a heavy pair
      // near threshold, where fixed order fails (v < RV_NEXT_TO_SOFT_VMIN)
      const double v(sqrt(det)/std::abs(pipj)), w((1. - v*v)/v);
      if (!(w > 1e-12)) continue;
      if (v < vmin) return false;
      const bool bothin(i < 2 && j < 2), bothout(i >= 2 && j >= 2);
      sumi2 += Gij*w*SoftFunctionI2(lmu, rho, v, bothin, bothout);
    }
    gmax = Max(gmax, std::abs(G));
    sum += G*(lmu + SoftFunctionLeg(rho, theta));
  }
  // near a zero of the eikonal factor the expansion relative to it fails
  if (x > 0. && gmax/x > 3.) return false;
  deltas = alpha_over_pi*(sum + sumi2);
  return !IsBad(deltas);
}
