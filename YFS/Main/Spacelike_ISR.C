#include "YFS/Main/Spacelike_ISR.H"

#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"

#include <algorithm>
#include <cmath>
#include <vector>

using namespace ATOOLS;
using namespace YFS;

namespace {

  // 1 - |p|/E without the cancellation, for a massive p
  double OneMinusBeta(const Vec4D &p)
  {
    const double E(p[0]), P(p.PSpat()), m2(std::max(0., p.Abs2()));
    return (E > 0. && E + P > 0.) ? m2 / (E * (E + P)) : 1. - P / E;
  }

  // The frame of P^ = p + p~': p along +z there. The two legs have the same
  // mass, so p~' points along -z with the same energy.
  struct PairFrame {
    Poincare boost, rotate;
    double energy, beta, oneminusbeta;

    PairFrame(const Vec4D &p, const Vec4D &ptout)
    {
      const Vec4D P(p + ptout);
      boost = Poincare(P);
      Vec4D pr(p);
      boost.Boost(pr);
      rotate = Poincare(Vec4D(0., 0., 0., 1.), pr);
      energy = 0.5 * P.Mass();
      oneminusbeta = OneMinusBeta(pr);
      beta = 1. - oneminusbeta;
    }

    // a vector given with p along +z, back to the lab
    Vec4D ToLab(Vec4D k) const
    {
      rotate.Rotate(k);
      boost.BoostBack(k);
      return k;
    }
  };

}

Spacelike_ISR::Spacelike_ISR(double alpha, double eps, double deltacut,
                             Random ran)
  : m_alpha(alpha), m_eps(eps), m_deltacut(deltacut), m_ran(ran) {}

bool Spacelike_ISR::ReducedIncoming(const Vec4D &p, const Vec4D &pq,
                                    double sphat, Vec4D &ptin)
{
  /*
    p~ = (E, sqrt(E^2 - m^2) n) with n the direction of p. Solve
    A = E a - b sqrt(E^2 - m^2) for E, with A = (s' - m^2 - m_q^2)/2,
    a = p_q^0 and b = n.p_q. Squared, this is
    (a^2 - b^2) E^2 - 2 A a E + A^2 + b^2 m^2 = 0. Here a^2 - b^2 =
    m_q^2 + |p_q,perp|^2, which vanishes for a massless parton head on.
  */
  const double m2(std::max(0., p.Abs2())), mq2(std::max(0., pq.Abs2()));
  const Vec3D n(Vec3D(p) / p.PSpat()), pq3(pq);
  const double A(0.5 * (sphat - m2 - mq2)), a(pq[0]), b(n * pq3);
  const double perp2(std::max(0., pq3.Sqr() - b * b));
  const double c2(mq2 + perp2);
  auto residual = [&](double E) {
    if (E < std::sqrt(m2)) return 1e300;
    return std::abs(E * a - b * std::sqrt(E * E - m2) - A) / std::max(A, 1e-300);
  };
  std::vector<double> roots;
  if (c2 < 1e-14 * a * a) {
    if (A * a > 0.) roots.push_back((A * A + b * b * m2) / (2. * A * a));
  }
  else {
    const double disc(A * A * a * a - c2 * (A * A + b * b * m2));
    if (disc >= 0.) {
      roots.push_back((A * a + std::sqrt(disc)) / c2);
      roots.push_back((A * a - std::sqrt(disc)) / c2);
    }
  }
  double best(-1.), bestres(1e-8);
  for (double E : roots)
    if (residual(E) < bestres) { bestres = residual(E); best = E; }
  if (best < 0.) return false;
  ptin = Vec4D(best, std::sqrt(std::max(0., best * best - m2)) * n);
  return true;
}

double Spacelike_ISR::DgDv(const Vec4D &p, const Vec4D &ptin,
                           const Vec4D &ptout, const Vec4D &pq, double spdf)
{
  /*
    p~ moves along n with its energy, so dp~/dE~ = u = (1, (E~/|p~|) n).
    ds'/dE~ = 2 u.p_q and dg/dE~ = 2 u.p~', so with v = 1 - s'/s'_pdf
    |dg/dv| = s'_pdf (u.p~') / (u.p_q).
  */
  const Vec3D n(Vec3D(p) / p.PSpat());
  const Vec4D u(1., (ptin[0] / ptin.PSpat()) * n);
  return std::abs(spdf * (u * ptout) / (u * pq));
}

double Spacelike_ISR::Lambda(const Vec4D &p, const Vec4D &q, const Vec4D &khat)
{
  const Vec4D r(p - q);
  const double b(khat * r), K2(khat.Abs2()), c(r.Abs2() - p.Abs2());
  const double disc(b * b - K2 * c);
  if (disc < 0.) return -1.;
  const double den(b + std::sqrt(disc));
  if (den <= 0.) return -1.;
  return c / den;
}

bool Spacelike_ISR::SinglePhoton(const Vec4D &p, const Vec4D &q,
                                 const Vec4D &khat, Vec4D &k, Vec4D &pout)
{
  const double lambda(Lambda(p, q, khat));
  if (!(lambda > 0.)) return false;
  k = lambda * khat;
  pout = p - q - k;
  return pout[0] > 0.;
}

double Spacelike_ISR::PhotonDot(const Vec4D &a, const Vec4D &k)
{
  const double A(a.PSpat()), K(k.PSpat());
  if (!(A > 0.) || !(K > 0.)) return a * k;
  const Vec3D d(Vec3D(a) / A - Vec3D(k) / K);
  const double m2(std::max(0., a.Abs2()));
  return k[0] * (m2 / (a[0] + A) + 0.5 * A * d.Sqr());
}

namespace {
  // the part of a transverse to the unit vector n
  Vec3D Transverse(const Vec3D &a, const Vec3D &n) { return a - (a * n) * n; }
}

double Spacelike_ISR::Eikonal(const Vec4D &k, const Vec4D &a, const Vec4D &b)
{
  const double K(k.PSpat());
  if (!(K > 0.)) return 0.;
  const Vec3D n(Vec3D(k) / K);
  const Vec3D J(Transverse(Vec3D(a), n) / PhotonDot(a, k)
                - Transverse(Vec3D(b), n) / PhotonDot(b, k));
  return J.Sqr();
}

double Spacelike_ISR::IsrFraction(const Vec4D &k, const Vec4D &p,
                                  const Vec4D &pout)
{
  const double pk(PhotonDot(p, k)), poutk(PhotonDot(pout, k));
  return poutk / (pk + poutk);
}

double Spacelike_ISR::EikonalRatio(const Vec4D_Vector &photons,
                                   const std::vector<double> &crudedens,
                                   const Vec4D &p, const Vec4D &pout,
                                   double alpha, set which)
{
  const double norm(alpha / (4. * M_PI * M_PI));
  double ratio(1.);
  for (size_t i(0); i < photons.size(); ++i) {
    const Vec4D &k(photons[i]);
    const double zeta(IsrFraction(k, p, pout));
    ratio *= norm * Eikonal(k, p, pout)
             * (which == set::isr ? zeta : 1. - zeta) / crudedens[i];
  }
  return ratio;
}

namespace {

  // Gauss-Legendre nodes and weights on [-1, 1]
  void GaussLegendre(int n, std::vector<double> &x, std::vector<double> &w)
  {
    x.assign(n, 0.);
    w.assign(n, 0.);
    for (int i(0); i < (n + 1) / 2; ++i) {
      double z(std::cos(M_PI * (i + 0.75) / (n + 0.5))), pp(0.);
      for (int it(0); it < 100; ++it) {
        double p1(1.), p2(0.);
        for (int j(0); j < n; ++j) {
          const double p3(p2);
          p2 = p1;
          p1 = ((2. * j + 1.) * z * p2 - j * p3) / (j + 1.);
        }
        pp = n * (z * p1 - p2) / (z * z - 1.);
        const double z1(z);
        z = z1 - p1 / pp;
        if (std::abs(z - z1) < 1e-15) break;
      }
      x[i] = -z;
      x[n - 1 - i] = z;
      w[i] = w[n - 1 - i] = 2. / ((1. - z * z) * pp * pp);
    }
  }

}

double Spacelike_ISR::SoftFrameShift(const Vec4D &p, const Vec4D &pout,
                                     const Vec4D &uI, const Vec4D &uF,
                                     double alpha, int nt, int nphi)
{
  const Poincare toF(uF);
  Vec4D pF(p), poF(pout), uIF(uI / uI.Mass());
  toF.Boost(pF);
  toF.Boost(poF);
  toF.Boost(uIF);
  const Poincare axis(Vec4D(0., 0., 0., 1.), poF);
  const double omb(OneMinusBeta(poF)), beta(1. - omb);
  const double tlo(std::log(omb)), thi(std::log(1. + beta));
  std::vector<double> x, w;
  GaussLegendre(nt, x, w);
  const double norm(alpha / (4. * M_PI * M_PI));
  double sum(0.);
  for (int i(0); i < nt; ++i) {
    const double t(0.5 * (thi + tlo) + 0.5 * (thi - tlo) * x[i]);
    const double del(std::exp(t));
    const double c(std::max(-1., std::min(1., (1. - del) / beta)));
    const double s(std::sqrt(std::max(0., 1. - c * c)));
    // dcos = del dt / beta
    const double jt(0.5 * (thi - tlo) * w[i] * del / beta);
    for (int j(0); j < nphi; ++j) {
      const double phi(2. * M_PI * (j + 0.5) / nphi);
      Vec4D n(1., s * std::cos(phi), s * std::sin(phi), c);
      axis.Rotate(n);
      const double zeta(IsrFraction(n, pF, poF));
      sum += jt * (2. * M_PI / nphi) * norm * Eikonal(n, pF, poF)
             * (1. - zeta) * std::log(n * uIF);
    }
  }
  return sum;
}

double Spacelike_ISR::GammaI(const Vec4D &p, const Vec4D &ptout) const
{
  const PairFrame f(p, ptout);
  const double N(std::log((1. + f.beta) / f.oneminusbeta) / f.beta);
  return m_alpha / (2. * M_PI) * N * (1. + f.beta * f.beta);
}

int Spacelike_ISR::NPhotons(double nbar) const
{
  // the hardest photon, and a Poisson number of softer ones
  int N(0);
  double sum(0.);
  while (true) {
    N += 1;
    sum += std::log(m_ran());
    if (sum <= -nbar) break;
  }
  return N;
}

double Spacelike_ISR::SampleDel1(double beta) const
{
  // 1 - beta cos, log-uniform on [1 - beta, 1 + beta]
  const double omb(1. - beta), opb(1. + beta);
  return omb * std::pow(opb / omb, m_ran());
}

Spacelike_ISR_Result Spacelike_ISR::Generate(const Vec4D &p, const Vec4D &pq,
                                             const Vec4D &ptin,
                                             const Vec4D &ptout,
                                             double v, double spdf) const
{
  Spacelike_ISR_Result res;
  const double gI(GammaI(p, ptout));
  if (v < m_eps) {
    // no resolved photon: the soft region, spread over [deltacut, eps) with
    // the density gamma_I v^{gamma_I-1} eps^{-gamma_I}, which integrates to 1
    // over [0, eps). The Born's own leptons stay.
    const double corr(m_deltacut > 0.
                      ? 1. / (1. - std::pow(m_deltacut / m_eps, gI)) : 1.);
    res.ok = true;
    res.pout = ptout;
    res.lambda = 0.;
    res.jacobian = 1.;
    res.eikonalratio = 1.;
    res.crude = gI * std::pow(v, gI - 1.) * std::pow(m_eps, -gI) * corr;
    res.weight = res.crude;
    return res;
  }
  const PairFrame f(p, ptout);
  const double N(std::log((1. + f.beta) / f.oneminusbeta) / f.beta);
  const double nbar(gI * std::log(v / m_eps));
  if (!std::isfinite(nbar) || nbar < 0. || nbar > 50.) {
    static int nprint(0);
    if (nprint++ < 5)
      msg_Error() << METHOD << "(): nbar = " << nbar << " (gamma_I " << gI
                  << ", v " << v << ", eps " << m_eps << ", p " << p
                  << ", p~' " << ptout << ")\n";
    return res;
  }
  const int n(NPhotons(nbar));
  Vec4D_Vector khat;
  std::vector<double> rho, wfrac;
  Vec4D Khat;
  for (int i(0); i < n; ++i) {
    const double w(i == 0 ? v : m_eps * std::pow(v / m_eps, m_ran()));
    const double del1(SampleDel1(f.beta));
    const double c(std::max(-1., std::min(1., (1. - del1) / f.beta)));
    const double s(std::sqrt(std::max(0., 1. - c * c)));
    const double phi(2. * M_PI * m_ran());
    const double E(w * f.energy);
    khat.push_back(f.ToLab(Vec4D(E, E * s * std::cos(phi),
                                 E * s * std::sin(phi), E * c)));
    rho.push_back(1. / (2. * M_PI * N * del1));
    wfrac.push_back(w);
    Khat += khat.back();
  }
  const Vec4D q(ptin - ptout);
  const double lambda(Lambda(p, q, Khat));
  if (!(lambda > 0.)) return res;
  res.lambda = lambda;
  res.khat = khat;
  for (const Vec4D &k : khat) res.photons.push_back(lambda * k);
  const Vec4D K(lambda * Khat);
  res.pout = p - q - K;
  // the small root can still leave the electron with negative energy
  if (!(res.pout[0] > 0.)) return res;
  res.jacobian = DgDv(p, ptin, ptout, pq, spdf) / (2. * (K * res.pout));
  for (size_t i(0); i < res.photons.size(); ++i) {
    const double EP(lambda * wfrac[i] * f.energy);
    res.crudedens.push_back(gI * rho[i] / (EP * EP));
  }
  res.eikonalratio = EikonalRatio(res.photons, res.crudedens, p, res.pout,
                                  m_alpha, set::isr);
  res.crude = std::exp(nbar) * gI;
  res.weight = res.crude * res.jacobian * res.eikonalratio;
  res.ok = true;
  return res;
}
