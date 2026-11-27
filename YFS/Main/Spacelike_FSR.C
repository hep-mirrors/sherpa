#include "YFS/Main/Spacelike_FSR.H"
#include "YFS/Main/Spacelike_ISR.H"

#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Message.H"

#include <algorithm>
#include <cmath>

using namespace ATOOLS;
using namespace YFS;

namespace {

  double OneMinusBeta(const Vec4D &p)
  {
    const double E(p[0]), P(p.PSpat()), m2(std::max(0., p.Abs2()));
    return (E > 0. && E + P > 0.) ? m2 / (E * (E + P)) : 1. - P / E;
  }

  double Kallen(double a, double b, double c)
  {
    return a * a + b * b + c * c - 2. * (a * b + a * c + b * c);
  }

}

Spacelike_FSR::Spacelike_FSR(double alpha, double eps, Random ran)
  : m_alpha(alpha), m_eps(eps), m_ran(ran) {}

double Spacelike_FSR::PairPhaseSpace(double s, double m12, double m22)
{
  if (!(s > 0.)) return 0.;
  return std::sqrt(std::max(0., Kallen(s, m12, m22))) / s;
}

Vec4D_Vector Spacelike_FSR::ScalePhotons(const Vec4D_Vector &yhat, double s,
                                         double &sprime, double &onePlusD)
{
  /*
    k = c yhat with c = sqrt(s / (4(1 - a) + b)). This is the YFS3 scaling
    yhat -> yhat/(1 - a) -> times sqrt(s')/2, with s' = s yy and
    yy = 4(1-a)^2/(4(1-a) + b). It gives (P' + K)^2 = s for P' = (sqrt(s'), 0).
    Under yhat -> t yhat, d ln c/d ln t = (2a - b)/(4 - 4a + b), so the
    rank-one Jacobian is 1 + D = (4 - 2a)/(4 - 4a + b).
  */
  sprime = s;
  onePlusD = 1.;
  Vec4D_Vector k;
  if (yhat.empty()) return k;
  Vec4D Y;
  for (const Vec4D &y : yhat) Y += y;
  const double a(Y[0]), b(std::max(0., Y.Abs2())), u(1. - a);
  if (!(u > 0.)) return k;
  const double den(4. * u + b);
  const double c(std::sqrt(s / den));
  sprime = s * 4. * u * u / den;
  onePlusD = (4. - 2. * a) / (4. - 4. * a + b);
  for (const Vec4D &y : yhat) k.push_back(c * y);
  return k;
}

Vec4D_Vector Spacelike_FSR::QFramePhotons(const Vec4D_Vector &yhat, double s,
                                          double &sprime)
{
  double opd;
  Vec4D_Vector k(ScalePhotons(yhat, s, sprime, opd));
  if (k.empty()) return k;
  Vec4D T(std::sqrt(sprime), 0., 0., 0.);
  for (const Vec4D &ki : k) T += ki;
  const Poincare fromF(T);
  for (Vec4D &ki : k) fromF.Boost(ki);
  return k;
}

namespace {

  double Determinant(std::vector<std::vector<double>> a)
  {
    const size_t n(a.size());
    double det(1.);
    for (size_t c(0); c < n; ++c) {
      size_t piv(c);
      for (size_t r(c + 1); r < n; ++r)
        if (std::abs(a[r][c]) > std::abs(a[piv][c])) piv = r;
      if (piv != c) { std::swap(a[piv], a[c]); det = -det; }
      if (a[c][c] == 0.) return 0.;
      det *= a[c][c];
      for (size_t r(c + 1); r < n; ++r) {
        const double f(a[r][c] / a[c][c]);
        for (size_t j(c); j < n; ++j) a[r][j] -= f * a[c][j];
      }
    }
    return det;
  }

  // null photons from their 3-vectors
  Vec4D_Vector Null(const std::vector<double> &x)
  {
    Vec4D_Vector y;
    for (size_t i(0); i + 2 < x.size(); i += 3)
      y.push_back(Vec4D(std::sqrt(x[i] * x[i] + x[i + 1] * x[i + 1]
                                  + x[i + 2] * x[i + 2]),
                        x[i], x[i + 1], x[i + 2]));
    return y;
  }

}

double Spacelike_FSR::PhotonMeasure(const Vec4D_Vector &yhat, double s)
{
  if (yhat.empty()) return 1.;
  double sp;
  const Vec4D_Vector k0(QFramePhotons(yhat, s, sp));
  if (k0.size() != yhat.size()) return 0.;
  std::vector<double> x;
  for (const Vec4D &y : yhat)
    for (int mu(1); mu < 4; ++mu) x.push_back(y[mu]);
  const size_t N(x.size());
  // columns in units of each photon's yhat^0, rows in units of its k_Q^0
  std::vector<std::vector<double>> J(N, std::vector<double>(N));
  for (size_t j(0); j < N; ++j) {
    const double h(1e-6 * yhat[j / 3][0]);
    std::vector<double> xp(x), xm(x);
    xp[j] += h;
    xm[j] -= h;
    double s1;
    const Vec4D_Vector kp(QFramePhotons(Null(xp), s, s1));
    const Vec4D_Vector km(QFramePhotons(Null(xm), s, s1));
    if (kp.size() != yhat.size() || km.size() != yhat.size()) return 0.;
    for (size_t i(0); i < N; ++i)
      J[i][j] = (kp[i / 3][1 + i % 3] - km[i / 3][1 + i % 3]) / (2. * h)
                * yhat[j / 3][0] / k0[i / 3][0];
  }
  return std::abs(Determinant(J));
}

bool Spacelike_FSR::RecoilPair(const Vec4D &pout, const Vec4D_Vector &hadrons,
                               const Vec4D &Qnew, Vec4D &poutnew,
                               Vec4D_Vector &hadronsnew)
{
  Vec4D X;
  for (const Vec4D &h : hadrons) X += h;
  const double m2(std::max(0., pout.Abs2())), M2(std::max(0., X.Abs2()));
  const double sn(Qnew.Abs2());
  if (!(sn > 0.) || !(std::sqrt(sn) > std::sqrt(m2) + std::sqrt(M2)))
    return false;
  const Poincare oldQ(pout + X), newQ(Qnew);
  Vec4D es(pout);
  oldQ.Boost(es);
  const Vec3D n(Vec3D(es) / es.PSpat());
  const double rs(std::sqrt(sn)), E1((sn + m2 - M2) / (2. * rs));
  const double k(std::sqrt(std::max(0., Kallen(sn, m2, M2))) / (2. * rs));
  poutnew = Vec4D(E1, k * n);
  Vec4D Xn(rs - E1, -k * n);
  newQ.BoostBack(poutnew);
  newQ.BoostBack(Xn);
  hadronsnew.clear();
  if (hadrons.size() == 1) {
    hadronsnew.push_back(Xn);
    return true;
  }
  if (!(M2 > 1e-12 * sn)) return false;
  const Poincare oldX(X), newX(Xn);
  for (Vec4D h : hadrons) {
    oldX.Boost(h);
    newX.BoostBack(h);
    hadronsnew.push_back(h);
  }
  return true;
}

int Spacelike_FSR::NPhotons(double nbar) const
{
  // Poisson; zero photons is allowed, unlike the ISR set
  int N(0);
  double sum(std::log(m_ran()));
  while (sum > -nbar) {
    ++N;
    sum += std::log(m_ran());
  }
  return N;
}

bool Spacelike_FSR::Map(const Vec4D &pout, const Vec4D_Vector &hadrons,
                        const Vec4D_Vector &yhat, Vec4D_Vector &photons,
                        Vec4D &poutnew, Vec4D_Vector &hadronsnew,
                        double &sprime)
{
  Vec4D X;
  for (const Vec4D &h : hadrons) X += h;
  const Vec4D Q(pout + X);
  const double s(Q.Abs2()), m2(std::max(0., pout.Abs2()));
  const double M2(std::max(0., X.Abs2()));
  const Poincare toQ(Q);
  Vec4D es(pout);
  toQ.Boost(es);
  const Poincare axis(Vec4D(0., 0., 0., 1.), es);
  double opd;
  const Vec4D_Vector kF(ScalePhotons(yhat, s, sprime, opd));
  if (!yhat.empty() && kF.empty()) return false;
  const double rsp(std::sqrt(sprime));
  if (!(rsp > std::sqrt(m2) + std::sqrt(M2))) return false;
  // the pair at rest in F', e' along +z, then pair plus photons onto Q
  const double E1((sprime + m2 - M2) / (2. * rsp));
  const double kk(std::sqrt(std::max(0., Kallen(sprime, m2, M2))) / (2. * rsp));
  Vec4D T(rsp, 0., 0., 0.);
  for (const Vec4D &k : kF) T += k;
  const Poincare fromF(T);
  auto toLab = [&](Vec4D v) {
    fromF.Boost(v);
    axis.Rotate(v);
    toQ.BoostBack(v);
    return v;
  };
  poutnew = toLab(Vec4D(E1, 0., 0., kk));
  const Vec4D Xnew(toLab(Vec4D(rsp - E1, 0., 0., -kk)));
  photons.clear();
  for (const Vec4D &k : kF) photons.push_back(toLab(k));
  hadronsnew.clear();
  if (hadrons.size() == 1) {
    hadronsnew.push_back(Xnew);
    return true;
  }
  if (!(M2 > 1e-12 * s)) return false;
  const Poincare oldX(X), newX(Xnew);
  for (Vec4D h : hadrons) {
    oldX.Boost(h);
    newX.BoostBack(h);
    hadronsnew.push_back(h);
  }
  return true;
}

Spacelike_FSR_Result Spacelike_FSR::Generate(const Vec4D &p, const Vec4D &pout,
                                             const Vec4D_Vector &hadrons) const
{
  Spacelike_FSR_Result res;
  Vec4D X;
  for (const Vec4D &h : hadrons) X += h;
  const Vec4D Q(pout + X);
  const double s(Q.Abs2()), m2(std::max(0., pout.Abs2()));
  const double M2(std::max(0., X.Abs2()));
  const Poincare toQ(Q);
  Vec4D es(pout);
  toQ.Boost(es);
  const double omb(OneMinusBeta(es)), beta(1. - omb);
  const double N(std::log((1. + beta) / omb) / beta);
  const double gF(m_alpha / (2. * M_PI) * N * (1. + beta * beta));
  const double nbar(gF * std::log(1. / m_eps));
  if (!std::isfinite(nbar) || nbar < 0. || nbar > 50.) {
    static int nprint(0);
    if (nprint++ < 5)
      msg_Error() << METHOD << "(): nbar = " << nbar << " (gamma_F " << gF
                  << ", eps " << m_eps << ", e' " << pout << ", Q " << Q << ")\n";
    return res;
  }
  const int n(NPhotons(nbar));

  Vec4D_Vector yhat;
  std::vector<double> rho;
  for (int i(0); i < n; ++i) {
    const double a(std::pow(m_eps, m_ran()));
    const double del(omb * std::pow((1. + beta) / omb, m_ran()));
    const double c(std::max(-1., std::min(1., (1. - del) / beta)));
    const double st(std::sqrt(std::max(0., 1. - c * c)));
    const double phi(2. * M_PI * m_ran());
    yhat.push_back(Vec4D(a, a * st * std::cos(phi), a * st * std::sin(phi),
                         a * c));
    rho.push_back(1. / (2. * M_PI * N * del));
  }
  double sprime;
  if (!Map(pout, hadrons, yhat, res.photons, res.pout, res.hadrons, sprime))
    return res;
  res.yhat = yhat;
  res.sprime = sprime;
  res.jacobian = PhotonMeasure(yhat, s)
                 * PairPhaseSpace(sprime, m2, M2) / PairPhaseSpace(s, m2, M2);
  // the photon energies in the Q frame
  for (size_t i(0); i < res.photons.size(); ++i) {
    Vec4D kQ(res.photons[i]);
    toQ.Boost(kQ);
    res.crudedens.push_back(gF * rho[i] / (kQ[0] * kQ[0]));
  }
  res.eikonalratio = Spacelike_ISR::EikonalRatio(res.photons, res.crudedens, p,
                                                 res.pout, m_alpha,
                                                 Spacelike_ISR::set::fsr);
  res.crude = std::exp(nbar);
  res.weight = res.crude * res.jacobian * res.eikonalratio;
  res.ok = true;
  return res;
}
