// The FSR set of the spacelike lepton dipole in electron-ion running
// (YFS/Main/Spacelike_FSR.H): the YFS3 photon scaling, its Jacobian against a
// numerical determinant, and the e' - X recoil map.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "YFS/Main/Spacelike_FSR.H"
#include "ATOOLS/Math/Poincare.H"

#include <cmath>
#include <random>
#include <vector>

using namespace ATOOLS;
using namespace YFS;
using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {

  const double me(0.000511), alpha(1. / 137.035999);

  Vec4D Null(double E, double th, double ph)
  {
    return Vec4D(E, E * std::sin(th) * std::cos(ph),
                 E * std::sin(th) * std::sin(ph), E * std::cos(th));
  }

  // determinant by Gaussian elimination with partial pivoting
  double Det(std::vector<std::vector<double>> a)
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
        for (size_t k(c); k < n; ++k) a[r][k] -= f * a[c][k];
      }
    }
    return det;
  }

  // the photons as 3-vectors, energies from |k|
  Vec4D_Vector FromSpatial(const std::vector<double> &x)
  {
    Vec4D_Vector y;
    for (size_t i(0); i + 2 < x.size(); i += 3) {
      const double E(std::sqrt(x[i] * x[i] + x[i + 1] * x[i + 1]
                               + x[i + 2] * x[i + 2]));
      y.push_back(Vec4D(E, x[i], x[i + 1], x[i + 2]));
    }
    return y;
  }

  // a DIS-like final state: e' and X, X either one quark or two partons
  void FinalState(bool twopartons, Vec4D &pout, Vec4D_Vector &hadrons)
  {
    pout = Vec4D(20., 0., 0., 0.);
    pout[1] = 6.;
    pout[3] = -std::sqrt(20. * 20. - 36. - me * me);
    const Vec4D a(Null(40., 2.5, 3.0));
    if (!twopartons) { hadrons = {a}; return; }
    hadrons = {Null(25., 2.4, 2.9), Null(15., 2.7, 3.3)};
  }

}

TEST_CASE("Spacelike FSR: the scaling closes on Q^2", "[YFS][Spacelike_FSR]") {
  const double s(1000.);
  const Vec4D_Vector y{Null(0.2, 0.3, 0.1), Null(0.05, 2.0, 1.0),
                       Null(0.4, 1.0, 4.0)};
  double sp, opd;
  const Vec4D_Vector k(Spacelike_FSR::ScalePhotons(y, s, sp, opd));
  REQUIRE(k.size() == 3);
  Vec4D T(std::sqrt(sp), 0., 0., 0.);
  for (const Vec4D &ki : k) T += ki;
  CHECK_THAT(T.Abs2(), WithinRel(s, 1e-12));
  // one photon: its Q-frame energy fraction is yhat^0
  double sp1, opd1;
  const Vec4D_Vector k1(Spacelike_FSR::ScalePhotons({Null(0.3, 1.2, 0.)}, s,
                                                    sp1, opd1));
  const Vec4D T1(Vec4D(std::sqrt(sp1), 0., 0., 0.) + k1[0]);
  CHECK_THAT((k1[0] * T1) / std::sqrt(s), WithinRel(0.3 * std::sqrt(s) / 2., 1e-12));
}

TEST_CASE("Spacelike FSR: 1 + D against a numerical determinant",
          "[YFS][Spacelike_FSR]") {
  // prod d3k/k^0 = det(dk/dyhat) prod (yhat^0/k^0) prod d3yhat/yhat^0, and
  // det(dk/dyhat) prod (yhat^0/k^0) = (1 + D) c^{2n}
  const double s(1000.);
  for (const std::vector<double> &x0 :
       {std::vector<double>{0.1, 0.05, 0.2, -0.1, 0.02, 0.05},
        std::vector<double>{0.3, 0.1, -0.2, 0.05, -0.15, 0.1, 0.01, 0.02, 0.03}}) {
    const Vec4D_Vector y0(FromSpatial(x0));
    double sp, opd;
    const Vec4D_Vector k0(Spacelike_FSR::ScalePhotons(y0, s, sp, opd));
    REQUIRE(k0.size() == y0.size());
    const size_t N(x0.size());
    std::vector<std::vector<double>> J(N, std::vector<double>(N));
    for (size_t j(0); j < N; ++j) {
      const double h(1e-6);
      std::vector<double> xp(x0), xm(x0);
      xp[j] += h;
      xm[j] -= h;
      double s1, d1;
      const Vec4D_Vector kp(Spacelike_FSR::ScalePhotons(FromSpatial(xp), s, s1, d1));
      const Vec4D_Vector km(Spacelike_FSR::ScalePhotons(FromSpatial(xm), s, s1, d1));
      for (size_t i(0); i < N; ++i)
        J[i][j] = (kp[i / 3][1 + i % 3] - km[i / 3][1 + i % 3]) / (2. * h);
    }
    double ratio(Det(J));
    const double c(k0[0][0] / y0[0][0]);
    for (size_t i(0); i < y0.size(); ++i) ratio *= y0[i][0] / (k0[i][0] * c * c);
    CHECK_THAT(ratio, WithinRel(opd, 1e-6));
  }
}

TEST_CASE("Spacelike FSR: generated events", "[YFS][Spacelike_FSR]") {
  std::mt19937_64 gen(777);
  std::uniform_real_distribution<double> uni(0., 1.);
  auto ran = [&]() { return std::max(1e-300, uni(gen)); };
  const Spacelike_FSR fsr(alpha, 1e-4, ran);
  const Vec4D p(27.6, 0., 0., std::sqrt(27.6 * 27.6 - me * me));
  for (bool two : {false, true}) {
    Vec4D pout;
    Vec4D_Vector had;
    FinalState(two, pout, had);
    Vec4D X;
    for (const Vec4D &h : had) X += h;
    const Vec4D Q(pout + X);
    size_t nok(0), nphot(0), ncoll(0);
    for (int ev(0); ev < 2000; ++ev) {
      const Spacelike_FSR_Result r(fsr.Generate(p, pout, had));
      if (!r.ok) continue;
      ++nok;
      Vec4D sum(r.pout);
      for (const Vec4D &h : r.hadrons) sum += h;
      Vec4D Xn;
      for (const Vec4D &h : r.hadrons) Xn += h;
      for (const Vec4D &k : r.photons) {
        CHECK_THAT(k.Abs2(), WithinAbs(0., 1e-9 * k[0] * k[0]));
        sum += k;
        ++nphot;
        const double cth(Vec3D(k) * Vec3D(r.pout) / (k.PSpat() * r.pout.PSpat()));
        if (cth > std::cos(0.05)) ++ncoll;
      }
      for (int mu(0); mu < 4; ++mu)
        CHECK_THAT(sum[mu], WithinAbs(Q[mu], 1e-9 * Q[0]));
      CHECK_THAT(r.pout.Abs2(), WithinAbs(me * me, 1e-8 * r.pout[0] * r.pout[0]));
      CHECK_THAT(Xn.Abs2(), WithinAbs(X.Abs2(), 1e-8 * X[0] * X[0]));
      for (size_t j(0); j < had.size(); ++j)
        CHECK_THAT(r.hadrons[j].Abs2(), WithinAbs(had[j].Abs2(), 1e-8 * X[0] * X[0]));
      CHECK(std::isfinite(r.weight));
      CHECK(r.weight > 0.);
      if (r.photons.empty()) {
        // no photon: e' and X are unchanged
        for (int mu(0); mu < 4; ++mu)
          CHECK_THAT(r.pout[mu], WithinAbs(pout[mu], 1e-9 * Q[0]));
      }
    }
    CHECK(nok > 1900);
    CHECK(nphot > 0);
    // the crude sends photons along the outgoing electron
    CHECK(ncoll > nphot / 2);
  }
}

TEST_CASE("Spacelike FSR: the Q-frame photon measure", "[YFS][Spacelike_FSR]") {
  const double s(1000.);
  // one photon: its Q-frame energy is yhat^0 sqrt(s)/2 along its own
  // direction, so the measure is exactly 1
  for (double a : {0.01, 0.3, 0.9, 0.999}) {
    const Vec4D_Vector y{Null(a, 1.1, 0.4)};
    double sp;
    const Vec4D_Vector kQ(Spacelike_FSR::QFramePhotons(y, s, sp));
    REQUIRE(kQ.size() == 1);
    CHECK_THAT(kQ[0][0], WithinRel(a * std::sqrt(s) / 2., 1e-12));
    CHECK_THAT(Spacelike_FSR::PhotonMeasure(y, s), WithinRel(1., 1e-6));
  }
  // two photons: finite, positive and independent of the photon order
  for (double a : {0.1, 0.45}) {
    const Vec4D_Vector y{Null(a, 0.3, 0.1), Null(0.5 * a, 2.0, 2.5)};
    const Vec4D_Vector yswap{y[1], y[0]};
    const double m(Spacelike_FSR::PhotonMeasure(y, s));
    CHECK(std::isfinite(m));
    CHECK(m > 0.);
    CHECK_THAT(Spacelike_FSR::PhotonMeasure(yswap, s), WithinRel(m, 1e-6));
  }
}

TEST_CASE("Spacelike FSR: the on-shell pair recoil", "[YFS][Spacelike_FSR]") {
  for (bool two : {false, true}) {
    Vec4D pout;
    Vec4D_Vector had;
    FinalState(two, pout, had);
    Vec4D X;
    for (const Vec4D &h : had) X += h;
    const Vec4D Q(pout + X);
    // the same total: nothing moves
    Vec4D pn;
    Vec4D_Vector hn;
    REQUIRE(Spacelike_FSR::RecoilPair(pout, had, Q, pn, hn));
    for (int mu(0); mu < 4; ++mu)
      CHECK_THAT(pn[mu], WithinAbs(pout[mu], 1e-9 * Q[0]));
    // a total with a little more energy along +z (unresolved ISR)
    const Vec4D Qn(Q + Vec4D(1e-3, 0., 0., 1e-3));
    REQUIRE(Spacelike_FSR::RecoilPair(pout, had, Qn, pn, hn));
    Vec4D sum(pn);
    for (const Vec4D &h : hn) sum += h;
    for (int mu(0); mu < 4; ++mu)
      CHECK_THAT(sum[mu], WithinAbs(Qn[mu], 1e-9 * Q[0]));
    CHECK_THAT(pn.Abs2(), WithinAbs(me * me, 1e-8 * pn[0] * pn[0]));
    for (size_t j(0); j < had.size(); ++j)
      CHECK_THAT(hn[j].Abs2(), WithinAbs(had[j].Abs2(), 1e-8 * Q[0] * Q[0]));
    // and the electron moves by O(1e-3)
    CHECK(std::abs(pn[0] - pout[0]) < 1e-2);
  }
}
