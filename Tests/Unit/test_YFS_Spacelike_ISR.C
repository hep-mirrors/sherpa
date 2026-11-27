// The ISR set of the spacelike lepton dipole in electron-ion running
// (YFS/Main/Spacelike_ISR.H): the reduced Born electron, the dg/dv Jacobian,
// the photon scale lambda and the momentum map.
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "YFS/Main/Spacelike_ISR.H"
#include "ATOOLS/Math/Poincare.H"

#include <cmath>
#include <random>

using namespace ATOOLS;
using namespace YFS;
using Catch::Matchers::WithinRel;
using Catch::Matchers::WithinAbs;

namespace {

  const double me(0.000511), Ee(27.6), Ep(820.), xp(0.1);
  const double alpha(1. / 137.035999);

  Vec4D Electron() { return Vec4D(Ee, 0., 0., std::sqrt(Ee * Ee - me * me)); }
  Vec4D Parton()   { return Vec4D(xp * Ep, 0., 0., -xp * Ep); }

  // the Born e(ptin) q(pq) -> e(ptout) q(X), scattered by theta in the cms
  void Born(const Vec4D &ptin, const Vec4D &pq, double theta, double phi,
            Vec4D &ptout, Vec4D &X)
  {
    const Vec4D P(ptin + pq);
    const double s(P.Abs2()), E((s + me * me) / (2. * std::sqrt(s)));
    const double k(std::sqrt(E * E - me * me));
    Poincare boost(P);
    Vec4D a(ptin);
    boost.Boost(a);
    Poincare rot(Vec4D(0., 0., 0., 1.), a);
    ptout = Vec4D(E, k * std::sin(theta) * std::cos(phi),
                  k * std::sin(theta) * std::sin(phi), k * std::cos(theta));
    rot.Rotate(ptout);
    boost.BoostBack(ptout);
    X = P - ptout;
  }

  double Spdf() { return (Electron() + Parton()).Abs2(); }

}

TEST_CASE("Spacelike ISR: reduced incoming electron", "[YFS][Spacelike_ISR]") {
  const Vec4D p(Electron()), pq(Parton());
  for (double v : {1e-6, 1e-3, 0.1, 0.5, 0.9}) {
    const double sphat((1. - v) * Spdf());
    Vec4D ptin;
    REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, sphat, ptin));
    CHECK_THAT((ptin + pq).Abs2(), WithinRel(sphat, 1e-10));
    CHECK_THAT(ptin.Abs2(), WithinAbs(me * me, 1e-9 * ptin[0] * ptin[0]));
    // along the beam
    CHECK_THAT(ptin[1], WithinAbs(0., 1e-12));
    CHECK_THAT(ptin[2], WithinAbs(0., 1e-12));
    CHECK(ptin[3] > 0.);
  }
}

TEST_CASE("Spacelike ISR: |dg/dv| against a finite difference",
          "[YFS][Spacelike_ISR]") {
  const Vec4D p(Electron()), pq(Parton());
  const double spdf(Spdf());
  for (double v : {0.01, 0.2, 0.6}) {
    Vec4D ptin, ptout, X;
    REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, (1. - v) * spdf, ptin));
    Born(ptin, pq, 2.5, 0.3, ptout, X);
    const Vec4D q(ptin - ptout);
    auto g = [&](double vv) {
      Vec4D t;
      REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, (1. - vv) * spdf, t));
      return (t - q).Abs2();
    };
    const double h(1e-5 * v);
    const double fd(std::abs(g(v + h) - g(v - h)) / (2. * h));
    CHECK_THAT(Spacelike_ISR::DgDv(p, ptin, ptout, pq, spdf),
               WithinRel(fd, 1e-6));
  }
}

TEST_CASE("Spacelike ISR: lambda puts p' on shell", "[YFS][Spacelike_ISR]") {
  const Vec4D p(Electron()), pq(Parton());
  const double v(0.3);
  Vec4D ptin, ptout, X;
  REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, (1. - v) * Spdf(), ptin));
  Born(ptin, pq, 2.8, 1.1, ptout, X);
  const Vec4D q(ptin - ptout);
  // two photons, one near the beam and one wide
  const Vec4D khat(Vec4D(1., 0., 0.05, 0.99875) + Vec4D(0.5, 0.3, 0., 0.4));
  const double lambda(Spacelike_ISR::Lambda(p, q, khat));
  REQUIRE(lambda > 0.);
  const Vec4D K(lambda * khat), pout(p - q - K);
  CHECK_THAT(pout.Abs2(), WithinAbs(me * me, 1e-9 * pout[0] * pout[0]));
  // lambda |f'(lambda)| = 2 K.p', the photon Jacobian
  const double fprime(2. * lambda * khat.Abs2() - 2. * (khat * (p - q)));
  CHECK_THAT(lambda * std::abs(fprime), WithinRel(2. * (K * pout), 1e-9));
}

TEST_CASE("Spacelike ISR: one photon collinear to the beam",
          "[YFS][Spacelike_ISR]") {
  // |dg/dv| / (2 K.p') = 1/v up to m^2 terms when K is along p
  const Vec4D p(Electron()), pq(Parton());
  for (double v : {0.05, 0.3, 0.7}) {
    Vec4D ptin, ptout, X;
    REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, (1. - v) * Spdf(), ptin));
    Born(ptin, pq, 2.0, 0.0, ptout, X);
    const Vec4D q(ptin - ptout);
    const double lambda(Spacelike_ISR::Lambda(p, q, Vec4D(1., 0., 0., 1.)));
    REQUIRE(lambda > 0.);
    const Vec4D K(lambda * Vec4D(1., 0., 0., 1.)), pout(p - q - K);
    CHECK_THAT(K[0], WithinRel(v * p[0], 1e-6));
    const double jac(Spacelike_ISR::DgDv(p, ptin, ptout, pq, Spdf())
                     / (2. * (K * pout)));
    CHECK_THAT(jac * v, WithinRel(1., 1e-6));
  }
}

TEST_CASE("Spacelike ISR: generated events", "[YFS][Spacelike_ISR]") {
  std::mt19937_64 gen(12345);
  std::uniform_real_distribution<double> uni(0., 1.);
  auto ran = [&]() { return std::max(1e-300, uni(gen)); };
  const double eps(1e-4);
  const Spacelike_ISR isr(alpha, eps, 1e-8, ran);
  const Vec4D p(Electron()), pq(Parton());
  const double spdf(Spdf());
  size_t nphot(0), ncoll(0), nok(0);
  for (int ev(0); ev < 2000; ++ev) {
    const double v(eps * std::pow(0.9 / eps, uni(gen)));
    Vec4D ptin, ptout, X;
    REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, (1. - v) * spdf, ptin));
    Born(ptin, pq, 0.2 + 2.8 * uni(gen), 2. * M_PI * uni(gen), ptout, X);
    const Spacelike_ISR_Result r(isr.Generate(p, pq, ptin, ptout, v, spdf));
    if (!r.ok) continue;
    ++nok;
    Vec4D K;
    for (const Vec4D &k : r.photons) {
      CHECK_THAT(k.Abs2(), WithinAbs(0., 1e-9 * k[0] * k[0]));
      CHECK(k[0] > 0.);
      K += k;
      ++nphot;
      const double cth(Vec3D(k) * Vec3D(p) / (k.PSpat() * p.PSpat()));
      if (cth > std::cos(0.1)) ++ncoll;
    }
    // p + p_q = p' + X + K, with X the Born's hadronic system
    const Vec4D miss(p + pq - r.pout - X - K);
    for (int mu(0); mu < 4; ++mu)
      CHECK_THAT(miss[mu], WithinAbs(0., 1e-9 * Ee));
    CHECK_THAT(r.pout.Abs2(), WithinAbs(me * me, 1e-8 * r.pout[0] * r.pout[0]));
    CHECK(std::isfinite(r.weight));
    CHECK(r.weight > 0.);
    // the hardest photon carries the energy fraction v in the pair frame
    // only up to lambda; lambda itself is O(1)
    CHECK(r.lambda > 0.);
  }
  CHECK(nok > 1900);
  // the crude sends photons along the incoming electron
  CHECK(ncoll > nphot / 2);
}

TEST_CASE("Spacelike ISR: the soft-region frame shift", "[YFS][Spacelike_ISR]") {
  const Vec4D p(Electron()), pq(Parton());
  const double v(0.3);
  Vec4D ptin, ptout, X;
  REQUIRE(Spacelike_ISR::ReducedIncoming(p, pq, (1. - v) * Spdf(), ptin));
  Born(ptin, pq, 2.6, 0.4, ptout, X);
  const Vec4D Phat(p + ptout), Q(ptout + X);
  // the same frame for both sets: no shift
  CHECK_THAT(Spacelike_ISR::SoftFrameShift(p, ptout, Q, Q, alpha),
             WithinAbs(0., 1e-14));
  // converged on the default grid
  const double d0(Spacelike_ISR::SoftFrameShift(p, ptout, Phat, Q, alpha));
  const double d1(Spacelike_ISR::SoftFrameShift(p, ptout, Phat, Q, alpha, 256, 128));
  CHECK(std::isfinite(d0));
  CHECK(std::abs(d0) > 0.);
  CHECK_THAT(d0, WithinRel(d1, 1e-6));
}

namespace {
  // the textbook -J^2, which cancels inside the dead cone
  double NaiveEikonal(const Vec4D &k, const Vec4D &a, const Vec4D &b)
  {
    const Vec4D J(a / (a * k) - b / (b * k));
    return -J.Abs2();
  }
}

TEST_CASE("Spacelike ISR: the eikonal away from the dead cone",
          "[YFS][Spacelike_ISR]") {
  // generic angles: the transverse form equals the textbook -J^2
  const Vec4D a(Electron());
  const Vec4D b(20., 6., 0., -std::sqrt(400. - 36. - me * me));
  for (double th : {0.05, 0.3, 1.2, 2.5, 3.1})
    for (double ph : {0.0, 1.0, 4.0}) {
      const Vec4D k(2., 2. * std::sin(th) * std::cos(ph),
                    2. * std::sin(th) * std::sin(ph), 2. * std::cos(th));
      CHECK_THAT(Spacelike_ISR::Eikonal(k, a, b),
                 WithinRel(NaiveEikonal(k, a, b), 1e-11));
      CHECK_THAT(Spacelike_ISR::PhotonDot(a, k), WithinRel(a * k, 1e-11));
    }
}

TEST_CASE("Spacelike ISR: the eikonal inside the dead cone",
          "[YFS][Spacelike_ISR]") {
  // a along +z, the photon at theta = u m/E in the x-z plane. Reference from
  // the angles: a.k = w (m^2/(E + A) + 2 A sin^2(theta/2)) and
  // a_perp = A sin(theta) (-cos(theta), 0, sin(theta)).
  const Vec4D a(Electron());
  const double E(a[0]), A(a.PSpat()), w(0.7);
  const Vec4D b(20., 6., 0., -std::sqrt(400. - 36. - me * me));
  for (double u : {1., 1e-1, 1e-2, 1e-3, 1e-4}) {
    const double th(u * me / E);
    const Vec3D n(std::sin(th), 0., std::cos(th));
    const Vec4D k(w, w * n);
    const double ak(w * (me * me / (E + A) + 2. * A * sqr(std::sin(0.5 * th))));
    const Vec3D aperp(A * std::sin(th) * Vec3D(-std::cos(th), 0., std::sin(th)));
    const Vec3D bperp(Vec3D(b) - (Vec3D(b) * n) * n);
    const double ref((aperp / ak - bperp / (b * k)).Sqr());
    // the floor is m^2 = a.Abs2() of the stored four-vector, good to
    // eps E^2/m^2 ~ 3e-7 for a 27.6 GeV electron; nothing amplifies it
    CHECK_THAT(Spacelike_ISR::PhotonDot(a, k), WithinRel(ak, 1e-6));
    CHECK_THAT(Spacelike_ISR::Eikonal(k, a, b), WithinRel(ref, 1e-6));
    // the textbook form loses (E/m)^2/u^2 more: kept as documentation
    if (u <= 1e-2)
      WARN("u = " << u << ": naive/ref - 1 = " << NaiveEikonal(k, a, b) / ref - 1.);
    // Lorentz invariant: the same in a boosted frame
    const Poincare boost(Vec4D(5., 1.5, -2., 1.));
    Vec4D ab(a), bb(b), kb(k);
    boost.Boost(ab);
    boost.Boost(bb);
    boost.Boost(kb);
    CHECK_THAT(Spacelike_ISR::Eikonal(kb, ab, bb), WithinRel(ref, 1e-5));
    CHECK_THAT(Spacelike_ISR::IsrFraction(kb, ab, bb),
               WithinRel(Spacelike_ISR::IsrFraction(k, a, b), 1e-6));
  }
}
