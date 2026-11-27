#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Settings.H"
#include "MODEL/Main/Model_Base.H"
#include "YFS/Main/YFS_Form_Factor.H"

#include <cmath>
#include <memory>
#include <vector>

using ATOOLS::Vec4D;
using Catch::Approx;

namespace {

  const double alpha0 = 1./137.03599976;

  // YFS_Base reads alpha_QED from the model; nothing else of it is needed
  class Alpha_Only_Model : public MODEL::Model_Base {
  public:
    Alpha_Only_Model() : Model_Base(true) { (*p_constants)["alpha_QED"] = alpha0; }
    void InitVertices() override {}
    void ParticleInit() override {}
    bool ModelInit() override { return true; }
  };

  YFS::YFS_Form_Factor &FormFactor()
  {
    static std::unique_ptr<YFS::YFS_Form_Factor> ff;
    if (!ff) {
      if (!ATOOLS::msg) ATOOLS::msg = new ATOOLS::Message();
      if (!ATOOLS::rpa) ATOOLS::rpa = new ATOOLS::Run_Parameter();
      ATOOLS::Settings::InitializeMainSettings("");
      if (!MODEL::s_model) MODEL::s_model = new Alpha_Only_Model();
      ff.reset(new YFS::YFS_Form_Factor());
    }
    return *ff;
  }

  Vec4D OnShell(double m, double px, double py, double pz)
  {
    return Vec4D(std::sqrt(m*m + px*px + py*py + pz*pz), px, py, pz);
  }

  struct Pair {
    const char *name;
    Vec4D p1, p2;
    double m1, m2;
  };

  // back to back in the pair's rest frame, then boosted along a common vector
  Pair MakePair(const char *name, double sqrts, double m1, double m2,
                const Vec4D &boost = Vec4D(1., 0., 0., 0.))
  {
    const double lam(std::sqrt((sqrts*sqrts - (m1 + m2)*(m1 + m2))
                               *(sqrts*sqrts - (m1 - m2)*(m1 - m2))));
    const double p(lam/(2.*sqrts));
    Vec4D p1(OnShell(m1, 0.3*p, 0., std::sqrt(0.91)*p));
    Vec4D p2(OnShell(m2, -0.3*p, 0., -std::sqrt(0.91)*p));
    ATOOLS::Poincare L(boost);
    L.BoostBack(p1);
    L.BoostBack(p2);
    return Pair{name, p1, p2, m1, m2};
  }

  std::vector<Pair> Pairs()
  {
    return {
      MakePair("e+e- at the Z pole", 91.1876, 0.000510999, 0.000510999),
      MakePair("mu+mu- at 10.58 GeV, boosted", 10.58, 0.105658, 0.105658,
               Vec4D(12., 1., 2., 5.)),
      MakePair("pi+pi- at 1 GeV", 1., 0.13957, 0.13957),
      MakePair("e mu, unequal masses, boosted", 30., 0.000510999, 0.105658,
               Vec4D(40., -3., 0., 20.)),
    };
  }

  double Real(const Pair &x, double kmax, double lambda)
  {
    return FormFactor().BVR_full(x.p1*x.p2, x.p1[0], x.p2[0], x.m1, x.m2,
                                 kmax, lambda, 0);
  }

  // explicit masses: p.Mass() of a 45 GeV electron has lost six digits
  double Virtual(const Pair &x, double lambda)
  {
    return FormFactor().BVV_full_impl(x.p1, x.p2, x.m1, x.m2, lambda, 0);
  }

}

TEST_CASE("YFS form factor: real + virtual does not depend on the photon mass",
          "[YFS][FormFactor]") {
  for (const Pair &x : Pairs()) {
    INFO(x.name);
    const double kmax(0.01*(x.p1[0] + x.p2[0]));
    const double ref(Real(x, kmax, 1e-10) + Virtual(x, 1e-10));
    for (double lambda : {1e-20, 1e-15, 1e-6, 1e-4}) {
      INFO("lambda = " << lambda);
      const double r(Real(x, kmax, lambda)), v(Virtual(x, lambda));
      // each piece does depend on it
      CHECK(std::abs(r - Real(x, kmax, 1e-10)) > 1e-3);
      CHECK(r + v == Approx(ref).margin(1e-11));
    }
  }
}

TEST_CASE("YFS form factor: Kmax enters through the soft log only",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  for (const Pair &x : Pairs()) {
    INFO(x.name);
    const double p1p2(x.p1*x.p2);
    const double coef(alpha0/M_PI*(p1p2*ff.A(p1p2, x.m1, x.m2) - 1.));
    const double E(x.p1[0] + x.p2[0]);
    const double k1(1e-4*E), k2(0.03*E);
    CHECK(Real(x, k2, 1e-10) - Real(x, k1, 1e-10)
          == Approx(coef*std::log(k2*k2/(k1*k1))).epsilon(1e-12));
  }
}

TEST_CASE("YFS form factor: A is symmetric and agrees between its overloads",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  for (const Pair &x : Pairs()) {
    INFO(x.name);
    const double p1p2(x.p1*x.p2);
    CHECK(ff.A(p1p2, x.m1, x.m2) == Approx(ff.A(p1p2, x.m2, x.m1)).epsilon(1e-14));
    // the four-vector form takes the masses from p.Mass(): agree to its digits
    CHECK(ff.A(x.p1, x.p2) == Approx(ff.A(p1p2, x.m1, x.m2)).epsilon(1e-5));
  }
  // at threshold, p1.p2 = m1 m2, A is defined as 0
  CHECK(ff.A(0.105658*0.000510999, 0.105658, 0.000510999) == 0.);
}

TEST_CASE("YFS form factor: light back-to-back pair gives the standard YFS result",
          "[YFS][FormFactor]") {
  const double sqrts(91.1876), me(0.000510999);
  const Pair x(MakePair("e+e- at the Z pole", sqrts, me, me));
  const double L(std::log(sqrts*sqrts/(me*me)));
  const double gamma(2.*alpha0/M_PI*(L - 1.));
  for (double eps : {1e-4, 1e-3, 1e-2}) {
    INFO("eps = " << eps);
    const double kmax(0.5*eps*sqrts);
    const double yfs(gamma*std::log(eps) + 0.25*gamma
                     + alpha0/M_PI*(M_PI*M_PI/3. - 0.5));
    CHECK(Real(x, kmax, 1e-10) + Virtual(x, 1e-10) == Approx(yfs).margin(1e-8));
  }
}

/*
  The virtual B of one line, p1 in -> p2 out (YFS_Form_Factor::BVirtTExact). The
  references are the finite part, B/(alpha/pi) - (p1.p2 A - 1) ln(lambda^2/(m1 m2)),
  from the defining integral evaluated numerically to 1e-18 (Mathematica,
  Feynman-parameter form with lambda -> 0). t > 0 is a crossed pair (mu in, e out).
*/
namespace {

  const double m_e(0.00051099895), m_mu(0.1056583755), m_pi(0.13957039);

  struct TPoint {
    double m1, m2, t, finite;
  };

  std::vector<TPoint> TPoints()
  {
    return {
      {m_e,  m_mu, -1e-3,    1.81052267629306035697},
      {m_mu, m_mu, -1e-3,   -0.00778980744811012023},
      {m_mu, m_mu, -1.,     -7.37052049049352483390},
      {m_e,  m_e,  -1e-6,   -0.56947161779398563039},
      {m_mu, m_e,  -1e-2,   -0.72760587716465909115},
      {m_pi, m_mu, -0.3,    -2.82657611237721671883},
      {m_e,  m_mu,  2.56e-4, 2.26024529821981945453},
      {m_e,  m_mu,  5e-3,    4.33543874017557131990},
      {m_mu, m_e,   1.05e-2, 7.53719526225855986453},
      {m_e,  m_mu,  0.,      2.16592408977073059656},
    };
  }

  // p1 along z, p2 = p1 - q: a physical in -> out pair with (p1 - p2)^2 = t < 0
  std::pair<Vec4D, Vec4D> InOut(double m1, double m2, double E1, double t)
  {
    const Vec4D p1(OnShell(m1, 0., 0., std::sqrt(E1*E1 - m1*m1)));
    // E2 = E1 and the angle from t = m1^2 + m2^2 - 2 (E1 E2 - P1 P2 cos); with equal
    // energies every t from about -(m1^2 - m2^2)^2/(4 E^2) down is reachable
    const double E2(E1), P1(std::sqrt(E1*E1 - m1*m1)), P2(std::sqrt(E2*E2 - m2*m2));
    const double c((m1*m1 + m2*m2 - t - 2.*E1*E2)/(-2.*P1*P2));
    REQUIRE(std::abs(c) <= 1.);
    const Vec4D p2(E2, P2*std::sqrt(1. - c*c), 0., P2*c);
    return {p1, p2};
  }

}

TEST_CASE("YFS t-channel B: closed form equals the defining integral",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  for (const TPoint &x : TPoints()) {
    INFO("m1 = " << x.m1 << ", m2 = " << x.m2 << ", t = " << x.t);
    CHECK(ff.BVirtTExactFinite(x.t, x.m1, x.m2) == Approx(x.finite).margin(1e-12));
    // symmetric in the legs, including the crossed region t > 0
    CHECK(ff.BVirtTExactFinite(x.t, x.m2, x.m1) == Approx(x.finite).margin(1e-12));
  }
}

TEST_CASE("YFS t-channel B: vanishes at t -> 0 for equal masses, smooth at t = 0",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  // p1 = p2 makes the current vanish: B = O(t)
  for (double m : {m_e, m_mu}) {
    INFO("m = " << m);
    CHECK(std::abs(ff.BVirtTExactFinite(-1e-8*m*m, m, m)) < 1e-6);
  }
  // unequal masses: the bubble term is 0/0 at t = 0 and is taken as its limit
  const double f0(ff.BVirtTExactFinite(0., m_e, m_mu));
  CHECK(std::isfinite(f0));
  for (double t : {-1e-12, 1e-12}) {
    INFO("t = " << t);
    CHECK(ff.BVirtTExactFinite(t, m_e, m_mu) == Approx(f0).margin(1e-9));
  }
}

TEST_CASE("YFS t-channel B: real + virtual does not depend on the photon mass",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  struct Line { const char *name; double m1, m2, E1, t; };
  for (const Line &l : {Line{"e -> e", m_e, m_e, 5., -0.1},
                        Line{"mu -> mu, |t| < m^2", m_mu, m_mu, 5., -1e-3},
                        Line{"e -> mu, crossed", m_e, m_mu, 5., -0.5},
                        Line{"pi -> pi", m_pi, m_pi, 2., -0.2}}) {
    INFO(l.name);
    const auto p(InOut(l.m1, l.m2, l.E1, l.t));
    const double p1p2(p.first*p.second), kmax(0.05*l.E1);
    const double coef(p1p2*ff.A(p1p2, l.m1, l.m2) - 1.);
    const double fin(ff.BVirtTExactFinite((p.first - p.second).Abs2(), l.m1, l.m2));
    auto total = [&](double lambda) {
      return ff.BVR_full(p1p2, p.first[0], p.second[0], l.m1, l.m2, kmax, lambda, 0)
        + alpha0/M_PI*(coef*std::log(lambda*lambda/(l.m1*l.m2)) + fin);
    };
    const double ref(total(1e-10));
    for (double lambda : {1e-15, 1e-6, 1e-4}) {
      INFO("lambda = " << lambda);
      CHECK(total(lambda) == Approx(ref).margin(1e-11));
    }
  }
}

TEST_CASE("YFS t-channel B: KKMC's TBvirt is its light-leg limit",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  // e -> mu line: TBvirt drops O(m_e^2/|t|) terms (times logs) only
  for (double t : {-1., -0.1, -1e-2}) {
    INFO("t = " << t);
    const auto p(InOut(m_e, m_mu, 5., t));
    const double diff((ff.BVirtTExact(p.first, p.second, m_e, m_mu)
                       - ff.BVirtT(p.first, p.second, 0., true))/(alpha0/M_PI));
    CHECK(std::abs(diff) < 50.*m_e*m_e/std::abs(t));
  }
  // mu -> mu with |t| < m_mu^2: not a light-leg configuration, they differ at O(1)
  const auto p(InOut(m_mu, m_mu, 5., -1e-3));
  CHECK(std::abs(ff.BVirtTExact(p.first, p.second, m_mu, m_mu)
                 - ff.BVirtT(p.first, p.second, 0., true)) > 0.1*alpha0/M_PI);
}

TEST_CASE("YFS s-channel B and real B~ equal their defining integrals",
          "[YFS][FormFactor]") {
  YFS::YFS_Form_Factor &ff(FormFactor());
  const double alpi(alpha0/M_PI);
  // references in alpha/pi units, from the integrals evaluated numerically
  // (Mathematica): the real one in three dimensions with the photon mass, the
  // virtual one in Feynman parameters; good to ~1e-11 relative
  SECTION("virtual, annihilating pair in its rest frame, lambda = 1e-9") {
    struct S { double sqrts, m, ref; };
    for (const S &x : {S{10., 0.10566, -330.581183320},
                       S{91.1876, 0.000511, -884.233959415}}) {
      INFO("sqrt(s) = " << x.sqrts << ", m = " << x.m);
      const double E(0.5*x.sqrts), P(std::sqrt(E*E - x.m*x.m));
      const Vec4D p1(E, 0., 0., P), p2(E, 0., 0., -P);
      CHECK(ff.BVV_full_impl(p1, p2, x.m, x.m, 1e-9, 0)/alpi
            == Approx(x.ref).epsilon(1e-10));
    }
  }
  SECTION("real, lambda = 1e-6") {
    // pair rest frame, sqrt(s) = 10, muons, K = 0.5
    const double E(5.), m(0.10566), P(std::sqrt(E*E - m*m));
    CHECK(ff.BVR_full(E*E + P*P, E, E, m, m, 0.5, 1e-6, 0)/alpi
          == Approx(188.220787026).epsilon(1e-10));
    // a lab frame, not collinear, E1 != E2 (the general A4)
    const double E1(3.), E2(1.2), m1(0.10566), m2(0.5), c12(0.3);
    const double p1p2(E1*E2 - std::sqrt(E1*E1 - m1*m1)*std::sqrt(E2*E2 - m2*m2)*c12);
    CHECK(ff.BVR_full(p1p2, E1, E2, m1, m2, 0.2, 1e-6, 0)/alpi
          == Approx(78.2333418286).epsilon(1e-10));
  }
}
