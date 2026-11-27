#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Phys/KF_Table.H"
#include "YFS/Main/Dipole.H"

#include <cmath>

using namespace ATOOLS;
using Catch::Approx;

/*
  The soft eikonal S(k) of a dipole against the real form factor: integrated over
  the photon's direction at fixed energy E, E^2 S(k) gives the coefficient of the
  soft log of 2 alpha B~ (YFS_Form_Factor::BVR_full),
    int dOmega E^2 S(E, n) = d(2 alpha B~)/d ln K = 2 (alpha/pi) (p1.p2 A - 1),
  A(p1.p2) = ln((p1.p2 + l)/(m1 m2))/l, l = sqrt((p1.p2)^2 - m1^2 m2^2).
  This ties Dipole::Eikonal's normalisation and charge-flow sign to the form factor.
*/

namespace {

  const double alpha0(1./137.03599976);

  // particles are shared between the unit tests, so (re)register what is needed
  void EnsureParticle(kf_code kf, double mass, int icharge, const char *name,
                      const char *anti)
  {
    if (s_kftable.find(kf) == s_kftable.end())
      AddParticle(kf, mass, .0, .0, icharge, 0, 1, 0, 1, 1, 0, name, anti, name, anti);
    Flavour(kf).SetMass(mass);
  }

  void Boot()
  {
    if (!ATOOLS::msg) ATOOLS::msg = new ATOOLS::Message();
    if (!ATOOLS::rpa) ATOOLS::rpa = new ATOOLS::Run_Parameter();
    Settings::InitializeMainSettings("");
    EnsureParticle(kf_e, 0.000511, -3, "e-", "e+");
    EnsureParticle(kf_mu, 0.105, -3, "mu-", "mu+");
  }

  Vec4D OnShell(double m, double px, double py, double pz)
  {
    return Vec4D(std::sqrt(m*m + px*px + py*py + pz*pz), px, py, pz);
  }

  double LogCoefficient(const Vec4D &p1, const Vec4D &p2, double m1, double m2)
  {
    const double pp(p1*p2), l(std::sqrt((pp - m1*m2)*(pp + m1*m2)));
    return 2.*alpha0/M_PI*(pp*std::log((pp + l)/(m1*m2))/l - 1.);
  }

  /*
    int dOmega E^2 S over the sphere, n = (sech eta cos phi, sech eta sin phi,
    tanh eta): dOmega = sech^2 eta d eta d phi, which spreads the collinear peaks.
  */
  double AngularIntegral(YFS::Dipole &d, const Vec4D &p1, const Vec4D &p2)
  {
    const int neta(6000), nphi(2000);
    const double etamax(15.), deta(2.*etamax/neta), dphi(2.*M_PI/nphi), E(1.);
    double sum(0.);
    for (int i = 0; i <= neta; ++i) {
      const double eta(-etamax + i*deta), ch(std::cosh(eta)), w(i == 0 || i == neta ? 0.5 : 1.);
      double ring(0.);
      for (int j = 0; j < nphi; ++j) {
        const double phi((j + 0.5)*dphi);
        const Vec4D k(E, E*std::cos(phi)/ch, E*std::sin(phi)/ch, E*std::tanh(eta));
        ring += E*E*d.Eikonal(k, p1, p2);
      }
      sum += w*ring*dphi*deta/(ch*ch);
    }
    return sum;
  }

}

TEST_CASE("Dipole eikonal: angular integral is the soft log of the real form factor",
          "[YFS][Dipole]") {
  Boot();
  const Flavour em(kf_e), ep(kf_e, true), mm(kf_mu);
  SECTION("e- e+ initial pair, rest frame") {
    const double m(0.000511*50.), E(1.);   // a heavy 'electron' keeps the peaks resolved
    Flavour(kf_e).SetMass(m);
    const Vec4D p1(OnShell(m, 0., 0., std::sqrt(E*E - m*m))), p2(OnShell(m, 0., 0., -std::sqrt(E*E - m*m)));
    YFS::Dipole d({em, ep}, {p1, p2}, {p1, p2}, YFS::dipoletype::initial, alpha0);
    CHECK(AngularIntegral(d, p1, p2) == Approx(LogCoefficient(p1, p2, m, m)).epsilon(1e-6));
    Flavour(kf_e).SetMass(0.000511);
  }
  SECTION("mu+ mu- final pair, boosted and not back to back") {
    const double m(0.105);
    Vec4D p1(OnShell(m, 0.2, 0.1, 0.6)), p2(OnShell(m, -0.3, 0.2, -0.1));
    Poincare L(Vec4D(3., 0.5, -1., 1.5));
    L.BoostBack(p1);
    L.BoostBack(p2);
    YFS::Dipole d({mm, mm.Bar()}, {p1, p2}, {p1, p2}, YFS::dipoletype::final, alpha0);
    CHECK(AngularIntegral(d, p1, p2) == Approx(LogCoefficient(p1, p2, m, m)).epsilon(1e-6));
  }
  SECTION("mu- in, mu- out (initial-final, same charge)") {
    const double m(0.105);
    const Vec4D p1(OnShell(m, 0., 0., 0.8)), p2(OnShell(m, 0.4, 0., 0.5));
    YFS::Dipole d({mm, mm}, {p1, p2}, {p1, p2}, YFS::dipoletype::ifi, alpha0);
    CHECK(AngularIntegral(d, p1, p2) == Approx(LogCoefficient(p1, p2, m, m)).epsilon(1e-6));
  }
}

TEST_CASE("Dipole eikonal: overloads agree, positive, massless limit", "[YFS][Dipole]") {
  Boot();
  const Flavour mm(kf_mu);
  const double m(0.105);
  const Vec4D p1(OnShell(m, 0., 0., 20.)), p2(OnShell(m, 0., 0., -20.));
  YFS::Dipole d({mm, mm.Bar()}, {p1, p2}, {p1, p2}, YFS::dipoletype::final, alpha0);
  for (const Vec4D &k : {Vec4D(1., 1., 0., 0.), Vec4D(1., 0.6, 0., 0.8), Vec4D(0.2, 0., 0.12, -0.16)}) {
    INFO("k = " << k);
    // the one-argument form uses the dipole's own (Born) momenta
    CHECK(d.Eikonal(k) == Approx(d.Eikonal(k, p1, p2)).epsilon(1e-14));
    CHECK(d.Eikonal(k, p1, p2) > 0.);
    // the massless form drops m^2/(p.k)^2 terms only
    CHECK(d.EikonalMassless(k, p1, p2) == Approx(d.Eikonal(k, p1, p2)).epsilon(3.*m*m/(p1[0]*p1[0])));
  }
}
