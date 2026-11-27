#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "YFS/Main/Dyson_VP.H"

#include <cmath>

using Catch::Approx;

/*
  The exact two-loop lepton loop of YFS: DYSON_VP_LEPTONS two_loop at spacelike
  momentum transfer, Dyson_VP::TwoLoopLeptonSpacelike(T), T = |q^2|/m^2, in units of
  (alpha/pi)^2, against
  - the slope at q^2 = 0, (41/162) T (82/81 in units of q^2/4m^2);
  - the high-energy form ln(T)/4 + zeta3 - 5/24 (hep-ph/9803313 Eq. 6);
  - an independent adaptive quadrature of the same dispersion integral
    (doc/examples/YFS/paper/muone150/missing/vp_higher.py, scipy).
*/

TEST_CASE("Two-loop lepton loop, spacelike", "[yfs][dysonvp]")
{
  const double zeta3(1.2020569031595942);
  SECTION("slope at zero momentum transfer") {
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(1.e-4)/(41./162.*1.e-4)
          == Approx(1.).epsilon(1.e-4));
  }
  SECTION("high-energy limit") {
    // the mass corrections are 8e-4 at T = 1e4 (3 L/T in the expansion)
    const double T(1.e4);
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(T)
          == Approx(0.25*log(T) + zeta3 - 5./24.).epsilon(2.e-3));
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(T) == Approx(3.2935482856560916).epsilon(1.e-5));
  }
  SECTION("intermediate values") {
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(1.e-2) == Approx(0.002526714645113373).epsilon(1.e-6));
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(1.) == Approx(0.21806704136417493).epsilon(1.e-6));
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(12.8) == Approx(1.154897440114374).epsilon(1.e-6));
    CHECK(YFS::Dyson_VP::TwoLoopLeptonSpacelike(100.) == Approx(2.0137838422059167).epsilon(1.e-6));
  }
}
