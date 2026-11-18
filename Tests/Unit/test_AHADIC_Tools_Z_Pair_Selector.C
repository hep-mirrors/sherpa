#include "AHADIC++/Tools/Z_Pair_Selector.H"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>

TEST_CASE("Z_Pair_Selector peak location",
          "[AHADIC][Z_Pair_Selector]") {
  // stationary point of alpha ln z + beta ln(1-z) - c/z
  const double alpha = 2.5, beta = 0.13, c = 3.;
  const double zp = AHADIC::Z_Pair_Selector::Peak(alpha,beta,c,1.e-4,0.9999);
  const double d  = 1.e-6;
  const auto f = [&](double z){
    return alpha*std::log(z)+beta*std::log1p(-z)-c/z; };
  CHECK(f(zp) > f(zp+d));
  CHECK(f(zp) > f(zp-d));
  // c = 0 gives the Beta mode alpha/(alpha+beta)
  CHECK_THAT(AHADIC::Z_Pair_Selector::Peak(alpha,beta,0.,1.e-4,0.9999),
             Catch::Matchers::WithinRel(alpha/(alpha+beta),1.e-10));
}
