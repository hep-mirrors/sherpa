#include <catch2/catch_all.hpp>

#include "Test_Setup.H"
#include "ATOOLS/Phys/NLO_Types.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Org/Scoped_Settings.H"

using namespace ATOOLS;

// KP:FACTORISATION_SCHEME is read as a facscheme enum, so operator<< and
// operator>> must round-trip exactly (SetDefault stringifies via ToString)
TEST_CASE("facscheme round-trips through ToString and operator>>",
          "[ATOOLS::facscheme]") {
  for (auto fs : {facscheme::MSbar, facscheme::DIS, facscheme::DISgamma}) {
    facscheme::code back;
    MyStrStream str{ ToString(fs) };
    str >> back;
    CHECK(back == fs);
  }
}

TEST_CASE("facscheme accepts the integer codes", "[ATOOLS::facscheme]") {
  facscheme::code fs;
  MyStrStream("0") >> fs;  CHECK(fs == facscheme::MSbar);
  MyStrStream("1") >> fs;  CHECK(fs == facscheme::DIS);
  MyStrStream("2") >> fs;  CHECK(fs == facscheme::DISgamma);
}

TEST_CASE("KP:FACTORISATION_SCHEME reads back through Settings",
          "[ATOOLS::facscheme]") {
  Test_Setup::InitGlobals();
  Settings s{ "KP: {FACTORISATION_SCHEME: DISgamma}" };
  CHECK(s["KP"]["FACTORISATION_SCHEME"]
          .SetDefault(facscheme::MSbar).Get<facscheme::code>()
        == facscheme::DISgamma);
}

TEST_CASE("NNLO_Part names the second-order pieces", "[ATOOLS::nlo_type]") {
  CHECK(NNLOParts("") == nlo_type::lo);
  CHECK(NNLOParts("RV") == nlo_type::rvirt);
  CHECK(NNLOParts("RR") == nlo_type::realreal);
  CHECK(NNLOParts("VV") == nlo_type::vv);
  CHECK(NNLOParts("RV RR VV")
        == (nlo_type::rvirt | nlo_type::realreal | nlo_type::vv));
  CHECK_THROWS(NNLOParts("RVRR"));
  CHECK_THROWS(NNLOParts("W"));
}

TEST_CASE("NLO_Part takes the letters BVIRS only", "[ATOOLS::nlo_type]") {
  CHECK(NLOParts("BVR")
        == (nlo_type::born | nlo_type::loop | nlo_type::real));
  CHECK_THROWS(NLOParts("BVRW"));
}

TEST_CASE("nlo_type prints the second-order pieces by name",
          "[ATOOLS::nlo_type]") {
  CHECK(ToString(NLOParts("BVR") | NNLOParts("RV RR")) == "BVR+RV+RR");
}
