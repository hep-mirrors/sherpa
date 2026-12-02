#include <catch2/catch_test_macros.hpp>

#include "ATOOLS/Org/Message.H"
#include "YFS/Main/YFS_Base.H"
#include "YFS/Main/YFS_Options.H"

#include <sstream>
#include <string>
#include <vector>

namespace {

  void BootMessages()
  {
    if (!ATOOLS::msg) ATOOLS::msg = new ATOOLS::Message();
  }

  template <typename Code>
  Code ParseTag(const std::string &tag)
  {
    BootMessages();
    std::istringstream str(tag);
    Code code;
    str >> code;
    return code;
  }

  template <typename Code>
  std::string PrintCode(Code code)
  {
    std::ostringstream str;
    str << code;
    return str.str();
  }

  template <typename Code>
  void CheckRoundTrip(const std::vector<Code> &values)
  {
    for (Code v : values) {
      INFO("value " << static_cast<int>(v) << " printed as " << PrintCode(v));
      CHECK(ParseTag<Code>(PrintCode(v)) == v);
      CHECK(ParseTag<Code>(std::to_string(static_cast<int>(v))) == v);
    }
  }

}

TEST_CASE("YFS options: every value survives print and parse", "[YFS][Options]") {
  using namespace YFS;
  CheckRoundTrip<tristate::code>({tristate::automatic, tristate::off, tristate::on});
  CheckRoundTrip<namedweights::code>({namedweights::none, namedweights::minimal,
                                      namedweights::full});
  CheckRoundTrip<sub8fsrlegs::code>({sub8fsrlegs::generation, sub8fsrlegs::post_emission,
                                     sub8fsrlegs::event_density, sub8fsrlegs::point_density});
  // a table with a gap: 0, 2
  CheckRoundTrip<tchmultiphoton::code>({tchmultiphoton::partition_legs,
                                        tchmultiphoton::factorised});
  CheckRoundTrip<beta1belowxcut::code>({beta1belowxcut::flux,
                                        beta1belowxcut::next_to_soft});
  CheckRoundTrip<beta2belowxcut::code>({beta2belowxcut::none,
                                        beta2belowxcut::next_to_soft});
}

TEST_CASE("YFS options: names are case-insensitive", "[YFS][Options]") {
  using namespace YFS;
  CHECK(ParseTag<sub8fsrlegs::code>("Point_Density") == sub8fsrlegs::point_density);
  CHECK(ParseTag<tchmultiphoton::code>("FACTORISED") == tchmultiphoton::factorised);
  CHECK(ParseTag<tristate::code>("Auto") == tristate::automatic);
}

TEST_CASE("YFS options: aliases parse but are not printed", "[YFS][Options]") {
  using namespace YFS;
  CHECK(ParseTag<tristate::code>("true") == tristate::on);
  CHECK(ParseTag<tristate::code>("False") == tristate::off);
  CHECK(PrintCode(tristate::on) == "on");
  // YFS: NLO_Weight_Breakdown was a bool: false is none, true the short set
  CHECK(ParseTag<namedweights::code>("false") == namedweights::none);
  CHECK(ParseTag<namedweights::code>("true") == namedweights::minimal);
  CHECK(PrintCode(namedweights::minimal) == "minimal");
}

TEST_CASE("YFS options: unknown values are fatal", "[YFS][Options]") {
  using namespace YFS;
  CHECK_THROWS(ParseTag<sub8fsrlegs::code>("bogus"));
  CHECK_THROWS(ParseTag<sub8fsrlegs::code>("7"));
  CHECK_THROWS(ParseTag<sub8fsrlegs::code>(""));
  // a name must match whole
  CHECK_THROWS(ParseTag<sub8fsrlegs::code>("point"));
  // removed value, inside the table's range
  CHECK_THROWS(ParseTag<tchmultiphoton::code>("one_photon_point"));
  CHECK_THROWS(ParseTag<tchmultiphoton::code>("1"));
}

TEST_CASE("YFS: MODE parses its own names, case-insensitively", "[YFS][Options]") {
  using namespace YFS;
  CHECK(ParseTag<yfsmode::code>("Off") == yfsmode::off);
  CHECK(ParseTag<yfsmode::code>("ISR") == yfsmode::isr);
  CHECK(ParseTag<yfsmode::code>("isrfsr") == yfsmode::isrfsr);
  CHECK(ParseTag<yfsmode::code>("ISR+FSR") == yfsmode::isrfsr);
  CHECK(ParseTag<yfsmode::code>("fsr") == yfsmode::fsr);
  for (yfsmode::code m : {yfsmode::off, yfsmode::isr, yfsmode::isrfsr, yfsmode::fsr})
    CHECK(ParseTag<yfsmode::code>(PrintCode(m)) == m);
}

TEST_CASE("YFS: MODE leaves YFS off for the values Photons++ reads", "[YFS][Options]") {
  using namespace YFS;
  // Photons++ shares the key: its values must neither throw nor switch YFS on
  for (const char *tag : {"None", "Soft", "Full", "0", "1", "2", "3", ""}) {
    INFO("YFS: MODE " << tag);
    yfsmode::code m(yfsmode::isr);
    CHECK_NOTHROW(m = ParseTag<yfsmode::code>(tag));
    CHECK(m == yfsmode::off);
  }
}

TEST_CASE("ACRAIC: BETA0_2_ON round trip", "[YFS][Options]") {
  using namespace YFS;
  CheckRoundTrip<beta02on::code>({beta02on::born, beta02on::beta1, beta02on::beta1_rv_squared});
}
