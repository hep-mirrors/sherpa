#include <catch2/catch_all.hpp>

#include "Tests/Unit/PHASIC_Test_Utils.H"
#include "PHASIC++/Channels/Multi_Channel.H"
#include "PHASIC++/Channels/Single_Channel.H"

#include <filesystem>
#include <fstream>
#include <utility>
#include <vector>

namespace {

class Fixed_Weight_Channel : public PHASIC::Single_Channel {
public:
  double next_weight = 0.;
  void GenerateWeight(const int&) override { SetWeight(next_weight); }
};

class Cache_Directory {
  PHASIC_Test::ScopedMPI m_mpi; // My_File consults mpi->Rank() when reading
  std::string m_directory;
public:
  Cache_Directory()
  {
    char directory[] = "/tmp/phasic-multi-channel-XXXXXX";
    REQUIRE(mkdtemp(directory) != nullptr);
    m_directory = directory;
  }
  ~Cache_Directory() { std::filesystem::remove_all(m_directory); }
  // Write a cache in the layout of Multi_Channel::WriteOut.
  std::string Write(const std::string& multichannel,
                    const std::vector<std::pair<std::string, double>>& alphas) const
  {
    const std::string file(m_directory + "/MC_ISR");
    std::ofstream out(file);
    REQUIRE(out.is_open());
    out << alphas.size() << " " << multichannel << " 1000 900 0.5\n";
    for (const auto& [name, alpha] : alphas)
      out << name << " 1000 " << alpha << " " << alpha << " 0 0 0\n";
    REQUIRE(out.good());
    return file;
  }
};

} // namespace

TEST_CASE("Multi_Channel preserves a single incoming channel's zero weight",
          "[PHASIC::Multi_Channel]")
{
  PHASIC::Multi_Channel channels("single incoming channel");
  auto* channel = new Fixed_Weight_Channel();
  channels.Add(channel); // Multi_Channel owns the channel.

  SECTION("a vetoed first point has zero weight, not the constructor weight") {
    channels.GenerateWeight();
    CHECK(channels.Weight() == Catch::Approx(0.).margin(1e-15));
  }
  SECTION("a vetoed point does not reuse the previous point's nonzero weight") {
    channel->next_weight = 2.5;
    channels.GenerateWeight();
    REQUIRE(channels.Weight() == Catch::Approx(channel->next_weight));

    channel->next_weight = 0.;
    channels.GenerateWeight();
    CHECK(channels.Weight() == Catch::Approx(0.).margin(1e-15));

    channel->next_weight = 4.;
    channels.GenerateWeight();
    CHECK(channels.Weight() == Catch::Approx(channel->next_weight));
  }
}

TEST_CASE("Multi_Channel::ReadIn applies a cache only if every channel name matches",
          "[PHASIC::Multi_Channel]")
{
  PHASIC_Test::SeedGlobals();
  Cache_Directory cache;
  PHASIC::Multi_Channel channels("isr_test");
  for (const char* name : {"Simple_Pole", "Threshold_125", "Threshold_250"}) {
    auto* channel = new Fixed_Weight_Channel();
    channel->SetName(name);
    channels.Add(channel);
  }
  channels.Reset(); // alpha = 1/n, as Phase_Space_Point::Init leaves them

  SECTION("a cache from before a channel rename leaves every alpha at 1/n "
          "and the point count at zero") {
    // Only the first name matches, so a channel-by-channel read would apply
    // its alpha and leave sum(alpha) = 0.7 + 2/3 for the sampler.
    const auto file = cache.Write("isr_test", {{"Simple_Pole", .7},
                                               {"Resonance_125", .2},
                                               {"Resonance_250", .1}});
    CHECK_FALSE(channels.ReadIn(file));
    for (size_t i = 0; i < channels.Number(); ++i) {
      CAPTURE(i);
      CHECK(channels.Channel(i)->Alpha() == Catch::Approx(1. / 3.));
    }
    CHECK(channels.N() == 0);
  }
}
