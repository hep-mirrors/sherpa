#include <catch2/catch_all.hpp>

#include "Tests/Unit/PHASIC_Test_Utils.H"
#include "PHASIC++/Selectors/Cut_Data.H"
#include "ATOOLS/Math/MathTools.H"

#include <functional>
#include <utility>
#include <vector>

namespace {

using Selectors = std::function<void(PHASIC::Cut_Data&)>;
// on-shell conditions: legs as bit mask, s value
using OnShell = std::vector<std::pair<size_t, double>>;

// The cuts of u ubar -> e- e+, all massless, shared by the processes of a
// group as in Phase_Space_Point::InitCuts.
class Cut_Data_Fixture {
  PHASIC_Test::ScopedParticle m_up{kf_u}, m_electron{kf_e};
  ATOOLS::Flavour_Vector m_flavs;
public:
  PHASIC::Cut_Data cuts;

  Cut_Data_Fixture()
  {
    PHASIC_Test::SeedGlobals();
    m_flavs = {ATOOLS::Flavour(kf_u), ATOOLS::Flavour(kf_u).Bar(),
               ATOOLS::Flavour(kf_e), ATOOLS::Flavour(kf_e).Bar()};
    cuts.Init(2, m_flavs);
  }

  // One process of the group, as Process_Base::BuildCuts and
  // Combined_Selector::BuildCuts handle it: reset the per-process bounds,
  // let the selectors write theirs, combine, and set the on-shell
  // conditions before and again after combining.
  void Build(const Selectors& selectors, const OnShell& onshell = {})
  {
    cuts.Init();
    selectors(cuts);
    for (const auto& c : onshell) cuts.Setscut(c.first, c.second);
    cuts.Complete();
    for (const auto& c : onshell) cuts.Setscut(c.first, c.second);
  }
};

// The s' lower bound a selector sets, as in NJet_Finder::BuildCuts.
Selectors SMin(double smin)
{
  return [smin](PHASIC::Cut_Data& cuts) {
    cuts.smin = ATOOLS::Max(cuts.smin, smin);
  };
}

// The energy minimum a pT cut sets on both leptons, as in
// PT_Selector::BuildCuts for massless particles.
Selectors LeptonPT(double ptmin)
{
  return [ptmin](PHASIC::Cut_Data& cuts) {
    for (int i : {2, 3}) cuts.energymin[i] = ATOOLS::Max(ptmin, cuts.energymin[i]);
  };
}

const Selectors NoCuts = [](PHASIC::Cut_Data&) {};

// The t-channel bound a Q^2 cut on the first beam and the electron sets, as
// in IQ2_Selector::BuildCuts.
Selectors ElectronQ2(double q2min)
{
  return [q2min](PHASIC::Cut_Data& cuts) {
    cuts.scut[0][2] = ATOOLS::Min(cuts.scut[0][2], -q2min);
  };
}

} // namespace

TEST_CASE("Cut_Data keeps the s' minimum a selector sets",
          "[PHASIC::Cut_Data]")
{
  Cut_Data_Fixture f;
  f.Build(SMin(1600.0));
  CHECK(f.cuts.Smin() == 1600.0);
}

TEST_CASE("Cut_Data takes the smallest selector s' minimum of a group",
          "[PHASIC::Cut_Data]")
{
  Cut_Data_Fixture f;
  SECTION("loosest process last")
  {
    f.Build(SMin(1600.0));
    f.Build(SMin(900.0));
  }
  SECTION("loosest process first")
  {
    f.Build(SMin(900.0));
    f.Build(SMin(1600.0));
  }
  CHECK(f.cuts.Smin() == 900.0);
}

TEST_CASE("Cut_Data keeps one process's energy cuts out of the next "
          "process's s' minimum", "[PHASIC::Cut_Data]")
{
  Cut_Data_Fixture f;
  f.Build(LeptonPT(25.0));
  CHECK(f.cuts.Smin() == 2500.0);
  f.Build(NoCuts);
  CHECK(f.cuts.Smin() == 0.0);
}

TEST_CASE("Cut_Data keeps one process's on-shell conditions out of the next "
          "process's s' minimum", "[PHASIC::Cut_Data]")
{
  Cut_Data_Fixture f;
  // the lepton pair (legs 2 and 3) on the Z mass shell
  f.Build(NoCuts, {{(1 << 2) | (1 << 3), 8315.0}});
  CHECK(f.cuts.Smin() == 8315.0);
  f.Build(NoCuts);
  CHECK(f.cuts.Smin() == 0.0);
}

TEST_CASE("Cut_Data keeps the least restrictive t-channel bound of a group",
          "[PHASIC::Cut_Data]")
{
  Cut_Data_Fixture uncut, cut;
  uncut.Build(NoCuts);
  uncut.Build(ElectronQ2(100.0));
  CHECK(uncut.cuts.scut[0][2] == 0.0);
  cut.Build(ElectronQ2(100.0));
  cut.Build(ElectronQ2(400.0));
  CHECK(cut.cuts.scut[0][2] == -100.0);
}
