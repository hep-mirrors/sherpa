/*
  ACRAIC: RUN_SUMMARY (default false). At the first event, a short table of what
  the run computes: process, radiation, order, the tree and loop content of each
  beta, scheme, uncertainty streams, columns, and the known silent traps (a
  setting that asks for a correction the run cannot supply). Values are the
  resolved ones (REAL_VIRTUAL, ACRAIC_Virtual, RESONANCE_EXPONENTIATION after
  their auto choice), in the settings' own words.
*/
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Phys/Flavour.H"
#include "YFS/ACRAIC/Acraic_Base.H"
#include "YFS/Main/Beta0_2.H"
#include "YFS/Main/YFS_Handler.H"
#include "YFS/Main/YFS_Weight_Builder.H"
#include "YFS/NLO/NLO_Base.H"
#include "YFS/NLO/RealVirtual.H"
#include "YFS/NLO/Virtual.H"

#include <algorithm>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using namespace ATOOLS;
using namespace YFS;

//! total width of the block and of the label column
static const size_t s_summary_width(72);
static const size_t s_summary_label(12);

template <class T> static string AsText(const T &x)
{
  ostringstream s;
  s<<x;
  return s.str();
}

//! "  label  text", the text wrapped at word boundaries under its own column
static void SummaryLine(ostringstream &out, const string &label, const string &text)
{
  const size_t column(2 + s_summary_label);
  string line("  " + label);
  line.resize(std::max(column, line.size() + 1), ' ');
  istringstream words(text);
  string word;
  bool first(true);
  while (words >> word) {
    if (!first && line.size() + 1 + word.size() > s_summary_width) {
      out<<line<<"\n";
      line = string(column, ' ');
      first = true;
    }
    if (!first) line += ' ';
    line += word;
    first = false;
  }
  out<<line<<"\n";
}

static string ProcessText(const Flavour_Vector &fl)
{
  string text;
  for (size_t i(0); i < fl.size(); ++i) text += (i == 2 ? "-> " : "") + AsText(fl[i]) + " ";
  return text + "@ " + AsText(rpa->gen.Ecms()) + " GeV";
}

static string RadiationText(yfsmode::code mode, bool ifi, double cutoff)
{
  string text;
  switch (mode) {
  case yfsmode::isr:    text = "ISR"; break;
  case yfsmode::fsr:    text = "FSR"; break;
  case yfsmode::isrfsr: text = string("ISR+FSR, IFI ") + (ifi ? "on" : "off"); break;
  default:              return "off";
  }
  return text + ", cutoff " + AsText(cutoff) + " GeV";
}

static string OneLoopText(acraicvirt::code src, const string &gen, bool provider)
{
  if (src == acraicvirt::acraic) return "own (2->2)";
  if (!provider) return "none";
  return gen + (src == acraicvirt::helicity ? " per helicity" : "");
}

static string TwoLoopText(const Beta02_Config &cfg, beta02on::code on)
{
  if (cfg.mode == beta02::none) return "none";
  string text(AsText(cfg.mode));
  if (cfg.mode == beta02::two_loop) text += ", higher " + AsText(cfg.higher);
  if (cfg.vpinsertions != beta02vp::none) text += ", VP ins. " + AsText(cfg.vpinsertions);
  if (cfg.vphadrons != beta02vphad::none) text += ", had. ins. " + AsText(cfg.vphadrons);
  if (on != beta02on::born) text += ", on " + AsText(on);
  return text;
}

//! the real-virtual modes that need the provider's one-loop one-photon amplitude
static bool RealVirtualNeedsProvider(acraicrv::code c)
{
  return c == acraicrv::averaged || c == acraicrv::helicity || c == acraicrv::hybrid;
}

void YFS_Weight_Builder::PrintAcraicRunSummary() const
{
  if (!m_h.p_acraic) return;
  Settings &ss(Settings::GetMainSettings());
  Scoped_Settings acraics(ss["ACRAIC"]), yfss(ss["YFS"]);
  const Acraic_Base &acraic(*m_h.p_acraic);
  const NLO_Base *nlo(m_h.p_nlo.get());
  const int order(acraic.Order());
  const acraicrv::code rv(Acraic_Base::RealVirtualMode());
  const string rvgen(nlo && nlo->p_realvirt ? nlo->p_realvirt->ActiveGenName() : "none");

  ostringstream out;
  const string title("ACRAIC run summary ");
  out<<"\n"<<title<<string(s_summary_width - title.size(), '-')<<"\n";
  SummaryLine(out, "process", ProcessText(m_h.m_flavs));
  // the cutoff YFS read at construction: PHOTONS++ shares the YFS: scope and
  // resets IR_CUTOFF's default, so the setting read now can differ
  SummaryLine(out, "radiation", RadiationText(m_h.m_mode, m_h.m_ifi,
                                              m_h.m_isrcut*sqrt(m_h.m_s)));
  SummaryLine(out, "order", AsText(order));

  // beta_0: one loop, two loop, vacuum polarisation, beyond-NLO EW
  string b0("1L " + OneLoopText(m_h.m_acraicvirtsrc,
                                nlo && nlo->p_virt ? nlo->p_virt->ActiveGenName() : "none",
                                nlo && nlo->p_virt));
  const virtmassif::code massif(yfss["VIRTUAL_MASSIFICATION"].SetDefault(virtmassif::off)
                                .Get<virtmassif::code>());
  if (massif != virtmassif::off) b0 += " (massified " + AsText(massif) + ")";
  if (nlo)
    b0 += " | 2L " + TwoLoopText(nlo->Beta02Acraic(), acraics["BETA0_2_ON"]
                                 .SetDefault(beta02on::born).Get<beta02on::code>());
  if (nlo && nlo->DysonVPOn()) b0 += " | VP " + AsText(yfss["DYSON_VP"].Get<dysonvp::code>());
  const ewhigherorder::code ewho(yfss["EW_HIGHER_ORDER"].SetDefault(ewhigherorder::none)
                                 .Get<ewhigherorder::code>());
  if (ewho != ewhigherorder::none) b0 += " | EW HO " + AsText(ewho);
  SummaryLine(out, "beta_0", b0);

  // beta_1, beta_2: tree threshold and what softer photons carry, then the loop
  SummaryLine(out, "beta_1", "tree x > " + AsText(acraics["BETA1_XCUT"].Get<double>())
              + " (below " + AsText(acraics["BETA1_BELOW_XCUT"].Get<beta1belowxcut::code>())
              + ") | 1L " + AsText(rv)
              + (RealVirtualNeedsProvider(rv) ? " (" + rvgen + ")" : ""));
  const int treemax(acraics["TREE_BETA_MAX"].Get<int>() < 0
                    ? order : acraics["TREE_BETA_MAX"].Get<int>());
  if (order == 2) {
    const int loopmax(acraics["LOOP_BETA_MAX"].Get<int>());
    const beta2virtual::code b2v(acraics["BETA2_VIRTUAL"].SetDefault(beta2virtual::none)
                                 .Get<beta2virtual::code>());
    SummaryLine(out, "beta_2", "tree x > " + AsText(acraics["BETA2_XCUT"].Get<double>())
                + " (below " + AsText(acraics["BETA2_BELOW_XCUT"].Get<beta2belowxcut::code>())
                + ") | 1L " + (loopmax >= 2 ? "exact" : AsText(b2v)));
  }
  SummaryLine(out, "beta_3+", treemax > 2 ? "tree up to beta_" + AsText(treemax) : "soft only");

  SummaryLine(out, "scheme", AsText(acraics["MULTIPHOTON_SCHEME"].Get<multiphotonscheme::code>())
              + ", resonances " + (acraic.ResonanceExponentiation() ? "greco" : "none"));
  string tnp("off");
  if (acraic.TnpOn())
    tnp = string("on, IFI ") + (acraic.TnpIfiOn() ? "on" : "off") + ", band "
      + (acraics["TNP_BAND_STREAMS"].SetDefault(false).Get<bool>() ? "on" : "off");
  SummaryLine(out, "TNP", tnp);
  SummaryLine(out, "columns", m_h.m_nlo_weight_breakdown == namedweights::none
              ? "off" : AsText(m_names.size()) + " YFS.* weights");

  // the traps that make a requested correction vanish without an error
  vector<string> warnings;
  if (!m_h.m_runhasnlo)
    warnings.push_back("no NLO_Mode YFS process: no hard-photon amplitudes, ACRAIC = ACRAIC_O0");
  if (RealVirtualNeedsProvider(rv) && !(nlo && nlo->RVRemainder()))
    warnings.push_back("REAL_VIRTUAL " + AsText(rv) + " without RV provider (NNLO_Part lacks RV):"
                       " beta_1 has the Born-level v/2 only");
  if (RealVirtualNeedsProvider(rv) &&
      yfss["RV_PHOTON_CT"].SetDefault(rvphotonct::analytic).Get<rvphotonct::code>()
        == rvphotonct::analytic &&
      (!(Flavour(kf_mu).Mass() > 0.) || !(Flavour(kf_tau).Mass() > 0.)))
    warnings.push_back("RV_PHOTON_CT analytic with massless mu or tau: NaN counterterm,"
                       " all RV remainders dropped");
  if (warnings.empty()) SummaryLine(out, "warnings", "none");
  for (const string &w : warnings) SummaryLine(out, "WARNING", w);
  out<<string(s_summary_width, '-')<<"\n";
  msg_Info()<<out.str()<<std::endl;
}
