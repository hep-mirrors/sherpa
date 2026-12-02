#include "YFS/Main/YFS_Options.H"

#include "ATOOLS/Org/Exception.H"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <istream>
#include <ostream>

using namespace YFS;

namespace {

  std::string Lower(std::string s)
  {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    return s;
  }

  bool ParseInteger(const std::string &tag, int &value)
  {
    if (tag.empty()) return false;
    char *end(nullptr);
    const long v(std::strtol(tag.c_str(), &end, 10));
    if (end == tag.c_str() || *end != '\0') return false;
    value = (int)v;
    return true;
  }

  std::string NameList(const std::vector<Option_Name> &names)
  {
    std::string list;
    for (const Option_Name &n : names) {
      int dummy;
      if (ParseInteger(n.name, dummy)) continue;   // integer aliases
      if (!list.empty()) list += ", ";
      list += std::string(n.name) + " (" + std::to_string(n.value) + ")";
    }
    return list;
  }

  template <typename Code>
  std::istream &ReadOption(std::istream &str, Code &code,
                           const std::vector<Option_Name> &names,
                           const char *option)
  {
    std::string tag;
    str >> tag;
    code = static_cast<Code>(ParseOptionName(tag, names, option));
    return str;
  }

  template <typename Code>
  std::ostream &WriteOption(std::ostream &str, const Code &code,
                            const std::vector<Option_Name> &names)
  {
    return str << OptionName(static_cast<int>(code), names);
  }

  // The names of every option, in the enum's order; the first name of a
  // value is the one printed. Integer names are aliases for old integers.

  const std::vector<Option_Name> s_tristate{
    {"auto", tristate::automatic}, {"off", tristate::off}, {"on", tristate::on},
    {"false", tristate::off}, {"true", tristate::on}};

  const std::vector<Option_Name> s_namedweights{
    {"none", namedweights::none}, {"minimal", namedweights::minimal},
    {"full", namedweights::full},
    {"false", namedweights::none}, {"true", namedweights::minimal}};

  const std::vector<Option_Name> s_sub8fsrlegs{
    {"generation", sub8fsrlegs::generation},
    {"post_emission", sub8fsrlegs::post_emission},
    {"event_density", sub8fsrlegs::event_density},
    {"point_density", sub8fsrlegs::point_density}};

  const std::vector<Option_Name> s_realcombine{
    {"auto", realcombine::automatic}, {"sum", realcombine::sum},
    {"product", realcombine::product}};

  const std::vector<Option_Name> s_virtualcombine{
    {"sum", virtualcombine::sum}, {"product", virtualcombine::product}};

  const std::vector<Option_Name> s_ewhigherorder{
    {"none", ewhigherorder::none}, {"griffin", ewhigherorder::griffin}};

  const std::vector<Option_Name> s_coulombho{
    {"none", coulombho::none}, {"all", coulombho::all}};

  const std::vector<Option_Name> s_beta02{
    {"none", beta02::none}, {"llnll", beta02::llnll},
    {"two_loop", beta02::two_loop}};

  const std::vector<Option_Name> s_isrsprimechannels{
    {"all", isrsprimechannels::all}, {"leading_log", isrsprimechannels::leading_log}};

  const std::vector<Option_Name> s_beta02on{
    {"born", beta02on::born}, {"beta1", beta02on::beta1},
    {"beta1_rv_squared", beta02on::beta1_rv_squared}};

  const std::vector<Option_Name> s_beta2virtual{
    {"none", beta2virtual::none}, {"factorised", beta2virtual::factorised}};

  const std::vector<Option_Name> s_beta02higher{
    {"none", beta02higher::none}, {"exponentiated", beta02higher::exponentiated}};

  const std::vector<Option_Name> s_nophotonregion{
    {"smeared", nophotonregion::smeared}, {"point", nophotonregion::point}};

  const std::vector<Option_Name> s_dysonvp{
    {"none", dysonvp::none}, {"false", dysonvp::none},
    {"resummed", dysonvp::resummed}, {"true", dysonvp::resummed},
    {"complete", dysonvp::complete}};
  const std::vector<Option_Name> s_dysonvpleptons{
    {"one_loop", dysonvpleptons::one_loop}, {"two_loop", dysonvpleptons::two_loop}};
  const std::vector<Option_Name> s_beta02vp{
    {"none", beta02vp::none}, {"vertex_box", beta02vp::vertex_box}};
  const std::vector<Option_Name> s_beta02vphad{
    {"none", beta02vphad::none}, {"vertex_box", beta02vphad::vertex_box}};

  const std::vector<Option_Name> s_m1square{
    {"averaged", m1square::averaged}, {"helicity", m1square::helicity}};

  const std::vector<Option_Name> s_ewhohel{
    {"averaged", ewhohel::averaged}, {"helicity", ewhohel::helicity}};

  const std::vector<Option_Name> s_virtmassif{
    {"off", virtmassif::off}, {"electrons", virtmassif::electrons},
    {"leptons", virtmassif::leptons}, {"light_fermions", virtmassif::light_fermions},
    {"light_fermions_charm", virtmassif::light_fermions_charm},
    {"false", virtmassif::off}, {"true", virtmassif::leptons}};

  const std::vector<Option_Name> s_rvphotonct{
    {"calibrated", rvphotonct::calibrated}, {"analytic", rvphotonct::analytic}};

  const std::vector<Option_Name> s_fluxmode{
    {"event", fluxmode::event}, {"mapped", fluxmode::mapped},
    {"average", fluxmode::average}};

  const std::vector<Option_Name> s_crudegen{
    {"auto", crudegen::automatic}, {"off", crudegen::off},
    {"on", crudegen::on}};

  const std::vector<Option_Name> s_tchmultiphoton{
    {"partition_legs", tchmultiphoton::partition_legs},
    {"factorised", tchmultiphoton::factorised}};

  const std::vector<Option_Name> s_multiphotonscheme{
    {"partition_shifts", multiphotonscheme::partition_shifts},
    {"balanced_factorised", multiphotonscheme::balanced_factorised}};

  const std::vector<Option_Name> s_crudebornlegs{
    {"reduced", crudebornlegs::reduced}, {"generator", crudebornlegs::generator},
    {"stage", crudebornlegs::stage}};

  const std::vector<Option_Name> s_acraicrv{
    {"off", acraicrv::off}, {"factorisable", acraicrv::factorisable},
    {"averaged", acraicrv::averaged}, {"auto", acraicrv::automatic},
    {"helicity", acraicrv::helicity}, {"isr_nll", acraicrv::isr_nll},
    {"hybrid", acraicrv::hybrid}};

  const std::vector<Option_Name> s_beta1legs{
    {"physical", beta1legs::physical}, {"balanced", beta1legs::balanced}};

  const std::vector<Option_Name> s_beta1belowxcut{
    {"flux", beta1belowxcut::flux}, {"next_to_soft", beta1belowxcut::next_to_soft}};
  const std::vector<Option_Name> s_beta2belowxcut{
    {"none", beta2belowxcut::none}, {"next_to_soft", beta2belowxcut::next_to_soft}};

  const std::vector<Option_Name> s_acraicresexp{
    {"none", acraicresexp::none}, {"greco", acraicresexp::greco},
    {"auto", acraicresexp::automatic}};

  const std::vector<Option_Name> s_tnpifivirtual{
    {"auto", tnpifivirtual::automatic}, {"none", tnpifivirtual::none}};
  const std::vector<Option_Name> s_tnpifisplit{
    {"stage", tnpifisplit::stage}, {"line", tnpifisplit::line}};

}

int YFS::ParseOptionName(const std::string &tag,
                         const std::vector<Option_Name> &names,
                         const std::string &option)
{
  const std::string low(Lower(tag));
  for (const Option_Name &n : names)
    if (low == Lower(n.name)) return n.value;
  int value(0);
  if (ParseInteger(tag, value))
    for (const Option_Name &n : names)
      if (n.value == value) return value;
  THROW(fatal_error, "Unknown value '" + tag + "' for " + option
                     + "; use one of " + NameList(names) + ".");
}

std::string YFS::OptionName(int value, const std::vector<Option_Name> &names)
{
  for (const Option_Name &n : names) {
    int dummy;
    if (n.value == value && !ParseInteger(n.name, dummy)) return n.name;
  }
  return std::to_string(value);
}

std::istream &YFS::operator>>(std::istream &s, tristate::code &c)
{ return ReadOption(s, c, s_tristate, "a YFS/ACRAIC auto/off/on switch"); }
std::istream &YFS::operator>>(std::istream &s, namedweights::code &c)
{ return ReadOption(s, c, s_namedweights, "YFS: NLO_Weight_Breakdown"); }
std::ostream &YFS::operator<<(std::ostream &s, const namedweights::code &c)
{ return WriteOption(s, c, s_namedweights); }
std::ostream &YFS::operator<<(std::ostream &s, const tristate::code &c)
{ return WriteOption(s, c, s_tristate); }

std::istream &YFS::operator>>(std::istream &s, sub8fsrlegs::code &c)
{ return ReadOption(s, c, s_sub8fsrlegs, "YFS: SUB8_FSR_LEGS"); }
std::ostream &YFS::operator<<(std::ostream &s, const sub8fsrlegs::code &c)
{ return WriteOption(s, c, s_sub8fsrlegs); }

std::istream &YFS::operator>>(std::istream &s, realcombine::code &c)
{ return ReadOption(s, c, s_realcombine, "YFS: REAL_COMBINE"); }
std::ostream &YFS::operator<<(std::ostream &s, const realcombine::code &c)
{ return WriteOption(s, c, s_realcombine); }

std::istream &YFS::operator>>(std::istream &s, virtualcombine::code &c)
{ return ReadOption(s, c, s_virtualcombine, "YFS: VIRTUAL_COMBINE"); }
std::ostream &YFS::operator<<(std::ostream &s, const virtualcombine::code &c)
{ return WriteOption(s, c, s_virtualcombine); }

std::istream &YFS::operator>>(std::istream &s, ewhigherorder::code &c)
{ return ReadOption(s, c, s_ewhigherorder, "YFS: EW_HIGHER_ORDER"); }
std::ostream &YFS::operator<<(std::ostream &s, const ewhigherorder::code &c)
{ return WriteOption(s, c, s_ewhigherorder); }

std::istream &YFS::operator>>(std::istream &s, coulombho::code &c)
{ return ReadOption(s, c, s_coulombho, "YFS: COULOMB_HIGHER_ORDER"); }
std::ostream &YFS::operator<<(std::ostream &s, const coulombho::code &c)
{ return WriteOption(s, c, s_coulombho); }

std::istream &YFS::operator>>(std::istream &s, beta02::code &c)
{ return ReadOption(s, c, s_beta02, "YFS/ACRAIC: BETA0_2"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta02::code &c)
{ return WriteOption(s, c, s_beta02); }

std::istream &YFS::operator>>(std::istream &s, isrsprimechannels::code &c)
{ return ReadOption(s, c, s_isrsprimechannels, "YFS: ISR_SPRIME_CHANNELS"); }
std::ostream &YFS::operator<<(std::ostream &s, const isrsprimechannels::code &c)
{ return WriteOption(s, c, s_isrsprimechannels); }

std::istream &YFS::operator>>(std::istream &s, beta02on::code &c)
{ return ReadOption(s, c, s_beta02on, "ACRAIC: BETA0_2_ON"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta02on::code &c)
{ return WriteOption(s, c, s_beta02on); }

std::istream &YFS::operator>>(std::istream &s, beta2virtual::code &c)
{ return ReadOption(s, c, s_beta2virtual, "ACRAIC: BETA2_VIRTUAL"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta2virtual::code &c)
{ return WriteOption(s, c, s_beta2virtual); }

std::istream &YFS::operator>>(std::istream &s, beta02higher::code &c)
{ return ReadOption(s, c, s_beta02higher, "YFS: BETA0_2_HIGHER"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta02higher::code &c)
{ return WriteOption(s, c, s_beta02higher); }

std::istream &YFS::operator>>(std::istream &s, nophotonregion::code &c)
{ return ReadOption(s, c, s_nophotonregion, "YFS: NO_PHOTON_REGION"); }
std::ostream &YFS::operator<<(std::ostream &s, const nophotonregion::code &c)
{ return WriteOption(s, c, s_nophotonregion); }

std::istream &YFS::operator>>(std::istream &s, dysonvp::code &c)
{ return ReadOption(s, c, s_dysonvp, "YFS: DYSON_VP"); }
std::ostream &YFS::operator<<(std::ostream &s, const dysonvp::code &c)
{ return WriteOption(s, c, s_dysonvp); }
std::istream &YFS::operator>>(std::istream &s, dysonvpleptons::code &c)
{ return ReadOption(s, c, s_dysonvpleptons, "YFS: DYSON_VP_LEPTONS"); }
std::ostream &YFS::operator<<(std::ostream &s, const dysonvpleptons::code &c)
{ return WriteOption(s, c, s_dysonvpleptons); }
std::istream &YFS::operator>>(std::istream &s, beta02vp::code &c)
{ return ReadOption(s, c, s_beta02vp, "YFS: BETA0_2_VP_INSERTIONS"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta02vp::code &c)
{ return WriteOption(s, c, s_beta02vp); }
std::istream &YFS::operator>>(std::istream &s, beta02vphad::code &c)
{ return ReadOption(s, c, s_beta02vphad, "YFS: BETA0_2_VP_HADRONS"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta02vphad::code &c)
{ return WriteOption(s, c, s_beta02vphad); }

std::istream &YFS::operator>>(std::istream &s, m1square::code &c)
{ return ReadOption(s, c, s_m1square, "YFS: M1_SQUARE"); }
std::ostream &YFS::operator<<(std::ostream &s, const m1square::code &c)
{ return WriteOption(s, c, s_m1square); }

std::istream &YFS::operator>>(std::istream &s, ewhohel::code &c)
{ return ReadOption(s, c, s_ewhohel, "ACRAIC: EW_HIGHER_ORDER_HELICITY"); }
std::ostream &YFS::operator<<(std::ostream &s, const ewhohel::code &c)
{ return WriteOption(s, c, s_ewhohel); }

std::istream &YFS::operator>>(std::istream &s, virtmassif::code &c)
{ return ReadOption(s, c, s_virtmassif, "YFS: VIRTUAL_MASSIFICATION"); }
std::ostream &YFS::operator<<(std::ostream &s, const virtmassif::code &c)
{ return WriteOption(s, c, s_virtmassif); }

std::istream &YFS::operator>>(std::istream &s, rvphotonct::code &c)
{ return ReadOption(s, c, s_rvphotonct, "YFS: RV_PHOTON_CT"); }
std::ostream &YFS::operator<<(std::ostream &s, const rvphotonct::code &c)
{ return WriteOption(s, c, s_rvphotonct); }

std::istream &YFS::operator>>(std::istream &s, fluxmode::code &c)
{ return ReadOption(s, c, s_fluxmode, "YFS: Flux_Mode"); }
std::ostream &YFS::operator<<(std::ostream &s, const fluxmode::code &c)
{ return WriteOption(s, c, s_fluxmode); }

std::istream &YFS::operator>>(std::istream &s, crudegen::code &c)
{ return ReadOption(s, c, s_crudegen, "ACRAIC: CRUDE_FROM_GENERATOR"); }
std::ostream &YFS::operator<<(std::ostream &s, const crudegen::code &c)
{ return WriteOption(s, c, s_crudegen); }

std::istream &YFS::operator>>(std::istream &s, multiphotonscheme::code &c)
{ return ReadOption(s, c, s_multiphotonscheme, "ACRAIC: MULTIPHOTON_SCHEME"); }
std::ostream &YFS::operator<<(std::ostream &s, const multiphotonscheme::code &c)
{ return WriteOption(s, c, s_multiphotonscheme); }

std::istream &YFS::operator>>(std::istream &s, tchmultiphoton::code &c)
{ return ReadOption(s, c, s_tchmultiphoton, "ACRAIC: TCHANNEL_MULTIPHOTON"); }
std::ostream &YFS::operator<<(std::ostream &s, const tchmultiphoton::code &c)
{ return WriteOption(s, c, s_tchmultiphoton); }

std::istream &YFS::operator>>(std::istream &s, crudebornlegs::code &c)
{ return ReadOption(s, c, s_crudebornlegs, "ACRAIC: CRUDE_BORN_LEGS"); }
std::ostream &YFS::operator<<(std::ostream &s, const crudebornlegs::code &c)
{ return WriteOption(s, c, s_crudebornlegs); }

std::istream &YFS::operator>>(std::istream &s, acraicrv::code &c)
{ return ReadOption(s, c, s_acraicrv, "ACRAIC: REAL_VIRTUAL"); }
std::ostream &YFS::operator<<(std::ostream &s, const acraicrv::code &c)
{ return WriteOption(s, c, s_acraicrv); }

std::istream &YFS::operator>>(std::istream &s, beta1legs::code &c)
{ return ReadOption(s, c, s_beta1legs, "ACRAIC: BETA1_LEGS"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta1legs::code &c)
{ return WriteOption(s, c, s_beta1legs); }

std::istream &YFS::operator>>(std::istream &s, beta1belowxcut::code &c)
{ return ReadOption(s, c, s_beta1belowxcut, "ACRAIC: BETA1_BELOW_XCUT"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta1belowxcut::code &c)
{ return WriteOption(s, c, s_beta1belowxcut); }
std::istream &YFS::operator>>(std::istream &s, beta2belowxcut::code &c)
{ return ReadOption(s, c, s_beta2belowxcut, "ACRAIC: BETA2_BELOW_XCUT"); }
std::ostream &YFS::operator<<(std::ostream &s, const beta2belowxcut::code &c)
{ return WriteOption(s, c, s_beta2belowxcut); }

std::istream &YFS::operator>>(std::istream &s, acraicresexp::code &c)
{ return ReadOption(s, c, s_acraicresexp, "ACRAIC: RESONANCE_EXPONENTIATION"); }
std::ostream &YFS::operator<<(std::ostream &s, const acraicresexp::code &c)
{ return WriteOption(s, c, s_acraicresexp); }

std::istream &YFS::operator>>(std::istream &s, tnpifivirtual::code &c)
{ return ReadOption(s, c, s_tnpifivirtual, "ACRAIC: TNP_IFI_VIRTUAL"); }
std::ostream &YFS::operator<<(std::ostream &s, const tnpifivirtual::code &c)
{ return WriteOption(s, c, s_tnpifivirtual); }
std::istream &YFS::operator>>(std::istream &s, tnpifisplit::code &c)
{ return ReadOption(s, c, s_tnpifisplit, "ACRAIC: TNP_IFI_SPLIT"); }
std::ostream &YFS::operator<<(std::ostream &s, const tnpifisplit::code &c)
{ return WriteOption(s, c, s_tnpifisplit); }
