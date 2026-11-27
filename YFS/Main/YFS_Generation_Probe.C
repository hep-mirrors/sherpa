#include "YFS/Main/YFS_Generation_Probe.H"
#include "YFS/Main/YFS_Options.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <unistd.h>

using namespace YFS;
using namespace ATOOLS;

namespace {
  const char *StageName(size_t s)
  {
    static const char *names[] = {"sampled", "make_yfs", "isr_done", "fsr_done", "ps_weight", "yfs_weight"};
    return s < 6 ? names[s] : "?";
  }
  const char *DirectionName(size_t d)
  {
    static const char *names[] = {"unknown", "along_light", "along_heavy", "wide"};
    return d < 4 ? names[d] : "?";
  }
}

Generation_Probe &Generation_Probe::Get()
{
  static Generation_Probe probe;
  return probe;
}

Generation_Probe::Generation_Probe()
  : m_on(false), m_channel(-1), m_v(-1.), m_psweight(0.), m_direction(Direction::unknown)
{
  m_on = Settings::GetMainSettings()["YFS"]["GENERATION_PROBE"]
           .SetDefault(genprobe::none).Get<genprobe::code>() == genprobe::collinear_isr;
  const size_t ns(static_cast<size_t>(Stage::n_stages)), nd(static_cast<size_t>(Direction::n_directions));
  m_count.assign(ns, std::vector<std::vector<double>>(nd, std::vector<double>(s_nvbins, 0.)));
  m_sumw = m_count;
  if (m_on) std::cerr << "@@@ GENPROBE on: YFS generation counted per stage, v bin and photon direction"
                      << std::endl;
}

void Generation_Probe::StartPoint(int isr_channel, const std::string &channel_name, double v_sampled)
{
  if (!m_on) return;
  m_channel = isr_channel;
  if (isr_channel >= 0) {
    const size_t c(static_cast<size_t>(isr_channel));
    if (m_channel_names.size() <= c) {
      m_channel_names.resize(c + 1);
      m_channel_count.resize(c + 1, std::vector<double>(static_cast<size_t>(Stage::n_stages), 0.));
      m_channel_sumw.resize(c + 1, std::vector<double>(static_cast<size_t>(Stage::n_stages), 0.));
    }
    m_channel_names[c] = channel_name;
  }
  m_v = v_sampled;
  m_psweight = 0.;
  m_direction = Direction::unknown;
  Record(Stage::sampled);
}

void Generation_Probe::SetKinematics(double v, const Vec4D &beam_a, const Vec4D &beam_b,
                                     const Vec4D &photon_sum)
{
  if (!m_on) return;
  m_v = v;
  m_direction = Direction::unknown;
  if (photon_sum[0] <= 0.) return;
  const bool a_is_light(beam_a.Abs2() < beam_b.Abs2());
  Vec4D light(a_is_light ? beam_a : beam_b), k(photon_sum);
  Poincare cms(beam_a + beam_b);
  cms.Boost(light);
  cms.Boost(k);
  const double norm(Vec3D(light).Abs()*Vec3D(k).Abs());
  if (norm <= 0.) return;
  const double cosine((Vec3D(light)*Vec3D(k))/norm);
  if (cosine > 0.99) m_direction = Direction::along_light;
  else if (cosine < -0.99) m_direction = Direction::along_heavy;
  else m_direction = Direction::wide;
}

size_t Generation_Probe::Bin() const
{
  if (m_v < 0.) return 0;
  return std::min(s_nvbins - 1, static_cast<size_t>(m_v*s_nvbins));
}

void Generation_Probe::Record(Stage stage)
{
  if (!m_on) return;
  const size_t s(static_cast<size_t>(stage));
  m_count[s][static_cast<size_t>(m_direction)][Bin()] += 1.;
  if (m_channel >= 0) m_channel_count[static_cast<size_t>(m_channel)][s] += 1.;
}

void Generation_Probe::RecordPSWeight(double weight)
{
  if (!m_on) return;
  m_psweight = weight;
  if (weight == 0.) return;
  Record(Stage::ps_weight);
  m_sumw[static_cast<size_t>(Stage::ps_weight)][static_cast<size_t>(m_direction)][Bin()] += weight;
}

void Generation_Probe::RecordYFSWeight(double yfs_weight, double born)
{
  if (!m_on || yfs_weight == 0. || m_psweight == 0.) return;
  Record(Stage::yfs_weight);
  if (std::abs(born) > s_born_dump || std::isnan(born)) DumpPoint("born_large", m_psweight, born);
  const double w(yfs_weight*born*m_psweight);
  const size_t s(static_cast<size_t>(Stage::yfs_weight));
  m_sumw[s][static_cast<size_t>(m_direction)][Bin()] += w;
  if (m_channel >= 0) m_channel_sumw[static_cast<size_t>(m_channel)][s] += w;
  const size_t keep(30);
  auto lighter = [](const Heavy &a, const Heavy &b) { return std::abs(a.w) > std::abs(b.w); };
  if (m_heaviest.size() < keep || std::abs(w) > std::abs(m_heaviest.back().w)) {
    m_heaviest.push_back({w, m_v, static_cast<int>(m_direction), m_channel, m_psweight, yfs_weight, born});
    std::sort(m_heaviest.begin(), m_heaviest.end(), lighter);
    if (m_heaviest.size() > keep) m_heaviest.pop_back();
  }
}

void Generation_Probe::RecordPoint(const Vec4D *moms, size_t n, double ps_weight)
{
  if (!m_on) return;
  m_lastmoms.assign(moms, moms + n);
  if (std::isnan(ps_weight) || std::isinf(ps_weight)) DumpPoint("ps_weight_not_finite", ps_weight, 0.);
}

/*
  Prints the point in the frame it was generated in (the lab for YFS ISR) and boosted to the
  rest frame of the two incoming momenta: each leg's m^2, and for each pair 2 p_i.p_j from the
  dot product and from the difference (p_i + p_j)^2 - p_i^2 - p_j^2, the form a propagator takes.
  A frame-dependent difference shows precision lost to the boost.
*/
void Generation_Probe::DumpPoint(const std::string &reason, double ps_weight, double born)
{
  if (m_ndumps >= s_max_dumps || m_lastmoms.size() < 3) return;
  ++m_ndumps;
  const int pid(static_cast<int>(getpid()));
  std::ofstream out("genprobe_points_" + std::to_string(pid) + ".txt", std::ios::app);
  out.precision(12);
  out << "@@@ GENPOINT pid " << pid << " " << reason << " v " << m_v << " channel " << m_channel
      << " ps " << ps_weight << " born " << born << "\n";
  std::vector<Vec4D> cm(m_lastmoms);
  Poincare boost(m_lastmoms[0] + m_lastmoms[1]);
  for (Vec4D &p : cm) boost.Boost(p);
  for (size_t i(0); i < m_lastmoms.size(); ++i)
    out << "  leg " << i << " lab " << m_lastmoms[i] << " m2_lab " << m_lastmoms[i].Abs2()
        << " m2_cm " << cm[i].Abs2() << "\n";
  for (size_t i(0); i < m_lastmoms.size(); ++i)
    for (size_t j(i + 1); j < m_lastmoms.size(); ++j) {
      const Vec4D &a(m_lastmoms[i]), &b(m_lastmoms[j]), &ac(cm[i]), &bc(cm[j]);
      out << "  pair " << i << j << " 2pp_lab " << 2.*(a*b)
          << " diff_lab " << (a + b).Abs2() - a.Abs2() - b.Abs2()
          << " 2pp_cm " << 2.*(ac*bc)
          << " diff_cm " << (ac + bc).Abs2() - ac.Abs2() - bc.Abs2() << "\n";
    }
}

Generation_Probe::~Generation_Probe()
{
  if (!m_on) return;
  // one file per process: MPI ranks would interleave their stderr lines
  const int pid(static_cast<int>(getpid()));
  std::ofstream out("genprobe_" + std::to_string(pid) + ".txt");
  for (size_t s(0); s < m_count.size(); ++s)
    for (size_t d(0); d < m_count[s].size(); ++d) {
      out << "@@@ GENPROBE pid " << pid << " count " << StageName(s) << " " << DirectionName(d);
      for (double c : m_count[s][d]) out << " " << c;
      out << "\n";
      if (s >= static_cast<size_t>(Stage::ps_weight)) {
        out << "@@@ GENPROBE pid " << pid << " sumw " << StageName(s) << " " << DirectionName(d);
        for (double w : m_sumw[s][d]) out << " " << w;
        out << "\n";
      }
    }
  for (size_t c(0); c < m_channel_names.size(); ++c) {
    out << "@@@ GENPROBE pid " << pid << " channel " << c << " " << m_channel_names[c] << " counts";
    for (double n : m_channel_count[c]) out << " " << n;
    out << " sumw_yfs " << m_channel_sumw[c][static_cast<size_t>(Stage::yfs_weight)] << "\n";
  }
  for (const Heavy &h : m_heaviest)
    out << "@@@ GENPROBE pid " << pid << " heavy " << h.w << " v " << h.v << " dir "
        << DirectionName(static_cast<size_t>(h.direction)) << " channel " << h.channel
        << " ps " << h.ps << " yfs " << h.yfs << " born " << h.born << "\n";
}
