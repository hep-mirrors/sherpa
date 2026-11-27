#include "YFS/NLO/NC_Weak.H"

#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Scoped_Settings.H"

#include <cmath>

#ifdef YFS_WEAK_LOOPTOOLS
#define EQWEAK_LOOPTOOLS
#include "YFS/NLO/EqWeak.H"
#endif

using namespace ATOOLS;
using namespace YFS;

namespace {
  bool IsChargedLepton(const Flavour &f)
  {
    return f.Kfcode() == kf_e;
  }

  bool IsWeakQuark(const Flavour &f)
  {
    return f.IsQuark() && f.Kfcode() >= kf_d && f.Kfcode() <= kf_b;
  }
}

bool NC_Weak::Available()
{
#ifdef YFS_WEAK_LOOPTOOLS
  return true;
#else
  return false;
#endif
}

bool NC_Weak::Applies(const Flavour_Vector &fl, size_t lep, size_t had)
{
  if (fl.size() != 4) return false;
  const Flavour &l(fl[lep]), &q(fl[had]);
  if (!IsChargedLepton(l) || !IsWeakQuark(q)) return false;
  // the outgoing legs are the same lepton and the same parton, in either order
  return (fl[2] == l && fl[3] == q) || (fl[2] == q && fl[3] == l);
}

NC_Weak::NC_Weak():
  m_mz(Flavour(kf_Z).Mass()), m_mw(Flavour(kf_Wplus).Mass()),
  m_mh(Flavour(kf_h0).Mass()), m_mt(Flavour(kf_t).Mass()),
  m_mb(Flavour(kf_b).Mass(true))
{
  if (!Available())
    THROW(fatal_error, "YFS: WEAK_WEIGHT needs Sherpa built with "
          "SHERPA_ENABLE_YFS_WEAK=ON (LoopTools, YFS_WEAK_LOOPTOOLS_DIR).");
  const double gf(Settings::GetMainSettings()["GF"].Get<double>());
  m_alpha = std::sqrt(2.) * gf * m_mw * m_mw * (1. - sqr(m_mw / m_mz)) / M_PI;
#ifdef YFS_WEAK_LOOPTOOLS
  ltini();
#endif
  msg_Info() << "YFS: weak one-loop weight YFS.WEAK for l q -> l q, G_mu scheme,"
             << " 1/alpha_Gmu = " << 1. / m_alpha << ", MZ = " << m_mz
             << ", MW = " << m_mw << ", MH = " << m_mh << ", mt = " << m_mt
             << ", mb (closed loops) = " << m_mb << "." << std::endl;
}

#ifdef YFS_WEAK_LOOPTOOLS
namespace {
  EQWEAK::Params WeakParams(double mz, double mw, double mh, double mt, double mb)
  {
    EQWEAK::Params p;
    p.MZ = mz;
    p.MW = mw;
    p.MH = mh;
    p.MT = mt;
    p.MB = mb;
    return p;
  }
}

void NC_Weak::FillMasters(double s, double t)
{
  const EQWEAK::Kin k(s, t, WeakParams(m_mz, m_mw, m_mh, m_mt, m_mb));
  m_masters.resize(EQWEAK::NMASTER);
  m_masters_uv.resize(EQWEAK::NMASTER);
  // mu^2 = s, as EQWEAK::Evaluate; the result is mu independent
  EQWEAK::Masters(k, s, m_masters.data(), m_masters_uv.data());
  m_cache_deltar = 4. * M_PI * m_alpha
    * EQWEAK::DeltaRUnit(k, m_masters.data(), m_masters_uv.data());
  m_cache_s = s;
  m_cache_t = t;
}
#else
void NC_Weak::FillMasters(double, double) {}
#endif

double NC_Weak::Delta(const Flavour &lepton, const Flavour &parton,
                      const Vec4D &pin, const Vec4D &pq, const Vec4D &pout)
{
#ifdef YFS_WEAK_LOOPTOOLS
  // massless external kinematics: s + t + u = 0
  const double s(2. * pin * pq), t((pin - pout).Abs2());
  if (!(s > 0.) || !(t < 0.) || -t > s) return 0.;
  if (s != m_cache_s || t != m_cache_t) FillMasters(s, t);
  const EQWEAK::Kin k(s, t, WeakParams(m_mz, m_mw, m_mh, m_mt, m_mb));
  const EQWEAK::AmpFunction amp(EQWEAK::ChannelAmplitude(int(long(lepton)),
                                                         int(long(parton))));
  EQWEAK::CX c0[4], c1[3][4];
  double w[4];
  amp(k, m_masters.data(), m_masters_uv.data(), c0, w, c1);
  // as EQWEAK::Evaluate: helicity sum over the four chirality pairs
  double born(0.), virt(0.);
  for (int j(0); j < 4; ++j) {
    born += w[j] * std::norm(c0[j]);
    virt += w[j] * 2. * std::real(std::conj(c0[j]) * c1[0][j]);
  }
  const double delta_alpha0(4. * M_PI * m_alpha * virt / born);
  const double delta_gmu(delta_alpha0 - 2. * m_cache_deltar);
  return std::isfinite(delta_gmu) ? delta_gmu : 0.;
#else
  return 0.;
#endif
}
