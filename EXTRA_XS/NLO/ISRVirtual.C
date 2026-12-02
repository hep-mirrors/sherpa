#include "ATOOLS/Org/CXXFLAGS_PACKAGES.H"

#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "MODEL/Main/Model_Base.H"
#include "PHASIC++/Process/Process_Info.H"
#include "PHASIC++/Process/Virtual_ME2_Base.H"
#include "YFS/Main/YFS_Base.H"

#ifdef USING__LOOPTOOLS
#include "clooptools.h"
#include "EXTRA_XS/NLO/ISRDelta.H"
#endif

using namespace PHASIC;
using namespace ATOOLS;

namespace EXTRAXS {

  /*!
    One-loop photonic ISR virtual of l+ l- -> X for any final state X,
    relative to the Born: the lepton vertex with its on-shell counterterm,
    exact lepton mass. Selected by Loop_Generator: ISR.

    The vertex between on-shell spinors is a gamma^mu + c (p_l- - p_l+)^mu. The
    a term multiplies the Born. The c (Pauli) term depends on the hadronic
    current J only through x = |n.J|^2/|J|^2 in the l+ l- rest frame, n the
    beam direction, summed over the final-state spins. YFS supplies x for every
    event from probe evaluations of the Born (NLO_Base::CurrentAlignment).

    Complete at O(alpha) for YFS: MODE ISR, and for MODE ISRFSR when X is
    neutral. A charged X needs its FSR and initial-final loops (the channel
    providers under Loop_Generator: Internal).
  */
  class ISRVirtual: public Virtual_ME2_Base {
    double m_ml, m_photonmass, m_x;
    bool m_xset;
    int m_check_poles;
  public:
    ISRVirtual(const Process_Info& pi, const Flavour_Vector& flavs);
    bool NeedsCurrentAlignment() const { return true; }
    void SetCurrentAlignment(const double x) { m_x = x; m_xset = true; }
    void Calc(const Vec4D_Vector& momenta);
  };

} // namespace EXTRAXS

using namespace EXTRAXS;

namespace {

  bool IsChargedLepton(const Flavour& f)
  {
    return f.Kfcode() == kf_e || f.Kfcode() == kf_mu || f.Kfcode() == kf_tau;
  }
} // namespace

ISRVirtual::ISRVirtual(const Process_Info& pi, const Flavour_Vector& flavs)
    : Virtual_ME2_Base(pi, flavs), m_x(0.), m_xset(false)
{
#ifdef USING__LOOPTOOLS
  static bool ltready(false);
  if (!ltready) {
    ltini();
    setcmpbits(64);
    ltready = true;
  }
#endif
  m_ml = flavs[0].Mass();
  if (m_ml <= 0.)
    THROW(fatal_error, "Loop_Generator ISR has the exact lepton mass; make the beams "
                       "massive (PARTICLE_DATA: " + ToString(flavs[0].Kfcode()) +
                       ": {Massive: 1}).");
  m_mode = 0; // YFS reads ME_Finite() and multiplies by the Born
  m_IRscale = 1.;
  m_UVscale = 1.;
  Scoped_Settings s{Settings::GetMainSettings()["YFS"]};
  m_photonmass = s["PHOTON_MASS"].Get<double>();
  if (s["Dim_Reg"].Get<bool>()) m_photonmass = 0.;
  m_check_poles = s["CHECK_POLES"].Get<int>();
  const YFS::yfsmode::code mode(s["MODE"].Get<YFS::yfsmode::code>());
  bool chargedout(false);
  for (size_t i(2); i < flavs.size(); ++i)
    if (flavs[i].Charge() != 0.) chargedout = true;
  if (mode == YFS::yfsmode::fsr)
    THROW(fatal_error, "Loop_Generator ISR is the initial-state vertex only; YFS: MODE FSR "
                       "has no initial-state dipoles to cancel it.");
  if (mode == YFS::yfsmode::isrfsr && chargedout)
    THROW(fatal_error, "Loop_Generator ISR with YFS: MODE ISRFSR and a charged final state "
                       "misses the final-state and initial-final loops. Use MODE ISR, or "
                       "the channel's own provider (Loop_Generator: Internal).");
  msg_Info() << "ISRVirtual: one-loop ISR (lepton vertex, exact mass) for "
             << flavs[0] << " " << flavs[1] << " ->";
  for (size_t i(2); i < flavs.size(); ++i) msg_Info() << " " << flavs[i];
  msg_Info() << ", Pauli term at each event's x = |n.J|^2/|J|^2 from the Born." << std::endl;
}

void ISRVirtual::Calc(const Vec4D_Vector& momenta)
{
#ifdef USING__LOOPTOOLS
  const double alpha(MODEL::s_model->ScalarConstant("alpha_QED"));
  const double tofinite(2. * M_PI / alpha);
  const double lam2(m_photonmass > 0. ? sqr(m_photonmass) : 0.);
  const bool wantpoles(m_check_poles == 1 && lam2 == 0.);
  const double s((momenta[0] + momenta[1]).Abs2());
  if (!m_xset)
    THROW(fatal_error, "ISRVirtual needs the Born current's alignment x for this event; "
                       "it is supplied by YFS (NLO_Base::CurrentAlignment).");
  m_xset = false;
  const std::pair<double, double> d(ISRDELTA::DeltaISR(s, m_x, alpha, m_ml, lam2, wantpoles));
  m_res.Finite() = tofinite * d.first;
  m_res.IR() = wantpoles ? tofinite * d.second : 0.;
  m_res.IR2() = 0.; // massive leptons: soft pole only
#else
  THROW(fatal_error, "unreachable: the getter throws without LoopTools");
#endif
}

DECLARE_VIRTUALME2_GETTER(EXTRAXS::ISRVirtual, "ISRVirtual")
Virtual_ME2_Base*
ATOOLS::Getter<PHASIC::Virtual_ME2_Base, PHASIC::Process_Info,
               EXTRAXS::ISRVirtual>::operator()(const Process_Info& pi) const
{
  if (pi.m_loopgenerator != "ISR") return NULL;
  if (pi.m_ii.NExternal() != 2) return NULL;
  if (pi.m_fi.m_nlotype == nlo_type::rvirt) return NULL;
  const Flavour_Vector fl(pi.ExtractFlavours());
  if (!IsChargedLepton(fl[0]) || fl[1] != fl[0].Bar())
    THROW(fatal_error, "Loop_Generator ISR needs a charged lepton pair in the initial state.");
#ifdef USING__LOOPTOOLS
  return new ISRVirtual(pi, fl);
#else
  static bool warned(false);
  if (!warned) {
    warned = true;
    msg_Error() << "WARNING: Loop_Generator ISR needs LoopTools, which this Sherpa "
                << "was built without (-DSHERPA_ENABLE_LOOPTOOLS=ON); no ISR "
                << "virtual is provided." << std::endl;
  }
  return NULL;
#endif
}
