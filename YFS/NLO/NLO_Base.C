#include "YFS/NLO/NLO_Base.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/My_MPI.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Phys/Flavour.H"
#include "METOOLS/Main/Spin_Structure.H"
#include "MODEL/Main/Model_Base.H"
#include "MODEL/Main/Running_AlphaQED.H"
#include "PHASIC++/Process/Process_Base.H"
#include "PHASIC++/Selectors/Combined_Selector.H"
#include "YFS/NLO/NLO_Base_Internal.H"
#include "YFS/NLO/Photon_Counterterm.H"
#include "YFS/NLO/Virtual.H"
#include "YFS/NLO/VirtualVirtual.H"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

using namespace YFS;
using namespace MODEL;
using namespace ATOOLS;
using namespace std;



NLO_Base::NLO_Base() {
  p_yfsFormFact = std::make_unique<YFS::YFS_Form_Factor>();
  p_nlodipoles = std::make_unique<YFS::Define_Dipoles>();
  m_evts = 0;
  m_realtool = 0;
  m_realvirt = 0;
  m_looptool = 0;
  m_rrtool = 0;
  m_vvtool = 0;
  m_zeroRV = 0;
  m_zeroRR = 0;
  m_nonZeroRR = 0;
  m_zeroV = 0;
  m_nonZeroRV=0;
  m_real_hard1 = 0.;
  m_rv_hard1 = 0.;
  m_rr_hard2 = 0.;
  m_real_hard2 = 0.;
  m_rv_hard2 = 0.;
  m_zero_real_amp = 0;
  m_softRV = 0;
  m_softRR = 0;
  ReadNLOSettings();
  InitBeta02();
  if (m_check_poles == 1) {
    if (!ATOOLS::DirectoryExists(m_debugDIR_NLO))
      ATOOLS::MakeDir(m_debugDIR_NLO);
    m_histograms1d["SinglePoleCD"] = std::make_unique<Histogram>(0, 0, 25, 25);
    m_histograms1d["OneLoopEpsLP"] = std::make_unique<Histogram>(0, -1.5, -0.5, 50);
    m_histograms1d["OneLoopEpsYFS"] = std::make_unique<Histogram>(0, -1.5, -0.5, 50);
    m_histograms1d["relativediff"] = std::make_unique<Histogram>(0, -20., -5.0, 50);
  }
}

void NLO_Base::ReadNLOSettings()
{
  Scoped_Settings yfs(Settings::GetMainSettings()["YFS"]);
  Scoped_Settings acraic(Settings::GetMainSettings()["ACRAIC"]);
  m_realcombine = yfs["REAL_COMBINE"].SetDefault(realcombine::product).Get<realcombine::code>();
  m_photonemin = yfs["NLO_PHOTON_EMIN"].SetDefault(0.0).Get<double>();
  m_sub8fsrlegs = yfs["SUB8_FSR_LEGS"].SetDefault(sub8fsrlegs::point_density)
                  .Get<sub8fsrlegs::code>();
  m_sub8y0 = yfs["SUB8_Y0"].SetDefault(0.01).Get<double>();
  m_vcheck = yfs["VIRTUAL_CHECK"].SetDefault(false).Get<bool>();
  m_vcheckabove = yfs["VIRTUAL_CHECK_ABOVE"].SetDefault(0.).Get<double>();
  m_vchecktol = yfs["VIRTUAL_CHECK_TOL"].SetDefault(1e-2).Get<double>();
  m_vrmin = yfs["VIRTUAL_RMIN"].SetDefault(0.).Get<double>();
  m_vfraction = yfs["VIRTUAL_FRACTION"].SetDefault(1.).Get<double>();
  if (!(m_vfraction > 0.) || m_vfraction > 1.)
    THROW(fatal_error, "YFS: VIRTUAL_FRACTION must be in (0, 1].");
  m_vfracv0fixed = yfs["VIRTUAL_FRACTION_V0"].IsSetExplicitly();
  m_vfracv0 = yfs["VIRTUAL_FRACTION_V0"].SetDefault(0.).Get<double>();
  m_rvfraction = RealVirtualFraction();
  m_tnpifi = m_useacraic
    && acraic["TNP_STREAMS"].SetDefault(false).Get<bool>()
    && acraic["TNP_IFI"].SetDefault(true).Get<bool>()
    // TNP_IFI_SPLIT line takes the virtual as even: no mirrored loop
    && acraic["TNP_IFI_SPLIT"].SetDefault(tnpifisplit::stage)
       .Get<tnpifisplit::code>() != tnpifisplit::line;
  m_acraicrv = acraic["REAL_VIRTUAL"].SetDefault(acraicrv::automatic).Get<acraicrv::code>();
  m_virthelminborn = acraic["VIRT_HEL_MINBORN"].SetDefault(1e-3).Get<double>();
  m_hybridisrrmin = acraic["HYBRID_ISR_RMIN"].SetDefault(-1.).Get<double>();
  m_rvloopcheckangle = yfs["RV_LOOP_CHECK_ANGLE"].SetDefault(1e-4).Get<double>();
  m_rvloopchecktol = yfs["RV_LOOP_CHECK_TOL"].SetDefault(1e-3).Get<double>();
  m_rvbeamcone = yfs["RV_BEAM_CONE"].SetDefault(-1.).Get<double>();
  m_rvpoletol = yfs["RV_POLE_TOL"].SetDefault(0.).Get<double>();
  m_rvntsxcut = yfs["RV_NEXT_TO_SOFT_XCUT"].Get<double>();
  m_rvntsvmin = yfs["RV_NEXT_TO_SOFT_VMIN"].Get<double>();
  m_rvphotonct = yfs["RV_PHOTON_CT"].SetDefault(rvphotonct::analytic).Get<rvphotonct::code>();
  m_loopbetaxcut = acraic["LOOP_BETA_XCUT"].SetDefault(-1.).Get<double>();
  // ACRAIC uses a pair only above BETA2_XCUT (its tree beta_2)
  m_loopbetaxcut = Max(m_loopbetaxcut, acraic["BETA2_XCUT"].SetDefault(0.05).Get<double>());
  m_loopsoftfloor = yfs["LOOP_SOFT_FLOOR"].SetDefault(1e-4).Get<double>();
  m_b02powercut = yfs["BETA0_2_DIPHOTON_POWER_CUT"].SetDefault(1e-3).Get<double>();
}

void NLO_Base::SetS(const double s) {
  YFS_Base::SetS(s);
  p_nlodipoles->SetS(s);
  p_yfsFormFact->SetS(s);
}

NLO_Base::~NLO_Base() {
  WriteHistograms();
  ReportBeta02();
  ReportVirtualIFOdd();
  if (p_virt && p_virt->p_massif) p_virt->p_massif->Report();
  if (p_realvirt && p_realvirt->p_massif) p_realvirt->p_massif->Report();
  msg_Debugging()<<"Total zero V: "<<m_zeroV<<std::endl;
  msg_Debugging()<<"Total zero RV: "<<m_zeroRV<<std::endl;
  msg_Debugging()<<"Total zero RR: "<<m_zeroRR<<std::endl;
  msg_Debugging()<<"Total non-zero RR: "<<m_nonZeroRR<<std::endl;
  msg_Debugging()<<"Total non-zero RV: "<<m_nonZeroRV<<std::endl;
#ifdef USING__MPI
  if (mpi->Size() > 1) {
    int gbuf[2] = {m_softRV, m_softRR};
    mpi->Allreduce(gbuf, 2, MPI_INT, MPI_SUM);
    m_softRV = gbuf[0];
    m_softRR = gbuf[1];
  }
#endif
  msg_Debugging()<<"Total soft RV skipped: "<<m_softRV<<std::endl;
  if (m_realvirt) {
#ifdef USING__MPI
    if (mpi->Size() > 1) {
      int rb[2] = {m_rvPoleFail, m_rvNoVirt};
      mpi->Allreduce(rb, 2, MPI_INT, MPI_SUM);
      m_rvPoleFail = rb[0];
      m_rvNoVirt = rb[1];
    }
#endif
    msg_Debugging()<<"YFS real-virtual: pole mismatches > 1e-6: "<<m_rvPoleFail
             <<", photons without a Born virtual: "<<m_rvNoVirt<<std::endl;
    msg_Debugging()<<"YFS real-virtual (this rank): two-frame checks "<<m_rvLoopChecked
             <<", dropped as unstable "<<m_rvLoopUnstable
             <<", skipped in the beam cone (RV_BEAM_CONE) "<<m_rvBeamCone
             <<", initial-state photons skipped (REAL_VIRTUAL hybrid) "<<m_rvIsrSkipped
             <<", dropped for unmatched poles "<<m_rvPoleVeto<<std::endl;
  }
  if (m_lnh_n + m_lnh_fail > 0)
    msg_Debugging()<<"ACRAIC: LOOP_BETA_MAX (this rank): photon-pair records "<<m_lnh_n
             <<", failed "<<m_lnh_fail<<" (of these: in RV_BEAM_CONE "<<m_lnh_cone
             <<", unstable in two frames "<<m_lnh_unstable<<" of "<<m_lnh_checked
             <<" checked); pole mismatches "<<m_lnh_polefail<<", helicities on the "
             <<"averaged fallback "<<m_lnh_nfall<<"; (n+2)-point identity residual mean "
             <<(m_lnh_n > 0 ? m_lnh_res_sum/m_lnh_n : 0.)<<" max "<<m_lnh_res_max<<std::endl;
  ReportVirtualCheck();
  msg_Debugging()<<"Total soft RR pairs skipped: "<<m_softRR<<std::endl;
  msg_Debugging()<<"Total zero real amplitudes: "<<m_zero_real_amp<<std::endl;
  msg_Debugging()<<"Total events : "<<m_evts<<std::endl;
  ReportLoopHelicity();
  ReportRealVirtualHelicity();
  ReportVVPoles();
}

void NLO_Base::SetProviders(YFS::Virtual *virt, YFS::Real *real,
                            YFS::RealVirtual *realvirt, YFS::RealReal *realreal,
                            YFS::VirtualVirtual *vv) {
  p_virt     = virt;
  if (p_virt)
    p_virt->SetAlignmentSource([this](const Vec4D_Vector &p, double &x) {
      return CurrentAlignment(p, x); });
  p_real     = real;
  p_realvirt = realvirt;
  p_realreal = realreal;
  p_vv       = vv;
  m_looptool = (p_virt     != NULL);
  m_realtool = (p_real     != NULL);
  m_realvirt = (p_realvirt != NULL);
  m_rrtool   = (p_realreal != NULL);
  m_vvtool   = (p_vv       != NULL);
}

void NLO_Base::Init(Flavour_Vector &flavs, Vec4D_Vector &plab,
                    Vec4D_Vector &born) {
  m_rawbeta.clear();
  m_flavs = flavs;
  m_plab = plab;
  m_bornMomenta = born;
}

// ======================================================================
//  General-n real corrections: one subset recursion for every multiplicity
// ======================================================================

YFS::Real_Correction *NLO_Base::RealProvider(size_t nphotons) const
{
  if (nphotons == 1) return p_real;
  if (nphotons == 2) return p_realreal;
  if (nphotons < m_realprov.size()) return m_realprov[nphotons];
  return NULL;
}

void NLO_Base::SetRealProvider(size_t nphotons, YFS::Real_Correction *prov)
{
  if (m_realprov.size() <= nphotons) m_realprov.resize(nphotons+1, NULL);
  m_realprov[nphotons] = prov;
}

YFS::RealVirtual *NLO_Base::RealVirtualProvider(size_t nphotons) const
{
  if (nphotons == 1) return p_realvirt;
  if (nphotons < m_rvprov.size()) return m_rvprov[nphotons];
  return NULL;
}

void NLO_Base::SetRealVirtualProvider(size_t nphotons, YFS::RealVirtual *prov)
{
  if (m_rvprov.size() <= nphotons) m_rvprov.resize(nphotons+1, NULL);
  m_rvprov[nphotons] = prov;
}

size_t NLO_Base::RequestedMaxLoopPhotons()
{
  ATOOLS::Settings &s(ATOOLS::Settings::GetMainSettings());
  if (!s["YFS"]["ACRAIC"].SetDefault(true).Get<bool>()
      || s["ACRAIC"]["ORDER"].SetDefault(1).Get<int>() != 2) return 1;
  const int n(s["ACRAIC"]["LOOP_BETA_MAX"].SetDefault(1).Get<int>());
  return n < 1 ? 1 : (size_t)n;
}

size_t NLO_Base::MaxRealPhotons() const
{
  size_t n(0);
  if (p_real)     n = 1;
  if (p_realreal) n = 2;
  for (size_t i(m_realprov.size()); i-- > 3; )
    if (m_realprov[i] != NULL) { n = Max(n, i); break; }
  return n;
}

size_t NLO_Base::RequestedMaxRealPhotons()
{
  const int n(ATOOLS::Settings::GetMainSettings()["YFS"]["NLO_MAX_PHOTONS"]
              .SetDefault(2).Get<int>());
  return n < 1 ? 1 : (size_t)n;
}

size_t NLO_Base::RequestedMaxProviderPhotons()
{
  ATOOLS::Settings &s(ATOOLS::Settings::GetMainSettings());
  size_t n(RequestedMaxRealPhotons());
  if (s["YFS"]["ACRAIC"].SetDefault(true).Get<bool>()
      && s["ACRAIC"]["ORDER"].SetDefault(1).Get<int>() == 2) {
    const int t(s["ACRAIC"]["TREE_BETA_MAX"].SetDefault(-1).Get<int>());
    if (t > (int)n) n = (size_t)t;
  }
  return n;
}

bool NLO_Base::AcraicNeedsRealReal()
{
  ATOOLS::Settings &s(ATOOLS::Settings::GetMainSettings());
  if (!s["YFS"]["ACRAIC"].SetDefault(true).Get<bool>()
      || s["ACRAIC"]["ORDER"].SetDefault(1).Get<int>() != 2) return false;
  const int t(s["ACRAIC"]["TREE_BETA_MAX"].SetDefault(-1).Get<int>());
  return t < 0 || t >= 2;
}
