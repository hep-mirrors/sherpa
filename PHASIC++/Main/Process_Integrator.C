#include "PHASIC++/Main/Process_Integrator.H"

#include "PHASIC++/Process/Process_Base.H"
#include "PHASIC++/Main/Phase_Space_Handler.H"
#include "PHASIC++/Main/Color_Integrator.H"
#include "PHASIC++/Main/Event_Reader.H"
#include "PHASIC++/Main/Helicity_Integrator.H"
#include "PHASIC++/Main/Timing_Statistics.H"
#include "PHASIC++/Process/ME_Generator_Base.H"
#include "PHASIC++/Channels/Multi_Channel.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Shell_Tools.H"
#include "ATOOLS/Org/My_MPI.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include <algorithm>
#include <limits>
#include <stdio.h>
#include <string.h>
#include <errno.h>

using namespace PHASIC;
using namespace ATOOLS;

double Process_Integrator::SumPerSumEnh() const
{
  return m_ssumenh!=0. ? m_ssum/m_ssumenh : 1.;
}

double Process_Integrator::DivEnhAbsPerEnhAbs() const
{
  return m_ssumenhabs>0. ? m_ssumdivenhabs/m_ssumenhabs : SqrPerEnhSqr();
}

double Process_Integrator::SqrPerEnhSqr() const
{
  return m_ssumenhsqr>0. ? m_ssumsqr/m_ssumenhsqr : 1.;
}

void Process_Integrator::Group_Stats::AddSubprocess
(const double selw_cut_i, const double selw_acc_i, const double xsec_i,
 const double kish_i, const double xsec_unenh_i, const double effevperev_unenh_i)
{
  selw_cut+=selw_cut_i;
  selw_acc+=selw_acc_i;
  xsec+=xsec_i;
  kish+=kish_i;
  xsec_unenh+=xsec_unenh_i;
  if (xsec_unenh_i!=0.)
    kish_unenh+=sqr(xsec_unenh_i)/(effevperev_unenh_i*selw_acc_i);
}

double Process_Integrator::Group_Stats::Efficiency() const
{
  return selw_cut!=0. ? selw_acc/selw_cut : 0.;
}

double Process_Integrator::Group_Stats::EffEvPerEv() const
{
  return selw_acc*kish!=0. ? sqr(xsec)/(selw_acc*kish) : 0.;
}

double Process_Integrator::Group_Stats::UnenhancedEffEvPerEv() const
{
  return selw_acc!=0. && kish_unenh!=0. ? sqr(xsec_unenh)/(selw_acc*kish_unenh) : 0.;
}

// weight-histogram bins per 10 decades (IB_WHBINS)
static int s_whbins(100);
static int s_genresdir(0);

size_t Process_Integrator::s_nautomaxeps[2]={0,0};

Process_Integrator::Process_Integrator(Process_Base *const proc):
  p_proc(proc), p_pshandler(NULL),
  p_beamhandler(NULL), p_isrhandler(NULL),
  m_nin(0), m_nout(0), m_smode(0), m_swmode(0),
  m_threshold(0.), m_enhancefac(1.0), m_maxeps(0.0), m_rsfac(1.0),
  m_n(0), m_itmin(0), m_itmax(1000000), m_max(0.), m_weightmax(0.), m_totalxs(0.),
  m_totalsum (0.), m_totalsumsqr(0.), m_totalerr(0.), m_ssum(0.), m_ssumenh(0.),
  m_ssumenhabs(0.), m_ssumsqr(0.), m_ssumenhsqr(0.), m_smax(0.), m_ssigma2(0.), m_wmin(0.),
  m_ssumdivenhabs(0.),
  m_mssum(0.), m_mssumsqr(0.), m_mssumenh(0.), m_mssumenhabs(0.), m_mssumenhsqr(0.),
  m_msn(0.), m_msncut(0.), m_mssumdivenhabs(0.), m_sn(0), m_sncut(0), m_son(1),
  m_external_selectionweight(-1), // -1: not set
  m_writeout(false),
  p_whisto_pos(NULL),
  p_whisto_neg(NULL)
{
  m_colorscheme=cls::sum;
  m_helicityscheme=hls::sum;
}

bool Process_Integrator::Initialize
(BEAM::Beam_Spectra_Handler *const beamhandler,
 PDF::ISR_Handler *const isrhandler,
 YFS::YFS_Handler *const yfshandler)
{
  Settings& s = Settings::GetMainSettings();
  m_nin=p_proc->NIn();
  m_nout=p_proc->NOut();
  p_momenta.resize(m_nin+m_nout);
  p_beamhandler=beamhandler;
  p_isrhandler=isrhandler;
  p_yfshandler=yfshandler;
  // the overweight is capped at OVERWEIGHT_THRESHOLD, see GetMaxEps()
  m_ovwth = s["OVERWEIGHT_THRESHOLD"].SetDefault(1e12).Get<double>();
  m_swmode=s["SELECTION_WEIGHT_MODE"].SetDefault(0).Get<int>();
  if (m_swmode>3)
    THROW(fatal_error,"SELECTION_WEIGHT_MODE must be 0, 1, 2 or 3.");
  m_automaxeps=s["AUTO_MAX_EPSILON"].SetDefault(false).Get<bool>();
  static bool minit(false);
  if (!minit) {
    // weight histo bin number
    s_whbins = s["IB_WHBINS"].SetDefault(100).Get<int>();
    minit=true;
  }
  return true;
}

Process_Integrator::~Process_Integrator()
{
  if (p_whisto_pos!=NULL) delete p_whisto_pos;
  if (p_whisto_neg!=NULL) delete p_whisto_neg;
}

// Mode 3 has the alpha dependence of mode 0 (p=1/2), see Process_Integrator.H.
double Process_Integrator::SelectionAlphaExponent(const size_t swmode)
{
  return (swmode==0 || swmode==3) ? 0.5 : (swmode==1 ? 0. : 1.);
}

// The powers of alpha for the exponents of SelectionAlphaExponent(), written out
// without pow(): exact, and for mode 0 identical to sqrt().
double Process_Integrator::SelectionAlphaPower(const double alpha, const size_t swmode)
{
  switch (swmode) {
  case 0: case 3: return sqrt(alpha);
  case 1: return 1.;
  case 2: return alpha;
  }
  THROW(fatal_error,"SELECTION_WEIGHT_MODE must be 0, 1, 2 or 3.");
}

double Process_Integrator::SelectionKishPower(const double alpha, const size_t swmode)
{
  switch (swmode) {
  case 0: case 3: return 1.;
  case 1: return 1./alpha;
  case 2: return alpha;
  }
  THROW(fatal_error,"SELECTION_WEIGHT_MODE must be 0, 1, 2 or 3.");
}

double Process_Integrator::SelectionWeight(const int mode) const
{
  if (p_proc->EventReader()) return m_max*m_enhancefac;
  if (!p_proc->IsGroup()) {
    //mode: weighted=0, unweighted=1, partially=2
    if (mode!=0) {
      if (m_external_selectionweight != -1) {
	return m_external_selectionweight;
      }
      // see m_selweight_xs in Process_Integrator.H
      if (m_effi < 0.) {
        THROW(critical_error, METHOD+"(): m_effi="+ToString(m_effi)+" (uninitialized sentinel) for '"
	      +p_proc->Name()+"'; SetUpEnhance may not have been called.");
      }
      if (m_effi == 0. || m_selweight_xs == 0.) return 0.;
      double selweight = m_selweight_xs / m_effi;
      // SELECTION_WEIGHT_MODE 1 and 2: rescale to |<w>_cut|/alpha^p, using
      // m_selweight_xs*sqrt(m_effevperev) = |<w>_cut|. For mode 2 this diverges when
      // positive and negative weights cancel; alpha=0 (exact cancellation) is
      // excluded from the selection.
      if (m_swmode==1 || m_swmode==2) {
        if (m_effevperev <= 0.) return 0.;
        selweight *= sqrt(m_effevperev)/SelectionAlphaPower(m_effevperev,m_swmode);
      }
      // SELECTION_WEIGHT_MODE 3: the selection weight of mode 0 per trial,
      // |sigma|/(eff*sqrt(alpha)), times sqrt(eff/t) gives the time-optimal
      // |sigma|/sqrt(t*eff*alpha), with eff = m_effi*eps_cut the accepted events
      // per trial. Without any timing yet, that of mode 0.
      if (m_swmode==3 && Timing_Statistics::Instance().Timed()) {
        const double eff(m_effi*CutEfficiency()), t(TrialTime(eff));
        if (t>0.) selweight *= sqrt(eff/t);
      }
      return selweight * m_enhancefac;
    }
    // No points: never integrated (MC@NLO B and R processes) or reset by
    // SetTotal because the total is zero. -1 is only a non-zero placeholder
    // that cancels as -1/-1 in the event weight (MCatNLO_Process::OneEvent,
    // Matrix_Element_Handler).
    if (m_n+m_sn==0.0) return -1.0;
    if (m_totalxs==0.0) return 0.0;
    // SELECTION_WEIGHT_MODE, see SelectionAlphaExponent(): with the second moment
    // W2 = (N-1)*Var + sigma^2 ~ <w^2> and the Kish dilution alpha = sigma^2/W2 of
    // the weighted sample, w_sel = |sigma|/alpha^p is
    //   0: sqrt(W2), optimal variance reduction a la Kleiss multi-channel,
    //   1: |sigma|, sampling according to the cross section,
    //   2: W2/|sigma|, equal number of effective events per cross section,
    //   3: sqrt(W2/t), time-optimal with the time t per trial, in which a fraction
    //      eps_cut of the trials passes the cuts and is an event (mode 0 without
    //      any timing yet).
    // Modes 0 to 2 assume the same computational time per event for all processes.
    const double W2 = (m_n+m_sn-1) * sqr(TotalVar()) + sqr(TotalResult());
    double selweight;
    const double t(m_swmode==3 && Timing_Statistics::Instance().Timed() ? TrialTime(CutEfficiency()) : 0.);
    if (m_swmode==0 || (m_swmode==3 && !(t>0.))) selweight = sqrt(W2);
    else if (m_swmode==3) selweight = sqrt(W2/t);
    else if (m_swmode==1) selweight = dabs(m_totalxs);
    else {
      if (TotalResult()==0.0) return 0.0;
      selweight = W2/dabs(TotalResult());
    }
    return selweight*m_enhancefac;
  }
  double sw(0.0);
  for (size_t i(0);i<p_proc->Size();++i) {
    sw+=ATOOLS::Max((*p_proc)[i]->Integrator()->SelectionWeight(mode),0.0);
  }
  return sw;
}

double Process_Integrator::Sigma2() const
{ 
  Process_Integrator *p(p_proc->Parent()->Integrator());
  if (m_sn!=p->m_sn) {
    msg_Error()<<METHOD<<"(): Inconsistent summation for '"
	       <<p_proc->Name()<<"' \\in '"<<p->Process()->Name()
	       <<"', m_sn = "<<m_sn<<" vs. p->m_sn = "
	       <<p->m_sn<<"."<<std::endl;
    if (msg_LevelIsTracking()) DO_STACK_TRACE;
  }
  if (m_sn<2) return 0.0;
  return 1.0/
    ((p->m_ssumsqr/m_sn-sqr(p->m_ssum/m_sn))/(m_sn-1));
}

double Process_Integrator::TotalSigma2() const
{ 
  return m_ssigma2+Sigma2();
}

double Process_Integrator::TotalResult() const
{ 
  // Simple averaging mode: mean over all events accumulated so far across all cycles and the current step.
  // m_smode=0 is currently not changeable, the cases below are not used.
  if (m_smode==0) return m_n+m_sn?(m_totalsum+m_ssum)/(m_n+m_sn):0.0;
  // Inverse-variance-weighted mode, but no historical data yet (first cycle): use current step only.
  if (m_ssigma2==0.0) return m_sn?m_ssum/m_sn:0.0; 
  // Current step has fewer than 2 events, so Sigma2 is undefined: fall back to history-only estimate.
  if (m_sn<2) return m_ssigma2?m_totalsum/m_ssigma2:0.0; 
  double s2(Sigma2());
  return m_ssigma2+s2?(m_totalsum+s2*m_ssum/m_sn)/(m_ssigma2+s2):0.0;
}

std::vector<double> Process_Integrator::TotalEffiAndEffEvPerEv(bool unweighted) const
{
  std::vector<double> totaleffiandeffevperev(3,-1.0);
  if (p_proc->IsGroup()) {
    Group_Stats group;
    for (size_t i(0);i<p_proc->Size();++i) {
      const std::vector<double> proci_totaleffiandeffevperev = (*p_proc)[i]->Integrator()->TotalEffiAndEffEvPerEv(unweighted);
      const double proci_effevperev = proci_totaleffiandeffevperev[1];
      if (proci_effevperev==-1.0) {
        msg_Debugging()<<METHOD<<"(): no non-zero weight yet for "
                       <<(*p_proc)[i]->Name()<<", skipped.\n";
        continue;
      }
      const double proci_effi = proci_totaleffiandeffevperev[0];
      if (proci_effevperev == 0. || proci_effi == 0.) continue;
      const double proci_xsec = (*p_proc)[i]->Integrator()->GetSSumEnh()/m_sn;
      // Weight of the subprocess in the averages below: the number of trial points
      // that pass the cuts, i.e. its selection weight times its cut efficiency,
      //   w_sel,i * eps_cut,i = |<w>_all,i| / (eff_i * alpha_i^p),
      // with p set by SELECTION_WEIGHT_MODE (see SelectionAlphaExponent()), which is
      // why <w> is normalised to all trial points (m_sn) here and not to the
      // cut-passing ones. Accepted events per subprocess are then
      // N_i = eff_i * w_i ~ |sigma_i|/alpha_i^p and their Kish term
      // sigma_i^2/(alpha_i*N_i) = N_i*alpha_i^(2p-1), see Group_Stats.
      double proci_selw = dabs(proci_xsec)/SelectionAlphaPower(proci_effevperev,m_swmode)/proci_effi;
      double proci_nacc = proci_effi*proci_selw;
      double proci_kish = proci_nacc*SelectionKishPower(proci_effevperev,m_swmode);
      if (!unweighted) {
        // Weighted events (proci_effi=1): the selection weight |<w>_all|/alpha_all^p
        // uses the dilution of all trial points, alpha_all = eps_cut*alpha, including
        // those that fail the cuts, which are not generated. The generated events
        // are then N_i = eps_cut*|<w>_all|/(eps_cut*alpha)^p, which differs from
        // the |<w>_all|/alpha^p above by eps_cut^(1-p), i.e. between subprocesses
        // with different cut efficiencies.
        const double proci_epscut = (*p_proc)[i]->Integrator()->CutEfficiency();
        proci_nacc = proci_epscut*dabs(proci_xsec)
                     /SelectionAlphaPower(proci_epscut*proci_effevperev,m_swmode);
        proci_selw = proci_nacc;
        proci_kish = sqr(proci_xsec)/(proci_effevperev*proci_nacc);
      }
      const double proci_xsec_unenh = (*p_proc)[i]->Integrator()->GetSSum()/m_sn;
      const double proci_effevperev_unenh = proci_totaleffiandeffevperev[2];
      if (proci_xsec_unenh!=0. && proci_effevperev_unenh<=0.)
        THROW(critical_error, METHOD+"(): Neff/N of the unenhanced weights "
              +ToString(proci_effevperev_unenh)+" for '"+(*p_proc)[i]->Name()
              +"' with a cross section of its events.");
      group.AddSubprocess(proci_selw, proci_nacc, proci_xsec, proci_kish,
                          proci_xsec_unenh, proci_effevperev_unenh);
    }
    if (group.selw_cut!=0) {
      totaleffiandeffevperev[0] = group.Efficiency();
      totaleffiandeffevperev[1] = group.EffEvPerEv();
      totaleffiandeffevperev[2] = group.UnenhancedEffEvPerEv();
    }
    return totaleffiandeffevperev;
  }
  if (m_sncut == 0) return totaleffiandeffevperev;
  const double meanweight = m_ssumenh/m_sncut;
  const double meanabsweight = m_ssumenhabs/m_sncut;
  const double meansqrweight = m_ssumenhsqr/m_sncut;
  // [1] of the enhanced weights, [2] of the unenhanced weights, see SumPerSumEnh()
  if (unweighted) {
    totaleffiandeffevperev[0] = meanabsweight/m_smax;
    totaleffiandeffevperev[1] = pow(meanweight,2)/pow(meanabsweight,2);
    totaleffiandeffevperev[2] = totaleffiandeffevperev[1]*sqr(SumPerSumEnh())/DivEnhAbsPerEnhAbs();
  } else {
    totaleffiandeffevperev[0] = 1;
    totaleffiandeffevperev[1] = pow(meanweight,2)/meansqrweight;
    totaleffiandeffevperev[2] = sqr(m_ssum/m_sncut)/(m_ssumsqr/m_sncut);
  }
  return totaleffiandeffevperev;
}

double Process_Integrator::TotalVar() const
{
  if (m_nin==1 && m_nout==2) return 0.;
  if (m_smode==0) {
    if (m_n+m_sn<2) return TotalResult();
    return sqrt(dabs((m_totalsumsqr+m_ssumsqr)/(m_n+m_sn)
		 -sqr((m_totalsum+m_ssum)/(m_n+m_sn)))/(m_n+m_sn-1.0));
  }
  double s2(m_totalsumsqr);
  if (m_sn>1) {
    double vij2((m_sn-1)/
		dabs(m_ssumsqr/m_sn-sqr(m_ssum/m_sn)));
    s2+=sqr(Sigma2())/vij2;
  }
  if (s2<0.0) return 0.0;
  return sqrt(s2)/TotalSigma2();
}

void Process_Integrator::OptimizeSubResult(const double &s2)
{
  m_n+=m_sn;
  //only m_totalsum and m_totalsumsqr are needed accumulated over all optimisation cycles to get the final cross section result and error estimate.
  if (m_smode==0) {
    m_totalsum+=m_ssum;
    m_totalsumsqr+=m_ssumsqr;
  }
  else {
    double vij2((m_sn-1)/
		dabs(m_ssumsqr/m_sn-sqr(m_ssum/m_sn)));
    m_ssigma2+=s2; 
    m_totalsum+=s2*m_ssum/m_sn;
    m_totalsumsqr+=sqr(s2)/vij2;
  }
  m_ssum=m_ssumenh=m_ssumenhabs=m_ssumsqr=m_ssumenhsqr=m_ssumdivenhabs=0.0;
  m_sn=0;
  m_sncut=0;
  if (p_colint!=NULL) p_colint->Optimize();
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->OptimizeSubResult(s2);
}

void Process_Integrator::SetMomenta(const Vec4D_Vector &p)
{
  p_momenta=p;
  if (p_proc->Selected() && p_proc->Selected()!=p_proc)
    p_proc->Selected()->Integrator()->SetMomenta(p);
}

void Process_Integrator::SetMomenta(const Cluster_Amplitude &ampl)
{
  if (p_momenta.size()!=ampl.Legs().size()) {
    msg_Error()<<METHOD<<"("<<this<<"){\n  "
        <<"Cannot Set Momenta of Cluster_Amplitude "<<&ampl
        <<" because dimensions do not match.\n}\n";
    return;
  }
  for (size_t i(0);i<ampl.NIn();++i)
    p_momenta[i]=-ampl.Leg(i)->Mom();
  for (size_t i(ampl.NIn());i<p_momenta.size();++i)
    p_momenta[i]=ampl.Leg(i)->Mom();
  if (p_proc->Selected() && p_proc->Selected()!=p_proc)
    THROW(fatal_error,"Invalid function call");
}

void Process_Integrator::InitWeightHistogram()
{
  if (p_whisto_pos) {
    delete p_whisto_pos;
    p_whisto_pos=0;
  }
  if (p_whisto_neg) {
    delete p_whisto_neg;
    p_whisto_neg=0;
  }

  double av(dabs(TotalResult()));
  if (IsBad(av)) {
    msg_Error()<<METHOD<<"(): Average = "<<av
	       <<" in "<<p_proc->ResultsName()<<std::endl;
    return;
  }
  /* If av=0, then subprocess at hand does not contribute.
     In this case, set av to arbitrary value to avoid nans in 
     following histogram */
  if (av==0.) av=1.;
  av = exp(log(10.)*int(log(av)/log(10.)+0.5));
  p_whisto_pos = new Histogram(10,av*1.e-100,av*1.e30,13*s_whbins);
  p_whisto_neg = new Histogram(10,av*1.e-100,av*1.e30,13*s_whbins);
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->InitWeightHistogram();
}

bool Process_Integrator::ReadInXSecs(const std::string &path)
{
  if (p_proc->EventReader()) return true;
  std::string fname(p_proc->ResultsName());
  const std::string integration_sherpa_version(p_pshandler->IntegrationSherpaVersion());
  size_t vn;
  std::string name, dummy;
  My_In_File from(path+"/"+fname);
  if (!from.Open()) return false;
  from->precision(16);
  if (integration_sherpa_version=="before 3.1") {
    *from>>name>>m_totalxs>>m_weightmax>>m_totalerr>>m_totalsum>>m_totalsumsqr
	 >>m_n>>m_ssum>>m_ssumsqr>>m_smax>>m_ssigma2>>m_sn>>m_wmin
	 >>m_son>>dummy>>dummy>>vn;
    // no enhancement, cut or sign information before 3.1
    m_ssumenh = m_ssum;
    m_ssumenhsqr = m_ssumsqr;
    m_ssumenhabs = dabs(m_ssumenh);
    m_ssumdivenhabs = m_ssumenhabs;
    m_sncut = m_sn;
  } else {
    *from>>name>>m_totalxs>>m_weightmax>>m_totalerr>>m_totalsum>>m_totalsumsqr
	 >>m_n>>m_ssum>>m_ssumenh>>m_ssumenhabs>>m_ssumsqr>>m_ssumenhsqr>>m_smax>>m_ssigma2>>m_sn>>m_sncut>>m_wmin
	 >>m_son>>m_ssumdivenhabs>>dummy>>dummy>>vn;
  }
  if (name!=fname) THROW(fatal_error,"Corrupted results file");
  if (vn>100) {
    msg_Error()<<METHOD<<"(): Invalid vn in '"<<fname<<"'."<<std::endl;
  }
  else {
  m_vsmax.resize(vn);
  m_vsum.resize(vn);
  m_vsn.resize(vn);
  for (size_t i(0);i<m_vsn.size();++i)
    *from>>m_vsmax[i]>>m_vsum[i]>>m_vsn[i]>>dummy;
  }
  msg_Tracking()<<"Found result: xs for "<<name<<" : "
		<<m_totalxs*rpa->Picobarn()<<" pb"
		<<" +- ( "<<m_totalerr*rpa->Picobarn()<<" pb = "
		<<m_totalerr/m_totalxs*100.<<" % ) max: "
		<<m_weightmax*rpa->Picobarn()<<std::endl;
  if (!p_proc->ReadIn(path)) return false;
  if (p_colint!=NULL) p_colint->ReadIn(path+"/"+fname+"_Color");
  bool res(true);
  if (p_proc->IsGroup()) {
    for (size_t i(0);i<p_proc->Size();++i)
      if (!(*p_proc)[i]->Integrator()->ReadInXSecs(path)) res=false;
    double sum(0.0);
    for (size_t i(0);i<p_proc->Size();++i) {
      sum+=(*p_proc)[i]->Integrator()->TotalXS();
    }
    if (m_totalxs!=0.) {
      if (!ATOOLS::IsEqual(sum,m_totalxs,1e-11)) {
	msg_Error().precision(12);
	msg_Error()<<METHOD<<"(): Summation does not agree for '"
		   <<p_proc->ResultsName()<<".\n  sum = "<<sum
		   <<" vs. total = "<<m_totalxs<<" ("
		   <<((sum-m_totalxs)/m_totalxs)<<")"<<std::endl;
	msg_Error().precision(6);
      }
      m_totalxs=sum;
    }
  }
  return res;
}

void Process_Integrator::ReadInHistogram(std::string dir)
{
  const std::string integration_sherpa_version(p_pshandler->IntegrationSherpaVersion());
  std::string filename = dir+"/"+p_proc->ResultsName();
  if (integration_sherpa_version=="before 3.1") {
    // no sign information before 3.1: all entries get the sign of the total
    if (!FileExists(filename)) return;
    if (p_whisto_pos) delete p_whisto_pos;
    if (p_whisto_neg) delete p_whisto_neg;
    p_whisto_pos = new Histogram(filename);
    p_whisto_neg = new Histogram(p_whisto_pos);
    // reset one of the two histograms to not double count the weights
    if (TotalResult()>0)
      p_whisto_neg->Reset();
    else
      p_whisto_pos->Reset();
  } else {
    if (!FileExists(filename+"_pos")) return;
    if (!FileExists(filename+"_neg"))
      THROW(fatal_error,"Weight histogram "+filename+"_neg is missing while "
            +filename+"_pos exists. The results are corrupted, please re-integrate.");
    if (p_whisto_pos) delete p_whisto_pos;
    if (p_whisto_neg) delete p_whisto_neg;
    p_whisto_pos = new Histogram(filename+"_pos");
    p_whisto_neg = new Histogram(filename+"_neg");
  }
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->ReadInHistogram(dir);
}

void Process_Integrator::WriteOutXSecs(const std::string &path)
{
  std::string fname(p_proc->ResultsName());
  My_Out_File outfile(path+"/"+fname);
  if (outfile.Open()) m_writeout=1;
  outfile->precision(16);
  *outfile<<fname<<"  "<<m_totalxs<<"  "<<m_weightmax<<"  "
	 <<m_totalerr<<" "<<m_totalsum<<" "<<m_totalsumsqr<<" "
	 <<m_n<<" "<<m_ssum<<" "<<m_ssumenh<<" "<<m_ssumenhabs<<" "<<m_ssumsqr<<" "<<m_ssumenhsqr<<" "<<m_smax<<" "
	 <<m_ssigma2<<" "<<m_sn<<" "<<m_sncut<<" "<<m_wmin<<" "<<m_son<<" "<<m_ssumdivenhabs<<" "
	 <<-1<<" "<<-1<<"\n"<<m_vsn.size()<<"\n";
  for (size_t i(0);i<m_vsn.size();++i)
    *outfile<<m_vsmax[i]<<" "<<m_vsum[i]<<" "
	   <<m_vsn[i]<<" "<<-1<<"\n";
  p_proc->WriteOut(path);
  if (p_colint!=NULL) p_colint->WriteOut(path+"/"+fname+"_Color");
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->WriteOutXSecs(path);
}

void Process_Integrator::WriteOutHistogram(std::string dir)
{
  if (p_whisto_pos) p_whisto_pos->Output(dir+"/"+p_proc->ResultsName()+"_pos");
  if (p_whisto_neg) p_whisto_neg->Output(dir+"/"+p_proc->ResultsName()+"_neg");
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->WriteOutHistogram(dir);
}

Timing_Statistics::Sums Process_Integrator::TimingSums() const
{
  if (p_proc->IsGroup()) return Timing_Statistics::Sums();
  return Timing_Statistics::Instance().TimingSums(p_proc->Name());
}

double Process_Integrator::TrialTime(const double eff, const double gen) const
{
  // Subprocesses that were not timed (yet), e.g. because they are rarely
  // selected, get the averages of the timed ones, see
  // Timing_Statistics::GetRates(). The time after acceptance and the kept
  // fraction are per generated event, of which an accepted event gives
  // m_genperacc for the chosen maximum, see GetMaxEps(); the re-run of the pilot
  // run is per accepted event.
  const Timing_Statistics &timing(Timing_Statistics::Instance());
  const Timing_Statistics::Rates rates(timing.GetRates(TimingSums()));
  return rates.ttrial+eff*(rates.rerun+(gen<0. ? m_genperacc : gen)
                           *(rates.tafter+rates.kept*timing.DetectorTime()));
}

double Process_Integrator::CostPerEffectiveEvent(const bool ideal) const
{
  if (ideal) {
    const double eff(CutEfficiency());
    return eff>0. ? TrialTime(eff,1.)/eff : -1.;
  }
  const double eff(m_effi*CutEfficiency());
  if (!(eff>0.) || !(m_effevperev>0.)) return -1.;
  return TrialTime(eff)/(eff*m_effevperev);
}

bool Process_Integrator::ChooseMaxEpsilon()
{
  // The computing time per effective event of this subprocess,
  //   (t_trial + eff*(t_rerun + gen*(t_after + kept*t_det))) / (eff*alpha),
  // with eff = m_effi*eps_cut its accepted events per trial, gen the generated
  // events per accepted one (>1 for unweighted events, whose hard events with an
  // overweight are repeated), t_rerun the time of the re-run of the pilot run per
  // accepted event (repetitions have none), t_after (without the re-run) and
  // kept the time after acceptance and the kept fraction per generated event,
  // and alpha the statistical dilution of the
  // hard events, for full unweighting and the Max_Epsilon values of the timing
  // statistics, taking the smallest. For the time-optimal selection of the
  // subprocesses (SELECTION_WEIGHT_MODE 3) this minimises the computing time of
  // the whole sample, for the others it is a good approximation. The timing is
  // that of previous runs (timing file), measured at their Max_Epsilon; the time
  // per trial and per generated event hardly depend on it. It is taken from
  // Timing_Statistics::UpdateTimings(), as in TrialTime(): a subprocess whose
  // trials gave no accepted event in the previous runs gets the average time
  // after acceptance of the others. With 0 instead, its repetitions for an
  // overweight would cost nothing, and the largest Max_Epsilon would be chosen,
  // with about w/max repetitions per accepted event.
  if (!p_whisto_pos || TimingSums().ntrial==0.) return false;
  // with m_effi, m_effevperev and m_genperacc of the last call of Unweight() or
  // SetFullUnweightingStats()
  auto cost = [&]() {
    const double value(CostPerEffectiveEvent());
    return value<0. ? std::numeric_limits<double>::max() : value;
  };
  // The candidates are evaluated without the bookkeeping of the timing
  // statistics, which GetMaxEps() does for the chosen value, see SetUpEnhance().
  const Weight_Distribution wd(*p_whisto_pos,*p_whisto_neg,m_weightmax,m_ovwth);
  SetFullUnweightingStats();
  double best(0.), bestcost(cost());
  for (const double lgeps : Timing_Statistics::Instance().EpsilonValues()) {
    const double eps(exp(log(10.)*lgeps));
    bool isfull;
    int ibelow;
    Unweight(eps,wd,isfull,ibelow);
    const double trycost(cost());
    if (trycost<bestcost) {
      best=eps;
      bestcost=trycost;
    }
  }
  msg_Tracking()<<METHOD<<"(): Max_Epsilon for "<<p_proc->ResultsName()<<" = "
                <<best<<" ("<<bestcost<<" s per effective event)"<<std::endl;
  m_maxeps=best;
  return true;
}

void Process_Integrator::SetTotal(const int mode)  
{
  if (p_proc->IsGroup()) {
    m_weightmax=0.0;
    msg_Indent();
    for (size_t i(0);i<p_proc->Size();++i) {
      (*p_proc)[i]->Integrator()->SetTotal(msg_LevelIsTracking());
      m_weightmax+=(*p_proc)[i]->Integrator()->WeightMax();
    }
  }
  double totalxs=TotalResult();
  double totalerr=TotalVar();
  if (m_totalxs==0.0) Reset(0);
  m_totalxs=totalxs;
  m_totalerr=totalerr;
  if (mode && m_totalxs!=0.0) {
    if (p_proc->NIn()==1) {
      msg_Info()<<om::bold<<p_proc->ResultsName()<<om::reset<<" : "<<om::blue<<om::bold
                <<m_totalxs<<" GeV"<<om::reset<<" +- ( "<<om::red
                <<m_totalerr<<" GeV = "<<dabs(m_totalerr/m_totalxs)*100.;
    }
    else {
      msg_Info()<<om::bold<<p_proc->ResultsName()<<om::reset<<" : "<<om::blue<<om::bold
                <<m_totalxs*rpa->Picobarn()<<" pb"<<om::reset<<" +- ( "<<om::red
                <<m_totalerr*rpa->Picobarn()<<" pb = "<<dabs(m_totalerr/m_totalxs)*100.;
    }
    const std::vector<double> meaneffiandeffevperev = TotalEffiAndEffEvPerEv(1);
    msg_Info()<<" %"<<om::reset<<" ) "<<om::bold<<" exp. eff: "
	      <<om::red<<(100.*meaneffiandeffevperev[0])<<" % "<<om::reset
	      <<om::bold<<" Neff/N: "<<om::brown<<meaneffiandeffevperev[1]<<om::reset;
    if (Enhanced())
      msg_Info()<<om::bold<<", of unenhanced weights: "<<om::brown<<meaneffiandeffevperev[2]
                <<om::reset;
    msg_Info()<<std::endl;
  }
}

double Process_Integrator::BinWeight(const Histogram &whisto, const int i) const
{
  if (exp(log(10.)*(whisto.Xmin()+i*whisto.BinSize())) > m_weightmax) return m_weightmax;
  return exp(log(10.)*(whisto.Xmin()+(i-0.5)*whisto.BinSize()));
}

void Process_Integrator::SetFullUnweightingStats()
{
  if (m_weightmax == 0. && m_sncut > 0) {
    THROW(critical_error, METHOD+"(): m_weightmax=0 but m_sncut="+ToString(m_sncut)+" for '"
	  +p_proc->Name()+"'; upstream max-weight may be wrong.");
  }
  // per cut-passing point
  m_effi         = (m_sncut > 0 && m_weightmax != 0.) ? m_ssumenhabs/m_sncut/m_weightmax : 0.;
  m_effevperev   = m_ssumenhabs != 0. ? pow(m_ssumenh/m_ssumenhabs,2) : 0.;
  m_effevperev_unenh = m_effevperev*sqr(SumPerSumEnh())/DivEnhAbsPerEnhAbs();
  // no overweights: m_selweight_xs = <|w|>_cut, so SelectionWeight() = m_weightmax*m_enhancefac
  m_selweight_xs = m_sncut > 0 ? m_ssumenhabs/m_sncut : 0.;
  // no weight above the maximum, hence no repetition for an overweight
  m_genperacc = 1.;
}

void Process_Integrator::BookChosen(const double xs) const
{
  Timing_Statistics &timing(Timing_Statistics::Instance());
  timing.SetCrossSection(p_proc->ResultsName(), xs);
  timing.SetChosen(p_proc->ResultsName(), m_effi, m_effevperev,
                   m_effevperev_unenh, SumPerSumEnh()/m_enhancefac);
}

Weight_Distribution::Weight_Distribution
(const Histogram &pos, const Histogram &neg, const double weightmax,
 const double ovwth):
  p_all(new Histogram(&pos)), m_pos(pos), m_neg(neg),
  m_weightmax(weightmax), m_ovwth(ovwth),
  m_abssum(0.), m_sum(0.), m_sum2(0.), m_fills(0),
  m_first(-1), m_last(pos.Nbin()+2)
{
  *p_all += neg;
  // Add forward, small numbers first, for numerical stability. The underflow bin
  // (i=0) is included: its entries are cut-passing points with a weight below
  // the histogram range, which is entered with the log-centre of a virtual bin
  // below the lower edge. The overflow bin (i=Nbin+1) is included with its
  // weight clipped to the maximum.
  for (int i=0;i<p_all->Nbin()+2;i++) {
    if (p_all->Value(i)!=0) {
      //bin middle times count is added
      double w = BinWeight(i);
      m_abssum += p_all->Value(i) * w;
      m_sum2 += p_all->Value(i) * w * w;
      m_sum += m_pos.Value(i) * w;
      m_sum -= m_neg.Value(i) * w;
      m_fills += p_all->Value(i);
      m_last = i;
      if (m_first==-1) {
        m_first = i;
      }
    }
  }
}

double Weight_Distribution::BinWeight(const int i) const
{
  if (exp(log(10.)*(p_all->Xmin()+i*p_all->BinSize())) > m_weightmax) return m_weightmax;
  return exp(log(10.)*(p_all->Xmin()+(i-0.5)*p_all->BinSize()));
}

Weight_Distribution::Unweighting Weight_Distribution::Unweight
(const int i, const double cutxs_abs, const double cutxs2, const double cnt) const
{
  Unweighting u;
  u.max = Min(exp(log(10.)*(p_all->Xmin()+i*p_all->BinSize())),dabs(m_weightmax));
  // Acceptance probability of the points that passed the cuts: points above
  // max are always kept (as overweights), the others with |w|/max.
  u.efficiency = (m_fills-cnt+cutxs_abs/u.max)/m_fills;
  // Kish statistical dilution of the accepted sample, eq. (39) of arXiv:2506.06203:
  //   alpha = (sum_i p_i*wt_i)^2 / (sum_j p_j*wt_j^2 * sum_k p_k)
  //         = alpha_sign * alpha_absolute,
  //   alpha_sign = (sum w / sum |w|)^2,  alpha_absolute = (sum p|wt|)^2/(sum p wt^2 sum p),
  // with acceptance probability p and overweight wt (p*wt = w/max).
  // In units of max^2 the denominator is
  // (sum_{|w|<max} |w|*max + sum_{|w|>max} w^2) * N_accepted and the numerator
  // is the signed weight sum, so that sign cancellations dilute as well.
  const double alpha_denom = (cutxs_abs * u.max + (m_sum2 - cutxs2))
                             * u.efficiency * (double)m_fills;
  u.alpha = alpha_denom > 0. ? pow(m_sum, 2) / alpha_denom : 0.;
  // Selection weight numerator |<w>_cut|/sqrt(alpha) = sqrt(alpha_denom)/N_cut,
  // written in this form so that it stays finite when positive and negative
  // weights cancel. With the efficiency the selection weight is
  // sqrt(alpha_denom)/N_accepted = max * sqrt(<wt^2>_acc).
  u.selweight_xs = m_fills > 0 ? sqrt(alpha_denom) / m_fills : 0.;
  return u;
}

double Weight_Distribution::GeneratedPerAccepted
(const double max, const int i, const double cutxs_abs, const double nacc) const
{
  // The points of the bins up to i are accepted with the probability |w|/max and
  // give one event each, whose sum is cutxs_abs/max; the points above are always
  // accepted and repeated min(|w|/max,OVERWEIGHT_THRESHOLD) times on average, see
  // SHERPA::Signal_Processes::Treat().
  if (!(nacc>0.) || !(max>0.)) return 1.;
  double ngen(cutxs_abs/max);
  for (int k=std::max(i+1,0);k<p_all->Nbin()+2;++k)
    if (p_all->Value(k)!=0.)
      ngen+=p_all->Value(k)*ATOOLS::Min(BinWeight(k)/max,m_ovwth);
  return ATOOLS::Max(1.,ngen/nacc);
}

void Process_Integrator::SetUnweightingStats(const Histogram &whisto,
                                             const double w_max)
{
  // summed: w, w^2 and count of the points
  double sum(0.), sumsqr(0.), n(0.);
  // summed for |w|<w_max: |w|, w^2 and count of the points
  double sumabs_below(0.), sumsqr_below(0.), n_below(0.);
  for (int i=0;i<whisto.Nbin()+2;i++) {
    if (whisto.Value(i)==0) continue;
    const double w(BinWeight(whisto,i));
    sumsqr += whisto.Value(i) * w * w;
    sum += p_whisto_pos->Value(i) * w;
    sum -= p_whisto_neg->Value(i) * w;
    n += whisto.Value(i);
    if (w<=w_max) {
      sumabs_below += whisto.Value(i) * w;
      sumsqr_below += whisto.Value(i) * pow(w,2);
      n_below += whisto.Value(i);
    }
  }
  const double sumsqr_above(sumsqr-sumsqr_below), n_above(n-n_below);
  // Acceptance probability of the points that passed the cuts: points above
  // w_max are always kept (as overweights), the others with |w|/w_max.
  m_effi = (n_above+sumabs_below/w_max)/n;
  // Neff/N (Kish) of the accepted sample, eq. (39) of arXiv:2506.06203, with
  // acceptance probability p and overweight wt (p*wt = w/w_max) of a point of weight w:
  //   Neff/N = (sum p*wt)^2 / (sum p*wt^2 * sum p)
  //          = (sum w)^2 / ((sum_{|w|<w_max} |w|*w_max + sum_{|w|>w_max} w^2) * sum p)
  //          = (sum w)^2 / alpha_denom
  const double alpha_denom = (sumabs_below * w_max + sumsqr_above) * m_effi * n;
  m_effevperev = alpha_denom > 0. ? pow(sum, 2) / alpha_denom : 0.;
  const double alpha_denom_unenh = (DivEnhAbsPerEnhAbs() * sumabs_below * w_max
                                    + SqrPerEnhSqr() * sumsqr_above)
                                   * m_effi * n;
  m_effevperev_unenh = alpha_denom_unenh > 0. ?
    pow(SumPerSumEnh() * sum, 2) / alpha_denom_unenh : 0.;
  // m_selweight_xs = |<w>_cut|/sqrt(Neff/N), see Process_Integrator.H; the signed
  // sum cancels, so that it stays defined when positive and negative weights cancel
  m_selweight_xs = sqrt(alpha_denom) / n;
}

double Process_Integrator::GetMaxEps(double epsilon)
{
  // full unweighting against m_weightmax, with the cross section of the results
  auto full = [this]() {
    SetFullUnweightingStats();
    BookChosen(m_ssumenh/m_sn*m_enhancefac);
    return m_weightmax;
  };
  if (!p_whisto_pos) return full();
  // the weights and their sums, also for the epsilon scans of TIMING_STATISTICS
  const Weight_Distribution wd(*p_whisto_pos,*p_whisto_neg,m_weightmax,m_ovwth);
  Histogram *p_whisto(&wd.All());
  const int last_filled_bin(wd.Last()), first_filled_bin(wd.First());

  if (p_whisto->Value(p_whisto->Nbin()+1)!=0)
    msg_Error()<<"WARNING: "<<p_whisto->Value(p_whisto->Nbin()+1)<<" weights of subprocess "
               <<p_proc->ResultsName()<<" are above the weight histogram range;"
               <<" their weight is taken as the maximum weight."<<std::endl;

  // check of the range of InitWeightHistogram(); tracking only, as the narrow
  // range of results before 3.1 fails it for almost every subprocess
  if (msg_LevelIsTracking()) {
    const int margin(ATOOLS::Max(1,int(1./p_whisto->BinSize())));
    if (first_filled_bin<margin)
      msg_Tracking()<<METHOD<<"(): lower edge of the weight histogram of "
                    <<p_proc->ResultsName()<<" is within a decade of the lowest"
                    <<" weight (bin "<<first_filled_bin<<" of "<<p_whisto->Nbin()
                    <<")."<<std::endl;
    if (last_filled_bin>p_whisto->Nbin()-margin)
      msg_Tracking()<<METHOD<<"(): upper edge of the weight histogram of "
                    <<p_proc->ResultsName()<<" is within a decade of the highest"
                    <<" weight (bin "<<last_filled_bin<<" of "<<p_whisto->Nbin()
                    <<")."<<std::endl;
  }

  if (wd.AbsSum()==0) {
    const int wmode = ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"));
    if (wmode!=0) msg_Error()<<"Warning: The weight histogram for "<< p_proc->ResultsName() << " is empty. Partial unweighting is not possible."<<std::endl;
    return full();
  }

  // the epsilon scans for the tables of TIMING_STATISTICS
  Timing_Statistics &timing(Timing_Statistics::Instance());
  if (timing.Enabled()) timing.ScanMaxEpsilon(*this,wd);
  bool isfull;
  int ibelow;
  const double fin_w_max(Unweight(epsilon,wd,isfull,ibelow));
  if (isfull) return full();
  BookChosen(wd.Sum()/p_whisto->Fills()*m_enhancefac);
  if (timing.Enabled()) timing.SetCappedFraction(p_proc->ResultsName(),wd,ibelow,fin_w_max);
  return fin_w_max;
}

double Process_Integrator::Unweight(const double epsilon,
                                    const Weight_Distribution &wd,
                                    bool &full, int &ibelow)
{
  full=false;
  ibelow=-1;
  Histogram *p_whisto(&wd.All());
  const double sumabs(wd.AbsSum());
  if (sumabs==0) {
    full=true;
    SetFullUnweightingStats();
    return m_weightmax;
  }
  const int last_filled_bin(wd.Last()), first_filled_bin(wd.First());
  double fin_w_max;
  // bootstrap: for -epsilon = N.f the median of the maxima of N samples of a
  // fraction 0.f of the points
  if (epsilon<=-1.) {
    int nsamples(-epsilon), npoints(p_whisto->Fills());
    npoints*=-(epsilon-int(epsilon));
#ifdef USING__MPI
    nsamples=std::max(1,nsamples/mpi->Size());
#endif
    double nonzero(0.);
    for (size_t i(0);i<p_whisto->Nbin();++i) nonzero+=p_whisto->Value(i);
    nonzero*=npoints/p_whisto->Fills();
    std::vector<double> maxs(nsamples,0.0);
    for (size_t j(0);j<nsamples;++j)
      for (size_t i(0);i<nonzero;++i) {
	double x=p_whisto->GeneratePoint(ran->Get());
	if (x>maxs[j]) maxs[j]=x;
      }
    std::sort(maxs.begin(),maxs.end(),std::less<double>());
#ifdef USING__MPI
    mpi->Allreduce(&maxs[maxs.size()/2],1,MPI_DOUBLE,MPI_MAX);
#endif
    fin_w_max = maxs[maxs.size()/2];
    if (fin_w_max<=0.)
      THROW(fatal_error,"Max_Epsilon = "+ToString(epsilon)+" samples no weight of '"
            +p_proc->ResultsName()+"': for Max_Epsilon <= -1, -Max_Epsilon = N.f"
            " takes the median maximum of N samples of a fraction 0.f of the"
            " points, so 0.f must not be 0.");
  }
  else {
    // the lowest bin edge with at least 1-epsilon of the |w| below it; starts
    // one empty bin below the first filled one (i=-1 for the underflow), so
    // that epsilon>=1 gives the fully weighted limit
    const double pxs = sumabs*(1-epsilon);
    double sumabs_below = 0.;
    int i(first_filled_bin-1);
    for (;i<last_filled_bin+1;i++) {
      if (i>=0) sumabs_below+= p_whisto->Value(i) * BinWeight(*p_whisto,i);
      if (sumabs_below>=pxs) break;
    }
    if (i==last_filled_bin+1) {
      full=true;
      SetFullUnweightingStats();
      return m_weightmax;
    }
    fin_w_max = Min(exp(log(10.)*(p_whisto->Xmin()+i*p_whisto->BinSize())),dabs(m_weightmax));
  }
  SetUnweightingStats(*p_whisto,fin_w_max);
  // the points below the maximum as in SetUnweightingStats(), the bins up to
  // ibelow (BinWeight() rises with the bin), for the repetitions of the
  // overweights of unweighted events and the timing statistics
  double sumabs_below(0.);
  for (int k=0;k<p_whisto->Nbin()+2;k++) {
    if (BinWeight(*p_whisto,k)>fin_w_max) break;
    ibelow=k;
    sumabs_below+=p_whisto->Value(k) * BinWeight(*p_whisto,k);
  }
  const bool unweighted(ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"))==1);
  m_genperacc = unweighted ?
    wd.GeneratedPerAccepted(fin_w_max,ibelow,sumabs_below,m_effi*wd.Fills()) : 1.;
  return fin_w_max;
}

void Process_Integrator::SetUpEnhance(const int omode) 
{
  if (p_proc->EventReader()) return;
  if (p_proc->IsGroup()) {
    //this is the only place where m_max is calculated for groups
    m_max=0.0;
    Group_Stats group;
    const int wmode = ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"));
    for (size_t i(0);i<p_proc->Size();++i) {
      Process_Integrator *child((*p_proc)[i]->Integrator());
      child->SetUpEnhance(msg_LevelIsTracking());
      m_max+=child->Max();
      // ATOOLS::Max(): for weighted events children without points return -1
      const double selw_cut=ATOOLS::Max(child->SelectionWeight(wmode), 0.0)
                            *child->CutEfficiency();
      const double selw_acc(child->Efficiency()*selw_cut);
      const double child_effevperev = child->EffEvPerEv();
      if (child_effevperev < 0.)
        THROW(critical_error, METHOD+"(): EffEvPerEv="+ToString(child_effevperev)
              +" (uninitialized) for '"+(*p_proc)[i]->Name()
              +"'; SetUpEnhance may not have been called.");
      // |sigma_i| ~ N_i*alpha_i^p with N_i = selw_acc the accepted events and p
      // set by SELECTION_WEIGHT_MODE, see SelectionAlphaExponent(); the Kish term
      // of the group, sigma_i^2/(alpha_i*N_i), is N_i*alpha_i^(2p-1)
      const double xsec((child->TotalResult() >= 0. ? 1. : -1.)
                        *SelectionAlphaPower(child_effevperev,m_swmode)*selw_acc);
      const double kish(selw_acc*SelectionKishPower(child_effevperev,m_swmode));
      const double xsec_unenh(child->SumPerSumEnh()*xsec);
      const double child_effevperev_unenh(child->UnenhancedEffEvPerEv());
      if (xsec_unenh!=0. && child_effevperev_unenh<=0.)
        THROW(critical_error, METHOD+"(): Neff/N of the unenhanced weights "
              +ToString(child_effevperev_unenh)+" for '"+(*p_proc)[i]->Name()
              +"' with accepted events.");
      group.AddSubprocess(selw_cut, selw_acc, xsec, kish, xsec_unenh,
                          child_effevperev_unenh);
    }
    m_effi = group.Efficiency();
    m_effevperev = group.EffEvPerEv();
    m_effevperev_unenh = group.UnenhancedEffEvPerEv();
    if ((omode || p_proc->Parent()==p_proc) && p_whisto_pos) {
      msg_Info()<<"  reduce max for "<<p_proc->ResultsName()<<" to "
	      <<m_max/m_weightmax<<" ( eps = "
	      <<(m_automaxeps && ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"))!=0 ?
		 std::string("auto") : ToString(m_maxeps))<<" -> exp. eff "
	      << m_effi<<", Neff/N "
	      << m_effevperev;
      if (Enhanced()) msg_Info()<<", of unenhanced weights "<<m_effevperev_unenh;
      msg_Info()<<" ) "<<std::endl;
    }
    return;
  }
  // AUTO_MAX_EPSILON: Max_Epsilon of this subprocess from its timing, for
  // (partially) unweighted events
  if (m_automaxeps && ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"))!=0)
    ++s_nautomaxeps[ChooseMaxEpsilon() ? 0 : 1];
  if (m_maxeps!=0.0) {
    double max(GetMaxEps(m_maxeps));
    if (omode || msg->LevelIsTracking()) {
      msg_Info()<<"  reduce max for "<<p_proc->ResultsName()<<" to "
                <<max/m_weightmax<<" ( eps = "<<m_maxeps<<" -> exp. eff "
                <<  m_effi <<", Neff/N " << m_effevperev;
      if (Enhanced()) msg_Info()<<", of unenhanced weights "<<m_effevperev_unenh;
      msg_Info()<<" ) "<<std::endl;
    }
    SetMax(max);
  } else {
    SetMax(m_weightmax);
    SetFullUnweightingStats();
    BookChosen(m_ssumenh/m_sn*m_enhancefac);
  }
  // Weighted events are not unweighted: the generated events of this subprocess are
  // its cut-passing points with their weights, so that the efficiency is 1 and the
  // statistical dilution is that of the weights, see Timing_Statistics::Report().
  if (ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"))==0) {
    const std::vector<double> weighted(TotalEffiAndEffEvPerEv(0));
    Timing_Statistics::Instance().SetChosen(p_proc->ResultsName(), weighted[0], weighted[1],
                                            weighted[2], SumPerSumEnh()/m_enhancefac);
  }
}

void Process_Integrator::SetEnhanceFactor(const double &efac)
{ 
  m_enhancefac=efac; 
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->SetEnhanceFactor(efac);
}

void Process_Integrator::SetMaxEpsilon(const double &maxeps)
{ 
  m_maxeps=maxeps; 
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->SetMaxEpsilon(maxeps);
}

void Process_Integrator::SetRSEnhanceFactor(const double &rsfac)
{ 
  m_rsfac=rsfac; 
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->SetRSEnhanceFactor(rsfac);
}

void Process_Integrator::AddPoint(const double value) 
{
  double enhance = p_pshandler->EnhanceWeight();
#ifdef USING__MPI
  m_msn++;
  if (dabs(value)!=0) m_msncut++;
  m_mssumenh    += value;
  m_mssumenhabs += dabs(value);
  m_mssumenhsqr += sqr(value);
  m_mssum    += value/enhance;
  m_mssumsqr += sqr(value/enhance);
  m_mssumdivenhabs += dabs(value)/sqr(enhance);
#else
  m_sn++;
  if (dabs(value)!=0) m_sncut++;
  m_ssumenh    += value;
  m_ssumenhabs += dabs(value);
  m_ssumenhsqr += sqr(value);
  m_ssum    += value/enhance;
  m_ssumsqr += sqr(value/enhance);
  m_ssumdivenhabs += dabs(value)/sqr(enhance);
#endif
  double max=dabs(value)/dabs(p_proc->Last())*
    ATOOLS::Max(p_proc->LastPlus(),-p_proc->LastMinus());
  if (max>m_weightmax)  m_weightmax  = max;
  if (max>m_smax) m_smax = max;
  if (p_whisto_pos) {
    if(value>0.)  p_whisto_pos->Insert(max);
    else if(value<0.)  p_whisto_neg->Insert(max);
    else p_whisto_pos->Insert(1.0,0.0);
  }
  if (p_colint!=NULL) p_colint->AddPoint(value);
  p_proc->AddPoint(value);
  if (p_proc->IsGroup()) {
    if (p_proc->Last()==0.0 || value==0.0)
      for (size_t i(0);i<p_proc->Size();++i)
	(*p_proc)[i]->Integrator()->AddPoint(0.0);
    else
      for (size_t i(0);i<p_proc->Size();++i)
	(*p_proc)[i]->Integrator()->
	  AddPoint(value*(*p_proc)[i]->Last()/p_proc->Last());
  }
}

void Process_Integrator::SetMax(const double max) 
{
  m_max=max;
} 

void Process_Integrator::Reset(const int mode)
{
  m_n=0;
  m_totalxs=m_totalsum=m_totalsumsqr=m_totalerr=0.0;
  m_smax=m_weightmax=m_max=m_wmin=m_ssigma2=m_ssumsqr=m_ssum=m_ssumenh=m_ssumenhabs=m_ssumenhsqr=0.0;
  m_ssumdivenhabs=0.0;
  m_sn=0;
  m_sncut=0;
  m_son=1;
  m_vsmax.clear(); 
  m_vsn.clear();   
  m_vsum.clear(); 
  if (p_proc->IsGroup() && mode==1)
    for (size_t i(0);i<p_proc->Size();++i) 
      (*p_proc)[i]->Integrator()->Reset(mode);
}

void Process_Integrator::ResetMax(const int flag)
{
  if (p_proc->IsGroup()) {
    m_weightmax=0.0;
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->ResetMax(flag);
    return;
  }
  if (flag==3) {
    m_vsmax.clear();
    m_vsn.clear();
    m_vsum.clear();
    m_weightmax=0.0;
    return;
  }
  if (flag==0) {
    if (m_vsmax.size()>1) {
      m_vsmax.erase(m_vsmax.begin());
      m_vsn.erase(m_vsn.begin());
      m_vsum.erase(m_vsum.begin());
    }
    if (m_vsmax.empty()) {
      m_vsmax.push_back(m_weightmax);
      m_vsn.push_back(m_n);
      m_vsum.push_back(m_ssum);
    }
    m_vsmax.back() = ATOOLS::Max(m_smax,m_vsmax.back());
    m_vsn.back()   = m_n;
    m_vsum.back()  = m_ssum;
  }
  else {
    if (flag==2 && m_vsmax.size()==4) {
      m_vsmax.erase(m_vsmax.begin());
      m_vsn.erase(m_vsn.begin());
      m_vsum.erase(m_vsum.begin());
    }
    m_vsmax.push_back(m_smax);
    m_vsn.push_back(m_n);
    m_vsum.push_back(m_ssum);
    if (flag==2) m_smax = 0.;
  }
  m_weightmax=0.0;
  if (flag==1) return; //restart m_weightmax determination after "full optimisation"
  for (size_t i=0;i<m_vsmax.size();i++) {
    m_weightmax=ATOOLS::Max(m_weightmax,m_vsmax[i]);
  }
} 

void Process_Integrator::SetPSHandler(Phase_Space_Handler * pshandler) {
  p_pshandler=pshandler;
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->SetPSHandler(pshandler);
}

void Process_Integrator::SetPSHandler(const double &maxerr,const std::string eobs,const std::string efunc) {
  p_ownpshandler.reset(new Phase_Space_Handler(this, maxerr, eobs, efunc));
  SetPSHandler(p_ownpshandler.get());
}

void Process_Integrator::MPICollect
(std::vector<double> &sv,std::vector<double> &mv,size_t &i)
{
  sv.resize(8*(i+1));
  mv.resize(2*(i+1));
  sv[8*i+0]=m_msn;
  sv[8*i+1]=m_msncut;
  sv[8*i+2]=m_mssum;
  sv[8*i+3]=m_mssumenh;
  sv[8*i+4]=m_mssumenhabs;
  sv[8*i+5]=m_mssumenhsqr;
  sv[8*i+6]=m_mssumsqr;
  sv[8*i+7]=m_mssumdivenhabs;
  mv[2*i+0]=m_weightmax;
  mv[2*i+1]=m_smax;
  ++i;
  if (p_proc->IsGroup())
    for (size_t j(0);j<p_proc->Size();++j)
      (*p_proc)[j]->Integrator()->MPICollect(sv,mv,i);
}

void Process_Integrator::MPIReturn
(std::vector<double> &sv,std::vector<double> &mv,size_t &i)
{
  m_msn=sv[8*i+0];
  m_msncut=sv[8*i+1];
  m_mssum=sv[8*i+2];
  m_mssumenh=sv[8*i+3];
  m_mssumenhabs=sv[8*i+4];
  m_mssumenhsqr=sv[8*i+5];
  m_mssumsqr=sv[8*i+6];
  m_mssumdivenhabs=sv[8*i+7];
  m_weightmax=mv[2*i+0];
  m_smax=mv[2*i+1];
  ++i;
  if (p_proc->IsGroup())
    for (size_t j(0);j<p_proc->Size();++j)
      (*p_proc)[j]->Integrator()->MPIReturn(sv,mv,i);
}

void Process_Integrator::MPISync(const int mode)
{
  if (p_whisto_pos) p_whisto_pos->MPISync();
  if (p_whisto_neg) p_whisto_neg->MPISync();
#ifdef USING__MPI
  if (mode==0) {
    size_t i(0), j(0);
    std::vector<double> sv, mv;
    MPICollect(sv,mv,i);
    if (mpi->Size()) {
      mpi->Allreduce(&sv[0],sv.size(),MPI_DOUBLE,MPI_SUM);
      mpi->Allreduce(&mv[0],mv.size(),MPI_DOUBLE,MPI_MAX);
    }
    MPIReturn(sv,mv,j);
  }
  m_sn+=m_msn;
  m_sncut+=m_msncut;
  m_ssumenh+=m_mssumenh;
  m_ssumenhabs+=m_mssumenhabs;
  m_ssumenhsqr+=m_mssumenhsqr;
  m_ssum+=m_mssum;
  m_ssumsqr+=m_mssumsqr;
  m_ssumdivenhabs+=m_mssumdivenhabs;
  m_msn=m_msncut=m_mssumenh=m_mssumenhabs=m_mssumenhsqr=m_mssum=m_mssumsqr=0.0;
  m_mssumdivenhabs=0.0;
#endif
  if (p_colint!=NULL) p_colint->MPISync();
  p_proc->MPISync(mode);
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->MPISync(1);
}

void Process_Integrator::OptimizeResult()
{
  OptimizeSubResult(Sigma2());
} 

void Process_Integrator::EndOptimize()
{
  p_proc->EndOptimize();
  if (p_proc->IsGroup())
    for (size_t i(0);i<p_proc->Size();++i)
      (*p_proc)[i]->Integrator()->EndOptimize();
} 

void Process_Integrator::SetISRThreshold(const double threshold) 
{
  m_threshold=threshold;
}

void Process_Integrator::StoreBackupResults()
{
  if (!FileExists(m_resultpath+".zip")) return;
  if (!Copy(m_resultpath+".zip",m_resultpath+".zip~",true))
    msg_Error()<<METHOD<<"(): Copy error. "
	       <<strerror(errno)<<"."<<std::endl;
}

void Process_Integrator::StoreResults(const int mode)
{
  if (m_msn) MPISync();
  if (m_resultpath.length()==0) return;
  if (m_totalxs!=0.0 && mode==0) return;
  SetTotal(0);
  std::string fname(p_proc->ResultsName());
  WriteOutXSecs(m_resultpath+"/"+p_proc->Generator()->Name()+"/XS_"+fname);
  WriteOutHistogram(m_resultpath+"/"+p_proc->Generator()->Name()+"/WD_"+fname);
  p_pshandler->WriteOut(m_resultpath+"/"+p_proc->Generator()->Name()+"/MC_"+fname);
  My_In_File::CloseDB(m_resultpath+"/",0);
  StoreBackupResults();
}

void Process_Integrator::ReadResults()
{
  if (m_resultpath.length()==0) return;
  std::string fname(p_proc->ResultsName());
  // sets IntegrationSherpaVersion() for the reads below
  p_pshandler->ReadInProperties(m_resultpath+"/"+p_proc->Generator()->Name()+"/MC_"+fname);
  if (!ReadInXSecs(m_resultpath+"/"+p_proc->Generator()->Name()+"/XS_"+fname)) return;
  if (p_pshandler->IntegrationSherpaVersion()=="before 3.1") {
    if (ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"))!=0)
      msg_Error()<<METHOD<<"(): WARNING: the integration results for "<<fname
                 <<" were written by a Sherpa version before 3.1 and contain incomplete"
                 <<" information about the enhancement, the cut efficiency and the sign"
                 <<" of the weights. Assuming no enhancement and weights of equal"
                 <<" sign: the process selection for unweighted events and all"
                 <<" Neff/N estimates may be off, and the narrow weight histogram"
                 <<" limits the maximum-weight reduction (very small values of"
                 <<" Max_Epsilon, and all values for subprocesses below about 0.4 fb,"
                 <<" have no effect). Re-run the integration to"
                 <<" remove these limitations."<<std::endl;
    else
      msg_Tracking()<<METHOD<<"(): results for "<<fname<<" predate Sherpa 3.1,"
                    <<" the expected efficiency includes the cut efficiency."
                    <<std::endl;
  }
  ReadInHistogram(m_resultpath+"/"+p_proc->Generator()->Name()+"/WD_"+fname);
  p_pshandler->ReadIn(m_resultpath+"/"+p_proc->Generator()->Name()+"/MC_"+fname);
  SetTotal(0); 
}

void Process_Integrator::PrepareTerminate()  
{
  if (rpa->gen.BatchMode()&1) return;
  SetTotal();
  StoreResults();
}

