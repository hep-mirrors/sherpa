#include "PHASIC++/Main/Timing_Statistics.H"

#include "PHASIC++/Main/Process_Integrator.H"
#include "PHASIC++/Process/Process_Base.H"
#include "ATOOLS/Math/Histogram.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Org/Shell_Tools.H"
#include "ATOOLS/Org/My_File.H"
#include "ATOOLS/Org/My_MPI.H"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

using namespace PHASIC;
using namespace ATOOLS;
using namespace std;

namespace {

  // names of Timing_Statistics::Type in the keys of the report
  const char *s_typenames[] = {"trial", "total", "PS", "ME", "gen", "overw", "maxoverw",
                               "kept", "keptcopy", "copy", "overhead_after",
                               "overhead_after_kept", "rerun", "pass"};

  double GetEffiUnc(long int n_num, long int n_denom)
  {
    //from gaussion error propagation with n_denom=n_num+rest
    return sqrt(double(n_num)*(n_denom-n_num)/pow(n_denom,3));
  }

  double GetUnc(double w, double w2, long int n)
  {
    return sqrt((w2-pow(w,2)/((double)n))/((double)n*((double)n-1.0)));
  }

  void printEffi(std::string sub_name, std::string name, std::string num_type, std::string denom_type, std::map<std::string, long int> &number_map)
  {
    long int n_num = number_map["n_"+num_type+"_"+sub_name];
    long int n_denom = number_map["n_"+denom_type+"_"+sub_name];
    double unc = GetEffiUnc(n_num, n_denom);
    msg_Info()<< sub_name << " : "<< name << " efficiency: "<<n_num/(double)n_denom<<" +-"<< unc <<std::endl;
  }

  void printTime(std::string sub_name, std::string time_type, std::map<std::string, double> &time_map, std::map<std::string, long int> &number_map)
  {
    double w = time_map["sum_"+time_type+"_"+sub_name];
    double w2 = time_map["sum2_"+time_type+"_"+sub_name];
    long int n = number_map["n_"+time_type+"_"+sub_name];
    double unc = GetUnc(w, w2, n);
    msg_Info()<< sub_name << " : "<<"Avg time per "<< time_type << " weight: "<<w/(double)n*1000<<" ms +-"<< unc*1000. <<" ms"<<std::endl;
  }

}

Timing_Statistics &Timing_Statistics::Instance()
{
  static Timing_Statistics timing;
  return timing;
}

Timing_Statistics::Timing_Statistics()
{
  Settings& s = Settings::GetMainSettings();
  m_level=s["TIMING_STATISTICS"].SetDefault(0).Get<int>();
  m_timed_selection=s["SELECTION_WEIGHT_MODE"].SetDefault(0).Get<int>()==3;
  m_large_weight_fraction=s["TIMING_STATISTICS_LARGE_WEIGHT_FRACTION"].SetDefault(0.001).Get<double>();
  m_tdet=s["TIMING_STATISTICS_DET_SIM_IN_S"].SetDefault(0.0).Get<double>();
  m_timingpath=s["TIMING_FILE"].SetDefault("Timing").Get<std::string>();
  if (m_timingpath!="") {
    m_timingpath=ShortenPathName(m_timingpath);
    if (m_timingpath[0]!='/' && s.GetPath()!="")
      m_timingpath=s.GetPath()+"/"+m_timingpath;
  }
}

Timing_Statistics::Stopwatch::Stopwatch()
{
  if (Instance().Active()) m_last=Now();
}

void Timing_Statistics::Stopwatch::Lap(const Type type)
{
  Timing_Statistics &timing(Instance());
  if (!timing.Active()) return;
  const Clock::time_point now(Now());
  Book(timing.Current(),type,now-m_last);
  m_last=now;
}

Timing_Statistics::Subprocess &Timing_Statistics::Current()
{
  if (!p_current) p_current=&m_subprocesses[""];
  return *p_current;
}

void Timing_Statistics::Book(Subprocess &sub, const Type type,
                             const Clock::duration &time)
{
  const double t(std::chrono::duration_cast<std::chrono::nanoseconds>(time).count()/1000000000.);
  ++sub.n[size_t(type)];
  sub.sum[size_t(type)]+=t;
  sub.sum2[size_t(type)]+=t*t;
}

void Timing_Statistics::StartEventGeneration()
{
  // the timing statistics describe the event generation only, the points of
  // the integration are not recorded; the time-optimal selection of the
  // subprocesses (SELECTION_WEIGHT_MODE 3) needs them as well
  m_active=Enabled() || m_timed_selection;
}

void Timing_Statistics::StartEvent()
{
  m_pending=false;
}

void Timing_Statistics::Kept(const bool repetition)
{
  Subprocess &sub(Current());
  // kept events per subprocess, needed for the Neff/evt of every run, and of
  // those the repetitions of a hard event for its overweight
  ++sub.n[size_t(Type::kept)];
  if (repetition) ++sub.n[size_t(Type::keptcopy)];
  if (!m_active) return;
  const Clock::time_point now(Now());
  Book(sub,Type::overhead_after_kept,now-m_after);
  // The next repetition of this hard event for its overweight starts here,
  // its time after acceptance must not contain that of this event.
  m_after=now;
}

void Timing_Statistics::StartTrial(const Process_Integrator *pi)
{
  if (m_active && m_pending) {
    // the last accepted event or repetition was vetoed
    m_pending=false;
    Book(Current(),Type::overhead_after,Now()-m_after);
  }
  auto slot(m_slots.find(pi));
  if (slot==m_slots.end())
    slot=m_slots.emplace(pi,&m_subprocesses[pi->Process()->Name()]).first;
  p_current=slot->second;
  if (m_active) ++p_current->n[size_t(Type::trial)];
}

void Timing_Statistics::RejectTrial(const Stopwatch &trial, const bool pass)
{
  if (!m_active) return;
  const Clock::duration time(Now()-trial.m_last);
  Book(Current(),Type::total,time);
  if (pass) Book(Current(),Type::pass,time);
}

void Timing_Statistics::AcceptTrial(const Stopwatch &trial, const bool overweight)
{
  Subprocess &sub(Current());
  // accepted events per subprocess, needed for the Neff/evt of every run
  ++sub.n[size_t(Type::gen)];
  if (!m_active) return;
  // End of the trial. From here on, including the re-run of the pilot run, the
  // time is the time after acceptance, until the event is kept or vetoed.
  m_after=Now();
  m_pending=true;
  if (overweight) ++sub.n[size_t(Type::overw)];
  Book(sub,Type::total,m_after-trial.m_last);
  Book(sub,Type::pass,m_after-trial.m_last);
}

void Timing_Statistics::Count(const Type type)
{
  if (m_active) ++Current().n[size_t(type)];
}

void Timing_Statistics::StartRerun()
{
  m_rerun_active=m_active;
  if (m_active) m_rerun=Now();
  m_active=false;
}

void Timing_Statistics::EndRerun()
{
  m_active=m_rerun_active;
  if (m_active) Book(Current(),Type::rerun,Now()-m_rerun);
}

void Timing_Statistics::StartRepetition()
{
  ++Current().n[size_t(Type::copy)];
  // its time after acceptance is booked like that of an accepted event, as
  // vetoed if it is vetoed
  if (m_active) m_pending=true;
}

void Timing_Statistics::SetCrossSection(const std::string &name, const double xs)
{
  m_xsec_map[name]=xs;
}

void Timing_Statistics::SetChosen(const std::string &name, const double efficiency,
                                  const double alpha, const double alpha_unenh,
                                  const double xsunenhpersel)
{
  m_chosen_efficiency_map[name]=efficiency;
  m_chosen_alpha_map[name]=alpha;
  m_chosen_alpha_unenh_map[name]=alpha_unenh;
  m_chosen_xsunenhpersel_map[name]=xsunenhpersel;
}

void Timing_Statistics::SetCappedFraction(const std::string &name,
                                          const Weight_Distribution &wd,
                                          const int i, const double max)
{
  //save lost xsec fraction due to overweight_threshold
  double capped_fraction = 0;
  for (int k=i+1;k<wd.Last()+1;k++) {
    double w = wd.BinWeight(k);
    if (w>max*wd.OverweightThreshold()) {
      capped_fraction += wd.All().Value(k) * (w-max*wd.OverweightThreshold());
    }
  }
  m_chosen_capped_fraction_map[name] = capped_fraction/wd.AbsSum();
}

void Timing_Statistics::ScanMaxEpsilon(const Process_Integrator &pi,
                                       const Weight_Distribution &wd)
{
  const std::string &name(pi.Process()->ResultsName());
  const Histogram *p_whisto(&wd.All());
  const Histogram *p_whisto_pos(&wd.Pos()), *p_whisto_neg(&wd.Neg());
  const double whisto_abs_sum(wd.AbsSum()), whisto_sum(wd.Sum()), whisto_sum2(wd.Sum2());
  const int whisto_fills(wd.Fills());
  const std::vector<double> &epsilon_max_values(m_epsilon_values);
  const size_t neps(epsilon_max_values.size());
  // Scan of the epsilon values for the large-weight region, i.e. the fraction
  // target_fraction of the largest weights of |w|. For every epsilon: the
  // reduced maximum, the statistical dilution alpha of the whole sample and
  // alpha times beta of the large-weight region, the efficiency including
  // the cut efficiency, and the generated events per accepted one for
  // unweighted events. An entry without a value stays -1.
  struct Eps_Scan { std::vector<double> wmax, alpha, alpha_beta_fraction, efficiency, genperacc; };
  auto scan = [&](const double target_fraction) {
    Eps_Scan res{std::vector<double>(neps,-1), std::vector<double>(neps,-1),
                 std::vector<double>(neps,-1), std::vector<double>(neps,-1),
                 std::vector<double>(neps,-1)};
    // sums over the weights below the large-weight region
    double whisto_sum2_fraction = 0;
    double whisto_sum_fraction = 0;
    double whisto_sum_abs_fraction = 0;
    int whisto_fills_fraction = 0;
    double fraction_pxs = (1-target_fraction)*whisto_abs_sum;
    // Only filled bins contribute, so start at the first filled bin, which can be
    // the underflow bin i=0 (one below would read bin -1).
    for (int i=wd.First();i<wd.Last()+1;i++) {
      if (p_whisto->Value(i)!=0) {
        double w = wd.BinWeight(i);
        //it is rounded up the target_fraction -> for fraction of 0 largest weight is picked
        if ((whisto_sum_abs_fraction+(p_whisto_pos->Value(i)+p_whisto_neg->Value(i))*w)>fraction_pxs) break;
        whisto_sum_abs_fraction += p_whisto->Value(i)*w;
        whisto_sum_fraction += p_whisto_pos->Value(i)*w;
        whisto_sum_fraction -= p_whisto_neg->Value(i)*w;
        whisto_sum2_fraction += p_whisto->Value(i)*w*w;
        whisto_fills_fraction += p_whisto->Value(i);
      }
    }

    //sums of |w|, w^2 and number of the points below the current bin edge
    double this_cutxs_abs = 0.;
    double this_cutxs2 = 0.;
    double this_cnt = 0.;
    int curr_epsilon_max_manual_index = neps-1;
    double next_pxs_manual = whisto_abs_sum*(1-exp(log(10.)*epsilon_max_values[curr_epsilon_max_manual_index]));
    for (int i=wd.First()-1;i<wd.Last()+1;i++) {
      // i=-1 if the underflow bin is filled
      if (i>=0) {
        double w = wd.BinWeight(i);
        this_cutxs_abs+= p_whisto->Value(i) * w;
        this_cutxs2+= p_whisto->Value(i) * pow(w,2);
        this_cnt+= p_whisto->Value(i);
      }
      //manual epsilon_max definition: all epsilon values whose threshold is
      //crossed in this bin, as for the chosen one in Process_Integrator::GetMaxEps()
      while (curr_epsilon_max_manual_index>=0 and this_cutxs_abs>=next_pxs_manual) {
        // reduced maximum, efficiency and statistical dilution alpha (eq. (39) in
        // arXiv:2506.06203v2) as for the chosen epsilon
        const Weight_Distribution::Unweighting u(wd.Unweight(i,this_cutxs_abs,this_cutxs2,this_cnt));
        const double fin_w_max(u.max), mean_efficiency(u.efficiency);
        msg_Debugging() << "Manual: " << epsilon_max_values[curr_epsilon_max_manual_index] << ": "<< mean_efficiency << std::endl;
        double mean_efficiency_fraction = (whisto_fills-this_cnt+(this_cutxs_abs-whisto_sum_abs_fraction)/fin_w_max)/(whisto_fills-whisto_fills_fraction);
        if (this_cutxs_abs<whisto_sum_abs_fraction) {//when over fraction, then efficiency is 1
          mean_efficiency_fraction = 1;
        }
        //in one variable, because "whisto_sum-whisto_sum_fraction" can be 0, but cancels in product
        double alpha_times_beta_fraction = 0;
        if (this_cutxs_abs>whisto_sum_abs_fraction) {//alpha is const else, because wmax is smaller than lowest w of fraction -> wmax cancels -> const
          alpha_times_beta_fraction = (whisto_sum*whisto_sum/whisto_fills*(whisto_abs_sum-whisto_sum_abs_fraction)/mean_efficiency)/(whisto_abs_sum)*(1.0/fin_w_max)/(((-whisto_sum_abs_fraction+this_cutxs_abs+(whisto_sum2-this_cutxs2)/fin_w_max)));
        } else {
          alpha_times_beta_fraction = (whisto_sum*whisto_sum/whisto_fills*(whisto_abs_sum-whisto_sum_abs_fraction)/mean_efficiency)/(whisto_abs_sum/mean_efficiency_fraction)*1.0/((whisto_sum2-whisto_sum2_fraction));
        }
        res.wmax[curr_epsilon_max_manual_index] = fin_w_max;
        res.alpha[curr_epsilon_max_manual_index] = u.alpha;
        res.alpha_beta_fraction[curr_epsilon_max_manual_index] = alpha_times_beta_fraction;
        res.efficiency[curr_epsilon_max_manual_index] = mean_efficiency*whisto_fills/p_whisto->Fills();//directly multiply with cut efficiency for manual definition
        res.genperacc[curr_epsilon_max_manual_index] = wd.GeneratedPerAccepted(fin_w_max,i,this_cutxs_abs,mean_efficiency*whisto_fills);
        if (--curr_epsilon_max_manual_index>=0)
          next_pxs_manual = whisto_abs_sum*(1-exp(log(10.)*epsilon_max_values[curr_epsilon_max_manual_index]));
      }
    }
    return res;
  };

  // An empty weight histogram has returned in GetMaxEps(), so every entry is set
  // below or stays -1 (no value for this epsilon).
  const Eps_Scan eps_scan(scan(m_large_weight_fraction));
  vector<double> wmax_manual_list(eps_scan.wmax);
  vector<double> alpha_manual_list(eps_scan.alpha);
  vector<double> alpha_manual_fraction_list(eps_scan.alpha_beta_fraction);
  vector<double> efficiency_manual_list(eps_scan.efficiency);
  // full unweighting and weighted events: no repetitions
  vector<double> genperacc_manual_list(eps_scan.genperacc);
  genperacc_manual_list.resize(neps+2,1.);
  wmax_manual_list.resize(neps+2,-1);
  alpha_manual_list.resize(neps+2,-1);
  efficiency_manual_list.resize(neps+2,-1);
  //unweighted with eps=0.0
  std::vector<double> unweighted_effiandeffevperev = pi.TotalEffiAndEffEvPerEv(1);
  efficiency_manual_list[neps]=unweighted_effiandeffevperev[0]*whisto_fills/p_whisto->Fills();//directly multiply with cut efficiency for manual definition
  alpha_manual_list[neps]=unweighted_effiandeffevperev[1];
  wmax_manual_list[neps]=wd.WeightMax();
  //weighted: every point that passes the cuts is an event, so that the efficiency
  //is the cut efficiency, as in the entries above, and alpha that of the weights
  efficiency_manual_list[neps+1]=double(whisto_fills)/p_whisto->Fills();
  std::vector<double> weighted_effiandeffevperev = pi.TotalEffiAndEffEvPerEv(0);
  alpha_manual_list[neps+1]=weighted_effiandeffevperev[1];
  wmax_manual_list[neps+1]=1;
  //save number of generatead events after cuts
  m_fills_map[name] = whisto_fills;//only to check average fill of weight-histo for Warning-printing
  m_efficiency_manual_map[name] = efficiency_manual_list;
  m_alpha_manual_map[name] = alpha_manual_list;
  m_alpha_manual_fraction_map[name] = alpha_manual_fraction_list;
  m_wmax_manual_map[name] = wmax_manual_list;
  m_genperacc_manual_map[name] = genperacc_manual_list;

  //the same scan for all fractions
  const std::vector<double> &fraction_values(m_epsilon_values);
  vector<vector<double>> alpha_manual_fscan_list(fraction_values.size());
  vector<vector<double>> efficiency_manual_fscan_list(fraction_values.size());
  for (size_t fi=0;fi<fraction_values.size();fi++) {
    const Eps_Scan fraction_scan(scan(exp(log(10.)*fraction_values[fi])));
    alpha_manual_fscan_list[fi] = fraction_scan.alpha_beta_fraction;
    efficiency_manual_fscan_list[fi] = fraction_scan.efficiency;
  }
  m_efficiency_manual_fscan_map[name] = efficiency_manual_fscan_list;
  m_alpha_manual_fscan_map[name] = alpha_manual_fscan_list;
}

Timing_Statistics::Sums &Timing_Statistics::Sums::operator+=(const Sums &sums)
{
  ntrial+=sums.ntrial;
  ttrial+=sums.ttrial;
  nacc+=sums.nacc;
  tafter+=sums.tafter;
  nkept+=sums.nkept;
  ncopy+=sums.ncopy;
  trerun+=sums.trerun;
  return *this;
}

void Timing_Statistics::SetSubprocesses(const std::vector<Process_Base*> &procs)
{
  for (Process_Base *proc : procs) {
    if (proc->IsGroup()) {
      std::vector<Process_Base*> children;
      for (size_t i(0);i<proc->Size();++i) children.push_back((*proc)[i]);
      SetSubprocesses(children);
    }
    else m_timings[proc->Name()];
  }
}

void Timing_Statistics::ReadTimingFile()
{
  // The timing of previous runs, e.g. of a short pilot run, is known before the
  // integration results are set up, where it can be used.
  if (m_timingpath=="" || !FileExists(m_timingpath+".zip")) return;
  const std::string path(m_timingpath+"/");
  My_In_File::OpenDB(path);
  for (auto &[name, timing] : m_timings) {
    My_In_File from(path+name);
    if (!from.Open()) continue;
    std::string fname;
    Sums &prior(timing.prior);
    *from>>fname>>prior.ntrial>>prior.ttrial>>prior.nacc>>prior.tafter
         >>prior.nkept>>prior.ncopy>>prior.trerun;
    if (from->fail() || fname!=name) {
      msg_Error()<<METHOD<<"(): Corrupted timing information for '"
                 <<name<<"' in '"<<m_timingpath<<"', ignored."<<std::endl;
      prior=Sums();
    }
  }
  My_In_File::CloseDB(path);
  msg_Info()<<"Read the timing of previous runs from '"
            <<m_timingpath<<".zip'."<<std::endl;
}

void Timing_Statistics::WriteTimingFile() const
{
  // Only runs whose event generation was timed add to the timing file.
  if (m_timingpath=="" || !Active()) return;
  const std::string path(m_timingpath+"/");
  My_Out_File::OpenDB(path);
  for (const auto &[name, timing] : m_timings) {
    const Sums sums(CurrentSums(name));
    if (sums.ntrial==0.) continue;
    My_Out_File outfile(path+name);
    if (!outfile.Open()) continue;
    outfile->precision(16);
    *outfile<<name<<" "<<sums.ntrial<<" "<<sums.ttrial<<" "<<sums.nacc
            <<" "<<sums.tafter<<" "<<sums.nkept<<" "<<sums.ncopy
            <<" "<<sums.trerun<<"\n";
  }
  My_Out_File info(path+"Info");
  if (info.Open()) {
    // The timing depends on the machine: the processor, if known, and the date.
    std::string cpu("unknown");
    std::ifstream cpuinfo("/proc/cpuinfo");
    for (std::string line;std::getline(cpuinfo,line);)
      if (line.find("model name")==0 && line.find(':')!=std::string::npos) {
        cpu=line.substr(line.find(':')+2);
        break;
      }
    *info<<"# Sherpa timing of the event generation per subprocess:\n"
         <<"# name, trials, their time [s], accepted events, time after"
         <<" acceptance [s], kept events, repetitions for an overweight,"
         <<" re-run of the pilot run [s] (part of the time after acceptance)\n"
         <<"cpu: "<<cpu<<"\n"
         <<"written: "<<rpa->gen.Timer().StrFTime("%Y-%m-%d %H:%M:%S")<<"\n";
    // added to the archive only while it is open
    info.Close();
  }
  My_Out_File::CloseDB(path);
  msg_Info()<<"Wrote the timing of the event generation to '"
            <<m_timingpath<<".zip'."<<std::endl;
}

Timing_Statistics::Sums Timing_Statistics::CurrentSums(const std::string &name) const
{
  // The accepted, repeated (for an overweight, see
  // SHERPA::Signal_Processes::Treat()) and kept events are counted in every run,
  // their time only if the trials are timed, so that they are only taken together
  // with timed trials.
  const auto timing(m_timings.find(name));
  Sums sums(timing==m_timings.end() ? Sums() : timing->second.prior);
  const auto sub(m_subprocesses.find(name));
  if (sub==m_subprocesses.end() || sub->second.n[size_t(Type::total)]==0) return sums;
  const Subprocess &run(sub->second);
  sums.ntrial+=run.n[size_t(Type::total)];
  sums.ttrial+=run.sum[size_t(Type::total)];
  sums.nacc+=run.n[size_t(Type::gen)];
  sums.tafter+=run.sum[size_t(Type::overhead_after_kept)]
               +run.sum[size_t(Type::overhead_after)];
  sums.nkept+=run.n[size_t(Type::kept)];
  sums.ncopy+=run.n[size_t(Type::copy)];
  sums.trerun+=run.sum[size_t(Type::rerun)];
  return sums;
}

void Timing_Statistics::UpdateTimings()
{
  Sums all;
  for (auto &[name, timing] : m_timings) {
    timing.current=CurrentSums(name);
    all+=timing.current;
  }
  m_timed=all.ntrial>0.;
  // the averages: without any timing no time and everything kept
  const Rates rates(OwnRates(all));
  m_averages.ttrial=rates.ttrial>=0. ? rates.ttrial : 0.;
  m_averages.tafter=rates.tafter>=0. ? rates.tafter : 0.;
  m_averages.kept=rates.kept>=0. ? rates.kept : 1.;
  m_averages.rerun=rates.rerun>=0. ? rates.rerun : 0.;
}

Timing_Statistics::Sums Timing_Statistics::TimingSums(const std::string &name) const
{
  const auto timing(m_timings.find(name));
  return timing==m_timings.end() ? Sums() : timing->second.current;
}

Timing_Statistics::Rates Timing_Statistics::OwnRates(const Sums &sums)
{
  Rates rates{-1.,-1.,-1.,-1.};
  if (sums.ntrial>0.) rates.ttrial=sums.ttrial/sums.ntrial;
  // per generated event, i.e. accepted event or repetition of one for its
  // overweight, since the number of repetitions depends on Max_Epsilon;
  // without the re-run of the pilot run, which only accepted events have
  const double ngen(sums.nacc+sums.ncopy);
  if (ngen>0.) {
    rates.tafter=(sums.tafter-sums.trerun)/ngen;
    rates.kept=sums.nkept/ngen;
    rates.rerun=sums.nacc>0. ? sums.trerun/sums.nacc : 0.;
  }
  return rates;
}

Timing_Statistics::Rates Timing_Statistics::GetRates(const Sums &sums) const
{
  const Rates own(OwnRates(sums));
  return {own.ttrial>=0. ? own.ttrial : m_averages.ttrial,
          own.tafter>=0. ? own.tafter : m_averages.tafter,
          own.kept>=0. ? own.kept : m_averages.kept,
          own.rerun>=0. ? own.rerun : m_averages.rerun};
}

void Timing_Statistics::SumOverRanks()
{
#ifdef USING__MPI
  // With MPI every rank generates its share of the events (EVENTS/size), the
  // report and the timing file (written by rank 0) are of all of them. The
  // subprocesses with trials differ between the ranks, hence first the names.
  if (mpi->Size()<2) return;
  std::string names;
  for (const auto &[name, sub] : m_subprocesses) names+=name+"\n";
  std::set<std::string> all;
  for (const std::string &rank : mpi->AllgatherStrings(names)) {
    std::istringstream in(rank);
    for (std::string name;std::getline(in,name);) all.insert(name);
  }
  std::vector<long int> n;
  std::vector<double> sums;
  for (const std::string &name : all) {
    const Subprocess &sub(m_subprocesses[name]);
    n.insert(n.end(),sub.n.begin(),sub.n.end());
    sums.insert(sums.end(),sub.sum.begin(),sub.sum.end());
    sums.insert(sums.end(),sub.sum2.begin(),sub.sum2.end());
  }
  mpi->Allreduce(n.data(),n.size(),MPI_LONG,MPI_SUM);
  mpi->Allreduce(sums.data(),sums.size(),MPI_DOUBLE,MPI_SUM);
  size_t i(0), j(0);
  for (const std::string &name : all) {
    Subprocess &sub(m_subprocesses[name]);
    for (long int &x : sub.n) x=n[i++];
    for (double &x : sub.sum) x=sums[j++];
    for (double &x : sub.sum2) x=sums[j++];
  }
#endif
}

std::map<std::string, double> Timing_Statistics::TimeMapAll() const
{
  std::map<std::string, double> time_map;
  for (const auto &[name, sub] : m_subprocesses)
    for (size_t t(0);t<size_t(Type::size);++t) {
      time_map[std::string("sum_")+s_typenames[t]+"_"+name]=sub.sum[t];
      time_map[std::string("sum2_")+s_typenames[t]+"_"+name]=sub.sum2[t];
    }
  return time_map;
}

std::map<std::string, long int> Timing_Statistics::NumberMapAll() const
{
  std::map<std::string, long int> number_map;
  for (const auto &[name, sub] : m_subprocesses)
    for (size_t t(0);t<size_t(Type::size);++t)
      number_map[std::string("n_")+s_typenames[t]+"_"+name]=sub.n[t];
  return number_map;
}

void Timing_Statistics::Report(const std::function<void()> &finish,
                               const double measured_neff_per_event)
{
  // on all ranks, before the report and the timing file (in finish)
  SumOverRanks();
  //calculate sum_map etc.
  std::map<std::string, double>  time_map = TimeMapAll();
  std::map<std::string, long int> number_map = NumberMapAll();
  std::map<std::string, double>  xsec_map = m_xsec_map;
  // All subprocesses, including those without a trial in the event generation,
  // which have no entries in time_map and number_map.
  std::vector<std::string> subprocesses;
  for (auto const& [key, val] : xsec_map) subprocesses.push_back(key);
  std::vector<std::string> num_types = {"total", "trial", "PS", "ME", "gen", "overw", "maxoverw", "kept"};//
  std::map<std::string, double>  sum_map;
  std::map<std::string, double>  sum_mult_map;//defined as double to simplify following divisions
  for (const std::string& num_type : num_types) {
    sum_map[num_type] = 0;
  }
  for (const std::string& sub_name : subprocesses) {
    for (const std::string& num_type : num_types) {
      sum_map[num_type] += number_map["n_"+num_type+"_"+sub_name];
      std::string mult=sub_name.substr(0,4);
      if (sum_mult_map.find(mult+"_"+num_type) == sum_mult_map.end()) {
        sum_mult_map[mult+"_"+num_type] = 0;
      }
      sum_mult_map[mult+"_"+num_type] += number_map["n_"+num_type+"_"+sub_name];
    }
  }
  
  //calculate sudakov_efficiency per process (needs sum_map etc.)
  double sepsum = 0;
  std::map<std::string, double> sudakov_efficiency;
  //uncorrelated between subprocesses
  std::map<std::string, double> sudakov_efficiency_up;
  std::map<std::string, double> sudakov_efficiency_down;
  //correlated between subprocesses
  std::map<std::string, double> sudakov_efficiency_up_corr;
  std::map<std::string, double> sudakov_efficiency_down_corr;
  double average_sudakov = sum_map["kept"]/sum_map["gen"];
  for (const std::string& sub_name : subprocesses) {
	if (number_map["n_kept_"+sub_name]>0) {//take sub specific
	  sudakov_efficiency[sub_name] = number_map["n_kept_"+sub_name]*1.0/number_map["n_gen_"+sub_name];
	  double d_sud = sqrt(number_map["n_kept_"+sub_name]*1.0*max(1L, number_map["n_gen_"+sub_name]-number_map["n_kept_"+sub_name])/pow(number_map["n_gen_"+sub_name],3));
	  sudakov_efficiency_up[sub_name] = sudakov_efficiency[sub_name]+d_sud;
	  sudakov_efficiency_down[sub_name] = sudakov_efficiency[sub_name]-d_sud;
	  sudakov_efficiency_up_corr[sub_name] = sudakov_efficiency[sub_name];
	  sudakov_efficiency_down_corr[sub_name] = sudakov_efficiency[sub_name];
	} else {
	  std::string mult=sub_name.substr(0,4);
	  if (sum_mult_map.find(mult+"_kept") != sum_mult_map.end() and sum_mult_map[mult+"_kept"]>0) {
	    //assume average of same multi: e.g. 2_6
	    sudakov_efficiency[sub_name] = sum_mult_map[mult+"_kept"]/sum_mult_map[mult+"_gen"];
	  } else {
	    //assume average of whole sample
	    sudakov_efficiency[sub_name] = sum_map["kept"]/sum_map["gen"];
	  }
	  sudakov_efficiency_up[sub_name] = sudakov_efficiency[sub_name];
	  sudakov_efficiency_down[sub_name] = sudakov_efficiency[sub_name];
	  sudakov_efficiency_up_corr[sub_name] = 1.0;
	  sudakov_efficiency_down_corr[sub_name] = 0.0;
	}
	//msg_Info() << sub_name << ": sudakov_efficiency[sub_name]: " << sudakov_efficiency[sub_name] << std::endl;
	double this_sepsum = time_map["sum_overhead_after_"+sub_name]+time_map["sum_overhead_after_kept_"+sub_name]+time_map["sum_total_"+sub_name];
	sepsum += this_sepsum;
  }
  // For unweighted events a hard event with an overweight is repeated with unit
  // weight, see Signal_Processes::Treat(), so that sudakov_efficiency counts the
  // kept events including these repetitions per accepted hard event. The cross
  // section and the statistical dilution alpha refer to the hard events, each
  // counted once with its overweight, i.e. to the kept events without the
  // repetitions. For other event types both are the same.
  std::map<std::string, double> sudakov_efficiency_hard;
  double sum_keptcopy = 0;
  for (const std::string& sub_name : subprocesses)
    sum_keptcopy += number_map["n_keptcopy_"+sub_name];
  const double hard_fraction_all = sum_map["kept"]>0 ? 1.-sum_keptcopy/sum_map["kept"] : 1.;
  for (const std::string& sub_name : subprocesses) {
    const double nkept(number_map["n_kept_"+sub_name]);
    const double hard_fraction = nkept>0 ? 1.-number_map["n_keptcopy_"+sub_name]/nkept : hard_fraction_all;
    sudakov_efficiency_hard[sub_name] = sudakov_efficiency[sub_name]*hard_fraction;
  }
  // The tables below scan Max_Epsilon, for which the number of repetitions per
  // accepted event differs from that of this run. They therefore take the kept
  // events and the time after acceptance per generated event (accepted event or
  // repetition), and the generated events per accepted one of the scanned
  // epsilon from the weight histogram, see Process_Integrator::GetMaxEps(). A
  // repetition is assumed to take as long (apart from the re-run of the pilot
  // run, see time_after_acceptance below) and to be vetoed as often as the
  // accepted event, whose hard process it shares, so that the kept events per
  // generated event also give the kept hard events per accepted one.
  std::map<std::string, double> gen_per_acc_run;
  std::map<std::string, double> sudakov_gen, sudakov_gen_up, sudakov_gen_down;
  std::map<std::string, double> sudakov_gen_up_corr, sudakov_gen_down_corr;
  for (const std::string& sub_name : subprocesses) {
    const double ngen(number_map["n_gen_"+sub_name]);
    const double c(ngen>0 ? (ngen+number_map["n_copy_"+sub_name])/ngen : 1.);
    gen_per_acc_run[sub_name] = c;
    sudakov_gen[sub_name] = sudakov_efficiency[sub_name]/c;
    sudakov_gen_up[sub_name] = sudakov_efficiency_up[sub_name]/c;
    sudakov_gen_down[sub_name] = sudakov_efficiency_down[sub_name]/c;
    sudakov_gen_up_corr[sub_name] = sudakov_efficiency_up_corr[sub_name]/c;
    sudakov_gen_down_corr[sub_name] = sudakov_efficiency_down_corr[sub_name]/c;
  }
  Settings& s = Settings::GetMainSettings();
  double timing_statistics_large_weight_fraction=s["TIMING_STATISTICS_LARGE_WEIGHT_FRACTION"].SetDefault(0.001).Get<double>();
  double timing_statistics_det_sim=s["TIMING_STATISTICS_DET_SIM_IN_S"].SetDefault(0.0).Get<double>();
  int timing_statistics=s["TIMING_STATISTICS"].SetDefault(0).Get<int>();
  // Power p of alpha in the selection weight, see PHASIC::Process_Integrator::SelectionAlphaExponent()
  const size_t swmode=s["SELECTION_WEIGHT_MODE"].SetDefault(0).Get<int>();
  auto alpha_power = [swmode](const double alpha) {
    return PHASIC::Process_Integrator::SelectionAlphaPower(alpha,swmode);
  };
  // Kish denominator term sigma_i^2/(alpha_i*N_i) of one subprocess with N_i
  // accepted events, such that the dilution of the combined sample is
  // (sum sigma)^2/(sum N_i * sum sigma_i^2/(alpha_i*N_i)) for any allocation N_i.
  auto kish_term = [](const double xsec, const double alpha, const double nacc) {
    return (alpha>0. && nacc>0.) ? xsec*xsec/(alpha*nacc) : 0.;
  };
  // SELECTION_WEIGHT_MODE 3 samples the time-optimal selection, which the tables
  // below then show as well
  int m_min_tot_unc_per_day=s["TIMING_STATISTICS_MIN_UNC_PER_DAY"].SetDefault(0).Get<int>() || swmode==3;//min tot unc per computing time
  //only for the prediction tables below: the sampling itself follows SELECTION_WEIGHT_MODE
  int generation_mode=ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"));
  //calculate chosen effevperev (needs sudakov_efficiency)
  std::map<std::string, double> chosen_alpha_map = m_chosen_alpha_map;
  std::map<std::string, double> chosen_efficiency_map = m_chosen_efficiency_map;
  double sum_p_unw = 0;
  double sum_p_eff_sign = 0;
  double sum_kish = 0;
  // the same for the events, which carry the weights without the enhancement
  // (cross sections xsunenhpersel times those of the selection, Neff/N
  // alpha_unenh), whose value the measured one is
  double sum_p_eff_sign_unenh = 0;
  double sum_kish_unenh = 0;
  bool enhanced = false;
  for (auto const& [key, val] : chosen_alpha_map) {
    std::string sub_name = key;
    // A subprocess without accepted events, e.g. without any point that passed
    // the cuts, has efficiency and alpha 0 (weighted events: -1) and contributes
    // nothing to the sample; its values would give 0/0 below.
    if (!(chosen_efficiency_map[sub_name]>0.) || !(chosen_alpha_map[sub_name]>0.)) continue;
    // Accepted events of the subprocess. For (partially) unweighted events they
    // follow from its selection weight, eff*|sigma|/(eff*alpha^p). For weighted
    // events the selection weight is that of the weighted sample including the
    // points that fail the cuts, which are not generated, and for
    // SELECTION_WEIGHT_MODE 3 it depends on the timing, which changes during the
    // run, so the generated events of this run are taken; a subprocess without
    // any does not contribute.
    double nacc;
    if (generation_mode==0 || swmode==3) {
      nacc = number_map["n_gen_"+sub_name];
      if (nacc==0.) continue;
    } else {
      double curr_xsec = dabs(xsec_map[sub_name])/chosen_efficiency_map[sub_name]/alpha_power(chosen_alpha_map[sub_name]);
      nacc = chosen_efficiency_map[sub_name]*curr_xsec;
    }
    // generated events including the repetitions, effective events of the
    // hard events
    sum_p_unw += nacc*sudakov_efficiency[sub_name];
    sum_p_eff_sign += xsec_map[sub_name]*sudakov_efficiency_hard[sub_name];
    sum_kish += kish_term(xsec_map[sub_name],chosen_alpha_map[sub_name],nacc)*sudakov_efficiency_hard[sub_name];
    const double xsunenhpersel = m_chosen_xsunenhpersel_map[sub_name];
    const double alpha_unenh = m_chosen_alpha_unenh_map[sub_name];
    if (xsunenhpersel!=1. || alpha_unenh!=chosen_alpha_map[sub_name]) enhanced = true;
    sum_p_eff_sign_unenh += xsunenhpersel*xsec_map[sub_name]*sudakov_efficiency_hard[sub_name];
    if (xsunenhpersel!=0.)
      sum_kish_unenh += kish_term(xsunenhpersel*xsec_map[sub_name],alpha_unenh,nacc)*sudakov_efficiency_hard[sub_name];
  }
  double chosen_effevperev = pow(sum_p_eff_sign,2)/(sum_p_unw*sum_kish);
  // the value expected from the integration, and the one of the generated sample
  // (braces: msg_Info() is an if statement itself)
  if (enhanced) {
    msg_Info()<<"with "<< chosen_effevperev << " Neff/evt of the enhanced distribution, "
              <<pow(sum_p_eff_sign_unenh,2)/(sum_p_unw*sum_kish_unenh)
              <<" of the events (measured: "<<measured_neff_per_event<<")"<<std::endl;
  } else {
    msg_Info()<<"with "<< chosen_effevperev << " Neff/evt (measured: "
              <<measured_neff_per_event<<")           "<<std::endl;
  }
  finish();

  if (not timing_statistics) return;
  double m_ovwth = s["OVERWEIGHT_THRESHOLD"].SetDefault(1e12).Get<double>();

  //loop over subprocesses
  std::vector<std::string> sum_types = {"total", "PS", "ME", "overhead", "overhead_after_kept", "overhead_after", "rerun", "pass"};//
  std::map<std::string, double> total;
  for (const std::string& sum_type : sum_types) {
    total[sum_type] = 0;
  }
  for (const std::string& sub_name : subprocesses) {
      // subprocesses without a trial in the event generation have no timing
      if (timing_statistics>4 && number_map["n_trial_"+sub_name]>0) {
	  msg_Info() << std::endl;
	  for (const std::string& num_type : num_types) {
	    msg_Info()<<sub_name<<" : "<< "n_"<<num_type<<": "<<number_map["n_"+num_type+"_"+sub_name]<<std::endl;
	  }
	  for (const std::string& sum_type : sum_types) {
	    if (sum_type=="overhead") continue;
	    printTime(sub_name, sum_type, time_map, number_map);
	  }
	  printEffi(sub_name, "Cut", "ME", "trial", number_map);
	  printEffi(sub_name, "Unweighting", "gen", "ME", number_map);
	  printEffi(sub_name, "Total", "gen", "trial", number_map);
	  double w = time_map["sum_PS_"+sub_name]+time_map["sum_ME_"+sub_name];
	  msg_Info()<< sub_name << " : "<<"Summed time: "<<w<<" s"<<std::endl;
      }
      total["PS"] += time_map["sum_PS_"+sub_name];
      total["ME"] += time_map["sum_ME_"+sub_name];
      total["overhead"] += time_map["sum_total_"+sub_name]-(time_map["sum_PS_"+sub_name]+time_map["sum_ME_"+sub_name]);

      double w = time_map["sum_total_"+sub_name];
      if (timing_statistics>4) {
        msg_Info()<< sub_name << " : "<<"Total time: "<<w<<" s"<<std::endl;
      }
      total["total"] += w;
      w = time_map["sum_overhead_after_kept_"+sub_name];
      if (timing_statistics>4) {
        msg_Info()<< sub_name << " : "<<"overhead_after_kept time: "<<w<<" s"<<std::endl;
      }
      total["overhead_after_kept"] += w;
      w = time_map["sum_overhead_after_"+sub_name];
      if (timing_statistics>4) {
        msg_Info()<< sub_name << " : "<<"overhead_after time: "<<w<<" s"<<std::endl;
      }
      total["overhead_after"] += w;
      // contained in overhead_after_kept and overhead_after
      total["rerun"] += time_map["sum_rerun_"+sub_name];
      // contained in total
      total["pass"] += time_map["sum_pass_"+sub_name];
  }
  if (timing_statistics>4) {
    for (const std::string& num_type : num_types) {
      msg_Info()<<"sum_map['n_"<<num_type<<"']: "<<sum_map[num_type]<<std::endl;
    }
    for ( const auto &myPair : sum_mult_map) {
      msg_Info()<<"sum_mult_map['"<<myPair.first<<"']: "<<sum_mult_map[myPair.first]<<std::endl;
    }
    for (const std::string& sum_type : sum_types) {
      msg_Info()<<"total['"<<sum_type<<"']: "<<total[sum_type]<<std::endl;
    }
  }
  //following for chosen epsilon max
  //Total time and splitting into unweighting steps
  total["overhead_during"] = total["overhead"];
  total["overhead_after"] = total["overhead_after_kept"]+total["overhead_after"];
  if (timing_statistics>4) {
    msg_Info()<<std::endl<<"Total time: "<< total["total"]+total["overhead_after"] <<" s"<<std::endl;
    msg_Info()<<" (It sums up to 100%. 'overhead' is split into 'during' and 'after' unweighting.)"<<std::endl;
    for (const std::string& sum_type : {"PS", "ME", "overhead_during", "overhead_after"}) {
      msg_Info()<<" "<< std::right<<std::setw(2) << round(total[sum_type]/(total["total"]+total["overhead_after"])*100)<<"% in '"<<sum_type<<"'"<<std::endl;
    }
  }
  if (timing_statistics>4) msg_Info() << "Total separate sum: " << sepsum << "s resulting in: " << 60*60*24/sepsum*sum_map["kept"] << "evts/day" << std::endl;

  //epsilon_max scan manual definition
  std::vector<double> epsilon_values = m_epsilon_values;
  std::vector<double> fraction_values = m_epsilon_values;
  std::map<std::string, std::vector<double>> alpha_manual_map = m_alpha_manual_map;
  std::map<std::string, std::vector<double>> wmax_manual_map = m_wmax_manual_map;
  std::map<std::string, std::vector<double>> efficiency_manual_map = m_efficiency_manual_map;
  // rows: the scanned Max_Epsilon values, full unweighting (size), weighted
  // (size+1) and partially unweighted with Max_Epsilon=1 (size+2)
  std::vector<double> mean_manual_alpha(epsilon_values.size()+3, -1);
  std::vector<double> mean_manual_events(epsilon_values.size()+3, -1);
  std::vector<double> mean_manual_eff_events(epsilon_values.size()+3, -1);
  std::vector<double> mean_manual_events_up(epsilon_values.size()+1, -1);
  std::vector<double> mean_manual_events_down(epsilon_values.size()+1, -1);
  std::vector<std::map<std::string, double>> mean_manual_events_time(epsilon_values.size()+1);
  int optimal_manual_i = 0;
  double optimal_manual_sum_t_trial = 0;
  // Sum of |xsec| of all subprocesses, for the shares in the tables below. Taken
  // from xsec_map and not accumulated in the scan, whose maps stay empty for
  // Max_Epsilon=0 (GetMaxEps() is not called then).
  double plain_xsec_sum = 0;
  for (auto const& [key, val] : xsec_map) plain_xsec_sum += dabs(val);
  // Time per trial of a subprocess and per generated event after acceptance
  // (shower etc.), measured in this run. A subprocess without trials or without
  // accepted events gets 0, which underestimates its time; see the warning on
  // untimed subprocesses below.
  auto time_per_trial = [&](const std::string &sub_name) {
    const long int ntot = number_map["n_total_"+sub_name];
    return ntot>0 ? time_map["sum_total_"+sub_name]/ntot : 0.;
  };
  // Time after acceptance per accepted event with gen generated events (the
  // accepted one and its repetitions), including the detector simulation of the
  // kept ones. The re-run of the pilot run (see
  // Matrix_Element_Handler::GenerateOneTrialEvent()) is contained in the time
  // after acceptance, but occurs once per accepted event and not for the
  // repetitions, so it is taken out of the time per generated event.
  auto time_after_acceptance = [&](const std::string &sub_name, const double gen) {
    const long int nacc = number_map["n_gen_"+sub_name];
    const long int ngen = nacc+number_map["n_copy_"+sub_name];
    if (ngen==0) return 0.;
    const double rerun = time_map["sum_rerun_"+sub_name];
    const double after = (time_map["sum_overhead_after_kept_"+sub_name]+time_map["sum_overhead_after_"+sub_name]-rerun)/ngen;
    return rerun/nacc+gen*(after+sudakov_gen[sub_name]*timing_statistics_det_sim);
  };
  // Generated events per accepted one for the scanned epsilon i, see above;
  // repetitions only for unweighted events.
  std::map<std::string, std::vector<double>> genperacc_manual_map = m_genperacc_manual_map;
  auto gen_per_acc = [&](const std::string &sub_name, const size_t i) {
    if (generation_mode!=1) return 1.;
    const std::vector<double> &c(genperacc_manual_map[sub_name]);
    return (i<c.size() && c[i]>0.) ? c[i] : 1.;
  };
  // time per trial including the time after acceptance of the eff accepted
  // events per trial with gen generated events per accepted one
  auto trial_time = [&](const std::string &sub_name, const double eff, const double gen) {
    return time_per_trial(sub_name)+eff*time_after_acceptance(sub_name,gen);
  };
  for(int i=0; i < epsilon_values.size()+1; i++){
    double sum_t_trial = 0;
    double sum_p_unw = 0;
    double sum_p_eff_sign = 0;
    double sum_kish = 0;
    double sum_p_unw_up = 0;
    double sum_p_unw_down = 0;
    double sum_p_unw_up_corr = 0;
    double sum_p_unw_down_corr = 0;
    double sum_t_ME = 0;
    double sum_t_PS = 0;
    double sum_t_ov_during = 0;
    double sum_t_ov_after = 0;
    //double current_epsilon = epsilon_values[i];
    for (auto const& [key, val] : alpha_manual_map) {
	std::string sub_name = key;
	//std::cout << sub_name << std::endl;
	//need to weight with sampling probability. Why not sudakov? - bacause happens afterwards - but still more events needed for optimal eff events? no
	// Skip a subprocess without a valid value for this epsilon (-1: not set), which
	// would turn the sums into NaN or, for SELECTION_WEIGHT_MODE 1 and 2, into
	// finite but wrong numbers.
	if (!(efficiency_manual_map[sub_name][i]>0.) || !(alpha_manual_map[sub_name][i]>0.)) {
	  msg_Info() << "WARNING: for " << sub_name << " there is no alpha value for i=" << i << " corresponding to eps=" << exp(log(10)*epsilon_values[i]) << ", skipped." << std::endl;
	  continue;
	}
	double curr_xsec = dabs(xsec_map[sub_name])/efficiency_manual_map[sub_name][i]/alpha_power(alpha_manual_map[sub_name][i]);
	// generated events per accepted one for this epsilon
	const double gen = gen_per_acc(sub_name,i);
	double overhead_after = time_after_acceptance(sub_name,gen);
	double t_trial = trial_time(sub_name,efficiency_manual_map[sub_name][i],gen);
	if (m_min_tot_unc_per_day) curr_xsec = t_trial?dabs(xsec_map[sub_name])/sqrt(t_trial*efficiency_manual_map[sub_name][i]*alpha_manual_map[sub_name][i]):0;///(sudakov_efficiency[sub_name]?sudakov_efficiency[sub_name]:average_sudakov)
	sum_t_trial += t_trial*curr_xsec;
	// kept events including the repetitions, effective events of the hard events
	sum_p_unw += efficiency_manual_map[sub_name][i]*gen*sudakov_gen[sub_name]*curr_xsec;
	sum_p_eff_sign += xsec_map[sub_name]*sudakov_gen[sub_name];
	sum_kish += kish_term(xsec_map[sub_name],alpha_manual_map[sub_name][i],efficiency_manual_map[sub_name][i]*curr_xsec)*sudakov_gen[sub_name];

	//100% correlated for very few kept events
	sum_p_unw_up_corr += efficiency_manual_map[sub_name][i]*gen*sudakov_gen_up_corr[sub_name]*curr_xsec;
	sum_p_unw_down_corr += efficiency_manual_map[sub_name][i]*gen*sudakov_gen_down_corr[sub_name]*curr_xsec;
	//0% correlated for a lot kept events - could even make 2 sudakov uncertainties for this ...
	sum_p_unw_up += pow(efficiency_manual_map[sub_name][i]*gen*(sudakov_gen_up[sub_name]-sudakov_gen[sub_name])*curr_xsec,2);
	sum_p_unw_down += pow(efficiency_manual_map[sub_name][i]*gen*(sudakov_gen[sub_name]-sudakov_gen_down[sub_name])*curr_xsec,2);

	//split by evegen step
	if (number_map["n_total_"+sub_name]>0) {
	  sum_t_ME += time_map["sum_ME_"+sub_name]/number_map["n_total_"+sub_name]*curr_xsec;
	  sum_t_PS += time_map["sum_PS_"+sub_name]/number_map["n_total_"+sub_name]*curr_xsec;
	  sum_t_ov_during += (time_map["sum_total_"+sub_name]-time_map["sum_ME_"+sub_name]-time_map["sum_PS_"+sub_name])/number_map["n_total_"+sub_name]*curr_xsec;
	}
	sum_t_ov_after += overhead_after*efficiency_manual_map[sub_name][i]*curr_xsec;
    }
    mean_manual_alpha[i] = pow(sum_p_eff_sign,2)/(sum_p_unw*sum_kish);
    mean_manual_events[i] = 60*60*24/(sum_t_trial/sum_p_unw);
    mean_manual_eff_events[i] = mean_manual_events[i]*mean_manual_alpha[i];
    mean_manual_events_up[i] = 60*60*24/(sum_t_trial/(sum_p_unw_up_corr+sqrt(sum_p_unw_up)));
    mean_manual_events_down[i] = 60*60*24/(sum_t_trial/(sum_p_unw_down_corr-sqrt(sum_p_unw_down)));
    mean_manual_events_time[i]["ME"] = sum_t_ME;
    mean_manual_events_time[i]["PS"] = sum_t_PS;
    mean_manual_events_time[i]["ov_during"] = sum_t_ov_during;
    mean_manual_events_time[i]["ov_after"] = sum_t_ov_after;
    mean_manual_events_time[i]["sum"] = sum_t_trial;
    //"=" to update optimal_manual_sum_eff, if i=0 is optimal
    if (mean_manual_eff_events[i]>=mean_manual_eff_events[optimal_manual_i] && epsilon_values.size()>i) {
	optimal_manual_i=i;
	optimal_manual_sum_t_trial=sum_t_trial;
    }
  }
  //for weighted: take care of potentially non-optimal selection weight
  // Every selected trial that passes the cuts is an event. With the cut efficiency
  // eps of the subprocess, a trial takes the time of a trial of this run plus eps
  // times the time after acceptance, as in the scans above, and yields eps events.
  // The selection weight per trial is |sigma|/alpha_all^p with alpha_all =
  // eps*alpha the dilution of all trial points, see
  // Process_Integrator::SelectionWeight(). Weighted events have no pilot run: a
  // trial that passes the cuts is calculated once, with the variations. With the
  // pilot run, this is the re-run, which the time after acceptance contains, so
  // that the pilot trial that passed the cuts (sum_pass) is taken out.
  // Partially unweighted events with Max_Epsilon=1 are the same sample, every
  // trial that passes the cuts is accepted, but with the pilot run: their time
  // per trial is that of this run (trial_time), which includes it.
  auto weighted_trial_time = [&](const std::string &sub_name, const double eps) {
    const long int npass = number_map["n_pass_"+sub_name];
    const double pilot = (number_map["n_rerun_"+sub_name]>0 && npass>0) ?
      time_map["sum_pass_"+sub_name]/npass : 0.;
    return time_per_trial(sub_name)+eps*(time_after_acceptance(sub_name,1.)-pilot);
  };
  int i = epsilon_values.size()+1;
  double sum_t_trial = 0;
  double sum_t_trial_pilot = 0;
  sum_p_unw = 0;
  double sum_xsec = 0;
  double sum_complex = 0;
  double sum_effiselw = 0;
  for (auto const& [key, val] : alpha_manual_map) {
    std::string sub_name = key;
    //std::cout << sub_name << std::endl;
    const double eps = efficiency_manual_map[sub_name][i];
    const double alpha = alpha_manual_map[sub_name][i];
    if (!(eps>0.) || !(alpha>0.)) continue;
    const double selw = dabs(xsec_map[sub_name])/alpha_power(eps*alpha);
    const double nacc = eps*selw;
    // weighted events are not repeated for an overweight
    sum_t_trial += weighted_trial_time(sub_name,eps)*selw;
    sum_t_trial_pilot += trial_time(sub_name,eps,1.)*selw;
    sum_p_unw += sudakov_gen[sub_name]*nacc;

    sum_xsec += xsec_map[sub_name]*sudakov_gen[sub_name];
    sum_effiselw += sudakov_gen[sub_name]*nacc;
    //std::cout << " alpha_manual_map[sub_name][i]:" << alpha_manual_map[sub_name][i] << std::endl;
    //std::cout << " sudakov_efficiency[sub_name]:" << sudakov_efficiency[sub_name] << std::endl;
    //std::cout << " selw:" << selw << std::endl;
    //std::cout << " xsec_map[sub_name]:" << xsec_map[sub_name] << std::endl;
    //std::cout << " sum_complex+:" << pow(xsec_map[sub_name]*sudakov_efficiency[sub_name],2)/(alpha_manual_map[sub_name][i]*sudakov_efficiency[sub_name]*selw) << std::endl;
    sum_complex += pow(xsec_map[sub_name],2)*sudakov_gen[sub_name]/(alpha*nacc);
    //std::cout << " sum_complex:" << sum_complex << std::endl;
  }
  mean_manual_alpha[i] = pow(sum_xsec,2)/(sum_effiselw*sum_complex);//von Zettel
  mean_manual_events[i] = 60*60*24/(sum_t_trial/sum_p_unw);
  mean_manual_eff_events[i] = mean_manual_events[i]*mean_manual_alpha[i];
  mean_manual_alpha[i+1] = mean_manual_alpha[i];
  mean_manual_events[i+1] = 60*60*24/(sum_t_trial_pilot/sum_p_unw);
  mean_manual_eff_events[i+1] = mean_manual_events[i+1]*mean_manual_alpha[i+1];

  //same as above, but for fraction 0.001
  //epsilon_max scan manual definition
  std::map<std::string, std::vector<double>> alpha_manual_fraction_map = m_alpha_manual_fraction_map;
  std::vector<double> mean_manual_fraction_alpha(epsilon_values.size()+1, -1);
  std::vector<double> mean_manual_fraction_events(epsilon_values.size()+1, -1);
  std::vector<double> mean_manual_fraction_eff_events(epsilon_values.size()+1, -1);
  int optimal_manual_fraction_i = 0;
  double optimal_manual_fraction_sum_t_trial = 0;
  for(int i=0; i < epsilon_values.size(); i++){
    double sum_complex = 0;
    double sum_t_trial = 0;
    double sum_p_unw = 0;
    double sum_p_eff_sign = 0;
    for (auto const& [key, val] : alpha_manual_fraction_map) {
	std::string sub_name = key;
	//msg_Info() << sub_name << std::endl;
	//need to weight with sampling probability. Why not sudakov? - bacause happens afterwards - but still more events needed for optimal eff events? no
	if (!(efficiency_manual_map[sub_name][i]>0.) || !(alpha_manual_map[sub_name][i]>0.) ||
	    !(alpha_manual_fraction_map[sub_name][i]>0.)) {
	  msg_Info() << "WARNING: for " << sub_name << " there is no alpha value for i=" << i << " corresponding to eps=" << exp(log(10)*epsilon_values[i]) << ", skipped." << std::endl;
	  continue;
	}
	double curr_xsec = dabs(xsec_map[sub_name])/efficiency_manual_map[sub_name][i]/alpha_power(alpha_manual_map[sub_name][i]);
	const double gen = gen_per_acc(sub_name,i);
	double t_trial = trial_time(sub_name,efficiency_manual_map[sub_name][i],gen);
	if (m_min_tot_unc_per_day) curr_xsec = t_trial?dabs(xsec_map[sub_name])/sqrt(t_trial*efficiency_manual_map[sub_name][i]*alpha_manual_map[sub_name][i]):0;///(sudakov_efficiency[sub_name]?sudakov_efficiency[sub_name]:average_sudakov)
      sum_t_trial += t_trial*curr_xsec;
      sum_p_unw += efficiency_manual_map[sub_name][i]*gen*sudakov_gen[sub_name]*curr_xsec;
      sum_p_eff_sign += xsec_map[sub_name]*sudakov_gen[sub_name];
	//sum_complex += pow(xsec_map[sub_name]*sudakov_efficiency[sub_name],2)/(alpha_manual_fraction_map[sub_name][i]*dabs(xsec_map[sub_name])/alpha_manual_map[sub_name][i]*sudakov_efficiency[sub_name]);
	sum_complex += pow(xsec_map[sub_name],2)*sudakov_gen[sub_name]/(alpha_manual_fraction_map[sub_name][i]*efficiency_manual_map[sub_name][i]*curr_xsec);
	//sum_complex += dabs(xsec_map[sub_name])*sudakov_efficiency[sub_name]/(alpha_manual_fraction_map[sub_name][i]/alpha_manual_map[sub_name][i]);
    }
    mean_manual_fraction_alpha[i] = pow(sum_p_eff_sign,2)/(sum_p_unw*sum_complex);
    mean_manual_fraction_events[i] = 60*60*24/(sum_t_trial/sum_p_unw);
    mean_manual_fraction_eff_events[i] = mean_manual_fraction_events[i]*mean_manual_fraction_alpha[i];
    //"=" to update optimal_manual_sum_eff, if i=0 is optimal
    if (mean_manual_fraction_eff_events[i]>=mean_manual_fraction_eff_events[optimal_manual_fraction_i]) {
	optimal_manual_fraction_i=i;
	optimal_manual_fraction_sum_t_trial=sum_t_trial;
    }
  }





  //same as above, but for all fractions
  //fraction scan manual definition
  std::map<std::string, std::vector<std::vector<double>>> alpha_manual_fscan_map = m_alpha_manual_fscan_map;
  std::map<std::string, std::vector<std::vector<double>>> efficiency_manual_fscan_map = m_efficiency_manual_fscan_map;
  std::vector<double> mean_manual_alpha_fscan(fraction_values.size(), -1);
  std::vector<double> mean_manual_events_fscan(fraction_values.size(), -1);
  std::vector<double> mean_manual_eff_events_fscan(fraction_values.size(), -1);
  for(int fi=0; fi < fraction_values.size(); fi++){
    double sum_t_trial = 0;
    double sum_p_unw = 0;
    double sum_p_eff_sign = 0;
    double sum_kish = 0;
    for (auto const& [key, val] : alpha_manual_fscan_map) {
	std::string sub_name = key;
	//msg_Info() << "  " << sub_name << std::endl;
	double opt_t_trial = 0;
	double opt_p_unw = 0;
	double opt_p_eff = -1;
	double opt_p_eff_sign = 0;
	double opt_kish = 0;
	for(int i=0; i < epsilon_values.size(); i++){
	  //msg_Info() << "   " << i << std::endl;
	  if (!(efficiency_manual_fscan_map[sub_name][fi][i]>0.) || !(alpha_manual_fscan_map[sub_name][fi][i]>0.)) {
	    msg_Info() << "WARNING: for " << sub_name << " there is no alpha value for fraction=" << exp(log(10)*fraction_values[fi]) << " and eps=" << exp(log(10)*epsilon_values[i]) << ", skipped." << std::endl;
	    continue;
	  }
	  double curr_xsec = dabs(xsec_map[sub_name])/efficiency_manual_fscan_map[sub_name][fi][i]/alpha_power(alpha_manual_fscan_map[sub_name][fi][i]);
	  // the maximum, and so the repetitions, depend on epsilon only
	  const double gen = gen_per_acc(sub_name,i);
	  double t_trial = trial_time(sub_name,efficiency_manual_fscan_map[sub_name][fi][i],gen);
	  if (m_min_tot_unc_per_day) curr_xsec = t_trial?dabs(xsec_map[sub_name])/sqrt(t_trial*efficiency_manual_fscan_map[sub_name][fi][i]*alpha_manual_fscan_map[sub_name][fi][i]):0;///(sudakov_efficiency[sub_name]?sudakov_efficiency[sub_name]:average_sudakov)
	  double this_t_trial = t_trial*curr_xsec;
	  double this_p_unw = efficiency_manual_fscan_map[sub_name][fi][i]*gen*sudakov_gen[sub_name]*curr_xsec;
	  double this_p_eff = dabs(xsec_map[sub_name])*sudakov_gen[sub_name];
	  double this_p_eff_sign = xsec_map[sub_name]*sudakov_gen[sub_name];
	  if (opt_p_eff==-1 or opt_t_trial/opt_p_eff/(this_t_trial/this_p_eff)>1.0001 or (opt_t_trial/opt_p_eff/(this_t_trial/this_p_eff)>0.9999 and opt_p_eff/opt_p_unw/(this_p_eff/this_p_unw)<1)) {
	    opt_t_trial = this_t_trial;
	    opt_p_unw = this_p_unw;
	    opt_p_eff = this_p_eff;
	    opt_p_eff_sign = this_p_eff_sign;
	    opt_kish = kish_term(xsec_map[sub_name],alpha_manual_fscan_map[sub_name][fi][i],efficiency_manual_fscan_map[sub_name][fi][i]*curr_xsec)*sudakov_gen[sub_name];
	  }
	}
	sum_t_trial += opt_t_trial;
	sum_p_unw += opt_p_unw;
	sum_p_eff_sign += opt_p_eff_sign;
	sum_kish += opt_kish;
    }
    mean_manual_alpha_fscan[fi] = pow(sum_p_eff_sign,2)/(sum_p_unw*sum_kish);
    mean_manual_events_fscan[fi] = 60*60*24/(sum_t_trial/sum_p_unw);
    mean_manual_eff_events_fscan[fi] = mean_manual_events_fscan[fi]*mean_manual_alpha_fscan[fi];
  }








  
  //make nice final table IV (for chosen emax)
  if (timing_statistics>3) {
    msg_Out() << "┌────────────────────────────────┬────────────────┬─────────────────────────────────────────────────────────┐" << std::endl;
    msg_Out() << "│     sampling contribution      │                │                                                         │" << std::endl;
    msg_Out() << "│ xsec*enh  efficiency  stat.dil │ time |xsec*enh|│ subprocess                                              │" << std::endl;
    msg_Out() << "├────────────────────────────────┼────────────────┼─────────────────────────────────────────────────────────┤" << std::endl;
    const auto default_precision{msg_Out().precision()};
    msg_Out() << std::setprecision(3);
    for (const std::string& sub_name : subprocesses) {
      msg_Out()<<"│  "<< std::left<<std::setw(9) << xsec_map[sub_name]<<" ";
      msg_Out()<<" "<< std::left<<std::setw(9) << chosen_efficiency_map[sub_name]<<"";
      msg_Out()<<" "<< std::left<<std::setw(8) << chosen_alpha_map[sub_name]<<" ";
      double this_sepsum = time_map["sum_overhead_after_"+sub_name]+time_map["sum_overhead_after_kept_"+sub_name]+time_map["sum_total_"+sub_name];
      msg_Out() <<"│ " <<std::right<<std::setw(2) << round(this_sepsum/(total["overhead_after"]+total["total"])*100)<<"%  ";
      msg_Out() <<"  " <<std::right<<std::setw(4) << round(dabs(xsec_map[sub_name])/plain_xsec_sum*1000.)/10.<<"%   ";
      msg_Out() <<"│ " <<std::left<<std::setw(55)<< sub_name << " │" << std::endl;
    }
    msg_Out() << std::setprecision(default_precision);
    msg_Out() << "└────────────────────────────────┴────────────────┴─────────────────────────────────────────────────────────┘" << std::endl << std::endl;
  }

  //make nice final table III (for chosen emax)
  if (timing_statistics>2) {
    msg_Out() << "┌─────────────────────────┬────────────────┬─────────────────────────────────────────────────────────┐" << std::endl;
    msg_Out() << "│    time contribution    │                │                                                         │" << std::endl;
    msg_Out() << "│ PS   ME   ov.h.  shower │ time |xsec*enh|│ subprocess                                              │" << std::endl;
    msg_Out() << "├─────────────────────────┼────────────────┼─────────────────────────────────────────────────────────┤" << std::endl;
    for (const std::string& sub_name : subprocesses) {
      if (number_map["n_total_"+sub_name]>0) {
        double t_ME = time_map["sum_ME_"+sub_name]/number_map["n_total_"+sub_name];
        double t_PS = time_map["sum_PS_"+sub_name]/number_map["n_total_"+sub_name];
        double t_ov_during = (time_map["sum_total_"+sub_name]-time_map["sum_ME_"+sub_name]-time_map["sum_PS_"+sub_name]-time_map["sum_PDF_"+sub_name])/number_map["n_total_"+sub_name];
        double t_ov_after = (time_map["sum_overhead_after_kept_"+sub_name]+time_map["sum_overhead_after_"+sub_name])/number_map["n_total_"+sub_name];
        double sum = t_ME+t_PS+t_ov_during+t_ov_after;
        msg_Info()<<"│ "<< std::right<<std::setw(2) << round(t_PS/sum*100)<<"% ";
        msg_Info()<<" "<< std::right<<std::setw(2) << round(t_ME/sum*100)<<"% ";
        msg_Info()<<"  "<< std::right<<std::setw(2) << round(t_ov_during/sum*100)<<"% ";
        msg_Info()<<"   "<< std::right<<std::setw(2) << round(t_ov_after/sum*100)<<"%   ";
      } else {
        msg_Out() << "│ --   --    --     --   ";
      }
      double this_sepsum = time_map["sum_overhead_after_"+sub_name]+time_map["sum_overhead_after_kept_"+sub_name]+time_map["sum_total_"+sub_name];
      msg_Out() <<"│ " <<std::right<<std::setw(2) << round(this_sepsum/(total["overhead_after"]+total["total"])*100)<<"%  ";
      msg_Out() <<"  " <<std::right<<std::setw(4) << round(dabs(xsec_map[sub_name])/plain_xsec_sum*1000.)/10.<<"%   ";
      msg_Out() <<"│ " <<std::left<<std::setw(55)<< sub_name << " │" << std::endl;
    }
    msg_Out() << "└─────────────────────────┴────────────────┴─────────────────────────────────────────────────────────┘" << std::endl;
  }

  //make nice final table II
  if (timing_statistics>1) {
    msg_Out() << "┌─────────────┬─────────────────────────────────────────────┐" << std::endl;
    msg_Out() << "│ Max_Epsilon │ PS time   ME time   overhead    shower etc  │" << std::endl;
    msg_Out() << "├─────────────┼─────────────────────────────────────────────┤" << std::endl;
    for(int i=0; i < epsilon_values.size(); i++){
      msg_Out() << "│ 1e" <<std::left<<std::setw(9)<< epsilon_values[i] << " │ ";
      msg_Info()<<" "<< std::right<<std::setw(2) << round(mean_manual_events_time[i]["PS"]/mean_manual_events_time[i]["sum"]*100)<<"%      ";
      msg_Info()<<" "<< std::right<<std::setw(2) << round(mean_manual_events_time[i]["ME"]/mean_manual_events_time[i]["sum"]*100)<<"%      ";
      msg_Info()<<" "<< std::right<<std::setw(2) << round(mean_manual_events_time[i]["ov_during"]/mean_manual_events_time[i]["sum"]*100)<<"%       ";
      msg_Info()<<" "<< std::right<<std::setw(2) << round(mean_manual_events_time[i]["ov_after"]/mean_manual_events_time[i]["sum"]*100)<<"%         │" << std::endl;
    }
    msg_Out() << "└─────────────┴─────────────────────────────────────────────┘" << std::endl;
  }

  //make nice final table I.5
  msg_Out() << "┌─────────────────────────────┬─────────────────────────────────┐" << std::endl;
  msg_Out() << "│                             │      Corresponding region       │" << std::endl;
  msg_Out() << "│ Fraction       Events/day   │ Eff. events/day     Sample size │" << std::endl;
  msg_Out() << "├─────────────────────────────┼─────────────────────────────────┤" << std::endl;
  const auto default_precision{msg_Out().precision()};
  msg_Out() << std::setprecision(4);
  for(int i=0; i < fraction_values.size(); i++){
    msg_Out() << "│ 1e" <<std::left<<std::setw(9)<< fraction_values[i] << "    " <<std::setw(12)<< mean_manual_events_fscan[i] << " │ ";
    msg_Out() <<std::setw(15)<< mean_manual_eff_events_fscan[i] << "     " <<std::left<<std::setw(11) << 1./mean_manual_alpha_fscan[i] << " │ " << std::endl;
  }
  msg_Out() << "└─────────────────────────────┴─────────────────────────────────┘" << std::endl;
  
  //make nice final table I
  msg_Out() << "┌─────────────────────────────┬─────────────────────────────────┬─────────────────────────────────┐" << std::endl;
  msg_Out() << "│                             │          Average region         │       Large weight region       │" << std::endl;
  msg_Out() << "│                             │           (fraction: 1)         │        (fraction: "<< timing_statistics_large_weight_fraction <<")        │" << std::endl;
  msg_Out() << "│ Max_Epsilon    events/day   │ eff. events/day     sample size │ eff. events/day     sample size │" << std::endl;
  msg_Out() << "├─────────────────────────────┼─────────────────────────────────┼─────────────────────────────────┤" << std::endl;
  msg_Out() << "│ 0.0 (unw.) " <<std::left<< "    " <<std::setw(12)<< mean_manual_events[epsilon_values.size()] << " │ ";
  msg_Out() <<std::setw(15)<< mean_manual_eff_events[epsilon_values.size()] << "     " <<std::left<<std::setw(11) << 1./mean_manual_alpha[epsilon_values.size()] << " │ ";
  msg_Out() << "-                   -          " << " │" << std::endl;
  //std::cout <<std::setw(15)<< mean_manual_fraction_eff_events[epsilon_values.size()] << "     " <<std::left<<std::setw(11) << 1./mean_manual_fraction_alpha[epsilon_values.size()] << " │" << std::endl;
  for(int i=0; i < epsilon_values.size(); i++){
    msg_Out() << "│ 1e" <<std::left<<std::setw(9)<< epsilon_values[i] << "    " <<std::setw(12)<< mean_manual_events[i] << " │ ";
    if (i==optimal_manual_i) {
      msg_Out() <<std::setw(15)<< mean_manual_eff_events[i] << "<--  " <<std::left<<std::setw(11) << 1./mean_manual_alpha[i] << " │ ";
    } else {
      msg_Out() <<std::setw(15)<< mean_manual_eff_events[i] << "     " <<std::left<<std::setw(11) << 1./mean_manual_alpha[i] << " │ ";
    }
    if (i==optimal_manual_fraction_i) {
      msg_Out() <<std::setw(15)<< mean_manual_fraction_eff_events[i] << "<--  " <<std::left<<std::setw(11) << 1./mean_manual_fraction_alpha[i] << " │" << std::endl;
    } else {
      msg_Out() <<std::setw(15)<< mean_manual_fraction_eff_events[i] << "     " <<std::left<<std::setw(11) << 1./mean_manual_fraction_alpha[i] << " │" << std::endl;
    }
  }
  // For partially unweighted events this is the row 1e0, for weighted ones (no
  // pilot run measured) the row weighted. For unweighted ones the row 1e0
  // contains the repetitions of overweight events.
  if (generation_mode==1) {
    msg_Out() << "│ 1.0 (p.unw.)" <<std::left<< "   " <<std::setw(12)<< mean_manual_events[epsilon_values.size()+2] << " │ ";
    msg_Out() <<std::setw(15)<< mean_manual_eff_events[epsilon_values.size()+2] << "     " <<std::left<<std::setw(11) << 1./mean_manual_alpha[epsilon_values.size()+2] << " │ ";
    msg_Out() << "-                   -          " << " │" << std::endl;
  }
  msg_Out() << "│ weighted   " <<std::left<< "    " <<std::setw(12)<< mean_manual_events[epsilon_values.size()+1] << " │ ";
  msg_Out() <<std::setw(15)<< mean_manual_eff_events[epsilon_values.size()+1] << "     " <<std::left<<std::setw(11) << 1./mean_manual_alpha[epsilon_values.size()+1] << " │ ";
  msg_Out() << "-                   -          " << " │" << std::endl;
  msg_Out() << "└─────────────────────────────┴─────────────────────────────────┴─────────────────────────────────┘" << std::endl;
  //show relative sudakov uncertainty for average region optimal point
  msg_Out() << "Relative Sudakov uncertainty for average region optimal point: +"<< (mean_manual_events_up[optimal_manual_i]/mean_manual_events[optimal_manual_i]-1)*100. <<"% -"<< (1-mean_manual_events_down[optimal_manual_i]/mean_manual_events[optimal_manual_i])*100. <<"%" << std::endl;
  msg_Out() << std::setprecision(default_precision);
  if (timing_statistics_det_sim!=0) {
    msg_Out() << "With assumed detector simulation time of "<< timing_statistics_det_sim<<" s per kept event." << std::endl;
  } else {
    msg_Out() << "Note: No detector simulation time was considered for the above table(s). Use TIMING_STATISTICS_DET_SIM_IN_S to set it." << std::endl;
  }

  //time saving potential: compare the allocation of SELECTION_WEIGHT_MODE with
  //the time-optimal one of TIMING_STATISTICS_MIN_UNC_PER_DAY, which selects
  //subprocess i with |sigma_i|/sqrt(t_i*eff_i*alpha_i) (t_i: time per trial,
  //eff_i: accepted events per trial) and thereby minimises the total
  //cross-section uncertainty per computing time. Both use the timing measured
  //in this run and the efficiencies of the epsilon scan (including the cut
  //efficiency), and assume that the time per trial of a subprocess does not
  //depend on how often it is selected.
  {
    // sud: kept events per accepted one, sud_hard: the same without the
    // repetitions for an overweight, for the epsilon of the row (see sudakov_gen)
    struct Sub_Point { double xsec, eff, alpha, t_trial, sud, sud_hard; };
    auto eff_events_per_day = [&](const std::vector<Sub_Point> &subs, const bool timeopt) {
      double sum_t(0.), sum_n(0.), sum_sign(0.), sum_k(0.);
      for (const Sub_Point &sp : subs) {
        const double curr = timeopt ?
          (sp.t_trial>0. ? dabs(sp.xsec)/sqrt(sp.t_trial*sp.eff*sp.alpha) : 0.) :
          dabs(sp.xsec)/sp.eff/alpha_power(sp.alpha);
        sum_t += sp.t_trial*curr;
        sum_n += sp.eff*sp.sud*curr;
        sum_sign += sp.xsec*sp.sud_hard;
        sum_k += kish_term(sp.xsec,sp.alpha,sp.eff*curr)*sp.sud_hard;
      }
      if (!(sum_t>0.) || !(sum_n>0.) || !(sum_k>0.)) return 0.;
      return 60*60*24*sum_n/sum_t*sum_sign*sum_sign/(sum_n*sum_k);
    };
    // subprocesses without trials or without generated events have no or an
    // incomplete time per trial, which biases the time-optimal allocation
    std::vector<std::string> untimed;
    for (auto const& [key, val] : alpha_manual_map)
      if (number_map["n_total_"+key]==0 || number_map["n_gen_"+key]==0)
        untimed.push_back(key);
    // rows: the scanned Max_Epsilon values and full unweighting (i=size)
    const size_t nrows(epsilon_values.size()+1);
    std::vector<double> neff_sw(nrows,0.), neff_time(nrows,0.);
    for (size_t i(0);i<nrows;++i) {
      std::vector<Sub_Point> subs;
      for (auto const& [key, val] : alpha_manual_map) {
        const double eff(efficiency_manual_map[key][i]), alpha(alpha_manual_map[key][i]);
        // no value for this epsilon (see the warnings above)
        if (!(eff>0.) || !(alpha>0.)) continue;
        const double gen(gen_per_acc(key,i));
        subs.push_back({xsec_map[key],eff,alpha,trial_time(key,eff,gen),gen*sudakov_gen[key],
                        sudakov_gen[key]});
      }
      // SELECTION_WEIGHT_MODE 3 is the time-optimal selection
      neff_sw[i] = eff_events_per_day(subs,swmode==3);
      neff_time[i] = eff_events_per_day(subs,true);
    }
    const size_t best_sw = std::max_element(neff_sw.begin(),neff_sw.end())-neff_sw.begin();
    const size_t best_time = std::max_element(neff_time.begin(),neff_time.end())-neff_time.begin();
    auto row_name = [&](const size_t i) {
      return i<epsilon_values.size() ? "1e"+ToString(epsilon_values[i]) : std::string("0.0 (unw.)");
    };
    // columns: 24 + 17 + 8 characters after "│ Max_Epsilon │ "
    msg_Out() << std::setprecision(4) << std::left;
    msg_Out() << "┌─────────────┬──────────────────────────────────────────────────┐" << std::endl;
    msg_Out() << "│             │ " << std::setw(49) << "eff. events/day, selection of subprocesses" << "│" << std::endl;
    msg_Out() << "│ Max_Epsilon │ " << std::setw(24) << "SELECTION_WEIGHT_MODE "+ToString(swmode)
              << std::setw(17) << "time-optimal" << std::setw(8) << "ratio" << "│" << std::endl;
    msg_Out() << "├─────────────┼──────────────────────────────────────────────────┤" << std::endl;
    for (size_t i(0);i<nrows;++i) {
      msg_Out() << "│ " << std::setw(11) << row_name(i) << " │ ";
      msg_Out() << std::setw(19) << neff_sw[i] << (i==best_sw ? "<--  " : "     ");
      msg_Out() << std::setw(13) << neff_time[i] << (i==best_time ? "<-- " : "    ");
      msg_Out() << std::setw(8) << (neff_sw[i]>0. ? neff_time[i]/neff_sw[i] : 0.) << "│" << std::endl;
    }
    msg_Out() << "└─────────────┴──────────────────────────────────────────────────┘" << std::endl;
    if (neff_sw[best_sw]>0. && neff_time[best_time]>0.)
      msg_Out() << "Time saving potential of the time-optimal selection (both at their optimal"
                << " Max_Epsilon): " << (1.-neff_sw[best_sw]/neff_time[best_time])*100.
                << "% less computing time for the same number of effective events." << std::endl;
    msg_Out() << std::setprecision(default_precision) << std::right;
    if (!untimed.empty()) {
      msg_Out() << "Warning: " << untimed.size() << " subprocess(es) have no trials or no generated"
                << " events in this run, so their time per trial is missing or incomplete and the"
                << " time-optimal allocation above is biased. Generate more events." << std::endl;
      for (const std::string &name : untimed) msg_Tracking() << "  " << name << std::endl;
    }
  }

  // An ideal surrogate of the matrix-element weight (the weight known before the
  // matrix element is evaluated, at no cost) lets a two-stage unweighting
  // evaluate the matrix element only for the accepted points: of the n_pass
  // trials that passed the cuts, whose matrix elements took sum_ME (several
  // evaluations per trial for the RS part of MC@NLO), n_gen were accepted, so
  // that it saves sum_ME*(1-n_gen/n_pass) per subprocess for the same sample.
  // Weighted events, whose points are all accepted, gain nothing.
  {
    const double t_all(total["total"]+total["overhead_after"]);
    double saved(0.);
    std::vector<std::pair<double,std::string> > subsaved;
    for (const std::string& sub_name : subprocesses) {
      const double npass(number_map["n_pass_"+sub_name]);
      if (!(npass>0.)) continue;
      const double ngen(number_map["n_gen_"+sub_name]);
      const double s(time_map["sum_ME_"+sub_name]*(1.-std::min(1.,ngen/npass)));
      saved += s;
      subsaved.push_back({s,sub_name});
    }
    if (t_all>0.) {
      msg_Out() << "Time saving potential of an ideal matrix-element surrogate (two-stage"
                << " unweighting, the matrix element only for accepted points): "
                << 100.*saved/t_all << "% less computing time for this sample." << std::endl;
      std::sort(subsaved.rbegin(),subsaved.rend());
      for (size_t i(0);i<std::min<size_t>(5,subsaved.size());++i) {
        if (!(subsaved[i].first>0.)) break;
        const std::string &sub(subsaved[i].second);
        const double tsub(time_map["sum_total_"+sub]+time_map["sum_overhead_after_"+sub]
                          +time_map["sum_overhead_after_kept_"+sub]);
        msg_Info() << "  " << std::left << std::setw(50) << sub << std::right
                   << std::setw(6) << round(100.*subsaved[i].first/t_all) << "% of the total, "
                   << std::setw(3) << round(100.*subsaved[i].first/tsub) << "% of its time"
                   << " (matrix element " << round(100.*time_map["sum_ME_"+sub]/tsub)
                   << "% of it, unweighting efficiency "
                   << number_map["n_gen_"+sub]*1./number_map["n_pass_"+sub] << ")" << std::endl;
      }
    }
  }

  // Average over the subprocesses with a weight histogram, i.e. those for which
  // GetMaxEps() ran; for Max_Epsilon=0 there are none and no statement is made.
  std::map<std::string, int> whistofill_map = m_fills_map;
  double average_whistofill = 0;
  double fills_xsecsum = 0;
  for (auto const& [sub_name, fills] : whistofill_map) {
    average_whistofill += dabs(xsec_map[sub_name])*fills;
    fills_xsecsum += dabs(xsec_map[sub_name]);
  }
  if (fills_xsecsum>0.) {
    average_whistofill = average_whistofill/fills_xsecsum;
    if (average_whistofill<pow(10,5)) {
      msg_Out() << "Warning: There are on average only "<< average_whistofill << " events generated in the integration phase per process. For a reliable prediction of the impact of Max_Epslion choises more than 1e6 are recommended. Please increase PSI: MAX_OPT during integration." << std::endl;
    } else if (average_whistofill<pow(10,6)) {
      msg_Out() << "Info: There are on average only "<< average_whistofill << " events generated in the integration phase per process. For a reliable prediction of the impact of Max_Epslion choises more than 1e6 are recommended. One could increase PSI: MAX_OPT during integration." << std::endl;
    }
  }

  // capped cross section relative to the total |xsec| of all subprocesses
  std::map<std::string, double> chosen_capped_fraction_map = m_chosen_capped_fraction_map;
  double capfraction = 0;
  for (auto const& [sub_name, fraction] : chosen_capped_fraction_map)
    capfraction += dabs(xsec_map[sub_name])*fraction;
  capfraction = plain_xsec_sum>0. ? capfraction/plain_xsec_sum*100 : 0.;
  if (capfraction>0.01) {
    msg_Out() << "Warning: OVERWEIGHT_THRESHOLD is set to: " << m_ovwth << " which results in a loss of total cross section due to max weight capping of: " << std::round(capfraction*100)/100 << "%. Please consider chosing a smaller Max_Epsilon or a larger OVERWEIGHT_THRESHOLD." << std::endl;
  }
  if (generation_mode==0) {
    //there is no pilot run for weighted events and thus the corresponding overhead can not be estimated in this case. Try to convey this message in user friendly language:
    msg_Out() << "Warning: TIMING_STATISTICS was run in 'weighted' mode. The estimate of 'shower etc.' is only correctly determined from 'unweighted' or '(partially) unweighted' events." << std::endl;
  }
}
