#ifndef PHASIC_Main_Process_Integrator_H
#define PHASIC_Main_Process_Integrator_H

#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Math/Histogram.H"
#include "ATOOLS/Org/Info_Key.H"
#include "PHASIC++/Process/Process_Base.H"
#include "PHASIC++/Main/Timing_Statistics.H"
#include "ATOOLS/Org/Terminator_Objects.H"

#include <memory>
#include <string>

namespace ATOOLS {
  class Blob_Data_Base;
  class Cluster_Amplitude;
}
namespace BEAM   { class Beam_Spectra_Handler; }
namespace PDF    { class ISR_Handler; }
namespace YFS    { class YFS_Handler; }

namespace PHASIC {

  class Multi_Channel;
  class Color_Integrator;
  class Helicity_Integrator;

  class Phase_Space_Handler;

  // The weight histogram of the points that passed the cuts (both signs) and the
  // sums over it, from which Process_Integrator::GetMaxEps() determines the reduced
  // maximum and the statistics of the events unweighted against it. The epsilon
  // scans of the timing statistics evaluate the same, see Timing_Statistics.
  class Weight_Distribution {
    std::unique_ptr<ATOOLS::Histogram> p_all;
    const ATOOLS::Histogram &m_pos, &m_neg;
    double m_weightmax, m_ovwth;
    double m_abssum, m_sum, m_sum2;
    // number of cut-passing points; differs from All().Fills(), which also
    // counts the cut points (the ratio is the cut efficiency)
    int m_fills;
    int m_first, m_last;
  public:
    // statistics of the events unweighted against max, see Unweight()
    struct Unweighting { double max, efficiency, alpha, selweight_xs; };

    Weight_Distribution(const ATOOLS::Histogram &pos, const ATOOLS::Histogram &neg,
                        const double weightmax, const double ovwth);

    // weight of the entries of bin i: the bin middle, clipped to the maximum
    double BinWeight(const int i) const;
    // Unweighting against the upper edge of bin i (clipped to the maximum), with
    // the sums of |w| and w^2 and the number of the points up to bin i.
    Unweighting Unweight(const int i, const double cutxs_abs,
                         const double cutxs2, const double cnt) const;
    // Generated events per accepted one for unweighted events and the maximum
    // max, which lies in bin i, see Unweight() for cutxs_abs; nacc is the number
    // of accepted points.
    double GeneratedPerAccepted(const double max, const int i,
                                const double cutxs_abs, const double nacc) const;

    inline ATOOLS::Histogram &All() const { return *p_all; }
    inline const ATOOLS::Histogram &Pos() const { return m_pos; }
    inline const ATOOLS::Histogram &Neg() const { return m_neg; }
    inline double WeightMax() const { return m_weightmax; }
    inline double OverweightThreshold() const { return m_ovwth; }
    // sums of |w|, w and w^2 of the points that passed the cuts
    inline double AbsSum() const { return m_abssum; }
    inline double Sum() const { return m_sum; }
    inline double Sum2() const { return m_sum2; }
    inline int Fills() const { return m_fills; }
    // first and last filled bin, -1 and Nbin()+2 if none
    inline int First() const { return m_first; }
    inline int Last() const { return m_last; }
  };

  class Process_Integrator: public ATOOLS::Terminator_Object {
  protected:

    Process_Base *p_proc;

    /// handler created by this instance, automatically deleted with this
    std::unique_ptr<Phase_Space_Handler> p_ownpshandler;
    /// pointer to actually used phase space handler,
    /// might be owned by different instance and not deleted by this
    Phase_Space_Handler * p_pshandler;

    BEAM::Beam_Spectra_Handler *p_beamhandler;
    PDF::ISR_Handler           *p_isrhandler;
    YFS::YFS_Handler           *p_yfshandler;

    std::string m_resultpath;
    size_t      m_nin, m_nout, m_smode, m_swmode;

    ATOOLS::Vec4D_Vector p_momenta;

    cls::scheme m_colorscheme;
    hls::scheme m_helicityscheme;

    double m_threshold, m_enhancefac, m_maxeps, m_rsfac, m_effi = -1, m_effevperev=-1;
    double m_effevperev_unenh = -1;
    // Selection weight for unweighted events SelectionWeight() = m_selweight_xs*m_enhancefac/m_effi,
    //   m_selweight_xs = |<w>_cut|/sqrt(Neff/N) = <|w|>_cut/sqrt(Neff/N of |w|),
    // <w>_cut the mean enhanced weight of the cut-passing points, Neff/N the Kish
    // dilution of the unweighted sample (m_effevperev). It minimises the
    // uncertainty of the total cross section per generated event.
    // SelectionWeight() = m_weightmax*m_enhancefac for full unweighting. This is
    // SELECTION_WEIGHT_MODE 0; for the other modes SelectionWeight() rescales it,
    // see SelectionAlphaPower().
    double m_selweight_xs = 0.;
    // Generated events per accepted one: for unweighted events, a hard event with
    // the overweight w/max>1 is repeated min(w/max,OVERWEIGHT_THRESHOLD) times on
    // average (see SHERPA::Signal_Processes::Treat()), otherwise 1. Set together
    // with m_effi by GetMaxEps() and SetFullUnweightingStats().
    double m_genperacc = 1.;
    // selection weight for unweighted events of processes that are not integrated
    // themselves (MC@NLO B and R); SelectionWeight() returns it if set
    double m_external_selectionweight, m_ovwth;
    // AUTO_MAX_EPSILON, and the numbers of subprocesses for which Max_Epsilon was
    // chosen automatically and which had no timing for it
    bool m_automaxeps = false;
    static size_t s_nautomaxeps[2];

    long unsigned int m_n, m_itmin, m_itmax;

    double m_max, m_weightmax, m_totalxs, m_totalsum, m_totalsumsqr, m_totalerr;
    double m_ssum, m_ssumenh, m_ssumenhabs, m_ssumenhsqr, m_ssumsqr, m_smax, m_ssigma2, m_wmin;
    // sum |v|/e^2 = sum |w/e|, see DivEnhAbsPerEnhAbs()
    double m_ssumdivenhabs;
    double m_mssum, m_mssumenh, m_mssumenhabs, m_mssumenhsqr, m_mssumsqr, m_msn, m_msncut;
    double m_mssumdivenhabs;

    std::vector<double> m_vsmax, m_vsum;
    std::vector<long unsigned int> m_vsn;

    long unsigned int m_sn, m_son, m_sncut;

    bool m_writeout;

    ATOOLS::Histogram *p_whisto_pos;
    ATOOLS::Histogram *p_whisto_neg;

    std::shared_ptr<Color_Integrator>    p_colint;
    std::shared_ptr<Helicity_Integrator> p_helint;

    double Sigma2() const;
    // Sets m_effi, m_effevperev, m_effevperev_unenh and m_selweight_xs for the case of full unweighting
    // against m_weightmax, without the bookkeeping of the timing statistics (BookChosen()).
    void SetFullUnweightingStats();
    // m_effi, Neff/N and m_selweight_xs against w_max from the weight histogram
    void SetUnweightingStats(const ATOOLS::Histogram &whisto, const double w_max);
    // weight of the points in bin i of the weight histogram: its log-centre
    // (underflow: of a virtual bin below the lower edge), at most m_weightmax
    double BinWeight(const ATOOLS::Histogram &whisto, const int i) const;
    // The maximum for epsilon from the weight distribution wd of this subprocess,
    // and the statistics of the unweighting against it (m_effi, Neff/N,
    // m_selweight_xs, m_genperacc). full: all weights fit under m_weightmax (full
    // unweighting, SetFullUnweightingStats()), else ibelow is the last bin below
    // the maximum. Without the bookkeeping of the timing statistics, which
    // GetMaxEps() does once for the chosen value, see BookChosen().
    double Unweight(const double epsilon, const Weight_Distribution &wd,
                    bool &full, int &ibelow);
    // Gives the timing statistics the cross section xs of the selection and the
    // unweighting statistics set last.
    void BookChosen(const double xs) const;

    // Points are sampled, unweighted and selected with the enhanced weights
    // v = e*w (v: value in AddPoint(), e: EnhanceWeight()); the events carry
    // sign(v)*m_max/e below m_max and v/e above. Their Neff/N follows from that
    // of v with these ratios of the current step (all 1 without an enhancement):
    // sum(v/e)/sum(v)
    double SumPerSumEnh() const;
    // sum(|v|/e^2)/sum(|v|), used as the mean 1/e^2 of the points below the maximum
    double DivEnhAbsPerEnhAbs() const;
    // sum(v^2/e^2)/sum(v^2), used as the mean 1/e^2 of the overweights
    double SqrPerEnhSqr() const;

    // efficiency and Neff/N of a group from those of its subprocesses
    // selw_acc: the accepted events N_i of the subprocesses, kish: their terms
    // sigma_i^2/(alpha_i*N_i) of the Kish dilution of the combined sample,
    // (sum sigma)^2/(sum N_i * sum sigma_i^2/(alpha_i*N_i))
    struct Group_Stats {
      double selw_cut=0., selw_acc=0., xsec=0., kish=0., xsec_unenh=0., kish_unenh=0.;
      void AddSubprocess(const double selw_cut_i, const double selw_acc_i,
                         const double xsec_i, const double kish_i,
                         const double xsec_unenh_i,
                         const double effevperev_unenh_i);
      // mean of the efficiencies weighted with selw_cut, since the
      // efficiency is per cut-passing point
      double Efficiency() const;
      double EffEvPerEv() const;
      double UnenhancedEffEvPerEv() const;
    };
    // the time per trial including the time after acceptance and the detector
    // simulation for eff accepted events per trial, with gen generated events per
    // accepted one (gen<0: m_genperacc)
    double TrialTime(const double eff, const double gen=-1.) const;
    // AUTO_MAX_EPSILON: set m_maxeps to the value with the smallest computing
    // time per effective event; false without weight histogram or timing
    bool ChooseMaxEpsilon();

  public:

    double TotalSigma2() const;
    double TotalResult() const;
    double TotalVar() const;
    // of the current step, for weighted or unweighted (against the maximum of the
    // step) events: [0] unweighting efficiency, [1] Neff/N of the enhanced weights,
    // [2] Neff/N of the unenhanced weights; all -1 without a non-zero weight
    std::vector<double> TotalEffiAndEffEvPerEv(bool unweighted) const;

    // SELECTION_WEIGHT_MODE sets the power p of the Kish statistical dilution alpha
    // in the process selection weight, w_sel ~ |sigma|/alpha^p, for weighted as well
    // as (partially) unweighted events:
    //   0 (default): p=1/2, minimal uncertainty of the total cross section per
    //                generated event (for weighted events the Kleiss multi-channel
    //                optimum sqrt(<w^2>) = |<w>|/sqrt(alpha)),
    //   1:           p=0, number of events proportional to |sigma|,
    //   2:           p=1, equal number of effective events per |sigma|,
    //   3:           time-optimal, w_sel ~ |sigma|/sqrt(t*eff*alpha) per trial with
    //                the time t per trial and eff accepted events per trial,
    //                minimal uncertainty of the total cross section per computing
    //                time. Its dependence on alpha is that of p=1/2, which the
    //                functions below use where the timing is not known.
    static double SelectionAlphaExponent(const size_t swmode);
    // alpha^p, with sqrt() for mode 0 so that the default is unchanged.
    static double SelectionAlphaPower(const double alpha, const size_t swmode);
    // alpha^(2p-1), for the Kish dilution of a mixture of subprocesses.
    // = (alpha^p)^2/alpha: allocation squared times the Kish 1/alpha.
    static double SelectionKishPower(const double alpha, const size_t swmode);

  public:

    // constructor
    Process_Integrator(Process_Base *const proc);

    // destructor
    ~Process_Integrator();
  
    // member functions
    bool Initialize(BEAM::Beam_Spectra_Handler *const beamhandler=NULL,
		    PDF::ISR_Handler *const isrhandler=NULL,
		    YFS::YFS_Handler *const yfshandler=NULL);
  
    void SetMomenta(const ATOOLS::Vec4D_Vector &p);
    void SetMomenta(const ATOOLS::Cluster_Amplitude &ampl);

    void AddPoint(const double xs);
    void Reset(const int mode=1);

    void SetMax(const double max);
    void SetTotal(const int mode=1);

    //ResetMax: maintains the value-tuples (m_smax, m_n, m_ssum) in m_vsmax, m_vsn,
    //m_vsum, which are written out into the xsec file, and recomputes m_weightmax
    //from them. It never touches m_max, which is only set by SetMax().
    //For a group, only m_weightmax=0 is set and flag is passed on to the subprocesses.
    //flag=0: drops the oldest tuple if more than one is stored (pushing m_weightmax,
    //        m_n, m_ssum if none is stored), then updates the last one to
    //        m_vsmax.back()=max(m_vsmax.back(),m_smax), m_vsn.back()=m_n,
    //        m_vsum.back()=m_ssum; afterwards m_weightmax=max(m_vsmax)
    //  --> called between "full optimization" and "integration"
    //flag=1: appends the tuple (m_smax,m_n,m_ssum) and sets m_weightmax=0, i.e.
    //        restarts the m_weightmax determination
    //  --> called between "full optimization" and "integration", between above and this is only psh->EndOptimize()
    //flag=2: appends the tuple (m_smax,m_n,m_ssum), keeping at most the last 4, and
    //        sets m_smax=0 and m_weightmax=max(m_vsmax)
    //  --> called after each optimization cycle, but before aboves calls
    //flag=3: sets m_weightmax=0; empties m_vsmax, m_vsn, m_vsum
    //  --> never called
    void ResetMax(const int flag);
    void OptimizeSubResult(const double &s2);

    //void SetPSHandler(const std::shared_ptr<Phase_Space_Handler> &pshandler);
    void SetPSHandler(Phase_Space_Handler * pshandler);
    void SetPSHandler(const double &maxerr,const std::string eobs,const std::string efunc);
    void SetISRThreshold(const double threshold);
    
    void InitWeightHistogram();
    void ReadInHistogram(std::string);
    void WriteOutHistogram(std::string);
    bool ReadInXSecs(const std::string &path);
    void WriteOutXSecs(const std::string &path);

    // The timing of the event generation of this subprocess at the last
    // Timing_Statistics::UpdateTimings(); none for a group, which gets the
    // averages of all subprocesses in TrialTime()
    Timing_Statistics::Sums TimingSums() const;
    // For AUTO_MAX_EPSILON: the numbers of subprocesses with automatically chosen
    // Max_Epsilon (i=0) and without timing to choose it (i=1).
    static size_t NAutoMaxEpsilon(const size_t i) { return s_nautomaxeps[i]; }
    // The computing time per effective event of this subprocess at its current
    // Max_Epsilon, as in ChooseMaxEpsilon(), with the timing of the last
    // UpdateTimings() (subprocesses without timing get the averages of the timed
    // ones, as in TrialTime()); for PROCESS_SUMMARY_FILE. -1 if it has no
    // effective events. ideal: the same for an unweighting efficiency and
    // Neff/N of 1, the lower limit that a better integration can reach.
    double CostPerEffectiveEvent(const bool ideal=false) const;
    inline double MaxEpsilon() const { return m_maxeps; }

    void OptimizeResult();
    void EndOptimize();

    double GetMaxEps(double);
    void   SetUpEnhance(const int omode=0);

    void ReadResults();
    void StoreResults(const int mode=0);
    void StoreBackupResults();
    void PrepareTerminate();

    void SetEnhanceFactor(const double &efac);
    void SetMaxEpsilon(const double &maxeps);
    void SetRSEnhanceFactor(const double &rsfac);

    double SelectionWeight(const int mode) const;

    void MPISync(const int mode=0);
    void MPICollect(std::vector<double> &sv,std::vector<double> &mv,size_t &i);
    void MPIReturn(std::vector<double> &sv,std::vector<double> &mv,size_t &i);

    // inline functions
    inline Process_Base *Process() const { return p_proc; }

    inline void SetColorScheme(const cls::scheme &s)    { m_colorscheme=s;    }
    inline void SetHelicityScheme(const hls::scheme &s) { m_helicityscheme=s; }

    inline void SetItMin(const long unsigned int &itmin) { m_itmin=itmin;  }
    inline void SetItMax(const long unsigned int &itmax) { m_itmax=itmax;  }

    inline size_t NIn() const     { return m_nin;     }
    inline size_t NOut() const    { return m_nout;    }

    inline const ATOOLS::Vec4D_Vector &Momenta() const { return p_momenta;  }
    inline ATOOLS::Vec4D_Vector       &Momenta()       { return p_momenta;  }

    inline double   GetSSum() const        { return m_ssum;       }
    inline double   GetSSumEnh() const     { return m_ssumenh;    }
    // of the current step
    inline double   CutEfficiency() const
    { return m_sn ? double(m_sncut)/double(m_sn) : 0.; }
    inline double   Sum() const     { return m_totalsum;    }
    inline double   SumSqr() const  { return m_totalsumsqr; }
    inline long int Points() const  { return m_n+m_sn;      }
    inline long int SPoints() const { return m_sn;          }

    inline double TotalXS() const    { return m_totalxs;  }
    inline double TotalError() const { return m_totalerr; }
    inline double WeightMax() const  { return m_weightmax;}
    inline double Max() const        { return m_max;      }

    inline double ISRThreshold() const      { return m_threshold;   }
    inline double EnhanceFactor() const     { return m_enhancefac;  }
    inline double RSEnhanceFactor() const   { return m_rsfac;       }

    inline cls::scheme ColorScheme() const    { return m_colorscheme;    }
    inline hls::scheme HelicityScheme() const { return m_helicityscheme; }

    inline double Efficiency() const { return m_effi; }
    inline double EffEvPerEv() const { return m_effevperev; }
    // Neff/N of the unenhanced weights;
    // EffEvPerEv() is that of the enhanced distribution
    inline double UnenhancedEffEvPerEv() const { return m_effevperev_unenh; }
    // in the current step
    inline bool Enhanced() const
    { return m_ssum!=m_ssumenh || m_ssumsqr!=m_ssumenhsqr; }
    inline double GeneratedPerAccepted() const { return m_genperacc; }

    inline void SetBeam(BEAM::Beam_Spectra_Handler *const beam) 
    { p_beamhandler=beam; }
    inline void SetISR(PDF::ISR_Handler *const isr)  
    { p_isrhandler=isr;  }
    inline void SetYFS(YFS::YFS_Handler *const yfs)
    { p_yfshandler=yfs;  }

    inline BEAM::Beam_Spectra_Handler *Beam() const 
    { return p_beamhandler; }
    inline PDF::ISR_Handler           *ISR() const  
    { return p_isrhandler;  }

    inline YFS::YFS_Handler           *YFS() const
    { return p_yfshandler;  }
    //inline std::shared_ptr<Phase_Space_Handler> PSHandler() const
    //{ return p_pshandler; }

    inline Phase_Space_Handler * PSHandler() const { return p_pshandler; }

    inline void SetColorIntegrator(const std::shared_ptr<Color_Integrator> colint)
    { p_colint=colint; }
    inline void SetHelicityIntegrator(const std::shared_ptr<Helicity_Integrator> helint)
    { p_helint=helint; }

    inline std::shared_ptr<Color_Integrator> ColorIntegrator() const
    { return p_colint; }
    inline std::shared_ptr<Helicity_Integrator> HelicityIntegrator() const
    { return p_helint; }

    inline long unsigned int ItMin() const { return m_itmin; }
    inline long unsigned int ItMax() const { return m_itmax; }

    inline void SetResultPath(const std::string &path) { m_resultpath=path; }

    inline std::string ResultPath() const { return m_resultpath; }

    inline ATOOLS::Histogram *WeightHistoPos() const { return p_whisto_pos; }
    inline ATOOLS::Histogram *WeightHistoNeg() const { return p_whisto_neg; }
    inline void SetExternalSelectionWeight(double new_weight)    { m_external_selectionweight=new_weight;    }

  };// end of class Process_Integrator

}// end of namespace PHASIC

#endif


