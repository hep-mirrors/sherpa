#ifndef YFS_Main_YFS_Weight_Builder_H
#define YFS_Main_YFS_Weight_Builder_H

#include "ATOOLS/Phys/Weights.H"
#include "YFS/Main/YFS_Options.H"

#include <string>
#include <utility>
#include <vector>

namespace YFS {

  class YFS_Handler;

  //! The YFS event weight and its YFS.* named weights. A friend of YFS_Handler
  //! that works on the handler's state.
  class YFS_Weight_Builder {
  public:
    explicit YFS_Weight_Builder(YFS_Handler &h);

    void CalculateBeta();
    void GenerateWeight();

  private:
    YFS_Handler &m_h;

    //! YFS: DIFF_BUDGET_STREAMS
    bool m_diffbudgetstreams;
    //! YFS: SIGN_PROBE
    bool m_signprobe;
    //! ACRAIC: STRICT_O1_STREAM, FIXED_ORDER_STREAM, TNP_BAND_INCOMPLETE
    bool m_stricto1stream, m_fixedorderstream, m_tnpbandincomplete;
    //! ACRAIC: FIXED_ORDER_EVENT_EXPONENT
    bool m_foeventexponent;
    //! ACRAIC: HYBRID_ISR_RMIN
    double m_hybridisrrmin;
    //! YFS: VIRTUAL_COMBINE
    virtualcombine::code m_virtualcombine;
    //! ACRAIC: TNP_IFI_VIRTUAL
    tnpifivirtual::code m_tnpifivirtual;
    //! ACRAIC: BETA0_2_ON, reported at its first use
    beta02on::code m_beta02on;
    mutable bool m_beta02onsaid = false;
    //! ACRAIC: BETA2_VIRTUAL
    beta2virtual::code m_beta2virtual;
    //! messages and checks made once
    bool m_bornonlyshown = false, m_hb02beta1warned = false;
    mutable bool m_streamschecked = false;

    //! ACRAIC: BETA0_2_ON, with its first-use message
    beta02on::code Beta02On() const;
    bool Beta02OnBeta1() const;

    //! The ACRAIC column pieces of one event
    struct AcraicColumns {
      double corr_acraic = 0.;
      double corr_acraic_o1 = 0., corr_acraic_o1v1 = 0., corr_acraic_o1s = 0.;
      double corr_acraic_v0 = 0., corr_acraic_v1 = 0., corr_acraic_v2 = 0.;
      double corr_acraic_o0 = 0., corr_acraic_o0_ifcut = 0.;
      double corr_acraic_fo = 0., corr_acraic_fo2 = 0., corr_acraic_fo3 = 0.;
      double corr_acraic_nob02 = 0., corr_acraic_novp = 0.;
      //! ACRAIC: BETA2_VIRTUAL factorised: v on the beta_2 terms, |A_2 + (v/2) A_2|^2 - |A_2 + (v/2) A_1|^2
      double b2v_acraic = 0.;
      double corr_acraic_nob2v = 0.;
      double rvnll_shift = 0.;
      //! ACRAIC_NO_LOOP2 shift: minus the two-photon one-loop residual (LOOP_BETA_MAX 2)
      double loop2_shift = 0.;
      //! ACRAIC_NO_RV2 shift: minus the photons' dv^2 terms (BETA0_2_ON beta1_rv_squared)
      double rv2_shift = 0.;
      double tnp_vhalf = 0., vext_fo = 0., dyif_fo = 0., dv2_acraic = 0.;
      //! exponent shift of the final-final pairs that do not radiate
      double dycross_fo = 0.;
      //! TNP_IFI: the charge-odd part of v; FIXED_ORDER_STREAM ORDER 2:
      //! delta^(2) of BETA0_2 and the real-virtual remainder beyond (1 + v/2)
      double tnp_vif = 0., d2_fo = 0., rvrem_fo = 0.;
      double b02_acraic = 0., b02_v0 = 0., b02_v1 = 0.;
      double vp_acraic = 0., vp_v0 = 0., vp_v1 = 0.;
      std::vector<double> tnp1, tnp2, tnpifi;
      bool acraico2 = false, acraicb02 = false, acraicvp = false;
    };
    //! ACRAIC_Virtual: external/automatic - the squared-level provider's v on A_0
    void ApplyExternalVirtual(AcraicColumns &c);
    //! ACRAIC_Virtual: helicity - the same insertion, per helicity
    void ApplyHelicityVirtual(AcraicColumns &c);
    //! beta_0^(2) and Dyson VP, added after either virtual above; TNP templates
    void FinalizeAcraicBeta02VP(AcraicColumns &c);
    //! exp(Y_IF) cut at the generation cutoff
    void ApplyIFFormFactorCut(AcraicColumns &c);
    //! ACRAIC: FIXED_ORDER_STREAM
    void ComputeFixedOrderColumn(AcraicColumns &c);
    //! rho of a one-photon event in the O(alpha) column: tree level, no virtual
    double OnePhotonFixedOrderRho() const;
    //! ACRAIC: FIXED_ORDER_STREAM at ORDER 2: the O(alpha^2) truncation of
    //! exp(Y(emin)) rho on an event with nphot photons
    double AcraicFixedOrder2(size_t nphot, double y, double v, double d2,
                             double rvrem) const;
    //! ... one order up: plus the column's own O(alpha^3) Taylor coefficient
    double AcraicFixedOrder3(size_t nphot, double y, double v, double d2,
                             double rvrem) const;

    void InitNLO();
    double CalculateNLO();
    //! the squared-level YFS.NLO weight of this event is read: it is the nominal
    //! weight, or a column or check asks for it
    bool NeedsYFSNLO() const;
    //! ACRAIC: REAL_VIRTUAL takes its remainder from CalculateRealVirtual()
    bool AcraicNeedsRealVirtual() const;
    //! the fixed-order pieces ACRAIC reads, without the rest of CalculateNLO()
    void CalculateAcraicInputs();
    double AcraicRealVirtualRemainder();
    //! ACRAIC: REAL_VIRTUAL isr_nll, the analytic LL+NLL ISR remainder
    double AcraicIsrNllRemainder();
    //! ACRAIC: REAL_VIRTUAL hybrid (isr_nll on ISR photons, the exact remainder on FSR photons)
    double AcraicHybridRemainder();
    double AcraicRealVirtualHelicityRemainder();
    //! the two-photon one-loop residual of the last AcraicRealVirtualHelicityRemainder
    double m_rloop = 0.;
    //! the per-photon dv of the last averaged or hybrid real-virtual remainder
    std::vector<double> m_lastdv;
    //! ACRAIC: BETA0_2_ON beta1_rv_squared: sum_j ((v+dv_j)^2 - v^2)/8 on M_1j
    double AcraicRealVirtualSquaredRho(double v) const;
    //! ACRAIC's photon index -> YFS.NLO's real-virtual dv (and its m_rvdv entry);
    //! photons before first keep their dv
    int MatchRealVirtualDV(std::vector<double> &dv, size_t first = 0,
                           std::vector<long> *entry = nullptr);
    //! the initial vertex shift from the post-ISR Born
    //! point to s (the Born virtual), or to s_pt (an (n+1)-point's beams)
    double IsrVertexShift() const;
    double IsrVertexShift(double spt) const;
    //! ACRAIC: TNP_IFI: v_IF less greco's resonant log, which sits in the propagators
    double TnpVirtualIF() const;
    double AcraicBeta02Rho(double d2, double v, double r0x, double r0v) const;
    //! ACRAIC: BETA0_2_ON beta1: delta^(2) on A_1 (Born-level and beta_1 terms)
    double AcraicBeta02RhoOnBeta1(double d2, double v) const;
    void BuildNamedWeights(double w_lo, double w_full);
    void RefuseStreamsWithoutBreakdown() const;
    //! ACRAIC: RUN_SUMMARY - what the run computes, once at the first event (YFS_Run_Summary.C)
    void PrintAcraicRunSummary() const;
    bool m_summarydone = false;
    //! ACRAIC: TNP_IFI columns: name and index in m_ev.m_tnpifi
    typedef std::vector<std::pair<std::string, size_t> > TnpIfiColumns;
    //! the run's YFS.* columns, made at the first event (templates default to 0)
    void RegisterColumnNames();
    bool m_columnsmade = false;
    std::vector<std::string> m_names, m_tnpnames;
    TnpIfiColumns m_tnpifi;
    void FillAcraicColumns(ATOOLS::Weights &wyfs);
    void FillTnpColumns(ATOOLS::Weights &wyfs, const std::vector<std::string> &tnpnames);
    void FillTnpIfiColumns(ATOOLS::Weights &wyfs, const TnpIfiColumns &tnpifi);
    //! YFS: DIFF_BUDGET_STREAMS
    void FillDiffBudgetColumns(ATOOLS::Weights &wyfs);
    //! NoCoulombHO, ACRAIC_NO_B02/VP, NLO_EW_NO_B02/VP
    void FillWithoutColumns(ATOOLS::Weights &wyfs);
    //! the YFS.NLO/NNLO breakdown columns; false if m_ev.m_nlo_current is off
    bool FillNLOBreakdownColumns(ATOOLS::Weights &wyfs, double w_lo, double w_full);
    bool BuildLadderWeights(ATOOLS::Weights &w);

    void ProbeSign(double w_full);
  };

}

#endif
