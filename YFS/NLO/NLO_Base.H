#ifndef YFS_NLO_BASE_H
#define YFS_NLO_BASE_H

#include "ATOOLS/Math/Histogram.H"
#include "ATOOLS/Math/Histogram_2D.H"
#include "ATOOLS/Phys/Momenta_Stretcher.H"
#include "PHASIC++/Channels/Multi_Channel.H"
#include "PHASIC++/Process/Single_Process.H"
#include "YFS/Main/Beta0_2.H"
#include "YFS/Main/Beta0_2_Boxes.H"
#include "YFS/Main/Define_Dipoles.H"
#include "YFS/Main/Dyson_VP.H"
#include "YFS/Main/FSR.H"
#include "YFS/Main/Leg_Set.H"
#include "YFS/Main/Photon.H"
#include "YFS/Main/YFS_Base.H"
#include "YFS/Main/YFS_Form_Factor.H"
#include "YFS/NLO/RealVirtual.H"
#include "YFS/NLO/Real_Correction.H"
#include "YFS/NLO/Virtual.H"
#include "YFS/NLO/VirtualVirtual.H"

#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <sstream>
#include <unordered_map>




namespace YFS {

typedef std::map<std::string, std::unique_ptr<ATOOLS::Histogram_2D> > histograms2d;
typedef std::map<std::string, std::unique_ptr<ATOOLS::Histogram> > histograms1d;

//! One real-virtual photon's per-helicity remainder, defined at NLO_Base::m_rvhel.
struct RVHelicityFactors {
  ATOOLS::Vec4D k;                          //!< lab frame
  double dv = 0.;                           //!< v_{n+1} + c - v_B (squared level)
  bool ok = false;
  std::vector<std::vector<int> > hel;       //!< provider labels, photon last
  std::vector<Complex> a0;
  std::vector<Complex> rem;
  ATOOLS::Vec4D_Vector plab;                //!< the (n+1)-point in the lab
};

//! ACRAIC: LOOP_BETA_MAX 2: a photon pair's one-loop remainder per helicity,
//! rem = delta_S - delta_0, delta_S the IR-subtracted (n+2)-point loop over
//! tree, delta_0 the Born's.
struct LoopNHelicityFactors {
  ATOOLS::Vec4D k1, k2;                     //!< the lab photons (provider order)
  std::vector<ATOOLS::Vec4D> ks;            //!< every photon of the set (provider order)
  double v2 = 0.;                           //!< v_{n+2} + 2c (squared level)
  bool ok = false;
  std::vector<std::vector<int> > hel;       //!< provider labels, photons last
  std::vector<Complex> a0, rem;
};

class NLO_Base : YFS_Base {
public:
  void SetS(const double s) override;
  // IF real restoration diagnostics: statistics of subloc/subb
  long   m_ifi_n = 0;
  double m_ifi_sum = 0., m_ifi_min = 1e300, m_ifi_max = -1e300, m_ifi_sum2 = 0.;
  // prod_i subloc(k_i)/subb(k_i) over one event's photons.
  double m_ifi_prod = 1.;
  // B (m_ifi_prod - 1): what the IF ratios add to the real sum (0 without IFI)
  double m_real_ifi_soft = 0.;
  // Photons of the real sum above IFIOmega(), and those whose IF factor stayed 1, by reason.
  long m_ifi_eligible = 0, m_ifi_skip_emin = 0, m_ifi_skip_momcons = 0,
       m_ifi_skip_unusable = 0, m_ifi_skip_other = 0;
  // In x = E_gamma/sqrt(s), 5 bins of 0.1: m_ifi_x_r the reweight applied
  // (1 + S_IF/S_crude, Born momenta), m_ifi_x_e the ratio subloc/subb (mapped).
  long   m_ifi_x_n[5] = {0,0,0,0,0};
  double m_ifi_x_r[5] = {0.,0.,0.,0.,0.};
  double m_ifi_x_e[5] = {0.,0.,0.,0.,0.};


  NLO_Base();
  ~NLO_Base();

  //! Not owned (the YFS_Process's).
  YFS::Virtual     *p_virt     = nullptr;
  YFS::Real        *p_real     = nullptr;
  YFS::RealReal    *p_realreal = nullptr;
  YFS::RealVirtual *p_realvirt = nullptr;
  YFS::VirtualVirtual *p_vv    = nullptr;
  std::unique_ptr<YFS::Define_Dipoles> p_nlodipoles;
  std::unique_ptr<YFS::YFS_Form_Factor> p_yfsFormFact;
  //! Not owned (the YFS_Handler's).
  YFS::FSR  *p_fsr = nullptr;
  YFS::Define_Dipoles *p_dipoles = nullptr;
  //! Real providers by photon multiplicity ([1] p_real, [2] p_realreal).
  std::vector<YFS::Real_Correction*> m_realprov;
  //! One-loop providers by photon multiplicity ([1] p_realvirt).
  std::vector<YFS::RealVirtual*> m_rvprov;
  Vec4D_Vector m_plab, m_reallab, m_FSRPhotons, m_ISRPhotons, m_bornMomenta;
  // m_ISRPhotons ++ m_FSRPhotons, each carrying the dipole it came from.
  YFS::Photon_Vector m_photons;

  //! YFS: NLO_PHOTON_EMIN in GeV (-1: off), softer photons get no
  //! fixed-order real correction
  double PhotonEminNLO() const;
  ATOOLS::Flavour_Vector m_flavs;
  std::ofstream m_subscatter;
  histograms2d m_histograms2d;
  histograms1d m_histograms1d;
  ATOOLS::Momenta_Stretcher m_stretcher;

  double m_evts, m_real, m_eikeex, m_subloc;
  // Contributions of the hardest photon (*_hard1) and of the two hardest
  // (*_hard2): the matching truncated to 1 or 2 photons.
  double m_real_hard1, m_rv_hard1, m_rr_hard2;
  // The last CalculateReal(k)'s subloc and denominator (crude) in
  // tot = (r flux - subloc B/resc)/denominator.
  double m_lastsubloc = 0., m_lastdenom = 0.;
  double m_real_hard2, m_rv_hard2;
  int m_zeroV, m_zeroRV, m_zeroRR, m_nonZeroRR, m_nonZeroRV;
  // RV photons skipped below RV_SOFT_CUT.
  int m_softRV;
  // Double-real pairs skipped below RR_SOFT_CUT.
  int m_softRR;
  int m_zero_real_amp;
  bool m_failcut;


  void Init(Flavour_Vector &flav, Vec4D_Vector &plab, Vec4D_Vector &born);
  double m_acraicvirt = 1.;
  //! The selected process's providers (null: none), set with YFS_Handler::SetFlavours.
  void SetProviders(YFS::Virtual *virt, YFS::Real *real,
                    YFS::RealVirtual *realvirt, YFS::RealReal *realreal,
                    YFS::VirtualVirtual *vv);
  //! x = |n.J|^2/|J|^2 of the Born current at p, in the p0 + p1 rest frame
  //! with n along the beams.
  bool CurrentAlignment(const ATOOLS::Vec4D_Vector &p, double &x);
  std::map<const PHASIC::Process_Base *, long> m_alignment_checks;
  //! Whether a loop-ME provider must be built. ext: the card named an
  //! external loop generator (built even with ACRAIC on).
  inline bool NeedsVirtualProvider(bool ext=true) const
  { return (ext || !m_useacraic ||
                           // ACRAIC_Virtual external names the provider even for Loop_Generator Internal
                           m_acraicvirtsrc == acraicvirt::external); }
  //! ACRAIC's own virtual replaces the provider's (YFS: ACRAIC_Virtual).
  inline bool AcraicSuppliesVirtual() const
  { return m_useacraic && !m_looptool
           && (m_acraicvirtsrc == acraicvirt::acraic ||
               (m_acraicvirtsrc == acraicvirt::automatic && m_virtrequested)); }
  //! ACRAIC's virtual factor rho(Born+virtual)/rho(Born), set after MakeACRAIC().
  inline void SetAcraicVirtual(double f) { m_acraicvirt = f; }
  //! The raw one-loop and the YFS virtual form factor B subtracted from it.
  double m_virt_raw = 0., m_virt_subval = 0.;
  /*!
    YFS: ACRAIC_Virtual: helicity. The IR-finite complex virtual factor per
    helicity of the loop provider at the Born point m_plab,
      delta^h = A1^h/A0^h - run/2 - alpha B_4,
    A0, A1 the provider's tree and one-loop amplitudes (Delta_IR = 0), run the
    uniform vacuum-polarisation correction Virtual::Calc_V subtracts, Re 2 alpha
    B_4 the YFS virtual subtraction, Im alpha B_4 fixed so the common imaginary
    part is KKMC's (LoopHelicityIR). The Born-weighted average of 2 Re delta^h
    is v = m_oneloop/m_born. Labels are the provider's physical helicities.
  */
  bool m_lhelok = false;
  std::vector<std::vector<int> > m_lhel;
  std::vector<Complex> m_la0, m_ldelta;
  ATOOLS::Vec4D_Vector m_lhelmom;
  //! raw A1^h/A0^h at the Born point (not ok below VIRT_HEL_MINBORN), and
  //! the run and Im part delta^h was built with
  std::vector<Complex> m_lratio;
  std::vector<char> m_lratio_ok;
  double m_lrun = 0., m_limsh = 0.;
  long   m_lhel_n = 0, m_lhel_fail = 0, m_lhel_nfall = 0, m_lhel_ncfg = 0;
  double m_lhel_res_max = 0., m_lhel_res_sum = 0., m_lhel_res_sq = 0.;
  double m_lhel_clo_max = 0., m_lhel_ir_sum = 0., m_lhel_ir_sq = 0.;
  double m_lhel_ir_max = 0.;
  long   m_lhel_reshist[20] = {0};
  void BuildLoopHelicityFactors(double virt, double sub);
  bool LoopHelicityIR(const ATOOLS::Vec4D_Vector &p, double alpha, double mu2,
                      Complex &K, double &imsh) const;
  //! over the legs flavs (the (n+1)-point's photon is neutral and drops out)
  bool LoopHelicityIR(const ATOOLS::Flavour_Vector &flavs,
                      const ATOOLS::Vec4D_Vector &p, double alpha, double mu2,
                      Complex &K, double &imsh) const;
  //! YFS virtual subtraction in photon-mass regularisation (all dipoles)
  double VirtualSubPhotonMass();
  double PhotonMassLoopShift(PHASIC::Virtual_ME2_Base *lme, double e1,
                             const ATOOLS::Vec4D_Vector &p) const;
  void ReportLoopHelicity();
  /// false when the collinear approximation replaces the real ME
  inline bool NeedsRealProvider() const { return !m_coll_real; }
  double CalculateVirtual();
  double CalculateReal();
  double CalculateRealReal();
  // raw: unsubtracted (the double real subtracts for itself).
  double CalculateReal(Vec4D k, bool raw=false);

  // General-n real corrections by the YFS subset recursion, beta_0 = Born,
  //   beta_n(k_1..k_n) = M_n * flux
  //                    - sum over non-empty S subset of {1..n} of
  //                      [ prod_{i in S} Stilde(k_i) ] * beta_{n-|S|}({k}\S)

  YFS::Real_Correction *RealProvider(size_t nphotons) const;
  void SetRealProvider(size_t nphotons, YFS::Real_Correction *prov);
  YFS::RealVirtual *RealVirtualProvider(size_t nphotons) const;
  void SetRealVirtualProvider(size_t nphotons, YFS::RealVirtual *prov);
  //! ACRAIC: LOOP_BETA_MAX at ORDER 2, else 1
  static size_t RequestedMaxLoopPhotons();
  std::vector<LoopNHelicityFactors> m_loopnhel;
  bool BuildLoopNHelicityFactors(size_t i, size_t j, LoopNHelicityFactors &out);
  //! for any photon set S of m_photons
  bool BuildLoopNSetFactors(const std::vector<size_t> &S, LoopNHelicityFactors &out);
  void BuildLoopNPairs();
  long m_lnh_n = 0, m_lnh_fail = 0, m_lnh_polefail = 0, m_lnh_nfall = 0;
  long m_lnh_cone = 0, m_lnh_checked = 0, m_lnh_unstable = 0;
  double m_lnh_res_sum = 0., m_lnh_res_max = 0.;
  size_t MaxRealPhotons() const;
  //! YFS: NLO_MAX_PHOTONS (default 2)
  static size_t RequestedMaxRealPhotons();
  //! NLO_MAX_PHOTONS, or ACRAIC: TREE_BETA_MAX at ORDER 2. YFS.NLO's R_n
  //! still stops at RequestedMaxRealPhotons().
  static size_t RequestedMaxProviderPhotons();
  //! ACRAIC: ORDER 2 with its two-photon term: off with TREE_BETA_MAX 0 or 1
  static bool AcraicNeedsRealReal();

  
  bool RealMEForSubset(unsigned mask, double &me, std::vector<double> &subloc);

  //! beta_|mask| by the recursion above, memoised in m_rawbeta
  double RawBeta(unsigned mask);

  //! Unnormalised beta of this event, keyed by a bitmask over m_photons
  //! (Photon::m_beta10 and PhotonPair::m_beta20 hold the normalised ones).
  std::unordered_map<unsigned, double> m_rawbeta;

  //! beta_n/(crude eikonal product) for the photons in mask
  double CalculateRealN(unsigned mask);

  //! Sum of beta_n over every n-photon subset (n = 2 is CalculateRealReal())
  double CalculateRealMultiplicity(size_t n);
  double CalculateRealVirtual();
  // The real-virtual is the non-factorisable remainder on the real's own
  // (n+1)-body point, density, flux and coupling, kept per photon.
  struct RVPointInfo {
    bool ok = false;
    ATOOLS::Vec4D_Vector p;   //!< the (n+1)-body point, photon last
    double rho = 0.;          //!< kappa r flux/(den B): the photon's exact/crude
  };
  std::vector<RVPointInfo> m_rvinfo;
  RVPointInfo m_lastrvinfo;
  //! v = V_sub/B of this event
  bool m_vborn_ok = false;
  double m_vborn = 0.;
  //! EW_HIGHER_ORDER's part of m_oneloop/m_born
  double m_vewho = 0.;
  // ACRAIC: TNP_IFI: v_IF = (v(p) - v(pbar))/2, pbar = Born point with the final momenta swapped
  bool m_vifok = false;
  double m_vifodd = 0.;
  long m_vifn = 0, m_viffail = 0;
  //! BETA0_2: photonic factors, and the ACRAIC and YFS.NLO column settings
  YFS::Photonic_Factors m_b02;
  YFS::Beta02_Config m_b02acraic, m_b02nlo;
  long m_b02_n = 0, m_b02_fail = 0;
  //! BETA0_2 two_loop, l e -> l e: remainder D applied, outside the table's
  //! s range, below its leading-power |t|
  long m_mue_applied = 0, m_mue_outside_s = 0, m_mue_power = 0;
  std::unique_ptr<YFS::Dyson_VP> p_dysonvp;
  YFS::VP_Factors m_vp;
  long m_vp_n = 0, m_vp_fail = 0;
  YFS::ewhohel::code  m_ewhohel = YFS::ewhohel::averaged;
  YFS::m1square::code m_m1sq = YFS::m1square::averaged;
  long m_ghel_n = 0, m_ghel_fail = 0;
  mutable long m_m1sq_hel = 0, m_m1sq_avg = 0;
  int m_rvPoleFail = 0, m_rvNoVirt = 0;
  long m_rvLoopChecked = 0, m_rvLoopUnstable = 0;
  //! real-virtual photons skipped (YFS: RV_BEAM_CONE, ISR, pole veto)
  long m_rvBeamCone = 0, m_rvIsrSkipped = 0, m_rvPoleVeto = 0;
  bool RVInBeamCone(const ATOOLS::Vec4D_Vector &p) const;
  //! ACRAIC: HYBRID_ISR_RMIN: does this initial-state photon get V_2?
  bool InHybridIsrCone(const ATOOLS::Vec4D &k) const;
  //! YFS: VIRTUAL_CHECK - Born-level loops checked in a second frame / dropped
  long m_vLoopChecked = 0, m_vLoopUnstable = 0;
  double m_vLoopUnstableBorn = 0., m_vLoopBornSum = 0.;
  //! YFS: VIRTUAL_RMIN counters
  long m_vLoopRmin = 0;
  double m_vLoopRminBorn = 0.;
  //! YFS: VIRTUAL_FRACTION - loops evaluated / replaced by the reference v0
  long m_vFracEvaluated = 0, m_vFracSkipped = 0;
  //! ACRAIC: RV_FRACTION counters, m_rvSkipped: this event has no exact RV loops
  long m_rvFracEvaluated = 0, m_rvFracSkipped = 0;
  bool m_rvSkipped = false;
  double m_vFracSum = 0.;
  //! the reference v0 of YFS: VIRTUAL_FRACTION for the next event
  double VirtualFractionV0() const;
public:
  //! a uniform number in [0, 1) from the bits of the momenta (VIRTUAL_FRACTION,
  //! RV_FRACTION): the selection follows the kinematics, not the random stream
  static double KinematicsHash(const ATOOLS::Vec4D_Vector &p);
  static double RealVirtualFraction();
  inline bool RealVirtualSkipped() const { return m_rvSkipped; }
  //! v with the subtraction on the Born point's own legs, and
  //! that subtraction itself (loop coupling units)
  bool m_vborn_own_ok = false;
  double m_vborn_own = 0., m_vborn_own_sub = 0.;
  bool BornVirtualOnOwnLegs(double &vb);
  //! Y_IF(own legs) - Y_IF(event legs), added to the Born virtual's v
  double IFExponentLegShift();
  //! RV_PHOTON_CT: the external photon's alpha(0) counterterm on v_{n+1}
  bool m_rvct_done = false;
  double m_rvct = 0.;
  void CalibratePhotonCounterterm();
  //! RV_PHOTON_CT 2: the counterterm per external photon from the model's
  //! parameters, in the real-virtual provider's convention (OpenLoops' or
  //! Recola's). cim: the amplitude-level 2 Im c_amp/2 (per helicity only).
  double AnalyticPhotonCounterterm(double &cim) const;
  double m_rvct_im = 0.;
  //! a real-virtual provider: the remainder is on (YFS_Handler keeps v x real)
  bool RVRemainder() const;
  //! (lab photon, v_{n+1} - v_B) per photon whose RV was evaluated
  std::vector<std::pair<ATOOLS::Vec4D, double> > m_rvdv;
  //! the beams' invariant mass squared at each m_rvdv entry's (n+1)-point: below s
  //! when other initial-state photons were taken out of the beams
  std::vector<double> m_rvdv_spt;
  //! the last RealVirtualFactor's loop over tree, before its subtraction,
  //! that subtraction (B~/kappa on the point's legs), and the point in the
  //! loop frame
  double m_rvLastLt = 0., m_rvLastSub = 0.;
  ATOOLS::Vec4D_Vector m_rvLastLoop;
  /*!
    ACRAIC: REAL_VIRTUAL helicity. The (n+1)-point provider's per-helicity
    amplitudes, read after photon i's RealVirtualFactor call, as the remainder
    of RVHelicityFactors:
        delta_{n+1}^c = A1^c/A0^c - (1/2) B~(point legs)/kappa
                        - i imsh(point) + c_photon/2 ,
        delta_B^c'    = A1^c'/A0^c' (Born point) - run/2
                        - (1/2) B~(Born's own legs)/kappa - i imsh(Born) ,
        rem^c = delta_{n+1}^c - delta_B^c' ,
    c' the Born configuration with the same fermion labels (photon last).
    Configurations below VIRT_HEL_MINBORN keep rem = dv/2 (Born: delta_B = v_B/2).
  */
  std::vector<RVHelicityFactors> m_rvhel;
  bool RealVirtualHelicityRequested() const;
  bool BuildRealVirtualHelicityFactors(const Vec4D &k, double dv,
                                       const ATOOLS::Vec4D_Vector &plab,
                                       RVHelicityFactors &out);
  long   m_rvhel_n = 0, m_rvhel_fail = 0, m_rvhel_nfall = 0, m_rvhel_ncfg = 0;
  long   m_rvhel_nbornfall = 0;
  double m_rvhel_res_max = 0., m_rvhel_res_sum = 0., m_rvhel_res_sq = 0.;
  double m_rvhel_dv_max = 0., m_rvhel_dv_sum = 0., m_rvhel_dv_sq = 0.;
  void ReportRealVirtualHelicity();
  //! each photon's factor in REAL_COMBINE's product (1 if not evaluated)
  std::vector<double> m_prodfac;

  double CalculateRealVirtualRemainder(size_t i, const Vec4D &k);
  // Per photon of the single real, for the double real as the exact
  // two-photon remainder beyond REAL_COMBINE's product.
  struct RRPhotonInfo {
    bool ok = false;
    double delta = 0.;   //!< beta_1/(crude B), as in the product
    double flux = 1.;    //!< the flux on r
    double denom = 0.;   //!< the density (crude)
    double rho = 0.;     //!< exact over crude, kappa r flux/(denom B)
    ATOOLS::Vec4D_Vector pt;  //!< the (n+1)-body point, photon last
    double subloc = 0.;  //!< the subtraction over the density
    double factor = 1.;  //!< this photon's factor in REAL_COMBINE's product
  };
  std::vector<RRPhotonInfo> m_rrphot;
  RRPhotonInfo m_lastrrinfo;
  double RealRealRemainder(size_t i, size_t j);
  //! a double-real provider (v x RR is then left out of the weight)
  bool RRSinglesProduct() const;
  //! the pair's (n+2)-body point from the event, the other photons reduced
  bool EventPairPoint(size_t i, size_t j, ATOOLS::Vec4D_Vector &P);
  //! EventPairPoint for any photon set: Born legs, then the photons of S in S order
  bool EventSetPoint(const std::vector<size_t> &S, ATOOLS::Vec4D_Vector &P);
  //! the incoherent crude S~_II + sum S~_FF of photon k on the legs of pt
  double CrudeOnLegs(const ATOOLS::Vec4D_Vector &pt, const Vec4D &k);
  //! v_{n+1} = V_fin/T - B~(point legs) at the (n+1)-body point p (photon
  //! last): the IR-subtracted one-loop over the tree, loop coupling units.
  bool RealVirtualFactor(const ATOOLS::Vec4D_Vector &p, double &v1);
  //! YFS: RV_NEXT_TO_SOFT: v_{n+1} from the soft expansion through O(x),
  //! lt_B(p~) - B~(p), p~ the legs shifted as in NextToSoftShiftedLegs.
  bool NextToSoftRealVirtualFactor(const ATOOLS::Vec4D_Vector &p, double &v1);
  /*!
    The legs of the (n+1)-body point p (photon last) moved by the
    helicity-summed subleading soft operator,
      p~_l = p_l - Q_l/J^2 (J - k (p_l.J)/(p_l.k)),  J = sum_l theta_l Q_l p_l/(p_l.k),
    which conserves momentum without the photon, then put on their mass shells
    (O(k^2)). False for a neutral event or a failed projection.
  */
  bool NextToSoftShiftedLegs(const ATOOLS::Vec4D_Vector &p,
                             ATOOLS::Vec4D_Vector &pt) const;
  /*!
    The finite part of the one-loop soft function over the eikonal factor,
    Delta_S = lt_{n+1} - lt_B(p~) through O(x), for the (n+1)-body point p
    (photon last), in the loop provider's convention (alpha_over_pi, scale mu2):
      Delta_S = (alpha/pi) sum_l G_l [ln(mu^2/m_l^2) + g(rho_l, theta_l)],
    rho_l = 2 p_l.k/m_l^2 (NLO_NextToSoftRV.C). False near a zero of the
    eikonal factor (max_l |G_l|/x > 3) or with a massless charged leg.
  */
  bool NextToSoftSoftFunction(const ATOOLS::Vec4D_Vector &p, double alpha_over_pi,
                              double mu2, double &deltas) const;
  /*!
    The double virtual's pole check. With a double-virtual provider that
    reports its massive Laurent series (VV_Generator: Internal, e.g.
    EXTRA_XS/NNLO/ee_aa_QED_VV.H), check per event that YFS's subtraction
    cancels the two-loop soft poles:
      m1m_-1 = sigma_-1,  m2m_-2 = sigma_-1^2/2,  m2m_-1 = sigma_-1 m1m_0,
    sigma = 2 B/(alpha/pi) of the event's dipoles, m1m/m2m the provider's
    massified series (alpha/2pi units). Diagnostic only.
  */
  void CheckVVPoles();
  void ReportVVPoles();
  //! BETA0_2 two_loop gamma gamma hard function: Born points with the provider,
  //! and those skipped for BETA0_2_DIPHOTON_POWER_CUT
  long m_b02aa_n = 0, m_b02aa_skip = 0;
  long   m_vvp_n = 0, m_vvp_fail = 0;
  double m_vvp_max[3] = {0., 0., 0.};
  long   m_vvp_digits[3][17] = {{0}};
  //! Map the Born configuration onto one with the photons k (boosted in place).
  void MapMomenta(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D_Vector &k);
  /*
    The (n+1)-body point for beta_1(k_j) of an initial-state photon when the
    event has other photons: k_j's direction and the beam directions kept in
    the lab, the final state boosted rigidly, beams and photon scaled by one x
    (KKMC's beta_1 convention). False when it does not apply, and MapMomenta
    then uses the rest-frame construction.
  */
  bool MapMomentaScaled(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D_Vector &k,
                        bool anylabel = false);
  //! The Born process, for the Born at momenta other than the event's.
  PHASIC::Process_Base *p_bornproc = nullptr;
  double BornME2At(const ATOOLS::Vec4D_Vector &p);
  //! (N+n)!/N! for n extra photons over N photons in the Born; 1 without
  //! Born photons.
  double BornPhotonSym(size_t nextra) const;
  /*
    Born-photon multichannel. With photons in the Born final state, an
    initial-state photon passing the generation cuts is itself Born-eligible,
    so one final state arises from every assignment of photons to "Born pair"
    and "ISR". BornPhotonChannelSum returns
        G = sum_b h_b / h_gen ,   h = prod_{ISR photons} S~_II(k) B(Born pair) s/s'
    over the assignments b passing the Born selector and the generator's v_max
    (so G >= 1), B the Born |M|^2 at the pair's reduced point, h with
    S~_II + sum_FF S~_FF of the resonant dipoles per photon. lab: the Born
    final legs, pre-FSR. jswap >= 0: only the assignments exchanging ISR photon
    jswap with one Born photon. nalt: the number of other assignments that
    passed. density: replaces h by the generator's density of the assignment
    (slot, pick), slot the Born photon legs and pick[a] the candidate on slot[a].
  */
  typedef std::function<double(const std::vector<size_t> &,
                               const std::vector<size_t> &)> ChannelDensity;
  double BornPhotonChannelSum(const ATOOLS::Vec4D_Vector &lab,
                              const std::vector<ATOOLS::Vec4D> &isr,
                              YFS::Dipole &dII, int jswap,
                              int *nalt = nullptr,
                              const ChannelDensity *density = nullptr);
  //! 1/G for the photon k of this event (1 when k is not a photon of the
  //! event), used on the one-photon real.
  double BornPhotonChannelWeight(const ATOOLS::Vec4D &k);
  //! the generator's v_max and s for the channel check
  double m_bpmc_vmax = 1., m_bpmc_s = -1.;
  int m_bpmc_lastn = 0;
  /*
    The Born at invariant R^2 relative to the event's Born, both built from
    the event's pre-FSR final state Q_pre (m_plab): beams back to back along
    the lab axis in R's rest frame, final legs along their directions in
    Q_pre's rest frame, rescaled to R^2. R = Q_pre gives the event's Born
    point (m_me2pre).
  */
  double m_me2pre = -1.;
  bool   PreFSRBornRatio(const ATOOLS::Vec4D &R, double &bratio);
  bool   GeneratorReaches(const ATOOLS::Vec4D_Vector &p);
  bool   PreFSRBornPoint(const ATOOLS::Vec4D &R, ATOOLS::Vec4D_Vector &p) const;
  ATOOLS::Vec4D PreFSRSystem() const;
  //! Final-state photons: Q fixed, the final legs recoil. MapMomentaFSR:
  //! every final leg rescaled in the common rest frame (one resonant pair).
  bool MapMomentaFSR(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D_Vector &k);
  //! only the legs of the photon's OWN dipole recoil, the other pairs sit at
  //! their pre-emission momenta. Reduces to MapMomentaFSR for one pair.
  bool MapMomentaFSRDipole(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D_Vector &k);
  //! the same point for photons the pole scheme's W-pair dipole radiated
  bool MapMomentaFSRPole(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D_Vector &k);
  //! the beams of an FSR-mapped point, at the pre-emission final state's s'
  bool RebuildBeamsAtPreFSR(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D_Vector &k,
                            const char *tag);
  const YFS::Photon *FindPhoton(const ATOOLS::Vec4D &k) const;
  //! The event's legs AFTER final-state emission (m_plab holds the legs before).
  ATOOLS::Vec4D_Vector m_postlab;
  //! Per photon of the last CalculateReal(): the coherent eikonal beta_1
  //! subtracted over the crude it was divided by. The IF real weight built
  //! from these telescopes to r flux/(S~ B) per photon.
  std::vector<double> m_wifterms;
  inline const std::vector<double> &WIFTerms() const { return m_wifterms; }
  inline void SetPostEmissionMomenta(const ATOOLS::Vec4D_Vector &p) { m_postlab = p; }
  bool PhotonIsFSR(const ATOOLS::Vec4D &k) const;
  // True when MapMomenta reduced an event with other photons, so the mapped
  // point is not the event and CalculateReal divides beta_1 by its crude.
  bool m_map_reduced = false;
  // With the Born reference passed in: MakeACRAIC runs before CalculateNLO,
  // so m_bornMomenta still holds the previous event.
  void MapMomenta(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D &k,
                  const ATOOLS::Vec4D_Vector &ref);
  void MapMomenta(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D &k);
  void MapMomenta(ATOOLS::Vec4D_Vector &p, ATOOLS::Vec4D &k1, ATOOLS::Vec4D &k2);
  // Diagnostics (NLO_Checks.C)
  void WriteHistograms();
  void CheckMassReg();
  //! YFS: VIRTUAL_CHECK: the loop again in a second frame, dropped if unstable
  void CheckVirtualStability(double &virt, const double sub);
  //! the Born's one-loop in CanonicalBeamFrame (all but ACRAIC_Virtual helicity)
  bool BornLoopInCanonicalFrame() const;
  //! is a Born photon within r < rmin of a beam?
  bool BornPhotonNearBeam(const double rmin) const;
  void ReportVirtualCheck();
  //! B~(K) and the final-leg form factor on the point's and the generation legs
  void SoftSumsOnBothLegs(const Vec4D_Vector &legs, const double K,
                          double &bt_pt, double &bt_gen,
                          double &dY_pt, double &dY_gen);
  void CheckMasses(Vec4D_Vector &p, int realmode=0);
  bool CheckMomentumConservation(Vec4D_Vector p);
  void CheckRealSub(Vec4D k, int mode);
  //! Collinear-limit counterpart of CheckRealSub: fixed photon energy, swept
  //! angle, checked against the closed-form eikonal (Check_Real_Sub: 3).
  void CheckRealCollinearSub(Vec4D k, int mode);
  // Check_Real_Sub: 2 scatter: photon energy, pT, angle to the nearest
  // charged particle, subtracted residual.
  void RecordSubScatter(const ATOOLS::Vec4D &k, double residual,
                        const std::string &tag, double eik = 1.0);
  inline void SetBorn(double b) { m_born = b; m_me2pre = -1.; }
  inline void SetBornProc(PHASIC::Process_Base *p) { p_bornproc = p; }
  inline void SetMomentum(Vec4D_Vector &p) { m_plab = p;}
  inline void SetFSR(YFS::FSR *p) {p_fsr = p;}
  inline bool HasVirtual() {return m_looptool;}
  //! The card asked for the virtual (V in NLO_Part), with or without a loop
  //! provider (HasVirtual() is false without one).
  bool m_virtrequested = false;
  inline void SetVirtualRequested(bool r) { m_virtrequested = r; }
  inline bool VirtualRequested() const { return m_virtrequested; }
  inline bool HasReal() {return m_realtool;}
  //! An exact double-virtual provider (p_vv), without one the VV comes from
  //! the EEX series (VV_EEX, NNLO_VV*).
  inline bool HasVV() {return m_vvtool;}
  //! YFS: EW_HIGHER_ORDER - see NLO_Virtual.C
  void AddEWHigherOrder();
  //! YFS: BETA0_2 / ACRAIC: BETA0_2 - the photonic two-loop beta_0^(2) at
  //! LL+NLL (YFS/Main/Beta0_2.H), built at the end of CalculateVirtual on the
  //! loop's Born point. Each column composes it with its own one-loop delta.
  void InitBeta02();
  void BuildBeta02();
  void ReportBeta02();
  //! v of the loop provider alone: m_oneloop/m_born less EW_HIGHER_ORDER
  double VOneLoop() const;
  //! ACRAIC: TNP_IFI: v_IF of this event (0 when not built), see m_vifodd
  inline double VirtualIFOdd() const { return m_vifok ? m_vifodd : 0.; }
  inline bool VirtualIFOddOk() const { return m_vifok; }
  //! the one-loop V_sub of the Born point with the two final momenta exchanged
  bool MirroredOneLoop(YFS::Define_Dipoles *vsub, double &onem);
  void ReportVirtualIFOdd() const;
  inline bool Beta02Ok() const { return m_b02.ok; }
  inline const YFS::Photonic_Factors &Beta02Factors() const { return m_b02; }
  inline const YFS::Beta02_Config &Beta02Acraic() const { return m_b02acraic; }
  inline const YFS::Beta02_Config &Beta02Nlo()  const { return m_b02nlo; }
  //! YFS.NLO, relative to the Born: (1 + v1/2 + d2)^2 - 1 - v1 with
  //! d2 = delta^(2) of delta = v1/2 (the squared-level |1 + delta + d2|^2)
  double Beta02SquaredLevel() const;
  //! YFS: DYSON_VP - the Dyson-resummed photon vacuum polarisation beyond the
  //! provider's first order (YFS/Main/Dyson_VP.H), at the loop's Born point.
  void BuildDysonVP();
  //! ACRAIC: EW_HIGHER_ORDER_HELICITY - delta_G(h) per helicity in the
  //! provider's physical labels, Born-weighted 2 Re delta_G = v_HO.
  void BuildEWHigherOrderHelicity();
  inline YFS::ewhohel::code EWHOHelicityMode() const { return m_ewhohel; }
  inline double VEWHigherOrder() const { return m_vewho; }
  bool m_ghelok = false;
  std::vector<std::vector<int> > m_ghel;
  std::vector<Complex> m_gdelta;
  inline bool DysonVPOn() const { return p_dysonvp != nullptr; }
  inline const YFS::VP_Factors &DysonVPFactors() const { return m_vp; }
  inline bool HasRealVirtual() {return m_realvirt;}
  inline bool HasNLO()  {return m_realtool || m_looptool;}
  inline bool HasNNLO() {return m_rrtool   || m_realvirt;}

private:
  // The terms of CalculateReal(k) for one photon, filled by the helpers below in order.
  struct RealTerms {
    ATOOLS::Vec4D kk;           //!< the event's photon
    ATOOLS::Vec4D k;            //!< the photon at the (n+1)-body point
    ATOOLS::Vec4D_Vector p;     //!< the (n+1)-body point, photon last
    ATOOLS::Vec4D_Vector pp;    //!< the point's Born legs
    double r = 0.;              //!< the real, in the Born's normalisation
    double r_nomc = 0.;         //!< r before the Born-photon multichannel share
    double flux = 0.;           //!< the flux r is multiplied by
    double subloc = 0.;         //!< the eikonal beta_1 subtracts
    double subb = 0.;           //!< the event's density (crude)
    double subb_loc = 0.;       //!< the density at the point (Sub_Mode global)
    double tot;                 //!< beta_1/S~, an unknown Sub_Mode leaves it unset
  };
  void   MapRealPoint(RealTerms &rt);
  void   RealME(RealTerms &rt);
  void   RealFlux(RealTerms &rt);
  void   RealSubtraction(RealTerms &rt);
  void   SubEikPreFSRMultichannelFSR(RealTerms &rt);
  double Sub8FSRChannelDensity(const RealTerms &rt, sub8fsrlegs::code fsrlegs,
                               double sFFgen);
  bool   RealMEUsable(const RealTerms &rt);
  void   PointDenominator(RealTerms &rt);
  void   PreFSRMultichannelISRPhoton(RealTerms &rt);
  void   AssembleBeta1(RealTerms &rt);
  void   IFIRealRatio(const RealTerms &rt);
  enum class real_exit { completed, momentum_conservation, unusable_me };
  real_exit m_real_exit = real_exit::completed;
  bool   m_ifi_applied = false;
  void   CountIFISkip();
  void   ReportBadReal(const RealTerms &rt);
  void   StoreRealPointInfo(const RealTerms &rt);

  //! the settings below, read once by the constructor
  void ReadNLOSettings();
  realcombine::code m_realcombine = realcombine::product;    //!< YFS: REAL_COMBINE
  double m_photonemin = 0.;                                   //!< YFS: NLO_PHOTON_EMIN
  sub8fsrlegs::code m_sub8fsrlegs = sub8fsrlegs::point_density; //!< YFS: SUB8_FSR_LEGS
  double m_sub8y0 = 0.01;                                     //!< YFS: SUB8_Y0
  bool   m_vcheck = false;                                    //!< YFS: VIRTUAL_CHECK
  double m_vcheckabove = 0., m_vchecktol = 1e-2;              //!< VIRTUAL_CHECK_ABOVE, _TOL
  double m_vrmin = 0.;                                        //!< YFS: VIRTUAL_RMIN
  double m_vfraction = 1.;                                    //!< YFS: VIRTUAL_FRACTION
  bool   m_vfracv0fixed = false;                              //!< VIRTUAL_FRACTION_V0 set
  double m_vfracv0 = 0.;                                      //!< YFS: VIRTUAL_FRACTION_V0
  double m_rvfraction = 1.;                                   //!< ACRAIC: RV_FRACTION
  //! ACRAIC: TNP_IFI: the virtual's IF part from the loop at the mirrored Born point
  bool   m_tnpifi = false;
  acraicrv::code m_acraicrv = acraicrv::automatic;            //!< ACRAIC: REAL_VIRTUAL
  double m_virthelminborn = 1e-3;                             //!< ACRAIC: VIRT_HEL_MINBORN
  double m_hybridisrrmin = -1.;                               //!< ACRAIC: HYBRID_ISR_RMIN
  double m_rvloopcheckangle = 1e-4, m_rvloopchecktol = 1e-3;  //!< YFS: RV_LOOP_CHECK_ANGLE, _TOL
  double m_rvbeamcone = -1.;                                  //!< YFS: RV_BEAM_CONE
  double m_rvpoletol = 0.;                                    //!< YFS: RV_POLE_TOL
  double m_rvntsxcut = 0., m_rvntsvmin = 0.05;                //!< YFS: RV_NEXT_TO_SOFT_XCUT, _VMIN
  rvphotonct::code m_rvphotonct = rvphotonct::analytic;       //!< YFS: RV_PHOTON_CT
  //! ACRAIC: LOOP_BETA_MAX: pairs need both x above max(LOOP_BETA_XCUT, BETA2_XCUT)
  //! and YFS: LOOP_SOFT_FLOOR
  double m_loopbetaxcut = 0.05, m_loopsoftfloor = 1e-4;
  double m_b02powercut = 1e-3;                                //!< YFS: BETA0_2_DIPHOTON_POWER_CUT
  //! whether each Born process has a space-like exchange line (REAL_COMBINE auto)
  std::map<const PHASIC::Process_Base*, int> m_exchangeline;
  //! the one-time messages and warnings
  bool m_rrsoftcuttold = false, m_vvpoleswarned = false;
  long m_b02aa_novv = 0;
  long m_prefsrbornfail[3] = {0, 0, 0};   //!< PreFSRBornRatio, by reason
};


}
#endif