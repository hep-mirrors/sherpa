#ifndef YFS_Main_YFS_Handler_H
#define YFS_Main_YFS_Handler_H

#include "YFS/Main/YFS_Base.H"
#include "YFS/Main/ISR.H"
#include "YFS/Main/FSR.H"
#include "YFS/Main/Coulomb.H"
#include "YFS/Main/Debug.H"
#include "YFS/Main/Photon.H"
#include "YFS/Main/Emission.H"
#include <map>
#include <functional>
#include "YFS/Main/Underlying_Born.H"
#include "YFS/NLO/NLO_Base.H"
#include "YFS/NLO/NC_Weak.H"
// #include "BEAM/Main/Beam_Base.H"
#include "BEAM/Main/Beam_Spectra_Handler.H"
// #include "MODEL/Main/Model_Base.H"
#include "YFS/Main/Define_Dipoles.H"
#include "YFS/ACRAIC/Acraic_Base.H"
#include "ATOOLS/Phys/Weights.H"
#include <set>
#include <memory>


// #include <iostream>
// #include <fstream>
namespace ATOOLS { class Blob_Data_Base; }


namespace YFS {

    class YFS_Weight_Builder;

    class YFS_Handler : public YFS_Base {

        friend class YFS_Weight_Builder;

    public:
         // constructor
        YFS_Handler();
        void RefuseUnweightedWithoutIntegratedNLO() const;

        // destructor
        ~YFS_Handler();

    private:

        struct YFS_Event {
          // -- kinematics -----------------------------------------------
          Vec4D_Vector m_plab, m_reallab, m_bornMomenta;
          Vec4D_Vector m_acraiclegs;
          Vec4D_Vector m_sprimeBeams;
          ATOOLS::Poincare m_cmsboost;
          ATOOLS::Vec4D m_Wm, m_Wp;
          ATOOLS::ParticleMomMap m_outparticles;

          // -- photons --------------------------------------------------
          YFS::Photon_Vector m_photons;
          YFS::Photon_Vector m_me_photons;
          Vec4D_Vector m_ISRPhotons, m_FSRPhotons;
          Vec4D_Vector m_fsrphotonsforME;
          ATOOLS::Vec4D m_photonSumISR, m_photonSumFSR;

          // -- weights and form factors ---------------------------------
          double m_yfsweight = 0.;
          //! the weight of this phase-space point is made (YFS: WEIGHT_PER_POINT)
          bool m_weightmade = false;
          double m_formfactor = 1.;
          double m_formfactor_sum = 0.;
          double m_coulSub = 0.;
          double m_coulho = 1.;
          double m_ww_formfact = 1.;
          double m_real = 1.;
          double m_eex = 0.;

          // -- fixed-order accumulators ---------------------------------
          double m_nlo_real = 0., m_nlo_virtual = 0., m_nlo_rv = 0., m_nlo_rr = 0.;
          //! Sum of the fixed-order real corrections above the double real
          double m_nlo_rn = 0.;
          //! YFS: VIRTUAL_COMBINE 1: v times the real correction, (V/B)(R+RR+RN)
          double m_nlo_vxr = 0.;
          //! YFS: BETA0_2: the squared-level beta_0^(2) of YFS.NLO, B v2 times
          //! (1 + real/B) where v multiplies the real (VIRTUAL_COMBINE product)
          double m_nlo_beta02 = 0.;
          //! YFS: DYSON_VP: the squared-level VP resummation of YFS.NLO, placed as v2
          double m_nlo_vp = 0.;
          double m_nlo_real_hardest = 0., m_nlo_rv_hardest = 0.;
          //! YFS: IFI_Real: B (prod_j r_IF(k_j) - 1), the per-photon IF
          //! restoration inside m_nlo_real (0 without IFI_Real)
          double m_nlo_real_ifisoft = 0.;
          double m_nlo_rr_2hardest = 0., m_nlo_real_2hardest = 0.;
          double m_nlo_rv_2hardest = 0.;
          ATOOLS::Weights_Map m_nlo_weightsmap;
          bool m_nlo_current = false;
          std::vector<std::pair<ATOOLS::Vec4D,double> > m_extrealphot;

          // -- ACRAIC, per event ------------------------------------------
          double m_acraicfactor = 0.;
          //! named-weight ratio. Set in GenerateWeight once IFI_Real is known.
          double m_corr_nominal = 1., m_corr_acraic = 0., m_corr_eex = 1.;
          //! ACRAIC: ORDER 2 only - the O(alpha^1) ACRAIC correction of the
          //! same event (named weight ACRAIC_O1), composed exactly as ORDER 1
          double m_corr_acraic_o1 = 0.;
          //! ACRAIC: STRICT_O1_STREAM, (rho_1 + v Re<C_0,C_1>)/rho_crude
          double m_corr_acraic_o1s = 0.;
          double m_corr_acraic_o0 = 0.;   //!< ACRAIC: WEIGHT_O0, rho_0/rho_crude
          //! ACRAIC: FIXED_ORDER_STREAM, the O(alpha) truncation (see GenerateWeight)
          double m_corr_acraic_fo = 0.;
          //! ACRAIC: FIXED_ORDER_STREAM at ORDER 2, the O(alpha^2) truncation
          double m_corr_acraic_fo2 = 0.;
          //! ... and with the column's own O(alpha^3) term (ACRAIC_FixedOrder3)
          double m_corr_acraic_fo3 = 0.;
          //! ... and with (1+v/2) on the whole of A_1 (ACRAIC_O1V1)
          double m_corr_acraic_o1v1 = 0.;
          //! ORDER 2 external-virtual compositions: (v/2) on A_0 (ACRAIC_O2V0)
          double m_corr_acraic_v0 = 0., m_corr_acraic_v1 = 0.;
          //! ... and (1+v/2) on the whole of A_2 (ACRAIC_O2V2)
          double m_corr_acraic_v2 = 0.;
          //! ACRAIC: BETA0_2: the ACRAIC correction without beta_0^(2) (ACRAIC_NO_B02)
          double m_corr_acraic_nob02 = 0.;
          //! YFS: DYSON_VP: the ACRAIC correction without the VP resummation (ACRAIC_NO_VP)
          double m_corr_acraic_novp = 0.;
          //! ACRAIC correction with the isr_nll remainder (ACRAIC_RVNLL)
          double m_corr_acraic_rvnll = 0.;
          //! ACRAIC correction without the two-photon one-loop residual (ACRAIC_NO_LOOP2)
          double m_corr_acraic_noloop2 = 0.;
          //! ACRAIC correction without the photons' dv^2 terms (ACRAIC_NO_RV2)
          double m_corr_acraic_norv2 = 0.;
          //! ACRAIC correction without the factorised beta_2 virtual (ACRAIC_NO_B2V)
          double m_corr_acraic_nob2v = 0.;
          //! ACRAIC: TNP_STREAMS: the class templates T_c/rho_crude (with the IF
          //! cut) at O(alpha) (ACRAIC_TNP1_*) and at ORDER 2 (ACRAIC_TNP2_*)
          std::vector<double> m_tnp1, m_tnp2;
          //! ACRAIC: TNP_IFI: the IFI template at O(alpha) and at ORDER 2
          std::vector<double> m_tnpifi;
        };
        YFS_Event m_ev;

        void StartEvent() { m_ev = YFS_Event(); }

        bool   m_setparticles, m_asymbeams;
        int m_negskip;
        long m_nonfinite = 0;
        long m_regcheck_n[2] = {0, 0}, m_regcheck_bad[2] = {0, 0};   //!< [ISR, FSR]
        double m_regcheck_min[2] = {1e300, 1e300};
        long m_regcheck_zero = 0;
        std::unique_ptr<YFS::Coulomb> p_coulomb;
        ATOOLS::Particle_Vector m_particles;
        std::vector<std::unique_ptr<ATOOLS::Particle> > m_particle_store;
        ATOOLS::Flavour_Vector m_flavs;
        std::vector<double> m_mass;
        BEAM::Beam_Spectra_Handler *p_beams = nullptr;
        std::unique_ptr<YFS::ISR> p_isr;
        std::unique_ptr<YFS::Debug> p_debug;
        ATOOLS::nlo_type::code m_nlotype{ATOOLS::nlo_type::born};
        Flavour_Vector m_inflav;
        int m_hadronbeam = -1;
        // electron-ion running, per event (YFS_Handler_LeptonHadron.C)
        struct LeptonHadron_State {
          ATOOLS::Vec4D beam, ptin;
          // the reduced Born: parton and outgoing electron (weak weight)
          ATOOLS::Vec4D pq, ptout;
          double spdf = 0., v = 0., weight = 0., Y = 0.;
          double emin = 0.;     // IR_CUTOFF/2 in GeV
          bool ok = false;
          // beta-bar_1 (NLO_Part R): one real configuration per photon (the
          // Born legs with the beam electron and this photon alone, in YFS
          // order), its eikonal S~, and the lepton-vertex virtual delta_V
          bool nlo = false;
          std::vector<ATOOLS::Vec4D_Vector> realconf;
          std::vector<double> realeik;
          // flux of the real configuration over the Born's: Comix's real and
          // the Born B carry the same (no) flux factor
          std::vector<double> realflux;
          // per configuration R/(S~ B) from Comix's projected squared real
          // (YFS.NLO's c_i), -1 where it was not evaluated
          std::vector<double> realc;
          double deltav = 0.;
          size_t nphot = 0;     // ISR + FSR set photons in the record
          ATOOLS::Vec4D_Vector born;   // the reduced Born (p~, p_q -> p~', X)
          // MC@NLO: the weight of this phase-space point is made once (see
          // LeptonHadronProviderSet)
          bool weightmade = false;
          // what the photons were generated from, to rebuild the record on
          // an S event's MC@NLO emission (RemapLeptonHadronRecord): the
          // outgoing electron after the ISR set, whether that set has
          // photons, and the FSR set's photons in the pair frame
          ATOOLS::Vec4D pisr;
          bool isrphotons = false;
          ATOOLS::Vec4D_Vector fsryhat;
        };
        LeptonHadron_State m_lh;
        size_t LeptonBeam() const;
        size_t OutgoingLepton() const;
        void GenerateLeptonHadronWeight();
        //! ACRAIC on the lepton line: nominal weight and YFS.ACRAIC* columns
        void AddLeptonHadronACRAIC(ATOOLS::Weights &wyfs, double corr);
        //! ACRAIC: TNP_BAND_STREAMS on the lepton line (nominal +- N_t T_t per parameter)
        void AddLeptonHadronTnpBand(ATOOLS::Weights &wyfs, const std::vector<double> &tnpw);
        /*
          MC@NLO with lepton-line QED: the lepton-line Born and real for one
          parton multiplicity, S (e q -> e q) or H (e q -> e q g). MCatNLO_Process
          builds both; the set whose multiplicity is that of the phase-space
          point is active. Empty for NLO_Mode YFS, which hands its providers
          over in YFS_Process::MakeActive.
        */
        struct LeptonHadronProviderSet {
          size_t nlegs = 0;
          PHASIC::Process_Base *born = nullptr, *real = nullptr;
          YFS::Real *realprov = nullptr;
        };
        std::vector<LeptonHadronProviderSet> m_lhsets;
        //! the multiplicity of the active set (0: none active)
        size_t m_lhactivelegs = 0;
        inline bool LeptonHadronSetsActive() const { return !m_lhsets.empty(); }
        //! make the provider set of an nlegs-leg Born active (false: none)
        bool SelectLeptonHadronSet(size_t nlegs);
        //! MC@NLO: the Born |M|^2 of this point's channel, in the normalisation
        //! of the Born process's own differential
        double LeptonHadronBornME() const;
        long m_lh_acraic_fail = 0;
        //! ACRAIC lepton line: photons taken from the stable squared real (this rank)
        long m_lh_acraic_unstable = 0, m_lh_acraic_photons = 0;
        //! ACRAIC: TNP_STREAMS on the lepton line: worst |sum_c T_c / nominal - 2| (this rank)
        double m_lh_tnp_worst = 0.;
        //! 1 + delta_weak on the reduced Born, 1 where it does not apply
        double LeptonHadronWeakFactor();
        //! the weak one-loop weight YFS.WEAK (YFS: WEAK_WEIGHT)
        std::unique_ptr<YFS::NC_Weak> p_ncweak;
        std::set<std::string> m_ncweak_skipped;
        bool LeptonHadronNLO() const;
        
        std::unique_ptr<YFS::NLO_Base> p_nlo;
        std::unique_ptr<YFS::FSR> p_fsr;
        std::unique_ptr<YFS::YFS_Form_Factor> p_yfsFormFact;
        std::unique_ptr<YFS::Define_Dipoles> p_dipoles;
        std::unique_ptr<YFS::Acraic_Base> p_acraic;
        std::map<std::string, std::unique_ptr<YFS::Acraic_Base> > m_acraicstore;
        std::string m_acraickey;
        //! CalculateBeta through BuildNamedWeights and their probes (YFS_Weight_Builder.C)
        std::unique_ptr<YFS::YFS_Weight_Builder> p_weights;

        struct Acraic_Stats {
          //! ACRAIC vs the external providers, per point: running mean and worst.
          long   m_cmp_n = 0;
          double m_vsum = 0., m_vworst = 0.;   //!< virtual
          double m_rsum = 0., m_rworst = 0.;   //!< real
          double m_tsum = 0., m_tworst = 0.;   //!< total
          //! (ACRAIC factor)/(EEX factor) over the events where ACRAIC supplied one.
          double m_oesum = 0.;
          long   m_oen = 0;
          //! Events where the ACRAIC weight was unusable and EEX was used instead.
          long   m_bad = 0;
          void AddCompare(double dv, double dr, double dt) {
            m_vsum += dv; m_vworst = std::max(m_vworst, dv);
            m_rsum += dr; m_rworst = std::max(m_rworst, dr);
            m_tsum += dt; m_tworst = std::max(m_tworst, dt);
            ++m_cmp_n;
          }
          void AddOverEex(double ratio) { m_oesum += ratio; ++m_oen; }
        };
        Acraic_Stats m_acraicstats;
        std::map<std::string, long> m_fsrfail;
        long m_fsrtrials = 0;
        void CountFSRFailure(const std::string &what);
        bool ExchangeLinesPassTMin(const ATOOLS::Vec4D_Vector &p) const
        { return ExchangeLinesPassTMin(p, m_exchange_tmin); }
        bool ExchangeLinesPassTMin(const ATOOLS::Vec4D_Vector &p, double tmin) const;
        bool BornPhotonsPassReducedBeamAngle(const ATOOLS::Vec4D_Vector &p) const;
        bool PhotonResolutionPasses() const;
        //! This event's s, handed to every YFS object the handler owns.
        void SetEventS(const double s);
        //! Whether the kept initial-initial dipole was built on this event's
        //! beams (it is built once, and a beam spectrum moves the beams).
        bool IIDipoleIsCurrent();
        PHASIC::Process_Base *m_acraicborn = nullptr, *m_acraicreal = nullptr;
        //! the Born and real process groups the channels above are drawn from
        PHASIC::Process_Base *m_borngroup = nullptr, *m_realgroup = nullptr;
        //! the process group each n-photon real provider was built with, the
        //! channels of a container being drawn from it
        std::map<YFS::Real_Correction*, PHASIC::Process_Base*> m_realprovgroups;
        //! YFS: REAL_BORN_PHOTON_MULTICHANNEL: this event's G (ACRAIC crude)
        double m_bpmc_evtG = 1.;  int m_bpmc_evtn = 0;

    public:

        void Init(std::vector<double> &splimits, const Flavour_Vector &fl);

        bool MakeYFS(ATOOLS::Vec4D_Vector &p);
        bool MakeYFS();
        void SetLimits(const double &smin, const double &s);
        void SetFlavours(const Flavour_Vector &fl);
        /*!
         * The flavours of the channel of a process group being evaluated
         * (e.g. one of the 93 93 children). Only the final-state flavours,
         * masses and the ACRAIC object change; the momenta are kept. ISR mode only.
         */
        void SetChannelFlavours(const Flavour_Vector &fl);
        void SetMomenta(const ATOOLS::Vec4D_Vector &plab);
        void SetBornMomenta(const ATOOLS::Vec4D_Vector &plab);
        void InitializeACRAIC(const ATOOLS::Flavour_Vector &fl);
        //! Point ACRAIC (and the NLO base) at the Born and real channels of fl
        void SetAcraicChannelProcs(const ATOOLS::Flavour_Vector &fl);
        //! Hand ACRAIC the Born and one-photon real processes, so it can take
        //! its spin amplitudes from Comix rather than hand-coded spinors.
        void SetAcraicProcs(PHASIC::Process_Base *born, PHASIC::Process_Base *real);
        //! The handler is shared by every process block. Before a new block's
        //! flavours are set, drop the previous block's Born and real groups,
        //! which do not contain its channels; YFS_Process::MakeActive hands
        //! the new block's own groups over once they exist.
        void ReleaseActiveProcess();
        /*!
          End of the run (Signal_Processes::Finish, every rank, while the
          processes and the model still exist): destroy the ACRAIC objects,
          whose run reports use collective MPI calls, the same way on every
          rank (collective false: only what this rank holds, without MPI).
        */
        void ReleaseAcraicObjects(bool collective = true);
        void GenerateWeight();
        //! see Underlying_Born.H; nullptr (the default): the event's own process
        using Underlying_Born = YFS::Underlying_Born;
        inline void SetUnderlyingBorn(const Underlying_Born *ub) { p_underlying = ub; }
        inline bool UseACRAIC() const { return m_useacraic; }
    private:
        const Underlying_Born *p_underlying = nullptr;
        void GenerateWeightOnUnderlyingBorn();
    public:
        //! The YFS.* column names this configuration emits, fixed from the
        //! configuration alone (HepMC binds the set from the first event).
        std::set<std::string> m_wnames;

        void CreatMomentumMap();
        void MakeACRAIC();
        Vec4D_Vector GetPhotons();
        inline double GetWeight() const      { return m_ev.m_yfsweight;  }
        inline const ATOOLS::Weights_Map& GetNLOWeightsMap() const { return m_ev.m_nlo_weightsmap; }
        //! fill the event-only columns of the NLO weights map (YFS.WEAK);
        //! the integration leaves them at 1
        void AddEventOnlyWeights();
        inline ATOOLS::Vec4D GetPhotonSum() const      { return m_ev.m_photonSumISR;  }
        // Event momenta are stored in the incoming-pair rest frame; these
        // getters return lab-frame copies for the event blob.
        inline ATOOLS::Vec4D_Vector GetISRPhotons() const {
          Vec4D_Vector k(m_ev.m_ISRPhotons); ToLab(k); return k;
        }
        inline ATOOLS::Vec4D_Vector GetFSRPhotons() const {
          Vec4D_Vector k(m_ev.m_FSRPhotons); ToLab(k); return k;
        }
        inline ATOOLS::Flavour GetFlavour(const int i) const { return m_flavs[i];  }
        inline void SetBorn(double b) { m_born = b; }

        inline yfsmode::code  Mode()   const {return m_mode; }
        //! YFS: Integrate_NLO - whether CalculateBeta() also runs while integrating
        inline bool IntegrateNLO() const { return m_int_nlo != 0; }

        // Undo the rest-frame boost of SetBornMomenta (identity if none applied).
        inline void ToLab(Vec4D &q) const { m_ev.m_cmsboost.BoostBack(q); }
        inline void ToLab(Vec4D_Vector &v) const { for (auto &q : v) ToLab(q); }
        inline Vec4D_Vector GetMomenta() { Vec4D_Vector p(m_ev.m_plab); ToLab(p); return p; }
        inline Vec4D GetMomenta(int i) { Vec4D q(m_ev.m_plab[i]); ToLab(q); return q; }
        inline Vec4D_Vector BornMomenta() { Vec4D_Vector p(m_ev.m_bornMomenta); ToLab(p); return p; }
        //! the event before final-state radiation (after ISR), in the lab:
        //! the momenta CalculateFSR started from
        inline Vec4D_Vector PreFSRMomenta() const { Vec4D_Vector p(m_ev.m_reallab); ToLab(p); return p; }
        // out-particle map for FSR event blobs, boosted back to the lab frame
        inline ATOOLS::ParticleMomMap GetOutParticles() const {
          ATOOLS::ParticleMomMap m(m_ev.m_outparticles);
          for (auto &kv : m) m_ev.m_cmsboost.BoostBack(kv.second);
          return m;
        }

        inline void SetInFlav(Flavour &fl) {m_inflav.push_back(fl);}
        inline Flavour GetInFlav(int i) {return m_inflav[i];}
        // The beam that carries a PDF in electron-ion running, -1 without one.
        // QED is then on the lepton line only.
        void SetHadronBeam(int beam);
        inline int  HadronBeam() const { return m_hadronbeam; }
        inline bool LeptonHadron() const { return m_hadronbeam >= 0; }
        /*!
          MC@NLO with lepton-line QED: hand over the lepton-line Born process
          group, its one-photon real group and the real provider for one
          parton multiplicity (S or H events). Every call to GenerateWeight
          for one phase-space point then gives the same weight, whichever
          MC@NLO piece asks (BVI, its DADS terms, the RS subtraction terms,
          the shower's local K-factor).
        */
        /*!
          MC@NLO S event in electron-ion running: the first emission made the
          hard process e q -> e q g (or e g -> e q qbar) after the photons were
          generated on e q -> e q. The emission keeps the electron and the
          exchange q, so the ISR set carries over as it is; the FSR set's
          photons (their pair-frame directions and energies) are mapped again
          onto the electron and the new hadrons. The weight is unchanged.
          False if the map has no solution.
        */
        bool RemapLeptonHadronRecord(const ATOOLS::Flavour_Vector &fl,
                                     const ATOOLS::Vec4D_Vector &p);
        //! RemapLeptonHadronRecord's fallback: lepton side as generated,
        //! the hadrons rescaled onto what is left
        bool KeepLeptonSide(const ATOOLS::Vec4D_Vector &p,
                            const std::vector<size_t> &hidx,
                            const ATOOLS::Vec4D_Vector &hadrons);
        //! whether a lepton-line provider set for this many legs exists (MEPS@NLO: the H events of one
        //! multiplicity and the S events of the next share it)
        bool HasLeptonHadronProviderSet(size_t nlegs) const;
        void AddLeptonHadronProviderSet(PHASIC::Process_Base *born,
                                        PHASIC::Process_Base *real,
                                        YFS::Real *realprov);
        // the photon of the real corrections: the lepton-line photon in
        // electron-ion running
        inline ATOOLS::Flavour RealPhotonFlavour() const
        { return ATOOLS::Flavour(LeptonHadron() ? kf_ISR_photon : kf_photon); }
        // electron-ion running: p~ in place of the beam electron before the
        // Born, then the photons, weight and real event after it
        bool MakeLeptonHadronISR(ATOOLS::Vec4D_Vector &p, double sphat);
        bool MakeLeptonHadronPhotons(const ATOOLS::Vec4D_Vector &p);
        inline YFS::Photon_Vector       &Photons()       { return m_ev.m_photons; }
        inline const YFS::Photon_Vector &Photons() const { return m_ev.m_photons; }
        inline void SetNLOType(ATOOLS::nlo_type::code nlo_type) {m_nlotype = nlo_type;}
        // Per-process request to drop the Born from the YFS weight (process
        // declared without 'B' in NLO_Part). The card setting No_Born is a
        // global override. YFS_Process re-applies this in MakeActive().
        inline void SetNoBorn(bool nb) {m_no_born = nb || m_no_born_setting;}
        //! Raw observer: the handler keeps ownership.
        inline NLO_Base *NLO() {return p_nlo.get(); }
        //! Accessors for the members reached from outside YFS. Dipoles() is
        //! non-const as YFS_Process configures the resonance map through it.
        inline Define_Dipoles *Dipoles() { return p_dipoles.get(); }
        inline const ATOOLS::Particle_Vector &Particles() const { return m_particles; }
        NLO_Base *EnsureNLO();
        inline void resetparticles() {m_setparticles=false;}

        void SetBeam(BEAM::Beam_Spectra_Handler *beam);
        inline void SetSprime(double sp) { m_sp = sp; }
        //! YFS: NO_PHOTON_REGION point (Phase_Space_Point samples v = 0 itself)
        inline bool NoPhotonPoint() const { return m_nophoton == nophotonregion::point; }
        //! eps = IR_CUTOFF/sqrt(s), the ISR no-photon bound in v
        inline double ISRCutV() const { return m_isrcut; }
        //! gamma of the last ISR dipole (0 before the first event)
        inline double ISRGamma() const { return p_isr ? p_isr->Gamma() : 0.; }
        inline void SetRunMode(const int &rmode) { m_rmode = rmode; }

        double Eikonal(Vec4D k);
        long m_acrv_n = 0, m_acrv_nomatch = 0, m_acrv_nom1 = 0, m_acrv_isr = 0;
        bool CalculateFSR();
        bool CalculateISR();
        bool CalculateFSR(Vec4D_Vector &k);
        void Reset();
        void AddFormFactor();
        /*!
          The W+ and W- momenta of the final state: an on-shell W+ W- pair, or
          the daughters of a four-fermion final state paired by flavour (CKM
          diagonal): W+ -> nu_l l+ or u-type quark + d-type antiquark of the
          same generation, W- the charge conjugates. False if neither exists.
          wp is BVV_WW's p1.
        */
        bool WPairMomenta(const Vec4D_Vector &p, Vec4D &wp, Vec4D &wm) const;
        //! hand ACRAIC its W decay groups (ACRAIC: W_STAGES); false = flat groups
        bool SetACRAICWStageGroups();
        void CalculateCoulomb();
        void CalculateWWForm();
        void YFSDebug(double W);
        void CheckResonance();
    };// end of class YFS_Handler



}// end of namespace YFS

#endif
