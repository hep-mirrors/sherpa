#ifndef PHASIC_Process_YFS_Process_H
#define PHASIC_Process_YFS_Process_H



#include "PHASIC++/Process/Process_Base.H"
#include "SHERPA/PerturbativePhysics/Matrix_Element_Handler.H"
#include "ATOOLS/Phys/Variations.H"
#include "YFS/Main/YFS_Handler.H"
#include <memory>
namespace ATOOLS {
  class Hard_Process_Variation_Generator_Base;
}


namespace MODEL {
  class Single_Vertex;
  typedef std::vector<Single_Vertex *> Vertex_List;
}

namespace YFS {
  class Virtual;
  class Real;
  class RealVirtual;
  class RealReal;
  class VirtualVirtual;
}


namespace PHASIC {

  class ME_Generators;

  class YFS_Process : public Process_Base {
  private:

    //! Reference to the matrix element generators
    ME_Generators &m_gens;


    //! Book-keeping variables for last RS, B, VI contributions
    double m_lastrs, m_lastb, m_lastvi;
    //! Switches for the behaviour of this class
    int    m_fomode, m_hpsmode, m_kfacmode;
    //! Book-keeping to track whether event was S or H
    bool   m_wassevent;
    //! Separate scale for RS events
    std::string m_rsscale;
    
    //! Map of integrated dipoles
    ATOOLS::StringIDipSet_Map m_iinfo;
    //! Map of differential dipoles
    ATOOLS::StringDDipSet_Map m_dinfo;

    //! Cluster amplitude for interface with YFS
    ATOOLS::Cluster_Amplitude *p_ampl, *p_rampl;
      //! Generate cluster sequence info (containing the ISR+beam weight)
    ATOOLS::Cluster_Sequence_Info ClusterSequenceInfo(
        const ATOOLS::ClusterAmplitude_Vector &,
        const double &Q2,
        const double &muf2fac=1.0,
        const double &mur2fac=1.0,
        const double &showermuf2fac=1.0,
        MODEL::Running_AlphaS * as=NULL,
        const ATOOLS::Cluster_Sequence_Info * const nominalcsi=NULL);
 
    public:
    YFS::YFS_Handler  *p_yfs;
    YFS_Process(ME_Generators &gens,NLOTypeStringProcessMap_Map *pmap);
    void Init(const Process_Info &pi,
              BEAM::Beam_Spectra_Handler *const beam,
              PDF::ISR_Handler *const isr,
              YFS::YFS_Handler *const yfs, const int mode=0) override;

    ~YFS_Process();
    void RegisterDefaults();
    Process_Base     *p_bornproc, *p_realproc, *p_virtproc, *p_realvirtproc, *p_realrealproc, *p_vv;

    //! ME providers for the YFS NLO/NNLO corrections of THIS process.
    //! Owned here, one set per process: a single YFS_Handler (and hence a
    //! single NLO_Base) is shared by every process in the run card, so these
    //! cannot live there. MakeActive() points the shared handler at them.
    YFS::Virtual        *p_yfsvirt;
    YFS::Real           *p_yfsreal;
    YFS::RealVirtual    *p_yfsrealvirt;
    YFS::RealReal       *p_yfsrealreal;
    //! Fixed-order real corrections and their processes above the double real,
    //! indexed by photon multiplicity ([0..2] unused - 1 and 2 are p_yfsreal
    //! and p_yfsrealreal). Populated up to YFS: NLO_MAX_PHOTONS.
    std::vector<YFS::Real_Correction*> m_yfsrealn;
    std::vector<Process_Base*>         m_realnprocs;
    //! one-loop providers with n >= 2 photons (ACRAIC: LOOP_BETA_MAX)
    std::vector<YFS::RealVirtual*>      m_yfsrealvirtn;
    std::vector<Process_Base*>         m_realvirtnprocs;
    YFS::VirtualVirtual *p_yfsvv;

    //! Make this process the one the shared YFS handler is configured for.
    //! Call before anything reads YFS state for this process.
    //! Set when this process was declared without 'B' in NLO_Part: the Born
    //! process is still built (the phase space is generated from it) but its
    //! contribution is dropped from the YFS weight, so that an extra explicit
    //! n-photon process does not double count the real correction of the
    //! Born-level process.
    bool m_noborn = false;
    //! this process's YFS NLO type (born, real, loop, ...), set on the shared
    //! handler whenever the process becomes active: the handler holds one
    ATOOLS::nlo_type::code m_yfsnlotype = ATOOLS::nlo_type::born;

    void MakeActive();
    //! The provider half of MakeActive: NLO providers and ACRAIC's processes
    void ActivateProviders();
    //! |M|^2 of this process's Born at p, as the YFS handler's SetBorn takes it
    double BornXS(const ATOOLS::Vec4D_Vector &p, const ATOOLS::Flavour_Vector &fl);
    Process_Base *BornChannel(Process_Base *proc, const ATOOLS::Flavour_Vector &fl);

    //! YFS_Handler::Underlying_Born: a process with QCD partons beyond its
    //! quark pair takes its QED weight from the 2 -> 2 process of that pair,
    //! which must be in the run (with multi-jet merging it is the lowest
    //! multiplicity). Empty flavours: the process is its own Born.
    ATOOLS::Flavour_Vector m_underlyingflavs;
    std::unique_ptr<YFS::YFS_Handler::Underlying_Born> m_underlying;
    const YFS::YFS_Handler::Underlying_Born *UnderlyingBorn();

    Process_Base* Selected();
    /*!
     * @return Returns true
     *
     * This method initialises m_iinfo and m_dinfo
     */
    bool InitSubtermInfo();
    void FindResonances();
    void FindProcessPossibleResonances(const Flavour_Vector& fv, MODEL::Vertex_List& vlist);
    void InitPSHandler(const double &maxerror,
               const std::string eobs,
               const std::string efunc) override;
    void OneRealEvent();
    //! Pick a partonic channel of the Born group for the shower interface
    void SelectBornChannel(ATOOLS::Weight_Info *winfo, const int wmode);
    //! the selected channel's share of the group weight (see YFS_Process.C)
    double ChannelShare(Process_Base *group, Process_Base *channel, const double selprob) const;
    inline Process_Base* GetBornProcess() {return p_bornproc;}
    inline Process_Base* GetRealProcess() {return p_realproc;}
    inline Process_Base* GetVirtProcess() {return p_virtproc;}
    /*!
     * @return Returns true
     *
     * Inherited from Process_Base, returns whether this process has subprocesses
     */
    bool IsGroup() const override;
    /*!
     * @return Returns 2
     *
     * Inherited from Process_Base, returns the number of subprocesses
     */
    size_t Size() const override;
    /*!
     * @param i size_t Index
     * @return Returns true
     *
     * Inherited from Process_Base, returns p_bviproc (i=0) or p_rsproc (i=1)
     */
    Process_Base *operator[](const size_t &i) override;

    /*!
     * @param wmode int Passed on to methods called
     * @param mode int Passed on to methods called
     * @return Returns weight information object
     *
     * Inherited from Process_Base, generates one event
     */
    ATOOLS::Weight_Info *OneEvent(const int wmode, ATOOLS::Variations_Mode varmode, const int mode=0) override;

    /*!
     * @param p Vec4D_Vector Four momenta
     * @return Returns weight of given momentum configuration
     *
     * Inherited from Process_Base, calculates the weight of given configuration
     // */
    ATOOLS::Weights_Map Differential(const ATOOLS::Vec4D_Vector&,
                                     ATOOLS::Variations_Mode) override;
    
    double m_lastxs, m_lastbxs, m_dsweight, m_lastflux, m_lastyfs;

    /*!
     * @param resultpath string Path where to store the results
     * @param create bool Whether to create the results file or not
     * @return Returns weight information object
     *
     * Inherited from Process_Base, asks subprocesses to integrate themselves
     */
    bool CalculateTotalXSec(const std::string &resultpath,
                            const bool create=false) override;
    /*!
     * @param lookup bool Whether results can be looked up
     *
     * Inherited from Process_Base, set whether mapped processes lookup their
     * result or calculate anew, sets it for all subprocesses
     */
    void SetLookUp(const bool lookup) override;
    /*!
     * Inherited from Process_Base, calls InitScale for all subprocesses
     */
    bool InitScale() override;
    /*!
     * @param scale Scale_Setter_Arguments Scale setter arguments
     *
     * Inherited from Process_Base, calls SetScale for all subprocesses
     */
    void SetScale(const Scale_Setter_Arguments &scale) override;
    /*!
     * @param args KFactor_Setter_Arguments KFactor setter arguments
     *
     * Inherited from Process_Base, calls SetKFactor for all subprocesses
     */
    void SetKFactor(const KFactor_Setter_Arguments &args) override;
    /*!
     * @param s vector<double> Fixed scales
     *
     * Inherited from Process_Base, calls SetFixedScale for all subprocesses
     */
    void SetFixedScale(const std::vector<double> &s) override;
    /*!
     * @param key Selector_Key Selector key
     *
     * Inherited from Process_Base, calls SetSelector for all subprocesses
     */
    void SetSelector(const Selector_Key &key) override;
    /*!
     * @param ps Shower_Base Parton shower
     *
     * Inherited from Process_Base, calls SetShower for all subprocesses
     */
    void SetShower(PDF::Shower_Base *const ps) override;
    void SetNLOMC(PDF::NLOMC_Base *const mc) override;
    void InitializeTheReweighting(ATOOLS::Variations_Mode mode) override;
    std::vector<ATOOLS::Hard_Process_Variation_Generator_Base*>
      m_hard_process_variation_generators;
    // double Partonic(const ATOOLS::Vec4D_Vector &p, int);
    /*!
     * @param ampl Cluster_Amplitude Cluster amplitude
     * @return Local KFactor
     *
     * This method calculates the local Kfactor for MENLOPS for given config
     */
    double LocalKFactor(const ATOOLS::Cluster_Amplitude &ampl);
    Process_Base* InitProcess(const Process_Info &pi,ATOOLS::nlo_type::code nlotype,const bool real);
    /*!

     * @param sub NLO_subevt NLO subevent for which the cluster amplitude
     *                       should be constructed
     * @return Pointer to cluster amplitude constructed
     *
     * This method constructs a cluster amplitude for the given NLO subevent
     */
    ATOOLS::Cluster_Amplitude *CreateAmplitude
    (const ATOOLS::NLO_subevt *sub) const;
    /*!
     * @return Cluster amplitude p_ampl
     *
     * This method return p_ampl
     */
    ATOOLS::Cluster_Amplitude *GetAmplitude();
    };
}

#endif