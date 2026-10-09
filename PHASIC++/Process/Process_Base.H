#ifndef PHASIC_Process_Process_Base_H
#define PHASIC_Process_Process_Base_H

#include "PHASIC++/Process/Process_Info.H"
#include "PHASIC++/Selectors/Selector.H"
#include "PHASIC++/Selectors/Cut_Data.H"
#include "PHASIC++/Scales/Scale_Setter_Base.H"
#include "PHASIC++/Scales/KFactor_Setter_Base.H"
#include "ATOOLS/Phys/NLO_Subevt.H"
#include "ATOOLS/Phys/Weight_Info.H"
#include "ATOOLS/Org/CXXFLAGS.H"

namespace ATOOLS { 
  class Cluster_Leg;
  class Cluster_Amplitude; 
  class Histogram;
  struct Decay_Info;
  typedef std::vector<Decay_Info* > DecayInfo_Vector;
  struct Weight_Info;
}

namespace BEAM { class Beam_Spectra_Handler; }

namespace PDF { 
  class ISR_Handler;
  class Shower_Base;
  class NLOMC_Base;
}

namespace METOOLS { class Spin_Amplitudes; }

namespace YFS { class YFS_Handler; }

namespace PHASIC {

  typedef std::map<int,int> FMMap;

  class Process_Integrator;
  class Phase_Space_Handler;
  class Phase_Space_Integrator;
  class Combined_Selector;
  class ME_Generator_Base;

  class Process_Base;
  class BBar_Multi_Channel;
  class Event_Reader;

  typedef std::vector<PHASIC::Process_Base*> Process_Vector;

  typedef std::map<std::string,Process_Base*> StringProcess_Map;

  typedef std::map<ATOOLS::nlo_type::code,StringProcess_Map*>
  NLOTypeStringProcessMap_Map;

  struct Color_Matrix {
    std::vector<std::vector<int> > m_perms;
    std::vector<std::vector<double> > m_colfacs;
  };// end of struct Color_Matrix

  class Process_Base {
  protected:

    Process_Base       *p_parent, *p_selected, *p_mapproc, *p_sproc, *p_caller;
    Process_Integrator *p_int;
    Combined_Selector  *p_selector;
    Cut_Data           *p_cuts;
    ME_Generator_Base  *p_gen;

    PDF::Shower_Base   *p_shower;
    PDF::NLOMC_Base    *p_nlomc;

    BBar_Multi_Channel *p_mc;

    Scale_Setter_Base   *p_scale;
    KFactor_Setter_Base *p_kfactor;

    size_t      m_nin, m_nout, m_mcmode, m_cmode;
    std::string m_name, m_resname;

    std::vector<double> m_maxcpl, m_mincpl;

    ATOOLS::Flavour_Vector m_flavs;
    Process_Info           m_pinfo;
    ATOOLS::DecayInfo_Vector m_decins;

    ATOOLS::ME_Weight_Info m_mewgtinfo;

    ATOOLS::Weights_Map m_last, m_lastb;
    double m_lastxs;
    double m_symfac, m_issymfac;
    bool   m_lookup, m_use_biweight;

    bool   m_hasinternalscale;
    double m_internalscale;
    MODEL::Coupling_Map m_cpls;

    NLOTypeStringProcessMap_Map *p_apmap;

    ATOOLS::NLO_subevt *p_sub;

    Color_Matrix m_cols;
    Event_Reader *p_read;
    // True iff this process allocated p_read (in SetupEventReader) and
    // is therefore responsible for finalising and deleting it. Borrowed
    // pointers attached via SetEventReader() leave this false, so the
    // recursive FinalizeEventReader walk deletes each reader exactly
    // once at the canonical owner.
    bool m_owns_reader;

    static int s_usefmm;

    static void SortFlavours(Subprocess_Info &info,FMMap *const fmm=0);
    static void SortFlavours(std::vector<ATOOLS::Cluster_Leg*> &legs,
			     FMMap *const fmm=0);

  public:

    Process_Base();
    virtual ~Process_Base();

    // member functions
    Process_Base *Parent();
    Process_Base *Selected();
    size_t SelectedIndex();

    bool SetSelected(Process_Base *const proc);
    size_t SynchronizeSelectedIndex(Process_Base &);

    double LastPlus();
    double LastMinus();

    void SetSProc(Process_Base *sproc);
    void SetBBarMC(BBar_Multi_Channel *mc);

    int NaiveMapping(Process_Base *proc) const;

    void PrintStatistics(std::ostream &);

    std::string ShellName(std::string name="") const;

    Color_Matrix ColorMatrix(const ATOOLS::Flavour_Vector &fls) const;

    bool SetupEventReader(const std::string &fnames);
    // Idempotent shutdown for the attached event reader. Default impl
    // calls Finalize() and deletes the reader iff this process owns it
    // (see m_owns_reader); composite processes override to recurse into
    // their children first so that any borrowed p_read copies are
    // cleared before the owner deletes.
    virtual void FinalizeEventReader();
    bool IsZeroEvent();

    virtual void ConstructColorMatrix();
    virtual void FillProcessMap(NLOTypeStringProcessMap_Map *apmap);

    virtual void SetScale(const Scale_Setter_Arguments &args) = 0;
    virtual void SetKFactor(const KFactor_Setter_Arguments &args) = 0;
    virtual void InitializeTheReweighting(ATOOLS::Variations_Mode) = 0;

    virtual void SetFixedScale(const std::vector<double> &s);
    virtual void SetSelectorOn(const bool on);
    virtual void SetUseBIWeight(bool on);

    virtual size_t SetMCMode(const size_t mcmode);
    virtual size_t SetClusterMode(const size_t mcmode);

    virtual size_t Size() const = 0;
    virtual Process_Base *operator[](const size_t &i) = 0;

    virtual ATOOLS::Weight_Info *OneEvent(
        const int wmode,
        ATOOLS::Variations_Mode varmode=ATOOLS::Variations_Mode::all,
        const int mode=0) = 0;
    virtual void ResetEvent();

    /*!
     * Calculate the nominal differential
     *
     * Use the Variations_Mode argument to steer if only the nominal, or the
     * nominal plus all on-the-fly variations are calculated and returned.
     *
     * The nominal differential can be retrieved using Last, the Born part of
     * it via LastB, and the full event weights (i.e. the return value) via
     * EventWeights.  The ME weight information can be retrieved using
     * GetMEwgtinfo.
     *
     * Subclasses implementing this virtual function must make sure to set
     * update the corresponding member variables.
     */
    virtual ATOOLS::Weights_Map Differential(const ATOOLS::Vec4D_Vector&,
                                             ATOOLS::Variations_Mode) = 0;

    virtual ATOOLS::Weights_Map Differential(const ATOOLS::Cluster_Amplitude&,
                                             ATOOLS::Variations_Mode varmode=ATOOLS::Variations_Mode::nominal_only,
                                             int mode=0);

    virtual bool GeneratePoint();
    virtual void AddPoint(const double &value);
    virtual bool ReadIn(const std::string &pid);
    virtual void WriteOut(const std::string &pid);
    virtual void EndOptimize();
    virtual void MPICollect(std::vector<double> &sv,size_t &i);
    virtual void MPIReturn(std::vector<double> &sv,size_t &i);
    virtual void MPISync(const int mode=0);

    virtual bool IsGroup() const;

    virtual bool CalculateTotalXSec(const std::string &resultpath,
				    const bool create=false) = 0;
    virtual void SetLookUp(const bool lookup) = 0;

    virtual int  PerformTests();
    virtual bool InitScale();
    virtual void Init(const Process_Info &pi,
		      BEAM::Beam_Spectra_Handler *const beamhandler,
		      PDF::ISR_Handler *const isrhandler,
		      YFS::YFS_Handler *const yfshandler,const int mode=0);

    virtual bool FillIntegrator(Phase_Space_Handler *const psh);
    virtual bool InitIntegrator(Phase_Space_Handler *const psh);
    virtual void UpdateIntegrator(Phase_Space_Handler *const psh);
    virtual bool FillResonances(ATOOLS::Flavour_Vector & flavs) { return false; }

    virtual void SetGenerator(ME_Generator_Base *const gen);
    virtual void SetShower(PDF::Shower_Base *const ps);
    virtual void SetNLOMC(PDF::NLOMC_Base *const mc);
    const ATOOLS::Weights_Map& WeightsMap() const { return m_last; }
    virtual void SetSelector(const Selector_Key &key);
    virtual void SetCaller(Process_Base *const proc);

    virtual void InitCuts(Cut_Data *const cuts);
    virtual void BuildCuts(Cut_Data *const cuts);

    virtual bool Trigger(const ATOOLS::Vec4D_Vector &p);

    virtual ATOOLS::NLO_subevtlist *GetSubevtList();
    virtual ATOOLS::NLO_subevtlist *GetRSSubevtList();

    virtual void SetRBMap(ATOOLS::Cluster_Amplitude *ampl);
    virtual void InitPSHandler(const double &maxerror,
			       const std::string eobs,
			       const std::string efunc);

    virtual void FillOnshellConditions();
    virtual bool FillFinalState(const ATOOLS::Vec4D_Vector &p);

    virtual std::vector<std::vector<int> > *Colours() const;

    static void SortFlavours(ATOOLS::Cluster_Amplitude *const ampl,
			     const int mode=1);
    static void SortFlavours(Process_Info &pi,const int mode=1);

    static std::string BaseName(const std::string &name,
				const std::string &addname=std::string(""));

    static std::string GenerateName(const ATOOLS::Cluster_Amplitude *ampl);
    static std::string GenerateName(const ATOOLS::NLO_subevt *sub,
				    const size_t &nin);

    static std::string GenerateName(const Subprocess_Info &info);
    static std::string GenerateName(const Subprocess_Info &ii,
				    const Subprocess_Info &fi);

    // inline functions
    inline void SetParent(Process_Base *const proc) { p_parent=proc; }

    inline size_t NIn()                             const { return m_nin;  }
    inline size_t NOut()                            const { return m_nout; }
    inline const ATOOLS::Flavour_Vector &Flavours() const { return m_flavs; }
    inline void SetFlavours(const ATOOLS::Flavour_Vector& flavs) { m_flavs = flavs; }

    inline const std::string &Name() const        { return m_name;    }
    inline const std::string &ResultsName() const { return m_resname; }

    inline void SetMaxOrders(const std::vector<double> &o) { m_maxcpl=o; }
    inline void SetMinOrders(const std::vector<double> &o) { m_mincpl=o; }

    inline void SetMaxOrder(const size_t &id,const double o)
    { if (m_maxcpl.size()<=id) m_maxcpl.resize(id+1,0); m_maxcpl[id]=o; }
    inline void SetMinOrder(const size_t &id,const double o)
    { if (m_mincpl.size()<=id) m_mincpl.resize(id+1,0); m_mincpl[id]=o; }

    inline const std::vector<double> &MaxOrders() const { return m_maxcpl; }
    inline const std::vector<double> &MinOrders() const { return m_mincpl; }

    inline double MaxOrder(const size_t &id) const { return m_maxcpl[id]; }
    inline double MinOrder(const size_t &id) const { return m_mincpl[id]; }

    PDF::Shower_Base *Shower() const { return p_shower; }
    PDF::NLOMC_Base  *NLOMC() const  { return p_nlomc;  }

    inline Process_Info       &Info()       { return m_pinfo; }
    inline const Process_Info &Info() const { return m_pinfo; }

    inline ATOOLS::DecayInfo_Vector       &DecayInfos()       {return m_decins;}
    inline const ATOOLS::DecayInfo_Vector &DecayInfos() const {return m_decins;}

    inline ATOOLS::ME_Weight_Info *GetMEwgtinfo() { return &m_mewgtinfo; }
    inline void SetMEwgtinfo(const ATOOLS::ME_Weight_Info i) { m_mewgtinfo=i; }

    inline Process_Integrator *Integrator() const { return p_int; }

    // true if at least one beam is a resolved photon (photon bunch with a PDF)
    bool HasResolvedPhotonBeam() const;

    inline virtual const bool   HasInternalScale() const { return m_hasinternalscale; }
    inline virtual const double InternalScale()    const { return m_internalscale; }

    /*!
      \param propscale > 0 moves the pole of every internal propagator to this
             value, leaving the spinors at p. That combination is not an
             S-matrix element at any momentum configuration - it is what the
             ACRAIC partition sum asks for, and the recursion can supply it
             because it carries the propagator as a separate factor.
    */
    /*!
      Move the pole of every internal propagator to s, or back to each
      current's own p^2 with s <= 0. Only the pole moves; the numerator keeps
      the true momenta. No-op unless the generator carries the propagator as a
      separable factor, which the Berends-Giele recursion does.
    */
    /*
      Evaluate with an imposed propagator scale and leave NOTHING set on the
      process afterwards.

      This replaces a public SetPropagatorScale mutator that callers had to
      pair with a restore by hand. That pattern cost a real bug: an incomplete
      restore left a decay line's pole frozen at the last imposed value for
      every later evaluation on the process, which silently turned a
      downstream Born+real cross section negative. The scale is not state the
      caller should be able to leave behind, so it is an argument, and the
      generator that honours it owns the restore.

      The default ignores the scales, which is right for every generator that
      cannot separate the propagator pole from the rest of the amplitude.
    */
    virtual ATOOLS::Weights_Map DifferentialWithPropScale
    (const ATOOLS::Cluster_Amplitude &ampl,
     ATOOLS::Variations_Mode varmode, int mode,
     const double propscale, const double decscale = -1.0,
     const size_t deccid = 0)
    { return Differential(ampl, varmode, mode); }

    virtual bool BornSpinAmplitudes
    (const ATOOLS::Vec4D_Vector &p,
     std::vector<METOOLS::Spin_Amplitudes> &amps,
     double *me2 = NULL, const double propscale = -1.0,
     const double decscale = -1.0, const size_t deccid = 0) { return false; }

    /*!
      The vector-shift form of the two above: initial-side s-channel lines get
      dini added to their momentum, final-side ones dfin (ffmask names the
      final fermion pair), before the pole is evaluated. External momenta
      and spinors are left exactly as given. See COMIX::Amplitude::SetPropShift.
    */
    virtual ATOOLS::Weights_Map DifferentialWithPropShift
    (const ATOOLS::Cluster_Amplitude &ampl,
     ATOOLS::Variations_Mode varmode, int mode,
     const ATOOLS::Vec4D &dini, const ATOOLS::Vec4D &dfin,
     const size_t ffmask)
    { return Differential(ampl, varmode, mode); }
    virtual bool BornSpinAmplitudesShifted
    (const ATOOLS::Vec4D_Vector &p,
     std::vector<METOOLS::Spin_Amplitudes> &amps, double *me2,
     const ATOOLS::Vec4D &dini, const ATOOLS::Vec4D &dfin,
     const size_t ffmask) { return false; }
    //! The general form: one (leg mask, photon sum) per radiating stage.
    typedef std::vector<std::pair<size_t, ATOOLS::Vec4D> > Prop_Shifts;
    /*!
      An entry whose mask carries this bit is a LINE shift, not a stage: it
      applies to the internal currents whose charged-leg content is exactly
      the mask or its complement (the t-channel line of Bhabha, {1,3} or
      {0,2}), which then take this shift INSTEAD of the stage rule. See
      COMIX::Amplitude::SetPropShifts.
    */
    static const size_t s_propshiftline = ((size_t)1) << (8*sizeof(size_t) - 1);
    /*
      A LEG entry: mask = one external leg plus this flag, vector = the
      difference between that leg's reduced and physical momentum in
      Comix's all-outgoing sign convention. COMIX::Amplitude::SetPropShifts
      sums them over the legs of every space-like exchange line.
    */
    static const size_t s_propshiftleg  = ((size_t)1) << (8*sizeof(size_t) - 2);
    /*
      A RESONANCE entry (ACRAIC: RESONANCE_EXPONENTIATION): mask = the legs of
      one radiating stage plus this flag. It moves no pole. Every internal
      current with a width whose final-side legs, photons aside, are exactly
      the stage's legs multiplies its propagator by exp(a L), or by the
      linear 1 + a L, with L = ln((M~^2 - q^2)/M~^2), M~^2 = M^2 - i M Gamma
      and q^2 the (shifted) momentum its pole sits at. The vector carries no
      momentum: its energy component is a, its x component 1 for the linear
      form and 0 for the exponential. Build and read entries only through
      ResonanceEntry(), ResonanceCoefficient() and ResonanceLinear().
    */
    static const size_t s_propshiftresonance = ((size_t)1) << (8*sizeof(size_t) - 3);
    static inline std::pair<size_t, ATOOLS::Vec4D>
    ResonanceEntry(const size_t stagelegs, const double a,
                   const bool linear = false)
    { return std::make_pair(stagelegs | s_propshiftresonance,
                            ATOOLS::Vec4D(a, linear ? 1. : 0., 0., 0.)); }
    static inline double
    ResonanceCoefficient(const std::pair<size_t, ATOOLS::Vec4D> &entry)
    { return entry.second[0]; }
    static inline bool
    ResonanceLinear(const std::pair<size_t, ATOOLS::Vec4D> &entry)
    { return entry.second[1] != 0.; }
    /*
      A VETO entry (YFS: IFI false): mask = a set of legs plus this flag. It
      moves no pole. Every internal current whose leg content is exactly the
      mask, or exactly its complement, gets a zero propagator, so every
      diagram through that line drops out of the amplitude. With the mask
      the final fermion pair (with or without the photon), this keeps only
      the initial-state (or only the final-state) emission of e+e- -> f fbar
      gamma, each gauge invariant for a neutral s-channel. The vector is
      unused. Build entries only through VetoEntry().
    */
    static const size_t s_propshiftveto = ((size_t)1) << (8*sizeof(size_t) - 4);
    static inline std::pair<size_t, ATOOLS::Vec4D>
    VetoEntry(const size_t legs)
    { return std::make_pair(legs | s_propshiftveto, ATOOLS::Vec4D()); }
    virtual ATOOLS::Weights_Map DifferentialWithPropShifts
    (const ATOOLS::Cluster_Amplitude &ampl,
     ATOOLS::Variations_Mode varmode, int mode, const Prop_Shifts &shifts)
    { return Differential(ampl, varmode, mode); }
    virtual bool BornSpinAmplitudesShifts
    (const ATOOLS::Vec4D_Vector &p,
     std::vector<METOOLS::Spin_Amplitudes> &amps, double *me2,
     const Prop_Shifts &shifts) { return false; }

    virtual void FillAmplitudes(std::vector<METOOLS::Spin_Amplitudes>& amps,
                                std::vector<std::vector<Complex> >& cols);

    inline double Last() const { return m_last.Nominal(); }
    inline double LastB() const { return m_lastb.Nominal(); }
    inline double LastXS() const { return m_lastxs; }

    inline void SetLastXS(const double &lastxs) { m_lastxs=lastxs; }

    inline bool LookUp() const { return m_lookup; }

    inline double SymFac() const { return m_symfac; }
    inline double ISSymFac() const { return m_issymfac; }

    inline Scale_Setter_Base *ScaleSetter(const int map=0) const
    { return map?(p_mapproc?p_mapproc->p_scale:p_scale):p_scale; }
    inline KFactor_Setter_Base *KFactorSetter(const int map=0) const
    { return map?(p_mapproc?p_mapproc->p_kfactor:p_kfactor):p_kfactor; }

    inline bool IsMapped() const { return p_mapproc; }

    inline size_t MCMode() const      { return m_mcmode; }
    inline size_t ClusterMode() const { return m_cmode;  }

    inline ME_Generator_Base *Generator() const { return p_gen; }

    inline Process_Base *MapProc() const  { return p_mapproc; }
    inline Process_Base *Caller() const   { return p_caller;  }

    inline Cut_Data          * Cuts() const { return p_cuts; }
    inline Combined_Selector * Selector() const 
    { return p_mapproc?p_mapproc->p_selector:p_selector; }
    inline virtual const double SPrimeMin() const { return -1.; }
    inline virtual const double SPrimeMax() const { return -1.; }
    template <class PType> inline PType *Get() 
    { return dynamic_cast<PType*>(this); }
    template <class PType> inline const PType *Get() const 
    { return dynamic_cast<PType*>(this); }

    inline NLOTypeStringProcessMap_Map *AllProcs() { return p_apmap; }

    inline BBar_Multi_Channel *BBarMC() const { return p_mc; }

    inline const Color_Matrix &ColorMatrix(const int map=0) const
    { return map?(p_mapproc?p_mapproc->m_cols:m_cols):m_cols; }

    inline void SetEventReader(Event_Reader *const read) { p_read=read; }

    inline Event_Reader *EventReader() const { return p_read; }

    inline ATOOLS::NLO_subevt *SubEvt() const { return p_sub; }

    inline void SetSubEvt(ATOOLS::NLO_subevt *sub) { p_sub=sub; }

  };// end of class Process_Base

  class Order_Flavour {
    FMMap* p_fmm;
    int Order_SVFT(const ATOOLS::Flavour &a,const ATOOLS::Flavour &b) 
    {
      if (a.IsScalar() && !b.IsScalar()) return 1;
      if (a.IsVector() && !b.IsScalar() && 
	  !b.IsVector()) return 1;
      if (a.IsFermion() && !b.IsFermion() && 
	  !b.IsScalar() && !b.IsVector()) return 1;
      return 0;
    }
    int Order_Multi(const ATOOLS::Flavour &a,const ATOOLS::Flavour &b)
    {
      if ((*p_fmm)[int(a.Kfcode())]==0 || 
	  (*p_fmm)[int(b.Kfcode())]==0) return 0;
      if ((*p_fmm)[int(a.Kfcode())]>
	  (*p_fmm)[int(b.Kfcode())]) return 1;
      return 0;
    }
    int Order_Photons(const ATOOLS::Flavour &a,const ATOOLS::Flavour &b)
    {
      if (a.Strong() && a.Mass() && b.IsPhoton()) return 1;
      return 0;
    }

  public:
    int operator()(const ATOOLS::Flavour &a,const ATOOLS::Flavour &b)
    {
      if (a.Priority()>b.Priority()) return 1;
      if (a.Priority()<b.Priority()) return 0;
      if (Order_Photons(a,b)) return 1;
      if (Order_Photons(b,a)) return 0;
      if (!a.Strong()&&b.Strong()) return 1;
      if (a.Strong()&&!b.Strong()) return 0;
      if (a.Mass()>b.Mass()) return 1;
      if (a.Mass()<b.Mass()) return 0;
      if (p_fmm) {
	if (Order_Multi(a,b)) return 1;
	if (Order_Multi(b,a)) return 0;
      }
      if (Order_SVFT(a,b)) return 1;
      if (Order_SVFT(b,a)) return 0;
      if (!a.IsAnti()&&b.IsAnti()) return 1;
      if (a.IsAnti()&&!b.IsAnti()) return 0;
      return a.Kfcode()<b.Kfcode();
    }
    Order_Flavour(FMMap* fmm): p_fmm(fmm) {}
    int operator()(const Subprocess_Info &a,const Subprocess_Info &b)
    { return (*this)(a.m_fl,b.m_fl); }
    int operator()(const ATOOLS::Cluster_Leg *a,
		   const ATOOLS::Cluster_Leg *b)
    { return (*this)(a->Flav(),b->Flav()); }
  };// end of class Order_Flavour

}// end of namespace ATOOLS

#endif
