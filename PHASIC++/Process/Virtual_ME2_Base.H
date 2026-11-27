#ifndef PHASIC_Process_Virtual_ME2_Base_H
#define PHASIC_Process_Virtual_ME2_Base_H

#include "METOOLS/Loops/Divergence_Array.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Phys/NLO_Types.H"
#include "MODEL/Main/Model_Base.H"
#include <set>

namespace PHASIC {

  struct Process_Info;

  class Virtual_ME2_Base {
  protected:
    std::string m_name;
    const Process_Info& m_pinfo;
    const ATOOLS::Flavour_Vector m_flavs;
    ATOOLS::sbt::subtype m_stype;
    METOOLS::DivArrD m_res;
    double m_born, m_norm;
    double m_mur2, m_accu;
    int m_mode, m_drmode, m_colmode;
    bool m_providespoles, m_fixedIRscale;
    double m_IRscale, m_UVscale;
    MODEL::Coupling_Data* p_aqcd, * p_aqed;
    const std::vector<std::vector<double> > *p_dsij;
    const std::vector<size_t> *p_plist;
    bool m_calcass;
    std::vector<double> m_asscontribs;
    static std::set<kf_code> s_masslessloop;
  public:
    Virtual_ME2_Base(const PHASIC::Process_Info& pi,
                  const ATOOLS::Flavour_Vector& flavs);
    virtual ~Virtual_ME2_Base();

    virtual void SwitchMode(const int mode=0);

    // Allow to pass a born value for virtuals that don't calculate it
    // themselves but need it for the renormalization scale dependence
    virtual void Calc(const ATOOLS::Vec4D_Vector& momenta,
		      const double& born2) { return Calc(momenta); }
    virtual void SetPoleCheck(const int check=0);

    /*!
      For providers that need the orientation of the Born hadronic current
      relative to the beams: x = |n.J|^2/|J|^2, summed over the final-state
      spins, in the rest frame of p1 + p2 with n along the beams. The caller
      sets it before every Calc.
    */
    virtual bool NeedsCurrentAlignment() const { return false; }
    virtual void SetCurrentAlignment(const double x) {}

    virtual void Calc(const ATOOLS::Vec4D_Vector& momenta)=0;
    
    inline const METOOLS::DivArrD& Result() { return m_res; }

    virtual double Eps_Scheme_Factor(const ATOOLS::Vec4D_Vector& mom);
    virtual double ScaleDependenceCoefficient(const int i);
    virtual bool   IsMappableTo(const Process_Info& pi);

    inline double ME_Finite() const { return m_res.GetFinite(); }
    inline double ME_E1() const { return m_res.GetIR(); }
    inline double ME_E2() const { return m_res.GetIR2(); }
    inline double ME_Born() const { return m_born; }
    
    inline bool ProvidesPoles() const { return m_providespoles; }
    inline bool fixedIRscale() const  { return m_fixedIRscale; }
    inline double IRscale() const { return m_IRscale; }
    inline double UVscale() const { return m_UVscale; }

    inline void SetCalcAssContribs(const bool calcass) { m_calcass=calcass; }
    inline size_t ME_AssContribs_Size() const { return m_asscontribs.size(); }
    inline double ME_AssContribs(size_t i) const { return m_asscontribs[i]; }

    inline void SetSubType(const ATOOLS::sbt::subtype& st) { m_stype=st; }
    inline void SetRenScale(const double& mur2) { m_mur2=mur2; }
    inline void SetNorm(const double& norm) { m_norm=norm; }
    void SetCouplings(const MODEL::Coupling_Map& cpls);

    double AlphaQCD() const;
    double AlphaQED() const;

    inline int Mode() const    { return m_mode;    }
    inline int DRMode() const  { return m_drmode;  }
    inline int ColMode() const { return m_colmode; }

    inline void SetDSij(const std::vector<std::vector<double> > *const dsij) { p_dsij=dsij; }
    inline void SetPList(const std::vector<size_t> *const plist) { p_plist=plist; }

    inline std::string Name() { return m_name; }

    /*!
      Helicity-resolved tree and one-loop amplitudes of the last Calc(), for
      providers that can return them (Recola: get_amplitude_r1_rcl after
      compute_process_rcl, no extra evaluation). Used by YFS.

      a0[c], a1[c] belong to the helicity configuration hel[c], one entry per
      external leg in the process order, physical helicity: -1 left-handed,
      +1 right-handed, 0 for a scalar or longitudinal state. Conventions are
      the provider's own; only the ratio a1/a0 per configuration and the
      labels are meant to be used by a caller. The sums reproduce the
      provider's squared results up to the spin-average/symmetry factor:
      sum_c |a0|^2 ~ Born, sum_c 2 Re(a0^* a1) ~ virtual (same factor).
      Returns false if the provider cannot supply them.
    */
    virtual bool HelicityAmplitudes(std::vector<Complex> &a0,
                                    std::vector<Complex> &a1,
                                    std::vector<std::vector<int> > &hel)
    { return false; }


    static void AddMasslessLoopSpecies(const kf_code kf)
    { s_masslessloop.insert(kf); }
    static const std::set<kf_code> &MasslessLoopSpecies()
    { return s_masslessloop; }
    /*!
      True if this provider evaluates the registered species massless; then c
      is the per-leg constant of its 1/eps normalisation, in units of
      alpha/4pi at the |M|^2 level:
        delta_massive = delta_massless + sum_legs Q^2 [L^2 + L + 4 + zeta2 + c],
      L = ln(mu_IR^2/m^2) (1811.06461).
      False: the provider keeps the masses, the caller must not massify.
    */
    virtual bool MasslessLegConstant(double &c) const { return false; }
    /*!
      True if this provider itself evaluates f in the small-mass limit (the
      mass kept in the collinear logarithms only, Recola's light fermions),
      which at one loop is what massification rebuilds: the caller then
      leaves f massive at the provider and adds no Z factor.
    */
    virtual bool SmallMassLimit(const ATOOLS::Flavour &f) const { return false; }

    static Virtual_ME2_Base* GetME2(const PHASIC::Process_Info& pi);
    static Virtual_ME2_Base* GetME2(const std::string& tag,
                                    const PHASIC::Process_Info& pi);
  };

  class Trivial_Virtual : public Virtual_ME2_Base {
  public:
    Trivial_Virtual(const PHASIC::Process_Info& pi,
                 const ATOOLS::Flavour_Vector& flavs) :
      Virtual_ME2_Base(pi, flavs) {}

    inline void Calc(const ATOOLS::Vec4D_Vector& momenta) {}
  };
}

#define DECLARE_VIRTUALME2_GETTER(NAME,TAG)			            \
  DECLARE_GETTER(NAME,TAG,PHASIC::Virtual_ME2_Base,PHASIC::Process_Info);   \
  void ATOOLS::Getter<PHASIC::Virtual_ME2_Base,PHASIC::Process_Info,NAME>:: \
  PrintInfo(std::ostream &str,const size_t width) const		            \
  {                                                                         \
    str<<#TAG;                                                              \
  }

#endif
