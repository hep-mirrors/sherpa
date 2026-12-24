#ifndef CSSHOWER_Showers_Shower_H
#define CSSHOWER_Showers_Shower_H

#include "PDF/Main/ISR_Handler.H"
#include "REMNANTS/Main/Remnant_Handler.H"
#include "ATOOLS/Org/STL_Tools.H"
#include "ATOOLS/Phys/Weights.H"
#include "CSSHOWER++/Showers/Sudakov.H"
#include "CSSHOWER++/Tools/Singlet.H"
#include "CSSHOWER++/Showers/Kinematics_Base.H"

namespace ATOOLS {
  class Cluster_Leg;
}

namespace CSSHOWER {

  class Shower_Enhancement;

  class Shower {
  private:
    Kinematics_FF      m_kinFF;
    Kinematics_FI      m_kinFI;
    Kinematics_IF      m_kinIF;
    Kinematics_II      m_kinII;
    ATOOLS::Flavour    m_flavA, m_flavB, m_flavC;
    Singlet      *     p_actual;
    Sudakov            m_sudakov;
    PDF::ISR_Handler          * p_isr;
    REMNANTS::Remnant_Handler * p_remnants;
    Parton           * m_last[4];
    int                m_kscheme, m_maxpart, m_recdec, m_scvmode;
    bool               m_fusing;

    ATOOLS::Cluster_Leg *p_old[2];

    std::map<std::string,double,ATOOLS::String_Sort> m_efac;
    double m_qcdefac, m_qedefac;

    std::map<std::string,std::shared_ptr<Shower_Enhancement>,ATOOLS::String_Sort> m_efunction;

    ATOOLS::Weights_Map m_weightsmap;

    bool m_reweight;
    double m_maxreweightfactor;
    double m_overint_cut;

    double m_lastcpl;

    void   ResetScales(const double &kt2);
    void   SetSplitInfo(const ATOOLS::Vec4D &psplit,
			const ATOOLS::Vec4D &pspect,
			Parton *const split,Parton *const newb,
			Parton *const newc,const int mode);
    double GetXBj(Parton *const p) const;
    int    SetXBj(Parton *const p) const;
    Parton *SelectSplitting(double &);
    bool   EvolveSinglet(Singlet *,const size_t &,size_t &,bool);
    bool   PerformSplitting();
    bool   TrialEmission(double &,Parton *);
    int    RemnantTest(Parton *const p,const ATOOLS::Poincare_Sequence *lt);
    int    UpdateDaughters(Parton *const split,Parton *const newpB,
			   Parton *const newpC,double &jcv,int mode);
    int MakeKinematics(Parton *const split,const ATOOLS::Flavour &fla,
		       const ATOOLS::Flavour &flb,const ATOOLS::Flavour &flc,
		       double &jcv,int mode);
    void CollectSurvivalWeights(const double scale, Parton *const winner);
    void MakeTransition(Parton *const split, const ATOOLS::Flavour &fla,
		       const ATOOLS::Flavour &flb);

    ATOOLS::Cluster_Amplitude *  SingletToAmplitude(const Singlet * sing, ATOOLS::Cluster_Amplitude * ampl);
    void   PartonToAmplitude(const Parton *  parton, ATOOLS::Cluster_Amplitude *);
    void   CheckAmplitude(const ATOOLS::Cluster_Amplitude *ampl);
  public:
    Shower(PDF::ISR_Handler *,const int qcd,const int qed, int type);
    ~Shower();
    bool   EvolveShower(Singlet *,const size_t &,size_t &,bool veto_extra_partons=false);
    int    ReconstructDaughters(Singlet *const split,double &jcv,
				Parton *const pi,Parton *const pj);
    double Reweight(ATOOLS::QCD_Variation_Params*, Parton& splitter,
                    const double scale = -1.);
    void SetMS(const ATOOLS::Mass_Selector *const ms);
    double EFac(const std::string &sfk) const;
    inline double QCDEFac() const { return m_qcdefac; }
    inline double QEDEFac() const { return m_qedefac; }
    bool HasEFac(const std::string &sfk) const;
    std::shared_ptr<Shower_Enhancement> EFacFunction(const std::string &sfk) const;
    inline Sudakov *GetSudakov() { return &m_sudakov; }
    inline const Sudakov *GetSudakov() const { return &m_sudakov; }
    inline double OverintCut() const { return m_overint_cut; }

    inline const Kinematics_FF *KinFF() const { return &m_kinFF; }
    inline const Kinematics_FI *KinFI() const { return &m_kinFI; }
    inline const Kinematics_IF *KinIF() const { return &m_kinIF; }
    inline const Kinematics_II *KinII() const { return &m_kinII; }

    inline Kinematics_FF *KinFF() { return &m_kinFF; }
    inline Kinematics_FI *KinFI() { return &m_kinFI; }
    inline Kinematics_IF *KinIF() { return &m_kinIF; }
    inline Kinematics_II *KinII() { return &m_kinII; }

    inline const ATOOLS::Weights_Map& WeightsMap() const { return m_weightsmap; }

    inline int KinScheme() const { return m_kscheme; }

    inline PDF::ISR_Handler *ISR() { return p_isr; }

    inline void SetRemnants(REMNANTS::Remnant_Handler * remnants) {
      p_remnants = remnants;
    }
    inline bool FusingEnabled() const { return m_fusing; }
    inline void EnableFusing(bool status=true) {
      m_fusing = status;
    }
  };
}

#endif
