#ifndef PHASIC_Main_Phase_Space_Point_H
#define PHASIC_Main_Phase_Space_Point_H

#include "PHASIC++/Channels/Beam_Channels.H"
#include "PHASIC++/Channels/ISR_Channels.H"
#include "PHASIC++/Channels/FSR_Channels.H"
#include "ATOOLS/Org/Info_Key.H"

namespace BEAM { class Beam_Spectra_Handler; }
namespace PDF  { class ISR_Handler; }
namespace YFS  { class YFS_Handler; }

namespace PHASIC {
  class Phase_Space_Handler;
  class Process_Integrator;
  class Cut_Data;

  struct psmode {
    enum code {
      normal_call = 0,
      no_lim_isr  = 32,
      no_gen_isr  = 64
    };
  };// end of struct psm
  inline psmode::code operator|(const psmode::code &c1,const psmode::code &c2) {
    return (psmode::code)((int)c1|(int)c2);
  }
  inline psmode::code operator&(const psmode::code &c1,const psmode::code &c2) {
    return (psmode::code)((int)c1&(int)c2);
  }


  class Phase_Space_Point {
  private:
    Phase_Space_Handler             * p_pshandler;
    BEAM::Beam_Spectra_Handler      * p_beamhandler;
    PDF::ISR_Handler                * p_isrhandler;
    YFS::YFS_Handler                * p_yfshandler;
    ATOOLS::Vec4D_Vector            & p_moms;
    Cut_Data                        * p_cuts;
    ATOOLS::Cluster_Amplitude       * p_point;
    Multi_Channel  * p_beamchannels, * p_isrchannels, * p_fsrchannels;
    // electron-ion running: the PDF channels sit in p_isrchannels, the YFS
    // s' channels of the lepton in p_yfschannels
    Multi_Channel  * p_yfschannels;
    ATOOLS::Info_Key m_beamspkey, m_beamykey, m_isrspkey, m_isrykey, m_yfsspkey;

    psmode::code        m_mode;
    size_t              m_nin, m_nout, m_nvec;
    double              m_Ecms, m_Eprime, m_smin, m_sprime, m_y;
    double              m_fixedsprime, m_fixedy;
    std::vector<double> m_masses;
    double              m_osmass, m_masses2[2];
    // YFS ISR with a 2 -> 1 Born of a particle with a width: s' is sampled and
    // the on-shell delta function is replaced by its Breit-Wigner
    bool                m_yfsresonance;
    //! YFS: NO_PHOTON_REGION point - this event is the v = 0 point (m_yfspoint),
    //! chosen with probability m_yfsp0
    bool                m_yfspoint = false;
    double              m_yfsp0 = 0.;
    double              m_resmass, m_reswidth;
    ATOOLS::Vec4D       m_ISmoms[2];
    double              m_weight, m_ISsymmetryfactor;

    void   InitFixedIncomings();
    bool   DefineBeamKinematics();
    bool   DefineISRKinematics(Process_Integrator * process);
    bool   DefineFSRKinematics();
    bool   DefineLeptonHadronYFSKinematics(Process_Integrator *const process);
    void   SetYFSSprimeKeys(const double yfssprimemax);
    bool   Check4Momentum();
    double YFSResonanceWeight() const;
    void   SetYFSResonance();
    void   CorrectMomenta();

    inline void Reset(const psmode::code & mode) {
      m_mode   = mode;
      m_sprime = m_fixedsprime; m_y = m_fixedy;
      m_ISsymmetryfactor = 1.;
      p_moms[0] = m_ISmoms[0];
      p_moms[1] = m_ISmoms[1];
    }

    void SetBeamERan()
    {
      if (p_beamchannels->HasERan("b_0"))
        p_beamhandler->GetBeam(0)->SetERan(p_beamchannels->ERan("b_0"));
      if (p_beamchannels->HasERan("b_1"))
        p_beamhandler->GetBeam(1)->SetERan(p_beamchannels->ERan("b_1"));
      if (p_beamchannels->HasERan("b_phi"))
        p_beamhandler->SetRejectionERan(p_beamchannels->ERan("b_phi"));
    }
  public:
    Phase_Space_Point(Phase_Space_Handler * psh);
    ~Phase_Space_Point();

    void   Init();
    void   InitCuts(Process_Integrator * process);
    bool   operator()(Process_Integrator * process,
		      const psmode::code & mode=psmode::normal_call);

    double CalculateWeight();

    inline void SetBeamIntegrator(Multi_Channel * channels) { p_beamchannels = channels; }
    inline void SetISRIntegrator(Multi_Channel * channels)  { p_isrchannels  = channels; }
    inline void SetFSRIntegrator(Multi_Channel * channels)  { p_fsrchannels  = channels; }
    inline void SetYFSIntegrator(Multi_Channel * channels)  { p_yfschannels  = channels; }
    inline void SetMomenta(ATOOLS::Vec4D_Vector& moms) {
      p_moms = moms;
      ATOOLS::Vec4D pin = p_moms[0]+p_moms[1];
      m_isrspkey[3] = pin.Abs2();
      m_isrykey[2]  = pin.Y();
    }
    inline void SetPoint(ATOOLS::Cluster_Amplitude *const ca) { p_point=ca; }
    inline void SetOSMass(const double &osmass) {
      m_osmass = osmass;
      m_isrspkey[4] = osmass*osmass;
    }

    inline Multi_Channel * BeamIntegrator()   const { return p_beamchannels; }
    inline Multi_Channel * ISRIntegrator()    const { return p_isrchannels; }
    inline Multi_Channel * FSRIntegrator()    const { return p_fsrchannels; }
    inline Multi_Channel * YFSIntegrator()    const { return p_yfschannels; }
    inline Cut_Data      * Cuts()             const { return p_cuts; }
    inline const double  & Weight()           const { return m_weight; }
    inline const double  & ISSymmetryFactor() const { return m_ISsymmetryfactor; }


    inline void AddPoint(const double & value) {
      if (p_beamchannels) p_beamchannels->AddPoint(value);
      // YFS: NO_PHOTON_REGION point - the v = 0 point is not a channel sample
      if (p_isrchannels && !m_yfspoint)  p_isrchannels->AddPoint(value);
      if (p_yfschannels)  p_yfschannels->AddPoint(value);
      p_fsrchannels->AddPoint(value);
    }
    inline void Optimize(const double & error) {
      if (p_beamchannels) p_beamchannels->Optimize(error);
      if (p_isrchannels)  p_isrchannels->Optimize(error);
      if (p_yfschannels)  p_yfschannels->Optimize(error);
      p_fsrchannels->Optimize(error);
    }
    inline void EndOptimize(const double & error) {
      if (p_beamchannels) p_beamchannels->EndOptimize(error);
      if (p_isrchannels)  p_isrchannels->EndOptimize(error);
      if (p_yfschannels)  p_yfschannels->EndOptimize(error);
      p_fsrchannels->EndOptimize(error);
    }

    inline void MPISync() {
      if (p_beamchannels) p_beamchannels->MPISync();
      if (p_isrchannels) p_isrchannels->MPISync();
      if (p_yfschannels) p_yfschannels->MPISync();
      p_fsrchannels->MPISync();
    }
    inline void WriteOut(const std::string &pID) {
      if (p_beamchannels) p_beamchannels->WriteOut(pID+"/MC_Beam");
      if (p_isrchannels) p_isrchannels->WriteOut(pID+"/MC_ISR");
      if (p_yfschannels) p_yfschannels->WriteOut(pID+"/MC_YFS");
      if (p_fsrchannels) p_fsrchannels->WriteOut(pID+"/MC_FSR");
    }
    inline bool ReadIn(const std::string &pID,const size_t exclude) {
      bool okay = true;
      if (p_beamchannels && !(exclude&1)) okay = okay && p_beamchannels->ReadIn(pID+"/MC_Beam");
      if (p_isrchannels && !(exclude&2))  okay = okay && p_isrchannels->ReadIn(pID+"/MC_ISR");
      if (p_yfschannels && !(exclude&2))  okay = okay && p_yfschannels->ReadIn(pID+"/MC_YFS");
      if (p_fsrchannels && !(exclude&16)) okay = okay && p_fsrchannels->ReadIn(pID+"/MC_FSR");
      return okay;
    }


    void Print(std::ostream & str);
  };
}
#endif
