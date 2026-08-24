#ifndef AMISIC_Perturbative_MI_Process_Group_H
#define AMISIC_Perturbative_MI_Process_Group_H

#include "AMISIC++/Perturbative/MI_Process.H"
#include "AMISIC++/Tools/MI_Parameters.H"
#include "AMISIC++/Perturbative/MI_Integrator.H"
#include "MODEL/Main/Model_Base.H"
#include "MODEL/Main/Running_AlphaQED.H"
#include "MODEL/Main/Running_AlphaS.H"
#include "PDF/Main/ISR_Handler.H"
#include "YFS/Main/YFS_Handler.H"
#include <list>
#include <array>

namespace AMISIC {
  struct Cache {
    double mass;
    double shat, that, uhat;
    std::array<double,2> x;
  };
  class MI_Process_Group {
  protected:
    std::string        m_name;
    scale_scheme       m_muR_scheme;
    double             m_muR_fac, m_muF_fac;
    double             m_lastxs, m_pt02, m_shat, m_that, m_uhat, m_scale, m_pref, m_mass;

    MODEL::One_Running_AlphaS * p_alphaS;
    MODEL::Running_AlphaQED * p_alpha;
    std::array<PDF::PDF_Base *, 2> p_pdf;
    double m_muF2;
    std::array<double,2> m_Q2min;
    std::vector<Cache> m_cache;

    std::map<int, double> pdf1_cache;
    std::map<int, double> pdf2_cache;

    std::list<XS_Base * >    m_me2s;
    std::list<MI_Process * > m_processes;

    virtual double Coupling() const=0;
    virtual double SoftCorrection(const double & pt2) const;
    virtual void   PreCalculate();
  public:
    MI_Process_Group(const std::string & name);
    virtual ~MI_Process_Group();

    virtual void FilterTriggerProcesses(std::vector<int> triggers,
					std::list<MI_Process *> * triggerprocs);
    
    virtual double operator()(const double & pt2, const double & s,MI_Integrator & integrator, std::array<double,2> integrationPoints = {-99,-99});
    virtual double Integrated(const double & pt2, const double & s,MI_Integrator & integrator, std::array<double,2> integrationPoints = {-99,-99});
    // virtual double operator()(const double & shat,const double & that,const double & uhat);
    virtual MI_Process * SelectProcess();

    inline const std::string & Name() const{ return m_name; }
    inline const std::list<MI_Process*>& Processes() const{ return m_processes;}
    inline const double & LastXS()   const { return m_lastxs; }
    virtual void Output() const;

    inline void SetPDFs(PDF::PDF_Base * pdf0,PDF::PDF_Base * pdf1) {
      p_pdf[0] = pdf0; p_pdf[1] = pdf1;
    }
    inline void SetAlphaS(MODEL::One_Running_AlphaS * alpS) { p_alphaS = alpS; }
    inline void SetAlpha(MODEL::Running_AlphaQED  * alp)    { p_alpha  = alp; }
    inline void SetScale(const double & scale)              { m_scale  = scale; }
    inline void SetPT02(const double & pt02)                { m_pt02   = pt02; }
    void SetPDFScale(const double & muF2,const std::array<double,2> & Q2min){m_muF2 = muF2;m_Q2min = Q2min;}
  };
  class MI_Integrator;

  class MI_GG_Processes: public MI_Process_Group {
  private:
    size_t m_Nqq;
    double Coupling() const;
  public:
    MI_GG_Processes();
    MI_Process * SelectProcess();
  };

  class MI_QQB_Processes: public MI_Process_Group {
    double Coupling() const;
  public:
    MI_QQB_Processes();
  };

  class MI_QQ_Processes: public MI_Process_Group {
    double Coupling() const;
  public:
    MI_QQ_Processes();
    MI_Process * SelectProcess();
  };


  class MI_QG_Processes: public MI_Process_Group {
    double Coupling() const;
  public:
    MI_QG_Processes();
    MI_Process * SelectProcess();
  };


  class MI_Q1Q2_Processes: public MI_Process_Group {
    double Coupling() const;
  public:
    MI_Q1Q2_Processes();
    MI_Process * SelectProcess();
  };

  class MI_QG_QGamma_Processes: public MI_Process_Group {
    double Coupling() const;
  public:
    MI_QG_QGamma_Processes();
    MI_Process * SelectProcess();
  };

  class MI_QQ_GGamma_Processes: public MI_Process_Group {
    double Coupling() const;
  public:
    MI_QQ_GGamma_Processes();
    MI_Process * SelectProcess();
  };

  class MI_Quarkonium_Processes: public MI_Process_Group {
  private:
    double Coupling() const;
  public:
    MI_Quarkonium_Processes();
    MI_Process * SelectProcess();
  };
}

#endif
