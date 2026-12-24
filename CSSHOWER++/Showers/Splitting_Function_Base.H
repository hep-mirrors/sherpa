#ifndef CSSHOWER_Showers_Splitting_Function_Base_H
#define CSSHOWER_Showers_Splitting_Function_Base_H

#include <map>
#include <memory>
#include <set>
#include "CSSHOWER++/Showers/SF_Key.H"
#include "CSSHOWER++/Showers/SF_Coupling.H"
#include "CSSHOWER++/Showers/SF_Lorentz.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "PDF/Main/PDF_Base.H"

namespace ATOOLS { class Function_Base; }

namespace PDF { class PDF_Base; }

namespace CSSHOWER {

  class Parton;
  class Shower;
  class Shower_Enhancement;

  class Splitting_Function_Base {
  public:
    enum class CouplingPower { Linear, Quadratic };

  private:

    static SF_Lorentz* InitLorentzCalc(const MODEL::Single_Vertex& v,
				       const SF_Key& key);

  protected:
    SF_Lorentz  *p_lf;
    SF_Coupling *p_cf;
    cstp::code m_type;
    CouplingPower m_couplingpower = CouplingPower::Linear;
    double m_lastint = 0., m_lastacceptwgt = 0., m_lastscale = 0.;
    double m_symf = 1., m_polfac = 1., m_efac, m_mth;
    double m_globalefac = 1.;
    std::shared_ptr<Shower_Enhancement> m_efunction;
    mutable double m_lpdf = 1.;
    double m_overint_cut = 0.;
    int m_sign = 1;
    double m_facscalefactor = 1.;
    double m_fixedpdfscale = -1., m_pdfscalevariation = 1.;
    int m_on, m_qcd, m_scs = 0;
    Parton *p_split = nullptr;
    std::vector<Parton*> m_specs;
    Parton *p_spec = nullptr;
    PDF::PDF_Base **p_pdf = nullptr;
  public:

    Splitting_Function_Base();
    Splitting_Function_Base(const SF_Key &key,
                            CouplingPower power = CouplingPower::Linear);

    double CouplingReweightingFactor(double ratio) const
    {
      return m_couplingpower == CouplingPower::Quadratic ? ratio * ratio : ratio;
    }

    virtual ~Splitting_Function_Base();

    double MEPSWeight(const double &z,const double &y,const double &eta,
		      const double &scale,const double &Q2) const;

    virtual double operator()
      (const double z,const double y,const double eta,
       const double scale,const double Q2);
    virtual double OverIntegrated(const double,const double,
				  const double,const double,const double=0.);
    virtual double Overestimated(const double,const double);
    virtual double RejectionWeight(const double,const double,
				   const double,const double,const double);
    virtual double Z();         
    virtual double Phi(double z) const;

    virtual const ATOOLS::Flavour & GetFlavourA() const;
    virtual const ATOOLS::Flavour & GetFlavourB() const;
    virtual const ATOOLS::Flavour & GetFlavourC() const;
    virtual const ATOOLS::Flavour & GetFlavourSpec() const;

    virtual int GetCol() const;

    virtual void ResetLastInt();
    virtual void ClearSpecs();

    virtual void SetMS(const ATOOLS::Mass_Selector *const ms);

    static double FixedPDFScale2();
    void SetFixedPDFScale2(double scale) { m_fixedpdfscale = scale; }
    double PDFScale2(const double scale) const {
      return (m_fixedpdfscale > 0. ? m_fixedpdfscale*m_pdfscalevariation : scale)
        * m_facscalefactor;
    }
    double PDFScaleVariation() const { return m_pdfscalevariation; }
    void SetPDFScaleVariation(const double factor) { m_pdfscalevariation=factor; }

    double GetXPDF(const double &scale,const double &x,
		   const ATOOLS::Flavour &a,const int beam,
		   const int mode=0);
    bool CheckPDF(const double &x,const ATOOLS::Flavour &a,const int beam) const;

    Parton *SelectSpec();
    bool PureQCD() const;

    void SetEFac(Shower *const shower);
    void SetSign(Parton *const spec);

    double EFac() const;
    double EFac(double z, double y, double x, double t, double Q2);
    bool HasEnhancementFunction() const { return bool(m_efunction); }
    inline int SFSign() { return m_sign; }

    Parton *SetSpec(Parton *const spec);
    Parton *SetSplitter(Parton *const split);

    inline double     Last()                 const { return m_lastint;       } 
    virtual double    LastAcceptanceWeight() const { return m_lastacceptwgt; }
    virtual double    LastScale()            const { return m_lastscale;     }
    inline cstp::code GetType()              const { return m_type;          } 
    inline double     OverintCut()           const { return m_overint_cut;   }

    inline void SetFlavourSpec(ATOOLS::Flavour flav) { p_lf->SetFlSpec(flav); }
    inline void AddSpec(Parton *const s) { m_specs.push_back(s); }
    int NumSpecs();

    inline Parton *Spec() const { return p_spec; }

    inline int On() const { return m_on; }
    template <class _Type> inline _Type *Get() { return dynamic_cast<_Type*>(this); }

    inline SF_Lorentz  *Lorentz() const  { return p_lf; }
    inline SF_Coupling *Coupling() const { return p_cf; }

    PDF::PDF_Base** PDF() { return p_pdf; }
    inline void SetPDF(PDF::PDF_Base **const pdf) { p_pdf=pdf; }

    inline double SymFac() const { return m_symf; }

    inline void SetMassThreshold(const double &mth) { m_mth=mth; }

    inline void SetScaleScheme(const int &scs) { m_scs=scs; }

    inline int ScaleScheme() const { return m_scs; }

    inline void SetFacScaleFactor(const double fac) { m_facscalefactor=fac; }

    friend std::ostream& operator<<(std::ostream&,
                                    const Splitting_Function_Base&);
  };

  class One2One_Transition_Base: public Splitting_Function_Base {
  protected:

    ATOOLS::Flavour m_flin, m_flout, m_flout2;
    double m_mout, m_mout2, m_arg;
    int m_col;

  public:

    One2One_Transition_Base(const ATOOLS::Flavour& flin,
                            const ATOOLS::Flavour& flout, double arg, int col)
        : m_flin(flin), m_flout(flout), m_flout2(ATOOLS::Flavour(kf_none)),
          m_mout(m_flout.HadMass()), m_mout2(m_mout * m_mout), m_arg(arg),
          m_col(col)
    {
    }
    const double& OutMass() const { return m_mout; }
    const double& OutMass2() const { return m_mout2; }
    const double& SudArg() const { return m_arg; }
    const ATOOLS::Flavour& GetFlavourA() const override { return m_flin; }
    const ATOOLS::Flavour& GetFlavourB() const override { return m_flout; }
    const ATOOLS::Flavour& GetFlavourC() const override { return m_flout2; }
    int GetCol() const override { return m_col; }
    double GetXPDF(const double& scale, const double& x,
                   const ATOOLS::Flavour& a, const int beam,
                   const int mode = 0) const;
  };

  struct STcmp {
    bool operator()(const One2One_Transition_Base& a,
                    const One2One_Transition_Base& b) const
    {
      if (a.OutMass() != b.OutMass()) return a.OutMass() > b.OutMass();
      if (a.SudArg() != b.SudArg()) return a.SudArg() > b.SudArg();
      return a.GetFlavourB().Kfcode() < b.GetFlavourB().Kfcode();
    }
  };
  typedef std::set<One2One_Transition_Base, STcmp> ST_Set;
  typedef std::map<ATOOLS::Flavour, ST_Set> ST_Map;

} // namespace CSSHOWER

#endif
