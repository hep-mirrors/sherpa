#ifndef METOOLS_Main_Tools_H
#define METOOLS_Main_Tools_H

#ifndef SQRT_05
#define SQRT_05 0.70710678118654757
#endif

#include <map>
#include <iostream>
#include <cmath>
#include "ATOOLS/Math/MyComplex.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Math/Matrix.H"
#include "PHASIC++/Decays/Decay_Table.H"
#include "ATOOLS/Org/Scoped_Settings.H"

namespace METOOLS {
  /**
   * A map with all relevant parameters for a certain decay amplitude.
   * It is a map that both contains the name of the parameter (as it is written
   * in the decay channel file) and its (double precision) value.
   */
  struct GeneralModel: public std::map<std::string,double> {    
  public:
    /** 
     * Returns the value of the parameter with the name <var>tag</var>.
     * If such a parameter does not exist, it returns the default value given
     * by <var>def</var>.
     */
    inline double operator()(const std::string &tag,const double &def) const 
    {
      std::map<std::string,double>::const_iterator fit(find(tag));
      return fit!=end()?fit->second:def;
    }
  };

  /**
   * Shared helper for reading a magnitude/phase[rad] pair from a
   * GeneralModel (i.e. from the same YAML key-value mechanism as
   * FORM_FACTOR/RUNNING_WIDTH) and assembling it into a Complex
   * mag*exp(i*phase). Used throughout FF_0_PP.C/FF_0_PPP.C for the
   * various resonance-mixing weights (KS "gamma"/"delta", RChiPT
   * complex mixings, etc.) so that EVERY such weight - not just the
   * ones that historically needed a nonzero phase - is genuinely
   * complex and overridable the same way, rather than some being
   * silently real-only (which was the case for the original KS
   * weights before this helper was introduced: only the magnitude was
   * ever read, so supplying a phase override for them had no effect
   * at all - a real, if quiet, limitation of the earlier interface).
   * phaseDefault defaults to 0, so simply not specifying a phase key
   * exactly reproduces plain real-weight behaviour.
   */
  inline Complex ReadComplexParam(const GeneralModel * p_model,
				   const std::string & magKey,
				   const double & magDefault,
				   const std::string & phaseKey,
				   const double & phaseDefault=0.) {
    double mag   = (*p_model)(magKey,   magDefault);
    double phase = (*p_model)(phaseKey, phaseDefault);
    return Complex(mag*cos(phase), mag*sin(phase));
  }

  /** 
   * Object containing all parameters needed to initialise a HD_ME_Base
   * or Current_Base. This is necessary as argument for the Getter_Function
   * of these objects.
   */
  struct ME_Parameters {
    const ATOOLS::Flavour_Vector & flavs;
    const std::vector<int>       & indices;
    const GeneralModel           * model;
    ME_Parameters(const ATOOLS::Flavour_Vector& _flavs,
                  const std::vector<int>& _indices,
		  GeneralModel * _model=NULL) :
      flavs(_flavs), indices(_indices), model(_model)
    {}
  };

  /** 
   * Utility class providing some regularly needed tools. They are all
   * implemented as static objects, such that they can be used without
   * instantiation.
   */
  class Tools {
  public:
    static PHASIC::Decay_Table * partonic_b, * partonic_c;
    
    static std::map<kf_code, kf_code> aliases;

    /** 
     * Phase space function \f$\lambda = (a-b-c)^2-4bc\f$;
     * 
     * @param a 
     * @param b 
     * @param c 
     * 
     * @return \f$ \lambda \f$
     */
    static double   Lambda(double a,double b,double c);
    static Complex  BreitWigner( double s, double Mass2, double MassWidth );
    static Complex  BreitWignerFix( double s, double Mass2, double MassWidth );
    
    static double   OffShellMassWidth( double s, double Mass2, 
				       double Width, double ms );
    static double   OffShellMassWidth( double s, double Mass2, 
				       double Width, double ms1, double ms2 );

    /** 
     * Extracts the kfcodes from a string like {-211,111,22}
     * 
     * @param kfc The returned kfcodes will be inserted here.
     * @param tag The string to be parsed.
     * 
     * @return bool indicating whether parsing succeeded.
     */
    static bool     ExtractFlavours(std::vector<int>& kfc,std::string tag);

    //@{
    /** CKM matrix element. */
    static const double Vud;
    static const double Vus;
    static const double Vub;
    static const double Vcd;
    static const double Vcs;
    static const double Vcb;
    static const double Vtd;
    static const double Vts;
    static const double Vtb;
    //@}

    static const double GF;
    static const double gA;  // nucleon axial coupling
    static const double fpi; // pion decay constant, 131 MeV convention
    static const double mu_p, mu_n; // nucleon magnetic moments [mu_N], G_M(0)
    static const double hD;         // pi N Delta coupling h_D
    static const double G1D, G2D;   // gamma N Delta couplings G1, G2 (eps^{0123} = -1)
  };
}

#endif
