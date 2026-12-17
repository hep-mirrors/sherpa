#ifndef SPINDLE_Tools_Hadronisation_Parameters_H
#define SPINDLE_Tools_Hadronisation_Parameters_H

#include "SPINDLE++/Tools/Double_Transitions.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Phys/Flavour.H"

#include <map>
#include <vector>
#include <set>
#include <string>
#include <cassert>

namespace SPINDLE {
  class Constituents;
  class Single_Transitions;
  static ATOOLS::Vec4D s_AxisP(1.,0.,0.,1.);
  static ATOOLS::Vec4D s_AxisM(1.,0.,0.,-1.);

  struct control {
  public:
    static long int s_AHAparticles;
    static long int s_AHAclusters;
  };

  class Multiplet_Constructor;   // only a pointer is needed here

  class Hadronisation_Parameters {
  private:
    int                     m_shower;
    Constituents          * p_constituents;
    Multiplet_Constructor * p_multipletconstructor;
    Single_Transitions    * p_stransitions;
    Double_Transitions    * p_dtransitions;

    /*!
      Three kinds of settings/parameter types:
       - switch    bool    on or off
       - option    int     a choice from a fixed list of modes
       - parameter double  a continuous number

      Every key is registered once with its type and its default, and the
      accessors take no fallback at all.  There is exactly one place a default
      can live, and it is ReadParameters.
    */
    std::map<std::string,bool>   m_switches;
    std::map<std::string,int>    m_options;
    std::map<std::string,std::vector<std::string> > m_choicenames;
    std::map<std::string,double> m_parametermap;
    /*!
      Every settings tag that has already been given a default.  Sherpa's
      Scoped_Settings::SetDefault must be called at most once per tag: a second
      call with a different default is an error there, and a second call with
      the same default is a second, invisible place to tune.  The registry
      refuses a second registration and says which key it was.
    */
    std::set<std::string>        m_regtags;
    //! sqrt(kappa/pi), from the string tension
    double                       m_sigmaperp;
    //! multiplet name -> weight, keyed by the anchor kf codes
    std::map<std::string,double> m_multipletweight;

    void ReadParameters();
    //! flavour and multiplet tables, read before any stage
    void ReadPoppingParameters();
    void ReadMesonWeights();
    void ReadMultipletWeights();
    //! an anchor's multiplet weight without a setting
    static double DefaultWeight(const long & anchor);
    void ReadHadronModifiers();
    /*!
      One per stage, in the order the event passes through them, so a stage's
      settings can be read as a set.
    */
    void ReadFormationParameters();
    void ReadOrbitalParameters();
    void ReadSplittingParameters();
    void ReadHadronClusterParameters();
    void ReadDecayParameters();
    void ReadResonanceParameters();
    //! register key with default def, overridable from the SPINDLE settings tag
    void RegSwitch(const std::string & key,const std::string & tag,
                   const bool & def);
    //! an option picking one of names; 0 is the default, and the range is
    //! checked here so that no reader has to
    void RegChoice(const std::string & key,const std::string & tag,
                   const std::vector<std::string> & names);
    void RegOption(const std::string & key,const std::string & tag,
                   const int & def);
    void RegParam(const std::string & key,const std::string & tag,
                  const double & def);
    //! true if this key/tag pair has already been registered; says so if it has
    bool Taken(const std::string & key,const std::string & tag,
               const char * what) const;
  public:
    Hadronisation_Parameters();
    ~Hadronisation_Parameters();

    void Init(std::string);
    double SigmaPerp() const { return m_sigmaperp; }
    const double Get(std::string keyword) const;
    //! the value of a switch (bool)
    bool         Switch(std::string keyword) const;
    //! the value of an option (int)
    int          Option(std::string keyword) const;
    double MultipletWeight(const std::string & name) const {
      std::map<std::string,double>::const_iterator it(m_multipletweight.find(name));
      return (it!=m_multipletweight.end()) ? it->second : 0.;
    }
    //! is this a multiplet an anchor asked for at all?
    bool   IsAnchored(const std::string & name) const
    { return m_multipletweight.find(name)!=m_multipletweight.end(); }
    double KinMass(const ATOOLS::Flavour & fl) const;
    double DressMass(const ATOOLS::Flavour & fl) const;

    Constituents          * GetConstituents()       { return p_constituents; }
    /*!
      The flavour wave functions.  SPINDLE uses the |coefficient|^2 of the
      decomposition -- the genuine SU(3)/isospin content of the hadron.
    */
    Wave_Functions        * GetWaveFunctions();
    Single_Transitions    * GetSingleTransitions()  { return p_stransitions; }
    Double_Transitions    * GetDoubleTransitions()  { return p_dtransitions; }
  };

  extern Hadronisation_Parameters * hadpars;
}

#endif
