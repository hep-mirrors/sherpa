#ifndef SPINDLE_Tools_Wave_Function_H
#define SPINDLE_Tools_Wave_Function_H
// Mock of Sherpa's Wave_Function carrying real SU(3)/isospin coefficients, so
// the neutral mixtures are treated as mixtures rather than as pure uu or dd.
#include "ATOOLS/Phys/Flavour.H"
#include <map>
#include <vector>
#include <cmath>
#include <map>
namespace SPINDLE {
  typedef std::pair<ATOOLS::Flavour,ATOOLS::Flavour> Flavour_Pair;
  typedef std::map<Flavour_Pair*,double> WaveComponents;
  class Wave_Function {
    ATOOLS::Flavour m_h;
    std::vector<std::pair<Flavour_Pair,double> > m_w;
    WaveComponents m_c;
    double m_mpletwt = 1.;
  public:
    Wave_Function(){}
    Wave_Function(const ATOOLS::Flavour & h):m_h(h){}
    void Add(const ATOOLS::Flavour&a,const ATOOLS::Flavour&b,double c){
      m_w.push_back(std::make_pair(std::make_pair(a,b),c));
    }
    const std::vector<std::pair<Flavour_Pair,double> > & Components() const { return m_w; }
    // mirror Sherpa's interface: map<Flavour_Pair*,double>
    WaveComponents * GetWaves() {
      if (m_c.empty()) for (auto & w : m_w) m_c[new Flavour_Pair(w.first)] = w.second;
      return &m_c;
    }
    /*!
      The three weights Single_Transitions::FillMap multiplies together.  The
      mock derives the spin from the hadron's own PDG code rather than storing
      it, since that is where Multiplet_Constructor gets it too (the last digit
      is 2J+1).

      The multiplet weight is stored and settable, as in the real class, so that
      FillMap's `weight < 1e-6` cut acts and the transition tables hold the same
      hadrons as Multiplet_Table: a weight of 0 means the multiplet is not built
      and nothing can produce it by any route.  The mock must never accept what
      Sherpa rejects.
    */
    double SpinWeight() const {
      int n(int(m_h.Kfcode())%10);
      return (n>0) ? double(n) : 1.;
    }
    void   SetMultipletWeight(const double & w) { m_mpletwt = w; }
    double MultipletWeight() const { return m_mpletwt; }
    double ExtraWeight() const     { return 1.; }
    double WaveWeight(ATOOLS::Flavour f1,ATOOLS::Flavour f2){
      for (auto & w : m_w)
        if ((w.first.first==f1&&w.first.second==f2)||
            (w.first.first==f2&&w.first.second==f1)) return w.second;
      return 0.;
    }
  };
  typedef std::map<ATOOLS::Flavour,Wave_Function*> Wave_Functions;
}
#endif
