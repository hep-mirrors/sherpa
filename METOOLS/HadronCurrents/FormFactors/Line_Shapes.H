#ifndef METOOLS_HadronCurrents_Line_Shapes_H
#define METOOLS_HadronCurrents_Line_Shapes_H

#include "METOOLS/HadronCurrents/FormFactors/Resonance_Base.H"
#include <map>
#include <cmath>

namespace METOOLS {
  class Line_Shapes {
  private:
    std::map<long int,Total_Width_Base *> m_lineshapes;
  public:
    Line_Shapes();
    ~Line_Shapes();

    void Init();
    void Add(const ATOOLS::Flavour & inflav,
	     Total_Width_Base * lineshape);
    Total_Width_Base * Get(const ATOOLS::Flavour & inflav);
  };

  extern Line_Shapes * LineShapes;

  // For resonance lineshapes: f_R(m_R^2) = 1
  // type 0 none (f_R=1), 1 dipole, 2 Gaussian, 3 Gaussian x dipole
  inline double f_R(const double x,const double mR2,
		    const double Lambda,const int type) {
    const double d2((x-mR2)*(x-mR2)); // dipole squared
    const double L4(std::pow(Lambda,4));
    switch (type) {
    case 1:  return L4/(L4+d2);
    case 2:  return std::exp(-d2/L4);
    case 3:  return std::exp(-d2/L4)*L4/(L4+d2);
    default: return 1.;
    }
  }
  // crossing-symmetric combination of the s- and u-channel lineshapes
  inline double fhat(const double fs,const double fu) { return fs+fu-fs*fu; }
}



#endif

