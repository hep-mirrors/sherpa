#ifndef METOOLS_HadronCurrents_Delta_Decays_H
#define METOOLS_HadronCurrents_Delta_Decays_H

#include "METOOLS/HadronCurrents/FormFactors/Resonance_Base.H"

namespace METOOLS {
  // Delta(1232), 3/2+ (kf 1114/2114/2214/2224), decaying into N pi with
  // the spin-3/2 partial width R_FP of NStar_Decays.H. PDG: S. Navas et al.,
  // PRD 110 (2024) 030001. VA_N_NPi reads BR(N pi) from these channels;
  // 2I and parity are in Isospin.H.
  class Delta_1232_minus_Lineshape : public Total_Width_Base {
  public:
    Delta_1232_minus_Lineshape();
  };

  class Delta_1232_0_Lineshape : public Total_Width_Base {
  public:
    Delta_1232_0_Lineshape();
  };

  class Delta_1232_plus_Lineshape : public Total_Width_Base {
  public:
    Delta_1232_plus_Lineshape();
  };

  class Delta_1232_plus_plus_Lineshape : public Total_Width_Base {
  public:
    Delta_1232_plus_plus_Lineshape();
  };
}

#endif
