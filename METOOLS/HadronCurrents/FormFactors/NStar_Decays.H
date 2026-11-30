#ifndef METOOLS_HadronCurrents_NStar_Decays_H
#define METOOLS_HadronCurrents_NStar_Decays_H

#include "METOOLS/HadronCurrents/FormFactors/Resonance_Base.H"

namespace METOOLS {
  // Spin-1/2 N* parities and total BR(N pi), PDG: R.L. Workman et al.,
  // PTEP 2022 083C01, doi:10.1093/ptep/ptac097. Used for g_piNR in
  // VA_N_NPi; the N pi BRs in NStar_Decays.C must add up to these.
  inline bool NStar_Positive(const kf_code kf) {
    return kf==kf_N_1440 || kf==kf_N_1440_plus;
  }
  inline double NStar_BRNPi(const kf_code kf) {
    return NStar_Positive(kf) ? 0.65 : 0.42;
  }

  // R(1/2^P) -> N P (P = pi, eta), pseudovector coupling, rotated basis
  // for P = -:  |M|^2 ~ (sqrt(s) -+ m_N)^2 - m_P^2,  -+ for P = +-.
  // The prefactor is fixed to BR*Gamma at the pole.
  class F_FP: public Partial_Width_Base {
    bool m_pos;
    const double Calculate(const double & s);
  public:
    F_FP(const ATOOLS::Flavour & inflav,
	 const std::vector<ATOOLS::Flavour> & outflavs,
	 const double & BR,const bool & pos);
    void Init(const std::vector<Propagator_Base *> & props,
	      const ATOOLS::axis & Qrange) {};
  };

  // N(1440), Roper, 1/2+ (kf 202112/202212), decaying into N pi and
  // N pi pi - see NStar_Decays.C for the isospin split.
  class N_1440_0_Lineshape : public Total_Width_Base {
  public:
    N_1440_0_Lineshape();
  };

  class N_1440_plus_Lineshape : public Total_Width_Base {
  public:
    N_1440_plus_Lineshape();
  };

  // N(1535), 1/2- (kf 102112/102212), decaying into N pi, N eta and
  // N pi pi.
  class N_1535_0_Lineshape : public Total_Width_Base {
  public:
    N_1535_0_Lineshape();
  };

  class N_1535_plus_Lineshape : public Total_Width_Base {
  public:
    N_1535_plus_Lineshape();
  };
}

#endif
