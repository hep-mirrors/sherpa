#ifndef METOOLS_HadronCurrents_NStar_Decays_H
#define METOOLS_HadronCurrents_NStar_Decays_H

#include "METOOLS/HadronCurrents/FormFactors/Resonance_Base.H"

namespace METOOLS {
  // Lineshapes of the N* resonances, PDG: S. Navas et al.,
  // PRD 110 (2024) 030001. VA_N_NPi reads BR(N pi) from the N pi channels
  // below; 2I and parity are in Isospin.H.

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

  // R(3/2^P) -> N pi (R = Rarita-Schwinger), gauge-invariant pi N R vertex
  // (implementation_res.tex Eq. (VertexNDS)):
  //   |M|^2 ~ k^2 (E_N +- m_N) at W = sqrt(s), +- for P = +- (P, D wave),
  //   Gamma ~ k^3 (E_N +- m_N)/W^2, phenomenological (no f_R^2).
  // The prefactor is fixed to BR*Gamma at the pole.
  class R_FP: public Partial_Width_Base {
    bool m_pos;
    const double Calculate(const double & s);
  public:
    R_FP(const ATOOLS::Flavour & inflav,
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

  // N(1520), 3/2- (kf 102114/102214), decaying into N pi and N pi pi.
  class N_1520_0_Lineshape : public Total_Width_Base {
  public:
    N_1520_0_Lineshape();
  };

  class N_1520_plus_Lineshape : public Total_Width_Base {
  public:
    N_1520_plus_Lineshape();
  };
}

#endif
