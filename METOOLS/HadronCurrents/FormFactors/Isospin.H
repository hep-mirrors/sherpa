#ifndef METOOLS_HadronCurrents_Isospin_H
#define METOOLS_HadronCurrents_Isospin_H

#include "ATOOLS/Phys/Flavour.H"
#include <cmath>
#include <cstdlib>

//////////////////////////////////////////////////////////////////////////
// Isospin of the N -> R transitions (iso_vs_spin.tex, "Isospin, shared").
// The structure depends on the isospin I of R, not on its spin J:
//   I 1/2 -> 1/2 (N, N(1440), N(1535), N(1520)):  FF_I12_I12_vertex
//   I 1/2 -> 3/2 (Delta(1232)):                    FF_I12_I32_vertex
// Contents:
//   1. the resonance multiplets (charge states, 2I, parity)
//   2. the Clebsch-Gordan lookup tables (pi N R, boson N Delta)
//   3. the boson vertices, fixed from the legs
//   4. the boson x isospin combinations of the transition form factors
//////////////////////////////////////////////////////////////////////////

namespace METOOLS {

  //////////////////////////////////////////////////////////////////////////
  // 1. Resonance multiplets: kf[Q+1] is the charge state Q = -1, 0, +1, +2
  //    (0: none). Every implemented resonance has a row; the spin is
  //    Flavour::IntSpin(), the lineshapes are in NStar_Decays.
  //////////////////////////////////////////////////////////////////////////
  struct Isospin_Multiplet {
    kf_code kf[4];
    int     twoI;
    bool    pos;     // parity
  };

  inline const Isospin_Multiplet * Isospin_Multiplets(size_t & n) {
    static const Isospin_Multiplet table[] = {
      { {0,kf_N_1440,kf_N_1440_plus,0}, 1, true  },   // N(1440) 1/2+
      { {0,kf_N_1535,kf_N_1535_plus,0}, 1, false },   // N(1535) 1/2-
      { {kf_Delta_1232_minus,kf_Delta_1232,
         kf_Delta_1232_plus,kf_Delta_1232_plus_plus}, 3, true  },   // Delta(1232) 3/2+
      { {0,kf_N_1520,kf_N_1520_plus,0}, 1, false }    // N(1520) 3/2-
    };
    n = sizeof(table)/sizeof(table[0]);
    return table;
  }

  // the multiplet of any of its charge states, NULL if not implemented
  inline const Isospin_Multiplet * Isospin_Find(const kf_code kf) {
    size_t n;
    const Isospin_Multiplet * table(Isospin_Multiplets(n));
    for (size_t r(0);r<n;++r)
      for (size_t q(0);q<4;++q)
        if (kf && table[r].kf[q]==kf) return &table[r];
    return NULL;
  }

  // charge state Q of a multiplet, 0 if it does not exist
  inline kf_code Isospin_State(const Isospin_Multiplet & M,const int Q) {
    return (Q>=-1 && Q<=2) ? M.kf[Q+1] : static_cast<kf_code>(0);
  }

  //////////////////////////////////////////////////////////////////////////
  // 2a. pi N R Clebsch-Gordan factors, N(QN) <-> R(QR) pi, either direction:
  //   2I = 1: c_pi = +1 (p, pi0), -1 (n, pi0), sqrt2 (charged pion), also
  //           for R = N (pi N N)
  //   2I = 3: I_CG of implementation_res.tex Eq. (VertexNDS)
  //////////////////////////////////////////////////////////////////////////
  struct CG_Entry {
    int    twoI, QN, QR;
    double c;
  };

  inline const CG_Entry * CG_piNR_Table(size_t & n) {
    static const CG_Entry table[] = {
      { 1, 1, 1,  1. },
      { 1, 0, 0, -1. },
      { 1, 0, 1,  std::sqrt(2.) },
      { 1, 1, 0,  std::sqrt(2.) },
      { 3, 1, 2, -1. },
      { 3, 1, 1,  std::sqrt(2./3.) },
      { 3, 0, 0,  std::sqrt(2./3.) },
      { 3, 0, 1, -1./std::sqrt(3.) },
      { 3, 1, 0,  1./std::sqrt(3.) },
      { 3, 0,-1,  1. }
    };
    n = sizeof(table)/sizeof(table[0]);
    return table;
  }

  // 0 if the transition is not allowed
  inline double CG_piNR(const int twoI,const int QN,const int QR) {
    size_t n;
    const CG_Entry * table(CG_piNR_Table(n));
    for (size_t i(0);i<n;++i)
      if (table[i].twoI==twoI && table[i].QN==QN && table[i].QR==QR) return table[i].c;
    return 0.;
  }

  // sum over the N pi channels of R(QR) of CG_piNR^2: 3 (2I = 1), 1 (2I = 3)
  inline double CG_piNR_Sum(const int twoI,const int QR) {
    double sum(0.);
    for (int QN(0);QN<2;++QN) sum += std::pow(CG_piNR(twoI,QN,QR),2);
    return sum;
  }

  //////////////////////////////////////////////////////////////////////////
  // 3. Boson x nucleon vertices, fixed from the legs and BOSON in the
  //    FixMode() of FF_N_N, FF_N_Nprime and FF_N_Delta. The W vertices of
  //    I 1/2 -> 3/2 are charge resolved, as their CGCs differ.
  //////////////////////////////////////////////////////////////////////////
  enum class FF_I12_I12_vertex {
    gamma_p = 1, gamma_n = 2,
    Z_p     = 11, Z_n    = 12,
    W_pn    = 21,
    unknown = 999
  };

  enum class FF_I12_I32_vertex {
    gamma_p = 1,  gamma_n = 2,          // p <-> Delta+,  n <-> Delta0
    Z_p     = 11, Z_n     = 12,
    W_nDp   = 21, W_pDpp  = 22,         // n <-> Delta+,  p <-> Delta++
    W_pD0   = 23, W_nDm   = 24,         // p <-> Delta0,  n <-> Delta-
    unknown = 999
  };

  // boson 22, 23, 24; unknown if it does not match the charges
  inline FF_I12_I12_vertex Vertex_I12_I12(const int boson,const ATOOLS::Flavour & N,
                                          const ATOOLS::Flavour & R) {
    typedef FF_I12_I12_vertex V;
    const bool cc(R.IntCharge()!=N.IntCharge()), isp(N.Kfcode()==kf_p_plus);
    if (boson==22 && !cc) return isp ? V::gamma_p : V::gamma_n;
    if (boson==23 && !cc) return isp ? V::Z_p : V::Z_n;
    if (boson==24 &&  cc) return V::W_pn;
    return V::unknown;
  }

  inline FF_I12_I32_vertex Vertex_I12_I32(const int boson,const ATOOLS::Flavour & N,
                                          const ATOOLS::Flavour & R) {
    typedef FF_I12_I32_vertex V;
    const int  QN(N.Charge()), QR(R.Charge());
    const bool cc(QR!=QN), isp(N.Kfcode()==kf_p_plus);
    if (boson==22 && !cc) return isp ? V::gamma_p : V::gamma_n;
    if (boson==23 && !cc) return isp ? V::Z_p : V::Z_n;
    if (boson==24 &&  cc) {
      if (QN==0 && QR== 1) return V::W_nDp;
      if (QN==1 && QR== 2) return V::W_pDpp;
      if (QN==1 && QR== 0) return V::W_pD0;
      if (QN==0 && QR==-1) return V::W_nDm;
    }
    return V::unknown;
  }

  //////////////////////////////////////////////////////////////////////////
  // 2b. Boson N Delta Clebsch-Gordan factors, implementation_res.tex
  //     Eq. (VertexNDA), relative to the nucleon vertex +ie, +i g/(2 c_W),
  //     +i g/(2 sqrt2) V_ud: s = sqrt(2/3) the p -> Delta+ factor,
  //     photon, Z -s; W I_CG s, I_CG = -1 (n Delta+), -sqrt3 (p Delta++),
  //     1 (p Delta0), sqrt3 (n Delta-). The reversed vertex (Delta -> N) has
  //     the same real number.
  //////////////////////////////////////////////////////////////////////////
  inline double CG_I12_I32(const FF_I12_I32_vertex v) {
    typedef FF_I12_I32_vertex V;
    const double s(std::sqrt(2./3.)), r3(std::sqrt(3.));
    switch (v) {
      case V::gamma_p: case V::gamma_n:
      case V::Z_p:     case V::Z_n:     return -s;
      case V::W_nDp:  return -s;
      case V::W_pDpp: return -r3*s;
      case V::W_pD0:  return  s;
      case V::W_nDm:  return  r3*s;
      default:        return 0.;
    }
  }

  //////////////////////////////////////////////////////////////////////////
  // 4. Boson x isospin combination of the N -> R transition form factors,
  //    independent of the spin and parity of R.
  //   I 1/2 -> 1/2: Fp, Fn the p -> R+ and n -> R0 form factors (vector),
  //            or the isovector axial form factor in Fp (axial, Fn unused):
  //            vector  photon F^N, Z T3 (F^p - F^n) - 2 s_W^2 F^N, W F^p - F^n
  //            axial   photon 0,   Z T3 F_A,                       W F_A
  //   I 1/2 -> 3/2: isovector only, F, times CG_I12_I32:
  //            vector  photon c F, Z (1 - 2 s_W^2) c F, W c F
  //            axial   photon 0,   Z c F,               W c F
  //////////////////////////////////////////////////////////////////////////
  inline double Isospin_I12_I12(const FF_I12_I12_vertex v,const double Fp,
                                const double Fn,const double s2,
                                const bool axial=false) {
    typedef FF_I12_I12_vertex V;
    const double T3(v==V::Z_p ? 0.5 : -0.5);
    if (axial) {
      if (v==V::Z_p || v==V::Z_n) return T3*Fp;
      return v==V::W_pn ? Fp : 0.;
    }
    switch (v) {
      case V::gamma_p: return Fp;
      case V::gamma_n: return Fn;
      case V::Z_p:     return T3*(Fp-Fn)-2.*s2*Fp;
      case V::Z_n:     return T3*(Fp-Fn)-2.*s2*Fn;
      case V::W_pn:    return Fp-Fn;
      default:         return 0.;
    }
  }

  inline double Isospin_I12_I32(const FF_I12_I32_vertex v,const double F,
                                const double s2,const bool axial=false) {
    typedef FF_I12_I32_vertex V;
    const double c(CG_I12_I32(v));
    if (v==V::gamma_p || v==V::gamma_n) return axial ? 0. : c*F;
    if (v==V::Z_p || v==V::Z_n)         return axial ? c*F : (1.-2.*s2)*c*F;
    return c*F;
  }
}

#endif
