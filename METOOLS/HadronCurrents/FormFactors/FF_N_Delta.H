#ifndef METOOLS_Current_Library_FF_N_Delta_H
#define METOOLS_Current_Library_FF_N_Delta_H

#include "METOOLS/HadronCurrents/FormFactors/FormFactor_Base.H"
#include "METOOLS/HadronCurrents/FormFactors/Isospin.H"

namespace METOOLS {
//////////////////////////////////////////////////////////////////////////
// N -> R (spin 3/2) transition form factors via gamma, Z, W, for every
// J = 3/2 resonance (Delta(1232), N(1520), ...; iso_vs_spin.tex). Index
// order m_pi = [resonance, nucleon], as FF_N_Nprime. The vertex is
// implementation_res.tex Eq. (VertexNDA), in the rotated basis for 3/2-:
//   Gamma^{alpha mu} = C_V [ i G1 eps^{beta alpha rho mu} p_R,beta q_rho
//                            + G2 (g^{alpha mu} q.p_R - q^alpha p_R^mu) g5 ]
//                      - i FA/m_R eps^{lambda mu rho alpha} p_R,rho g_lambda g5,
//   C_V = 3/(2 m_N (m_N + m_R)), applied in VA_N_NPi.
// Names: G1, G2 (vector), FA (axial, = C5A for the Delta W, Z lines).
// Each returns the boson x isospin combination of Isospin.H, with 2I and
// parity from Isospin_Find(): Isospin_I12_I12 (e.g. N(1520)) or
// Isospin_I12_I32 (Delta, with the CGCs of the charge-resolved vertex).
// Index convention eps^{0123} = +1 (as in VA_N_NPi).
// Models:
//   0 zero, 1 point: G1 = G1_0, G2 = -G2_0, FA = FA_0, no Q^2 dependence
//   10 Dipole_Delta: G_i(Q^2) = G_i(0) F_V(Q^2), main.tex Eq. (FVND),
//       F_V = (1+Q^2/MV2)^-2 (1+Q^2/(4 MV2))^-1, MV2 = 0.71 GeV^2,
//       G1(0) = G1_0 = 3.07, G2(0) = G2_0 = 1.22 (Tools::G1D, G2D)
//   20 PDG_1520: G1, G2 of p and n from the helicity amplitudes A1/2,
//       A3/2 (keys A12_p, A32_p, A12_n, A32_n; PDG 2024 Breit-Wigner
//       estimates), times the same F_V; see PDG_1520() for the relation
//   30 PL_C5A: FA(Q^2) = FA(0) (1+Q^2/MA^2)^-2 (1+Q^2/(3 MA^2))^-1,
//       MA = MA_D (1.05 GeV), Lalakulich, Paschos, PRD 71 (2005) 074003,
//       arXiv:hep-ph/0501109; FA(0) from the off-diagonal Goldberger-
//       Treiman relation with the pi N R coupling h (model key "hR"):
//       C5A(0) = sqrt(2/3) h (Delta, main.tex Eq. (C5A0)), 2 h (I = 1/2,
//       the W n -> R+ value, by the same W : pi^+- ratio sqrt2 f_pi)
//   31 Fixed_C5A: FA(0) from the key C5A_0 (the W n -> R+ value for I = 1/2,
//       the Delta C5A(0) for I = 3/2; default 1.2, Hernandez et al.), same shape
// eta convention: main.tex writes the Delta couplings with eps^{0123} = -1.
// One eps sits in the pi N R vertex, the G1 and the axial term, none in the
// G2 term, so with eps^{0123} = +1 only the G2 x pi N R product changes
// sign: G2 -> -G2 for the main.tex numbers (models 1, 10). PDG_1520 is
// derived directly in the eps^{0123} = +1 convention.
// To add a model: add an enum entry, a case in ValidateModel(), and
// implement it in Vector() or Axial().
//////////////////////////////////////////////////////////////////////////

  class FF_N_Delta : public FormFactor_Base {
  public:
    enum class Model : int {
      None = 0, Point = 1,
      // vector 10-29
      Dipole_Delta = 10, PDG_1520 = 20,
      // axial 30-39
      PL_C5A = 30, Fixed_C5A = 31
    };
  protected:
    Model GetModel() const { return ModelAs<Model>(); }
    void ValidateModel() const {
      const bool axial(m_fftype==FFtype::FA);
      switch (GetModel()) {
        case Model::None:
        case Model::Point:
          return;
        case Model::Dipole_Delta:
        case Model::PDG_1520:
          if (!axial) return;
          break;
        case Model::PL_C5A:
        case Model::Fixed_C5A:
          if (axial) return;
          break;
      }
      THROW(fatal_error, "Unknown FORM_FACTOR=" + std::to_string(m_ffmodel) +
            " for FF_N_Delta '" + m_name + "'");
    }
  private:
    enum class FFtype { G1, G2, FA };
    FFtype             m_fftype;
    FF_I12_I12_vertex  m_v12;
    FF_I12_I32_vertex  m_v32;
    int    m_twoI;
    bool   m_pos;
    double m_N, m_R, m_s2, m_MV2, m_MA, m_FA0;
    double m_G1p0, m_G2p0, m_G1n0, m_G2n0;

    void   FixMode(const GeneralModel & md);
    void   PDG_1520(const GeneralModel & md);
    double Axial(const double & Q2) const;
    void   Vector(const double & Q2,double & G1p,double & G2p,
                  double & G1n,double & G2n) const;
  public:
    FF_N_Delta(const FF_Parameters & params);
    ~FF_N_Delta() {}
    // default vector (axial) model of resonance kf, for VA_N_NPi; one case
    // per resonance, throws for a kf without one
    static int DefaultModel(const kf_code kf,const bool axial);
    double  FF_Assigner(const double & Q2) const;
    Complex operator()(const ATOOLS::Vec4D_Vector& moms) override;
  };
}

#endif
