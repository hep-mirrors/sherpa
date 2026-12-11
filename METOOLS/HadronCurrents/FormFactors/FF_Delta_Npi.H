#ifndef METOOLS_Current_Library_FF_Delta_Npi_H
#define METOOLS_Current_Library_FF_Delta_Npi_H

#include "METOOLS/HadronCurrents/FormFactors/FormFactor_Base.H"

namespace METOOLS {
//////////////////////////////////////////////////////////////////////////
// Strong R -> N pi coupling of a spin-3/2 resonance (Delta(1232), N(1520),
// ...), implementation_res.tex Eq. (VertexNDS):
//   Gamma^alpha = +-i I F_piNR h/(f_pi m_R) eps^alpha_{rho sigma delta}
//                 p_pi^rho gamma^sigma p_R^delta g5,
// index order m_pi = [resonance, nucleon], name FpiNR. Returns
//   FpiNR = h F_piNR / (f_pi m_R),
// with h the model key "hR" (Tools::hD for the Delta, from the width
// otherwise, both set by VA_N_NPi) and f_pi = fpi/sqrt2. The isospin factor
// I (I_CG for I = 3/2, c_pi for I = 1/2) is not included: it stays in the
// current, as CPi does for the nucleon (iso_vs_spin.tex). The lineshape
// f_R(s or u) is not included either: VA_N_NPi applies it once per
// diagram (no double counting of the p_R^2 dependence).
// FORM_FACTOR: 0 zero, 1 point (F_piNR = 1, default).
//////////////////////////////////////////////////////////////////////////

  class FF_Delta_Npi : public FormFactor_Base {
  public:
    enum class Model : int { None = 0, Point = 1 };
  protected:
    Model GetModel() const { return ModelAs<Model>(); }
    void ValidateModel() const {
      switch (GetModel()) {
        case Model::None:
        case Model::Point:
          return;
      }
      THROW(fatal_error, "Unknown FORM_FACTOR=" + std::to_string(m_ffmodel) +
            " for FF_Delta_Npi '" + m_name + "'");
    }
  private:
    double m_coupling;
  public:
    FF_Delta_Npi(const FF_Parameters & params);
    ~FF_Delta_Npi() {}
    double  FF_Assigner(const double & x) const;
    Complex operator()(const ATOOLS::Vec4D_Vector& moms) override;
  };
}

#endif
