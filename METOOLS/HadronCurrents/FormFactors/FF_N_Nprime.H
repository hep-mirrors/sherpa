#ifndef METOOLS_Current_Library_FF_N_Nprime_H
#define METOOLS_Current_Library_FF_N_Nprime_H

#include "METOOLS/HadronCurrents/FormFactors/FormFactor_Base.H"

namespace METOOLS {
  // Boson x nucleon line, fixed from the legs and BOSON in FixMode().
  enum class FF_N_Nprime_vertex {
    gamma_p = 1, gamma_n = 2,
    Z_p     = 11, Z_n    = 12,
    W_pn    = 21,
    unknown = 999
  };

//////////////////////////////////////////////////////////////////////////
// N -> N* (spin 1/2) transition form factors, combined for the boson as
// in FF_N_N (index order m_pi = [resonance, nucleon]):
//   F1prime, F2prime : photon F^N, Z T3 F^V - 2 s_W^2 F^N, W F^V = F^p - F^n,
//                      with F^p (F^n) the p -> R+ (n -> R0) transition (CVC).
//   FAprime          : photon 0, Z T3 F_A, W F_A
//   FPprime          : PCAC, (m_R+m_N)(m_R +- m_N)/(Q^2+m_pi^2) F_A, +- = parity
// F_A (PCAC, derived in the rotated basis of implementation_res.tex):
//   F_A(0) = 2 f_pi F_piNR/(m_R+m_N)  (reduces to g_A for R = N),
//   dipole in MA_R (default 1.0 GeV; approach of Lalakulich, Paschos,
//   Piranishvili, PRD 74 (2006) 014009, arXiv:hep-ph/0602210).
//   F_piNR is read from the model key GPINR, set by VA_N_NPi.
// FORM_FACTOR: 0 zero, 1 point; vector 10 MAID2009_1440, 20 MAID2009_1535;
//   axial 30 PCAC_Dipole.
// To add a model: add an enum entry, a case in ValidateModel(),
// and implement the model in Vector() or Axial().
//////////////////////////////////////////////////////////////////////////

  class FF_N_Nprime : public FormFactor_Base {
  public:
    enum class Model : int {
      // none sets all to 0, pointlike sets F1p=1, F_A=g_A, all else 0
      None = 0, Point = 1,
      // N1440 10-19
      MAID2009_1440 = 10,

      // N1535 20-29
      MAID2009_1535 = 20,

      // axial 30-39
      PCAC_Dipole = 30
    };
  protected:
    Model GetModel() const { return ModelAs<Model>(); }
    void ValidateModel() const {
      const bool axial(m_fftype==FFtype::FAprime || m_fftype==FFtype::FPprime);
      switch (GetModel()) {
        case Model::None:
        case Model::Point:
          return;
        case Model::MAID2009_1440:
        case Model::MAID2009_1535:
          if (!axial) return;
          break;
        case Model::PCAC_Dipole:
          if (axial) return;
          break;
      }
      THROW(fatal_error, "Unknown FORM_FACTOR=" + std::to_string(m_ffmodel) +
            " for FF_N_Nprime '" + m_name + "'");
    }
  private:
    enum class FFtype { F1prime, F2prime, FAprime, FPprime };
    FFtype       m_fftype;
    FF_N_Nprime_vertex m_vertex;
    double      m_N, m_R, m_mpi, m_s2, m_T3, m_FA0, m_MA;
    bool        m_pos;

    void FixMode(const GeneralModel & md);
    double Axial(const double & Q2) const;

    void   MAID2009_1440_p(const double & Q2,double & F1,double & F2) const;
    void   MAID2009_1440_n(const double & Q2,double & F1,double & F2) const;
    void   MAID2009_1535_p(const double & Q2,double & F1,double & F2) const;
    void   MAID2009_1535_n(const double & Q2,double & F1,double & F2) const;

    void   Vector(const double & Q2,double & F1primep,double & F2primep,
                  double & F1primen,double & F2primen) const;
  public:
    FF_N_Nprime(const FF_Parameters & params);
    ~FF_N_Nprime() {}
    double  FF_Assigner(const double & Q2) const;
    void CreateF1F2Histogram() const;
    Complex operator()(const ATOOLS::Vec4D_Vector& moms) override;
  };
}

#endif
