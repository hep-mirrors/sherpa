#ifndef AHADIC_Tools_Z_Pair_Selector_H
#define AHADIC_Tools_Z_Pair_Selector_H

#include "AHADIC++/Tools/Fragmentation_Norm.H"
#include "ATOOLS/Math/MathTools.H"
#include <utility>
#include <vector>

namespace AHADIC {
  // allowed (z0,z1) of a cluster splitting, both new clusters above their
  // lightest decay:  z0 (1-z1) >= a0,  z1 (1-z0) >= a1,
  // a_k = (m_dec,k^2 + 2 kt^2)/Q^2, and zmin_k <= z_k <= zmax_k.
  // (z0,z1) ~ f0 f1 is drawn by accept/reject, f = z^alpha (1-z)^beta exp(-c/z)
  // Pz: probability that independent z0 ~ f0 and z1 ~ f1 end up in the
  // region, the pair weight of the reweighting needs it
  class Z_Pair_Selector {
  private:
    double m_Q2, m_kt2, m_mdec2[2], m_zmin[2], m_zmax[2], m_a[2];
    double m_lo[2], m_hi[2];
    bool   m_live[2], m_giveup;

    std::vector<double> m_edge[2], m_lmax[2], m_fmax[2];
    std::vector<double> m_lz, m_newedge, m_newlz, m_cellsum;
    std::vector<std::pair<size_t,size_t> > m_cells;

    Fragmentation_Norm m_norm;
    double m_glx[4], m_glw[4];
    std::vector<double> m_E, m_cum, m_lognorm0, m_F1, m_sum;
    std::vector<std::pair<double,size_t> > m_ends;

    void Envelope(const int k, const double lo, const double hi,
                  const double alpha, const double beta, const double c);
    void SetNodes(const int k, const double lo, const double hi,
                  const std::vector<double> * alpha,
                  const std::vector<double> * beta,
                  const std::vector<double> * c);
  public:
    Z_Pair_Selector();

    // c = gamma scale/kT_0^2, zero for |gamma| <= 5e-3
    static double Exponent(const double gamma, const double kt02,
                           const double scale);
    // position of the maximum of f on [zmin,zmax]
    static double Peak(const double alpha, const double beta, const double c,
                       const double zmin, const double zmax);

    void SetRegion(const double Q2, const double kt2, const double * mdec2,
                   const double * zmin, const double * zmax);

    // range of z_i that leaves an allowed z_j
    bool   Live(const int i)  const { return m_live[i]; }
    double Lower(const int i) const { return m_lo[i]; }
    double Upper(const int i) const { return m_hi[i]; }
    // range of z_j for a given z_i
    double Lower(const int j, const double zi) const {
      return ATOOLS::Max(m_zmin[j],m_a[j]/(1.-zi));
    }
    double Upper(const int j, const double zi) const {
      return ATOOLS::Min(m_zmax[j],1.-m_a[1-j]/zi);
    }
    bool Allowed(const double z0, const double z1) const {
      return !(z0*(1.-z1)*m_Q2-m_kt2<m_mdec2[0]+m_kt2 ||
               z1*(1.-z0)*m_Q2-m_kt2<m_mdec2[1]+m_kt2);
    }

    // (z0,z1) ~ f0 f1 on the region, false if there is none
    bool operator()(const double * alpha, const double * beta,
                    const double * c, double * z);
    bool GaveUp() const { return m_giveup; }

    // Pz for all variations n, f_k from alpha[k][n], beta[k][n], c[k][n]
    void Pz(const std::vector<double> * alpha,
            const std::vector<double> * beta,
            const std::vector<double> * c, std::vector<double> & pz);
  };
}

#endif
