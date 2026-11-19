#ifndef AHADIC_Tools_Fragmentation_Norm_H
#define AHADIC_Tools_Fragmentation_Norm_H

#include <string>
#include <vector>

namespace AHADIC {
  // log N, N = int_zmin^zmax dz z^alpha (1-z)^beta exp(-c/z), for all
  // variations at once, c = gamma (kt^2 + M^2)/kT_0^2
  class Fragmentation_Norm {
  private:
    std::vector<double> m_w, m_logz, m_log1mz, m_invz, m_edge;
    mutable std::vector<double> m_e;
    size_t m_nnodes;
    double m_maxdphi, m_grading, m_refrange;
    int    m_maxpanels;

    void BuildNodes();
  public:
    Fragmentation_Norm();
    void SetGrid(const double maxdphi, const double grading,
                 const double refrange, const int maxpanels);
    void SetRange(const double zmin, const double zmax,
                  const double alpha, const double beta,
                  const double cmin, const double cmax);
    double operator()(const double alpha, const double beta,
                      const double c) const;

    // nodes and weights, panel p holds the nodes 8p to 8p+7
    size_t NNodes() const { return m_nnodes; }
    double NodeZ(const size_t i)      const { return 1./m_invz[i]; }
    double NodeW(const size_t i)      const { return m_w[i]; }
    double NodeLogZ(const size_t i)   const { return m_logz[i]; }
    double NodeLog1mZ(const size_t i) const { return m_log1mz[i]; }
    const std::vector<double> & Edges() const { return m_edge; }

    static void CheckResolution(const std::vector<std::vector<double> > & alpha,
                                const std::vector<std::vector<double> > & beta,
                                const std::vector<std::vector<double> > & gamma,
                                const std::vector<double> & kt0);
  };
}

#endif
