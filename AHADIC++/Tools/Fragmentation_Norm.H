#ifndef AHADIC_Tools_Fragmentation_Norm_H
#define AHADIC_Tools_Fragmentation_Norm_H

#include <string>
#include <vector>

namespace AHADIC {
  // Normalisation of the cluster fragmentation function
  //   f(z) = z^alpha (1-z)^beta exp(-c/z),  N = int_zmin^zmax dz f(z),
  // with c = gamma (kt^2 + M^2)/kT_0^2, see Z_Pair_Selector::Exponent.  The reweighting of a
  // cluster splitting needs the density f/N of the drawn z for every
  // variation, i.e. log N for all of them on the same interval.
  //
  // N has no closed form and f can be very peaked: exp(-c/z) cuts it off
  // below z ~ c, and a variation of gamma or kT_0 moves this edge.  log N is
  // therefore a Gauss-Legendre sum with 8 nodes per panel, on panels shared
  // by all variations of one splitting:
  //  - a base grid geometric in z up to the centre of [zmin,zmax] and in 1-z
  //    beyond it, which resolves z^alpha and (1-z)^beta;
  //  - if exp(-c/z) of the most peaked variation (largest |c|) changes too
  //    much across a panel, extra edges equidistant in u = 1/z, where
  //    exp(-c/z) is a plain exponential, with steps growing away from its
  //    peak until the least peaked variation has died away.
  // The sum is taken in log space, so no variation underflows.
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
    // largest change of c/z across a panel, growth of the refinement steps,
    // reach of the refinement in units of 1/c, maximal number of panels
    void SetGrid(const double maxdphi, const double grading,
                 const double refrange, const int maxpanels);
    // nodes on [zmin,zmax]: alpha, beta of the most peaked variation and the
    // range of |c| over all variations decide where they go
    void SetRange(const double zmin, const double zmax,
                  const double alpha, const double beta,
                  const double cmin, const double cmax);
    // log N of one variation on the nodes of the last SetRange
    double operator()(const double alpha, const double beta,
                      const double c) const;

    // nodes and weights, panel p holds the nodes 8p to 8p+7
    size_t NNodes() const { return m_nnodes; }
    double NodeZ(const size_t i)      const { return 1./m_invz[i]; }
    double NodeW(const size_t i)      const { return m_w[i]; }
    double NodeLogZ(const size_t i)   const { return m_logz[i]; }
    double NodeLog1mZ(const size_t i) const { return m_log1mz[i]; }
    const std::vector<double> & Edges() const { return m_edge; }

    // compares the nodes with a much finer grid over the reach of the cluster
    // splitting, for the variations of the cluster types L, H, D, B, and
    // warns if log(N_var/N_nom) is off by more than 1e-3 anywhere
    static void CheckResolution(const std::vector<std::vector<double> > & alpha,
                                const std::vector<std::vector<double> > & beta,
                                const std::vector<std::vector<double> > & gamma,
                                const std::vector<double> & kt0);
  };
}

#endif
