#ifndef SPINDLE_Tools_Angular_Momentum_H
#define SPINDLE_Tools_Angular_Momentum_H

#include "ATOOLS/Math/Vector.H"
#include <vector>
#include <cstddef>

namespace SPINDLE {
  /*!
    Orbital angular momentum of a two-parton singlet: the invariant
    |b_perp x p*|, the triad (bhat_perp, phat*, Lhat), and the closed-form
    partial-wave probabilities Prob(l) and Prob(m|l) of a Gaussian packet.
    Everything is accumulated in logs, so l up to l_max is computable; a
    truncated or out-of-range cluster is flagged.  One per cluster; the
    log-m table and l_max are static.
  */
  class Angular_Momentum {
  private:
    /*!
      Static, kinematics-independent m-factor, stored as its logarithm:

        log{ [(l-|m|)!/(l+|m|)!] [P_l^{|m|}(0)]^2 }

      A log because the two pieces overflow and underflow in opposite
      directions long before their product does: at l = |m| = 100,
      (2|m|-1)!! ~ 1e187 and (l-|m|)!/(l+|m|)! ~ 1e-375, while the entry is
      0.0563.

      Symmetric under m -> -m and zero unless l+|m| is even, so only the
      triangular half is stored: entry i of row l is |m| = l-2i, i = 0..l/2.
      L^2/4 doubles instead of 2L^2; for l_max = 100 the whole table is 21 kB,
      built by Init().
    */
    static std::vector<std::vector<double> > s_logmtable;
    static size_t s_lmax;                   //!< hard cap on l, = l_max
    static bool   s_init;
    //! log{ [(l-|m|)!/(l+|m|)!] [P_l^{|m|}(0)]^2 }, closed form, O(1)
    static double LogMFactor(const size_t & l,const size_t & am);
    //! log(0), and the rescaling step of the recurrences, as logs
    static const double s_logzero, s_logscale;
    //! log of the double factorial n!!, n >= -1 (0 for n = -1 and 0)
    static double LnDFac(const int & n);
    //! log of itilde_l(y) = i_l(y)/y^l by its series, run to convergence
    static double LogItilde(const size_t & l,const double & y);
    //! log itilde_l(y), l = 0..lmax, for large y from the finite form
    static void   LogItildeLarge(const size_t & lmax,const double & y,
                                 std::vector<double> & out);
    //! log itilde_l(y), l = 0..lmax, by the downward ratio recurrence
    static void   LogItildeAll(const size_t & lmax,const double & y,
                               std::vector<double> & out);

    ATOOLS::Vec4D m_P;                // p0 + p1, the pair momentum
    ATOOLS::Vec3D m_e1, m_e2, m_e3;   // bhat_perp, phat*, Lhat
    double m_b, m_bpar, m_p, m_sigma; // |b_perp|, b along p*, |p*|, width
    double m_v, m_w, m_eta, m_lbar;
    bool   m_geometry;                //!< SetGeometry succeeded
    bool   m_valid;                   //!< ... and SetWidth built Prob(l)

    std::vector<double> m_Pl;         // Prob(l), l = 0 .. m_lmax, normalised
    size_t m_lmax;
    bool   m_truncated;               //!< the cap bit, not the eps criterion
    //! v beyond s_vmax: Prob(l) is not computable in double precision
    bool   m_beyond;
    //! the largest v for which log Prob(l) keeps its precision
    static const double s_vmax;

    double AccumulateWaves(const size_t & lcap,const double & eps);
    void   SetTriad(ATOOLS::Vec3D bv);
    void ComputeWaves(const double & eps=1.e-4);

  public:
    Angular_Momentum();
    //! read l_max and build the static m-table, once per run
    static void   Init();
    static size_t LMax() { return s_lmax; }
    //! Prob(m|l) numerator factor, exp of the stored log.  |m| <= l <= LMax.
    static double MFactor(const size_t & l,const int & m);

    /*!
      Step 1, geometry only: boost to the pair rest frame, form b_perp and p*,
      build the triad e1, e2, e3 and lbar = b p*.  None of this depends on the
      wavepacket width, so a caller whose width is a function of b and p*
      calls this first, reads BPerp and PStar, and only then calls SetWidth.
      False if degenerate, i.e. M^2 <= 0 or p* = 0: there is then no
      direction to quantise anything on.  b_perp = 0 is not degenerate: e1 is
      then any direction perpendicular to p*, and BPerp returns 0.  dcm, if
      given, shifts the relative coordinate by that rest-frame vector before
      b_perp is formed: the classical part of a mixed packet, see Cluster_Spin.
    */
    bool SetGeometry(const ATOOLS::Vec4D & x1,const ATOOLS::Vec4D & p1,
                     const ATOOLS::Vec4D & x2,const ATOOLS::Vec4D & p2,
                     const ATOOLS::Vec3D & dcm=ATOOLS::Vec3D(0.,0.,0.));
    /*!
      Step 2: with the geometry in place, fix the width sigma, form v, w and
      eta, and build the l distribution.  This is the only place it is
      computed, so the truncation counters of Summary see each cluster
      exactly once and with the width it is actually given.  False if
      SetGeometry failed, or if sigma <= 0.
    */
    bool SetWidth(const double & sigma);
    /*!
      Step 2 in the zero-width limit at b = 0, where A and B both vanish and
      Prob(l) collapses onto l = 0.  Used when the width prescription returns
      no width for a centred packet, e.g. sigma^2 = b/2p* at b = 0.
    */
    bool SetSWave();
    //! Both steps in one call, for a width that does not depend on (b, p*).
    bool Init(const ATOOLS::Vec4D & x1,const ATOOLS::Vec4D & p1,
              const ATOOLS::Vec4D & x2,const ATOOLS::Vec4D & p2,
              const double & sigma);

    //! from Prob(l)
    size_t SampleL() const;

    /*!
      l from Prob(l) restricted to l <= lcap and renormalised there; lcap
      itself if the restricted distribution has no weight.
    */
    size_t SampleL(const size_t & lcap) const;
    //! from Prob(m|l), l+m even
    int    SampleM(const size_t & l) const;
    /*!
      Prob(m|l), normalised, for m = -l, -l+2, ..., l: entry i is m = -l + 2i.
      A single m = l when the packet is fully aligned, m = 0 for l = 0 or l
      beyond l_max.
    */
    std::vector<double> MWeights(const size_t & l) const;
    const std::vector<double> & Waves() const { return m_Pl; }

    double Sigma() const { return m_sigma; }
    //! |b_perp|, 1/GeV
    double BPerp() const { return m_b; }
    //! the part of b along p*, from a mixed packet's classical shift
    double BPar()  const { return m_bpar; }
    //! |p*|, GeV
    double PStar() const { return m_p; }
    //! b p / hbar
    double LBar()  const { return m_lbar; }
    double V()     const { return m_v; }
    double W()     const { return m_w; }
    double Eta()   const { return m_eta; }
    //! <l(l+1)> = lbar^2 + 2v, the exact mean of the packet
    double L2Exp() const { return m_lbar*m_lbar + 2.*m_v; }
    //! true if Prob(l) still had weight above l_max and had to be renormalised
    bool   Truncated() const { return m_truncated; }
    //! true if the geometry was beyond s_vmax and the cluster got l = 0
    bool   Beyond()    const { return m_beyond; }
    bool   Valid()     const { return m_valid; }
    const ATOOLS::Vec3D & E1() const { return m_e1; }
    const ATOOLS::Vec3D & E2() const { return m_e2; }
    //! the pair's total momentum, which defines the cluster rest frame
    const ATOOLS::Vec4D & PairMomentum() const { return m_P; }
    //! the quantisation axis, Lhat
    const ATOOLS::Vec3D & E3() const { return m_e3; }
  };
}
#endif
