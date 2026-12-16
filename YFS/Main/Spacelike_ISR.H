#ifndef YFS_Main_Spacelike_ISR_H
#define YFS_Main_Spacelike_ISR_H

#include "ATOOLS/Math/Vector.H"

#include <functional>
#include <vector>

namespace YFS {

  /*
    The ISR set of the spacelike lepton dipole {e_in, e_out} in electron-ion
    running (QED on the lepton line only).

    Inputs are the beam electron p, the parton p_q, and the Born's reduced
    outgoing electron p~' and momentum transfer q = p~ - p~'. The incoming
    electron of the Born, p~, lies along p. The photons are generated in the
    frame of P^ = p + p~', with directions along p (crude density
    1/(1 - beta cos)), the hardest at energy fraction v and the others
    dw/w in [eps, v]. One common scale lambda puts the real outgoing electron
    p' = p - q - K on shell. The hadron side keeps q.
  */
  struct Spacelike_ISR_Result {
    bool ok = false;
    ATOOLS::Vec4D_Vector photons;
    // the photons before the common scale lambda (lab frame), for the
    // one-photon configurations of the beta-bar_1 corrections
    ATOOLS::Vec4D_Vector khat;
    ATOOLS::Vec4D pout;              // the real outgoing electron p'
    double lambda = 0.;
    // |dg/dv| / (2 K.p'), 1/v for one photon collinear to p
    double jacobian = 0.;
    // prod_i S~(p,p')(k_i) zeta_I(k_i) / (gamma_I rho_I(k_i)), the exact over
    // crude eikonal of the ISR set
    double eikonalratio = 1.;
    // gamma_I rho_I(Omega_i) / (k_i^0 in the P^ frame)^2, for re-evaluating
    // the ratio with the final outgoing electron (after the FSR set)
    std::vector<double> crudedens;
    // e^{nbar_I} gamma_I, or gamma_I v^{gamma_I-1} eps^{-gamma_I} times the
    // delta-cut correction below eps (no photons)
    double crude = 0.;
    // the product of the three, per dv. The form factor e^Y is not in it.
    double weight = 0.;
  };

  class Spacelike_ISR {
  public:
    typedef std::function<double()> Random;

    //! nbarwarnings (not owned, may be null): the caller's count of the
    //! out-of-range nbar reports, at most five are printed
    Spacelike_ISR(double alpha, double eps, double deltacut, Random ran,
                  int *nbarwarnings = nullptr);

    // The Born's incoming electron: along p, on shell with p's mass, and
    // (p~ + p_q)^2 = sphat. Returns false when no such momentum exists.
    static bool ReducedIncoming(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &pq,
                                double sphat, ATOOLS::Vec4D &ptin);
    // |dg/dv| with g(v) = (p~(v) - q)^2 and v = 1 - sphat/spdf
    static double DgDv(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &ptin,
                       const ATOOLS::Vec4D &ptout, const ATOOLS::Vec4D &pq,
                       double spdf);
    // the root of (p - q - lambda K^)^2 = m^2 that goes to 0 with K^,
    // negative when there is none
    static double Lambda(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &q,
                         const ATOOLS::Vec4D &khat);
    /*
      The ISR-set map for ONE photon khat: lambda from the on-shell
      condition, k = lambda khat, p' = p - q - k. False if there is no
      physical solution.
    */
    static bool SinglePhoton(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &q,
                             const ATOOLS::Vec4D &khat, ATOOLS::Vec4D &k,
                             ATOOLS::Vec4D &pout);
    /*
      a.k for an on-shell a and a photon k, stable near the collinear limit:
        a.k = k^0 (a^0 - |a| cos) = k^0 [m^2/(a^0 + |a|) + |a| |a^ - k^|^2/2].
      The naive a^0 k^0 - a.k loses digits as (E/m)^2 inside the dead cone.
    */
    static double PhotonDot(const ATOOLS::Vec4D &a, const ATOOLS::Vec4D &k);
    /*
      -(a/(a.k) - b/(b.k))^2, the eikonal without alpha/4pi^2. J.k = 0 and k
      is null, so -J^2 = |J_perp|^2, with J_perp the 3-vector part of J
      transverse to k in any frame. This has no cancellation in the dead cone.
      The naive -J^2 cancels as 1/u^2 for a photon at u (m/E) from a or b.
    */
    static double Eikonal(const ATOOLS::Vec4D &k, const ATOOLS::Vec4D &a,
                          const ATOOLS::Vec4D &b);
    // zeta_I = p'.k / (p.k + p'.k)
    static double IsrFraction(const ATOOLS::Vec4D &k, const ATOOLS::Vec4D &p,
                              const ATOOLS::Vec4D &pout);

    /*
      prod_i (alpha/4pi^2) S(p, pout)(k_i) zeta(k_i) / crudedens_i, with
      zeta = zeta_I for the ISR set and 1 - zeta_I for the FSR set. The
      partition fraction always uses the real p and pout.
    */
    enum class set { isr, fsr };
    static double EikonalRatio(const ATOOLS::Vec4D_Vector &photons,
                               const std::vector<double> &crudedens,
                               const ATOOLS::Vec4D &p,
                               const ATOOLS::Vec4D &pout, double alpha,
                               set which);

    /*
      The soft-region frame shift of the form factor. The ISR set cuts photon
      energies at Emin in the frame uI, the FSR set at Emin in the frame uF.
      The soft real exponent is then B~(Emin in uI) plus
        Delta = Int dOmega_F (alpha/4pi^2) (-J(n)^2) (1 - zeta_I(n)) ln(n.uI),
      with n = (1, n^) null in the uF frame, so n.uF = 1. Delta is
      independent of Emin. The grid is Gauss-Legendre in ln(1 - beta' cos)
      about pout, times nphi points in phi.
    */
    static double SoftFrameShift(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &pout,
                                 const ATOOLS::Vec4D &uI, const ATOOLS::Vec4D &uF,
                                 double alpha, int nt = 64, int nphi = 32);

    // The crude gamma of the ISR set, (alpha/2pi) N (1 + beta^2) with
    // N = ln((1+beta)/(1-beta))/beta, beta of p in the P^ frame
    double GammaI(const ATOOLS::Vec4D &p, const ATOOLS::Vec4D &ptout) const;

    Spacelike_ISR_Result Generate(const ATOOLS::Vec4D &p,
                                  const ATOOLS::Vec4D &pq,
                                  const ATOOLS::Vec4D &ptin,
                                  const ATOOLS::Vec4D &ptout,
                                  double v, double spdf) const;

  private:
    double m_alpha, m_eps, m_deltacut;
    Random m_ran;
    int *p_nbarwarnings;

    int    NPhotons(double nbar) const;
    double SampleDel1(double beta) const;
  };

}

#endif
