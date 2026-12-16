#ifndef YFS_Main_Spacelike_FSR_H
#define YFS_Main_Spacelike_FSR_H

#include "ATOOLS/Math/Vector.H"

#include <functional>
#include <vector>

namespace YFS {

  /*
    The FSR set of the spacelike lepton dipole {e_in, e_out} in electron-ion
    running.

    The outgoing electron e' (after the ISR set) and the hadronic system X
    form a pair with total momentum Q, which the FSR set keeps. The photons
    are generated in the rest frame F' of the final pair, along the pair
    axis, which is the direction of e' in the Q frame:
    - crude density 1/(1 - beta cos) per photon;
    - energies yhat^0 in [eps, 1] with dy/y, in units of sqrt(Q^2)/2.
    One scaling (the YFS3 construction) gives (P' + K)^2 = Q^2 with P' at
    rest. The pair is built along the axis in F', and pair plus photons is
    boosted onto Q. X recoils as one massive system: its constituents are
    boosted from its old rest frame to its new one.
  */
  struct Spacelike_FSR_Result {
    bool ok = false;
    ATOOLS::Vec4D_Vector photons;
    ATOOLS::Vec4D pout;                // the final outgoing electron
    ATOOLS::Vec4D_Vector hadrons;      // the recoiled hadronic system
    // the dimensionless photons in F' (axis along z), for the one-photon
    // configurations of the beta-bar_1 corrections
    ATOOLS::Vec4D_Vector yhat;
    // gamma_F rho_F(Omega_i) / (k_i^0 in Q)^2
    std::vector<double> crudedens;
    double sprime = 0.;                // (e' + X)^2 after emission
    // PhotonMeasure times the pair phase-space ratio rho2(s')/rho2(Q^2)
    double jacobian = 1.;
    // prod S~(p,p')(k_i) (k_i^0 in Q)^2 zeta_F / (gamma_F rho_F(Omega_i))
    double eikonalratio = 1.;
    double crude = 1.;                 // e^{nbar_F}
    double weight = 0.;
  };

  class Spacelike_FSR {
  public:
    typedef std::function<double()> Random;

    //! nbarwarnings (not owned, may be null): the caller's count of the
    //! out-of-range nbar reports, at most five are printed
    Spacelike_FSR(double alpha, double eps, Random ran, int *nbarwarnings = nullptr);

    /*
      The scaling of the dimensionless photons yhat (energy units of
      sqrt(s)/2, in F'). Returns k = c yhat in GeV in F' and sets s' and
      1 + D = (4 - 2a)/(4 - 4a + b), with a = sum yhat^0 and
      b = (sum yhat)^2. 1 + D is the Jacobian of prod d3k/k^0 against
      c^{2n} prod d3yhat/yhat^0. Returns an empty vector if a >= 1.
    */
    static ATOOLS::Vec4D_Vector ScalePhotons(const ATOOLS::Vec4D_Vector &yhat,
                                             double s, double &sprime,
                                             double &onePlusD);
    /*
      The photons in the Q frame (axis along z, before the rotation onto the
      Born direction): the scaling into F', then the boost from F' (where
      T = P' + K) to the T rest frame. Empty if the scaling fails.
    */
    static ATOOLS::Vec4D_Vector QFramePhotons(const ATOOLS::Vec4D_Vector &yhat,
                                              double s, double &sprime);
    /*
      det(d k_Q / d yhat) prod (yhat^0 / k_Q^0)^3, by central differences.
      The target measure prod d3k/k^0 lives in the fixed Q frame. The boost
      F' -> Q depends on K, so 1 + D alone is not the Jacobian. Then
        prod d3k_Q/k_Q^0 = PhotonMeasure prod (k_Q^0)^2 dyhat/yhat dOmega.
      It is 1 for one photon, whose Q-frame energy is yhat^0 sqrt(s)/2.
    */
    static double PhotonMeasure(const ATOOLS::Vec4D_Vector &yhat, double s);
    /*
      The pair (e', X) rebuilt on shell with the total Qnew. e' keeps its
      direction in the pair rest frame, and X's constituents are boosted
      from the old X rest frame to the new one. This is used for the
      unresolved ISR below the cut, whose energy goes to the final state
      rather than to a photon. Returns false if Qnew is below threshold.
    */
    static bool RecoilPair(const ATOOLS::Vec4D &pout,
                           const ATOOLS::Vec4D_Vector &hadrons,
                           const ATOOLS::Vec4D &Qnew, ATOOLS::Vec4D &poutnew,
                           ATOOLS::Vec4D_Vector &hadronsnew);
    /*
      The FSR-set map, deterministic: the photons yhat (dimensionless, F'
      frame, axis along z) on the pair (pout, hadrons). Fills the photons,
      the final e' and the recoiled hadrons in the lab, and s'. False below
      threshold or if the scaling fails.
    */
    static bool Map(const ATOOLS::Vec4D &pout, const ATOOLS::Vec4D_Vector &hadrons,
                    const ATOOLS::Vec4D_Vector &yhat, ATOOLS::Vec4D_Vector &photons,
                    ATOOLS::Vec4D &poutnew, ATOOLS::Vec4D_Vector &hadronsnew,
                    double &sprime);
    // lambda^1/2(s, m1^2, m2^2)/s
    static double PairPhaseSpace(double s, double m12, double m22);

    Spacelike_FSR_Result Generate(const ATOOLS::Vec4D &p,
                                  const ATOOLS::Vec4D &pout,
                                  const ATOOLS::Vec4D_Vector &hadrons) const;

  private:
    double m_alpha, m_eps;
    Random m_ran;
    int *p_nbarwarnings;

    int NPhotons(double nbar) const;
  };

}

#endif
