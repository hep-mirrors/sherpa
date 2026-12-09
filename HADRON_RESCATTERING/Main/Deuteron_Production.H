// HADRON_RESCATTERING/Main/Deuteron_Production.H
#ifndef DEUTERON_COALESCENCE_H
#define DEUTERON_COALESCENCE_H

#include "ATOOLS/Phys/Particle.H"
#include "ATOOLS/Phys/Blob.H"
#include "ATOOLS/Phys/Flavour.H"
#include "HADRON_RESCATTERING/XSecs/BaryonBaryon.H"
#include <string>
#include <vector>

namespace HADRON_RESCATTERING {

  // The deuteron formation models.  k = |p_p - p_n| in the pair rest frame,
  // b = impact parameter of the pair (see ImpactParameter2).
  //
  // HardDisk: P = theta(p_coal - k) theta(b_coal - b)  (no b condition for
  //   b_coal <= 0).  Coalescence: S.T. Butler, C.A. Pearson, Phys. Rev. 129
  //   (1963) 836; A. Schwarzschild, C. Zupancic, Phys. Rev. 129 (1963) 854;
  //   with the momentum condition as in L.A. Dal, A.R. Raklev,
  //   arXiv:1504.07242, Eq. (1), and the spatial condition as the
  //   Delta p + Delta r model of M. Di Mauro et al., arXiv:2603.19352, Eqs. (5), (6).
  //
  // GaussianWigner: P = exp(-b^2/(2 sigma^2)) exp(-q^2 delta^2/2), q = k/2.
  //   The Wigner function of a Gaussian deuteron wave function,
  //   D(r,q) = 8 exp(-r^2/d^2) exp(-q^2 d^2), used as an acceptance weight per
  //   pair: M. Di Mauro, N. Fornengo, A. Jueid, R. Ruiz de Austri, F. Bellini,
  //   arXiv:2411.04815, Eqs. (S5), (S7); M. Di Mauro, J. Koechler, L. Stefanuto,
  //   F. Bellini, F. Donato, N. Fornengo, arXiv:2603.19352, Eqs. (17), (19).
  //   The normalisation N of Eq. (19) is 1, so that 0 <= P <= 1.  Eq. (17)
  //   with the deuteron size d is the case sigma = d/sqrt(2), delta = d sqrt(2).
  //   Our choice: the separation r of the papers is replaced by the impact
  //   parameter b, which does not depend on the production times.
  //
  // CrossSectionModel: P_i = sigma_i(k)/sigma_0, L.A. Dal, A.R. Raklev,
  //   arXiv:1504.07242.
  enum class CoalescenceModel { HardDisk, GaussianWigner, CrossSectionModel };

  // Deuteron formation channels of Table I in arXiv:1504.07242, written for
  // nucleons; for antinucleon pairs all final state flavours are conjugated.
  enum class Deuteron_Channel {
    pn_dgamma, pn_dpi0, pp_dpiplus, nn_dpiminus,
    pn_dpi0pi0, pn_dpipluspiminus, pp_dpipluspi0, nn_dpiminuspi0,
    none
  };

  struct Channel_Probability {
    Deuteron_Channel channel;
    double           sigma;  // in microbarn
    double           prob;   // P = sigma/sigma_0
  };

  class Deuteron_Coalescence {
  private:
    double           m_b_coal;       // HardDisk, fm
    double           m_p_coal;       // HardDisk, GeV
    double           m_sigma;        // GaussianWigner, spatial width, fm
    double           m_delta;        // GaussianWigner, momentum width, fm
    double           m_inv_sigma0;   // 1/sigma_0 in 1/barn
    CoalescenceModel m_model;
    BaryonBaryon     m_bb;           // for cross section model

    double Sigma(const Deuteron_Channel & channel,
		 ATOOLS::Particle * A,ATOOLS::Particle * B);
    double Threshold(const Deuteron_Channel & channel) const;
    void   Isotropic(const double & p,ATOOLS::Vec3D & dir) const;
    void   TwoBody(const ATOOLS::Vec4D & P,const double & m1,const double & m2,
		   ATOOLS::Vec4D & p1,ATOOLS::Vec4D & p2) const;
  public:
    Deuteron_Coalescence(double b_coal, double p_coal, double sigma, double delta,
			 double inv_sigma0, CoalescenceModel model);

    // k = |p_A - p_B| in the pair c.m. frame [GeV]
    static double K(const ATOOLS::Vec4D & pA,const ATOOLS::Vec4D & pB);
    // squared impact parameter [fm^2] of the straight trajectories of A and B
    // in their c.m. frame: separation transverse to the relative momentum
    static double ImpactParameter2(ATOOLS::Particle * A,ATOOLS::Particle * B);
    static std::string Name(const Deuteron_Channel & channel);
    static std::vector<Deuteron_Channel> Channels();
    // Flavours of the final state, deuteron first, conjugated if anti.
    static std::vector<ATOOLS::Flavour> Products(const Deuteron_Channel & channel,
						 const bool & anti);
    // Returns 0 if A and B are not a (anti)nucleon pair, else 1 for nucleons
    // and -1 for antinucleons.
    static int PairType(ATOOLS::Particle * A,ATOOLS::Particle * B);
    static bool Matches(const Deuteron_Channel & channel,
			ATOOLS::Particle * A,ATOOLS::Particle * B);

    // Cross section model: sigma and P for all channels open for this pair.
    // For the HardDisk/GaussianWigner models only pn -> d gamma is open.
    std::vector<Channel_Probability> Probabilities(ATOOLS::Particle * A,
						   ATOOLS::Particle * B,
						   const double & b2_fm2=0.);
    // Paper's prescription: one random number per channel; if more than one
    // channel succeeds, select by relative cross section.
    Deuteron_Channel SelectChannel(ATOOLS::Particle * A,ATOOLS::Particle * B,
				   const double & b2_fm2=0.);
    // Final state momenta (lab frame) in the order of Products(); false if
    // the channel is kinematically closed.
    bool FinalState(const Deuteron_Channel & channel,
		    const ATOOLS::Vec4D & pA,const ATOOLS::Vec4D & pB,
		    std::vector<ATOOLS::Vec4D> & moms) const;
    ATOOLS::Blob * BuildBlob(const Deuteron_Channel & channel,
			     ATOOLS::Particle * A,ATOOLS::Particle * B);
    ATOOLS::Blob * operator()(ATOOLS::Particle* A,
			      ATOOLS::Particle* B,
			      const double& b2_fm2=0.);

    // sigma(k) of every channel of the cross-section model, written into
    // <dir>/sigma_k_<channel>.dat (DEUTERON_FORMATION:WRITE_CROSS_SECTIONS)
    void WriteCrossSections(const std::string & dir);

    inline const double & InvSigma0() const { return m_inv_sigma0; }
    inline const double & GaussSigma() const { return m_sigma; }
    inline const double & GaussDelta() const { return m_delta; }
    inline const CoalescenceModel & Model() const { return m_model; }
  };
}
#endif
