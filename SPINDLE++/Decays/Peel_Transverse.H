#ifndef SPINDLE_Decays_Peel_Transverse_H
#define SPINDLE_Decays_Peel_Transverse_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include "ATOOLS/Math/Vector.H"

namespace SPINDLE {
  /*!
    The transverse momentum of a peel (peel_kt 1), in the cluster's rest
    frame with the peeling end along n.

    For the two-step peel (peel_z 1 or 2) the hadron's fraction
    z_h = s(1 - zeta) is drawn first, as at kT = 0; zeta = z z_g is then
    unfolded into the gluon's fraction z_g of the end's light-cone momentum
    and the remainder daughter's fraction z of the gluon's, z_g above its
    cut z_c (0 for peel_z 2, where the cut is on zeta).  The emission and the split each
    get a kT from the formation measure dk^2/(k^2 + a), with
    a = z_g^2 m_e^2 + z_g(1-z_g) t_0 for the emission off an end of mass m_e
    and a = m_x^2 + z(1-z) t_0 for the split, both below GLUON_KT2MAX.  The
    emission's azimuth is flat; the end's spin gives the gluon its circular
    and linear polarisation (Emission_Polarisation), and the split's azimuth
    follows the polarised kernels' cos 2 phi against that linear axis
    (Pair_Kernel).  The hadron, the end's remnant with the partner, takes
    k = k_s - z k_g, the remainder -k.

    At fixed z_h the remainder reaches R exactly when
    k^2 <= (1 - z_h)(z_h M^2 - m_h^2) - z_h R^2, the kinematic ceiling.  The
    emission's kT is drawn below that ceiling over z^2, the split's below
    (k_max + z k_g)^2, and a draw whose net k exceeds the ceiling is drawn
    again; after fission_trials failures the peel is made at k = 0, with
    the spins of the peel at kT = 0.

    With peel_z 0 there is no gluon: one kT at z_h from the split's measure,
    below the ceiling, at a flat azimuth.
  */
  class Peel_Transverse {
  public:
    //! what a peel has fixed before its transverse momentum
    struct Peel {
      //! the end's axis in the cluster's rest frame
      ATOOLS::Vec3D n;
      //! cluster mass, end's e+ and share s, hadron's z, hadron mass,
      //! remainder floor R, the gluon's cut, popped and end masses
      double M, eplus, s, zh, mh, R, zc, mx, me;
      ATOOLS::Flavour popped;
    };
    //! the partons of a peel, in the cluster's rest frame until ToLab
    struct Partons {
      //! the end after the emission, the gluon, the partner that goes into
      //! the hadron, the daughter that stays in the remainder
      ATOOLS::Vec4D pe, pg, pa, pb;
      //! the hadron's transverse momentum, always in the rest frame
      ATOOLS::Vec3D k;
      //! fractions, the two kT^2, the gluon's circular and linear degree,
      //! the split's azimuth against the linear axis
      double zg, z, kg2, ks2, circ, lin, dphi;
      //! the end's final helicity (twice), 3 if it has none
      int fnew;
      //! true if a two-step chain with momenta was drawn
      bool chain;
      Partons();
    };
  private:
    double m_t0, m_kt2max, m_pair3p0kt2;
    int    m_zmode, m_pairmodel, m_trials;
    bool   m_entangle;

    /*!
      kT^2 from dk^2/(k^2 + a) up to min(U, GLUON_KT2MAX); 0 if the range is
      empty.
    */
    double DrawKT2(const double & a,const double & U) const;

    /*!
      The daughter's fraction z of the gluon at fixed zeta: z^2 + (1-z)^2
      between zeta and min(1, zeta/z_c), so that z_g = zeta/z.
    */
    static double DrawZ(const double & zeta,const double & zc);

    /*!
      The momentum with light-cone plus component pp along n, transverse
      part kt and mass squared m2.
    */
    static ATOOLS::Vec4D LightCone(const double & pp,const ATOOLS::Vec3D & kt,
                                   const double & m2,const ATOOLS::Vec3D & n);

    //! two unit vectors spanning the plane transverse to n
    static void Frame(const ATOOLS::Vec3D & n,ATOOLS::Vec3D & e1,
                      ATOOLS::Vec3D & e2);

    /*!
      The polarised split's weight, summed over the pair's helicities, at
      cos 2 phi between the partner's kT and the gluon's linear axis.
    */
    static double SplitWeight(const int & s2,const Partons & pp,
                              const double & mx2,const double & c2);

    /*!
      The split's azimuth from the linear axis: hit-or-miss against the
      larger of the weights at cos 2 phi = +-1; flat without linear
      polarisation or for a pair the kernels do not cover.
    */
    double DrawDphi(const Peel & p,const Partons & pp) const;

    /*!
      The gluon's polarisation from the end's spin, the momenta pe and pg
      set: circ, lin, fnew, and the linear axis's azimuth around n.
    */
    double Polarise(const Proto_Particle * end,const Peel & p,
                    const ATOOLS::Vec3D & e1,const ATOOLS::Vec3D & e2,
                    Partons & pp) const;

    /*!
      One two-step draw at fixed z_g and z: true if its net k is below the
      ceiling, with every momentum set.
    */
    bool Trial(const Proto_Particle * end,const Peel & p,const double & kmax2,
               Partons & pp) const;

    //! the single kT of peel_z 0
    bool Single(const Peel & p,const double & kmax2,Partons & pp) const;
  public:
    Peel_Transverse();

    //! reads the measure, the pair-spin settings and the trials
    void Init();

    /*!
      The largest k^2 at which the remainder still reaches R at fixed z_h.
    */
    static double KT2Max(const Peel & p);

    /*!
      The transverse momentum and, for the two-step peel, its partons.
      False, with k = 0 and no chain, if no draw fits.
    */
    bool Draw(const Proto_Particle * end,const Peel & p,Partons & pp) const;

    //! the partons boosted from the rest frame of P to the event frame
    static void ToLab(const ATOOLS::Vec4D & P,Partons & pp);

    /*!
      The spins of the chain, the partons in the event frame: the end's
      final helicity, the gluon's polarisation, and the pair x (into the
      hadron) and daughter linked or polarised as in formation
      (pair_spin_model, pair_entanglement).
    */
    void Prepare(Proto_Particle * end,Proto_Particle * gluon,Proto_Particle * x,
                 Proto_Particle * daughter,const Partons & pp) const;
  };
}
#endif
