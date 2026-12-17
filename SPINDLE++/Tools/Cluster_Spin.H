#ifndef SPINDLE_Tools_Cluster_Spin_H
#define SPINDLE_Tools_Cluster_Spin_H

#include "SPINDLE++/Tools/Cluster.H"
#include <complex>
#include <vector>

namespace SPINDLE {
  /*!
    Gives a two-parton cluster its orbital l and projection m, pair spin S
    and M_S, total J, and parities P and C, from its constituents'
    positions, momenta and spins; every projection is on the cluster's own
    axis e3, and angular momenta are passed doubled.

    1. Geometry (Angular_Momentum::SetGeometry): in the cluster's rest frame
       p* and b_perp, positions drawn from the partons' packets (Drawn);
       e1 = b_perp/b, e2 = phat*, e3 = e1 x e2.
    2. Width (Width): the minimum-uncertainty sigma = sqrt(b/2p).
    3. l from the packet's partial-wave content (SampleL), below the cap
       p* R with orbital_cap (LCap); m given l (SampleM).
    4. Entangled 3P0 partners resolved on e3 (ResolvePairs).
    5. S, M_S from the partons' spins rotated onto e3, J from the
       Clebsch-Gordan weight of (l m; S M_S) (Spin_Coupling::Couple).
    6. P and C (Spin_Coupling::QuantumNumbers).
    7. The J-state on the triad (StateAmplitudes): the packet's coherent
       superposition over m at the drawn l, coupled with S M_S to J.

    J is the cluster's: the decay draw keeps it and redraws only l, and a
    cluster made by C -> h C' takes its J from the parent's.  l and m are
    one draw from the packet, kept for clusters without one and for the
    analysis.  Derivations: cluster_oam.tex.
  */
  class Cluster_Spin {
  private:
    //! orbital_cap: 0 off, 1 l at most p* R, R = orbital_cap_radius in 1/GeV
    int        m_lcapmode;
    double     m_lcapradius;

    //! position_smearing_mode 1: a drawn position spreads along the momentum too
    bool       m_isotropic;
    //! step 2: sigma for this cluster, from its partons' smearing or from its
    //! b = |b_perp| and p = |p*|
    double Width(Cluster * cl,const double & b,const double & p) const;
    //! steps 1-4: geometry, width, l and m; always sets them.  False if
    //! the cluster has no direction at all, i.e. p* = 0.
    /*!
      A position drawn from a particle's packet, for the width modes that
      take drawn positions rather than the packet's centre and spread.
    */
    ATOOLS::Vec4D Drawn(const Proto_Particle * q) const;

    bool SetClusterGeometry(Cluster * cl,Angular_Momentum & am) const;
    bool   AssignOrbital(Cluster * cl,size_t & l,int & m) const;
    //! steps 5-6: (S, M_S) from the helicities, then J.  Unoriented or
    //! unset partons are unpolarised.
    bool   AssignSpin(Cluster * cl,const size_t & l,const int & m,
                      const bool & oriented,int & S2) const;
    //! step 6
    void   AssignParities(Cluster * cl,const size_t & l,const int & S2) const;
  public:
    /*!
      The largest l the cluster's p* can carry at radius R, or L_MAX when
      the cap is off.
    */
    size_t LCap(const Angular_Momentum & am) const;

    /*!
      The l of the cluster's packet, up to the orbital cap, with their
      Prob(l) renormalised there and summed until all but 1e-4 is in; the
      cluster's own l alone without a packet.
    */
    void Orbitals(Cluster * cl,std::vector<int> & ls,
                  std::vector<double> & pl) const;

    /*!
      The amplitudes a_M of the cluster's state of total 2J on its triad, 2M
      = 2J - 2i, normalised: the packet at orbital l, a coherent
      superposition over m with |c_m|^2 = Prob(m|l) and phases that put its
      angular wave function's maximum on e2, the relative momentum, coupled
      with the cluster's S M_S,
          a_M = c_m <l m; S M_S|J M>,   M = m + M_S,
          c_m = sqrt(Prob(m|l)) sgn d^l_{m0}(pi/2) e^{-i m pi/2}.
      Without a packet, the eigenstate M = m + M_S of the cluster's m.
    */
    static std::vector<std::complex<double> >
    StateAmplitudes(Cluster * cl,const size_t & l,const int & J2);
    //! c_m = sqrt(Prob(m|l)) sgn d^l_{m0}(pi/2) e^{-i m pi/2}, pm = Prob(m|l)
    static std::complex<double> OrbitalAmplitude(const size_t & l,const int & m,
                                                 const double & pm);

    Cluster_Spin();
    //! reads the smearing geometry and the orbital cap
    void Init();
    //! the canonical event-frame axis of a spin along n_C in the cluster
    //! frame, the inverse of AxisAngles
    ATOOLS::Vec3D EventAxis(const Proto_Particle * p,const ATOOLS::Vec3D & nc,
                            const Angular_Momentum & am) const;
    //! give a parton still linked to its 3P0 partner its spin, on e3, and
    //! the partner its conditional state
    void ResolvePairs(Cluster * cl,const bool & oriented) const;
    //! steps 1-7 on one cluster; see the class description
    void operator()(Cluster * cl) const;
    //! a parton's spin axis in the triad, seen from its rest frame reached
    //! from the cluster's: the Wigner-rotated canonical axis.  which = 0
    //! for (*cl)[0], moving along +e2, and 1 for (*cl)[1]
    void   AxisAngles(const Proto_Particle * p,const int & which,
                      const Angular_Momentum & am,
                      double & theta,double & phi) const;
  };
}
#endif
