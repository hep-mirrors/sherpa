#ifndef SPINDLE_Tools_Endpoint_Emission_H
#define SPINDLE_Tools_Endpoint_Emission_H

#include "SPINDLE++/Tools/Split_Classifier.H"
#include "SPINDLE++/Tools/Cluster_Emission.H"
#include <list>

namespace SPINDLE {
  /*!
    The last gluon of a singlet, where both neighbours are spectators and both
    daughters are consumed.

    Split_Classifier says what the system admits and picks one of CC, CH, HC,
    HH; this builds it.  Two clusters (CC) are built as a sampled splitting in
    the dipole map against one neighbour chosen at random
    (Cluster_Emission::EndpointSplit), the other daughter
    joining the other neighbour.  CH, HC and HH, and CC when no sampled split
    succeeds, are two-body decays at kT = 0: the three partons go to two objects
    of fixed mass, and a side that is a cluster is then opened into its own two
    constituents by a second two-body decay.  A side that is a hadron is the
    object itself.
  */
  class Endpoint_Emission {
  private:
    Split_Classifier m_classifier;
    //! where partons form, for the daughters
    const Formation_Time * p_formation;
    Cluster_Spin     m_spin;
    //! the cluster emission of the shared tools (Split_Tools), for the
    //! sampled splitting of two clusters
    const Cluster_Emission * p_emission;
    //! pair_entanglement: quark pairs linked in their exact spin state
    bool             m_entangle;
    //! pair_spin_model and pair_3p0_kt2, as Pair_Spin describes
    int    m_pairmodel;
    double m_pair3p0kt2;
    //! spin_recoil_rotation: transport the spectators' spins (Spin_Transport)
    bool   m_spinrot;
    //! endpoint_sampled: the gluon is first split as every other gluon is,
    //! with kT and the flavour by its popping weight, either neighbour the
    //! spectator; the classifier only where that fails
    bool   m_sampled;

    /*!
      Q -> two objects of mass m1 and m2, with the first along n in Q's rest
      frame.  False if the masses do not fit, which the caller has already
      tested but which cannot be assumed after a z was drawn.
    */
    static bool TwoBody(const ATOOLS::Vec4D & Q,const double & m1,
                        const double & m2,const ATOOLS::Vec3D & n,
                        ATOOLS::Vec4D & p1,ATOOLS::Vec4D & p2);
    //! the mass a side takes: the species mass where it is a hadron, the
    //! classification's own z where it is a cluster
    double SideMass(const Split_Choice & c,const Split_Classifier::Trio & geo,
                    const double & mf2,const double & z,
                    const bool & left) const;
    //! a cluster side opened: the daughter's flavour, mass and momentum and
    //! the spectator's new momentum, two-body along axis.  False if the side
    //! is too light.
    bool SideKinematics(const Proto_Particle * spec,const ATOOLS::Vec4D & pside,
                        const ATOOLS::Flavour & popped,
                        const ATOOLS::Vec3D & axis,ATOOLS::Flavour & fd,
                        double & md,ATOOLS::Vec4D & pd,
                        ATOOLS::Vec4D & pn) const;
    //! the two daughters' 2lam: the classifier's signs, or the pair kernels;
    //! 0 when set, 1 for a 3P0 pair (left unpolarised and linked), 2 when
    //! the kernel could not decide (left unpolarised), 3 for a quark pair
    //! linked in its exact perturbative state
    int PairHelicities(const Split_Choice & c,const bool & hl,const bool & hr,
                        const ATOOLS::Flavour & fdl,const ATOOLS::Flavour & fdr,
                        const ATOOLS::Vec4D & pdl,const ATOOLS::Vec4D & pdr,
                        const double & mdl,const double & mdr,
                        const Proto_Particle * gluon,int & l2,int & r2) const;
    //! a new daughter of this flavour, mass and momentum, unpolarised
    Proto_Particle * MakeDaughter(const ATOOLS::Flavour & fd,const double & md,
                                  const ATOOLS::Vec4D & pd) const;
    //! the side's cluster: the spectator given its new momentum, the daughter
    //! placed at the gluon with its spread, and the cluster's spin
    Cluster * FinishSide(Proto_Particle * spec,Proto_Particle * d,
                         const ATOOLS::Vec4D & pn,const double & s2,
                         const Proto_Particle * gluon,
                         const ATOOLS::Vec4D & Q) const;
    //! both daughters, linked as a 3P0 pair or given their helicities
    void SetHelicities(Proto_Particle * d,const int & lam2) const;
    void MakeDaughters(const Split_Choice & c,const bool & hl,const bool & hr,
                       const ATOOLS::Flavour & fdl,const ATOOLS::Flavour & fdr,
                       const double & mdl,const double & mdr,
                       const ATOOLS::Vec4D & pdl,const ATOOLS::Vec4D & pdr,
                       const Proto_Particle * gluon,Proto_Particle * & dl,
                       Proto_Particle * & dr) const;
    bool SampledCC(Proto_Particle * left,Proto_Particle * gluon,
                   Proto_Particle * right,const ATOOLS::Flavour * f,
                   Cluster_List & clusters) const;
    //! the trio's mass and x = 2|P|/E_sys, by how it was built, for the
    //! analysis
    void Record(Proto_Particle * left,Proto_Particle * gluon,
                Proto_Particle * right,const int & route) const;
    bool TwoBodyEndpoint(Proto_Particle * left,Proto_Particle * gluon,
                         Proto_Particle * right,const Split_Choice & c,
                         const Split_Classifier::Trio & geo,
                         Cluster_List & clusters,
                         std::list<Proto_Particle *> & hadrons) const;
    void AddSide(Proto_Particle * spec,const bool & ishadron,
                 const ATOOLS::Flavour & h,const ATOOLS::Vec4D & p,
                 Proto_Particle * d,const ATOOLS::Vec4D & pn,
                 Proto_Particle * gluon,const ATOOLS::Vec4D & Q,
                 Cluster_List & clusters,
                 std::list<Proto_Particle *> & hadrons) const;
  public:
    Endpoint_Emission();
    /*!
      Takes where partons form and the shared cluster emission, and reads
      the settings.
    */
    void Init(const Formation_Time & formation,
              const Cluster_Emission & emission);
    /*!
      The classifier's choice for the trio, recorded per stage: HH only when
      nothing else is open.
    */
    Split_Choice Choose(Proto_Particle * left,Proto_Particle * gluon,
                        Proto_Particle * right) const;

    /*!
      Build a choice: clusters into the cluster list, hadrons into the hadron
      list; false if the kinematics refuse it.
    */
    bool Make(Proto_Particle * left,Proto_Particle * gluon,
              Proto_Particle * right,const Split_Choice & c,
              Cluster_List & clusters,
              std::list<Proto_Particle *> & hadrons) const;


    /*!
      Build the last splitting.  The clusters and hadrons produced go into the
      two lists; the three partons are consumed, so the caller owns neither
      them nor what replaced them afterwards.

      False when the classification finds nothing open, which is the gluon
      having to be absorbed instead.
    */
    bool operator()(Proto_Particle * left,Proto_Particle * gluon,
                    Proto_Particle * right,Cluster_List & clusters,
                    std::list<Proto_Particle *> & hadrons) const;
  };
}
#endif
