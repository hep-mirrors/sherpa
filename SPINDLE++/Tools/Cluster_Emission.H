#ifndef SPINDLE_Tools_Cluster_Emission_H
#define SPINDLE_Tools_Cluster_Emission_H

#include "SPINDLE++/Tools/Cluster_Spin.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include "SPINDLE++/Tools/Gluon_Splitter.H"
#include <vector>

namespace SPINDLE {
  /*!
    The clusters a gluon split makes.  The split itself is the splitter's
    (Gluon_Splitter); this asks for it with the clusters' thresholds -- two
    hadrons, or for the single draw the lightest hadron of the content --
    and builds what it returns: the cluster of the spectator and the
    daughter on its side, with the pair's spins, the daughters' production
    points and the cluster's spin, and the other daughter, which stays in
    the chain or forms a cluster of its own.
  */
  class Cluster_Emission {
  private:
    Double_Transitions * p_dtransitions;
    Single_Transitions * p_stransitions;
    //! the shared splitter this emission is built on
    const Gluon_Splitter * p_splitter;
    //! every cluster gets its l, m and spin coupling as it is made
    Cluster_Spin         m_spin;
    //! pair_spin_model and pair_3p0_kt2, as Pair_Spin describes
    int    m_pairmodel;
    double m_pair3p0kt2;
    //! spin_recoil_rotation: transport the spectator's spin (Spin_Transport)
    bool   m_spinrot;
    //! pair_entanglement: quark pairs linked in their exact spin state
    bool   m_entangle;

    /*!
      Assemble the cluster of the spectator and the daughter pb, and the
      other daughter, with helicities and production points.
    */
    void Assemble(Proto_Particle * spec,Proto_Particle * gluon,
                  const Split_Result & split,Cluster * & cluster,
                  Proto_Particle * & daughter) const;

    /*!
      Whether a third parton of the system clears its threshold with pa.
    */
    bool ThirdClears(const Proto_Particle * spec,const Proto_Particle * third,
                     const Split_Result & split) const;
  public:
    /*!
      Unusable until Init.
    */
    Cluster_Emission();

    /*!
      Takes the shared splitter and reads the settings.
    */
    void Init(const Gluon_Splitter & splitter);

    /*!
      The two-hadron threshold of the cluster the spectator spec makes with
      popped flavour f.
    */
    double TwoHadronMass(const ATOOLS::Flavour & spec,
                         const ATOOLS::Flavour & f) const;

    /*!
      Draw the split until one gives a cluster above its two-hadron
      threshold.  system: the partons that share the gluon's virtual mass,
      the singlet in formation (NULL: spectator and gluon alone), already
      moved by the draw.  False if no trial is accepted, nothing then
      moved.
    */
    bool DrawCluster(Proto_Particle * spec,Proto_Particle * gluon,
                     const std::vector<Proto_Particle *> * system,
                     Split_Result & split) const;

    /*!
      A split with no cluster threshold, for a gluon whose daughters do not
      form a cluster with the spectator at once; false if the kinematics
      refuses it.
    */
    bool DrawPair(Proto_Particle * spec,Proto_Particle * gluon,
                  const std::vector<Proto_Particle *> * system,
                  Split_Result & split) const;

    /*!
      The two daughters of an accepted split, b of flavour bf on the
      spectator's side, with their spins and production points, the
      spectator moved; no cluster.
    */
    void MakePair(Proto_Particle * spec,Proto_Particle * gluon,
                  const ATOOLS::Flavour & bf,const Split_Result & split,
                  Proto_Particle * & b,Proto_Particle * & a) const;

    /*!
      Build an accepted split: the cluster of the spectator and the daughter
      on its side, with spins and positions, and the other daughter.
    */
    void BuildCluster(Proto_Particle * spec,Proto_Particle * gluon,
                      const Split_Result & split,Cluster * & cluster,
                      Proto_Particle * & daughter) const;

    /*!
      The endpoint's last gluon split at flavour f, or with the flavour
      drawn by its popping weight if f is NULL, with spec as spectator and
      the other daughter joining other: the clusters cs and co.
    */
    bool EndpointSplit(Proto_Particle * spec,Proto_Particle * gluon,
                       Proto_Particle * other,const ATOOLS::Flavour * f,
                       Cluster * & cs,Cluster * & co) const;
  };
}
#endif
