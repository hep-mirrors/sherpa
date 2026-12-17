#ifndef SPINDLE_Decays_Cluster_Decays_H
#define SPINDLE_Decays_Cluster_Decays_H

#include "SPINDLE++/Decays/Cluster_To_Hadron_Cluster.H"
#include "SPINDLE++/Decays/Decay_Draw.H"
#include "SPINDLE++/Tools/Mass_Shifter.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include <list>
#include <vector>

namespace SPINDLE {
  class Cluster;
  /*!
    Clusters in, hadrons out, decided by mass.

    A cluster above its critical mass decays into a hadron and a lighter
    cluster (Cluster_To_Hadron_Cluster), pass after pass.  Every cluster
    below it then has one weighted draw (Decay_Draw) over its orbital state
    and what it becomes: two hadrons through a channel of that state's
    J^PC, or a resonance of the content with that J^PC.  A cluster with no
    such outcome -- below every pair its states reach -- becomes one hadron
    of the content with the J^PC of a state, drawn the same way, or, if no
    hadron has one, the lightest hadron of the content.  A content without
    a hadron -- a diquark and an antidiquark, or one the hadron table
    misses -- becomes its lightest pair, raised to it if lighter.

    There are two constructions.  Two hadrons are a two-body decay of the
    cluster's own momentum.  One hadron takes the cluster's momentum at its
    own mass, and the whole event -- the hadron, every hadron made so far
    and every cluster still waiting -- is put back on its masses by one
    rescaling of the momenta in its rest frame (Mass_Shifter), every
    direction there kept.  The one-hadron outcomes are built after
    every two-body decay, so the whole event is there to recoil.  Only a
    blob with nothing else in it falls back on a hadron and a photon from
    the cluster's own momentum.
  */
  class Cluster_Decays {
  private:
    //! a cluster that becomes one hadron with the event recoiling
    struct Single {
      Cluster * cl;
      Cluster_To_Hadrons::Hadron_Candidate hadron;
      Spindle_Analysis::Route route;
    };
    Cluster_List                * p_clusters;
    std::list<Proto_Particle *> * p_hadrons;
    //! the products of the hadron decay that made the blob, if any
    std::list<Proto_Particle *> * p_recoil = nullptr;

    Cluster_To_Hadron_Cluster m_tohc;
    Cluster_To_Hadrons        m_tohadrons;
    Decay_Draw                m_draw;
    Mass_Shifter              m_shifter;
    //! hadron_spin_density: a single hadron inherits the cluster's |J M>
    bool                      m_densities;

    /*!
      The draw for one cluster below its critical mass: a two-hadron decay
      is made at once, a single hadron appended to singles.  False if the
      content has no hadron at all.
    */
    bool Light(Cluster * cl,std::vector<Single> & singles);
    //! the decay draw, then the one-hadron draw: 1, 2, or 0 for neither
    int  Draw(Cluster * cl,Decay_Draw::Outcome & o,const bool & anyJ);
    /*!
      The two-body decay through a channel, its hadrons into the list.
    */
    void DecayPair(Cluster * cl,const Cluster_To_Hadrons::Channel & ch,
                   const Spindle_Analysis::Route & route);
    /*!
      Every single hadron, in order, each with the rest of the event
      recoiling; false if one cannot be made.
    */
    bool Singles(std::vector<Single> & singles);
    /*!
      Single k at mass m: its momentum p, with every hadron and every later
      single's cluster recoiling; false if the event cannot pay or there is
      nothing else in it.
    */
    bool Recoil(std::vector<Single> & singles,const size_t & k,
                const double & m,ATOOLS::Vec4D & p);
    /*!
      Single k into the lightest pair of its content, isotropic, raised to
      it first with the event recoiling if it is lighter.
    */
    bool LightestPair(std::vector<Single> & singles,const size_t & k);
    /*!
      The single hadron from the cluster's own momentum with a photon, for
      a blob with nothing else to recoil; a lighter hadron (Lighter) if the
      cluster is lighter than hf.
    */
    bool Exit(Cluster * cl,const ATOOLS::Flavour & hf);
    /*!
      A hadron of the cluster's J^PC lighter than it, drawn by weight, or
      else the lightest hadron of its content.
    */
    ATOOLS::Flavour Lighter(Cluster * cl) const;
    /*!
      The hadron of a single, at momentum p, with the cluster's |J M> as
      its density matrix when it has the cluster's J^PC.
    */
    void MakeSingle(const Single & s,const ATOOLS::Vec4D & p);
    /*!
      A pure |J M> on the cluster's axes, carried to the hadron's canonical
      event frame.
    */
    Spin_Density State(Cluster * cl,const ATOOLS::Vec4D & p) const;
    /*!
      A light cluster's decay into the analysis, the hadrons' kf codes 0
      where there is no two-body decay.
    */
    void Record(Cluster * cl,const Spindle_Analysis::Route & route,
                const long & kf1,const long & kf2) const;
  public:
    Cluster_Decays(Cluster_List * clusters,
                   std::list<Proto_Particle *> * hadrons);
    void Init(Multiplet_Table * table);
    /*!
      The particles that take a single hadron's recoil when the blob's own
      hadrons and clusters cannot: the colourless products of the hadron
      decay that made the blob (Recoil_Donors).  NULL or empty for none.
    */
    void SetRecoilDonors(std::list<Proto_Particle *> * donors) {
      p_recoil = donors;
    }
    /*!
      Every cluster to hadrons; false, the clusters deleted, if one could
      not be made into any.
    */
    bool operator()();
  };
}
#endif
