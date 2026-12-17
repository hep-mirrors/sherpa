#ifndef SPINDLE_Formation_Gluon_Decayer_H
#define SPINDLE_Formation_Gluon_Decayer_H

#include "SPINDLE++/Tools/Split_Tools.H"
#include <list>
#include <string>
#include <vector>

namespace SPINDLE {
  //! what became of a gluon the decayer walked to, for the analysis
  enum class Gluon_Outcome {
    cluster  = 0,
    absorbed = 1,
    failed   = 2,
    split    = 3
  };

  /*!
    Decay a singlet's gluons one at a time, the slowest first, judged in the
    singlet's rest frame.  A gluon next to an end is combined with the end
    into a cluster, the other daughter of its split becoming the new end;
    one elsewhere is split in place, the singlet falling into pieces whose
    gluons keep competing for the next turn.  A gluon that cannot be split
    into clusters of two hadrons' mass is absorbed into its neighbours.
    Once no gluon is left, every piece is a cluster: formation makes
    clusters only.
  */
  class Gluon_Decayer {
  private:
    Cluster_List                * p_clusters;
    //! the piece being worked on, all pieces of the singlet, and the
    //! singlet's momentum, whose rest frame "slowest" is judged in
    Singlet                     * p_singlet;
    std::vector<Singlet *>        m_pieces;
    ATOOLS::Vec4D                 m_frame;

    //! the flavours a break can make, from the constituent table
    std::vector<ATOOLS::Flavour>  m_flavs;
    //! spin_recoil_rotation: transport the partons' spins (Spin_Transport)
    bool                          m_spinrot;

    //! the shared splitting tools, Spindle's
    const Split_Tools           * p_tools;
    //! absorption runs the splitting map backwards; see Absorb
    Splitting_Kinematics          m_kinematics;
    //! the last pair gets its l too; it is a cluster like any other
    Cluster_Spin                  m_spin;

    // ------------------------------------------------- walking a singlet

    /*!
      The end parton at the front or the back.
    */
    Proto_Particle * EndAt(const bool & front) const {
      return front ? p_singlet->front() : p_singlet->back();
    }

    /*!
      The gluon next to the front or the back end.
    */
    Singlet::iterator GluonAt(const bool & front) const {
      return front ? ++p_singlet->begin() : --(--p_singlet->end());
    }

    /*!
      Which end to take next, by a.b of the end parton a and its gluon b:
      half the dipole's invariant, free of the end's own mass, so a heavy
      end gets no head start.
    */
    bool TakeFront() const {
      if (p_singlet->size()<3) return true;
      const double front_dot(EndAt(true)->Momentum()*
                             (*GluonAt(true))->Momentum());
      const double back_dot(EndAt(false)->Momentum()*
                            (*GluonAt(false))->Momentum());
      return front_dot<=back_dot;
    }

    /*!
      Quark ends, and end pairs of non-negative mass squared.
    */
    bool ValidEnds() const;

    /*!
      The three-parton case: the gluon split against one neighbour, drawn
      at random, the other neighbour as spectator if that fails, into two
      clusters of two hadrons' mass each (Cluster_Emission::EndpointSplit).
      False if neither works.
    */
    bool LastGluon();

    /*!
      The last two partons become a cluster and the singlet is emptied.
    */
    bool MakeCluster();

    /*!
      True if every parton of the singlet is a gluon.
    */
    static bool IsRing(const Singlet * s);

    /*!
      A ring of gluons, which has no quark end to walk from: cut open and
      walked as a string.  False, and the event rejected, if no gluon can be
      split.
    */
    bool DecayRing();

    /*!
      Cut the ring at a gluon, the slowest in the ring's rest frame first:
      the gluon is split against the neighbour with the larger pair mass, its
      quark becomes the front of the open string and its antiquark the back,
      as for every singlet.  False if no gluon can be split.
    */
    bool OpenRing();

    /*!
      The ring cut at g, the whole ring the splitter's system; false if the
      splitter refuses this gluon.
    */
    bool CutRingAt(Singlet::iterator g,
                   const std::vector<Proto_Particle *> & system);

    // ------------------------------------------------------ one gluon

    /*!
      One gluon at the given end: a cluster if the split draws one, else
      absorbed; the outcome goes to the analysis.
    */
    bool StepAt(const bool & front);

    /*!
      The gluon g of the current piece: walked from its end when it is next
      to one, unless it would be absorbed there, split in place otherwise.
    */
    bool Step(Singlet::iterator g);

    /*!
      The piece holding the gluon of smallest energy in the singlet's rest
      frame, the gluon in g; NULL once no gluon is left.
    */
    Singlet * Slowest(Singlet::iterator & g) const;

    /*!
      The gluon at g split against the neighbour with the larger pair mass,
      the piece cut there: the front part stays, the back part becomes a
      piece of its own.  False if the splitter refuses.
    */
    bool SplitInPlace(Singlet::iterator g);

    /*!
      The last gluon of a piece: the endpoint, else split in place, else
      absorbed.
    */
    bool LastOfPiece();

    /*!
      Whether some break flavour lets the pair of end and gluon reach two
      hadrons at kT = 0.  A gate: the cluster draw then picks its flavour
      among those that fit, jointly with z and kT.
    */
    bool ClusterOpen(Proto_Particle * end,Proto_Particle * gluon) const;

    // ---------------------------------------------- what is made of it

    /*!
      The cluster of an accepted draw, its other daughter the new end.
    */
    void PlaceCluster(const bool & front,const Split_Result & split);

    /*!
      The end parton and its gluon out of the chain, the daughter in.
    */
    void ReplaceEnds(const bool & front,Proto_Particle * daughter);

    /*!
      The gluon into the end parton, the parton beyond it taking the recoil.
    */
    bool Absorb(const bool & front);

    // ---------------------------------------------------- bookkeeping

    /*!
      The total momentum of every cluster in the list.
    */
    ATOOLS::Vec4D MadeMomentum() const;

    /*!
      Formation conserves four-momentum: what came in, the singlets and
      whatever the list already held, against all that is in the list now.
    */
    bool MomentumIsConserved(const ATOOLS::Vec4D & pin) const;

    /*!
      The mass and l of every cluster formation made, for the analysis.
    */
    void FillAnalysis() const;
  protected:
    /*!
      Decay every gluon of one singlet, the last one through the endpoint,
      leaving clusters behind.  The singlet is emptied but not
      deleted; that is the caller's.  Protected, so a test can walk a single
      singlet through a derived class.
    */
    bool TreatSinglet(Singlet * singlet);
  public:
    /*!
      Puts the clusters it makes into the list given.
    */
    Gluon_Decayer(Cluster_List * clusters);

    /*!
      Reads the settings and takes the shared splitting tools.
    */
    void Init(const Split_Tools & tools);

    /*!
      The stage: every singlet to clusters, rings cut open first; the
      singlets are deleted.  False rejects
      the event.
    */
    bool operator()(std::list<Singlet *> * singlets);
  };
}
#endif
