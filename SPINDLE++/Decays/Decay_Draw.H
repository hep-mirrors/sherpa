#ifndef SPINDLE_Decays_Decay_Draw_H
#define SPINDLE_Decays_Decay_Draw_H

#include "SPINDLE++/Decays/Cluster_To_Hadrons.H"
#include "SPINDLE++/Tools/Cluster_Spin.H"
#include <vector>

namespace SPINDLE {
  /*!
    The one weighted draw of a cluster below its critical mass: its orbital
    state jointly with what it becomes.

    The cluster keeps its spin S and M_S, which its constituents fix, and
    its total J, which formation (or, for a C' of C -> h C', the parent's J)
    gave it.  Its orbital state is a wave packet, Prob(l) Prob(m|l)
    (Angular_Momentum), and l and S couple to the cluster's J with
    |<l m; S M_S|J M>|^2.  Each l has its parities and its outcomes: the
    two-hadron channels at its J^PC and the hadrons of the content with that
    J^PC.  The decay of the packet into an outcome o goes as the golden rule
    says,

        W(l, o) = Prob(l) sum_m Prob(m|l) |<l m; S M_S|J M>|^2 Gamma_{lJ}(o),

    so l and the outcome are drawn together and J is conserved.  A cluster
    whose J no state of its packet reaches with an outcome -- a light
    cluster with a J above its orbital cap -- has J redrawn with l, as
    without J conservation (anyJ); Cluster_Decays counts it (J_redraw).  The weights
    of the outcomes do not depend on m, which only orients the decay: the
    decay proceeds from the coherent superposition over M
    (Cluster_Spin::StateAmplitudes) at the drawn l.  A cluster without a
    packet (no orientation) keeps the state formation gave it.
  */
  class Decay_Draw {
  public:
    //! what the cluster becomes: two hadrons through a channel, or one
    struct Outcome {
      bool pair = true;
      Cluster_To_Hadrons::Channel channel;
      Cluster_To_Hadrons::Hadron_Candidate hadron;
      double weight = 0.;
    };
    //! which outcomes enter: two-hadron channels and resonances in reach,
    //! or every hadron of the content with the state's J^PC
    enum class Mode { decay, hadron };
  private:
    //! one l of the packet at the cluster's J, its m-weights, and its outcomes
    struct State {
      int l = 0, J2 = 0, P = 0, C = 0;
      std::vector<int>    m;
      std::vector<double> mw;
      std::vector<Outcome> outcomes;
      double weight = 0.;
    };
    Cluster_To_Hadrons * p_tohadrons;
    //! for the orbital cap formation applied to the packet
    Cluster_Spin m_spin;

    /*!
      The state of orbital l at the cluster's J, if l and S reach it, with
      its m-weights Prob(m|l) |<l m; S M_S|J M>|^2; their sum is the state's
      prior.  With anyJ, every J that l and S reach.
    */
    void Couplings(Cluster * cl,const int & l,const double & pl,
                   const bool & anyJ,std::vector<State> & states) const;
    /*!
      The cluster set to the state (l, m, J) and its parities.
    */
    static void Apply(Cluster * cl,const State & st,const int & m);
    /*!
      A state's outcomes under the mode, with the cluster set to it, and
      its weight, the prior times the sum of their weights.
    */
    void Outcomes(Cluster * cl,const Mode & mode,State & st) const;
  public:
    Decay_Draw();
    /*!
      Takes the decayer and reads the orbital cap.
    */
    void Init(Cluster_To_Hadrons * tohadrons);
    /*!
      The draw: a state and its outcome under the mode, the cluster set to
      the state; false, and the cluster as it was, if no state has an
      outcome.  With anyJ the cluster's J is redrawn with l, the fallback
      for a cluster whose J no state reaches.
    */
    bool operator()(Cluster * cl,const Mode & mode,Outcome & out,
                    const bool & anyJ=false) const;
  };
}
#endif
