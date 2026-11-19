#ifndef AHADIC_Tools_Soft_Cluster_Handler_H
#define AHADIC_Tools_Soft_Cluster_Handler_H

#include "AHADIC++/Tools/KT_Selector.H"
#include "AHADIC++/Tools/Single_Transitions.H"
#include "AHADIC++/Tools/Double_Transitions.H"
#include "AHADIC++/Tools/Cluster.H"
#include <vector>

namespace AHADIC {
  class Hadronisation_Reweighting;

  class Soft_Cluster_Handler {
  private:
    std::list<Proto_Particle *> * p_hadrons; 
    Constituents                * p_constituents;
    Single_Transitions          * p_singletransitions;
    Double_Transitions          * p_doubletransitions;
    KT_Selector                 * p_ktselector;
    Hadronisation_Reweighting          * p_reweighting;
    double m_dec_threshold,m_trans_threshold, m_ktmax;
    double m_piphoton_threshold, m_dipion_threshold, m_open_threshold;
    std::vector<double> m_chi, m_zeta, m_probs;
    size_t m_n_soft_variations {0};
    size_t m_n_promptdecay_variations {0};

    Cluster    * p_cluster;
    double       m_mass2, m_mass;
    Flavour_Pair m_flavs;

    bool m_direct_transition, m_ktorder;
    
    ATOOLS::Vec4D   m_moms[2];
    ATOOLS::Flavour m_hads[2];

    void   FillFlavours(Cluster * cluster);
    int    CheckOutsideRange();
    int    Decay();
    std::vector<double> PhaseSpace(const double & m2,const double & m3,
				   const bool heavyB);
    double DecayWeight();
    double RadiationWeight(const bool & withPS=true);
    double Annihilation();
    bool   FixKinematics();
    bool   DiQuarkToQuarks(const ATOOLS::Flavour & di,
			   ATOOLS::Flavour & q1,ATOOLS::Flavour & q2);
    bool   AnnihilateFlavour(const ATOOLS::Flavour & one1,
			     const ATOOLS::Flavour & one2,
			     const ATOOLS::Flavour & two1,
			     const ATOOLS::Flavour & two2);
    double DefineHadronsInAnnihilation(const Flavour_Pair & one,
				       const Flavour_Pair & two);
    bool   TreatSingletCluster();
 public:
    Soft_Cluster_Handler(std::list<Proto_Particle *> * hadrons, KT_Selector*,
			 Hadronisation_Reweighting *);
    ~Soft_Cluster_Handler();

    void Init();
    void Reset();
    bool PromptTransit(Cluster * cluster,ATOOLS::Flavour & had);
    bool MustPromptDecay(Cluster * cluster);
    bool MustPromptDecay(const ATOOLS::Flavour & fl1,
			 const ATOOLS::Flavour & fl2,
			 const double & mass);
    int  Treat(Cluster * cluster,bool force=false);
    bool TreatTwoGluons(Cluster * cluster);
    bool RadiativeDecay(Cluster * cluster);
    bool Rescue(Cluster * cluster);

    double TransitionThreshold(const ATOOLS::Flavour & fl1,
			       const ATOOLS::Flavour & fl2);
    double DecayThreshold(const ATOOLS::Flavour & fl1,
			  const ATOOLS::Flavour & fl2);
    double MinSingleMass(const ATOOLS::Flavour & fl1,
			 const ATOOLS::Flavour & fl2);
    ATOOLS::Flavour LowestTransition(const ATOOLS::Flavour & fl1,
				     const ATOOLS::Flavour & fl2);
    double MinDoubleMass(const ATOOLS::Flavour & fl1,
			 const ATOOLS::Flavour & fl2);
    ATOOLS::Flavour GetDecHadron(const size_t & i) { return m_hads[i]; }

    std::list<Proto_Particle *> * GetHadrons() const { return p_hadrons; } 
  };

  /// Index of the hadron that takes the recoil when Soft_Cluster_Handler::Rescue
  /// turns a cluster with momentum `cluster` into a hadron of mass `newmass`:
  /// the one with the largest (p_cluster+p_i)^2/(newmass+m_i)^2 above 1.
  /// Returns -1 if no hadron qualifies, or if there is no hadron for the
  /// cluster to turn into (`hastransition` false, e.g. for a
  /// diquark-antidiquark pair).
  int SelectRescuePartner(const ATOOLS::Vec4D & cluster,
			  const bool hastransition,const double newmass,
			  const std::vector<ATOOLS::Vec4D> & hadmoms,
			  const std::vector<double> & hadmasses);
}
#endif
