#ifndef AHADIC_Tools_Hadronisation_Reweighting_H
#define AHADIC_Tools_Hadronisation_Reweighting_H

#include "AHADIC++/Tools/Fragmentation_Norm.H"
#include "ATOOLS/Phys/Blob.H"
#include <vector>
#include <map>
#include <string>

namespace AHADIC {
  class Z_Pair_Selector;

  class Hadronisation_Reweighting {
  private:
    size_t m_n_variations;
    size_t m_n_flavour_variations;
    size_t m_n_gluon_variations;
    size_t m_n_cluster_variations;
    size_t m_n_soft_variations;
    size_t m_n_kt_variations;
    size_t m_n_promptdecay_variations;
    double m_max_reweight_factor;
    int    m_reweight_max_nsplit;
    std::map<std::string, std::vector<double>> m_variation_vectors;

    std::vector<double> m_call_variation_weights;
    std::vector<double> m_call_variation_weights_raw;
    std::vector<double> m_event_variation_weights;
    std::vector<double> m_event_variation_weights_raw;
    // weights of the attempts that a retried event dropped, see FinishEvent
    std::vector<double> m_retry_weights;
    void ResetEvent();
    double CallWeight(const size_t ivar) const;
    // Per-channel weights of a hadronization call, accumulated over all of
    // its splittings: flavour popping (Flavour_Selector), gluon splitting z
    // (Gluon_Splitter), cluster splitting z (Cluster_Splitter), soft cluster
    // decays and prompt-decay decisions (Soft_Cluster_Handler), and
    // transverse momentum (KT_Selector). Every factor is multiplied in
    // directly, also those of failed attempts and of abandoned splittings:
    // their draws are part of the history that produced the event.
    std::vector<double> m_flavour_weights;
    std::vector<double> m_gluon_weights;
    std::vector<double> m_cluster_weights;
    std::vector<double> m_soft_weights;
    std::vector<double> m_kt_weights;
    std::vector<double> m_promptdecay_weights;

    void CheckVariationGuards();
  public:
    Hadronisation_Reweighting();
    ~Hadronisation_Reweighting();

    void Initialize();
    void ResetCall();

    inline bool   Active() const { return m_n_variations > 1; }
    inline size_t NumberOfVariations() const { return m_n_variations; }
    inline size_t NumberOfFlavourVariations() const { return m_n_flavour_variations; }
    inline size_t NumberOfGluonVariations() const { return m_n_gluon_variations; }
    inline size_t NumberOfClusterVariations() const { return m_n_cluster_variations; }
    inline size_t NumberOfSoftVariations() const { return m_n_soft_variations; }
    inline size_t NumberOfKTVariations() const { return m_n_kt_variations; }
    inline size_t NumberOfPromptDecayVariations() const { return m_n_promptdecay_variations; }
    std::vector<double> GetVariationVector(const std::string& keyword) const;

    void CheckTransitionGuard(const ATOOLS::Flavour& hadron,
                              const std::vector<double>& weights,
                              const double& threshold) const;
    void CheckPoppingGuard(const ATOOLS::Flavour& popped,
                           const std::vector<double>& weights,
                           const double& threshold) const;
    void CheckComponentGuard(const ATOOLS::Flavour& hadron,
                             const std::vector<double>& amps,
                             const double& threshold) const;

    // Flavour popping in the shared Flavour_Selector
    void FlavourSelectionReweighting(const std::vector<double>& probs);

    // Gluon splitting z selection (analytic density ratio per drawn z)
    void GluonSplittingReweighting(const std::vector<double>& probs);

    // Cluster splitting z selection (analytic density ratio per drawn z)
    inline bool DoClusterSplittingReweighting(const int nsplit) const {
      return m_n_cluster_variations > 1 &&
             (m_reweight_max_nsplit < 0 || nsplit < m_reweight_max_nsplit);
    }
    void ClusterSplittingReweighting(const std::vector<double>& logprobs);
    // weight of a cluster-splitting z drawn from f on [zmin,zmax], and of a
    // pair (z0,z1) drawn from f0 f1 on the allowed region, see Z_Pair_Selector
    void ClusterZReweighting(const int type, const double z, const double zmin,
                             const double zmax, const double betafac,
                             const double scale);
    void ClusterPairReweighting(const int * type, const double * z,
                                const double * zmin, const double * zmax,
                                Z_Pair_Selector & pairs,
                                const double betafac, const double scale);

    // Transverse momentum selection
    void KTSelectionReweighting(const std::vector<double>& probs);

    // Hadron pair selection in soft cluster decays
    void SoftClusterReweighting(const std::vector<double>& probs);

    // Bernoulli prompt-decay decision, only stochastic for zeta > 0
    void PromptDecayReweighting(const bool decayed,
                                const std::vector<double>& probs);

    void ApplyVariationWeights(ATOOLS::Blob * blob);
    void FinishEvent(const bool retry);

  private:
    // normalisation of the cluster fragmentation function for all variations
    Fragmentation_Norm  m_fragnorm;
    std::vector<double> m_cvals, m_logprobs;
    bool ClusterLogDensities(const int t, const double z, const double zmin,
                             const double zmax, const double betafac, const double scale);
  };
}

#endif
