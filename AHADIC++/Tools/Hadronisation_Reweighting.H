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
    std::vector<double> m_retry_weights;
    void ResetEvent();
    double CallWeight(const size_t ivar) const;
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

    void FlavourSelectionReweighting(const std::vector<double>& probs);

    void GluonSplittingReweighting(const std::vector<double>& probs);

    inline bool DoClusterSplittingReweighting(const int nsplit) const {
      return m_n_cluster_variations > 1 &&
             (m_reweight_max_nsplit < 0 || nsplit < m_reweight_max_nsplit);
    }
    void ClusterSplittingReweighting(const std::vector<double>& logprobs);
    void ClusterZReweighting(const int type, const double z, const double zmin,
                             const double zmax, const double betafac,
                             const double scale);
    void ClusterPairReweighting(const int * type, const double * z,
                                const double * zmin, const double * zmax,
                                Z_Pair_Selector & pairs,
                                const double betafac, const double scale);

    void KTSelectionReweighting(const std::vector<double>& probs);

    void SoftClusterReweighting(const std::vector<double>& probs);

    void PromptDecayReweighting(const bool decayed,
                                const std::vector<double>& probs);

    void ApplyVariationWeights(ATOOLS::Blob * blob);
    void FinishEvent(const bool retry);

  private:
    Fragmentation_Norm  m_fragnorm;
    std::vector<double> m_cvals, m_logprobs;
    bool ClusterLogDensities(const int t, const double z, const double zmin,
                             const double zmax, const double betafac, const double scale);
  };
}

#endif
