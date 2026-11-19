#include "AHADIC++/Tools/Hadronisation_Reweighting.H"
#include "AHADIC++/Tools/Hadronisation_Parameters.H"
#include "AHADIC++/Tools/Z_Pair_Selector.H"
#include "ATOOLS/Phys/Weights.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include <algorithm>
#include <cmath>
#include <limits>

using namespace AHADIC;
using namespace ATOOLS;
using namespace std;

namespace {
  const std::string s_alpha[4] = {"alphaL","alphaH","alphaD","alphaB"};
  const std::string s_beta[4]  = {"betaL","betaH","betaD","betaB"};
  const std::string s_gamma[4] = {"gammaL","gammaH","gammaD","gammaB"};
}

Hadronisation_Reweighting::Hadronisation_Reweighting() :
  m_n_variations(1),
  m_n_flavour_variations(1),
  m_n_gluon_variations(1),
  m_n_cluster_variations(1),
  m_n_soft_variations(1),
  m_n_kt_variations(1),
  m_n_promptdecay_variations(1),
  m_max_reweight_factor(-1.),
  m_reweight_max_nsplit(-1)
{}

Hadronisation_Reweighting::~Hadronisation_Reweighting() {}

void Hadronisation_Reweighting::Initialize() {
  static const std::vector<std::string> variation_keys = {
    "kT_0",
    "alphaG",
    "alphaL","betaL","gammaL",
    "alphaD","betaD","gammaD",
    "alphaB","betaB","gammaB",
    "alphaH","betaH","gammaH",
    "kT_max",
    "mass_exponent",
    "prompt_decay_exponent",
    "Singlet_Suppression",
    "Mixing_Angle_0+",
    "Mixing_Angle_1-",
    "Mixing_Angle_2+",
    "Multiplet_Meson_R0L0S0",
    "Multiplet_Meson_R0L0S1",
    "Multiplet_Meson_R0L0S2",
    "Multiplet_Meson_R0L1S0",
    "Multiplet_Meson_R0L1S1",
    "Multiplet_Meson_R0L2S2",
    "Multiplet_Baryon_R0L0S1/2",
    "Multiplet_Baryon_R1L0S1/2",
    "Multiplet_Baryon_R2L0S1/2",
    "Multiplet_Baryon_R1_1L0S1/2",
    "Multiplet_Baryon_R0L0S3/2",
    "eta_modifier",
    "eta_prime_modifier",
    "Singlet_Baryon_modifier",
    "CharmBaryon_Enhancement",
    "BeautyBaryon_Enhancement",
    "CharmStrange_Enhancement",
    "BeautyStrange_Enhancement",
    "BeautyCharm_Enhancement",
    "Strange_fraction",
    "Baryon_fraction",
    "P_qs_by_P_qq",
    "P_ss_by_P_qq",
    "P_di_1_by_P_di_0"
  };
  for (const auto& key : variation_keys) {
    m_variation_vectors[key] = hadpars->GetVariationVector(key);
  }

  m_n_flavour_variations = 1;
  static const std::vector<std::string> flavour_variation_keys = {
    "Strange_fraction", "Baryon_fraction", "P_qs_by_P_qq", "P_ss_by_P_qq", "P_di_1_by_P_di_0",
  };
  for (const auto& key : flavour_variation_keys) {
    m_n_flavour_variations = std::max(m_n_flavour_variations,
                                      m_variation_vectors[key].size());
  }

  m_n_gluon_variations = 1;
  static const std::vector<std::string> gluon_variation_keys = {
    "alphaG"
  };
  for (const auto& key : gluon_variation_keys) {
    m_n_gluon_variations = std::max(m_n_gluon_variations, m_variation_vectors[key].size());
  }

  m_n_cluster_variations = 1;
  static const std::vector<std::string> cluster_variation_keys = {
    "kT_0",
    "alphaL", "betaL", "gammaL",
    "alphaD", "betaD", "gammaD",
    "alphaB", "betaB", "gammaB",
    "alphaH", "betaH", "gammaH",
  };
  for (const auto& key : cluster_variation_keys) {
    m_n_cluster_variations = std::max(m_n_cluster_variations,
                                      m_variation_vectors[key].size());
  }

  m_n_soft_variations = 1;
  static const std::vector<std::string> soft_variation_keys = {
    "mass_exponent", "Singlet_Suppression",
    "Mixing_Angle_0+", "Mixing_Angle_1-", "Mixing_Angle_2+",
    "Multiplet_Meson_R0L0S0", "Multiplet_Meson_R0L0S1", "Multiplet_Meson_R0L0S2",
    "Multiplet_Meson_R0L1S0", "Multiplet_Meson_R0L1S1", "Multiplet_Meson_R0L2S2",
    "Multiplet_Baryon_R0L0S1/2", "Multiplet_Baryon_R1L0S1/2", "Multiplet_Baryon_R2L0S1/2",
    "Multiplet_Baryon_R1_1L0S1/2", "Multiplet_Baryon_R0L0S3/2",
    "eta_modifier", "eta_prime_modifier", "Singlet_Baryon_modifier",
    "CharmBaryon_Enhancement", "BeautyBaryon_Enhancement",
    "CharmStrange_Enhancement", "BeautyStrange_Enhancement", "BeautyCharm_Enhancement",
    "Strange_fraction", "Baryon_fraction", "P_qs_by_P_qq", "P_ss_by_P_qq", "P_di_1_by_P_di_0",
  };
  for (const auto& key : soft_variation_keys) {
    m_n_soft_variations = std::max(m_n_soft_variations, m_variation_vectors[key].size());
  }

  m_n_kt_variations = 1;
  static const std::vector<std::string> kt_variation_keys = {
    "kT_0", "kT_max"
  };
  for (const auto& key : kt_variation_keys) {
    m_n_kt_variations = std::max(m_n_kt_variations, m_variation_vectors[key].size());
  }

  m_n_promptdecay_variations = 1;
  static const std::vector<std::string> promptdecay_variation_keys = {
    "prompt_decay_exponent"
  };
  for (const auto& key : promptdecay_variation_keys) {
    m_n_promptdecay_variations = std::max(m_n_promptdecay_variations,
                                          m_variation_vectors[key].size());
  }

  m_n_variations = std::max({m_n_flavour_variations, m_n_gluon_variations,
                             m_n_cluster_variations, m_n_soft_variations,
                             m_n_kt_variations, m_n_promptdecay_variations});

  for (const auto& key : gluon_variation_keys) {
    auto& vec = m_variation_vectors[key];
    vec.resize(m_n_gluon_variations, vec[0]);
  }
  for (const auto& key : cluster_variation_keys) {
    auto& vec = m_variation_vectors[key];
    if (key == "kT_0") continue;
    vec.resize(m_n_cluster_variations, vec[0]);
  }
  for (const auto& key : soft_variation_keys) {
    auto& vec = m_variation_vectors[key];
    vec.resize(m_n_soft_variations, vec[0]);
  }
  for (const auto& key : kt_variation_keys) {
    auto& vec = m_variation_vectors[key];
    if (key == "kT_0") {
      vec.resize(std::max(m_n_cluster_variations,
                          m_n_kt_variations), vec[0]);
      continue;
    }
    vec.resize(m_n_kt_variations, vec[0]);
  }
  for (const auto& key : promptdecay_variation_keys) {
    auto& vec = m_variation_vectors[key];
    vec.resize(m_n_promptdecay_variations, vec[0]);
  }

  if (m_n_variations > 1) CheckVariationGuards();

  m_max_reweight_factor = hadpars->Get("max_reweight_factor");
  m_reweight_max_nsplit = hadpars->Switch("reweight_max_nsplit");
  ResetCall();
  ResetEvent();
  m_retry_weights.assign(m_n_variations, 1.);

  if (m_n_cluster_variations > 1) {
    std::vector<std::vector<double> > alpha, beta, gamma;
    for (int t=0; t<4; ++t) {
      alpha.push_back(m_variation_vectors.at(s_alpha[t]));
      beta.push_back(m_variation_vectors.at(s_beta[t]));
      gamma.push_back(m_variation_vectors.at(s_gamma[t]));
    }
    Fragmentation_Norm::CheckResolution(alpha,beta,gamma,
                                        m_variation_vectors.at("kT_0"));
  }
  m_cvals.resize(m_n_cluster_variations);
  m_logprobs.resize(m_n_cluster_variations);
}

void Hadronisation_Reweighting::CheckVariationGuards() {
  const std::vector<double>& ktmax = m_variation_vectors["kT_max"];
  for (size_t ivar=1; ivar<m_n_kt_variations; ++ivar) {
    if (ktmax[ivar] > ktmax[0]) {
      THROW(fatal_error, std::string("Reweighting of AHADIC only possible for downward variations of PT_MAX.\n")
                        + "Found PT_MAX variation " + std::to_string(ivar) + " = "
                        + std::to_string(ktmax[ivar]) + " > "
                        + std::to_string(ktmax[0]) + " = PT_MAX nominal.\n"
                        + "Please adjust your parameter variation settings.");
    }
  }
  for (const auto& kv : m_variation_vectors) {
    if (kv.first.rfind("Multiplet_", 0) != 0) continue;
    const std::vector<double>& wts = kv.second;
    if (wts[0] < 1.e-6) {
      for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
        if (wts[ivar] >= 1.e-6) {
          THROW(fatal_error, std::string("Reweighting of AHADIC not possible for multiplets switched off in the nominal run.\n")
                            + "Found " + kv.first + " variation " + std::to_string(ivar) + " = "
                            + std::to_string(wts[ivar]) + " with nominal weight "
                            + std::to_string(wts[0]) + ".\n"
                            + "Please adjust your parameter variation settings.");
        }
      }
    }
    else {
      for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
        if (wts[ivar] < 1.e-6) {
          THROW(fatal_error, std::string("Reweighting of AHADIC not possible for multiplets switched off by a variation.\n")
                            + "Found " + kv.first + " variation " + std::to_string(ivar) + " = "
                            + std::to_string(wts[ivar]) + " with nominal weight "
                            + std::to_string(wts[0]) + ".\n"
                            + "Switching a multiplet off changes the transition tables and their mass thresholds;\n"
                            + "use a small non-zero weight instead.\n"
                            + "Please adjust your parameter variation settings.");
        }
      }
    }
  }
  static const std::vector<std::pair<std::string, std::string>> popping_keys = {
    {"Strange_fraction", "STRANGE_FRACTION"},
    {"Baryon_fraction",  "BARYON_FRACTION"},
    {"P_qs_by_P_qq",     "P_QS_by_P_QQ_norm"},
    {"P_ss_by_P_qq",     "P_SS_by_P_QQ_norm"},
    {"P_di_1_by_P_di_0", "P_QQ1_by_P_QQ0"},
  };
  for (const auto& kv : popping_keys) {
    const std::vector<double>& vals = m_variation_vectors[kv.first];
    for (size_t ivar=1; ivar<m_n_flavour_variations; ++ivar) {
      if (vals[0] <= 0. && vals[ivar] > 0.) {
        THROW(fatal_error, std::string("Reweighting of AHADIC not possible for flavour popping switched off in the nominal run.\n")
                          + "Found " + kv.second + " variation " + std::to_string(ivar) + " = "
                          + std::to_string(vals[ivar]) + " with nominal value "
                          + std::to_string(vals[0]) + ".\n"
                          + "Please adjust your parameter variation settings.");
      }
    }
  }
  const std::vector<double>& zeta = m_variation_vectors["prompt_decay_exponent"];
  for (size_t ivar=1; ivar<m_n_promptdecay_variations; ++ivar) {
    if ((zeta[0] > 0.) != (zeta[ivar] > 0.)) {
      THROW(fatal_error, std::string("Reweighting of AHADIC prompt-decay exponent only possible within the stochastic mode (zeta > 0).\n")
                        + "Found PROMPT_DECAY_EXPONENT variation " + std::to_string(ivar) + " = "
                        + std::to_string(zeta[ivar]) + " with nominal "
                        + std::to_string(zeta[0]) + ".\n"
                        + "Please adjust your parameter variation settings.");
    }
  }
}

void Hadronisation_Reweighting::CheckTransitionGuard(
    const ATOOLS::Flavour& hadron, const std::vector<double>& weights,
    const double& threshold) const {
  if (weights[0] < threshold) {
    for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
      if (weights[ivar] >= threshold) {
        THROW(fatal_error, std::string("Reweighting of AHADIC not possible for hadron transitions ")
                    + "absent from the nominal transition tables.\n"
                    + "Variation " + std::to_string(ivar) + " is activating the hadron "
                    + ToString(hadron) + ", deactivated in the nominal run.\n"
                    + "Please adjust your parameter variation settings.");
      }
    }
    return;
  }
  for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
    if (weights[ivar] < threshold) {
      THROW(fatal_error, std::string("Reweighting of AHADIC not possible for hadron transitions ")
                  + "switched off by a variation.\n"
                  + "Variation " + std::to_string(ivar) + " is deactivating the hadron "
                  + ToString(hadron) + ", present in the nominal transition tables.\n"
                  + "Use a small non-zero weight instead.\n"
                  + "Please adjust your parameter variation settings.");
    }
  }
}

void Hadronisation_Reweighting::CheckPoppingGuard(
    const ATOOLS::Flavour& popped, const std::vector<double>& weights,
    const double& threshold) const {
  if (weights[0] < threshold) {
    for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
      if (weights[ivar] >= threshold) {
        THROW(fatal_error, std::string("Reweighting of AHADIC not possible for flavour popping ")
              + "absent from the nominal run.\n"
              + "Variation " + std::to_string(ivar) + " is activating popping of "
              + ToString(popped) + ", deactivated in the nominal run.\n"
              + "Please adjust your parameter variation settings.");
      }
    }
    return;
  }
  for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
    if (weights[ivar] < threshold) {
      THROW(fatal_error, std::string("Reweighting of AHADIC not possible for flavour popping ")
            + "switched off by a variation.\n"
            + "Variation " + std::to_string(ivar) + " is deactivating popping of "
            + ToString(popped) + ", active in the nominal run.\n"
            + "Use a small non-zero value instead.\n"
            + "Please adjust your parameter variation settings.");
    }
  }
}

void Hadronisation_Reweighting::CheckComponentGuard(
    const ATOOLS::Flavour& hadron, const std::vector<double>& amps,
    const double& threshold) const {
  if (dabs(amps[0]) > threshold) {
    for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
      if (dabs(amps[ivar]) <= threshold) {
        THROW(fatal_error, std::string("Reweighting of AHADIC not possible for wave function components ")
                          + "switched off by a variation.\n"
                          + "The mixing-angle variation " + std::to_string(ivar) + " is deactivating a component of "
                          + ToString(hadron) + ", active in the nominal run.\n"
                          + "Please adjust your parameter variation settings.");
      }
    }
    return;
  }
  for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
    if (dabs(amps[ivar]) > threshold) {
      THROW(fatal_error, std::string("Reweighting of AHADIC not possible for wave function components ")
                        + "absent from the nominal run.\n"
                        + "The mixing-angle variation " + std::to_string(ivar) + " is activating a component of "
                        + ToString(hadron) + ", deactivated in the nominal run.\n"
                        + "Please adjust your parameter variation settings.");
    }
  }
}

std::vector<double>
Hadronisation_Reweighting::GetVariationVector(const std::string& keyword) const {
  auto piter = m_variation_vectors.find(keyword);
  if (piter != m_variation_vectors.end()) return piter->second;
  THROW(fatal_error, "Keyword " + keyword +
                     " not found in Hadronisation_Reweighting vector map.");
}

void Hadronisation_Reweighting::ResetCall() {
  m_call_variation_weights.assign(m_n_variations, 1.);
  m_call_variation_weights_raw.assign(m_n_variations, 1.);
  m_flavour_weights.assign(m_n_flavour_variations, 1.);
  m_gluon_weights.assign(m_n_gluon_variations, 1.);
  m_cluster_weights.assign(m_n_cluster_variations, 1.);
  m_soft_weights.assign(m_n_soft_variations, 1.);
  m_kt_weights.assign(m_n_kt_variations, 1.);
  m_promptdecay_weights.assign(m_n_promptdecay_variations, 1.);
}

void Hadronisation_Reweighting::ResetEvent() {
  m_event_variation_weights.assign(m_n_variations, 1.);
  m_event_variation_weights_raw.assign(m_n_variations, 1.);
}

void Hadronisation_Reweighting::FlavourSelectionReweighting(
    const std::vector<double>& probs) {
  if (m_n_flavour_variations <= 1) return;
  for (size_t ivar=1; ivar<m_n_flavour_variations; ++ivar) {
    m_flavour_weights[ivar] *= probs[ivar] / probs[0];
  }
}

void Hadronisation_Reweighting::GluonSplittingReweighting(
    const std::vector<double>& probs) {
  // also for z that CalculateXY rejects later, that rejection is outside
  // the accept/reject loop
  if (m_n_gluon_variations <= 1) return;
  for (size_t ivar=1; ivar<m_n_gluon_variations; ++ivar) {
    m_gluon_weights[ivar] *= probs[ivar] / probs[0];
  }
}

void Hadronisation_Reweighting::ClusterSplittingReweighting(
    const std::vector<double>& logprobs) {
  if (m_n_cluster_variations <= 1) return;
  for (size_t ivar=1; ivar<m_n_cluster_variations; ++ivar) {
    const double ratio = std::exp(logprobs[ivar] - logprobs[0]);
    if (std::isfinite(ratio)) {
      m_cluster_weights[ivar] *= ratio;
    }
  }
}

void Hadronisation_Reweighting::ClusterZReweighting(const int type, const double z,
                                                    const double zmin,
                                                    const double zmax,
                                                    const double betafac,
                                                    const double scale) {
  if (ClusterLogDensities(type,z,zmin,zmax,betafac,scale))
    ClusterSplittingReweighting(m_logprobs);
}

void Hadronisation_Reweighting::ClusterPairReweighting(const int * type,
                                                       const double * z,
                                                       const double * zmin,
                                                       const double * zmax,
                                                       Z_Pair_Selector & pairs,
                                                       const double betafac,
                                                       const double scale) {
  if (!ClusterLogDensities(type[0],z[0],zmin[0],zmax[0],betafac,scale)) return;
  std::vector<double> logprobs(m_logprobs);
  if (!ClusterLogDensities(type[1],z[1],zmin[1],zmax[1],betafac,scale)) return;
  const size_t nvar = m_n_cluster_variations;
  const std::vector<double> & kt0 = m_variation_vectors.at("kT_0");
  std::vector<double> alpha[2], beta[2], c[2], pz;
  for (int k=0;k<2;++k) {
    const std::vector<double> & al = m_variation_vectors.at(s_alpha[type[k]]);
    const std::vector<double> & be = m_variation_vectors.at(s_beta[type[k]]);
    const std::vector<double> & ga = m_variation_vectors.at(s_gamma[type[k]]);
    for (size_t ivar=0; ivar<nvar; ++ivar) {
      alpha[k].push_back(al[ivar]);
      beta[k].push_back(be[ivar]*betafac);
      c[k].push_back(Z_Pair_Selector::Exponent(ga[ivar],sqr(kt0[ivar]),scale));
    }
  }
  pairs.Pz(alpha,beta,c,pz);
  for (size_t ivar=0; ivar<nvar; ++ivar)
    logprobs[ivar] += m_logprobs[ivar]-(pz[ivar]>0.?std::log(pz[ivar]):1.e300);
  ClusterSplittingReweighting(logprobs);
}

bool Hadronisation_Reweighting::ClusterLogDensities(const int t, const double z,
                                                    const double zmin,
                                                    const double zmax,
                                                    const double betafac,
                                                    const double scale) {
  if (!(zmin>0.) || !(zmax<1.) || !(z>zmin) || !(z<zmax)) return false;
  const std::vector<double> & alpha = m_variation_vectors.at(s_alpha[t]);
  const std::vector<double> & beta  = m_variation_vectors.at(s_beta[t]);
  const std::vector<double> & gamma = m_variation_vectors.at(s_gamma[t]);
  const std::vector<double> & kt0   = m_variation_vectors.at("kT_0");
  double cmin = std::numeric_limits<double>::max(), cmax = 0.;
  size_t ipeak = 0;
  for (size_t ivar=0; ivar<m_n_cluster_variations; ++ivar) {
    m_cvals[ivar] = Z_Pair_Selector::Exponent(gamma[ivar],sqr(kt0[ivar]),scale);
    const double ac = dabs(m_cvals[ivar]);
    if (ac<cmin) cmin = ac;
    if (ac>cmax) { cmax = ac; ipeak = ivar; }
  }
  m_fragnorm.SetRange(zmin,zmax,alpha[ipeak],beta[ipeak]*betafac,cmin,cmax);
  const double logz = std::log(z), log1mz = std::log1p(-z), invz = 1./z;
  for (size_t ivar=0; ivar<m_n_cluster_variations; ++ivar) {
    const double a = alpha[ivar], b = beta[ivar]*betafac, c = m_cvals[ivar];
    m_logprobs[ivar] = (a*logz + b*log1mz - c*invz) - m_fragnorm(a,b,c);
  }
  return true;
}

void Hadronisation_Reweighting::KTSelectionReweighting(
    const std::vector<double>& probs) {
  if (m_n_kt_variations <= 1) return;
  for (size_t ivar=1; ivar<m_n_kt_variations; ++ivar) {
    m_kt_weights[ivar] *= probs[ivar] / probs[0];
  }
}

void Hadronisation_Reweighting::SoftClusterReweighting(
    const std::vector<double>& probs) {
  if (m_n_soft_variations <= 1) return;
  for (size_t ivar=1; ivar<m_n_soft_variations; ++ivar) {
    const double ratio = probs[ivar] / probs[0];
    if (std::isfinite(ratio)) {
      m_soft_weights[ivar] *= ratio;
    }
  }
}

void Hadronisation_Reweighting::PromptDecayReweighting(
    const bool decayed, const std::vector<double>& probs) {
  if (m_n_promptdecay_variations <= 1) return;
  for (size_t ivar=1; ivar<m_n_promptdecay_variations; ++ivar) {
    m_promptdecay_weights[ivar] *= decayed ?
      probs[ivar] / probs[0] : (1. - probs[ivar]) / (1. - probs[0]);
  }
}

void Hadronisation_Reweighting::ApplyVariationWeights(ATOOLS::Blob * blob) {
  // several calls per event, the cap acts on their product, retries included
  for (size_t ivar=1; ivar<m_n_variations; ++ivar) {
    double w_total = CallWeight(ivar) * m_retry_weights[ivar];
    if (!std::isfinite(w_total)) {
      msg_Error() << METHOD << ": non-finite variation weight, resetting to 1\n";
      w_total = 1.0;
    }
    m_call_variation_weights_raw[ivar] = w_total;

    const double raw_old    = m_event_variation_weights_raw[ivar];
    const double capped_old = m_event_variation_weights[ivar];
    const double raw_new    = raw_old * w_total;
    const double capped_new =
        (m_max_reweight_factor > 0. && raw_new > m_max_reweight_factor) ?
        m_max_reweight_factor : raw_new;

    double factor;
    if (capped_new == raw_new && capped_old == raw_old) {
      factor = w_total;
    }
    else if (capped_old > 0.) {
      factor = capped_new / capped_old;
    }
    else {
      factor = 1.;
    }
    if (!std::isfinite(factor)) {
      msg_Error() << METHOD << ": non-finite cutoff correction for variation v"
                  << ivar << ", leaving the accumulated weight untouched\n";
      factor = 1.;
    }
    m_call_variation_weights[ivar] = factor;
  }
  if (blob != NULL) {
    m_retry_weights.assign(m_n_variations, 1.);
    auto wgtmap = (*blob)["WeightsMap"]->Get<Weights_Map>();
    CombineSoftPhysicsVariations(wgtmap, m_call_variation_weights);
    blob->AddData("WeightsMap", new Blob_Data<Weights_Map>(wgtmap));
    for (size_t ivar=1; ivar<m_n_variations; ++ivar) {
      m_event_variation_weights[ivar]     *= m_call_variation_weights[ivar];
      m_event_variation_weights_raw[ivar] *= m_call_variation_weights_raw[ivar];
    }
  }
  ResetCall();
}

double Hadronisation_Reweighting::CallWeight(const size_t ivar) const {
  double w = 1.;
  w *= ivar < m_n_cluster_variations ? m_cluster_weights[ivar] : 1.;
  w *= ivar < m_n_gluon_variations ? m_gluon_weights[ivar] : 1.;
  w *= ivar < m_n_flavour_variations ? m_flavour_weights[ivar] : 1.;
  w *= ivar < m_n_kt_variations ? m_kt_weights[ivar] : 1.;
  w *= ivar < m_n_soft_variations ? m_soft_weights[ivar] : 1.;
  w *= ivar < m_n_promptdecay_variations ? m_promptdecay_weights[ivar] : 1.;
  return w;
}

void Hadronisation_Reweighting::FinishEvent(const bool retry) {
  // a retry drops the blobs and with them the weights of this attempt, keep
  // them for the next attempt, otherwise the variations are biased
  if (retry)
    for (size_t ivar=1; ivar<m_n_variations; ++ivar)
      m_retry_weights[ivar] *= m_event_variation_weights_raw[ivar]*CallWeight(ivar);
  else m_retry_weights.assign(m_n_variations, 1.);
  ResetEvent();
}
