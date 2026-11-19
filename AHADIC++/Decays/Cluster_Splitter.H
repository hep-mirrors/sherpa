#ifndef AHADIC_Decays_Cluster_Splitter_H
#define AHADIC_Decays_Cluster_Splitter_H

#include "AHADIC++/Tools/Splitter_Base.H"
#include "AHADIC++/Tools/Z_Pair_Selector.H"

namespace AHADIC {
  class Cluster_Splitter : public Splitter_Base {
  private:
    int    m_mode, m_defmode, m_beammode;
    double m_alpha[4], m_beta[4], m_gamma[4], m_kt02;
    int    m_type[2];

    double m_R2[2], m_mean[2], m_sigma[2], m_m2min[2], m_masses, m_betafac;

    // allowed region and pair draw of the z, see MakeLongitudinalMomentaZSimple
    Z_Pair_Selector m_zpairs;
    // maximum of the nominal f on the last interval, see FragmentationFunction
    double m_normkey[5] {-1.,-1.,0.,0.,0.}, m_norm {0.};
    bool   m_lognorm {false};

    Cluster *       p_out[2];
    ATOOLS::Vec4D   m_mom[2], m_newmom[2];
    ATOOLS::Flavour m_fl[2];
    double          m_mass2[2];

    bool   MakeLongitudinalMomenta();
    bool   MakeLongitudinalMomentaZ();
    bool   MakeLongitudinalMomentaZSimple();
    bool   MakeLongitudinalMomentaMass();
    bool   MakeLongitudinalMomentaMassSimple();
    double DeltaM(const size_t & cl);
    void   FixCoefficients();
    bool   CalculateLimits();
    bool   FillParticlesInLists();
    size_t MakeAndCheckClusters();
    bool   MakeNewMomenta(size_t shuffle);
    void   FillHadronAndDeleteCluster(size_t i);
    void   UpdateAndFillCluster(size_t i);
    bool   RecalculateZs();
    bool   CheckKinematics();
    Cluster * MakeCluster(size_t i);
    double FragmentationFunction(double z, double zmin, double zmax,
				 double alpha, double beta,
				 double gamma, double kt02);
    double FragmentationFunction(double z, double zmin, double zmax,
				 int cnt);
  public:
    // number of splittings that led to the cluster, see REWEIGHT_MAX_NSPLIT
    int m_nsplit {0};
    Cluster_Splitter(std::list<Cluster *> * cluster_list,
		     Soft_Cluster_Handler * softclusters,
		     Flavour_Selector     * flavourselector,
		     KT_Selector          * ktselector,
		     Hadronisation_Reweighting * reweighting);
    void   Init();
    double WeightFunction(const double & z,
			  const double & zmin,const double & zmax,
			  const unsigned int & cnt);
    void   ZAccepted(const double & z,
		     const double & zmin,const double & zmax,
		     const unsigned int & cnt);
  };
}

#endif
