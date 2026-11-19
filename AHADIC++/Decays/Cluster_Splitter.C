#include "AHADIC++/Decays/Cluster_Splitter.H"
#include "AHADIC++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/MyStrStream.H"
#include <limits>
#include <string>

using namespace AHADIC;
using namespace ATOOLS;
using namespace std;

Cluster_Splitter::Cluster_Splitter(list<Cluster *> * cluster_list,
				   Soft_Cluster_Handler * softclusters,
				   Flavour_Selector     * flavourselector,
				   KT_Selector          * ktselector,
				   Hadronisation_Reweighting   * reweighting) :
  Splitter_Base(cluster_list,softclusters,flavourselector,ktselector,
		reweighting)
{
}

void Cluster_Splitter::Init() {
  Splitter_Base::Init();
  m_defmode  = hadpars->Switch("ClusterSplittingForm");
  m_beammode = hadpars->Switch("RemnantSplittingForm");
  if (p_reweighting->Active() && (m_defmode != 2 || m_beammode != 2)) {
    THROW(fatal_error, std::string("Reweighting of AHADIC only ported for cluster splitting mode 2.\n")
                      + "Found CLUSTER_SPLITTING_MODE = " + std::to_string(m_defmode)
                      + ", REMNANT_CLUSTER_MODE = " + std::to_string(m_beammode) + ".\n"
                      + "Please adjust your settings.");
  }

  m_alpha[0] = hadpars->Get("alphaL");
  m_beta[0]  = hadpars->Get("betaL");
  m_gamma[0] = hadpars->Get("gammaL");
  m_alpha[1] = hadpars->Get("alphaH");
  m_beta[1]  = hadpars->Get("betaH");
  m_gamma[1] = hadpars->Get("gammaH");
  m_alpha[2] = hadpars->Get("alphaD");
  m_beta[2]  = hadpars->Get("betaD");
  m_gamma[2] = hadpars->Get("gammaD");
  m_alpha[3] = hadpars->Get("alphaB");
  m_beta[3]  = hadpars->Get("betaB");
  m_gamma[3] = hadpars->Get("gammaB");
  m_kt02     = sqr(hadpars->Get("kT_0"));
  m_analyse  = false; //hadpars->Switch("Analysis");
  if (m_analyse) {
    m_histograms[string("kt")]      = new Histogram(0,0.,5.,100);
    m_histograms[string("z1")]      = new Histogram(0,0.,1.,100);
    m_histograms[string("z2")]      = new Histogram(0,0.,1.,100);
    m_histograms[string("mass")]    = new Histogram(0,0.,100.,200);
    m_histograms[string("Rmass")]   = new Histogram(0,0.,2.,100);
    m_histograms[string("kt_0")]    = new Histogram(0,0.,5.,100);
    m_histograms[string("z1_0")]    = new Histogram(0,0.,1.,100);
    m_histograms[string("z2_0")]    = new Histogram(0,0.,1.,100);
    m_histograms[string("mass_0")]  = new Histogram(0,0.,100.,200);
    m_histograms[string("Rmass_0")] = new Histogram(0,0.,2.,100);
  }
}

bool Cluster_Splitter::MakeLongitudinalMomenta() {
  if (!CalculateLimits()) return false;
  FixCoefficients();
  switch (m_mode) {
  case 3:
    return MakeLongitudinalMomentaZ();
  case 2:
    return MakeLongitudinalMomentaZSimple();
  case 1:
    return MakeLongitudinalMomentaMassSimple();
  case 0:
  default:
    return MakeLongitudinalMomentaMass();
  }
  return false;
}

void Cluster_Splitter::FixCoefficients() {
  // this is where the magic happens.
  m_mode = m_defmode;
  double sum_mass = 0, massfac;
  double threshold = p_softclusters->DecayThreshold(p_part[0]->Flavour(),p_part[1]->Flavour());
  for (size_t i=0;i<2;i++) {
    Proto_Particle * part = p_part[i];
    Flavour flav = part->Flavour();
    massfac      = 1.;
    size_t flcnt = 0;
    if (p_part[i]->IsLeading() ||
	(m_defmode==0 && p_part[1-i]->IsLeading())) {
      flcnt   = 1;
      massfac = 2.;
    }
    else if (flav.IsDiQuark())
      flcnt = 2;
    if (part->IsBeam()) {
      flcnt  = 3;
      m_mode = m_beammode;
    }
    m_type[i] = flcnt;
    sum_mass += massfac * p_constituents->Mass(flav);
  }
  m_masses = Max(1.,sum_mass);
  m_betafac = threshold/m_Q;
}

bool Cluster_Splitter::CalculateLimits() {
  // Masses from Splitter_Base:
  // - constitutents:
  //   m_mass[0,1] and m_m2[0,1] = sqr(m_mass[0,1]), m_popped_mass, m_popped_mass2
  //   m_msum[0,1] = mass+mass for the pairs, m_msum2[0,1] = sqr(m_msum[0,1])
  // - hadrons:
  //   m_minQ[0,1] is lightest single or double transition (double for di-di pairs)
  //   m_mdec is lightest decay transition
  for (size_t i=0;i<2;i++) m_m2min[i] = Min(m_minQ2[i],m_mdec2[i]);
  const double arg = sqr(m_Q2-m_m2min[0]-m_m2min[1])-
                     4.*(m_m2min[0]+m_kt2)*(m_m2min[1]+m_kt2);
  if (arg<0.) return false;
  const double lambda = sqrt(arg);
  for (size_t i=0;i<2;i++) {
    double centre = m_Q2-m_m2min[1-i]+m_m2min[i];
    m_zmin[i]  = (centre-lambda)/(2.*m_Q2);
    m_zmax[i]  = (centre+lambda)/(2.*m_Q2);
    m_mean[i]  = sqrt(m_kt02);
    m_sigma[i] = sqrt(m_kt02);
  }
  return true;
}

bool Cluster_Splitter::MakeLongitudinalMomentaZ() {
  size_t maxcounts=1000;
  while ((maxcounts--)>0) {
    if (MakeLongitudinalMomentaZSimple()) {
      double weight=1.;
      for (size_t i=0;i<2;i++) {
	if (m_gamma[m_type[i]]>1.e-4) {
	  double DeltaM2 = m_R2[i]-m_minQ2[i];
	  weight *= DeltaM2>0.?exp(-m_gamma[m_type[i]]*DeltaM2/m_sigma[i]):0.;
	}
      }
      if (weight>=ran->Get()) return true;
    }
  }
  return false;
}

bool Cluster_Splitter::MakeLongitudinalMomentaZSimple() {
  // z0 and z1 are drawn inside the allowed region, where both new clusters
  // lie above their lightest hadron pair (see Z_Pair_Selector), so only an
  // empty region costs a new flavour and kt.  Clusters with a heavy or a
  // leading parton draw (z0,z1) ~ f0 f1 on the region, all others draw one z
  // on its live interval and the other one in the window it leaves, in
  // random order.
  static const double heavy_mass = 1.5;
  m_zpairs.SetRegion(m_Q2,m_kt2,m_mdec2,m_zmin,m_zmax);
  const bool pair = (Max(m_mass[0],m_mass[1])>heavy_mass ||
                     p_part[0]->IsLeading() || p_part[1]->IsLeading());
  const int i = (pair || ran->Get()<0.5) ? 0 : 1, j = 1-i;
  if (!m_zpairs.Live(i)) return false;
  if (!pair) {
    m_z[i] = SelectZ(m_zpairs.Lower(i),m_zpairs.Upper(i),i);
    if (m_z[i] < 0.) return false;
    m_z[j] = SelectZ(m_zpairs.Lower(j,m_z[i]),m_zpairs.Upper(j,m_z[i]),j);
    if (m_z[j] < 0.) return false;
  }
  else {
    double alpha[2], beta[2], c[2];
    for (int k=0;k<2;++k) {
      const int t = m_type[k];
      alpha[k] = m_alpha[t];
      beta[k]  = m_beta[t]*m_betafac;
      c[k]     = Z_Pair_Selector::Exponent(m_gamma[t],m_kt02,
                                           m_kt2+m_masses*m_masses);
    }
    if (!m_zpairs(alpha,beta,c,m_z)) {
      // no pair found, the cluster decays into two hadrons instead
      if (m_zpairs.GaveUp()) m_giveup = true;
      return false;
    }
  }
  for (size_t i=0;i<2;i++) m_R2[i] = m_z[i]*(1.-m_z[1-i])*m_Q2-m_kt2;
  if (m_R2[0]<m_mdec2[0]+m_kt2 || m_R2[1]<m_mdec2[1]+m_kt2) return false;
  if (pair && p_reweighting->DoClusterSplittingReweighting(m_nsplit))
    p_reweighting->ClusterPairReweighting(m_type,m_z,m_zmin,m_zmax,m_zpairs,
                                          m_betafac,m_kt2+m_masses*m_masses);
  return true;
}

bool Cluster_Splitter::CheckKinematics() {
  for (size_t i=0;i<2;i++) {
    if(m_z[i] < m_zmin[i] || m_zmax[i] < m_z[i])
      return false;
    m_R2[i] = m_z[i]*(1.-m_z[1-i])*m_Q2-m_kt2;
    if (m_R2[i]<m_mdec2[i]+m_kt2)
      return false;
  }
  return true;
}

double Cluster_Splitter::FragmentationFunction(double z, double zmin, double zmax,
					       int cnt) {
  const auto type {m_type[cnt]};
  return FragmentationFunction(z, zmin, zmax,
			       m_alpha[type], m_beta[type]*m_betafac,
			       m_gamma[type], m_kt02);
}

double Cluster_Splitter::FragmentationFunction(double z, double zmin, double zmax,
					       double alpha, double beta,
					       double gamma, double kt02) {
  // f(z)/max f on [zmin,zmax], the acceptance probability of SelectZ; the
  // expressions fix the random number sequence, keep them as they are
  if (m_mode == 2) {
    const double c = Z_Pair_Selector::Exponent(gamma,kt02,
                                               m_kt2+m_masses*m_masses);
    // max f is at an end or at a root of (alpha+beta) z^2 - (alpha-c) z - c
    double probe[4] = { zmin, zmax, 0., 0. };
    size_t nprobe = 2;
    const double A = alpha + beta;
    if (std::abs(A) > 1e-10) {
      const double disc = sqr(alpha - c) + 4. * A * c;
      if (disc >= 0.) {
        for (const double sign : {1., -1.}) {
          const double z_crit = ((alpha - c) + sign * sqrt(disc)) / (2. * A);
          if (z_crit > zmin && z_crit < zmax)
            probe[nprobe++] = z_crit;
        }
      }
    } else if (std::abs(alpha - c) > 1e-10) {
      const double z_crit = c / (c - alpha);
      if (z_crit > zmin && z_crit < zmax)
        probe[nprobe++] = z_crit;
    }
    auto g = [&](double _z) {
      return pow(_z, alpha) * pow(1.-_z, beta) * exp(-c / _z);
    };
    auto lg = [&](double _z) {
      return alpha*std::log(_z) + beta*std::log1p(-_z) - c/_z;
    };
    // all trials of one SelectZ share interval and shape: keep the maximum
    if (zmin==m_normkey[0] && zmax==m_normkey[1] && alpha==m_normkey[2] &&
        beta==m_normkey[3] && c==m_normkey[4])
      return m_lognorm ? std::min(1.0, std::exp(lg(z) - m_norm))
                       : std::min(1.0, g(z) / m_norm);
    m_normkey[0] = zmin; m_normkey[1] = zmax;
    m_normkey[2] = alpha; m_normkey[3] = beta; m_normkey[4] = c;
    double norm = std::max(g(probe[0]), g(probe[1]));
    for (size_t i=2; i<nprobe; ++i) norm = std::max(norm, g(probe[i]));
    m_lognorm = !(norm >= std::numeric_limits<double>::min() && std::isfinite(norm));
    if (!m_lognorm) {
      m_norm = norm;
      return std::min(1.0, g(z) / norm);
    }

    // exp(-c/z) under- or overflows at all probes (about 1 in 7e6 draws):
    // the same comparison in log space, otherwise every trial would be
    // accepted and z drawn flat
    double lognorm = std::max(lg(probe[0]), lg(probe[1]));
    for (size_t i=2; i<nprobe; ++i) lognorm = std::max(lognorm, lg(probe[i]));
    m_norm = lognorm;
    return std::min(1.0, std::exp(lg(z) - lognorm));
  }

  // f(z) = z^alpha (1-z)^beta, interior maximum at alpha/(alpha+beta)
  auto f = [&](double _z) {
    return pow(_z, alpha) * pow(1.-_z, beta);
  };
  double norm = std::max(f(zmin), f(zmax));
  if (std::abs(alpha + beta) > 1e-10) {
    const double z_mode = alpha / (alpha + beta);
    if (z_mode > zmin && z_mode < zmax)
      norm = std::max(norm, f(z_mode));
  }
  return std::min(1.0, f(z) / norm);
}

double Cluster_Splitter::
WeightFunction(const double & z,const double & zmin,const double & zmax,
	       const unsigned int & cnt) {
  return FragmentationFunction(z, zmin, zmax, cnt);
}

void Cluster_Splitter::ZAccepted(const double & z,
				 const double & zmin,const double & zmax,
				 const unsigned int & cnt) {
  // the accepted z has the density f(z)/int f, whatever the rejections
  if(!p_reweighting->DoClusterSplittingReweighting(m_nsplit)) return;
  p_reweighting->ClusterZReweighting(m_type[cnt],z,zmin,zmax,m_betafac,
                                     m_kt2+m_masses*m_masses);
}

bool Cluster_Splitter::RecalculateZs() {
  double e12  = (m_R2[0]+m_kt2)/m_Q2, e21 = (m_R2[1]+m_kt2)/m_Q2;
  double disc = sqr(1-e12-e21)-4.*e12*e21;
  if (disc<0.) return false;
  disc = sqrt(disc);
  m_z[0] = (1.+e12-e21+disc)/2.;
  m_z[1] = (1.-e12+e21+disc)/2.;
  return true;
}

bool Cluster_Splitter::MakeLongitudinalMomentaMassSimple() {
  bool success;
  long int trials = 1000;
  do {
    for (size_t i=0;i<2;i++) {
      m_R2[i] = sqr(m_minQ[i] + DeltaM(i));
      if (m_R2[i]<=m_mdec2[i]+m_kt2) {
	m_R2[i] = m_minQ2[i]+m_kt2; //Min(m_minQ2[i],m_mdec2[i])+m_kt2;
      }
    }
    success = m_R2[0]+m_R2[1]<m_Q2 && RecalculateZs();
  } while ((trials--)>0 && !success);
  return success;
}

bool Cluster_Splitter::MakeLongitudinalMomentaMass() {
  size_t maxcounts=1000;
  while ((maxcounts--)>0) {
    if (MakeLongitudinalMomentaMassSimple()) {
      double weight=1.;
      for (size_t i=0;i<2;i++) {
	if (m_alpha[m_type[i]]>1.e-4) weight *= pow(m_z[i],m_alpha[m_type[i]]);
	const double beta = m_beta[m_type[i]]*m_betafac;
	if (beta>1.e-4)  weight *= pow(1.-m_z[i],beta);
      }
      if (weight>=ran->Get()) return true;
    }
  }
  return false;
}

double Cluster_Splitter::DeltaM(const size_t & cl) {
  double deltaM, deltaMmax = m_Q-sqrt(m_m2min[0])-sqrt(m_m2min[1]);
  double sigma = 1./(m_type[cl] * sqrt(m_kt02));
  double arg  =  1.-exp(-sigma * deltaMmax);
  long int trials = 1000;
  do {
    // Weibull distribution
    //deltaM = sqrt(offset+pow(-log(ran->Get()),1./m_a[cl])*lambda);
    // Normal distribution
    //deltaM = mean + sigma * ran->GetGaussian();
    // Log-Normal distribution
    //deltaM = exp(log(mean)+log(sigma)*ran->GetGaussian());
    // simple exponential
    deltaM = -1./sigma*log(1.-ran->Get()*arg);
  } while ((deltaM>deltaMmax) && (trials--)>0);
  return trials>0?deltaM:0.;
}


bool Cluster_Splitter::FillParticlesInLists() {
  size_t shuffle = MakeAndCheckClusters();
  if (shuffle && !MakeNewMomenta(shuffle)) return false;
  for (size_t i=0;i<2;i++) {
    if (shuffle&(i+1)) FillHadronAndDeleteCluster(i);
    else if (shuffle)  UpdateAndFillCluster(i);
    else p_cluster_list->push_back(p_out[i]);
  }
  return true;
}

size_t Cluster_Splitter::MakeAndCheckClusters() {
  size_t  shuffle = 0;
  for (size_t i=0;i<2;i++) {
    p_out[i]     = MakeCluster(i);
    m_mom[i]     = p_out[i]->Momentum();
    m_mass2[i]   = m_mom[i].Abs2();
    if (p_softclusters->PromptTransit(p_out[i],m_fl[i])) shuffle += (i+1);
    else m_fl[i] = Flavour(kf_none);
  }
  return shuffle;
}

bool Cluster_Splitter::MakeNewMomenta(size_t shuffle) {
  double mt2[2], alpha[2], beta[2];
  for (size_t i=0;i<2;i++) {
    mt2[i]    = (shuffle&(i+1) ? sqr(m_fl[i].Mass()) : m_mass2[i] ) + m_kt2;
  }
  // Kallen positivity: the radicand is < 0 when sqrt(m_Q2) < mt[0]+mt[1].
  // Bail out (caller retries the splitting) instead of producing NaN momenta.
  double radicand = sqr(m_Q2+mt2[0]-mt2[1])-4.*m_Q2*mt2[0];
  if (radicand<0.) return false;
  alpha[0]    = ((m_Q2+mt2[0]-mt2[1])+sqrt(radicand))/(2.*m_Q2);
  beta[0]     = mt2[0]/(m_Q2*alpha[0]);
  alpha[1]    = 1.-alpha[0];
  beta[1]     = 1.-beta[0];
  m_newmom[0] = m_E*(alpha[0]*s_AxisP + beta[0]*s_AxisM)+m_ktvec;
  m_newmom[1] = Vec4D(m_Q,0.,0.,0.)-m_newmom[0];
  return true;
}

void Cluster_Splitter::FillHadronAndDeleteCluster(size_t i) {
  delete p_out[i];
  m_rotat.RotateBack(m_newmom[i]);
  m_boost.BoostBack(m_newmom[i]);
  p_softclusters->GetHadrons()->push_back(new Proto_Particle(m_fl[i],m_newmom[i],false));
}

void Cluster_Splitter::UpdateAndFillCluster(size_t i) {
  Poincare BoostIn(m_mom[i]);
  Poincare BoostOut(m_newmom[i]);
  //Vec4D check(0.,0.,0.,0.);
  for (size_t j=0;j<2;j++) {
    Vec4D partmom = (*p_out[i])[j]->Momentum();
    BoostIn.Boost(partmom);
    BoostOut.BoostBack(partmom);
    m_rotat.RotateBack(partmom);
    m_boost.BoostBack(partmom);
    //check += partmom;
    (*p_out[i])[j]->SetMomentum(partmom);
  }
  m_rotat.RotateBack(m_newmom[i]);
  m_boost.BoostBack(m_newmom[i]);
  p_out[i]->SetMomentum(m_newmom[i]);
  p_cluster_list->push_back(p_out[i]);
}

Cluster * Cluster_Splitter::MakeCluster(size_t i) {
  double lca   = (i==0? m_z[0]  : 1.-m_z[0] );
  double lcb   = (i==0? m_z[1]  : 1.-m_z[1] );
  double sign  = (i==0?    1. : -1.);
  double R02   = m_m2[i]+(m_popped_mass2+m_kt2);
  double ab    = 4.*m_m2[i]*(m_popped_mass2+m_kt2);
  double x = 1.;
  if (sqr(m_R2[i]-R02)>ab) {
    double centre = (m_R2[i]+m_m2[i]-(m_popped_mass2+m_kt2))/(2.*m_R2[i]);
    double lambda = Lambda(m_R2[i],m_m2[i],m_popped_mass2+m_kt2);
    x = (i==0)? centre+lambda : centre-lambda;
  }
  double y      = m_m2[i]/(x*m_R2[i]);
  // This is the overall cluster momentum - we do not need it - and its
  // individual components, i.e. the momenta of the Proto_Particles
  // it is made of.
  Vec4D newmom11 = (m_E*(     x*lca*s_AxisP+     y*(1.-lcb)*s_AxisM));
  Vec4D newmom12 = (m_E*((1.-x)*lca*s_AxisP+(1.-y)*(1.-lcb)*s_AxisM) +
		    sign * m_ktvec);
  Vec4D clumom = m_E*(lca*s_AxisP + (1.-lcb)*s_AxisM) + sign * m_ktvec;

  // back into lab system
  m_rotat.RotateBack(newmom11);
  m_boost.BoostBack(newmom11);
  m_rotat.RotateBack(newmom12);
  m_boost.BoostBack(newmom12);
  p_part[i]->SetMomentum(newmom11);

  Proto_Particle * newp =
    new Proto_Particle(m_newflav[i],newmom12,false,
		       p_part[0]->IsBeam()||p_part[1]->IsBeam());
  newp->SetKT2_Max(m_kt2);
  Cluster * cluster;
  if (i==0) cluster = new Cluster(p_part[0],newp);
  if (i==1) cluster = new Cluster(newp,p_part[1]);
  cluster->m_nsplit = m_nsplit + 1;
  newp->SetGeneration(p_part[i]->Generation()+1);
  p_part[i]->SetGeneration(p_part[i]->Generation()+1);
  if (m_analyse) {
    if (m_Q>91.) {
      if (i==1) {
	m_histograms[string("kt_0")]->Insert(sqrt(m_kt2));
	m_histograms[string("z1_0")]->Insert(m_z[0]);
	m_histograms[string("z2_0")]->Insert(m_z[1]);
      }
      m_histograms[string("mass_0")]->Insert(sqrt(m_R2[i]));
      m_histograms[string("Rmass_0")]->Insert(2.*sqrt(m_R2[i]/m_Q2));
    }
    else {
      if (i==1) {
	m_histograms[string("kt")]->Insert(sqrt(m_kt2));
	m_histograms[string("z1")]->Insert(m_z[0]);
	m_histograms[string("z2")]->Insert(m_z[1]);
      }
      m_histograms[string("mass")]->Insert(sqrt(m_R2[i]));
      m_histograms[string("Rmass")]->Insert(2.*sqrt(m_R2[i]/m_Q2));
    }
  }
  return cluster;
}

