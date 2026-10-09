#include "YFS/Main/ISR.H"

#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Scoped_Settings.H"

#include <iostream>


#include <algorithm>
using namespace YFS;
using namespace ATOOLS;
using namespace MODEL;
using namespace std;
// #define YFS_DEBUG


ISR::ISR()
{
  m_Kmin = sqrt(m_s) * (m_isrcut) / 2.;
  m_Kmax = sqrt(m_s * (1. - m_isrcut));
  m_cut = 1.; // set to 0 if anything fails to pass cuts
  m_nsuccess = 0;
  m_nfail = 0;
  m_ntotal = 0;
}

ISR::~ISR() {
}

void ISR::SetS(const double s) {
  YFS_Base::SetS(s);
  m_Kmin = sqrt(m_s) * (m_isrcut) / 2.;
  m_Kmax = sqrt(m_s * (1. - m_isrcut));
}


double ISR::CalculateBeta(const Vec4D& p) {
  return (Vec3D(p).Abs() / p[0]);
}

void ISR::SetIncoming(YFS::Dipole *dipole) {
  p_dipole = dipole;
  m_beam1 = p_dipole->GetBornMomenta(0);
  m_beam2 = p_dipole->GetBornMomenta(1);
  m_b1 = CalculateBeta(m_beam1);
  m_b2 = CalculateBeta(m_beam2);
  m_mass = p_dipole->Mass();
  m_mass2 = m_mass * m_mass;
  m_am2 = sqr(m_beam1.Mass()+m_beam2.Mass()) / m_s;
  m_g  = p_dipole->m_gamma;
  m_gp = p_dipole->m_gammap;

  if (m_mass <= 0)THROW(fatal_error, "Initial leptons must be massive for YFS");

}

void ISR::NPhotons() {
  if (m_v < m_isrcut){
    m_n = 0;
    return;
  }
  m_nbar = m_gp * log(m_v / m_isrcut);
  if (m_nbar < 0 ) {
    msg_Error() << METHOD << "Warning: ISR photon average is less than 0" << std::endl;
  }
  int N = 0;
  double sum = 0;
  while (true) {
    N += 1;
    sum += log(ran->Get());
    if (sum <= -m_nbar) break;
  }
  // NB the ISR/FSR split at fixed order is decided here only in the sense that
  // ISR always wins: CalculateFSR returns early on any event with a stored ISR
  // photon, so FSR emits only when ISR produced nothing. Selecting the emitter
  // in proportion to the two crude rates instead was tried and reverted -- it
  // needs a compensating weight, because nbar never appears explicitly in the
  // event weight here (it cancels against exp(2*alpha*Btilde) in the form
  // factor), so rescaling the selection probability rescales the contribution
  // with nothing to balance it. Measured: it moved Fixed_Order: NLO by +49% and
  // took the two routes to fixed order from 8% apart to 43% apart.
  if(FixedOrder()==fixed_order::nlo)  m_n = min(N,1);
  else m_n = N;
  if (m_n < 0) msg_Error() << METHOD << std::endl << "Nphotons < 0!!" << std::endl;
}



/*
  1 - |p|/E of a massive beam without the cancellation of 1 - beta.
*/
static double OneMinusBeta(const Vec4D &p)
{
  const double E(p[0]), P(Vec3D(p).Abs()), m2(Max(0., p.Abs2()));
  return (E > 0. && E + P > 0.) ? m2/(E*(E + P)) : 1. - P/E;
}

void ISR::GenerateAngles()
{
  static const double floorfrac(ATOOLS::Settings::GetMainSettings()["YFS"]
                                ["ISR_DEADCONE_FLOOR"].SetDefault(1e-3).Get<double>());
  double weight = 1;
  double omc(0.), opc(0.), del1(0.), del2(0.);
  if (m_kkmcAngles != 1) {
    const double omb1(OneMinusBeta(m_beam1)), omb2(OneMinusBeta(m_beam2));
    const double L1(log((1.+m_b1)/omb1)), L2(log((1.+m_b2)/omb2));
    const double P(L1/(L1+L2));
    while (true) {
      if (ran->Get() < P) {
        del1 = (1.+m_b1)*exp(-L1*ran->Get());          // 1 - b1 cos, exact
        omc  = Max(0., (del1 - omb1)/m_b1);
        opc  = 2. - omc;
        del2 = omb2 + m_b2*opc;
      }
      else {
        del2 = omb2*exp(L2*ran->Get());                // 1 + b2 cos, exact
        opc  = Max(0., (del2 - omb2)/m_b2);
        omc  = 2. - opc;
        del1 = omb1 + m_b1*omc;
      }
      if (omc < floorfrac*omb1 || opc < floorfrac*omb2) continue;
      m_c = (omc < opc) ? 1. - omc : opc - 1.;
      weight = 1.-(omb1*(1.+m_b1)/(del1*del1) + omb2*(1.+m_b2)/(del2*del2))
                  /(2.*(1.+m_b1*m_b2)/(del1*del2));
      if (ran->Get() < weight || m_kkmcAngles!=2) break;
    }
    if(m_kkmcAngles==2) m_angleWeight *= weight;
  }
  else {
    m_beta  = sqrt(1. - m_am2);
    const double eps(m_am2 / (1. + m_beta));           // 1 - beta
    while (true) {
      const double rn = ran->Get();
      del1 = (2. - eps) * pow((eps / (2 - eps)), rn);  // 1 - beta cos
      del2 = 2. - del1;                                 // 1 + beta cos
      omc = Max(0., (del1 - eps)/m_beta);
      opc = Max(0., (del2 - eps)/m_beta);
      // symmetrization
      if (ran->Get() < 0.5) { std::swap(del1, del2); std::swap(omc, opc); }
      if (omc < floorfrac*eps || opc < floorfrac*eps) continue;
      break;
    }
    m_c = (omc < opc) ? 1. - omc : opc - 1.;
  }
  m_sin   = sqrt(omc*opc);
  m_theta = atan2(m_sin, m_c);
  m_phi   = 2.*M_PI * ran->Get();
  m_del1.push_back(del1);
  m_del2.push_back(del2);
  m_cos.push_back(m_c);
  if(std::abs(m_c)>1){
      msg_Error()<<"Photon angel out of bounds with cos(theta) = "<<m_c<<std::endl;
  }
}



void ISR::GeneratePhotonMomentum() {
  DEBUG_FUNC(METHOD << "# of soft photons to be generated: " << m_n << std::endl);
  Clean();
  if(m_v < m_isrcut && m_n!=0){
    msg_Error()<<"Warning: Generating real photon emissions below IR cut-off\n";
  }
  if(m_v > 1) msg_Error()<<"m_v > 1 = "<<m_v<<std::endl;
  if (m_n != 0) {
    Vec4D_Vector photons;
    GenerateAngles();
    m_w = m_v;
    m_photon = {m_w,
                m_w * m_sin * cos(m_phi) ,
                m_w * m_sin * sin(m_phi) ,
                m_w * m_c
               };
    m_photonSum += m_photon;
    m_photons.push_back(m_photon);
    double del1 = m_del1.back();   // exact, see GenerateAngles
    double del2 = m_del2.back();
    m_f = Eikonal(m_photon,m_beam1,m_beam2);
    m_fbar = EikonalMassless(m_photon,m_beam1,m_beam2);
    m_massW = m_f / m_fbar;
    m_yini.push_back(m_w * del1 / 2);
    m_zini.push_back(m_w * del2 / 2);
    for (int i = 1; i < m_n; i++) {
      GenerateAngles();
      m_w  = m_isrcut * pow(m_v / m_isrcut, ran->Get());
      del1 = m_del1.back();
      del2 = m_del2.back();
      m_photon = { m_w,
                  m_w * m_sin * cos(m_phi) ,
                  m_w * m_sin * sin(m_phi) ,
                  m_w * m_c
                 };
      m_photonSum += m_photon;
      m_photons.push_back(m_photon);
      m_f = Eikonal(m_photon,m_beam1,m_beam2);
      m_fbar = EikonalMassless(m_photon,m_beam1,m_beam2);
      m_massW *= m_f / m_fbar;
      m_yini.push_back(m_w * del1 / 2);
      m_zini.push_back(m_w * del2 / 2);
    }
    MapPhotonMomentun();
  }
}


void ISR::MapPhotonMomentun() {
  if (m_n == 1) {
    m_diljac = 1.;
    m_lam = 1.;
    A = 0;
  }
  else {
    Vec4D P  = {2., 0., 0., 0. };
    double P2 = P * P;
    double K0 = m_photonSum[0];
    double PK = 2.*K0;
    double K2 = m_photonSum.Abs2();
    m_K2 = K2;
    m_PTK = m_photonSum.PPerp();
    A = K2 * P2 /PK / PK;
    m_AA = A;
    m_lam  =  (m_v) * P2 / (PK) / (1. + sqrt(1. - A * m_v));
    if(IsBad(m_lam)){
      PRINT_VAR(m_v);
      PRINT_VAR(P2);
      PRINT_VAR(PK);
      PRINT_VAR(K2);
      PRINT_VAR(A);
      PRINT_VAR(m_photonSum);
      PRINT_VAR(m_b1);
      PRINT_VAR(m_b2);
    }
    m_lam0 = PK / P2 / m_v * (1. + sqrt(1. - m_v * A));
    m_scale = m_lam;
    m_diljac  = 0.5 * (1. + 1. / sqrt(1. - m_v * A));
  }
  
  m_diljac0 = 0.5 * (1. + pow(1. - m_v, -0.5));
  m_jacW = m_diljac / m_diljac0;
  m_jacvec = m_jacW;
  m_photonSum *= m_lam * sqrt(m_s) / 2.;

  for (size_t i = 0; i < m_photons.size(); ++i)
  {
    m_photons[i] *= m_lam * sqrt(m_s) / 2.;
    m_yini[i] /= m_lam;
    m_zini[i] /= m_lam;
    if(m_photons[i].E() <= m_Kmin) m_cut = 0.;
  }
  if(m_photons.size()!=m_n){
    msg_Error()<<"Missmatch in Photon Multiplicity for ISR"<<std::endl
               <<" Poisson N = "<<m_n<<std::endl
               <<" Actual Photons = "<<m_photons.size()<<std::endl;
  }
}



void ISR::Weight() {
  m_ntotal += 1;
  double corrW = 1;
  if (m_v >= m_isrcut && m_n != 0 ) {
    m_weight = m_gp * pow(m_v, m_gp - 1) * m_diljac0 * pow(m_isrcut, m_g - m_gp);
  }
  else {
    // m_massW = 1.0;
    // m_jacW = 1.0;
    //todo correction is constant for given m_isrcut & m_deltacut
    // only calculate once!
    m_weight = m_g * pow(m_v, m_g - 1);
    double B = pow(m_isrcut, m_g) * (-m_g * m_isrcut + m_g + 1.) / (m_g + 1.);
    double D = pow(m_deltacut, m_g) * (-m_g * m_deltacut + m_g + 1.) / (m_g + 1.);
    corrW = 1.0 / (1. - D / B);
    m_weight *= corrW;
  }
  m_weight *= m_cut * m_massW * m_jacW * m_angleWeight;
  if (m_cut == 0) m_nfail += 1;
  else m_nsuccess += 1;
  DEBUG_FUNC("v = " << m_v << std::endl <<
             "vmin = " << m_isrcut << std::endl <<
             "vmax = " << m_vmax << std::endl <<
             "Kmin = " << m_Kmin << std::endl <<
             "Kmax = " << m_Kmax << std::endl <<
             "eps  = " << m_isrcut << std::endl <<
             "NPhotons  = " << m_n << std::endl <<
             "pow(m_v,m_gp-1) = " << pow(m_v, m_gp - 1) << std::endl <<
             "pow(m_isrcut,m_g-m_gp) = " << pow(m_isrcut, m_g - m_gp) << std::endl <<
             "Gamma = " << m_g << std::endl <<
             "Gamma prime = " << m_gp << std::endl <<
             "Lambda = " << m_lam << std::endl << "J0 = " << m_diljac0 << std::endl <<
             "J = " << m_diljac << std::endl << "W_J = " << m_jacW << std::endl << "cut = "
             << m_cut << std::endl
             << "Eikonal Weight = " << m_massW << std::endl
             << "Corrective Weight = " << corrW << std::endl
             << "Weight = " << m_weight << std::endl);
  for (size_t i = 0; i < m_photons.size(); ++i) msg_Debugging() << "k[" << i << "] = " << m_photons[i] << std::endl;
  if (IsBad(m_weight)) {
    msg_Error()<<METHOD<<std::endl << "YFS Weight is: " << m_weight << std::endl <<
                "v = " << m_v << std::endl <<
                "sqrt(m_sp) = " << sqrt(m_s*(1-m_v)) << std::endl <<
                "vmin = " << m_isrcut << std::endl <<
                "vmax = " << m_vmax << std::endl <<
                "weight = " << m_weight << std::endl <<
                "eps  = " << m_isrcut << std::endl <<
                "Nphotons  = " << m_n << std::endl <<
                "Gamma = " << m_g << std::endl <<
                "Gamma prime = " << m_gp << std::endl <<
                "Kmin = " << m_Kmin << std::endl <<
                "Lambda = " << m_lam << std::endl << "J0 = " << m_diljac0 << std::endl <<
                "J = " << m_diljac << std::endl << "W_J = " << m_jacW << std::endl << "cut = "
                << m_cut << std::endl
                << "W_mass = " << m_massW << std::endl;
  }
}


void ISR::Clean() {
  m_yini.clear();
  m_zini.clear();
  m_del1.clear();
  m_del2.clear();
  m_photons.clear();
  m_photonSum = Vec4D(0, 0, 0, 0);
  m_weight = 1.0;
  m_angleWeight = 1.0;
  m_massW = 1.0;
  m_jacW  = 1.0;
  m_cut   = 1.0;
  m_lam0 = 1.0;
  m_diljac0 = 1.0;
  m_diljac = 1.0;
  m_cos.clear();
}



void ISR::MakeYFS() {
  GeneratePhotonMomentum();
}

double ISR::Eikonal(const Vec4D &k, const Vec4D &p1, const Vec4D &p2) {
  return -m_alpha / (4 * M_PI * M_PI) * (p1 / (p1 * k) - p2 / (p2 * k)).Abs2();
}

double ISR::EikonalMassless(const Vec4D &k, const Vec4D &p1, const Vec4D &p2) {
  // return -m_alpha / (4 * M_PI * M_PI) * (p1 / (p1 * k) - p2 / (p2 * k)).Abs2();
  return m_alpha/(4*M_PI*M_PI)*(2*p1*p2/((p1*k)*(p2*k)));
}