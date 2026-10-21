#include "YFS/Main/FSR.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "MODEL/Main/Running_AlphaQED.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "MODEL/Main/Model_Base.H"

#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Phys/Particle.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Phys/Particle.H"
#include "PHASIC++/Channels/Channel_Elements.H"
#include <iostream>
#include <fstream>


#include <algorithm>
using namespace YFS;
using namespace ATOOLS;
using namespace MODEL;
using namespace std;
using namespace PHASIC;

ofstream myfile;

double MySqLam(double x,double y,double z)
{
  return abs(x*x+y*y+z*z-2.*x*y-2.*x*z-2.*y*z);
}



FSR::FSR()
{
  Scoped_Settings s{ Settings::GetMainSettings()["YFS"] };
  s["FSR_FCUT"].SetDefault(0);
  s["FSR_NBAR"].SetDefault(0);
  s["MASSIVE_NBAR"].SetDefault(false);
  // FSR_EIK: true takes f, fbar from the eikonal functions (Eikonal,
  // EikonalInterferance) rather than the del1/del2 expressions
  s["FSR_EIK"].SetDefault(false);
  // FSR_CRU: true takes the crude B-tilde from BVR_cru (false: BVR_full,
  // with the photon mass); t-channel dipoles use BVirtT either way
  s["FSR_CRU"].SetDefault(true);
  s["FSR_NGAMMA"].SetDefault(-1);
  /*
    FSR_SHELL_JACOBIAN (default true): the two-body phase-space factor of
    moving the pair from the shell it was generated on (the pre-emission
    dipole mass, m_dip_sp) to the one it ends up on after the photons took
    their energy (m_sprim = s_Q):

      dPhi_2(s_Q) / dPhi_2(s_pre) = [lambda^1/2(s_Q,m1^2,m2^2)/s_Q]
                                  / [lambda^1/2(s_pre,m1^2,m2^2)/s_pre],

    i.e. beta(s_Q)/beta(s_pre) for equal masses. The Born event was sampled
    with dPhi_2 on the pre-emission shell, the physical event lives on the
    s_Q shell; without this factor the generator's density carried
    beta(s_pre)/beta(s_Q) relative to the crude Born x eikonals x flux that
    ACRAIC and YFS.NLO divide by. Invisible for light fermions (1 + O(m^2/s_Q)),
    up to 1.4 for pi+ pi- (gamma) at 0.7 GeV, where it was the hard-photon
    excess over the exact O(alpha) tree. false: the old weight.
  */
  s["FSR_SHELL_JACOBIAN"].SetDefault(true);
  // FSR_CUT is in GeV, like IR_CUTOFF; m_fsrcut is it over the nominal
  // sqrt(s), like m_isrcut. NB the default, 1e-2*m_isrcut read as GeV, is in
  // effect 1e-2*IR_CUTOFF/sqrt(s) GeV, not the 1e-2*IR_CUTOFF GeV the comment
  // below assumes. Kept as is (2026-10-11): the corrected default (applied
  // and tested that day) left the cutoff-independent columns unchanged
  // (YFS.LO 1332.22(43) vs 1332.24(42) pb, Z-pole mu mu) and gave no speed-up,
  // but three of three ACRAIC runs with it had a heavy event in the nominal
  // against none in one run with this one; unresolved, so not switched.
  const double fsrcutdefault(1e-2*m_isrcut);
  s["FSR_CUT"].SetDefault(fsrcutdefault);
  m_fsrcut = s["FSR_CUT"].Get<double>()/sqrt(m_s);
  /*
    The Q-frame generation cut EminQ = EQQ*Delta must lie below the hiding
    scale Emin = IR_CUTOFF/2: the Piatek pieces m_DelYFS - m_delvol in
    YFS_FORM() swap the crude density for the exact one on the photons that
    were generated and then hidden, (EminQ, Emin). With FSR_CUT >= IR_CUTOFF
    (both GeV) that interval is reversed, nothing is hidden, and the same
    expression multiplies by exp((gamma'-gamma) ln(EminQ/Emin)) instead of 1:
  */
  if (m_fsrcut >= m_isrcut) {
    msg_Error()<<METHOD<<": FSR_CUT = "<<m_fsrcut*sqrt(m_s)
               <<" GeV is not below IR_CUTOFF = "<<m_isrcut*sqrt(m_s)
               <<" GeV, which the hidden-photon bookkeeping requires (the Q-frame"
               <<" generation region must lie inside the common P-frame region)."
               <<" Using the default "<<fsrcutdefault<<" GeV instead.\n";
    m_fsrcut = fsrcutdefault/sqrt(m_s);
  }
  m_fsrcutF = s["FSR_FCUT"].Get<double>();
  m_nbar = s["FSR_NBAR"].Get<double>();
  m_use_massive_nbar = s["MASSIVE_NBAR"].Get<bool>();
  m_use_crude = s["FSR_CRU"].Get<bool>();
  m_shelljacobian = s["FSR_SHELL_JACOBIAN"].Get<bool>();
  m_eikonal_mode = s["FSR_EIK"].Get<bool>();
  m_fixed_ngamma = s["FSR_NGAMMA"].Get<int>();
  p_fsrFormFact = new YFS::YFS_Form_Factor();
}

FSR::~FSR() {
  if(p_fsrFormFact) delete p_fsrFormFact;
}

void FSR::SetS(const double s) {
  YFS_Base::SetS(s);
  p_fsrFormFact->SetS(s);
}

bool FSR::Initialize(YFS::Dipole &dipole) {
  p_dipole = &dipole;
  m_fsrWeight = 1.;
  m_mass.clear();
  m_dipole.clear();
  m_dipoleFl.clear();
  m_dipole.push_back(p_dipole->GetOldMomenta(0));
  m_dipole.push_back(p_dipole->GetOldMomenta(1));
  m_dipoleFl.push_back(p_dipole->GetFlav(0));
  m_dipoleFl.push_back(p_dipole->GetFlav(1));
  m_QFrame = m_dipole[0] + m_dipole[1];
  BoostToXFM();
  /*
    The leg velocities in the pair rest frame, where GenerateAngles() draws
    the photons. They were taken before BoostToXFM(), i.e. in the lab: for a
    pair boosted by hard ISR the crude density m_fbarvec then used the lab
    beta1 != beta2 while the angle was drawn from the symmetric pair-frame
    density, so the mass weight f/fbar divided by the wrong density. Zero at
    rest (FSR alone agreed with KKMC); -2% at the 250 GeV Z return with ISR
    (ACRAIC_O0/KKMC CEEX0, IFI off, 2026-10-07; FSR_KKMC_CrossCheck.C's
    "rigorous check" read 0.988 for the recoiling dipole).
  */
  m_beta1 = CalculateBeta(m_dipole[0]);
  m_beta2 = CalculateBeta(m_dipole[1]);
  p_dipole->SetEikMomentum(0, m_dipole[0]);
  p_dipole->SetEikMomentum(1, m_dipole[1]);

  for (size_t i = 0; i < m_dipole.size(); ++i) m_mass.push_back(p_dipole->m_masses[i]);
  if (IsZero(m_mass[0]) || IsZero(m_mass[1])) {
    THROW(fatal_error, "Charged particles must be massive for YFS");
  }
  m_Q1 = p_dipole->m_charges[0];
  m_Q2 = p_dipole->m_charges[1];
  m_QF2 = m_Q1 * m_Q2;
  m_dip_sp = (m_dipole[0]+m_dipole[1]).Abs2();
  if(IsBad(m_dip_sp)) return false;
  m_EQ = sqrt(m_dip_sp) / 2.;
  // KKMC: m_Emin = CMSene/2 * vvmin (KKarFin.cxx:56). m_isrcut is Sherpa's
  // vvmin - a dimensionless energy fraction, IR_CUTOFF already divided by
  // sqrt(s) in YFS_Base::RegisterSettings() - so the nominal-CMS soft cutoff is
  // sqrt(s)/2 * m_isrcut, which is just IR_CUTOFF/2, i.e. the same photon
  // energy the ISR generation cuts on. It was 0.5*m_s*m_isrcut, a factor
  // sqrt(s) larger, so the two agreed only at sqrt(s) = 1 GeV.
  //
  // This is the single nominal scale the Piatek term m_DelYFS translates the
  // Q-frame bookkeeping onto, and KKMC uses that same Emin for Yisr, Yfsr and
  // Yint alike - so it also sets where Define_Dipoles::IFIOmega() has to sit.
  // FSR_KKMC_CrossCheck.C prints both forms side by side; note the discrepancy
  // shows with the dipole at rest just as much as with ISR on, so a KKMC
  // comparison only catches it if the KKMC side derives Emin from vvmin itself
  // rather than being handed Sherpa's value.
  m_Emin = 0.5 * sqrt(m_s) * m_isrcut;
  m_Kmax = sqrt(m_dip_sp) / 2.;
  m_hideW = 1.;
  if (m_dipole.size() != 2) {
    THROW(fatal_error, "Dipole size incorrect in YFS FSR")
  }
  m_p1p2 = m_dipole[0] * m_dipole[1];
  m_mu1 = 1. - sqr(m_beta1);
  m_mu2 = 1. - sqr(m_beta2);
  m_gammaFF  = p_dipole->m_gamma;
  m_gammapFF = p_dipole->m_gammap;
  if (m_use_massive_nbar) m_nbar = -m_gammaFF * log(m_fsrcut);
  else m_nbar = -m_gammapFF * log(m_fsrcut);
  if (IsBad(m_nbar)) {
    PRINT_VAR(m_dipole);
    PRINT_VAR(m_gammaFF);
    PRINT_VAR(m_gammapFF);
    PRINT_VAR(m_mass);
    PRINT_VAR(m_QF2);
    PRINT_VAR(m_betaf);
    PRINT_VAR(m_amc2);
    PRINT_VAR(m_dip_sp);
  }
  p_fsrFormFact->SetCharge((-m_QF2));
  return true;
}




double FSR::CalculateBeta(const Vec4D& p) {
  return Vec3D(p).Abs() / p[0];
}
void FSR::CalculateBetaBar() {
  m_betaBar = m_dip_sp - sqr(m_mass[0] - m_mass[1]);
  m_betaBar *= m_dip_sp - sqr(m_mass[0] + m_mass[1]);
  m_betaBar = sqrt(m_betaBar) / m_dip_sp;
  m_betaBar1 = CalculateBeta(m_dipole[0]);
  m_betaBar2 = CalculateBeta(m_dipole[1]);
  double t1 = (1. + m_betaBar1 * m_betaBar2) / (m_betaBar1 + m_betaBar2);
  double logarg =  2.*(1. + m_betaBar1) * (1. + m_betaBar2) / ((1. - m_betaBar1) * (1. - m_betaBar2));
  m_gBar  = -m_QF2 * m_alpi * t1 * (log(logarg / 2.) - 1.); // See Mareks phd thesis A.2.1
  m_gpBar = -m_QF2 * m_alpi * t1 * (log(logarg / 2.));

  if (IsBad(m_betaBar)) {
    PRINT_VAR(m_sX);
    PRINT_VAR(sqr(m_mass[0] + m_mass[1]));
    PRINT_VAR(m_mass);
  }
}

// 1 - |p|/E without the cancellation of 1 - beta (see ISR.C).
static double FSROneMinusBeta(const Vec4D &p)
{
  const double E(p[0]), P(Vec3D(p).Abs()), m2(Max(0., p.Abs2()));
  return (E > 0. && E + P > 0.) ? m2/(E*(E + P)) : 1. - P/E;
}

void FSR::GenerateAngles() {
  static const double floorfrac(ATOOLS::Settings::GetMainSettings()["YFS"]
                                ["FSR_DEADCONE_FLOOR"].SetDefault(1e-3).Get<double>());
  double del1, del2, omc(0.), opc(0.);
  double am2 = sqr((m_mass[0]+m_mass[1])) / m_dip_sp;
  double weight = 1;
  if (m_kkmcAngles!=1) {
    const double omb1(FSROneMinusBeta(m_dipole[0])), omb2(FSROneMinusBeta(m_dipole[1]));
    const double L1(log((1.+m_beta1)/omb1)), L2(log((1.+m_beta2)/omb2));
    const double P(L1/(L1+L2));
    while (true) {
      if (ran->Get() < P) {
        del1 = (1.+m_beta1)*exp(-L1*ran->Get());
        omc  = Max(0., (del1 - omb1)/m_beta1);
        opc  = 2. - omc;
        del2 = omb2 + m_beta2*opc;
      }
      else {
        del2 = omb2*exp(L2*ran->Get());
        opc  = Max(0., (del2 - omb2)/m_beta2);
        omc  = 2. - opc;
        del1 = omb1 + m_beta1*omc;
      }
      if (omc < floorfrac*omb1 || opc < floorfrac*omb2) continue;
      m_c = (omc < opc) ? 1. - omc : opc - 1.;
      weight = 1.-(omb1*(1.+m_beta1)/(del1*del1) + omb2*(1.+m_beta2)/(del2*del2))
                  /(2.*(1.+m_beta1*m_beta2)/(del1*del2));
      if (ran->Get() < weight || m_kkmcAngles!=2) break;
    }
    m_MassWls.push_back(m_kkmcAngles!=2?1:weight);
  }
  else {
    double beta  = sqrt(1. - am2);
    double eps  = am2 / (1. + beta);           // 1-beta
    while (true) {
      double rn = ran->Get();
      del1 = (2. - eps) * pow((eps / (2 - eps)), rn); // 1-beta*costhg
      del2 = 2. - del1;  // 1+beta*costhg
      omc = Max(0., (del1 - eps)/beta);
      opc = Max(0., (del2 - eps)/beta);
      // symmetrization
      if (ran->Get() < 0.5) { std::swap(del1, del2); std::swap(omc, opc); }
      if (omc < floorfrac*eps || opc < floorfrac*eps) continue;
      break;
    }
    m_c = (omc < opc) ? 1. - omc : opc - 1.;
    // as before: the per-leg dels of the dipole's own velocities
    del1 = FSROneMinusBeta(m_dipole[0]) + m_beta1*omc;
    del2 = FSROneMinusBeta(m_dipole[1]) + m_beta2*opc;
    m_MassWls.push_back(1.0);
  }
  m_st    = sqrt(omc*opc);
  m_theta = atan2(m_st, m_c);
  m_phi   = 2.*M_PI * ran->Get();
  m_cos.push_back(m_c);
  m_sin.push_back(m_st);
  // Must match the density that actually generated costhg/sinthg above (the
  // crude, am2/beta-based del1,del2 - algebraically del1==1-beta1*m_c and
  // del2==1+beta2*m_c here since del2-del1==2*beta*costhg by construction).
  // The extra /(m_beta1+m_beta2) instead of /2 multiplied every FSR photon's
  // mass-weight by an extra factor of beta (KKMC's crude density is
  // (1-am2/2) == (1+beta1*beta2)/2 for beta1==beta2), confirmed against
  // KKarFin::AngBre()/YFSfin() via a fixed-kinematics cross-check harness.
  m_fbarvec.push_back(1. / (del1 * del2) * (1. + m_beta1*m_beta2)/2.);
  if(std::abs(m_c)>1){
      msg_Error()<<"Photon angel out of bounds with cos(theta) = "<<m_c<<std::endl;
  }
}



void FSR::NPhotons() {
  if(m_fixed_ngamma!=-1) {
   m_n = m_fixed_ngamma;
   p_dipole->SetNPhoton(m_n);
   return;
 }
  int N = 0;
  double sum = 0.0;
  if (m_nbar < 0 ) {
    msg_Error() << METHOD << "Warning: FSR photon average is less than 0" << std::endl;
  }
  // a NaN or infinite mean never satisfies the break below
  if (IsBad(m_nbar)) THROW(fatal_error, "FSR photon average is "+ToString(m_nbar));
  while (true) {
    N += 1;
    sum += log(ran->Get());
    if (sum <= -m_nbar) break;
  }
  if(FixedOrder()==fixed_order::nlo) m_n = min(N-1, 1);
  else  m_n = N - 1;
  m_N=m_n;
  p_dipole->SetNPhoton(m_N);
  if (m_n < 0) msg_Error() << METHOD << std::endl << "Nphotons < 0!!" << std::endl;
}


void FSR::GeneratePhotonMomentum() {
  // DEBUG_FUNC(METHOD<<"# of soft photons generated: "<<m_n<<std::endl);
  DEBUG_FUNC(" FSR Nphotons: " << m_n);
  m_photons.clear();
  m_MassWls.clear();
  m_massW = 1.0;
  m_photonSum = Vec4D(0, 0, 0, 0);
  m_cos.clear();
  m_sin.clear();
  m_yini.clear();
  m_zini.clear();
  m_k0.clear();
  m_fbarvec.clear();
  m_phi_vec.clear();
  for (int i = 0; i < m_n; i++) {
    GenerateAngles();
    double k0 = pow(m_fsrcut, ran->Get());
    Vec4D photon = {k0,
                    k0 * m_st * cos(m_phi) ,
                    k0 * m_st * sin(m_phi) ,
                    k0 * m_c
                   };
    m_photons.push_back(photon);
    m_photonSum += photon;
    m_k0.push_back(k0);
  }
  m_photonspreboost = m_photons;
}


bool FSR::MakeFSR() {
  m_dist1.clear();
  m_dist2.clear();
  m_del1.clear();
  m_del2.clear();
  m_photonspreboost.clear();
  m_cut = 1;
  m_wt2 = 1.0;
  m_yy = 1.0;
  m_xfact = 1.0;
  m_sQ = m_dip_sp;
  double smin = sqr(m_mass[0] + m_mass[1]);
  NPhotons();
  GeneratePhotonMomentum(); // Run this even if no photons to clear previous event
  if (m_photons.size() == 0) {
    m_sprim = m_dip_sp;
    m_sQ = m_sprim;
  }
  else {
    if (m_photonSum.E() > 1) {
      RejectEvent();
      m_cut = 2;
      return false;
    }
    RescalePhotons();
    /*
      Energy conservation, checked in the dipole (X = Q + K) frame. After
      RescalePhotons() the photons are in GeV in the Q frame (the pair after
      emission), where the photon energy is NOT bounded by sqrt(s_X): with
      s_X = s_Q + 2 sqrt(s_Q) E_K^Q + K^2 it grows like s_X/(2 sqrt(s_Q)) as
      s_Q -> 0. The old test E_K^Q < sqrt(s_X) therefore rejected every
      m_ff < (sqrt(2)-1) sqrt(s_X) 
    */
    const double rsX(sqrt(m_dip_sp)), rsQ(sqrt(m_dip_sp*m_yy));
    const double EKX((m_photonSum[0]*rsQ + m_photonSum.Abs2())/rsX);
    if (IsBad(EKX) || !(EKX < rsX)) {
      msg_Debugging()<<METHOD<<"(): photon sum "<<EKX
                     <<" GeV in the dipole frame exceeds the dipole mass "<<rsX
                     <<" GeV; rescale factor was "<<m_xfact<<"\n";
      RejectEvent();
      m_cut = 4;
      return false;
    }
    m_sQ = m_dip_sp * m_yy;
    m_sX = m_sQ*(1.+m_photonSum[0]+0.25*m_photonSum*m_photonSum);
    if ( (m_sQ) < smin || m_sX < smin ) {
      RejectEvent();
      m_cut = 3;
      return false;
    }
  }
  if (m_n == 0 && m_wt2 != 1) {
    msg_Error() << METHOD << "Incorrect jacobian in YFS FSR" << std::endl;
  }
  m_u = 1 - m_sprim / m_dip_sp;
  // the pair-shell Jacobian (FSR_SHELL_JACOBIAN), part of the photon-scale
  // weight m_wt2 so WEIGHT_MODE jacob carries it too; 1 without photons
  m_shellW = m_shelljacobian ? PairPhaseSpace(m_sprim)/PairPhaseSpace(m_dip_sp) : 1.;
  m_wt2 *= m_shellW;
  MakePair(sqrt(m_sprim), m_dipole[0], m_dipole[1]);
  m_px = m_dipole[0] + m_dipole[1] + m_photonSum;
  m_Q = m_dipole[0] + m_dipole[1];
  // CE.Isotropic2Momenta(m_Q, sqr(m_mass[0]), sqr(m_mass[0]), m_dipole[0], m_dipole[1], ran->Get(), ran->Get(), -1, 1);

  double masc1 = m_mass[0] * sqrt(m_sQ / m_dip_sp);
  double masc2 = m_mass[1] * sqrt(m_sQ / m_dip_sp);
  // CE.Isotropic2Momenta(m_Q, sqr(masc1), sqr(masc2), m_r1, m_r2, ran->Get(), ran->Get(), -1, 1);
  double eta1;
  double eta2;
  MakePair(sqrt(m_sprim), m_r1, m_r2, masc1, masc2, eta1, eta2);

  CalculateBetaBar();
  p_dipole->AddToGhosts(m_r1);
  p_dipole->AddToGhosts(m_r2);
  for (int i = 0; i < 2; ++i) {
    p_dipole->SetMomentum(i, m_dipole[i]);
  }
  m_photonSumPreBoost = m_photonSum;
  if (m_cut != 0) return true;
  else return false;
}

// The two-body phase space of the pair at mass^2 M2 per solid angle, up to
// the constant: lambda^1/2(M2, m1^2, m2^2)/M2 = 2|q|/M (= beta for m1 = m2).
double FSR::PairPhaseSpace(const double M2) const
{
  if (!(M2 > 0.)) return 0.;
  return sqrt(MySqLam(M2, sqr(m_mass[0]), sqr(m_mass[1])))/M2;
}

void FSR::RescalePhotons() {
  m_xfact = 1. / (1. - m_photonSum[0]);
  for (int i = 0; i < m_photons.size(); ++i) m_photons[i] *= m_xfact;
  m_photonSum *= m_xfact;
  m_yy = 1. / (1. + m_photonSum[0] + 0.25 * m_photonSum.Abs2());
  m_wt2 = m_yy * (1. + m_photonSum[0]);
  m_sprim = m_dip_sp * m_yy;
  double ener = sqrt(m_sprim) / 2.;
  m_scalek = ener;
  for (size_t i = 0; i < m_photons.size(); ++i) {
    m_photons[i] *= ener;
  }
  m_photonSum *= ener;
  m_scalek = ener;
  p_dipole->SetPhotonScale(m_scalek);
  for (auto k : m_photons) {
    msg_Debugging() << k << std::endl;
  } 
}

Vec4D FSR::ScalePhoton(const int &i) {
  Vec4D k = m_photonspreboost[i];
  Vec4D sumk;
  for(auto _k: m_photonspreboost) sumk+=_k;
  double x = 1. / (1. - k[0]);
  double yy = 1. / (1. + k[0]*m_xfact);
  double sprim = m_dip_sp * yy;
  double ener = sqrt(sprim) / 2.;
  return k*ener*x;
}

double FSR::ScalePhoton(const Vec4D & _k) {
  // HidePhotons(m_photonspreboost);
  Vec4D k = _k;
  k = k/m_scalek;
  double x;
  double yy = 1. / (1. + k[0]);
  double sprim = m_dip_sp * yy;
  double ener = sqrt(sprim) / 2.;
  return ener;
}


bool FSR::F() {
  double del1, del2;
  double ener = sqrt(m_sprim) / 2.;
  // double am1 = 1-m_betaBar1*m_betaBar1;
  // double am2 = 1-m_betaBar2*m_betaBar2;
  double am1 = sqr(m_mass[0]/ener);
  double am2 = sqr(m_mass[1]/ener);
  m_eta1 = (m_sprim + m_dipole[0].Abs2() - m_dipole[1].Abs2()) / m_sprim;
  m_eta2 = (m_sprim - m_dipole[0].Abs2() + m_dipole[1].Abs2()) / m_sprim;
  Vec4D p1 = m_dipole[0];
  Vec4D p2 = m_dipole[1];
  double betan = sqrt((m_sprim - pow(m_mass[0] - m_mass[1], 2)) * (m_sprim - pow(m_mass[0] + m_mass[1], 2))) / m_sprim;
  CalculateBetaBar();
  for (size_t i = 0; i < m_photons.size(); ++i)
  {
    if (m_cos[i] < 0.) {
      del1 = am1 / (m_eta1 + betan) + betan * sqr(m_sin[i]) / (1. + m_cos[i]);
      del2 = m_eta2 + betan * m_cos[i];
    }
    else {
      del1 = m_eta1 - betan * m_cos[i];
      del2 = am2 / (m_eta2 + betan) + betan * sqr(m_sin[i]) / (1. - m_cos[i]);
    }
    m_del1.push_back(del1);
    m_del2.push_back(del2);
    if (m_eikonal_mode) {
      m_f    = Eikonal(m_photons[i]);
      m_fbar = EikonalInterferance(m_photons[i]);
      // m_fbar *= m_sprim/m_sQ;
      // m_fbar = m_alpi / (2  * M_PI) * m_fbarvec[i];

    }
    else {
      m_f = 1. - (am1 + am2) / 4 - am1 / 4.*del2 / del1 - am2 / 4.*del1 / del2;
      m_f /= del1 * del2;
      m_fbar = m_fbarvec[i];
    }
    if (IsBad(m_f)) {
      PRINT_VAR(m_fbar);
      PRINT_VAR(del1);
      PRINT_VAR(del2);
      PRINT_VAR(betan);
      PRINT_VAR(sqrt(m_sQ));
      m_f = 0;
    }
    m_MassWls[i] *= m_f / m_fbar;// * m_sQ/m_sprim;
    m_dist1.push_back(m_f);
    m_dist2.push_back(m_fbar);
    if (IsBad(m_massW)) {
      PRINT_VAR(m_f);
      PRINT_VAR(m_fbar);
      PRINT_VAR(m_betaBar);
      PRINT_VAR(m_cos[i]);
      return false;
    }
  }
  return true;
}

bool FSR::YFS_FORM(){
  // r1, r2 are the corresponding q* vectors defined pg 46 arxiv  9912214
  // they are created such that sqr(r_i) = sqr(m_i)sQ/sX
  m_photonSum*=0;
  m_photons = p_dipole->GetPhotons();
  for(auto k: m_photons) m_photonSum+=k;
  m_dipole  = p_dipole->GetNewMomenta();
  m_Q = m_dipole[0]+m_dipole[1];
  m_r1 = p_dipole->GetGhost(0);
  m_r2 = p_dipole->GetGhost(1);
  m_sQ = m_Q*m_Q;

  // Rest-frame energies of the GHOSTS, built from the ghost masses that are
  // passed alongside them below. Using energies derived from m_mass[] (the
  // flavour masses) with m_r1/m_r2's own masses mixes two sources, and then
  // E^2 - m^2 can go negative -- which is impossible for a single four-vector,
  // and is what A4()'s sqrt(En2^2 - mass2^2) turns into a NaN.
  //
  // Falls back to the symmetric sqrt(sQ)/2 below threshold, where the pair
  // rest frame does not exist. That is the pre-existing behaviour and is at
  // least finite; a dipole with sQ < (m1+m2)^2 is a separate problem.
  const double mr1(m_r1.Mass()), mr2(m_r2.Mass());
  CalculateBetaBar();
  m_q1q2 = m_dipole[0]*m_dipole[1];
  double Eqq = 0.5*sqrt(m_sQ);
  double Delta = m_fsrcut*(1.+2.*m_Q*m_photonSum/m_sQ);
  m_EminQ = Eqq*Delta;
  /*
    The two soft regions of the FSR bookkeeping
      X  the P-frame sphere of Emin = IR_CUTOFF/2: the common region of ISR,
         FSR and IFI, where photons are kept (below it they are hidden);
      Q  the post-emission pair rest frame, sphere of EminQ = EQQ Delta: where
         the FSR crude generated (KK2f eq. 69). Its leg energies are two-body
         rest-frame energies: of the ghosts (falling back to sqrt(sQ)/2 below
         their threshold) for the crude, of the flavour masses for the exact
         B-tilde.
  */
  const SoftRegion regX(SoftRegion::Lab(m_Emin, "P"));
  const SoftRegion regQghost(SoftRegion::PairRest(m_sQ, m_EminQ, true, "Q"));
  const SoftRegion regQ(SoftRegion::PairRest(m_sQ, m_EminQ, false, "Q"));
  p_dipole->SetGenRegion(regQghost);
  p_dipole->SetExpRegion(m_hidephotons ? regX : regQ);

  m_bvrA = p_fsrFormFact->A(m_q1q2,m_mass[0],m_mass[1]);
  double YFS_IR = -2.*m_alpi*std::abs(m_QF2)*(m_q1q2*p_fsrFormFact->A(m_dipole[0],m_dipole[1])-1.)*log(1/Delta);

  if (m_use_crude) {
    m_BtiXcru = p_fsrFormFact->BVR_cru(regX, m_r1, m_r2, m_r1.Mass(), m_r2.Mass());
    // Jadach always uses the symmetric EQQ=0.5*sqrt(svarQ) for
    // BOTH particles' energy in the Q-scale crude evaluation, not the
    // ghosts' own (recoil-asymmetric) energies 
    m_BtiQcru = p_fsrFormFact->BVR_cru(regQghost, m_r1, m_r2, mr1, mr2);
  }
  else {
    m_BtiXcru = p_fsrFormFact->BVR_full(regX, m_r1, m_r2, m_r1.Mass(), m_r2.Mass(), m_photonMass, 0);
    // Same EQQ,EQQ convention fix as the BVR_cru branch above - see its comment.
    // Same Eq1/Eq2 reasoning as the BVR_cru branch above.
    m_BtiQcru = p_fsrFormFact->BVR_full(regQghost, m_r1, m_r2, mr1, mr2, m_photonMass, 0);
  }
  m_volmc = m_gammapFF*log(1./m_fsrcut);
  // Reset before the branch. m_DelYFS and m_delvol are only assigned inside
  // the m_hidephotons arm, but m_YFS_IR below reads m_DelYFS
  // unconditionally, so with HIDE_PHOTONS != 1 it used to pick up whatever the
  // previous event left behind (or uninitialised memory on the first one).
  // Zero is the right value there: it reproduces KKMC's KeyPia == 0 branch,
  // which applies exp(YFS_IRfin) with no DelYFS at all (KKceex.cxx:294-298).
  m_DelYFS = 0.;
  m_delvol = 0.;
  if (m_hidephotons) {
    m_btilStar = p_fsrFormFact->BVR_full(regX, m_dipole[0], m_dipole[1], m_mass[0], m_mass[1], m_photonMass, 0);
    m_btil     = p_fsrFormFact->BVR_full(regQ, m_dipole[0], m_dipole[1], m_mass[0], m_mass[1], m_photonMass, 0);
    m_DelYFS = m_btilStar - m_btil;
    m_delvol = m_BtiXcru  - m_BtiQcru;
    m_hideW = exp(YFS_IR + m_DelYFS + m_volmc - m_delvol);
  }
  else m_hideW=exp(YFS_IR  +  m_volmc);
  m_YFS_IR = exp(YFS_IR+m_DelYFS);
  if(FixedOrder()==fixed_order::nlo){
    m_YFS_IR = 1;//+YFS_IR+m_DelYFS;
    m_hideW  = 1;//+YFS_IR + m_DelYFS + m_volmc - m_delvol;
    return true;
  }
  return true;
}

void FSR::HidePhotons() {
  if(m_photons.size()==0) {
    m_massW =1;// m_MassWls[0];
    return;
  }
  std::vector<double> y, z, del1, del2;
  if(!m_hidephotons){
    for (int i = 0; i < m_photons.size(); ++i)
    {
      m_massW *= m_MassWls[i];
      del1.push_back(m_del1[i]);
      del2.push_back(m_del2[i]);
    }
    return;
  }
  m_NRemoved  = 0;
  m_massW =1;// m_MassWls[0];
  m_yini.clear();
  m_zini.clear();
  Vec4D_Vector ph, phboost;
  std::vector<int> mark;
  m_photonSum *= 0;
  // mark photons for removal
  for (size_t i = 0; i < m_photons.size(); ++i) {
    if (m_photons[i].E() < m_Emin) {
      msg_Debugging()<<"Photon has been removed with four mom = "<<m_photons[i]<<std::endl;
      m_NRemoved++;
      mark.push_back(i);
    }
    else {
      m_massW *= m_MassWls[i];
      ph.push_back(m_photons[i]);
      phboost.push_back(m_photonspreboost[i]);
      del1.push_back(m_del1[i]);
      del2.push_back(m_del2[i]);
    }
  }

  for (size_t i = 0; i < ph.size(); ++i)
  {
    m_photonSum += ph[i];
    m_yini.push_back(ph[i].E()*del1[i]);
    m_zini.push_back(ph[i].E()*del2[i]);
  }
  p_dipole->SetNPhoton(ph.size());
  m_photons = ph;
  // m_photonspreboost = phboost;
  p_dipole->AddPhotonsToDipole(m_photons);
}

void FSR::HidePhotons(Vec4D_Vector &k){
  Vec4D_Vector ph=k;
  k.clear();
  m_massW =1;// m_MassWls[0];
  for (int i = 0; i < ph.size(); ++i)
  {
    if(ph[i].E() > m_Emin) {
      k.push_back(ph[i]);
      m_massW*=m_MassWls[i];
    }
  }
  m_photons = k;
}



void FSR::MakePair(double cms, Vec4D &p1, Vec4D &p2, double mass1, double mass2,
                   double &eta1, double &eta2) {
  double E = cms / 2.;
  double s = sqr(cms);
  double beta2 = (s - sqr(mass1 - mass2)) * (s - sqr(mass1 + mass2)) / (s * s);
  double beta =  sqrt(beta2);
  eta1 = (s + sqr(mass1) - sqr(mass2)) / (s);
  eta2 = (s - sqr(mass1) + sqr(mass2)) / (s);
  // p1 = {eta1 * E, 0, 0, beta * E};
  // p2 = {eta2 * E, 0, 0, -beta * E};
  double lamCM = 0.5*sqrt(MySqLam(s,mass1*mass1,mass2*mass2)/s);
  double E1 = lamCM*sqrt(1+mass1*mass1/sqr(lamCM));
  double E2 = lamCM*sqrt(1+mass2*mass2/sqr(lamCM));
  p1 = {E1, 0, 0, lamCM};
  p2=  {E2, 0, 0, -lamCM};
  if (!IsEqual(p1.Mass(), mass1, 1e-3) || !IsEqual(p2.Mass(), mass2, 1e-3)) {
    msg_Error() << METHOD << "Error in masses for energy = " << cms << std::endl
                << "s = " << s << std::endl
                << "beta2 = " << beta2 << std::endl
                << "beta = " << beta << std::endl
                << "E = " << E << std::endl
                << "Mass of p1 = " << p1.Mass() << std::endl
                << "p1 = " << p1 << std::endl
                << "Mass should be = " << mass1 << std::endl
                << "Difference = " << abs(p1.Mass() - mass1)/mass1*100 <<"%" << std::endl
                << "Mass of p2 = " << p2.Mass() << std::endl
                << "p2 = " << p2 << std::endl
                << "Mass should be = " << mass2 << std::endl
                << "Difference = " << abs(p2.Mass() - mass2)/mass2*100 <<"%" << std::endl;
  }
}

void FSR::MakePair(double cms, Vec4D &p1, Vec4D &p2) {
  double E = cms / 2.;
  double s = sqr(cms);
  double mass1 = p1.Mass();
  double mass2 = p2.Mass();
  double beta2 = (s - sqr(mass1 - mass2)) * (s - sqr(mass1 + mass2)) / (s * s);
  double beta =  sqrt(beta2);
  double eta1 = (s + sqr(mass1) - sqr(mass2)) / s;
  double eta2 = (s - sqr(mass1) + sqr(mass2)) / s;
  // p1 = {E * eta1, 0, 0, beta * E};
  // p2 = {E * eta2, 0, 0, -beta * E};
  double lamCM = 0.5*sqrt(MySqLam(s,mass1*mass1,mass2*mass2)/s);
  double E1 = lamCM*sqrt(1+mass1*mass1/sqr(lamCM));
  double E2 = lamCM*sqrt(1+mass2*mass2/sqr(lamCM));
  p1 = {E1, 0, 0, lamCM};
  p2=  {E2, 0, 0, -lamCM};
  if (!IsEqual(p1.Mass(), mass1, 1e-3) || !IsEqual(p2.Mass(), mass2, 1e-3)) {
    msg_Error() << METHOD << "Error in masses for energy = " << cms << std::endl
                << "s = " << s << std::endl
                << "beta2 = " << beta2 << std::endl
                << "beta = " << beta << std::endl
                << "E = " << E << std::endl
                << "Mass of p1 = " << p1.Mass() << std::endl
                << "p1 = " << p1 << std::endl
                << "Mass should be = " << mass1 << std::endl
                << "Difference = " << abs(p1.Mass() - mass1)/mass1*100 <<"%" << std::endl
                << "Mass of p2 = " << p2.Mass() << std::endl
                << "p2 = " << p2 << std::endl
                << "Mass should be = " << mass2 << std::endl
                << "Difference = " << abs(p2.Mass() - mass2)/mass2*100 <<"%" << std::endl;
  }
}

void FSR::Weight() {
  CalculateBetaBar();
  if (m_photons.size() == 0) m_sprim = m_sX;
  
  if(m_fixed_weight==wgt::full){
      m_fsrWeight *= m_massW * m_hideW * m_wt2;
    }
  else if(m_fixed_weight==wgt::mass){
      m_fsrWeight *= m_massW;
    }
  else if(m_fixed_weight==wgt::jacob){
      m_fsrWeight *= m_wt2;
    }
  else if(m_fixed_weight==wgt::hide){
      m_fsrWeight *= m_hideW;
    }
  if (IsBad(m_fsrWeight)) {
    msg_Error() << METHOD << "\n FSR weight is "<<m_fsrWeight
                << "\n Eprime = " << sqrt(m_dip_sp)
                << "\n Eq = " << sqrt(m_sQ)
                << "\n EminQ = " << m_EminQ
                << "\n q1q2 = " << m_q1q2
                << "\n Exp(YFS) = " << m_expf
                << "\n YFS_IR = " << m_YFS_IR
                << "\n VolMc = " << m_volmc
                << "\n btil = " << m_btil
                << "\n btildestar = " << m_btilStar
                << "\n Mass Weight = " << m_massW
                << "\n dipole = " << m_dipole
                << "\n r1 = " << m_r1
                << "\n r2 = " << m_r2
                << "\n mass r1 = " << m_r1.Mass()
                << "\n mass r2 = " << m_r2.Mass()
                << "\n Hidden Photon Weight = " << m_hideW
                << "\n Photon Scale Weight =  " << m_wt2
                << "\n Pair-shell Jacobian (in it) = " << m_shellW << "\n";
    m_fsrWeight = 0;
  }
  DEBUG_FUNC("FSR for Dipole  = " << m_dipoleFl
             << "\n N Photons = " << m_n
             << "\n N Photons removed = " << m_NRemoved
             << "\n Eprime = " << sqrt(m_dip_sp)
             << "\n Eq = " << sqrt(m_sQ)
             << "\n EminQ = " << m_EminQ
             << "\n q1q2 = " << m_q1q2
             << "\n Exp(YFS) = " << m_expf
             << "\n YFS_IR = " << m_YFS_IR
             << "\n VolMc = " << m_volmc
             << "\n btil = " << m_btil
             << "\n btildestar = " << m_btilStar
             << "\n Mass Weight = " << m_massW
             << "\n dipole = " << m_dipole
             << "\n m_1 = " << m_dipole[0].Mass()
             << "\n m_2 = " << m_dipole[1].Mass()
             << "\n m_v = " << (m_dipole[0] + m_dipole[1]).Mass()
             << "\n r1 = " << m_r1
             << "\n r2 = " << m_r2
             << "\n mass r1 = " << m_r1.Mass()
             << "\n mass r2 = " << m_r2.Mass()
             << "\n Hidden Photon Weight = " << m_hideW
             << "\n Photon Scale Weight =  " << m_wt2
             << "\n Pair-shell Jacobian (in it) = " << m_shellW
             << "\n Cut is =  " << m_cut
             << "\n Total Weight = " << m_fsrWeight << "\n");
}



void FSR::BoostToXFM() {
  Poincare p_rot;
  Vec4D Q = m_dipole[0] + m_dipole[1];
  ATOOLS::Poincare poin(Q);
  for (int i=0; i<2; i++) {
    poin.Boost(m_dipole[i]);
    if(i==0) p_rot = Poincare(m_dipole[i],Vec4D(0.,0.,0.,1.));
    p_rot.Rotate(m_dipole[i]);
  }
  p_dipole->SetRotate(p_rot);
  p_dipole->SetBoost(poin);
}

void FSR::RotateDipole() {
  double costh = 1. - 2.*ran->Get();
  double theta = acos(costh);
  double phi = 2.*M_PI * ran->Get();
  Vec4D t1 = m_dipole[0];
  Vec4D t2 = m_dipole[1];
  int i(0);
  Vec4D t;
  for (auto &p : m_dipole) {
    if (i == 0) t = t1;
    else t = t2;
    double px = p[1], py = p[2], pz = p[3];

    // Rotate around Y axis (theta)
    double pz_theta = cos(theta) * pz - sin(theta) * px;
    double px_theta = sin(theta) * pz + cos(theta) * px;

    // Rotate around Z axis (phi)
    double px_phi = cos(phi) * px_theta - sin(phi) * py;
    double py_phi = sin(phi) * px_theta + cos(phi) * py;

    // Assign rotated components back
    p[1] = px_phi;
    p[2] = py_phi;
    p[3] = pz_theta;
    i++;
  }
  for (auto &p : m_photons) {
    double px = p[1], py = p[2], pz = p[3];

    // Rotate around Y axis (theta)
    double pz_theta = cos(theta) * pz - sin(theta) * px;
    double px_theta = sin(theta) * pz + cos(theta) * px;

    // Rotate around Z axis (phi)
    double px_phi = cos(phi) * px_theta - sin(phi) * py;
    double py_phi = sin(phi) * px_theta + cos(phi) * py;

    // Assign rotated components back
    p[1] = px_phi;
    p[2] = py_phi;
    p[3] = pz_theta;
  }

  double px = m_photonSum[1]; // x
  double py = m_photonSum[2]; // y
  double pz = m_photonSum[3]; // z

  // Rotate around Y axis (theta) ---
  double pz_theta = cos(theta) * pz - sin(theta) * px;
  double px_theta = sin(theta) * pz + cos(theta) * px;

  // Rotate around Z axis (phi) ---
  double px_phi = cos(phi) * px_theta - sin(phi) * py;
  double py_phi = sin(phi) * px_theta + cos(phi) * py;

  // Assign rotated components back ---
  m_photonSum[1] = px_phi;
  m_photonSum[2] = py_phi;
  m_photonSum[3] = pz_theta;
}

void FSR::RejectEvent() {
  DEBUG_FUNC("EVENT REJECETED" << " Exp(YFS) = " << m_expf
             << "\n YFS_IR = " << m_YFS_IR
             << "\n VolMc = " << m_volmc
             << "\n Mass Weight = " << m_massW << "\n"
             << "Hidden Photon Weight = " << m_hideW
             << "\n Photon Scale Weight =  " << m_wt2);
  m_f = m_fbar = 0.0;
  m_fsrWeight  = 0.0;
  m_hideW = 0.0;
  m_photonSum *= 0;
  m_photons.clear();
  m_MassWls.clear();
  m_massW = 0.0;
  m_cut = 1;
  m_sprim = 0;
  m_failed = true;
}

void FSR::Reset() {
  m_f = m_fbar = 0.0;
  m_fsrWeight  = 1.0;
  m_hideW = 0.0;
  m_photonSum *= 0;
  m_photons.clear();
  m_MassWls.clear();
  m_massW = 0.0;
  m_cut = 0;
  m_sprim = 0;
  m_cos.clear();
  m_sin.clear();
  m_yini.clear();
  m_zini.clear();
}




double FSR::Eikonal(const Vec4D &k) {
  return -m_alpi / (4.*M_PI) * (m_dipole[0] / (m_dipole[0] * k) - m_dipole[1] / (m_dipole[1] * k)).Abs2();
}

double FSR::EikonalInterferance(const Vec4D &k) {
  Vec4D p1 = p_dipole->GetOldMomenta(0);
  Vec4D p2 = p_dipole->GetOldMomenta(1);
  MakePair(sqrt(m_dip_sp),p1,p2);
  return m_alpi / (4.*M_PI) * 2.*p1 * p2  / ((k * p1) * (k * p2));
}
double SqLam(double x,double y,double z)
{
  return abs(x*x+y*y+z*z-2.*x*y-2.*x*z-2.*y*z);
}
