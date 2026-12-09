#include "HADRON_RESCATTERING/Main/Deuteron_Production.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Histogram.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Shell_Tools.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Math/Vector.H"
#include <algorithm>
#include <cmath>

using namespace HADRON_RESCATTERING;
using namespace ATOOLS;

Deuteron_Coalescence::Deuteron_Coalescence(double b_coal,
                                           double p_coal,
                                           double sigma,
                                           double delta,
                                           double inv_sigma0,
                                           CoalescenceModel model)
  : m_b_coal(b_coal),
    m_p_coal(p_coal),
    m_sigma(sigma),
    m_delta(delta),
    m_inv_sigma0(inv_sigma0),
    m_model(model)
{}

std::vector<Deuteron_Channel> Deuteron_Coalescence::Channels() {
  return { Deuteron_Channel::pn_dgamma,   Deuteron_Channel::pn_dpi0,
           Deuteron_Channel::pp_dpiplus,  Deuteron_Channel::nn_dpiminus,
           Deuteron_Channel::pn_dpi0pi0,  Deuteron_Channel::pn_dpipluspiminus,
           Deuteron_Channel::pp_dpipluspi0, Deuteron_Channel::nn_dpiminuspi0 };
}

std::string Deuteron_Coalescence::Name(const Deuteron_Channel & channel) {
  switch (channel) {
  case Deuteron_Channel::pn_dgamma:         return "pn_dgamma";
  case Deuteron_Channel::pn_dpi0:           return "pn_dpi0";
  case Deuteron_Channel::pp_dpiplus:        return "pp_dpiplus";
  case Deuteron_Channel::nn_dpiminus:       return "nn_dpiminus";
  case Deuteron_Channel::pn_dpi0pi0:        return "pn_dpi0pi0";
  case Deuteron_Channel::pn_dpipluspiminus: return "pn_dpipluspiminus";
  case Deuteron_Channel::pp_dpipluspi0:     return "pp_dpipluspi0";
  case Deuteron_Channel::nn_dpiminuspi0:    return "nn_dpiminuspi0";
  default: break;
  }
  return "none";
}

std::vector<Flavour> Deuteron_Coalescence::Products(const Deuteron_Channel & channel,
                                                    const bool & anti) {
  Flavour d(kf_deuterium), gam(kf_photon), pi0(kf_pi);
  Flavour pip(kf_pi_plus), pim(Flavour(kf_pi_plus).Bar());
  std::vector<Flavour> fls;
  switch (channel) {
  case Deuteron_Channel::pn_dgamma:         fls = {d, gam};      break;
  case Deuteron_Channel::pn_dpi0:           fls = {d, pi0};      break;
  case Deuteron_Channel::pp_dpiplus:        fls = {d, pip};      break;
  case Deuteron_Channel::nn_dpiminus:       fls = {d, pim};      break;
  case Deuteron_Channel::pn_dpi0pi0:        fls = {d, pi0, pi0}; break;
  case Deuteron_Channel::pn_dpipluspiminus: fls = {d, pip, pim}; break;
  case Deuteron_Channel::pp_dpipluspi0:     fls = {d, pip, pi0}; break;
  case Deuteron_Channel::nn_dpiminuspi0:    fls = {d, pim, pi0}; break;
  default: break;
  }
  // only conjugate charged states, photon and pi0 are self-conjugate
  if (anti) {
    for (size_t i=0;i<fls.size();i++) {
      if (fls[i].IntCharge()!=0) fls[i] = fls[i].Bar();
    }
  }
  return fls;
}

int Deuteron_Coalescence::PairType(Particle * A,Particle * B) {
  const Flavour & flA = A->Flav(), & flB = B->Flav();
  if (!flA.IsNucleon() || !flB.IsNucleon() || flA.IsAnti()!=flB.IsAnti()) return 0;
  return flA.IsAnti() ? -1 : 1;
}

bool Deuteron_Coalescence::Matches(const Deuteron_Channel & channel,
                                   Particle * A,Particle * B) {
  if (PairType(A,B)==0) return false;
  size_t np = (A->Flav().Kfcode()==kf_p_plus) + (B->Flav().Kfcode()==kf_p_plus);
  switch (channel) {
  case Deuteron_Channel::pn_dgamma:
  case Deuteron_Channel::pn_dpi0:
  case Deuteron_Channel::pn_dpi0pi0:
  case Deuteron_Channel::pn_dpipluspiminus: return np==1;
  case Deuteron_Channel::pp_dpiplus:
  case Deuteron_Channel::pp_dpipluspi0:     return np==2;
  case Deuteron_Channel::nn_dpiminus:
  case Deuteron_Channel::nn_dpiminuspi0:    return np==0;
  default: break;
  }
  return false;
}

double Deuteron_Coalescence::Threshold(const Deuteron_Channel & channel) const {
  double mass = 0.;
  for (const Flavour & fl : Products(channel,false)) mass += fl.HadMass();
  return mass;
}

double Deuteron_Coalescence::K(const Vec4D & pA,const Vec4D & pB) {
  Poincare boost(pA+pB);
  Vec4D pAcm = pA;
  boost.Boost(pAcm);
  return 2.*Vec3D(pAcm).Abs();
}

double Deuteron_Coalescence::ImpactParameter2(Particle * A,Particle * B) {
  // positions are in mm; in the pair frame A and B move along -+n, so the
  // separation transverse to n does not depend on the production times
  Poincare boost(A->Momentum()+B->Momentum());
  Vec4D xA = A->XProd(), xB = B->XProd(), pA = A->Momentum();
  boost.Boost(xA); boost.Boost(xB); boost.Boost(pA);
  Vec3D dx = Vec3D(xA)-Vec3D(xB), n = Vec3D(pA);
  if (n.Abs()>0.) n = n/n.Abs();
  double dl = dx*n;
  return std::max(0.,dx.Sqr()-dl*dl)*1.e24;   // mm^2 -> fm^2
}

double Deuteron_Coalescence::Sigma(const Deuteron_Channel & channel,
                                   Particle * A,Particle * B) {
  // The fits are not all zero below threshold (e.g. the d pi pi ones),
  // so enforce the kinematic thresholds here, as in the paper.
  if ((A->Momentum()+B->Momentum()).Mass()<=Threshold(channel)) return 0.;
  switch (channel) {
  case Deuteron_Channel::pn_dgamma:         return m_bb.pnToDGamma(A,B);
  case Deuteron_Channel::pn_dpi0:           return m_bb.pnToDPiZero(A,B);
  case Deuteron_Channel::pp_dpiplus:        return m_bb.ppToDPiPlus(A,B);
  case Deuteron_Channel::nn_dpiminus:       return m_bb.nnToDPiMinus(A,B);
  case Deuteron_Channel::pn_dpi0pi0:        return m_bb.pnToPiZeroPiZero(A,B);
  case Deuteron_Channel::pn_dpipluspiminus: return m_bb.pnToPiPlusPiMinus(A,B);
  case Deuteron_Channel::pp_dpipluspi0:     return m_bb.ppToPiPlusPiZero(A,B);
  case Deuteron_Channel::nn_dpiminuspi0:    return m_bb.nnToPiMinusPiZero(A,B);
  default: break;
  }
  return 0.;
}

std::vector<Channel_Probability>
Deuteron_Coalescence::Probabilities(Particle * A,Particle * B,const double & b2_fm2) {
  std::vector<Channel_Probability> probs;
  if (PairType(A,B)==0) return probs;
  if (m_model==CoalescenceModel::CrossSectionModel) {
    for (const Deuteron_Channel & ch : Channels()) {
      if (!Matches(ch,A,B)) continue;
      double sigma = Sigma(ch,A,B);
      if (sigma<=0.) continue;
      // sigma in microbarn, 1/sigma_0 in 1/barn.
      probs.push_back({ch, sigma, std::min(1.,sigma*1.e-6*m_inv_sigma0)});
    }
    return probs;
  }
  // Coalescence-type models: only p n -> d gamma conserves charge.
  if (!Matches(Deuteron_Channel::pn_dgamma,A,B)) return probs;
  // k = |p_p - p_n| in the pair frame [GeV]
  double k = K(A->Momentum(),B->Momentum()), P = 0.;
  if (m_model==CoalescenceModel::HardDisk) {
    // P = theta(p_coal - k) theta(b_coal - b), arXiv:1504.07242 Eq. (1),
    // arXiv:2603.19352 Eqs. (5), (6); b_coal <= 0: no b condition
    bool space = m_b_coal>0.;
    if (k<m_p_coal && (!space || b2_fm2<m_b_coal*m_b_coal)) P = 1.;
  }
  else if (m_model==CoalescenceModel::GaussianWigner) {
    // P = exp(-b^2/(2 sigma^2)) exp(-q^2 delta^2/2),
    // arXiv:2411.04815 Eq. (S7), arXiv:2603.19352 Eq. (19), with N = 1.
    // q = (p_p - p_n)/2 in the pair frame (arXiv:2603.19352, at Eq. (10)),
    // so q = k/2; q delta is made dimensionless with hbar c.
    const double hbarc = 0.1973269804;           // GeV fm
    double q      = 0.5*k;                       // GeV
    double qdelta = q*m_delta/hbarc;
    double Pspace = std::exp(-b2_fm2/(2.*m_sigma*m_sigma));
    double Pmom   = std::exp(-0.5*qdelta*qdelta);
    P = Pspace*Pmom;
  }
  if (P>0.) probs.push_back({Deuteron_Channel::pn_dgamma, 0., P});
  return probs;
}

Deuteron_Channel Deuteron_Coalescence::SelectChannel(Particle * A,Particle * B,
                                                     const double & b2_fm2) {
  std::vector<Channel_Probability> success;
  double sigsum = 0.;
  for (const Channel_Probability & cp : Probabilities(A,B,b2_fm2)) {
    if (ran->Get()<cp.prob) { success.push_back(cp); sigsum += cp.sigma; }
  }
  if (success.empty())   return Deuteron_Channel::none;
  if (success.size()==1 || sigsum<=0.) return success[0].channel;
  double r = ran->Get()*sigsum;
  // pick one of them with probability sigma_i / sum of sigma
  for (const Channel_Probability & cp : success) {
    r -= cp.sigma;
    if (r<=0.) return cp.channel;
  }
  return success.back().channel;
}

void Deuteron_Coalescence::Isotropic(const double & p,Vec3D & dir) const {
  double cosT = 1.-2.*ran->Get(), sinT = sqrt(std::max(0.,1.-cosT*cosT));
  double phi  = 2.*M_PI*ran->Get();
  dir = p*Vec3D(sinT*cos(phi),sinT*sin(phi),cosT);
}

void Deuteron_Coalescence::TwoBody(const Vec4D & P,const double & m1,const double & m2,
                                   Vec4D & p1,Vec4D & p2) const {
  // isotropic two-body decay in the rest frame of P, boosted back with P
  double M2 = P.Abs2(), M = sqrt(M2);
  double lambda = (M2-sqr(m1+m2))*(M2-sqr(m1-m2));
  double p = sqrt(std::max(0.,lambda))/(2.*M);
  Vec3D dir;
  Isotropic(p,dir);
  p1 = Vec4D(sqrt(p*p+m1*m1), dir);
  p2 = Vec4D(sqrt(p*p+m2*m2),-dir);
  Poincare boost(P);
  boost.BoostBack(p1);
  boost.BoostBack(p2);
}

bool Deuteron_Coalescence::FinalState(const Deuteron_Channel & channel,
                                      const Vec4D & pA,const Vec4D & pB,
                                      std::vector<Vec4D> & moms) const {
  std::vector<Flavour> fls = Products(channel,false);
  Vec4D  P     = pA+pB;
  double s     = P.Abs2(), sqrtS = sqrt(std::max(0.,s));
  moms.assign(fls.size(),Vec4D());
  if (fls.empty() || sqrtS<=Threshold(channel)) return false;
  if (fls.size()==2) {
    TwoBody(P,fls[0].HadMass(),fls[1].HadMass(),moms[0],moms[1]);
    return true;
  }
  // Three-body final state d pi pi, Sec. III D: flat phase space, i.e. a
  // uniform point (m_pipi^2, m_dpi^2) inside the Dalitz region.  The
  // deuteron energy is fixed by the invariant mass of the other two,
  //    E_d = (s + m_d^2 - m_pipi^2)/(2 sqrt(s)),
  // (Eq. (15) of the paper is printed with m_dpi^2 here, which is a typo).
  // For given m_pipi, flat phase space means an isotropic pi pi decay in
  // their rest frame, so only m_pipi^2 has to be taken from the Dalitz point.
  double m1 = fls[0].HadMass(), m2 = fls[1].HadMass(), m3 = fls[2].HadMass();
  double m23min = sqr(m2+m3), m23max = sqr(sqrtS-m1);
  double m12min = sqr(m1+m2), m12max = sqr(sqrtS-m3);
  double m23sq  = -1.;
  for (size_t trial=0;trial<10000;trial++) {
    double m23 = m23min+ran->Get()*(m23max-m23min);
    double m12 = m12min+ran->Get()*(m12max-m12min);
    double M23 = sqrt(m23);
    double E2  = (m23-m3*m3+m2*m2)/(2.*M23), E1 = (s-m23-m1*m1)/(2.*M23);
    double q2  = sqrt(std::max(0.,E2*E2-m2*m2)), q1 = sqrt(std::max(0.,E1*E1-m1*m1));
    double lo  = sqr(E1+E2)-sqr(q1+q2), hi = sqr(E1+E2)-sqr(q1-q2);
    if (m12>=lo && m12<=hi) { m23sq = m23; break; }
  }
  if (m23sq<0.) return false;
  double E_d = (s+m1*m1-m23sq)/(2.*sqrtS);
  double p_d = sqrt(std::max(0.,E_d*E_d-m1*m1));
  Vec3D dir;
  Isotropic(p_d,dir);
  Vec4D pd_cm(E_d,dir), ppipi_cm(sqrtS-E_d,-dir);
  Vec4D p2_cm, p3_cm;
  TwoBody(ppipi_cm,m2,m3,p2_cm,p3_cm);
  Poincare boost(P);
  boost.BoostBack(pd_cm);
  boost.BoostBack(p2_cm);
  boost.BoostBack(p3_cm);
  moms[0] = pd_cm; moms[1] = p2_cm; moms[2] = p3_cm;
  return true;
}

Blob * Deuteron_Coalescence::BuildBlob(const Deuteron_Channel & channel,
                                       Particle * A,Particle * B) {
  std::vector<Vec4D> moms;
  if (!FinalState(channel,A->Momentum(),B->Momentum(),moms)) {
    msg_Out()<<METHOD<<": "<<Name(channel)<<" closed for sqrt(s) = "
             <<(A->Momentum()+B->Momentum()).Mass()<<", skipping.\n";
    return nullptr;
  }
  std::vector<Flavour> fls = Products(channel,PairType(A,B)<0);
  Vec4D pos = 0.5*(A->XProd()+B->XProd());
  Blob * blob = new Blob();
  blob->SetType(btp::Soft_Collision);
  blob->SetTypeSpec("Deuteron_Formation: "+Name(channel));
  blob->SetStatus(blob_status::needs_hadrondecays);
  blob->SetPosition(pos);
  blob->SetId();
  for (Particle * part : {A,B}) {
    part->SetStatus(part_status::decayed);
    blob->AddToInParticles(part);
  }
  for (size_t i=0;i<fls.size();i++) {
    Particle * out = new Particle(-1,fls[i],moms[i],'F');
    out->SetNumber();
    out->SetPosition(pos);
    blob->AddToOutParticles(out);
  }
  return blob;
}

Blob * Deuteron_Coalescence::operator()(Particle * A,Particle * B,
                                        const double & b2_fm2) {
  Deuteron_Channel channel = SelectChannel(A,B,b2_fm2);
  if (channel==Deuteron_Channel::none) return nullptr;
  return BuildBlob(channel,A,B);
}

void Deuteron_Coalescence::WriteCrossSections(const std::string & dir) {
  // sigma(k) [mub] of every channel of the cross-section model, for a nucleon
  // pair of the right flavours at rest, at 400 values of k between 0.01 and
  // 5 GeV, written as <dir>/sigma_k_<channel>.dat.  The same function Sigma()
  // as in the event generation is called, so the thresholds are included.
  MakeDir(dir,true);
  size_t nbins = 400;
  double kmin  = 0.01, kmax = 5.0, dk = (kmax-kmin)/double(nbins);
  for (const Deuteron_Channel & ch : Channels()) {
    // the nucleons of the channel, from its name ("pn_dgamma" -> p and n)
    std::string name = Name(ch);
    Flavour flA(name[0]=='p' ? kf_p_plus : kf_n);
    Flavour flB(name[1]=='p' ? kf_p_plus : kf_n);
    Histogram hsig(0,kmin,kmax,nbins);
    for (size_t i=0;i<nbins;i++) {
      double k = kmin+(i+0.5)*dk;
      // back to back along z in the pair rest frame, |p_A - p_B| = k
      double q = k/2.;
      Vec4D pA(std::sqrt(q*q+sqr(flA.HadMass())),0.,0., q);
      Vec4D pB(std::sqrt(q*q+sqr(flB.HadMass())),0.,0.,-q);
      Particle A(-1,flA,pA), B(-1,flB,pB);
      hsig.Insert(k,Sigma(ch,&A,&B));
    }
    hsig.Output(dir+"/sigma_k_"+name+".dat");
  }
  msg_Info()<<METHOD<<": cross sections written to "<<dir<<"/sigma_k_*.dat\n";
}
