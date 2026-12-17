#include "SPINDLE++/Decays/Cluster_To_Hadrons.H"
#include "SPINDLE++/Tools/Isospin.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Mass_Shifter.H"
#include "SPINDLE++/Tools/Single_Transitions.H"
#include "ATOOLS/Math/Poincare.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include <cmath>
#include <cstdint>
#include <algorithm>

using namespace SPINDLE;
using namespace ATOOLS;

Cluster_To_Hadrons::Cluster_To_Hadrons() :
  p_table(NULL), p_waves(NULL), p_stransitions(NULL), p_dtransitions(NULL),
  m_Rbw(1./0.1973269804), m_lsrecoupling(false),
  m_beta3p0(0.4), m_lam1(0), m_lam2(0), m_densities(true),
  m_widthmin(0.1), m_widthminss(0.1), m_reach(1.), m_resweight(1.) {}

void Cluster_To_Hadrons::Init(Multiplet_Table * table) {
  if (table==NULL) {
    msg_Error()<<METHOD<<": no Multiplet_Table -- Spindle must own one and"
               <<" pass it in.\n";
    return;
  }
  p_table = table;
  p_waves = hadpars->GetWaveFunctions();
  p_stransitions = hadpars->GetSingleTransitions();
  p_dtransitions = hadpars->GetDoubleTransitions();
  BuildIndex();
  ReadSettings();
}

/*!
  The barrier, radius, amplitude and resonance settings; radii from fm to
  1/GeV.
*/
void Cluster_To_Hadrons::ReadSettings() {
  m_Rbw = hadpars->Get("decay_radius")/0.1973269804;   // fm -> 1/GeV
  m_R0mass        = hadpars->Get("decay_radius_m0");
  m_lsrecoupling   = hadpars->Switch("decay_ls_recoupling");
  m_densities      = hadpars->Switch("hadron_spin_density");
  m_beta3p0        = hadpars->Get("decay_3p0_beta");
  m_widthmin       = hadpars->Get("resonance_width_min");
  m_widthminss     = hadpars->Get("resonance_width_min_ss");
  m_reach          = hadpars->Get("resonance_reach");
  m_resweight      = hadpars->Get("resonance_weight");
}

/*!
  R = R_0 (M* + M_0)/M_0, with M* = M_cluster - sum of the two partons'
  constituent masses.

  A heavier cluster is a more excited one and therefore a larger one, so R
  grows with the mass above the constituents rather than falling with the
  mass.  M* rather than M because the constituent masses are not excitation:
  a b bbar cluster sitting at 10 GeV is two heavy quarks nearly at rest, not
  a hugely excited object, and 1/M or M/M_0 would call it one either way.
  R_0 = decay_radius = 1 fm is the proton, M_0 = decay_radius_m0 = 1 GeV
  the scale over which excitation grows the object; at M* = 0 the cluster is
  proton-sized, at M* = 1 GeV it is twice that.
*/
double Cluster_To_Hadrons::Radius(Cluster * cl) const {
  if (cl==NULL) return m_Rbw;
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  const double mc = hadpars->DressMass((*cl)[0]->Flavour())+
                    hadpars->DressMass((*cl)[1]->Flavour());
  //! never negative: a cluster below its own constituents is R_0-sized
  const double Mstar = Max(M-mc,0.);
  return m_Rbw*(Mstar+m_R0mass)/m_R0mass;
}

double Cluster_To_Hadrons::Barrier(const int & L,const double & q,
                                   const double & R) const {
  double z = sqr(q*R);
  double f = 1., norm = 1.;
  switch (L) {
  case 0: f = 1.; norm = 1.; break;
  case 1: f = 2.*z/(z+1.);                          norm = 2.;     break;
  case 2: f = 13.*z*z/(sqr(z-3.)+9.*z);             norm = 13.;    break;
  case 3: f = 277.*z*z*z/(z*sqr(z-15.)+9.*sqr(2.*z-5.));
          norm = 277.;   break;
  case 4: f = 12746.*std::pow(z,4)/(sqr(z*z-45.*z+105.)+25.*z*sqr(2.*z-21.));
          norm = 12746.; break;
  default: f = std::pow(2.*z/(z+1.),L);             norm = std::pow(2.,L); break;
  }
  /*!
    F_L^2 is divided by its large-z constant (1, 2, 13, 277, 12746), the
    normalisation of the individual barrier and not a statement about
    different L: the threshold behaviour z^L is kept and the L-dependent
    plateau removed, which would otherwise favour the channels whose hadron
    spins force a high L.
  */
  return f/norm;
}

const Hadron_Entry * Cluster_To_Hadrons::Entry_Of(const Flavour & h) const {
  std::map<Flavour,const Hadron_Entry *>::const_iterator it(m_byflav.find(h));
  return (it!=m_byflav.end()) ? it->second : NULL;
}

/*!
  Double_Transitions::operator[] throws fatal_error("Illegal flavour
  combination") for a missing pair rather than returning null, so the lookup
  is wrapped here and a missing pair gives an empty list.

  "No pair of that content" is a normal answer: a (diquark, antidiquark)
  cluster has no single hadron and may have no pair either.  An empty map
  altogether -- every popping
  weight zero, so FillMap skips every pair -- is not, and the message says
  which of the two it is.
*/
Double_Transition_List *
Cluster_To_Hadrons::PairList(const Flavour_Pair & cpair) const {
  if (p_dtransitions==NULL) return NULL;
  try { return p_dtransitions->operator[](cpair); }
  catch (...) {
    static long nwarn = 0;
    if (nwarn++<5)
      msg_Error()<<METHOD<<": the double-transition table has no entry for ["
                 <<cpair.first<<", "<<cpair.second<<"]; this cluster has no "
                 <<"two-hadron channel.  If every content is missing the table "
                 <<"is empty -- check the constituent popping weights, which "
                 <<"Double_Transitions::FillMap requires to be non-zero.\n";
  }
  return NULL;
}

/*!
  The candidate pairs come from Double_Transitions, which answers exactly
  this question: for the flavour pair of this cluster, which pairs of hadrons
  can it become and with what relative weight, popping weight and all.  Its
  entries are keyed on the hadron pair, so the duplicate case is closed by
  construction.

  RawWeight, not operator[]: the table is normalised per flavour pair.  For
  one cluster that is a constant and cancels, so either would do here -- but
  the raw weight is the quantity that means something on its own, and using
  it keeps this call comparable with any other that sums over pairs.
*/
std::vector<Cluster_To_Hadrons::Channel>
Cluster_To_Hadrons::Channels(Cluster * cl) const {
  if ((*cl)[0]->Flavour().IsDiQuark() && (*cl)[1]->Flavour().IsDiQuark())
    return DiquarkChannels(cl);
  std::vector<Channel> out;
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  const double Rcl = Radius(cl);           // this cluster's own barrier radius
  if (p_dtransitions==NULL) return out;
  Flavour_Pair cpair;
  cpair.first = (*cl)[0]->Flavour(); cpair.second = (*cl)[1]->Flavour();
  Double_Transition_List * dtl = PairList(cpair);
  if (dtl==NULL) return out;
  for (Double_Transition_List::iterator dit=dtl->begin();dit!=dtl->end();dit++) {
    const Hadron_Entry * h1 = Entry_Of(dit->first.first);
    const Hadron_Entry * h2 = Entry_Of(dit->first.second);
    if (h1==NULL || h2==NULL) continue;
    if (h1->mass+h2->mass>=M) continue;
    const double fw = p_dtransitions->RawWeight(cpair,dit->first);
    if (fw<=0.) continue;
    MakeChannel(cl,M,Rcl,h1,dit->first.first,h2,dit->first.second,fw,out);
  }
  return out;
}

/*!
  A candidate pair made a channel, if C-parity allows it, with the (L', S')
  the cluster's J and P allow, C-parity for a particle-antiparticle pair,
  Bose symmetry for two identical hadrons (L' + S' even), and each (L', S')
  scaled by the fraction of the channel's isospin content that isospin,
  G-parity and the generalised Bose symmetry allow (Isospin), its
  amplitude by the square root.  Its weight is f_w qstar/(8 pi M^2) times the
  sum of its |A_L'S'|^2, f_w the pair's transition weight, divided by
  (2j1+1)(2j2+1) for a 3P0 channel, whose recoupling counts the spin states.
*/
void Cluster_To_Hadrons::MakeChannel(Cluster * cl,
                                     const double & M,const double & Rcl,
                                     const Hadron_Entry * h1,const Flavour & fl1,
                                     const Hadron_Entry * h2,const Flavour & fl2,
                                     const double & fw,
                                     std::vector<Channel> & out) const {
  if (cl->C()!=0 && h1->C!=0 && h2->C!=0 && cl->C()!=h1->C*h2->C) return;
  Channel ch; ch.h1 = h1; ch.h2 = h2; ch.fl1 = fl1; ch.fl2 = fl2;
  ch.LS = Multiplet_Table::AllowedLS(cl->TwoJ(),cl->P(),*h1,*h2,
                                     Multiplet_Table::Parity(*h1,fl1),
                                     Multiplet_Table::Parity(*h2,fl2));
  if (cl->C()!=0 && fl1==fl2.Bar() && !(fl1==fl2)) {
    std::vector<std::pair<int,int> > keep;
    for (const std::pair<int,int> & ls : ch.LS)
      if ((((ls.first+ls.second/2)%2) ? -1 : 1)==cl->C()) keep.push_back(ls);
    ch.LS = keep;
  }
  if (fl1==fl2) {
    std::vector<std::pair<int,int> > keep;
    for (const std::pair<int,int> & ls : ch.LS)
      if ((ls.first+ls.second/2)%2==0) keep.push_back(ls);
    ch.LS = keep;
  }
  const std::vector<double> iso = Isospin::ChannelFactors(cl,*h1,fl1,*h2,fl2,ch.LS);
  std::vector<std::pair<int,int> > keep;
  for (size_t k=0;k<ch.LS.size();k++)
    if (iso[k]>1.e-12) { keep.push_back(ch.LS[k]); ch.iso.push_back(iso[k]); }
  ch.LS = keep;
  if (FinishChannel(ch,cl,M,fw,Rcl)) out.push_back(ch);
}

/*!
  The 3P0 radial overlaps of a harmonic-oscillator cluster of orbital l
  (width bA) decaying to S-wave hadrons (widths bB, bC) at momentum q, for
  L' = l - 1 (fm) and l + 1 (fp).
*/
void Cluster_To_Hadrons::ThreePZeroRadial(const int & l,const double & bA,
                                          const double & bB,const double & bC,
                                          const double & q,double & fm,
                                          double & fp) {
  fm = fp = 0.;
  const double b = 0.5/(bB*bB)+0.5/(bC*bC), al = 0.5/(bA*bA)+b, ka = b/(2.*al);
  const double ex = std::exp(-0.25*b*q*q*(1.-b/al));
  const double nbc = std::pow(bB*bC,-1.5);
  const double fpi = 4.*M_PI, G0 = std::pow(M_PI/al,1.5);
  const double T1 = (ka-1.)*q*sqrt(3./fpi)*std::pow(ka*q,l)*sqrt((2.*l+1.)/fpi)*G0;
  if (l==0) {
    //! I_0 = <0 0 1 0|1 0> sqrt(3/4pi) f_1
    fp = ex*nbc*T1/sqrt(3./fpi);
    return;
  }
  const double cl1 = sqrt(fpi*l*(2.*l+1.)/3.);
  double I[2];
  for (int m=0;m<=1;m++) {
    const double T2 = cl1*Spin_Coupling::CG(2,2*m,2*(l-1),0,2*l,2*m)*
                      std::pow(ka*q,l-1)*sqrt((2.*l-1.)/fpi)*(3./fpi)*
                      (m%2 ? -1. : 1.)*0.5/al*G0;
    I[m] = ex*nbc*((m==0 ? T1 : 0.)+T2);
  }
  PartialWaves(l,I,fm,fp);
}

/*!
  The overlap is a polynomial in x = q/beta times exp(-x^2/12), peaked below
  x ~ sqrt(6(l+2)); the scan runs well past that, in steps fine enough that
  the peak is found to a fraction of a percent.
*/
double Cluster_To_Hadrons::RadialPeak(const int & l) const {
  std::map<int,double>::const_iterator it = m_radialpeak.find(l);
  if (it!=m_radialpeak.end()) return it->second;
  const double qmax = m_beta3p0*(6.*sqrt(l+2.)+12.);
  const int n = 4000;
  double peak = 0.;
  for (int i=1;i<=n;i++) {
    double fm = 0., fp = 0.;
    ThreePZeroRadial(l,m_beta3p0,m_beta3p0,m_beta3p0,qmax*i/n,fm,fp);
    peak = Max(peak,sqrt(fm*fm+fp*fp));
  }
  m_radialpeak[l] = peak;
  return peak;
}

//! I_m = sum_{L'} <l m 1 -m|L' 0> sqrt((2L'+1)/4pi) f_{L'}, solved for f_{l-+1}
void Cluster_To_Hadrons::PartialWaves(const int & l,const double I[2],
                                      double & fm,double & fp) {
  const double fpi = 4.*M_PI;
  const int Lm = l-1, Lp = l+1;
  double A[2][2];
  for (int m=0;m<=1;m++) {
    A[m][0] = Spin_Coupling::CG(2*l,2*m,2,-2*m,2*Lm,0)*sqrt((2.*Lm+1.)/fpi);
    A[m][1] = Spin_Coupling::CG(2*l,2*m,2,-2*m,2*Lp,0)*sqrt((2.*Lp+1.)/fpi);
  }
  const double det = A[0][0]*A[1][1]-A[0][1]*A[1][0];
  if (std::fabs(det)<1.e-300) return;
  fm = (I[0]*A[1][1]-I[1]*A[0][1])/det;
  fp = (A[0][0]*I[1]-A[1][0]*I[0])/det;
}

/*!
  The two hadrons' spin density matrices: in their helicity frames from the
  amplitudes H f_lam(theta, phi), then into the event frame's canonical axes
  as each hadron sees them.
*/
void Cluster_To_Hadrons::Densities(const Channel & C,const double & ct,
                                   const double & phi,const Vec3D & dir,const Vec3D & e1,
                                   const Vec3D & e2,const Vec3D & e3,
                                   const Vec4D & p1,const Vec4D & p2,
                                   const Vec4D & P) {
  m_rho1 = Spin_Density(); m_rho2 = Spin_Density();
  std::vector<std::complex<double> > r1, r2;
  if (!HelicityDensities(C,ct,phi,r1,r2)) return;
  const double st = sqrt(Max(1.-ct*ct,0.));
  const Vec3D x1 = ct*cos(phi)*e1+ct*sin(phi)*e2-st*e3;
  Vec3D X1 = Spin_Transport::FromFrame(x1,p1,P), Z1 = Spin_Transport::FromFrame(dir,p1,P);
  X1 -= (X1*Z1)*Z1; X1 = X1/X1.Abs();
  Vec3D X2 = Spin_Transport::FromFrame((-1.)*x1,p2,P);
  Vec3D Z2 = Spin_Transport::FromFrame((-1.)*dir,p2,P);
  X2 -= (X2*Z2)*Z2; X2 = X2/X2.Abs();
  m_rho1 = Spin_Density::FromFrame(C.h1->twoJ,r1,X1,cross(Z1,X1),Z1);
  m_rho2 = Spin_Density::FromFrame(C.h2->twoJ,r2,X2,cross(Z2,X2),Z2);
}

//! rho in each hadron's helicity frame; hadron 2 carries (-1)^{j2-lam2}
bool Cluster_To_Hadrons::HelicityDensities(const Channel & C,const double & ct,
                                           const double & phi,
                                           std::vector<std::complex<double> > & r1,
                                           std::vector<std::complex<double> > & r2) const {
  typedef std::complex<double> Cx;
  const int j1 = C.h1->twoJ, j2 = C.h2->twoJ, n1 = C.n1, n2 = C.n2;
  if (int(C.H.size())!=n1*n2) return false;
  const double th = std::acos(Max(-1.,Min(1.,ct)));
  const std::vector<Cx> a = State(C);
  std::vector<Cx> A(size_t(n1*n2),Cx(0.));
  double norm = 0.;
  for (int x=0;x<n1;x++) for (int y=0;y<n2;y++) {
    const int lam = j1-2*x-(j2-2*y);
    if (abs(lam)>C.twoJ) continue;
    A[x*n2+y] = C.H[x*n2+y]*Angular(a,C.twoJ,lam,th,phi);
    norm += std::norm(A[x*n2+y]);
  }
  if (!(norm>0.)) return false;
  r1.assign(size_t(n1*n1),Cx(0.)); r2.assign(size_t(n2*n2),Cx(0.));
  for (int x=0;x<n1;x++) for (int z=0;z<n1;z++)
    for (int y=0;y<n2;y++) r1[x*n1+z] += A[x*n2+y]*std::conj(A[z*n2+y])/norm;
  for (int y=0;y<n2;y++) for (int w=0;w<n2;w++) {
    const double ph = (y+w)%2 ? -1. : 1.;
    for (int x=0;x<n1;x++) r2[y*n2+w] += ph*A[x*n2+y]*std::conj(A[x*n2+w])/norm;
  }
  return true;
}

bool Cluster_To_Hadrons::PopsQuarkPair(const Channel & ch,Cluster * cl) {
  if (ch.h1->L!=0 || ch.h2->L!=0) return false;
  //! the cluster's (l, S, J) must be a state: Cluster_Spin always makes one,
  //! a cluster that bypassed it keeps the barrier
  const int l2 = 2*int(cl->L()), S2 = cl->TwoS(), J2 = cl->TwoJ();
  if (J2<abs(l2-S2) || J2>l2+S2 || (l2+S2+J2)%2!=0) return false;
  const int nd = int((*cl)[0]->Flavour().IsDiQuark())+
                 int((*cl)[1]->Flavour().IsDiQuark());
  const int nb = int(ch.h1->baryon)+int(ch.h2->baryon);
  //! q qbar -> two mesons, or q [qq] -> meson + baryon: the baryon number
  //! the hadrons carry is the constituents', so the popped pair is q qbar
  return nd<=1 && nb==nd;
}

double Cluster_To_Hadrons::ThreePZero(const Channel & ch,const int & L,
                                      const int & twoS) {
  const int J = ch.twoJ, twoL = 2*L;
  const double O = sqrt((J+1.)*(twoL+1.)*(twoS+1.))*
                   Spin_Coupling::NineJ(ch.twolA,ch.twoSA,J,2,2,0,twoL,twoS,J);
  const int j1 = ch.h1->twoJ, j2 = ch.h2->twoJ;
  const double Q = sqrt((ch.twoSA+1.)*3.*(j1+1.)*(j2+1.))*
                   Spin_Coupling::NineJ(ch.twos1,ch.twos2,ch.twoSA,1,1,2,
                                        j1,j2,twoS);
  return O*Q;
}

/*!
  The reduced amplitude A_{L'S'}: the square root of the barrier, so |A|^2 is
  the barrier; for a 3P0 channel the oscillator overlap replaces it
  (decay_amplitudes 0) and the 3P0 spin factor multiplies either; with
  decay_ls_recoupling the LS -> jj recoupling of the hadrons' own (l, s).
  The overlap is divided by its peak over q (RadialPeak), as the barrier by
  its plateau, so the 3P0 channels and the barrier channels of one cluster
  compete on one scale; the ratio of the two partial waves L' = l -+ 1 is
  kept.
*/
double Cluster_To_Hadrons::LSAmplitude(const Channel & ch,const int & L,
                                       const int & twoS,const double & R) const {
  double a = sqrt(Max(Barrier(L,ch.qstar,R),0.));
  if (ch.tpz) {
    double fm = 0., fp = 0.;
    ThreePZeroRadial(ch.twolA/2,m_beta3p0,m_beta3p0,m_beta3p0,ch.qstar,fm,fp);
    a = (L==ch.twolA/2+1) ? fp : (L==ch.twolA/2-1 ? fm : 0.);
    const double peak = RadialPeak(ch.twolA/2);
    a = peak>0. ? a/peak*ThreePZero(ch,L,twoS) : 0.;
  }
  if (m_lsrecoupling) a *= Recoupling(ch,twoS);
  return a;
}

/*!
  The coherent, equal-weight sum over the cluster-side (S_sum, L_int) of the
  LS -> jj recoupling of the two hadrons' own (l_i, s_i); exactly 1 for two
  S-wave hadrons.  A model choice, hence a switch.
*/
double Cluster_To_Hadrons::Recoupling(const Channel & ch,const int & twoS) const {
  double r = 0.;
  const int l1 = 2*ch.h1->L, l2 = 2*ch.h2->L;
  const int s1 = ch.h1->twoS, s2 = ch.h2->twoS;
  for (int Ss=abs(s1-s2);Ss<=s1+s2;Ss+=2)
    for (int Li=abs(l1-l2);Li<=l1+l2;Li+=2)
      r += Spin_Coupling::Recoupling(s1,s2,Ss,l1,l2,Li,ch.h1->twoJ,ch.h2->twoJ,twoS);
  return r;
}

/*!
  The helicity amplitudes by Jacob-Wick from the (L',S') amplitudes,
  H_{lam1 lam2} = sum sqrt((2L'+1)/(2J+1)) A_{L'S'} <L'0;S'lam|J lam>
  <j1 lam1; j2 -lam2|S' lam>, lam = lam1 - lam2, and their squares.  (L',S')
  below 1e-7 of the largest amplitude are skipped: the barriers of a high-J
  cluster span tens of decades and the tail contributes to no digit.
*/
void Cluster_To_Hadrons::BuildHelicityAmplitudes(Channel & ch,
                                                 const double & R) const {
  const int j1 = ch.h1->twoJ, j2 = ch.h2->twoJ;
  ch.n1 = j1+1; ch.n2 = j2+1;
  ch.hw.assign(size_t(ch.n1*ch.n2),0.);
  ch.H.assign(size_t(ch.n1*ch.n2),0.);
  ch.A.assign(ch.LS.size(),0.);
  double amax = 0., sum = 0.;
  for (size_t k=0;k<ch.LS.size();k++) {
    ch.A[k] = LSAmplitude(ch,ch.LS[k].first,ch.LS[k].second,R);
    if (ch.iso.size()==ch.LS.size()) ch.A[k] *= sqrt(ch.iso[k]);
    amax = Max(amax,fabs(ch.A[k]));
  }
  for (int i1=0;i1<ch.n1;i1++)
    for (int i2=0;i2<ch.n2;i2++) {
      const double H = HelicityAmplitude(ch,j1-2*i1,j2-2*i2,1.e-7*amax);
      ch.hw[size_t(i1*ch.n2+i2)] = H*H;
      ch.H[size_t(i1*ch.n2+i2)]  = H;
      sum += H*H;
    }
  ch.hsum = sum;
}

double Cluster_To_Hadrons::HelicityAmplitude(const Channel & ch,const int & lam1,
                                             const int & lam2,const double & acut) const {
  const int J = ch.twoJ, lam = lam1-lam2;
  if (abs(lam)>J) return 0.;
  double H = 0.;
  for (size_t k=0;k<ch.LS.size();k++) {
    if (fabs(ch.A[k])<=acut) continue;
    const int twoL = 2*ch.LS[k].first, twoS = ch.LS[k].second;
    if (!Spin_Coupling::Tri(twoL,twoS,J)) continue;
    const double c1 = Spin_Coupling::CGCached(twoL,0,twoS,lam,J,lam);
    if (c1==0.) continue;
    const double c2 = Spin_Coupling::CGCached(ch.h1->twoJ,lam1,ch.h2->twoJ,
                                              -lam2,twoS,lam);
    if (c2==0.) continue;
    H += sqrt(double(twoL+1)/double(J+1))*ch.A[k]*c1*c2;
  }
  return H;
}

/*!
  A channel's helicity amplitudes and weight, and the cluster's state a_M
  over the projections of J, not of L, which the decay starts from.  The
  weight is g = sum |H|^2, which equals sum_{L'} F_{L'}^2 because Jacob-Wick
  is an isometry between the (L',S') and helicity bases, so the channel rate
  and the helicity distribution come from one amplitude.
*/
bool Cluster_To_Hadrons::FinishChannel(Channel & ch,Cluster * cl,
                                       const double & M,const double & fw,
                                       const double & R) const {
  if (ch.LS.empty()) return false;
  const double m1 = ch.h1->mass, m2 = ch.h2->mass;
  ch.qstar = sqrt(Max((M*M-sqr(m1+m2))*(M*M-sqr(m1-m2)),0.))/(2.*M);
  ch.twoJ = cl->TwoJ();
  ch.twoM = 2*cl->M()+cl->TwoMS();
  if (abs(ch.twoM)>ch.twoJ) ch.twoM = (ch.twoM>0 ? ch.twoJ : -ch.twoJ);
  ch.aM   = cl->Amplitudes();
  SetThreePZero(ch,cl);
  BuildHelicityAmplitudes(ch,R);
  if (ch.hsum<=0.) return false;
  //! the transition weights carry each hadron's 2j+1; the 3P0 recoupling
  //! counts the spin states itself, so it gets the weight without them
  const double spins = ch.tpz ? (ch.h1->twoJ+1.)*(ch.h2->twoJ+1.) : 1.;
  //! the width of a state of definite J: no average over its 2J+1 states
  ch.weight = fw/spins*ch.qstar/(8.*M_PI*M*M)*ch.hsum;
  return ch.weight>0.;
}

void Cluster_To_Hadrons::SetThreePZero(Channel & ch,Cluster * cl) const {
  ch.tpz = PopsQuarkPair(ch,cl);
  if (!ch.tpz) return;
  ch.twolA = 2*int(cl->L());
  ch.twoSA = cl->TwoS();
  ch.twos1 = Spin_Coupling::TwoSpin((*cl)[0]->Flavour());
  ch.twos2 = Spin_Coupling::TwoSpin((*cl)[1]->Flavour());
}

std::vector<std::complex<double> > Cluster_To_Hadrons::State(const Channel & C) {
  if (int(C.aM.size())==C.twoJ+1) return C.aM;
  std::vector<std::complex<double> > a(size_t(C.twoJ+1),0.);
  int twoM = C.twoM;
  if (twoM>C.twoJ) twoM = C.twoJ;
  if (twoM<-C.twoJ) twoM = -C.twoJ;
  a[size_t((C.twoJ-twoM)/2)] = 1.;
  return a;
}

std::complex<double>
Cluster_To_Hadrons::Angular(const std::vector<std::complex<double> > & a,
                            const int & twoJ,const int & twolam,
                            const double & theta,const double & phi) {
  std::complex<double> f(0.);
  if (abs(twolam)>twoJ) return f;
  for (size_t i=0;i<a.size();i++) {
    if (a[i]==0.) continue;
    const int twoM = twoJ-2*int(i);
    const double ph = 0.5*twoM*phi;
    f += a[i]*std::complex<double>(cos(ph),sin(ph))*
         Spin_Coupling::WignerD(twoJ,twoM,twolam,theta);
  }
  return f;
}

/*!
  The helicity pair, drawn from the amplitude, and it factorises exactly.

  The joint density is W(theta,phi,lam1,lam2) ~ |H_{lam1lam2}|^2
  |f_lam(theta,phi)|^2, f_lam = sum_M a_M e^{iM phi} d^J_{M lam}(theta).  The
  terms of different M do not interfere once phi is integrated, and the
  integral of |d^J_{M lam}|^2 over cos(theta) is 2/(2J+1) independently of
  both M and lam, so the integral of |f_lam|^2 over the sphere is the same
  for every lam.  The (lam1,lam2) marginal is |H|^2 itself: draw the pair
  from it, then the direction from |f_lam|^2 at the lam that came out.  No
  rejection on the pair and no correction factor -- the two steps are not an
  approximation of a joint sampling, they are it.

*/
int Cluster_To_Hadrons::DrawHelicities(const Channel & C,int & lam1,int & lam2) {
  size_t hp = Weighted_Draw::Index(C.hw);
  if (hp>=C.hw.size()) hp = 0;
  lam1 = C.h1->twoJ-2*int(hp/size_t(C.n2));
  lam2 = C.h2->twoJ-2*int(hp%size_t(C.n2));
  m_lam1 = lam1; m_lam2 = lam2;
  return lam1-lam2;
}

bool Cluster_To_Hadrons::SelectChannel(Cluster * cl,Channel & C) const {
  const std::vector<Channel> ch = Channels(cl);
  if (ch.empty()) return false;
  std::vector<double> w;
  for (const Channel & c : ch) w.push_back(c.weight);
  const size_t i = Weighted_Draw::Index(w);
  C = ch[i<ch.size() ? i : ch.size()-1];
  return true;
}

/*!
  |f_lam|^2 <= (sum_M |a_M| |d^J_{M lam}|)^2 <= (sum_M |a_M|)^2, so the bound
  never clips.
*/
void Cluster_To_Hadrons::DrawAngles(const std::vector<std::complex<double> > & a,
                                    const int & twoJ,const int & twolam,
                                    double & ct,double & phi) const {
  double bound = 0.;
  for (const std::complex<double> & x : a) bound += std::abs(x);
  bound *= bound;
  ct = 0.; phi = 0.;
  if (!(bound>0.)) return;
  for (size_t t=0;t<1000000;t++) {
    ct  = 2.*ran->Get()-1.;
    phi = 2.*M_PI*ran->Get();
    if (ran->Get()*bound<=std::norm(Angular(a,twoJ,twolam,acos(ct),phi))) return;
  }
  msg_Error()<<METHOD<<": no direction accepted for 2J = "<<twoJ
             <<"; the last one is used.\n";
}

/*!
  The direction of hadron 1 in the cluster's triad: theta from e3, the
  quantisation axis, and phi from e1 towards e2 = phat*, the
  triplet-antitriplet axis oriented towards constituent [0], on which hadron
  1 is built.  Without a real triad the canonical axes stand in.
*/
Vec3D Cluster_To_Hadrons::DecayDirection(Cluster * cl,const double & ct,
                                         const double & phi,Vec3D & e1,
                                         Vec3D & e2,Vec3D & e3) const {
  const double st = sqrt(Max(1.-ct*ct,0.));
  Angular_Momentum & am = cl->AngularMomentum();
  e1 = Vec3D(1.,0.,0.); e2 = Vec3D(0.,1.,0.); e3 = Vec3D(0.,0.,1.);
  if (am.Valid()) { e1 = am.E1(); e2 = am.E2(); e3 = am.E3(); }
  return ct*e3+st*(cos(phi)*e1+sin(phi)*e2);
}

bool Cluster_To_Hadrons::operator()(Cluster * cl,Flavour & f1,Vec4D & p1,
                                    Flavour & f2,Vec4D & p2) {
  Channel C;
  if (!SelectChannel(cl,C)) return false;
  Decay(cl,C,f1,p1,f2,p2);
  return true;
}

void Cluster_To_Hadrons::Decay(Cluster * cl,const Channel & C,Flavour & f1,
                               Vec4D & p1,Flavour & f2,Vec4D & p2) {
  f1 = C.fl1; f2 = C.fl2;
  int lam1 = 0, lam2 = 0;
  const int twolam = DrawHelicities(C,lam1,lam2);
  double ct = 0., phi = 0.;
  DrawAngles(State(C),C.twoJ,twolam,ct,phi);
  Vec3D e1, e2, e3;
  Vec3D dir = DecayDirection(cl,ct,phi,e1,e2,e3);
  const double q = C.qstar;
  const Vec4D P = cl->Momentum();
  p1 = Vec4D(sqrt(sqr(C.h1->mass)+q*q),q*dir);
  Poincare(P).BoostBack(p1);
  p2 = P-p1;
  if (m_densities) Densities(C,ct,phi,dir,e1,e2,e3,p1,p2,P);
}

/*!
  The lightest hadron of the content, by asking the table that defines the
  transition (Single_Transitions::GetLightestTransition).
*/
bool Cluster_To_Hadrons::Lightest(Cluster * cl,Hadron_Candidate & hc) const {
  if (p_stransitions==NULL) return false;
  const Flavour lightest = p_stransitions->GetLightestTransition(
                     Flavour_Pair((*cl)[0]->Flavour(),(*cl)[1]->Flavour()));
  if (lightest.Kfcode()==kf_none) return false;
  hc.fl = lightest; hc.h = Entry_Of(lightest); hc.weight = 1.;
  return hc.h!=NULL;
}

/*!
  The distance is measured in the hadron's width, but never in less than
  resonance_width_min: a cluster's mass is not sharper than that, and the
  narrow states -- omega, eta, eta', phi -- would otherwise never be in
  reach.  The transition weights share a u ubar cluster at the rho and
  omega mass by their wave functions rather than by a few MeV.
*/
std::vector<Cluster_To_Hadrons::Hadron_Candidate>
Cluster_To_Hadrons::Hadrons(Cluster * cl,const bool & resonances) const {
  std::vector<Hadron_Candidate> out;
  if (p_stransitions==NULL || (resonances && m_resweight<=0.)) return out;
  //! a content without a single hadron, a diquark and an antidiquark, is
  //! not an error: it has no candidates, and only its pairs remain
  Single_Transition_List * lst =
    p_stransitions->Known(Flavour_Pair((*cl)[0]->Flavour(),(*cl)[1]->Flavour()));
  if (lst==NULL) return out;
  const double mpair = resonances ? PairThreshold(cl) : 0.;
  for (const auto & t : *lst) {
    const Hadron_Entry * e = Entry_Of(t.first);
    if (e==NULL || !SameJPC(cl,e,t.first) || e->mass<=mpair) continue;
    double d = 0.;
    const double bw = BreitWigner(cl,t.first,e->mass,d);
    if (resonances && d>m_reach) continue;
    Hadron_Candidate hc; hc.fl = t.first; hc.h = e;
    hc.weight = (resonances ? m_resweight : 1.)*t.second*bw;
    if (hc.weight>0.) out.push_back(hc);
  }
  return out;
}

double Cluster_To_Hadrons::BreitWigner(Cluster * cl,const Flavour & fl,
                                       const double & m,double & d) const {
  const bool ss = labs(long((*cl)[0]->Flavour().Kfcode()))==3 &&
                  labs(long((*cl)[1]->Flavour().Kfcode()))==3;
  const double w = Max(fl.Width(),ss ? m_widthminss : m_widthmin);
  d = std::fabs(sqrt(Max(cl->Momentum().Abs2(),0.))-m)/w;
  return 1./(M_PI*w*(1.+d*d));
}

/*!
  No pair, or no list for the content, gives 0: no hadron is excluded.
*/
double Cluster_To_Hadrons::PairThreshold(Cluster * cl) const {
  if (p_dtransitions==NULL) return 0.;
  Flavour_Pair fp;
  fp.first  = (*cl)[0]->Flavour();
  fp.second = (*cl)[1]->Flavour();
  double pair = 0.;
  try { pair = p_dtransitions->GetLightestMass(fp); } catch (...) { return 0.; }
  return Max(pair,0.);
}

bool Cluster_To_Hadrons::SameJPC(Cluster * cl,const Hadron_Entry * h,
                                 const Flavour & fl) {
  if (cl->TwoJ()!=h->twoJ || cl->P()!=Multiplet_Table::Parity(*h,fl)) return false;
  if (cl->C()!=0 && h->C!=0 && cl->C()!=h->C) return false;
  return Isospin::SingleAllowed(cl,*h,fl);
}

void Cluster_To_Hadrons::BuildIndex() {
  /*!
    Both charges.  The multiplet table holds one entry per hadron, not per
    hadron and antihadron, so a lookup on the flavour alone finds pi+ and
    misses pi-.  Entry_Of then returns NULL for the antiparticle and Channels
    drops every pair containing one -- silently, since a missing entry looks
    exactly like a hadron that does not exist.

    Mass and 2J are identical for the two charges, P differs only for a
    baryon and its antibaryon (Multiplet_Table::Parity takes the flavour),
    and C is 0 for any hadron that is not self-conjugate, so one entry
    serves both.  Everything keyed
    on the constituent pair comes from Single_Transitions.
  */
  const std::vector<Hadron_Entry> & E = p_table->Entries();
  for (size_t i=0;i<E.size();i++) {
    m_byflav[E[i].flav] = &E[i];
    if (!(E[i].flav.Bar()==E[i].flav)) m_byflav[E[i].flav.Bar()] = &E[i];
  }
  msg_Info()<<"SPINDLE Cluster_To_Hadrons: indexed "<<m_byflav.size()
            <<" hadron flavours.\n";
}

bool Cluster_To_Hadrons::SplitDiQuark(const Flavour & dq,Flavour & a,Flavour & b) {
  if (!dq.IsDiQuark()) return false;
  long kf = labs(long(dq.Kfcode()));
  int q1 = int((kf/1000)%10), q2 = int((kf/100)%10);
  if (!q1 || !q2) return false;
  // kf_code is a macro (#define kf_code long unsigned int), not a typedef, so
  // kf_code(q1) expands to long unsigned int(q1) -- not a valid functional cast.
  a = Flavour(static_cast<kf_code>(q1),dq.IsAnti());
  b = Flavour(static_cast<kf_code>(q2),dq.IsAnti());
  return true;
}

/*!
  The channels of a diquark-antidiquark cluster: its four quarks paired
  into two mesons both ways, each side a single transition.
*/
std::vector<Cluster_To_Hadrons::Channel>
Cluster_To_Hadrons::DiquarkChannels(Cluster * cl) const {
  const double Rcl = Radius(cl);           // this cluster own barrier radius
  std::vector<Channel> out;
  const double M = sqrt(Max(cl->Momentum().Abs2(),0.));
  Flavour a1,a2,b1,b2;
  if (!SplitDiQuark((*cl)[0]->Flavour(),a1,a2) ||
      !SplitDiQuark((*cl)[1]->Flavour(),b1,b2) || p_stransitions==NULL) return out;
  Flavour q1 = b1, q2 = b2, qb1 = a1, qb2 = a2;
  if (q1.IsAnti()) { std::swap(q1,qb1); std::swap(q2,qb2); }
  const Flavour_Pair sp[2][2] = {{Flavour_Pair(q1,qb1),Flavour_Pair(q2,qb2)},
                                 {Flavour_Pair(q1,qb2),Flavour_Pair(q2,qb1)}};
  for (int p=0;p<2;p++) {
    Single_Transition_List * l1 = p_stransitions->operator[](sp[p][0]);
    Single_Transition_List * l2 = p_stransitions->operator[](sp[p][1]);
    if (l1==NULL || l2==NULL) continue;
    for (const auto & d1 : *l1)
      for (const auto & d2 : *l2) {
        const Hadron_Entry * h1 = Entry_Of(d1.first), * h2 = Entry_Of(d2.first);
        if (h1==NULL || h2==NULL || h1->baryon || h2->baryon) continue;
        if (h1->mass+h2->mass>=M) continue;
        const double fw = p_stransitions->RawWeight(sp[p][0],d1.first)*
                          p_stransitions->RawWeight(sp[p][1],d2.first);
        if (fw<=0.) continue;
        MakeChannel(cl,M,Rcl,h1,d1.first,h2,d2.first,fw,out);
      }
  }
  return out;
}

bool Cluster_To_Hadrons::HadronPhoton(Cluster * cl,const Flavour & hf,
                                      Flavour & f1,Vec4D & p1,
                                      Flavour & f2,Vec4D & p2) const {
  if (hf.Kfcode()==kf_none || cl->Momentum().Abs2()<=sqr(hf.HadMass()) ||
      !Mass_Shifter::TwoBody(cl->Momentum(),hf.HadMass(),0.,p1,p2)) return false;
  f1 = hf;
  f2 = Flavour(kf_photon);
  return true;
}

bool Cluster_To_Hadrons::LightestPair(Cluster * cl,Flavour & f1,
                                      Flavour & f2) const {
  if (!(*cl)[0]->Flavour().IsDiQuark() || !(*cl)[1]->Flavour().IsDiQuark()) {
    Double_Transition_List * dtl =
      PairList(Flavour_Pair((*cl)[0]->Flavour(),(*cl)[1]->Flavour()));
    if (dtl==NULL) return false;
    double best = -1.;
    for (const auto & d : *dtl) {
      const double m = d.first.first.HadMass()+d.first.second.HadMass();
      if (best<0. || m<best) { best = m; f1 = d.first.first; f2 = d.first.second; }
    }
    return best>0.;
  }
  Flavour a1,a2,b1,b2;
  if (p_stransitions==NULL || !SplitDiQuark((*cl)[0]->Flavour(),a1,a2) ||
      !SplitDiQuark((*cl)[1]->Flavour(),b1,b2)) return false;
  Flavour q1 = b1, q2 = b2, qb1 = a1, qb2 = a2;
  if (q1.IsAnti()) { std::swap(q1,qb1); std::swap(q2,qb2); }
  const Flavour_Pair sp[2][2] = {{Flavour_Pair(q1,qb1),Flavour_Pair(q2,qb2)},
                                 {Flavour_Pair(q1,qb2),Flavour_Pair(q2,qb1)}};
  double best = -1.;
  for (int p=0;p<2;p++) {
    const Flavour h1 = p_stransitions->GetLightestTransition(sp[p][0]);
    const Flavour h2 = p_stransitions->GetLightestTransition(sp[p][1]);
    if (h1.Kfcode()==kf_none || h2.Kfcode()==kf_none) continue;
    const double m = h1.HadMass()+h2.HadMass();
    if (best<0. || m<best) { best = m; f1 = h1; f2 = h2; }
  }
  return best>0.;
}
