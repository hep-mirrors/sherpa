#include "SPINDLE++/Tools/Angular_Momentum.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Message.H"
#include <cmath>
#include <algorithm>

using namespace SPINDLE;
using namespace ATOOLS;

std::vector<std::vector<double> > Angular_Momentum::s_logmtable;
size_t Angular_Momentum::s_lmax   = 0;
bool   Angular_Momentum::s_init   = false;
const double Angular_Momentum::s_logzero  = -1.e300;
const double Angular_Momentum::s_logscale = std::log(1.e250);

/*!
  The double factorial from factorials: (2k-1)!! = (2k)!/(2^k k!) and
  (2k)!! = 2^k k!.
*/
double Angular_Momentum::LnDFac(const int & n) {
  if (n<=0) return 0.;
  if (n%2) {
    const int k = (n+1)/2;
    return Spin_Coupling::LnFac(2*k)-double(k)*M_LN2-Spin_Coupling::LnFac(k);
  }
  const int k = n/2;
  return double(k)*M_LN2+Spin_Coupling::LnFac(k);
}

/*!
  log of itilde_l(y) = i_l(y)/y^l, the entire function used in Eq. (4.9).

  The series is run to convergence: the ratio of successive terms is
  y^2/(2k(2l+2k+1)), so it does not start falling until k ~ y/2, and any
  fixed number of terms is too few once y is large.  The partial sum, which
  grows like e^y, is rescaled so it cannot overflow; the discarded powers
  are carried in the exponent.
*/
double Angular_Momentum::LogItilde(const size_t & l,const double & y) {
  double s = 1., t = 1., lsc = 0.;
  const size_t kmax = size_t(y)+200000;
  size_t k = 1;
  for (;k<=kmax;k++) {
    t *= (y*y)/(2.*double(k)*(2.*double(l)+2.*double(k)+1.));
    s += t;
    if (s>1.e250) { s*=1.e-250; t*=1.e-250; lsc += s_logscale; }
    if (t<1.e-18*s && 2.*double(k)>y) break;
  }
  if (k>kmax)
    msg_Error()<<"Angular_Momentum::LogItilde: series not converged at l="
               <<l<<", y="<<y<<".\n";
  return std::log(s)+lsc-LnDFac(2*int(l)+1);
}

/*!
  log itilde_l(y) for large y from the exact finite form

    i_l(y) = [e^y sum_{k=0}^{l} (-1)^k (l+k)!/(k!(l-k)!(2y)^k)
              - (-1)^l e^-y (the same sum without the sign)] / (2y),

  the e^-y part dropped.  For y >= (lmax+1)^2 the alternating sum converges
  without cancellation, and the cost is O(lmax^2) whatever y is.
*/
void Angular_Momentum::LogItildeLarge(const size_t & lmax,const double & y,
                                      std::vector<double> & out) {
  const double ly = std::log(y), l2y = std::log(2.*y);
  for (size_t l=0;l<=lmax;l++) {
    double sum = 0.;
    for (size_t k=0;k<=l;k++)
      sum += ((k%2) ? -1. : 1.)*
             std::exp(Spin_Coupling::LnFac(int(l+k))-Spin_Coupling::LnFac(int(k))-
                      Spin_Coupling::LnFac(int(l-k))-double(k)*l2y);
    out[l] = y-l2y+std::log(sum)-double(l)*ly;
  }
}

/*!
  log itilde_l(y) for every l = 0..lmax at once.  For y < 1 the series
  above, which converges in a few terms there.  Otherwise from the
  modified spherical Bessel recurrence i_{l-1} - i_{l+1} = (2l+1)/y i_l, run
  downwards as a ratio, which is the stable direction:

      r_{l-1} = 1 / ((2l+1)/y + r_l),   r_l = i_{l+1}/i_l,

  started from r = 0 at L = lmax + y + 30, far enough above both lmax and
  y that the starting value has died out, and normalised by
  i_0 = sinh(y)/y:

      log itilde_l = log i_0 + sum_{k<l} log r_k - l log y.

  O(lmax + y) for all l, where the series is O(y) for each one.
*/
void Angular_Momentum::LogItildeAll(const size_t & lmax,const double & y,
                                    std::vector<double> & out) {
  out.assign(lmax+1,0.);
  if (y<1.) {
    for (size_t l=0;l<=lmax;l++) out[l] = LogItilde(l,y);
    return;
  }
  if (y>=std::max(1000.,double((lmax+1)*(lmax+1)))) {
    LogItildeLarge(lmax,y,out);
    return;
  }
  const size_t L = lmax+size_t(y)+30;
  std::vector<double> r(lmax+1,0.);
  double rl = 0.;
  for (size_t l=L;l>=1;l--) {
    rl = 1./((2.*double(l)+1.)/y+rl);              // r_{l-1}
    if (l-1<=lmax) r[l-1] = rl;
  }
  double li = y-std::log(2.*y)+std::log1p(-std::exp(-2.*y));
  const double ly = std::log(y);
  for (size_t l=0;l<=lmax;l++) {
    out[l] = li-double(l)*ly;
    li += std::log(r[l]);
  }
}


/*!
  [(l-|m|)!/(l+|m|)!] [P_l^{|m|}(0)]^2 in closed form, as a log.

  |P_l^m(0)| = (l+m-1)!!/(l-m)!! for l+m even, which is O(1)-ish in the log
  and needs no recurrence: O(1) per entry, and no intermediate that
  overflows when squared.
*/
double Angular_Momentum::LogMFactor(const size_t & l,const size_t & am) {
  if (am>l || (l+am)%2) return s_logzero;
  return Spin_Coupling::LnFac(int(l-am))-Spin_Coupling::LnFac(int(l+am))+
         2.*(LnDFac(int(l)+int(am)-1)-LnDFac(int(l)-int(am)));
}

void Angular_Momentum::Init() {
  if (s_init) return;
  /*!
    l_max: the largest orbital angular momentum the module will ever assign.
    100 is deliberately generous, and is not the physical scale at which
    the description stops making sense.  It is the ceiling that keeps the
    m-table, the CG evaluation and the decay density matrix inside the
    regime am_test validates; raise it only with am_test re-run.
  */
  s_lmax = size_t(hadpars->Option("l_max"));
  if (s_lmax<2) s_lmax = 2;
  s_logmtable.assign(s_lmax+1,std::vector<double>());
  for (size_t l=0;l<=s_lmax;l++) {
    s_logmtable[l].assign(l/2+1,s_logzero);        // entry i  <->  |m| = l-2i
    for (size_t i=0;i<=l/2;i++)
      s_logmtable[l][i] = LogMFactor(l,l-2*i);
  }
  s_init = true;
  msg_Debugging()<<"Angular_Momentum: l_max = "<<s_lmax<<", m-table = "
                 <<(double((s_lmax+2)*(s_lmax+2)/4)*8./1024.)<<" kB.\n";
}

double Angular_Momentum::MFactor(const size_t & l,const int & m) {
  size_t am = size_t(std::abs(m));
  if (!s_init || l>s_lmax || am>l || (l+am)%2) return 0.;
  return std::exp(s_logmtable[l][(l-am)/2]);
}

Angular_Momentum::Angular_Momentum() :
  m_b(0.), m_bpar(0.), m_p(0.), m_sigma(0.), m_v(0.), m_w(0.), m_eta(0.),
  m_lbar(0.),
  m_geometry(false), m_valid(false), m_lmax(0), m_truncated(false),
  m_beyond(false) {}

/*!
  log Prob(l) adds -v to terms of the same size; at v = 1e12 their sum keeps
  about four digits after the decimal point, beyond 1e15 none.
*/
const double Angular_Momentum::s_vmax = 1.e12;

/*!
  The relative motion in the pair's rest frame: p*, and the impact parameter
  b with its pure-gauge part along p* stripped.  The classical shift dcm of a
  mixed packet is added after the strip and its part along p* kept as b_par,
  which is not pure gauge for a packet with a momentum spread.
*/
bool Angular_Momentum::SetGeometry(const Vec4D & x1,const Vec4D & p1,
                                   const Vec4D & x2,const Vec4D & p2,
                                   const Vec3D & dcm) {
  m_geometry = m_valid = m_truncated = false;
  m_bpar = 0.;
  m_Pl.clear();
  m_P = p1+p2;
  if (m_P.Abs2()<=0.) return false;
  Poincare cms(m_P);
  Vec4D dx = x1-x2, q = p1;
  cms.Boost(dx); cms.Boost(q);
  m_p = Vec3D(q).Abs();
  if (m_p<1.e-12) return false;
  m_e2 = Vec3D(q)/m_p;
  Vec3D bv = Vec3D(dx)-(Vec3D(dx)*m_e2)*m_e2;
  if (dcm.Abs()>0.) {
    bv    += dcm;
    m_bpar = bv*m_e2;
    bv    -= m_bpar*m_e2;
  }
  SetTriad(bv);
  m_geometry = true;
  return true;
}

/*!
  e1 along b, e2 along p*, e3 = Lhat.  b = 0 is a regular point: the packet
  is then symmetric about p*, every e1 perpendicular to e2 is equivalent, and
  Prob(l) is the continuous limit.
*/
void Angular_Momentum::SetTriad(Vec3D bv) {
  m_b = bv.Abs();
  if (m_b<1.e-12) {
    m_b = 0.;
    const Vec3D t = std::abs(m_e2[1])<0.9 ? Vec3D(0.,1.,0.) : Vec3D(0.,0.,1.);
    bv = t-(t*m_e2)*m_e2;
  }
  m_e1 = bv/bv.Abs();
  m_e3 = cross(m_e1,m_e2);
  m_lbar = m_b*m_p;
}


bool Angular_Momentum::SetWidth(const double & sigma) {
  m_valid = false;
  if (!m_geometry || sigma<=0.) return false;
  m_sigma = sigma;
  double A = (m_b*m_b+m_bpar*m_bpar)/(4.*sigma*sigma), B = m_p*m_p*sigma*sigma;
  double Ap = m_b/(2.*sigma*sigma);
  m_v = A+B;
  if (m_bpar==0.) {
    m_w = A-B;
    m_eta = (std::abs(Ap-m_p)<1.e-14*std::max(Ap,m_p)) ?
             1.e30 : std::log((Ap+m_p)/std::abs(Ap-m_p));
  }
  else {
    /*!
      b with a part along p*: kappa = b/2sigma^2 + i p* has kappa.kappa
      complex, and Prob(l) depends on it only through |w| = sigma^2
      |kappa.kappa| -- the radial integral is Weber's, with the exponential
      combining into exp(-v) as before.  m keeps its exp(m eta) form, with
      exp(2 eta) = |kappa_-|^2/|kappa_+|^2 for kappa_+- = kappa_1 +- i kappa_2.
    */
    double c = m_bpar/(2.*sigma*sigma), bp = m_bpar*m_p;
    m_w   = std::sqrt((A-B)*(A-B)+bp*bp);
    m_eta = 0.5*std::log(((Ap+m_p)*(Ap+m_p)+c*c)/((Ap-m_p)*(Ap-m_p)+c*c));
  }
  ComputeWaves();
  m_valid = true;
  return true;
}

bool Angular_Momentum::SetSWave() {
  m_valid = false;
  if (!m_geometry) return false;
  m_sigma = 0.; m_v = m_w = m_eta = 0.;
  m_Pl.assign(1,1.); m_truncated = false; m_beyond = false;
  m_valid = true;
  return true;
}

bool Angular_Momentum::Init(const Vec4D & x1,const Vec4D & p1,
                            const Vec4D & x2,const Vec4D & p2,
                            const double & sigma) {
  return SetGeometry(x1,p1,x2,p2) && SetWidth(sigma);
}

/*!
  Prob(l) = (2l+1) exp(-v) Ptilde_l itilde_l,
  accumulated as
  log Prob(l) = log(2l+1) - v + log Ptilde_l + log itilde_l .

  Each of the last three terms reaches several hundred in magnitude while the
  sum stays <= 0, so the log is the only representation in which the
  expression is computable at all beyond lbar ~ 30.  Ptilde is carried with a
  running rescaling: its recurrence is stable (forward recursion follows the
  dominant root v+lbar) but the dominant root is exactly what overflows.

  Sum_l Prob(l) = 1 identically, so any shortfall is pure truncation.  Two
  different stopping conditions therefore have to be distinguished:

  - shortfall < eps at some l < l_max   -> converged, nothing lost
  - l reached l_max with shortfall > eps -> the distribution has real support
                                            above the cap.  Counted, reported,
                                            and the head renormalised.
*/
void Angular_Momentum::ComputeWaves(const double & eps) {
  m_Pl.clear(); m_truncated = false; m_beyond = false;
  if (!s_init) Init();
  //! a non-finite geometry has no wave decomposition: l = 0, flagged
  if (!std::isfinite(m_v) || !std::isfinite(m_w) || !std::isfinite(m_lbar)) {
    m_Pl.assign(1,1.); m_lmax = 0; m_truncated = true;
    return;
  }
  //! nor has one beyond the precision of the logs: l = 0, flagged
  if (m_v>s_vmax) {
    m_Pl.assign(1,1.); m_lmax = 0; m_beyond = true;
    return;
  }
  //! <l(l+1)> = lbar^2 + 2v sets the width; three of it plus a margin covers it
  const size_t lcap = size_t(std::min(3.*std::sqrt(m_lbar*m_lbar+2.*m_v)+20.,
                                       double(s_lmax)));
  const double sum = AccumulateWaves(lcap,eps);
  m_lmax = m_Pl.size()-1;
  m_truncated = (m_lmax>=lcap && 1.-sum>eps);
  if (sum>0.) { for (double & p : m_Pl) p /= sum; }
  else { m_Pl.assign(1,1.); m_lmax = 0; }
}

/*!
  Prob(l) for l up to lcap, or until the shortfall from the exact norm drops
  below eps; Ptilde follows its forward recursion with a running rescaling,
  whose dominant root is what overflows.  Returns the sum.
*/
double Angular_Momentum::AccumulateWaves(const size_t & lcap,const double & eps) {
  double Ptm1 = 0., Pt = 1., lsc = 0., sum = 0.;
  std::vector<double> lit;
  LogItildeAll(lcap,std::abs(m_w),lit);
  for (size_t l=0;l<=lcap;l++) {
    const double lp = std::log(2.*double(l)+1.)-m_v+std::log(Pt)+lsc+lit[l];
    double p = lp>0. ? 1. : std::exp(lp);
    if (!(p>=0.)) p = 0.;
    m_Pl.push_back(p);
    sum += p;
    const double Ptp1 = ((2.*double(l)+1.)*m_v*Pt-double(l)*m_w*m_w*Ptm1)/double(l+1);
    Ptm1 = Pt; Pt = Ptp1;
    if (Pt>1.e250) { Pt *= 1.e-250; Ptm1 *= 1.e-250; lsc += s_logscale; }
    if (l>2 && 1.-sum<eps) break;
  }
  return sum;
}


size_t Angular_Momentum::SampleL() const {
  const size_t l = Weighted_Draw::Index(m_Pl);
  return l<m_Pl.size() ? l : m_Pl.size()-1;
}

size_t Angular_Momentum::SampleL(const size_t & lcap) const {
  if (lcap+1>=m_Pl.size()) return SampleL();
  const size_t l = Weighted_Draw::Index(m_Pl.data(),lcap+1);
  return l>lcap ? lcap : l;
}

int Angular_Momentum::SampleM(const size_t & l) const {
  const std::vector<double> w = MWeights(l);
  const size_t i = Weighted_Draw::Index(w);
  return i<w.size() ? -int(l)+2*int(i) : 0;
}

/*!
  Prob(m|l) ~ [(l-m)!/(l+m)!][P_l^m(0)]^2 e^{m eta}, from the logs with the
  maximum subtracted, so the aligned entries |m| ~ l survive.
*/
std::vector<double> Angular_Momentum::MWeights(const size_t & l) const {
  if (l==0) return std::vector<double>(1,1.);
  std::vector<double> w(l+1,0.);
  if (l>s_lmax) return w;
  if (m_eta>1.e29) { w[l] = 1.; return w; }      // fully aligned, sigma = sigma_opt
  //! stepping by 2 from -l enforces the l+m even selection rule
  double lmaxw = -1.e300;
  for (int m=-int(l);m<=int(l);m+=2)
    lmaxw = std::max(lmaxw,s_logmtable[l][(l-size_t(std::abs(m)))/2]+double(m)*m_eta);
  if (lmaxw<-1.e299) { w[l/2] = 1.; return w; }
  double tot = 0.;
  for (size_t i=0;i<=l;i++) {
    const int m = -int(l)+2*int(i);
    w[i] = std::exp(s_logmtable[l][(l-size_t(std::abs(m)))/2]+double(m)*m_eta-lmaxw);
    tot += w[i];
  }
  for (double & x : w) x /= tot;
  return w;
}
