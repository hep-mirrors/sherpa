#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include <cstdint>
#include <map>
#include <string>
#include <cstdio>
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include <cmath>

using namespace SPINDLE;
using namespace ATOOLS;

/*!
  n! for the small arguments WignerD needs (parton spins only, so n <= 2).

  Valid up to 170, the last n! representable in a double, with a loud
  failure above; CG() works in log space and never comes near it.
*/
double Spin_Coupling::Fac(const int & n) {
  static std::vector<double> f;
  if (f.empty()) { f.push_back(1.); for (int i=1;i<171;i++) f.push_back(f[i-1]*i); }
  if (n<0) return 0.;
  if (n>=171) {
    msg_Error()<<METHOD<<": factorial argument "<<n<<" out of range.\n";
    return 0.;
  }
  return f[n];
}

//! log(n!), for the log-space CG below
double Spin_Coupling::LnFac(const int & n) {
  return (n<0) ? -1.e300 : std::lgamma(double(n)+1.);
}

/*!
  In log space, for the same reason CG() is.

  Fac() fails above 170, the last n! representable in a double, and the l a
  cluster can reach goes well past that, so the terms are built from
  logarithms as Prob(l) and the m-table are.

  Each term is formed as
    exp( 0.5*[lnFac(j+m') + lnFac(j-m') + lnFac(j+m) + lnFac(j-m)]
         - lnFac(a) - lnFac(b) - lnFac(c) - lnFac(d)
         + p*ln|cos| + q*ln|sin| )
  with the sign carried separately.  cos(beta/2) or sin(beta/2) exactly zero is
  handled before taking a log: the term is zero unless its exponent is too,
  where 0^0 = 1.
*/
double Spin_Coupling::WignerD(const int & j2,const int & mp2,const int & m2,
                              const double & beta) {
  if ((j2-mp2)%2 || (j2-m2)%2 || abs(mp2)>j2 || abs(m2)>j2) return 0.;
  double lnpre = 0.5*(LnFac((j2+mp2)/2)+LnFac((j2-mp2)/2)+
                      LnFac((j2+m2)/2)+LnFac((j2-m2)/2));
  double c = cos(beta/2.), s = sin(beta/2.), tot = 0.;
  double lnc = c!=0. ? log(fabs(c)) : 0., lns = s!=0. ? log(fabs(s)) : 0.;
  for (int k=0;k<=j2;k++) {
    int a = (j2+m2)/2-k, b = k, cc = (mp2-m2)/2+k, d = (j2-mp2)/2-k;
    if (a<0||b<0||cc<0||d<0) continue;
    int pc = (2*j2+m2-mp2)/2-2*k, ps = (mp2-m2)/2+2*k;
    if (pc<0 || ps<0) continue;
    if ((c==0. && pc>0) || (s==0. && ps>0)) continue;   // 0^p = 0 for p > 0
    double lnt = lnpre-LnFac(a)-LnFac(b)-LnFac(cc)-LnFac(d)
                 +double(pc)*lnc+double(ps)*lns;
    double sign = (((mp2-m2)/2+k)%2 ? -1. : 1.)
                  *((c<0. && pc%2) ? -1. : 1.)*((s<0. && ps%2) ? -1. : 1.);
    tot += sign*exp(lnt);
  }
  return tot;
}

/*!
  Racah's form, evaluated in log space with the largest term factored out.

  j1 here is 2*l, which reaches 2*l_max = 200: the prefactor alone spans
  hundreds of decades, and as a ratio of double-precision factorials it
  breaks at l = 19.  The
  alternating sum has at most min(2s1,2s2)+1 = 5 terms for any cluster --
  parton spins are 0, 1/2 or 1 -- so factoring out its maximum costs nothing
  and the cancellation is mild.  Validated against sum_J |CG|^2 = 1 to l = 300
  in test/am_test.
*/
bool Spin_Coupling::Tri(const int & a,const int & b,const int & c) {
  if ((a+b+c)%2) return false;
  return c>=abs(a-b) && c<=a+b;
}

double Spin_Coupling::LnDelta(const int & a,const int & b,const int & c) {
  return 0.5*(LnFac((a+b-c)/2)+LnFac((a-b+c)/2)+
              LnFac((-a+b+c)/2)-LnFac((a+b+c)/2+1));
}

/*!
  Arguments named for what they couple to -- { a b ab ; c abc bc } -- so the
  four triangles below read as the four couplings they are, rather than as
  index arithmetic to be checked against a book.
*/
double Spin_Coupling::SixJ(int twoa,int twob,int twoab,
                           int twoc,int twoabc,int twobc) {
  if (!Tri(twoa,twob,twoab)  || !Tri(twoa,twoabc,twobc) ||
      !Tri(twoc,twob,twobc)  || !Tri(twoc,twoabc,twoab)) return 0.;
  double pre = LnDelta(twoa,twob,twoab) +LnDelta(twoa,twoabc,twobc)+
               LnDelta(twoc,twob,twobc) +LnDelta(twoc,twoabc,twoab);
  int t1 = (twoa+twob+twoab)/2,   t2 = (twoa+twoabc+twobc)/2;
  int t3 = (twoc+twob+twobc)/2,   t4 = (twoc+twoabc+twoab)/2;
  int s1 = (twoa+twob+twoc+twoabc)/2, s2 = (twob+twoab+twoabc+twobc)/2;
  int s3 = (twoab+twoa+twobc+twoc)/2;
  int lo = Max(Max(t1,t2),Max(t3,t4));
  int hi = Min(Min(s1,s2),s3);
  double sum = 0.;
  for (int z=lo;z<=hi;z++) {
    double ln = pre+Spin_Coupling::LnFac(z+1)
                -Spin_Coupling::LnFac(z-t1)-Spin_Coupling::LnFac(z-t2)-Spin_Coupling::LnFac(z-t3)-Spin_Coupling::LnFac(z-t4)
                -Spin_Coupling::LnFac(s1-z)-Spin_Coupling::LnFac(s2-z)-Spin_Coupling::LnFac(s3-z);
    sum += ((z%2)?-1.:1.)*exp(ln);
  }
  return sum;
}

/*!
  { a b ab ; c d cd ; ac bd J }.  The six triangle checks are the three row
  couplings and the three column couplings, in that order -- (a,b,ab),
  (c,d,cd), (ac,bd,J) and (a,c,ac), (b,d,bd), (ab,cd,J) -- which is the whole
  statement of what a 9j is.
*/
double Spin_Coupling::NineJ(int twoa,int twob,int twoab,
                            int twoc,int twod,int twocd,
                            int twoac,int twobd,int twoJ) {
  if (!Tri(twoa,twob,twoab) || !Tri(twoc,twod,twocd) ||
      !Tri(twoac,twobd,twoJ)) return 0.;                       // rows
  if (!Tri(twoa,twoc,twoac) || !Tri(twob,twod,twobd) ||
      !Tri(twoab,twocd,twoJ)) return 0.;                       // columns
  int lo = Max(Max(abs(twoa-twoJ),abs(twoc-twobd)),abs(twob-twocd));
  int hi = Min(Min(twoa+twoJ,twoc+twobd),twob+twocd);
  double sum = 0.;
  for (int k=lo;k<=hi;k+=2) {
    sum += ((k%2)?-1.:1.)*double(k+1)
           *SixJ(twoa,twoc,twoac,twobd,twoJ,k)
           *SixJ(twob,twod,twobd,twoc,k,twocd)
           *SixJ(twoab,twocd,twoJ,k,twoa,twob);
  }
  return sum;
}

/*!
  LS -> jj.  In the 9j naming, a = s1, b = s2, c = l1, d = l2: the rows are the
  LS scheme (spins to S, orbits to Lint) and the columns are the jj scheme
  (ac = s1 x l1 = j1, bd = s2 x l2 = j2).  The prefactor is the product of the
  four multiplicities that are not on the outer corners.

  am_test checks the 6j symbols it is built from (special values and
  orthogonality).
*/
double Spin_Coupling::Recoupling(int twos1,int twos2,int twoS,
                                 int twol1,int twol2,int twoLint,
                                 int twoj1,int twoj2,int twoJ) {
  static std::map<std::string,double> s_cache;
  char key[128];
  snprintf(key,sizeof(key),"%d,%d,%d,%d,%d,%d,%d,%d,%d",
           twos1,twos2,twoS,twol1,twol2,twoLint,twoj1,twoj2,twoJ);
  std::map<std::string,double>::const_iterator it(s_cache.find(key));
  if (it!=s_cache.end()) return it->second;
  double w = sqrt(double((twoS+1)*(twoLint+1)*(twoj1+1)*(twoj2+1)))
             *NineJ(twos1,twos2,twoS,
                    twol1,twol2,twoLint,
                    twoj1,twoj2,twoJ);
  s_cache[key] = w;
  return w;
}

double Spin_Coupling::CG(const int & j1,const int & m1,const int & j2,
                         const int & m2,const int & J,const int & M) {
  if (m1+m2!=M) return 0.;
  if (J<abs(j1-j2) || J>j1+j2) return 0.;
  if ((j1+j2+J)%2) return 0.;
  if (abs(m1)>j1 || abs(m2)>j2 || abs(M)>J) return 0.;
  const double lpre = 0.5*(log(J+1.)
                          +LnFac((j1+j2-J)/2)+LnFac((j1-j2+J)/2)+LnFac((-j1+j2+J)/2)
                          -LnFac((j1+j2+J)/2+1)
                          +LnFac((j1+m1)/2)+LnFac((j1-m1)/2)
                          +LnFac((j2+m2)/2)+LnFac((j2-m2)/2)
                          +LnFac((J+M)/2)  +LnFac((J-M)/2));
  double lmax = -1.e300;
  const double tot = CGSeries(j1,m1,j2,m2,J,lmax);
  if (lmax<=-1.e300) return 0.;
  if (lpre+lmax>700.) {
    msg_Error()<<METHOD<<": overflow, j1="<<j1<<" j2="<<j2<<" J="<<J<<".\n";
    return 0.;
  }
  return tot*exp(lpre+lmax);
}

//! Racah's alternating sum, in logs scaled by its largest term lmax
/*!
  The Jacob-Wick sum of the two-body decays evaluates two CG per (L',S') per
  helicity pair per channel, and CG runs a log-space sum with lgamma in it; a
  high-J cluster has of order a hundred (L',S') entries and tens of channels.
  CG is a pure function of six integers, so the cache is exact.  It is
  bounded: 2l reaches 200, and a key admitting arguments that large would let
  the table grow without limit; the decays' own 2L' never exceeds a few, so
  what falls outside the window is rare and goes uncached.
*/
double Spin_Coupling::CGCached(const int & j1,const int & m1,const int & j2,
                               const int & m2,const int & J,const int & M) {
  const int W = 96;
  if (abs(j1)>W||abs(m1)>W||abs(j2)>W||abs(m2)>W||abs(J)>W||abs(M)>W)
    return CG(j1,m1,j2,m2,J,M);
  static std::map<uint64_t,double> cache;
  uint64_t k = 0;
  const int v[6] = {j1,m1,j2,m2,J,M};
  for (int i=0;i<6;i++) k = (k<<9) | uint64_t(v[i]+256);
  const std::map<uint64_t,double>::const_iterator it = cache.find(k);
  if (it!=cache.end()) return it->second;
  const double c = CG(j1,m1,j2,m2,J,M);
  cache[k] = c;
  return c;
}

double Spin_Coupling::CGSeries(const int & j1,const int & m1,const int & j2,
                               const int & m2,const int & J,double & lmax) {
  double lterm[64]; int sign[64], n(0);
  for (int k=0;k<=(j1+j2-J)/2 && n<64;k++) {
    const int b = (j1+j2-J)/2-k, c = (j1-m1)/2-k, d = (j2+m2)/2-k;
    const int e = (J-j2+m1)/2+k, f = (J-j1-m2)/2+k;
    if (b<0||c<0||d<0||e<0||f<0) continue;
    lterm[n] = -(LnFac(k)+LnFac(b)+LnFac(c)+LnFac(d)+LnFac(e)+LnFac(f));
    sign[n]  = (k%2 ? -1 : 1);
    if (lterm[n]>lmax) lmax = lterm[n];
    n++;
  }
  double tot = 0.;
  for (int i=0;i<n;i++) tot += sign[i]*exp(lterm[i]-lmax);
  return tot;
}

/*!
  2*spin from the particle type, since Flavour::IntSpin() does not give 1 for
  a quark in Sherpa; with 2*lambda = 0 for a quark, WignerD(1,ms,0,pi/2)
  would vanish (it needs j - m even) and no cluster would be coupled.
  Diquark kf codes end in 2J+1, so 2101 = ud_0 is scalar and 2103 = ud_1
  vector.
*/
int Spin_Coupling::TwoSpin(const Flavour & fl) {
  if (fl.IsGluon())   return 2;
  if (fl.IsQuark())   return 1;
  if (fl.IsDiQuark()) return (fl.Kfcode()%10==3) ? 2 : 0;
  int s = fl.IntSpin();
  return (s>=0 && s<=4) ? s : 0;
}

/*!
  One parton's spin written on e3, as amplitudes c[i] for 2m = s2 - 2i.

  Polarised: projection lam2/2 on the axis n(theta,phi) of the triad,
      c(m) = exp(-i m phi) d^s_{m lam}(theta),
  the rotation R(phi,theta,0) that takes e3 onto n.  A helicity state of a
  massless parton along +-e2 is theta = pi/2, phi = +-pi/2, Eq. (5.2).
  Unpolarised: the density matrix is 1/(2s+1) in every basis, so the spin is
  drawn as one basis state along e3 with equal probability.  Averaged over the
  draw that is exactly the mixed state, and it is exact for every population
  Couple produces, which are all diagonal in m.
*/
void Spin_Coupling::SpinOnE3(const int & s2,const int & lam2,
                             const double & theta,const double & phi,
                             const bool & polarised,
                             std::vector<std::complex<double> > & c) {
  c.assign(s2+1,std::complex<double>(0.,0.));
  if (!polarised) {
    c[std::min(int(ran->Get()*(s2+1)),s2)] = 1.;
    return;
  }
  for (int i=0;i<=s2;i++) {
    int ms = s2-2*i;
    // exp(-i m phi) with m = ms/2
    double ph = -ms*phi/2.;
    c[i] = std::complex<double>(cos(ph),sin(ph))*WignerD(s2,ms,lam2,theta);
  }
}

int Spin_Coupling::Transverse(const Flavour & f,const int & sign) {
  int s2 = TwoSpin(f);
  if (s2==0) return 0;
  return (sign<0 ? -1 : 1)*(s2%2 ? 1 : 2);
}

//! a helicity the parton cannot carry would zero every amplitude
bool Spin_Coupling::Carries(const int & s2,const int & lam2) {
  return abs(lam2)<=s2 && (s2-abs(lam2))%2==0;
}

bool Spin_Coupling::Couple(const int & l,const int & m,
                           const Flavour & f1,const int & lam1,
                           const Flavour & f2,const int & lam2,
                           int & S2,int & MS2,int & J2,
                           bool pol1,bool pol2) {
  return Couple(l,m,f1,lam1,M_PI/2.,M_PI/2.,f2,lam2,M_PI/2.,-M_PI/2.,
                S2,MS2,J2,pol1,pol2);
}


/*!
  The constituents' spins, each in its own state on e3, coupled to (S, MS)
  with probability |sum CG c1 c2|^2, then L and S coupled to J at MJ = m + MS
  with probability |<L m; S MS | J MJ>|^2.  A helicity a parton cannot carry
  makes it unpolarised.
*/
bool Spin_Coupling::Couple(const int & l,const int & m,
                           const Flavour & f1,const int & lam1,
                           const double & th1,const double & ph1,
                           const Flavour & f2,const int & lam2,
                           const double & th2,const double & ph2,
                           int & S2,int & MS2,int & J2,
                           bool pol1,bool pol2) {
  const int s1 = TwoSpin(f1), s2 = TwoSpin(f2);
  if ((pol1 && !Carries(s1,lam1)) || (pol2 && !Carries(s2,lam2))) {
    msg_Error()<<METHOD<<": helicity incompatible with spin -- "<<f1<<" 2s="<<s1
               <<" 2lam="<<lam1<<" , "<<f2<<" 2s="<<s2<<" 2lam="<<lam2
               <<"; that parton is treated as unpolarised.\n";
    if (!Carries(s1,lam1)) pol1 = false;
    if (!Carries(s2,lam2)) pol2 = false;
  }
  std::vector<std::complex<double> > c1, c2;
  SpinOnE3(s1,lam1,th1,ph1,pol1,c1);
  SpinOnE3(s2,lam2,th2,ph2,pol2,c2);
  return CoupleS(s1,c1,s2,c2,S2,MS2) && CoupleJ(l,m,S2,MS2,J2);
}

bool Spin_Coupling::CoupleS(const int & s1,const std::vector<std::complex<double> > & c1,
                            const int & s2,const std::vector<std::complex<double> > & c2,
                            int & S2,int & MS2) {
  std::vector<double> w; std::vector<std::pair<int,int> > lab;
  double tot = 0.;
  for (int S=abs(s1-s2);S<=s1+s2;S+=2)
    for (int MS=-S;MS<=S;MS+=2) {
      std::complex<double> A(0.,0.);
      for (int i=0;i<=s1;i++) {
        const int ms1 = s1-2*i, ms2 = MS-ms1;
        if (abs(ms2)>s2 || (s2-ms2)%2) continue;
        A += c1[i]*c2[(s2-ms2)/2]*CG(s1,ms1,s2,ms2,S,MS);
      }
      const double p = std::norm(A);
      if (p<=0.) continue;
      w.push_back(p); lab.push_back(std::make_pair(S,MS)); tot += p;
    }
  if (tot<=0.) return false;
  const size_t pick = Weighted_Draw::Index(w);
  S2 = lab[pick].first; MS2 = lab[pick].second;
  return true;
}

bool Spin_Coupling::CoupleJ(const int & l,const int & m,const int & S2,
                            const int & MS2,int & J2) {
  const int L2 = 2*l, M2 = 2*m;
  std::vector<double> w; std::vector<int> lab;
  double tot = 0.;
  for (int J=abs(L2-S2);J<=L2+S2;J+=2) {
    const double p = sqr(CG(L2,M2,S2,MS2,J,M2+MS2));
    if (p<=0.) continue;
    w.push_back(p); lab.push_back(J); tot += p;
  }
  if (tot<=0.) return false;
  J2 = lab[Weighted_Draw::Index(w)];
  return true;
}

void Spin_Coupling::QuantumNumbers(const Flavour & f1,const Flavour & f2,
                                   const int & l,const int & S2,int & P,int & C) {
  bool baryonic = f1.IsDiQuark() || f2.IsDiQuark();
  // q qbar: the two intrinsic parities are opposite -> P = (-1)^(l+1)
  // q [qq]: they are the same                       -> P = (-1)^l
  // qbar [qq]bar: both negative, so the antibaryon's -(-1)^l
  P = baryonic ? ((l%2)?-1:1) : (((l+1)%2)?-1:1);
  const bool antibaryonic = (f1.IsDiQuark() && f1.IsAnti() && f2.IsQuark()) ||
                            (f2.IsDiQuark() && f2.IsAnti() && f1.IsQuark());
  if (antibaryonic) P = -P;
  C = 0;                                    // undefined unless self-conjugate
  if (!baryonic && f1.Kfcode()==f2.Kfcode())
    C = (((l+S2/2)%2)?-1:1);                // Sec. 5.5
}
