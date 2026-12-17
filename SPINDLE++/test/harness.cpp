// Standalone validation of the Angular_Momentum maths (no Sherpa needed).
//
// It links the real Angular_Momentum.C and Spin_Coupling.C, so what it checks
// is the production code, and it probes lbar well beyond the few units where
// the overflows of a naive evaluation stay dormant.
#include "SPINDLE++/Tools/Angular_Momentum.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <vector>

using namespace SPINDLE;
using namespace ATOOLS;

namespace ATOOLS  { Random * ran = new Random(20260828); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }

static int g_fail(0);
static void check(bool ok,const char * what) {
  if (!ok) { printf("   *** FAIL: %s\n",what); g_fail++; }
}

/*!
  Build an Angular_Momentum with a prescribed (b, p*, sigma) by handing it two
  back-to-back massless partons displaced transversely.  Working through the
  public Init() rather than poking at internals means the triad construction,
  the gauge projection of b and the (v,w) reduction are all under test too.
*/
static bool Setup(Angular_Momentum & am,double b,double p,double sigma) {
  Vec4D p1(p,0.,0.,p), p2(p,0.,0.,-p);
  Vec4D x1(0.,b,0.,0.), x2(0.,0.,0.,0.);
  return am.Init(x1,p1,x2,p2,sigma);
}

int main() {
  Angular_Momentum::Init();
  const size_t LMAX(Angular_Momentum::LMax());
  printf("Angular_Momentum: l_max = %zu\n",LMAX);

  // ---------------------------------------------------------------- (1)
  // The m-factor [(l-m)!/(l+m)!][P_l^m(0)]^2 against exact rationals.
  // P_1^1(0) = -1, P_2^0(0) = -1/2, P_2^2(0) = 3, P_3^1(0) = -3/2, P_4^4(0)=105
  printf("\n(1) m-factor against exact values\n");
  struct MC { size_t l; int m; double val; } mc[] = {
    {0,0,1.},                                   // 1
    {1,1,1./2.},                                // (0!/2!)*1
    {2,0,1./4.},                                // (1/2)^2
    {2,2,9./24.},                               // (0!/4!)*9 = 3/8
    {3,1,(1./12.)*(9./4.)},                     // (2!/4!)*(3/2)^2
    {3,3,225./720.},                            // (0!/6!)*15^2
    {4,4,105.*105./40320.}                      // (0!/8!)*105^2
  };
  for (size_t i=0;i<sizeof(mc)/sizeof(MC);i++) {
    double got(Angular_Momentum::MFactor(mc[i].l,mc[i].m));
    printf("   l=%zu m=%+d  %-12.8g  exact %-12.8g\n",mc[i].l,mc[i].m,got,mc[i].val);
    check(std::fabs(got-mc[i].val)<1.e-10*std::fabs(mc[i].val),"m-factor value");
  }
  // parity selection rule, and the m -> -m symmetry
  for (size_t l=0;l<=LMAX;l++) for (int m=-int(l);m<=int(l);m++) {
    double f(Angular_Momentum::MFactor(l,m));
    if ((l+size_t(std::abs(m)))%2) check(f==0.,"l+m odd must vanish");
    else { check(f>0. && std::isfinite(f),"l+m even must be finite and positive");
           check(f==Angular_Momentum::MFactor(l,-m),"m -> -m symmetry"); }
  }
  /*!
    The case that matters: a direct evaluation returns exactly 0 for the
    stretched entry from l ~ 88 upward, and NaN from l ~ 190, because
    (2m-1)!!^2 overflows while (l-m)!/(l+m)! underflows.  The stretched
    entry has the closed form (2l-1)!!/(2l)!! ~ 1/sqrt(pi l), so it is O(0.05)
    at l = 100, not 0.
  */
  printf("   stretched entries (must be ~1/sqrt(pi l), were 0 or NaN above l~88)\n");
  for (size_t l=80;l<=LMAX;l+=10) {
    double f(Angular_Momentum::MFactor(l,int(l))), ex(1./std::sqrt(M_PI*double(l)));
    printf("     l=%3zu  %-12.8g   1/sqrt(pi l) = %-12.8g\n",l,f,ex);
    check(std::fabs(f/ex-1.)<0.01,"stretched m-factor magnitude");
  }

  // ---------------------------------------------------------------- (2)
  // Prob(l): exact normalisation, and the exact first moment of L^2.
  // Sum_l Prob(l) = 1 and <l(l+1)> = lbar^2 + 2v both hold identically.
  printf("\n(2) Prob(l): normalisation and <l(l+1)> = lbar^2 + 2v\n");
  printf("   %-8s %-8s %-8s %-12s %-12s %-12s %s\n",
         "b[1/GeV]","p[GeV]","lbar","sum P(l)","<l(l+1)>","lbar^2+2v","");
  double bs[] = {0.3,1.,3.,10.,20.,30.,50.,80.};
  for (size_t i=0;i<sizeof(bs)/sizeof(double);i++) {
    Angular_Momentum am;
    double b(bs[i]), p(1.);
    if (!Setup(am,b,p,1./p)) { printf("   Init failed for b=%g\n",b); g_fail++; continue; }
    const std::vector<double> & P(am.Waves());
    double sum(0.), l2(0.);
    for (size_t l=0;l<P.size();l++) { sum += P[l]; l2 += P[l]*double(l)*double(l+1); }
    printf("   %-8g %-8g %-8.3g %-12.9f %-12.6g %-12.6g %s\n",
           b,p,am.LBar(),sum,l2,am.L2Exp(),am.Truncated()?"[truncated at l_max]":"");
    check(std::fabs(sum-1.)<1.e-9,"Prob(l) normalisation");
    // the moment identity only holds on an UNtruncated distribution
    if (!am.Truncated())
      check(std::fabs(l2/am.L2Exp()-1.)<2.e-3,"<l(l+1)> = lbar^2 + 2v");
  }
  /*!
    A direct evaluation gives sum = 0 for lbar >= 55 (exp(-v) underflows) and
    NaN for lbar >= 150 (the Ptilde recurrence overflows); both regimes are
    covered above.  b = 80/GeV is lbar = 80, squarely inside the first.
  */

  // ---------------------------------------------------------------- (3)
  // <m> = lbar exactly, Eq. (4.13) -- an independent check on the m-table
  // and on eta.  Only meaningful where the l distribution is not truncated.
  printf("\n(3) <m> = lbar  (sampled, 200k draws)\n");
  double bs3[] = {1.,3.,10.};
  for (size_t i=0;i<sizeof(bs3)/sizeof(double);i++) {
    Angular_Momentum am;
    if (!Setup(am,bs3[i],1.,1.)) { g_fail++; continue; }
    double mm(0.); const size_t N(200000);
    for (size_t k=0;k<N;k++) { size_t l(am.SampleL()); mm += double(am.SampleM(l)); }
    mm /= double(N);
    printf("   lbar = %-8.4g  <m> = %-8.4g\n",am.LBar(),mm);
    check(std::fabs(mm-am.LBar())<0.05*am.LBar()+0.05,"<m> = lbar");
  }

  // ---------------------------------------------------------------- (4)
  // Clebsch-Gordan sum rule up to l_max.  j1 = 2*l reaches 2*l_max, which is
  // where a factorial table returns inf and then NaN (from l = 19 upward),
  // which would silently fix J to the first open channel.
  printf("\n(4) sum_J |<2l,2m; S,MS|J,M>|^2 = 1 up to l_max\n");
  int worst(-1); double worsterr(0.);
  for (size_t l=0;l<=LMAX;l++) {
    for (int S2=0;S2<=2;S2++) {
      for (int mm=-int(l);mm<=int(l);mm+=int(l)?int(l):1) {
        for (int MS2=-S2;MS2<=S2;MS2+=2) {
          int L2(2*int(l)), M2(2*mm); double s(0.);
          for (int J=std::abs(L2-S2);J<=L2+S2;J+=2) {
            double cg(Spin_Coupling::CG(L2,M2,S2,MS2,J,M2+MS2));
            if (!std::isfinite(cg)) { printf("   *** non-finite CG at l=%zu\n",l); g_fail++; }
            s += cg*cg;
          }
          if (std::fabs(s-1.)>worsterr) { worsterr = std::fabs(s-1.); worst = int(l); }
        }
      }
    }
  }
  printf("   worst deviation from 1 over all l <= %zu : %.3e (at l = %d)\n",
         LMAX,worsterr,worst);
  check(worsterr<1.e-9,"CG sum rule");


  /*!
    6j and 9j, checked against closed forms and sum rules rather than a table of
    numbers, so a failure names the identity that broke.
  */
  printf("\n(5) recoupling coefficients\n");
  {
    bool ok(true);
    for (int a=0;a<=6;a+=2) for (int b=0;b<=6;b+=2)
      for (int c=abs(a-b);c<=a+b;c+=2) {
        double got(Spin_Coupling::SixJ(a,b,c,0,c,b));
        double want((((a+b+c)/2)%2?-1.:1.)/std::sqrt(double((b+1)*(c+1))));
        if (std::fabs(got-want)>1e-9) ok = false;
      }
    printf("   6j with a zero argument vs closed form : %s\n",ok?"ok":"FAIL");
    if (!ok) g_fail++;
    double sum(0.);
    for (int k=0;k<=8;k+=2)
      sum += double(k+1)*3.*Spin_Coupling::SixJ(2,2,k,2,2,2)
                          *Spin_Coupling::SixJ(2,2,k,2,2,2);
    printf("   6j orthogonality sum  = %.10f (want 1)\n",sum);
    if (std::fabs(sum-1.)>1e-8) g_fail++;
    /*!
      The recoupling, with the slots the PDG code fixes: l1, l2 are the hadrons'
      own orbital angular momenta, from n_L in n_R n_L q q q (2J+1).
    */
    // two ground-state hadrons (l1 = l2 = 0): the symbol must collapse to a
    // delta, i.e. be non-zero only for Lint = 0, and that is not a bug
    double g0(Spin_Coupling::Recoupling(1,1,2, 0,0,0, 1,1,2));
    double g2(Spin_Coupling::Recoupling(1,1,2, 0,0,4, 1,1,2));
    printf("   ground states, Lint=0 : %.6f   Lint=2 : %.6f\n",g0,g2);
    if (std::fabs(g0)<1e-12) g_fail++;
    if (std::fabs(g2)>1e-12) g_fail++;
    /*!
      An L=1 hadron beside a ground state -- the case that does work.  The
      arguments have to be a physically possible state or the symbol is zero for
      a good reason: s1=1/2 with l1=1 gives j1=3/2 (not 1), and j1=3/2 with
      j2=1/2 gives J=1 or 2.
        s1=1/2 s2=1/2 -> S=1 ; l1=1 l2=0 -> Lint=1 ; j1=3/2 j2=1/2 -> J=2
    */
    double e1(Spin_Coupling::Recoupling(1,1,2, 2,0,2, 3,1,4));
    printf("   L=1 hadron + ground state, J=2 : %.6f\n",e1);
    if (std::fabs(e1)<1e-12) g_fail++;
  }

  // ---------------------------------------------------------------- (9)
  // a packet beyond the precision of log Prob(l): l = 0 and flagged, where
  // the logs would give noise; one below it keeps its truncated distribution
  printf("\n(9) packets beyond the precision of Prob(l)\n");
  {
    Angular_Momentum far, near;
    Setup(far,1.e12,1.,1.1);
    Setup(near,1.e6,1.,1.1);
    bool zero = true;
    for (int i=0;i<1000;i++) if (far.SampleL()!=0) zero = false;
    double mean = 0.;
    for (int i=0;i<1000;i++) mean += near.SampleL();
    mean /= 1000.;
    printf("   b = 1e12: beyond %d, l always 0 %d;  b = 1e6: beyond %d,"
           " truncated %d, <l> = %.1f\n",int(far.Beyond()),int(zero),
           int(near.Beyond()),int(near.Truncated()),mean);
    check(far.Beyond() && zero,"b = 1e12 is flagged and gets l = 0");
    check(!near.Beyond() && near.Truncated() && mean>double(LMAX)/2.,
          "b = 1e6 keeps its distribution, truncated at l_max");
  }

  // ---------------------------------------------------------------- (10)
  // the capped draw: Prob(l) restricted to l <= lcap and renormalised, so
  // the ratios below the cap are those of the full distribution
  printf("\n(10) l drawn below a cap\n");
  {
    Angular_Momentum am;
    Setup(am,20.,1.,1.1);
    const size_t lcap = 5;
    std::vector<double> full(lcap+1,0.), capped(lcap+1,0.);
    bool below = true;
    for (int i=0;i<200000;i++) {
      const size_t lf = am.SampleL();
      if (lf<=lcap) full[lf]++;
      const size_t lc = am.SampleL(lcap);
      if (lc>lcap) below = false;
      else capped[lc]++;
    }
    const double rf = full[lcap]/Max(full[lcap-2],1.);
    const double rc = capped[lcap]/Max(capped[lcap-2],1.);
    printf("   P(5)/P(3): full %.3f, capped %.3f\n",rf,rc);
    check(below,"no l above the cap");
    check(std::fabs(rc/rf-1.)<0.1,"below the cap the full distribution's shape");
  }

  if (g_fail) printf("\n%d CHECK(S) FAILED\n",g_fail);
  else        printf("\nall checks passed\n");
  return g_fail?1:0;
}
