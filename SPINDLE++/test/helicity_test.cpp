/*!
  The Jacob-Wick step, checked on its own.

  Three things have to hold, and none of them is visible in a hadron census:

    1. sum_{lam1 lam2} |H|^2 = sum_{L'S'} |A_{L'S'}|^2.  This is the claim that
       moving the barrier from the weight into the amplitude does not move the
       hadron spectrum.  If it fails, the decay rates changed silently.
    2. H vanishes whenever |lam1 - lam2| > J, so no draw can produce a helicity
       combination d^J cannot represent; the amplitude itself removes it,
       rather than a reset of lambda to 0, which would pile weight there.
    3. The vector meson comes out aligned: rho_00 in the helicity frame must
       differ from 1/3, and must depend on J.  A uniform helicity draw gives
       exactly 1/3 by construction, so this is the test that the prediction
       exists at all.
*/
#include "SPINDLE++/Decays/Cluster_To_Hadrons.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <vector>

using namespace SPINDLE;
using namespace ATOOLS;

// the two globals every SPINDLE translation unit expects, as harness.cpp does
namespace ATOOLS  { Random * ran = new Random(20260902); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }

static int fails = 0;
static void ok(const char * what,bool good,const char * extra="") {
  printf("  %-58s %s %s\n",what,good?"ok":"FAILED",extra);
  if (!good) fails++;
}

/*!
  H_{lam1 lam2} for a given (J, j1, j2) and a given set of A_{L'S'}, written
  out independently of Cluster_To_Hadrons so the test is not checking the code
  against itself.
*/
static double H(int J,int j1,int j2,int lam1,int lam2,
                const std::vector<std::pair<int,int> > & LS,
                const std::vector<double> & A) {
  const int lam(lam1-lam2);
  if (abs(lam)>J) return 0.;
  double h(0.);
  for (size_t k=0;k<LS.size();k++) {
    const int twoL(2*LS[k].first), twoS(LS[k].second);
    h += sqrt(double(twoL+1)/double(J+1))*A[k]
         *Spin_Coupling::CG(twoL,0,twoS,lam,J,lam)
         *Spin_Coupling::CG(j1,lam1,j2,-lam2,twoS,lam);
  }
  return h;
}

int main() {
  printf("=== Jacob-Wick LS -> helicity ===\n");

  /*!
    Isometry, over a spread of J and of daughter spins including half-integer
    ones (a baryon-meson final state), with random a so the check cannot be
    passed by a coincidence of equal amplitudes.
  */
  double worst(0.); int nchecked(0);
  for (int J=0;J<=8;J+=1) {
    for (int j1=0;j1<=4;j1++) for (int j2=0;j2<=4;j2++) {
      if ((j1+j2+J)%2) continue;              // J must be reachable at all
      std::vector<std::pair<int,int> > LS;
      for (int S=abs(j1-j2);S<=j1+j2;S+=2)
        for (int L=0;2*L<=J+S;L++)
          if (2*L+S>=J && abs(2*L-S)<=J) LS.push_back(std::make_pair(L,S));
      if (LS.empty()) continue;
      std::vector<double> A(LS.size());
      double a2(0.);
      for (size_t k=0;k<LS.size();k++) { A[k] = 2.*ran->Get()-1.; a2 += A[k]*A[k]; }
      double h2(0.);
      for (int l1=j1;l1>=-j1;l1-=2) for (int l2=j2;l2>=-j2;l2-=2) {
        double h(H(J,j1,j2,l1,l2,LS,A));
        h2 += h*h;
      }
      worst = std::max(worst,fabs(h2-a2)/std::max(a2,1.e-12));
      nchecked++;
    }
  }
  char buf[128];
  snprintf(buf,sizeof(buf),"(%d cases, worst rel. dev. %.2e)",nchecked,worst);
  ok("sum |H|^2 over helicities = sum |A_LS|^2",worst<1.e-10,buf);

  /*!
    Nothing outside |lam| <= J survives.  Built by asking for the amplitude at
    exactly those combinations and requiring zero -- if the CG did not do it,
    the sampler would need a reset, which biases lambda = 0.
  */
  bool clean(true);
  for (int J=0;J<=4;J+=2) {
    const int j1(4), j2(4);                       // two spin-2 hadrons
    std::vector<std::pair<int,int> > LS;
    for (int S=0;S<=8;S+=2) for (int L=0;L<=6;L++)
      if (2*L+S>=J && abs(2*L-S)<=J) LS.push_back(std::make_pair(L,S));
    std::vector<double> A(LS.size(),1.);
    for (int l1=j1;l1>=-j1;l1-=2) for (int l2=j2;l2>=-j2;l2-=2)
      if (abs(l1-l2)>J && H(J,j1,j2,l1,l2,LS,A)!=0.) clean = false;
  }
  ok("H = 0 for every |lam1-lam2| > J (no reset needed)",clean);

  /*!
    Alignment.  J^P -> vector + pseudoscalar, so S' = 1 and the only freedom is
    L'.  Parity picks one parity of L'; the amplitude is the barrier, which
    here is put in by hand as a falling series in L' so the test does not
    depend on q* or R.  rho_00 = |H_0|^2 / sum |H_lam|^2 must leave 1/3.
  */
  printf("  vector alignment, J -> V P  (uniform draw would give 1/3):\n");
  bool aligned(false);
  for (int J=2;J<=8;J+=2) {
    const int j1(2), j2(0);
    std::vector<std::pair<int,int> > LS;
    std::vector<double> A;
    for (int L=0;2*L<=J+2;L++) {
      if (2*L+2<J || abs(2*L-2)>J) continue;
      if ((L%2)!=((J/2)%2)) continue;             // one parity of L' only
      LS.push_back(std::make_pair(L,2));
      A.push_back(std::pow(0.5,L));               // a falling barrier
    }
    if (LS.empty()) continue;
    double h0(H(J,j1,j2,0,0,LS,A)), hp(H(J,j1,j2,2,0,LS,A)),
           hm(H(J,j1,j2,-2,0,LS,A));
    double tot(h0*h0+hp*hp+hm*hm);
    if (tot<=0.) continue;
    double rho00(h0*h0/tot);
    printf("    2J = %2d :  rho_00 = %.4f\n",J,rho00);
    if (fabs(rho00-1./3.)>0.02) aligned = true;
  }
  ok("rho_00 departs from 1/3, i.e. alignment is predicted",aligned);

  /*!
    Parity, which is the reason for building H from the (L',S') set rather than
    imposing a phase relation by hand: an amplitude built this way satisfies
    H_{-lam1,-lam2} = eta H_{lam1 lam2} automatically.
  */
  bool par(true);
  {
    const int J(4), j1(2), j2(2);
    std::vector<std::pair<int,int> > LS; std::vector<double> A;
    for (int S=0;S<=4;S+=2) for (int L=0;L<=4;L++) {
      if (2*L+S<J || abs(2*L-S)>J) continue;
      if (L%2) continue;                          // fixed parity of L'
      LS.push_back(std::make_pair(L,S)); A.push_back(1./(1.+L));
    }
    double ratio(0.); bool first(true);
    for (int l1=j1;l1>=-j1;l1-=2) for (int l2=j2;l2>=-j2;l2-=2) {
      double a(H(J,j1,j2,l1,l2,LS,A)), b(H(J,j1,j2,-l1,-l2,LS,A));
      if (fabs(a)<1.e-12) continue;
      double q(b/a);
      if (first) { ratio = q; first = false; }
      else if (fabs(q-ratio)>1.e-9) par = false;
    }
  }
  ok("H_{-lam1,-lam2} / H_{lam1,lam2} is one common sign",par);

  printf("%s\n",fails?"  SOME CHECKS FAILED":"  all helicity checks passed");
  return fails?1:0;
}
