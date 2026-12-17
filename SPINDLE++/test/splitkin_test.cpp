/*
   The final-final dipole map, as SPINDLE will use it.

   Split is a wrapper around PHASIC's ConstructFFDipole and Cluster around its
   inverse, so what is tested here is that the wrapper hands them the right
   things -- not the map itself, which is Sherpa's and is used verbatim.

   Every check is an identity: momentum conserved, all three partons on their
   masses, and Split followed by Cluster returning the y and z it was given.
   The last is the one that matters for absorption, which is a splitting run
   backwards through the same map.
*/
#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <algorithm>

namespace ATOOLS { Random * ran = new Random(17); }
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE;
using namespace ATOOLS;

static int g_fail(0), g_checks(0);
static void chk(const char * what,bool ok) {
  g_checks++;
  printf("  %-58s %s\n",what,ok?"ok":"FAILED");
  if (!ok) g_fail++;
}

static double Worst(const Vec4D & a,const Vec4D & b) {
  double w(0.), s(std::max(std::fabs(b[0]),1.));
  for (int i=0;i<4;i++) w = std::max(w,std::fabs(a[i]-b[i])/s);
  return w;
}

int main() {
  Splitting_Kinematics kin;
  printf("\n=== SPINDLE++ final-final splitting kinematics ===\n\n");

  double worstp(0.), worstmi(0.), worstmj(0.), worstmk(0.);
  double worsty(0.), worstz(0.), worstij(0.);
  size_t nbuilt(0), ntried(0), nround(0);

  // a splitter and a spectator back to back, and a scan over the masses the
  // gluon decay will actually ask for: light quarks and a diquark
  for (double Q : {5.,20.,91.2}) {
    for (double mf : {0.0022,0.093,0.7713}) {
      for (double z : {0.3,0.5,0.7}) {
        for (double kt2 : {0.01,0.1,1.0}) {
          ntried++;
          /*!
            The dipole built consistently with the masses it is told about.
            Passing a massless pk while claiming mk2 leaves the spectator off
            shell by exactly mk2 afterwards -- the map preserves what it is
            given and does not repair the caller's input.
          */
          double mi2(mf*mf), mj2(mf*mf), mij2(0.), mk2(sqr(0.0022));
          double q2(sqr(Q)), pstar2(sqr(q2-mij2-mk2)-4.*mij2*mk2);
          if (pstar2<=0.) continue;
          double ps(sqrt(pstar2)/(2.*Q));
          Vec4D pij(sqrt(ps*ps+mij2),0.,0., ps);
          Vec4D pk (sqrt(ps*ps+mk2 ),0.,0.,-ps);
          Vec4D pi,pj,pkn;
          if (!kin.Split(pij,pk,mij2,mi2,mj2,mk2,kt2,z,1.1,pi,pj,pkn)) continue;
          nbuilt++;
          worstp  = std::max(worstp,Worst(pi+pj+pkn,pij+pk));
          double sc(std::max(sqr(pi[0]),1.));
          worstmi = std::max(worstmi,std::fabs(pi.Abs2()-mi2)/sc);
          worstmj = std::max(worstmj,std::fabs(pj.Abs2()-mj2)/
                                     std::max(sqr(pj[0]),1.));
          worstmk = std::max(worstmk,std::fabs(pkn.Abs2()-mk2)/
                                     std::max(sqr(pkn[0]),1.));
          // and back
          Vec4D pijb,pkb; double yb(-1.),zb(-1.);
          if (!kin.Cluster(pi,pj,pkn,mi2,mj2,mij2,mk2,pijb,pkb,yb,zb)) continue;
          nround++;
          double y(Splitting_Kinematics::Y((pij+pk).Abs2(),kt2,z,mi2,mj2,mk2));
          worsty  = std::max(worsty,std::fabs(yb-y));
          worstz  = std::max(worstz,std::fabs(zb-z));
          worstij = std::max(worstij,Worst(pijb+pkb,pij+pk));
        }
      }
    }
  }
  printf("  %zu of %zu configurations built, %zu clustered back\n",
         nbuilt,ntried,nround);
  printf("  worst dp %.1e  m_i %.1e  m_j %.1e  m_k %.1e\n",
         worstp,worstmi,worstmj,worstmk);
  printf("  worst dy %.1e  dz %.1e  dp(cluster) %.1e\n",worsty,worstz,worstij);

  chk("configurations were built",nbuilt>0);
  chk("the dipole's momentum is conserved",worstp<1.e-12);
  chk("both daughters are on their masses",worstmi<1.e-12 && worstmj<1.e-12);
  chk("the spectator keeps its own",worstmk<1.e-12);
  chk("clustering back recovers y",worsty<1.e-10);
  chk("clustering back recovers z",worstz<1.e-10);
  chk("and the momentum again",worstij<1.e-12);

  {
    // masses that cannot fit are refused by the map, not approximated
    Vec4D pij(0.4,0.,0.,0.4), pk(0.4,0.,0.,-0.4);
    Vec4D pi,pj,pkn;
    bool ok(kin.Split(pij,pk,0.,sqr(0.7713),sqr(0.7713),0.,0.1,0.5,0.,
                      pi,pj,pkn));
    chk("a dipole too light for the daughters is refused",!ok);
  }

  {
    // Y and KT2 are each other's inverse at zero mass, where the evolution
    // variable and the map's own kT coincide
    double Q2(400.), z(0.35), kt2(0.7);
    double y(Splitting_Kinematics::Y(Q2,kt2,z,0.,0.,0.));
    double back(Splitting_Kinematics::KT2(Q2,y,z,0.,0.,0.));
    chk("Y and KT2 invert each other at zero mass",
        std::fabs(back-kt2)<1.e-10);
  }

  printf("\n  %d checks, %d failed\n",g_checks,g_fail);
  printf("  %s\n",g_fail?"SOME CHECKS FAILED":"all checks passed");
  return g_fail?1:0;
}
