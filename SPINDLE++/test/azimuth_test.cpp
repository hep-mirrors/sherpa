/*
   Where the decay azimuth puts each hadron.

   The decay proceeds from the cluster's state at one orbital l: the
   packet's coherent superposition over m (Cluster_Spin::StateAmplitudes),
   whose phases put the angular wave function's maximum on +-e2 = phat*,
   the triplet-antitriplet axis.  A state of one l has an inversion-
   symmetric |psi|^2, Y_lm(-r) = (-1)^l Y_lm(r), so neither direction
   along p* is preferred: the hadron built on constituent [0] leaves on
   its side as often as on the other, <cos> = 0.  The superposition does
   line the decay up with the axis, <cos^2> above the eigenstate's, where
   the azimuth is uniform.

   The cluster is built with distinguishable constituents -- a heavy quark
   at [0] and a light antiquark at [1] -- so the heavy hadron can be found
   by its own kf code and its direction in the cluster rest frame compared
   with the quark's.  The same clusters are decayed once from the
   superposition and once from the eigenstate of the drawn m.
*/
#include "SPINDLE++/Decays/Cluster_To_Hadrons.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Cluster.H"
#include "SPINDLE++/Tools/Cluster_Spin.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Phys/KF_Table.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <set>
#include "ATOOLS/Math/MathTools.H"
namespace ATOOLS { Random * ran = new Random(20260908); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;

static int g_fail(0);
//! the packet's superposition over m (true) or the eigenstate of the drawn m
static bool g_coherent(true);
static void chk(const char * what,bool ok,double got) {
  printf("  %-54s %8.4f   %s\n",what,got,ok?"ok":"<-- FAILED");
  if (!ok) g_fail++;
}

/*!
  A cluster with constituent [0] = f0 along +z and [1] = f1 along -z, and a
  transverse separation so that b_perp -- and hence Lhat, and hence a valid
  triad -- exists.  This mirrors Cluster_Former: two Init passes, then sample l
  and m and couple to J, because the decay reads TwoJ/M/P and a cluster without
  them takes the isotropic d^0_{00} branch and measures nothing.
*/
static Cluster * MakeCluster(const Flavour & f0,const double & m0,
                             const Flavour & f1,const double & m1,
                             const double & M,const double & bperp) {
  double E0((M*M+m0*m0-m1*m1)/(2.*M)), E1(M-E0);
  double q(sqrt(std::max(E0*E0-m0*m0,0.)));
  Proto_Particle * p0 = new Proto_Particle(f0,Vec4D(E0,0.,0., q));
  Proto_Particle * p1 = new Proto_Particle(f1,Vec4D(E1,0.,0.,-q));
  p0->SetCurrentMass(m0);   p1->SetCurrentMass(m1);
  p0->SetHelicity(1);       p1->SetHelicity(-1);
  p0->SetPosition(Vec4D(0.,bperp,0.,0.));       // transverse to p*, which is z
  p1->SetPosition(Vec4D(0.,0.,0.,0.));
  Cluster * cl = new Cluster(p0,p1);
  Angular_Momentum & am(cl->AngularMomentum());
  if (!am.Init(p0->Position(),p0->Momentum(),
               p1->Position(),p1->Momentum(),1./hadpars->SigmaPerp())) return cl;
  size_t l(am.SampleL()); int mm(am.SampleM(l));
  cl->SetLM(l,mm);
  int S2(0),MS2(0),J2(0);
  if (Spin_Coupling::Couple(int(l),mm,f0,p0->Spin().Helicity(),f1,p1->Spin().Helicity(),
                            S2,MS2,J2)) {
    cl->SetSpin(S2,MS2,J2);
    int P(0),C(0);
    Spin_Coupling::QuantumNumbers(f0,f1,int(l),S2,P,C);
    cl->SetPC(P,C);
    if (g_coherent) cl->SetAmplitudes(Cluster_Spin::StateAmplitudes(cl,l,J2));
  }
  return cl;
}

/*!
  <cos> between the hadron carrying `heavy` and constituent [0], both in the
  cluster rest frame.  The hadron is identified by kf code rather than by
  position in the returned pair, so the measurement does not assume the very
  convention it exists to test.
*/
static double Correlation(Cluster_To_Hadrons & dec,const Flavour & f0,
                          const double & m0,const Flavour & f1,
                          const double & m1,const double & M,
                          const double & bperp,const long & nev,long & nok,
                          double & sum2) {
  double sum(0.); nok = 0; sum2 = 0.;
  for (long ev=0;ev<nev;ev++) {
    Cluster * cl(MakeCluster(f0,m0,f1,m1,M,bperp));
    Flavour h1,h2; Vec4D q1,q2;
    if (dec(cl,h1,q1,h2,q2)) {
      // the hadron built on [0] is the one whose kf contains f0's flavour
      long kf0(labs(long(f0.Kfcode())));
      long k1(labs(long(h1.Kfcode()))), k2(labs(long(h2.Kfcode())));
      auto has = [&](long k){ return (k/100)%10==kf0 || (k/1000)%10==kf0 ||
                                     (k/10)%10==kf0; };
      Vec4D pick;
      if      (has(k1) && !has(k2)) pick = q1;
      else if (has(k2) && !has(k1)) pick = q2;
      else { cl->Clear(); delete cl; continue; }   // ambiguous: skip, don't guess
      Vec4D P(cl->Momentum()), c0((*cl)[0]->Momentum()), a(pick);
      Poincare(P).Boost(c0); Poincare(P).Boost(a);
      Vec3D n0(c0), na(a);
      if (n0.Abs()>1.e-12 && na.Abs()>1.e-12) {
        const double c = (n0*na)/(n0.Abs()*na.Abs());
        sum += c; sum2 += c*c;
        nok++;
      }
    }
    cl->Clear(); delete cl;
  }
  if (nok) sum2 /= double(nok);
  return nok ? sum/double(nok) : 0.;
}

int main() {
  hadpars->Set("trace",-1.);          // the per-decay dump would bury the result
  Multiplet_Table tab; tab.Init();
  Cluster_To_Hadrons dec; dec.Init(&tab);
  printf("\n=== SPINDLE++ decay azimuth vs the triplet-antitriplet axis ===\n");
  printf("  a state of one l has an inversion-symmetric |psi|^2: neither\n"
         "  hadron is pushed to its constituent's side, but the packet's\n"
         "  superposition over m lines the decay up with p*\n\n");

  struct { const char * tag; Flavour f0; double m0; Flavour f1; double m1;
           double M, b; } cases[] = {
    {"b + ubar,  M = 6.5 GeV", Flavour(kf_b),4.8,Flavour(kf_u,true),0.3,6.5,3.},
    {"c + dbar,  M = 3.0 GeV", Flavour(kf_c),1.8,Flavour(kf_d,true),0.3,3.0,3.},
    {"s + ubar,  M = 1.6 GeV", Flavour(kf_s),0.45,Flavour(kf_u,true),0.3,1.6,3.},
  };
  for (size_t i=0;i<sizeof(cases)/sizeof(cases[0]);i++) {
    long nok(0), nok0(0);
    double c2(0.), c20(0.);
    g_coherent = true;
    const double c(Correlation(dec,cases[i].f0,cases[i].m0,cases[i].f1,cases[i].m1,
                               cases[i].M,cases[i].b,4000,nok,c2));
    g_coherent = false;
    const double c0(Correlation(dec,cases[i].f0,cases[i].m0,cases[i].f1,cases[i].m1,
                                cases[i].M,cases[i].b,4000,nok0,c20));
    if (nok<200 || nok0<200) { printf("  %-54s   only %ld decays -- SKIPPED\n",
                                      cases[i].tag,Min(nok,nok0)); continue; }
    printf("  %s\n",cases[i].tag);
    chk("  <cos>, superposition: no side preferred",dabs(c)<0.05,c);
    chk("  <cos>, eigenstate: no side preferred",dabs(c0)<0.05,c0);
    chk("  <cos^2> superposition - eigenstate: aligned with p*",c2-c20>0.02,c2-c20);
  }
  printf("\n  %d failed\n",g_fail);
  return g_fail ? 1 : 0;
}
