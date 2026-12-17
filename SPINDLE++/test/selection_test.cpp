/*
   The selection rules of a cluster's decays that go beyond J^PC: isospin,
   G-parity and the generalised Bose symmetry (Tools/Isospin), and the
   parity and C-parity of particle-antiparticle pairs.

   Each check is a textbook case: rho0 -> pi+ pi- but not pi0 pi0, omega
   not to two pions, a0 to pi eta but not pi pi, b1 and a1 told apart by G,
   p pbar from a 1-- cluster only in 3S1 and 3D1.  And the anchors that
   switch the multiplets on: each one in the particle table builds its
   multiplet, and the multiplets are named by their L, S and J.
*/
#include "SPINDLE++/Tools/Isospin.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Cluster.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include <cstdio>
#include <cmath>
namespace ATOOLS { Random * ran = new Random(20261210); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;

static int g_fail(0);
static void chk(const char * what,bool ok) {
  printf("  %-62s %s\n",what,ok?"ok":"<-- FAILED");
  if (!ok) g_fail++;
}

//! a hadron's entry with what the rules read: J, L, S, C and the multiplet
static Hadron_Entry Entry(const long & kf,const int & twoJ,const int & L,
                          const int & twoS,const int & C,const char * multi) {
  Hadron_Entry e;
  e.flav = Flavour(static_cast<kf_code>(kf));
  e.mass = 0.; e.twoJ = twoJ; e.L = L; e.twoS = twoS; e.C = C;
  e.P = ((L%2) ? 1 : -1); e.q1 = e.q2 = e.q3 = 0; e.baryon = false;
  e.multiname = multi;
  return e;
}

static Flavour F(const long & kf,const bool & anti=false) {
  return Flavour(static_cast<kf_code>(kf),anti);
}

static void Isospins() {
  struct { long kf; bool anti; int twoJ, L, I, I3; const char * tag; } cases[] = {
    {211,false,0,0,2,2,"pi+"},   {211,true,0,0,2,-2,"pi-"}, {111,false,0,0,2,0,"pi0"},
    {221,false,0,0,0,0,"eta"},   {223,false,2,0,0,0,"omega"},{333,false,2,0,0,0,"phi"},
    {321,false,0,0,1,1,"K+"},    {311,false,0,0,1,-1,"K0"}, {311,true,0,0,1,1,"K0bar"},
    {2212,false,1,0,1,1,"p"},    {2112,false,1,0,1,-1,"n"}, {2212,true,1,0,1,-1,"pbar"},
    {3122,false,1,0,0,0,"Lambda"},{3212,false,1,0,2,0,"Sigma0"},
    {2224,false,3,0,3,3,"Delta++"},{3312,false,1,0,1,-1,"Xi-"},
    {3334,false,3,0,0,0,"Omega-"},{4122,false,1,0,0,0,"Lambda_c"},
    {421,false,0,0,1,-1,"D0"},   {411,false,0,0,1,1,"D+"}};
  bool ok = true;
  for (const auto & c : cases) {
    Hadron_Entry e = Entry(c.kf,c.twoJ,c.L,c.twoJ,0,"x");
    int I = -1, I3 = -9;
    Isospin::Hadron(F(c.kf,c.anti),e,I,I3);
    if (I!=c.I || I3!=c.I3) {
      printf("    %s: 2I = %d, 2I3 = %d, want %d, %d\n",c.tag,I,I3,c.I,c.I3);
      ok = false;
    }
  }
  chk("hadron isospins from the content",ok);
  int I3 = 0;
  auto ud = Isospin::Components(F(2),F(1,true),I3);
  chk("u dbar: I = 1 alone",ud.size()==1 && ud[0].first==2 && I3==2);
  auto uu = Isospin::Components(F(2),F(2,true),I3);
  chk("u ubar: I = 0 and 1 at 1/2 each",uu.size()==2 && dabs(uu[0].second-0.5)<1.e-9);
  auto qd = Isospin::Components(F(1),F(2101),I3);
  chk("d [ud]_0: I = 1/2",qd.size()==1 && qd[0].first==1 && I3==-1);
  auto qv = Isospin::Components(F(1),F(2103),I3);
  chk("d [ud]_1: I = 1/2 and 3/2",qv.size()==2);
}

//! a cluster of f0 and f1 with orbital l and spin S
static Cluster * Make(const Flavour & f0,const Flavour & f1,const int & l,
                      const int & S2,const int & J2,const int & P,const int & C) {
  Cluster * cl = new Cluster(new Proto_Particle(f0,Vec4D(1.,0.,0.,0.5)),
                             new Proto_Particle(f1,Vec4D(1.,0.,0.,-0.5)));
  cl->SetLM(size_t(l),0); cl->SetSpin(S2,0,J2); cl->SetPC(P,C);
  return cl;
}

static void Clear(Cluster * cl) { delete (*cl)[0]; delete (*cl)[1]; delete cl; }

static void Pairs() {
  const Hadron_Entry pip = Entry(211,0,0,0,0,"M_R0_L0_J0");
  const Hadron_Entry pi0 = Entry(111,0,0,0,1,"M_R0_L0_J0");
  const Hadron_Entry eta = Entry(221,0,0,0,1,"M_R0_L0_J0");
  const std::vector<std::pair<int,int> > P1(1,std::make_pair(1,0));
  const std::vector<std::pair<int,int> > S0(1,std::make_pair(0,0));
  //! u ubar 1--: only its I = 1 part reaches pi+ pi- in a P wave
  Cluster * cl = Make(F(2),F(2,true),0,2,2,-1,-1);
  std::vector<double> f = Isospin::ChannelFactors(cl,pip,F(211),pip,F(211,true),P1);
  printf("    u ubar 1-- -> pi+ pi-: f = %.4f (0.6)\n",f[0]);
  chk("1-- u ubar -> pi+ pi-: the I = 1 part, G and Bose",dabs(f[0]-0.6)<1.e-9);
  f = Isospin::ChannelFactors(cl,pi0,F(111),pi0,F(111),P1);
  chk("1-- u ubar -> pi0 pi0 in a P wave: none",f[0]==0.);
  Clear(cl);
  //! u dbar 0++, the a0+: G = -, so pi+ eta, not pi+ pi0
  cl = Make(F(2),F(1,true),1,2,0,1,0);
  f = Isospin::ChannelFactors(cl,pip,F(211),pi0,F(111),S0);
  chk("0++ u dbar (a0+) -> pi+ pi0: forbidden by G",f[0]==0.);
  f = Isospin::ChannelFactors(cl,pip,F(211),eta,F(221),S0);
  chk("0++ u dbar (a0+) -> pi+ eta: allowed",dabs(f[0]-1.)<1.e-9);
  Clear(cl);
  //! d dbar 0++: pi+ pi- in I = 0 and 2 only, I = 1 removed by Bose
  cl = Make(F(1),F(1,true),1,2,0,1,1);
  f = Isospin::ChannelFactors(cl,pip,F(211),pip,F(211,true),S0);
  printf("    d dbar 0++ -> pi+ pi-: f = %.4f (0.4)\n",f[0]);
  chk("0++ d dbar -> pi+ pi- in an S wave: its I = 0 part",dabs(f[0]-0.4)<1.e-9);
  Clear(cl);
}

static void Singles() {
  const Hadron_Entry b1 = Entry(10213,2,1,0,-1,"M_R0_L1_S0_J1");
  const Hadron_Entry a1 = Entry(20213,2,1,2,1,"M_R0_L1_S1_J1");
  const Hadron_Entry eta = Entry(221,0,0,0,1,"M_R0_L0_J0");
  //! u dbar 1+ with S = 0: G = +, the b1+
  Cluster * cl = Make(F(2),F(1,true),1,0,2,1,0);
  chk("1+ u dbar with S = 0 becomes b1+, not a1+",
      Isospin::SingleAllowed(cl,b1,F(10213)) && !Isospin::SingleAllowed(cl,a1,F(20213)));
  Clear(cl);
  cl = Make(F(2),F(1,true),1,2,2,1,0);
  chk("1+ u dbar with S = 1 becomes a1+, not b1+",
      !Isospin::SingleAllowed(cl,b1,F(10213)) && Isospin::SingleAllowed(cl,a1,F(20213)));
  Clear(cl);
  cl = Make(F(2),F(1,true),0,0,0,-1,0);
  chk("u dbar cannot become an eta (I = 0)",!Isospin::SingleAllowed(cl,eta,F(221)));
  Clear(cl);
}

static void ProtonPairs() {
  Hadron_Entry p = Entry(2212,1,0,1,0,"B_R0_L0_2J1");
  p.baryon = true; p.P = 1;
  const std::vector<std::pair<int,int> > ls =
    Multiplet_Table::AllowedLS(2,-1,p,p,Multiplet_Table::Parity(p,F(2212)),
                               Multiplet_Table::Parity(p,F(2212,true)));
  std::vector<std::pair<int,int> > keep;
  for (const auto & x : ls) if ((((x.first+x.second/2)%2) ? -1 : 1)==-1) keep.push_back(x);
  bool ok = keep.size()==2;
  for (const auto & x : keep) ok = ok && x.second==2 && (x.first==0 || x.first==2);
  chk("1-- -> p pbar: 3S1 and 3D1 only",ok);
}

//! every anchor in the particle table builds its multiplet, named by L, S, J
static void Anchors() {
  Multiplet_Table tab; tab.Init();
  chk("no anchor in the particle table builds an empty multiplet",
      tab.BadAnchors().empty());
  int L = -1, S2 = -1, P = 0;
  chk("a_0(1450): 0++, L = 1, S = 1",
      Multiplet_Table::MesonLS(1,0,false,L,S2,P) && L==1 && S2==2 && P==1);
  chk("b_1(1235): 1+-, L = 1, S = 0",
      Multiplet_Table::MesonLS(1,2,false,L,S2,P) && L==1 && S2==0 && P==1);
  chk("the untuned 0++ and 1+- of n_L = 1 are off by default",
      tab.Entry(F(10211))==NULL && tab.Entry(F(10213))==NULL);
  chk("names: a_2 M_R0_L1_S1_J2, a_1 M_R0_L1_S1_J1, b_1 M_R0_L1_S0_J1",
      Multiplet_Table::MultipletNameOf(115)=="M_R0_L1_S1_J2" &&
      Multiplet_Table::MultipletNameOf(20113)=="M_R0_L1_S1_J1" &&
      Multiplet_Table::MultipletNameOf(10113)=="M_R0_L1_S0_J1");
}

int main() {
  printf("\n=== SPINDLE++ selection rules: isospin, G, Bose, C ===\n\n");
  Isospins();
  Pairs();
  Singles();
  ProtonPairs();
  Anchors();
  printf("\n  %d failed\n",g_fail);
  return g_fail ? 1 : 0;
}
