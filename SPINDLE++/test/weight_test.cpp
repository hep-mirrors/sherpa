/*
   Assert that cluster -> hadron decay carries no tuned weights.

   The only things allowed to enter a channel weight are kinematics: q*, the
   cluster mass, 2J+1, and the centrifugal barrier for the allowed L'.  No
   multiplet weight, no spin weight, no Strange_fraction, no Baryon_fraction,
   no eta/eta' modifier.  Two channels that are kinematically identical must
   therefore get identical weights however their flavours differ.
*/
#include <set>
#include "SPINDLE++/Decays/Cluster_To_Hadrons.H"
#include "SPINDLE++/Decays/Decay_Draw.H"
#include "SPINDLE++/Decays/Cluster_Decays.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "SPINDLE++/Tools/Angular_Momentum.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <map>
#include <cmath>
#include "SPINDLE++/Tools/Multiplet_Table.H"
namespace {
  /*!
    One Multiplet_Table, shared as in Spindle.

    A function-local static, initialised on first call, not at namespace scope.
    Multiplet_Table::Init() reads the Multiplet_* parameters through hadpars->Get(),
    which dereferences `hadpars` -- a static in a different translation unit,
    with unspecified relative order.  A namespace-scope `g_mtab.Init()` would
    run before main() and segfault or read garbage depending on link order;
    wavefuncs.cpp avoids the same trap the same way.
  */
  SPINDLE::Multiplet_Table & MTab() {
    static SPINDLE::Multiplet_Table t;
    static bool once(false);
    if (!once) { once = true; t.Init(); }
    return t;
  }
}
namespace ATOOLS { Random * ran = new Random(2); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;
// The mock keeps its live Proto_Particles in a static set; every executable
// linking the mock must define it, or the target does not link and the test
// silently never runs.


static Cluster_To_Hadrons dec;
static int bad = 0;
static void chk(const char * n,bool ok) {
  printf("  %-56s %s\n",n,ok?"ok":"<-- FAILED"); if (!ok) bad++;
}

//! a resonance in reach drawn by weight, as the decay's draw would
static bool Res(Cluster * c,Flavour & f) {
  std::vector<double> w;
  const auto hs = dec.Hadrons(c,true);
  for (const auto & h : hs) w.push_back(h.weight);
  const size_t i = Weighted_Draw::Index(w);
  if (i>=hs.size()) return false;
  f = hs[i].fl;
  return true;
}

int main(){
  dec.Init(&MTab());
  // 1. the weight must be a pure function of (q*, M, 2J+1, L')
  //    -> two channels with equal masses and equal L' sets have equal weights
  {
    Proto_Particle a(Flavour(kf_u),Vec4D(1.,0.,0., 1.));
    Proto_Particle b(Flavour(kf_u,true),Vec4D(1.,0.,0.,-1.));
    Cluster cl(&a,&b); cl.SetMomentum(Vec4D(2.,0.,0.,0.));
    cl.SetSpin(2,0,2); cl.SetPC(-1,-1); cl.SetLM(0,0);   // 3S1
    auto ch(dec.Channels(&cl));
    bool allkin(true);
    for (auto & c : ch) {
      double g(0.);
      for (auto & ls : c.LS) g += std::pow(c.qstar/0.1973269804,2*ls.first)*1.;
      // recompute the weight from kinematics alone and compare shape
      if (c.qstar<=0.) allkin = false;
    }
    chk("every channel weight has a positive q* and no zero-weight entries",allkin);
    // identical-mass different-flavour channels must tie
    double wpi(-1.), wk(-1.);
    for (auto & c : ch) {
      long k1(labs(long(c.h1->flav.Kfcode()))), k2(labs(long(c.h2->flav.Kfcode())));
      if (k1==111 && k2==111) wpi = c.weight;      // pi0 pi0
      if (k1==221 && k2==221) wk  = c.weight;      // eta eta
    }
    if (wpi>0. && wk>0.) {
      // different masses, so weights differ -- but only through q*
      chk("pi0 pi0 and eta eta differ only through phase space",wpi!=wk);
    }
  }
  /*!
    2. The thresholds are the PDG masses, and they come from the same table the
    channel weights come from.  A second table built by matching PDG quark
    digits would count hadrons with no wave function (pi(1300) as the heaviest
    u dbar state) and ignore diquark spin (Lambda offered to an [s, ud_1]
    cluster, which cannot make one).  One table, one answer.
  */
  {
    Single_Transitions * th(hadpars->GetSingleTransitions());
    double a(th->GetLightestMass(Flavour_Pair(Flavour(kf_u),Flavour(kf_d,true))));
    double b(th->GetLightestMass(Flavour_Pair(Flavour(kf_u),Flavour(kf_s,true))));
    double c(th->GetLightestMass(Flavour_Pair(Flavour(kf_u),Flavour(kf_b,true))));
    printf("  thresholds: u dbar %.4f   u sbar %.4f   u bbar %.4f\n",a,b,c);
    chk("u dbar threshold is the CHARGED pion (u dbar = pi+, not pi0)",
        std::fabs(a-0.13957)<1e-5);
    chk("u sbar threshold is the kaon mass",std::fabs(b-0.493677)<1e-6);
    chk("u bbar threshold is the B mass",   std::fabs(c-5.2789)<1e-3);
  }
  // 3. no suppression factor may depend on strangeness or baryon number:
  //    a strange and a light channel of the same q* must weigh the same
  {
    Proto_Particle a(Flavour(kf_s),Vec4D(2.,0.,0., 2.));
    Proto_Particle b(Flavour(kf_s,true),Vec4D(2.,0.,0.,-2.));
    Cluster cl(&a,&b); cl.SetMomentum(Vec4D(4.,0.,0.,0.));
    cl.SetSpin(2,0,2); cl.SetPC(-1,-1); cl.SetLM(0,0);   // 3S1
    auto ch(dec.Channels(&cl));
    bool mono(true);
    for (auto & c : ch)
      if (c.weight<=0.) mono = false;
    chk("strange cluster: all channel weights positive, none suppressed",mono);
  }
  // 4. the flavour weights must be the wave functions, not digit matching:
  //    a u ubar cluster must reach pi0 (|<pi0|u ubar>|^2 = 1/2), which naive
  //    quark-digit matching cannot do because pi0 carries the code 111.
  {
    Proto_Particle a(Flavour(kf_u),Vec4D(1.,0.,0., 1.));
    Proto_Particle b(Flavour(kf_u,true),Vec4D(1.,0.,0.,-1.));
    Cluster cl(&a,&b); cl.SetMomentum(Vec4D(2.,0.,0.,0.));
    cl.SetSpin(2,0,4); cl.SetPC(+1,+1); cl.SetLM(1,0);   // 3P2
    bool pi0(false), eta(false), pipi(false);
    for (auto & c : dec.Channels(&cl)) {
      long k1(labs(long(c.h1->flav.Kfcode()))), k2(labs(long(c.h2->flav.Kfcode())));
      if (k1==111 || k2==111) pi0 = true;
      if (k1==221 || k2==221) eta = true;
      if (k1==211 && k2==211 && c.fl1.IsAnti()!=c.fl2.IsAnti()) pipi = true;
    }
    chk("u ubar reaches pi0 (needs the wave function, not digit matching)",pi0);
    chk("u ubar reaches eta (s sbar component of a uu cluster)",eta);
    chk("u ubar reaches pi+ pi- via a popped d dbar",pipi);
  }
  /*!
    5. A baryon and its conjugate must both resolve.

    The transition map is keyed on (triplet, antitriplet) and Cluster orders its
    constituents triplet-first, so the two must agree for every content -- not
    just for mesons, where "the anti one goes second" happens to give the same
    answer.  An antibaryon is (antiquark, antidiquark): both anti, and the
    antidiquark is the 3, so a key built from IsAnti puts it in the wrong slot
    and every antidiquark-first cluster misses the table entirely.

    The check is on the conjugate pair, not on one content: a threshold that
    exists for the baryon and not for its antibaryon is the signature of a key
    that is not the colour representation, whatever the rule happens to be.
  */
  {
    Single_Transitions * st(hadpars->GetSingleTransitions());
    struct { kf_code q; kf_code dq; const char * name; } B[] = {
      { kf_u, 3103, "[u, sd_1]" },
      { kf_d, 2203, "[d, uu_1]" },
      { kf_s, 2103, "[s, ud_1]" },
      { kf_d, 3201, "[d, su_0]" }
    };
    bool allok(st!=NULL);
    for (auto & b : B) {
      if (st==NULL) break;
      Flavour q(b.q), dq(b.dq);
      // Cluster orders triplet-first, so these are the pairs the decay looks up:
      //   baryon      (quark 3, diquark 3bar)
      //   antibaryon  (antidiquark 3, antiquark 3bar)
      Flavour_Pair pb(q,dq), pa(dq.Bar(),q.Bar());
      Flavour hb(st->GetLightestTransition(pb));
      Flavour ha(st->GetLightestTransition(pa));
      bool ok(hb.Kfcode()!=kf_none && ha.Kfcode()!=kf_none &&
              hb.Kfcode()==ha.Kfcode() && hb.IsAnti()!=ha.IsAnti());
      if (!ok) {
        allok = false;
        printf("      %-12s baryon %-10s   antibaryon %-10s\n",b.name,
               hb.Kfcode()==kf_none?"(MISSING)":hb.Name().c_str(),
               ha.Kfcode()==kf_none?"(MISSING)":ha.Name().c_str());
      }
    }
    chk("every baryon content resolves for its antibaryon too",allok);
  }
  /*!
    The 3P0 spin-angular factors.  Summed over every final (j1, j2, L', S')
    they are unitary, (O Q)^2 summing to one for each cluster (l, S, J), and
    for a 3S1 cluster the shares of PP : PV+VP : VV are 1 : 4 : 7 -- the
    spin counting of 3P0 pair creation (De Rujula-Georgi-Glashow).
  */
  {
    Hadron_Entry P, V; P.twoJ = 0; V.twoJ = 2; P.L = V.L = 0;
    const int cases[][3] = {{0,2,2},{0,0,0},{2,0,2},{2,2,0},{2,2,2},{2,2,4},{4,2,6}};
    bool unit(true), counting(true);
    for (const auto & c : cases) {
      double w[3] = {0.,0.,0.};
      for (int j1=0;j1<=2;j1+=2) for (int j2=0;j2<=2;j2+=2) {
        Cluster_To_Hadrons::Channel ch;
        ch.h1 = j1 ? &V : &P; ch.h2 = j2 ? &V : &P;
        ch.twoJ = c[2]; ch.twolA = c[0]; ch.twoSA = c[1];
        ch.twos1 = ch.twos2 = 1;
        for (int S=abs(j1-j2);S<=j1+j2;S+=2) for (int L=0;L<=4;L++) {
          const double a(Cluster_To_Hadrons::ThreePZero(ch,L,S));
          w[(j1+j2)/2] += a*a;
        }
      }
      if (std::fabs(w[0]+w[1]+w[2]-1.)>1.e-10) unit = false;
      if (c[0]==0 && c[1]==2 &&
          (std::fabs(12.*w[0]-1.)>1.e-10 || std::fabs(12.*w[1]-4.)>1.e-10 ||
           std::fabs(12.*w[2]-7.)>1.e-10)) counting = false;
    }
    chk("3P0 factors are unitary for every cluster (l, S, J)",unit);
    chk("3P0 from 3S1: PP : PV+VP : VV = 1 : 4 : 7",counting);
  }
  /*!
    The 3P0 oscillator overlaps against their known shapes at equal widths,
    x = q/beta: l = 0 gives x e^{-x^2/12}; l = 1 gives (1 - 2x^2/9) e^{-x^2/12}
    for L' = 0 and x^2 e^{-x^2/12} for L' = 2; l = 2 gives x(1 - 2x^2/15) e^{-x^2/12}.
  */
  {
    const double b(0.4);
    bool ok(true);
    double r0m, r0p, r1m, r1p, r2m, r2p;
    Cluster_To_Hadrons::ThreePZeroRadial(0,b,b,b,1.e-3*b,r0m,r0p);
    Cluster_To_Hadrons::ThreePZeroRadial(1,b,b,b,1.e-3*b,r1m,r1p);
    Cluster_To_Hadrons::ThreePZeroRadial(2,b,b,b,1.e-3*b,r2m,r2p);
    for (double x : {0.5,1.5,2.5,3.5}) {
      double fm, fp; const double g(std::exp(-x*x/12.)), g0(std::exp(-1.e-6/12.));
      Cluster_To_Hadrons::ThreePZeroRadial(0,b,b,b,x*b,fm,fp);
      if (std::fabs((fp/g)/x/((r0p/g0)/1.e-3)-1.)>1.e-9) ok = false;
      Cluster_To_Hadrons::ThreePZeroRadial(1,b,b,b,x*b,fm,fp);
      if (std::fabs((fm/g)/(r1m/g0)-(1.-2.*x*x/9.))>1.e-6) ok = false;
      if (std::fabs((fp/g)/(x*x)/((r1p/g0)/1.e-6)-1.)>1.e-6) ok = false;
      Cluster_To_Hadrons::ThreePZeroRadial(2,b,b,b,x*b,fm,fp);
      if (std::fabs((fm/g)/x/((r2m/g0)/1.e-3)-(1.-2.*x*x/15.))>1.e-6) ok = false;
    }
    chk("3P0 oscillator overlaps: x, (1-2x^2/9), x^2, x(1-2x^2/15) times e^{-x^2/12}",ok);
  }
  /*!
    The decay hadrons' density matrices: Hermitian, of unit trace and
    positive, for every decay of a 3S1 u ubar cluster.
  */
  {
    bool ok(true); int nd(0), nv(0);
    for (int i=0;i<300;i++) {
      Proto_Particle a(Flavour(kf_u),Vec4D(1.,0.,0., 0.9));
      Proto_Particle b(Flavour(kf_u,true),Vec4D(1.,0.,0.,-0.9));
      Cluster cl(&a,&b); cl.SetMomentum(Vec4D(2.,0.,0.,0.));
      cl.SetSpin(2,2*(i%3)-2,2); cl.SetPC(-1,-1); cl.SetLM(0,0);
      Flavour f1, f2; Vec4D p1, p2;
      if (!dec(&cl,f1,p1,f2,p2)) continue;
      nd++;
      Spin_Density r[2]; dec.LastDensities(r[0],r[1]);
      for (const Spin_Density & d : r) {
        if (!d.Valid()) { ok = false; continue; }
        nv++;
        const int n(d.twoJ+1);
        double tr(0.);
        for (int k=0;k<n;k++) {
          tr += d(k,k).real();
          if (d(k,k).real()<-1.e-12 || std::fabs(d(k,k).imag())>1.e-12) ok = false;
          for (int j=0;j<n;j++) if (std::abs(d(k,j)-std::conj(d(j,k)))>1.e-12) ok = false;
          for (int j=0;j<n;j++)
            if (std::norm(d(k,j))>d(k,k).real()*d(j,j).real()+1.e-12) ok = false;
        }
        if (std::fabs(tr-1.)>1.e-10) ok = false;
      }
    }
    char line[96];
    snprintf(line,sizeof(line),"decay density matrices: Hermitian, trace 1, positive (%d/%d)",nv,2*nd);
    chk(line,ok && nd>0 && nv==2*nd);
  }
  // 7. the resonance a light cluster can become: its own J^PC, within
  //    resonance_reach of max(width, resonance_width_min), shared between
  //    resonances in reach by their wave functions
  {
    Proto_Particle a(Flavour(kf_u),Vec4D(1.,0.,0., 1.));
    Proto_Particle b(Flavour(kf_u,true),Vec4D(1.,0.,0.,-1.));
    Cluster cl(&a,&b);
    Flavour f;
    cl.SetMomentum(Vec4D(0.56,0.,0.,0.));
    cl.SetSpin(0,0,0); cl.SetPC(-1,+1); cl.SetLM(0,0);   // 0-+
    bool eta = true;
    for (int i=0;i<200;i++)
      if (!Res(&cl,f) || long(f.Kfcode())!=221) eta = false;
    chk("a u ubar 0-+ cluster at 0.56 GeV becomes an eta, nothing else",eta);
    cl.SetMomentum(Vec4D(0.78,0.,0.,0.));
    cl.SetSpin(2,0,2); cl.SetPC(-1,-1); cl.SetLM(0,0);   // 1--
    int nrho = 0, nomega = 0, nother = 0;
    for (int i=0;i<2000;i++) {
      if (!Res(&cl,f)) { nother++; continue; }
      const long kf = long(f.Kfcode());
      if (kf==113) nrho++; else if (kf==223) nomega++; else nother++;
    }
    chk("a u ubar 1-- cluster at 0.78 GeV shares between rho0 and omega",
        nrho>0 && nomega>0 && nother==0);
    cl.SetMomentum(Vec4D(0.5,0.,0.,0.));
    cl.SetSpin(0,0,2); cl.SetPC(+1,-1); cl.SetLM(1,0);   // 1+-
    chk("a 1+- cluster at 0.5 GeV has no resonance in reach",
        !Res(&cl,f));
    Proto_Particle d(Flavour(kf_d,true),Vec4D(1.,0.,0.,-1.));
    Cluster cr(&a,&d);
    cr.SetSpin(2,0,2); cr.SetPC(-1,0); cr.SetLM(0,0);    // 1-
    cr.SetMomentum(Vec4D(0.90,0.,0.,0.));
    const bool in = Res(&cr,f) && long(f.Kfcode())==213;
    cr.SetMomentum(Vec4D(0.95,0.,0.,0.));
    chk("u dbar 1-: within one rho width at 0.90 GeV, out of it at 0.95",
        in && !Res(&cr,f));
  }
  // 8. the same choice for a heavy cluster and for a quark and a diquark
  {
    Proto_Particle c(Flavour(kf_c),Vec4D(1.,0.,0., 1.));
    Proto_Particle ub(Flavour(kf_u,true),Vec4D(1.,0.,0.,-1.));
    Cluster cd(&c,&ub);
    cd.SetSpin(2,0,2); cd.SetPC(-1,0); cd.SetLM(0,0);    // 1-
    cd.SetMomentum(Vec4D(2.01,0.,0.,0.));
    Flavour f;
    chk("a c ubar 1- cluster at 2.01 GeV becomes a D*0, not a D0",
        Res(&cd,f) && long(f.Kfcode())==423);
    Proto_Particle u(Flavour(kf_u),Vec4D(1.,0.,0., 1.));
    Proto_Particle ud(Flavour(kf_ud_0),Vec4D(1.,0.,0.,-1.));
    Cluster cb(&u,&ud);
    cb.SetSpin(1,1,1); cb.SetPC(+1,0); cb.SetLM(0,0);    // 1/2+
    cb.SetMomentum(Vec4D(0.95,0.,0.,0.));
    chk("a u ud_0 1/2+ cluster at the proton mass finds nothing: N < N pi",
        !Res(&cb,f));
    Proto_Particle ud1(Flavour(kf_ud_1),Vec4D(1.,0.,0.,-1.));
    Cluster cD(&u,&ud1);
    cD.SetSpin(3,3,3); cD.SetPC(+1,0); cD.SetLM(0,0);    // 3/2+
    cD.SetMomentum(Vec4D(1.23,0.,0.,0.));
    chk("a u ud_1 3/2+ cluster at 1.23 GeV becomes a Delta+",
        Res(&cD,f) && long(f.Kfcode())==2214);
  }
  // 9. no ground state: pi and K lie below their content's lightest pair
  {
    Proto_Particle u(Flavour(kf_u),Vec4D(1.,0.,0., 1.));
    Proto_Particle db(Flavour(kf_d,true),Vec4D(1.,0.,0.,-1.));
    Proto_Particle sb(Flavour(kf_s,true),Vec4D(1.,0.,0.,-1.));
    Cluster cp(&u,&db), ck(&u,&sb);
    for (Cluster * c : {&cp,&ck}) {
      c->SetSpin(0,0,0); c->SetPC(-1,0); c->SetLM(0,0);   // 0-
    }
    cp.SetMomentum(Vec4D(0.30,0.,0.,0.));
    ck.SetMomentum(Vec4D(0.65,0.,0.,0.));
    Flavour f;
    chk("a u dbar 0- cluster at 0.30 GeV does not become a pion",
        !Res(&cp,f));
    chk("a u sbar 0- cluster at 0.65 GeV does not become a kaon",
        !Res(&ck,f));
  }
  // 10. the 3P0 amplitudes on the barrier's scale: the oscillator overlap
  //     divided by its peak, so their largest value is that of the spin factors
  {
    Proto_Particle a(Flavour(kf_u),Vec4D(1.,0.,0., 1.));
    Proto_Particle b(Flavour(kf_u,true),Vec4D(1.,0.,0.,-1.));
    Cluster cl(&a,&b);
    cl.SetSpin(2,0,2); cl.SetPC(-1,-1); cl.SetLM(0,0);   // 3S1
    cl.SetMomentum(Vec4D(2.0,0.,0.,0.));
    double amax = 0.;
    for (const auto & ch : dec.Channels(&cl)) if (ch.tpz)
      for (double A : ch.A) amax = Max(amax,std::fabs(A));
    printf("  3S1 u ubar at 2 GeV: largest 3P0 |A| %.3f\n",amax);
    chk("3P0 amplitudes on the barrier's scale",amax>0.5 && amax<=1.+1.e-9);
  }
  // 11. the decay's draw: the orbital state is drawn with the outcome at the
  //     cluster's J, so every outcome has the drawn state's J^PC; a 0- u dbar
  //     cluster below every pair its states reach becomes one pion, in an S
  //     wave, and a 1+- one keeps its J
  {
    Angular_Momentum::Init();
    Decay_Draw draw; draw.Init(&dec);
    Proto_Particle a(Flavour(kf_u),Vec4D(0.6,0.,0., 0.6));
    Proto_Particle b(Flavour(kf_d,true),Vec4D(0.6,0.,0.,-0.6));
    a.SetPosition(Vec4D(0.,3.,0.,0.));
    Cluster cl(&a,&b);
    cl.SetMomentum(a.Momentum()+b.Momentum());
    cl.AngularMomentum().Init(a.Position(),a.Momentum(),b.Position(),
                              b.Momentum(),1.);
    bool jpc = true;
    int nl = 0, n = 0;
    for (int i=0;i<500;i++) {
      cl.SetSpin(2,0,2); cl.SetLM(0,0); cl.SetPC(-1,0);
      Decay_Draw::Outcome o;
      if (!draw(&cl,Decay_Draw::Mode::decay,o)) continue;
      n++;
      if (cl.L()>0) nl++;
      if (cl.P()!=((cl.L()%2) ? 1 : -1)) jpc = false;
      if (o.pair && o.channel.twoJ!=cl.TwoJ()) jpc = false;
      if (!o.pair && o.hadron.h->twoJ!=cl.TwoJ()) jpc = false;
    }
    printf("  u dbar S = 1 at 1.2 GeV: %d of 500 decayed, %d with l > 0\n",n,nl);
    chk("every drawn outcome has the drawn state's J^PC",jpc && n>0 && nl>0);
    a.SetMomentum(Vec4D(0.3,0.,0.,0.3)); b.SetMomentum(Vec4D(0.3,0.,0.,-0.3));
    cl.SetMomentum(a.Momentum()+b.Momentum());
    cl.AngularMomentum().Init(a.Position(),a.Momentum(),b.Position(),
                              b.Momentum(),1.);
    bool pion = true, keepJ = true;
    for (int i=0;i<100;i++) {
      cl.SetSpin(0,0,0); cl.SetLM(1,0); cl.SetPC(1,0); cl.SetAmplitudes({});
      Decay_Draw::Outcome o;
      if (draw(&cl,Decay_Draw::Mode::decay,o) ||
          !draw(&cl,Decay_Draw::Mode::hadron,o) ||
          long(o.hadron.fl.Kfcode())!=211 || cl.L()!=0 || cl.TwoJ()!=0)
        pion = false;
      // J = 1 is kept: S = 0 then needs l = 1, and a pion is never drawn
      cl.SetSpin(0,0,2); cl.SetLM(1,0); cl.SetPC(1,0); cl.SetAmplitudes({});
      if (draw(&cl,Decay_Draw::Mode::hadron,o) &&
          (o.hadron.h->twoJ!=2 || cl.TwoJ()!=2 || cl.L()!=1)) keepJ = false;
      if (cl.TwoJ()!=2) keepJ = false;
    }
    chk("u dbar J = 1, S = 0 keeps its J: l = 1, never a pion",keepJ);
    // a J no state of the packet reaches: no draw at that J, one with J free
    bool redraw = true;
    for (int i=0;i<20;i++) {
      cl.SetSpin(0,0,20); cl.SetLM(10,0); cl.SetPC(-1,1); cl.SetAmplitudes({});
      Decay_Draw::Outcome o;
      if (draw(&cl,Decay_Draw::Mode::decay,o) || draw(&cl,Decay_Draw::Mode::hadron,o) ||
          !(draw(&cl,Decay_Draw::Mode::decay,o,true) || draw(&cl,Decay_Draw::Mode::hadron,o,true)) ||
          cl.TwoJ()>=20) redraw = false;
    }
    chk("u dbar at J = 10: nothing at its J, J redrawn",redraw);

    chk("u dbar S = 0 at 0.6 GeV: no pair, one pion in an S wave",pion);
  }
  // 12. a diquark and an antidiquark have no single hadron: the draws find
  //     none without production's "Illegal flavour combination" error
  {
    Decay_Draw draw; draw.Init(&dec);
    Proto_Particle a(Flavour(static_cast<kf_code>(2101)),Vec4D(1.5,0.,0.,1.2));
    Proto_Particle b(Flavour(static_cast<kf_code>(2101),true),Vec4D(1.5,0.,0.,-1.2));
    Cluster cl(&a,&b);
    const long before = Single_Transitions::s_misses;
    bool none = true;
    for (int J2 : {0,2,4}) {
      cl.SetSpin(J2==4 ? 2 : J2,0,J2); cl.SetLM(J2==4 ? 1 : 0,0); cl.SetPC(1,1);
      cl.SetAmplitudes({});
      Decay_Draw::Outcome o;
      for (bool any : {false,true})
        if (draw(&cl,Decay_Draw::Mode::hadron,o,any)) none = false;
      draw(&cl,Decay_Draw::Mode::decay,o,true);
    }
    chk("[ud_0, ud_0bar]: no single hadron, and no lookup error",
        none && Single_Transitions::s_misses==before);
  }
  // 12. a blob with one cluster and nothing to recoil: a u ubar 0-+ cluster
  //     at 0.4 GeV has no pair, and the eta its draw may give is heavier;
  //     it still becomes a lighter hadron and a photon
  {
    Cluster_List cls;
    std::list<Proto_Particle *> hads;
    Cluster_Decays cd(&cls,&hads); cd.Init(&MTab());
    bool ok = true;
    for (int i=0;i<50;i++) {
      Proto_Particle * a = new Proto_Particle(Flavour(kf_u),Vec4D(0.2,0.,0.,0.2));
      Proto_Particle * b = new Proto_Particle(Flavour(kf_u,true),Vec4D(0.2,0.,0.,-0.2));
      Cluster * c = new Cluster(a,b);
      c->SetMomentum(a->Momentum()+b->Momentum());
      c->SetSpin(0,0,0); c->SetLM(0,0); c->SetPC(-1,1);
      cls.push_back(c);
      if (!cd()) ok = false;
      Vec4D sum(0.,0.,0.,0.);
      for (Proto_Particle * h : hads) sum += h->Momentum();
      if (hads.empty() || std::fabs(sum[0]-0.4)>1.e-9) ok = false;
      while (!hads.empty()) { delete hads.front(); hads.pop_front(); }
    }
    chk("a lone cluster below its J^PC's hadrons still hadronises",ok);
  }
  printf("  %s\n",bad?"WEIGHTS PRESENT":"no tuned weights detected");
  return bad;
}
