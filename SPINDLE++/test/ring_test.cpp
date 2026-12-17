#include <set>
#include "SPINDLE++/Formation/Gluon_Ring_Decay.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include "SPINDLE++/Tools/Multiplet_Table.H"
namespace {
  /*!
    One Multiplet_Table, shared as in Spindle.

    A function-local static, initialised on first call, not at namespace scope.
    Multiplet_Table::Init() reads the Multiplet_* parameters through Par(),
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
namespace ATOOLS { Random * ran = new Random(9); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;
// The mock keeps its live Proto_Particles in a static set; every executable
// linking the mock must define it, or the target does not link and the test
// silently never runs.

/*
   Permanent test of the closed-gluon-ring exit.  The LEP toy never makes a ring
   -- its cascade always has quark ends -- so without this the path would have
   no coverage at all, which is how several earlier bugs survived.
*/
int main(){
  Gluon_Ring_Decay rd; rd.Init(&MTab());
  long n2had(0), nhadgam(0), n2gam(0);
  printf("  %8s  %-22s  %-28s  %s\n","M/GeV","outcome","masses","dp");
  for (double M : {0.05,0.10,0.20,0.40,0.60,0.90,1.5,3.0,12.0}) {
    // a boosted two-gluon ring of invariant mass M
    double q(M/2.);
    Proto_Particle g1(Flavour(kf_gluon),Vec4D(q,0.,0., q));
    Proto_Particle g2(Flavour(kf_gluon),Vec4D(q,0.,0.,-q));
    Singlet s; s.push_back(&g1); s.push_back(&g2);
    Vec4D P(s.Momentum());
    std::vector<Flavour> fl; std::vector<Vec4D> p;
    bool ok(rd(&s,fl,p));
    s.clear();
    if (!ok) { printf("  %8.3f  FAILED\n",M); continue; }
    int ngam(0);
    for (const Flavour & f : fl) if (f.Kfcode()==kf_photon) ngam++;
    if (ngam==0) n2had++; else if (ngam==1) nhadgam++; else n2gam++;
    Vec4D tot(0.,0.,0.,0.); for (auto&v:p) tot += v;
    Vec4D d(tot-P);
    char names[64]; snprintf(names,64,"%s + %s",fl[0].Name().c_str(),fl[1].Name().c_str());
    char ms[64]; snprintf(ms,64,"%.4f + %.4f",std::sqrt(Max(p[0].Abs2(),0.)),
                          std::sqrt(Max(p[1].Abs2(),0.)));
    printf("  %8.3f  %-22s  %-28s  %.1e\n",M,names,ms,
           Max(Max(dabs(d[0]),dabs(d[1])),Max(dabs(d[2]),dabs(d[3]))));
  }
  printf("  counters: 2 hadrons %ld, hadron+photon %ld, 2 photons %ld\n",
         n2had,nhadgam,n2gam);
  // the ordering must be monotone in M: photons only where hadrons cannot fit
  if (n2gam!=2 || nhadgam!=1) {
    printf("  UNEXPECTED channel split\n"); return 1;
  }
  printf("  ok\n");
  return 0;
}
