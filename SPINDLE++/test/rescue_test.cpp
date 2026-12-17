/*
   Dead singlets, whose mass is at or below the sum of their partons' masses,
   and what the rescue does with them; every other singlet goes on to
   formation, however light.

   The LEP harness cannot produce these: it makes one 91 GeV singlet per event.
   So they are built here directly -- a flavour-neutral pair, a flavoured pair
   below a pion and one above it -- next to a spectator singlet that carries
   the rest of the event, which is what the transit has to take mass from.
   The stage tests shift every singlet on its own (massification_donors 2),
   so a dead singlet stays dead and reaches the rescue.
*/
#include <string>
#include "SPINDLE++/Formation/Singlet_Mass_Shifter.H"
#include "SPINDLE++/Tools/Mass_Shifter.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Phys/KF_Table.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <set>
namespace ATOOLS { Random * ran = new Random(7); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;

static int g_fail(0);
static void chk(const char * what,bool ok) {
  printf("  %-58s %s\n",what,ok?"ok":"<-- FAILED");
  if (!ok) g_fail++;
}

/*!
  "did this momentum move" is not (a-b).Abs2().

  A four-vector that has moved can differ from the old one by a nearly
  lightlike vector, so the invariant of the difference is small and would read
  "unchanged".  The question is componentwise and the scale is the energy.
*/
static double Moved(const Vec4D & a,const Vec4D & b) {
  double w(0.), sc(std::max(std::fabs(b[0]),1.));
  for (int i=0;i<4;i++) w = std::max(w,std::fabs(a[i]-b[i])/sc);
  return w;
}

static Proto_Particle * P(const Flavour & f,double E,double px,double py,
                          double pz,double m) {
  Proto_Particle * p = new Proto_Particle(f,Vec4D(E,px,py,pz));
  p->SetCurrentMass(m);
  return p;
}

//! a singlet of mass M made of f and fbar, plus a spectator carrying `Espec`
//! a q qbar singlet, the antiquark of flavour fb if one is given
static void Build(Singlet & s,Singlet & spec,const Flavour & f,
                  double M,double mq,double Espec,
                  const Flavour & fb=Flavour(kf_none)) {
  double E(0.5*M), q(sqrt(std::max(E*E-mq*mq,0.)));
  s.push_back(P(f,E, q,0.,0.,mq));
  s.push_back(P(fb.Kfcode()==kf_none ? f.Bar() : fb,E,-q,0.,0.,mq));
  /*!
    The spectator must carry kinetic energy relative to the singlet, not just
    mass: "taking mass from the rest of the event" is converting relative motion
    into mass, so two systems at rest beside each other have nothing to give and
    the rescue correctly refuses.  Here it recoils along -z against the singlet.
  */
  spec.push_back(P(Flavour(kf_u),     0.6*Espec,0.,0.,-0.6*Espec,0.));
  spec.push_back(P(Flavour(kf_u,true),0.4*Espec,0.,0.,-0.4*Espec+0.02,0.));
}

//! the partons of a singlet built on the stack moved into one on the heap,
//! which the stage may delete
static Singlet * OnHeap(Singlet & s) {
  Singlet * h(new Singlet());
  h->splice(h->end(),s);
  return h;
}

int main()
{
  /*!
    The census is switched on here, by the test, because it is off by default
    and a run that did not ask for it must not fill it -- asserted in
    test/massify_test.
  */
  Mass_Shifter       ms; ms.Init();
  std::list<Singlet *> rl;
  std::list<Proto_Particle *> rh;
  Singlet_Mass_Shifter rs(&rl,&rh); rs.Init();

  hadpars->Set("massification_donors",2.);

  printf("\n  --- (1) annihilation, flavour-neutral ---\n");
  {
    Singlet s,spec; Build(s,spec,Flavour(kf_b),1.0,0.6,50.);
    Vec4D before(s.Momentum());
    std::vector<Flavour> fl; std::vector<Vec4D> p;
    chk("a dead flavour-neutral singlet annihilates",
        rs.Method(&s)==Rescue_Method::annihilate);
    chk("it makes exactly two particles",rs.Annihilate(&s,fl,p) && fl.size()==2);
    Vec4D after(0.,0.,0.,0.); for (size_t i=0;i<p.size();i++) after += p[i];
    chk("momentum is conserved by the annihilation itself",
        std::fabs((after-before).Abs2())<1.e-8 && std::fabs(after[0]-before[0])<1.e-8);
  }
  {
    Singlet s,spec; Build(s,spec,Flavour(kf_b),0.2,0.09,50.);
    std::vector<Flavour> fl; std::vector<Vec4D> p;
    rs.Annihilate(&s,fl,p);
    int ngam(0);
    for (const Flavour & f : fl) if (f.Kfcode()==kf_photon) ngam++;
    chk("below 2 m_pi it goes to photons, not pions",ngam==2);
  }

  printf("\n  --- (2) the transit, flavoured, through the stage ---\n");
  {
    //! u dbar at 0.05 GeV, dead, below the pion, and it cannot annihilate
    Singlet s,spec; Build(s,spec,Flavour(kf_u),0.05,0.03,50.,Flavour(kf_d,true));
    chk("a dead flavoured singlet under its hadron gets the transit",
        rs.Method(&s)==Rescue_Method::transit);
    std::list<Singlet *> l; l.push_back(OnHeap(s)); l.push_back(OnHeap(spec));
    Singlet * donor(l.back());
    const Vec4D total(l.front()->Momentum()+donor->Momentum());
    const double mspec(sqrt(std::max(donor->Momentum().Abs2(),0.)));
    std::list<Proto_Particle *> hadrons;
    Singlet_Mass_Shifter stage(&l,&hadrons); stage.Init();
    chk("the stage rescues it",stage() && l.size()==1 && hadrons.size()==1);
    if (hadrons.size()==1) {
      const double mh(sqrt(std::max(hadrons.front()->Momentum().Abs2(),0.)));
      printf("  u dbar at M = 0.05 -> %s, m = %.4f\n",
             hadrons.front()->Flavour().Name().c_str(),mh);
      chk("on the hadron's mass shell",
          std::fabs(mh-hadrons.front()->Flavour().HadMass())<1.e-6);
      const Vec4D after(donor->Momentum()+hadrons.front()->Momentum());
      chk("the event's total momentum is unchanged",
          (after-total).Abs2()<1.e-8 && std::fabs(after[0]-total[0])<1.e-6);
      chk("the donor keeps its mass exactly",
          std::fabs(sqrt(std::max(donor->Momentum().Abs2(),0.))-mspec)<1.e-8);
    }
    for (Proto_Particle * h : hadrons) delete h;
    for (Singlet * x : l) delete x;
  }
  {
    //! nothing to take from: the stage must fail rather than invent mass
    Singlet s,spec; Build(s,spec,Flavour(kf_u),0.05,0.03,0.02,Flavour(kf_d,true));
    std::list<Singlet *> l; l.push_back(OnHeap(s)); l.push_back(OnHeap(spec));
    std::list<Proto_Particle *> hadrons;
    Singlet_Mass_Shifter stage(&l,&hadrons); stage.Init();
    chk("with no mass available anywhere the transit fails",!stage());
    for (Proto_Particle * h : hadrons) delete h;
    for (Singlet * x : l) delete x;
  }

  printf("\n  --- (3) what must not be rescued ---\n");
  {
    Singlet s,spec; Build(s,spec,Flavour(kf_u),5.0,0.0022,50.);
    chk("a heavy singlet gets no method",rs.Method(&s)==Rescue_Method::none);
  }
  {
    //! below the pion but above its partons' masses: formation makes it a
    //! light cluster, and the cluster stage decides
    Singlet s,spec; Build(s,spec,Flavour(kf_u),0.05,0.,50.,Flavour(kf_d,true));
    chk("a live singlet below its hadron gets no method",
        rs.Method(&s)==Rescue_Method::none);
  }

  printf("\n  --- (4) the nearest-singlet donor, through the stage ---\n");
  {
    /*!
      singlet_rescue_donor = 1 takes from one singlet and leaves the others
      untouched; with three singlets "the nearest" and "all others" differ.
    */
    hadpars->Set("singlet_rescue_donor",1.);
    Singlet s,spec; Build(s,spec,Flavour(kf_u),0.05,0.03,50.,Flavour(kf_d,true));
    Singlet far;
    far.push_back(P(Flavour(kf_u),     30.,0., 20.,0.,0.));
    far.push_back(P(Flavour(kf_u,true),30.,0.,-20.,0.,0.));
    std::list<Singlet *> l;
    l.push_back(OnHeap(s)); l.push_back(OnHeap(spec)); l.push_back(OnHeap(far));
    Singlet * sp(*(++l.begin())), * fa(l.back());
    const Vec4D total(l.front()->Momentum()+sp->Momentum()+fa->Momentum());
    const Vec4D spbefore(sp->Momentum()), fabefore(fa->Momentum());
    std::list<Proto_Particle *> hadrons;
    Singlet_Mass_Shifter stage(&l,&hadrons); stage.Init();
    chk("it is rescued",stage() && hadrons.size()==1);
    const bool spmoved(Moved(sp->Momentum(),spbefore)>1.e-10);
    const bool famoved(Moved(fa->Momentum(),fabefore)>1.e-10);
    chk("exactly one other singlet moved",spmoved!=famoved);
    printf("  nearest donor moved: spectator %s, far singlet %s\n",
           spmoved?"yes":"no",famoved?"yes":"no");
    Vec4D after(sp->Momentum()+fa->Momentum());
    for (Proto_Particle * h : hadrons) after += h->Momentum();
    chk("the event's total momentum is unchanged",
        (after-total).Abs2()<1.e-8 && std::fabs(after[0]-total[0])<1.e-6);
    for (Proto_Particle * h : hadrons) delete h;
    for (Singlet * x : l) delete x;
    hadpars->Set("singlet_rescue_donor",0.);
  }

  printf("\n  --- (5) Mass_Shifter::Rebalance, in both directions ---\n");
  {
    //! A at 0.5 GeV against a 20 GeV system B, to 1.2 GeV and to 0.2 GeV
    for (double mA : {1.2,0.2}) {
      Singlet b;
      b.push_back(P(Flavour(kf_u),     12.,0., 9.,-3.,0.));
      b.push_back(P(Flavour(kf_u,true),11.,0.,-8.,-4.,0.));
      std::vector<Proto_Particle *> B(b.begin(),b.end());
      const Vec4D PA(4.,0.,0.,sqrt(16.-0.25)), R(b.Momentum());
      const double MB(sqrt(R.Abs2()));
      Vec4D PAn;
      const bool ok(ms.Rebalance(PA,mA,B,PAn)==Shift_Status::ok);
      const Vec4D after(PAn+b.Momentum()), total(PA+R);
      char tag[64]; snprintf(tag,64,"A from 0.5 to %.1f GeV: ",mA);
      chk((std::string(tag)+"A on its new mass, B keeps its own").c_str(),
          ok && std::fabs(sqrt(std::max(PAn.Abs2(),0.))-mA)<1.e-9 &&
          std::fabs(sqrt(std::max(b.Momentum().Abs2(),0.))-MB)<1.e-9);
      chk((std::string(tag)+"the total momentum is unchanged").c_str(),
          (after-total).Abs2()<1.e-8 && std::fabs(after[0]-total[0])<1.e-9);
    }
  }

  printf("\n  --- (6) a flavoured singlet above its hadron radiates ---\n");
  {
    //! u dbar at 0.5 GeV, dead with constituent-like masses, above the pion
    Singlet s,spec; Build(s,spec,Flavour(kf_u),0.5,0.3,50.,Flavour(kf_d,true));
    const Vec4D before(s.Momentum());
    chk("a dead flavoured singlet above its hadron radiates",
        rs.Method(&s)==Rescue_Method::radiate);
    std::vector<Flavour> fl; std::vector<Vec4D> p;
    const bool ok(rs.Radiate(&s,fl,p));
    chk("it gives a hadron and a photon",
        ok && fl.size()==2 && fl[1].Kfcode()==kf_photon && fl[0].Kfcode()!=kf_photon);
    if (fl.size()==2) {
      const double mh(sqrt(std::max(p[0].Abs2(),0.)));
      printf("  u dbar at M = 0.5 -> %s (m = %.4f) + photon (E = %.4f in the lab)\n",
             fl[0].Name().c_str(),mh,p[1][0]);
      chk("the hadron on its mass shell, the photon massless",
          std::fabs(mh-fl[0].HadMass())<1.e-6 && std::fabs(p[1].Abs2())<1.e-9);
      const Vec4D after(p[0]+p[1]);
      chk("the singlet's momentum is conserved, nothing else touched",
          (after-before).Abs2()<1.e-8 && std::fabs(after[0]-before[0])<1.e-8);
    }
  }

  printf("  %s\n",g_fail?"SOME CHECKS FAILED":"all checks passed");
  return g_fail?1:0;
}
