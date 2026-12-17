/*
   The fission threshold anchor.  Default is the lightest two-hadron threshold
   of the flavour content, not the lightest single hadron: anchoring on the
   single hadron lets fission grind daughters into the regime where only one
   hadron can be made, and the single-hadron rescue becomes a primary channel.
*/
#include "SPINDLE++/Tools/Split_Tools.H"
#include "SPINDLE++/Decays/Cluster_Fission.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Formation_Time.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <set>
#include "SPINDLE++/Tools/Multiplet_Table.H"
namespace ATOOLS { Random * ran = new Random(12); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
// The mock keeps its live Proto_Particles in a static set; every executable
// that links the mock has to define it.  lep_test does, this target did not,
// so fission_test did not link at all and was never run.
using namespace SPINDLE; using namespace ATOOLS;

static int bad = 0;
static void chk(const char * n,bool ok){
  printf("  %-58s %s\n",n,ok?"ok":"<-- FAILED"); if(!ok) bad++;
}
static double crit(Cluster_Fission & f,kf_code a,bool aa,kf_code b,bool ba){
  Proto_Particle p1(Flavour(a,aa),Vec4D(1.,0.,0., 1.));
  Proto_Particle p2(Flavour(b,ba),Vec4D(1.,0.,0.,-1.));
  Cluster cl(&p1,&p2); cl.SetMomentum(Vec4D(2.,0.,0.,0.));
  return f.CriticalMass(&cl);
}
//! the shared splitting tools, as Spindle owns them, built once on the
//! first formation time handed in
static const Split_Tools & Tools(Formation_Time * formation) {
  static Split_Tools tools;
  static bool done(false);
  if (!done) { tools.Init(formation); done = true; }
  return tools;
}

int main(){
  Single_Transitions * st(hadpars->GetSingleTransitions());
  Double_Transitions * dt(hadpars->GetDoubleTransitions());
  // one Formation_Time, shared, as Spindle does
  static Formation_Time g_ft; static bool g_fti(false);
  if (!g_fti) { g_ft.Init(); g_fti = true; }

  // and the pair threshold must exceed the single-hadron threshold everywhere
  {
    Flavour_Pair ud(Flavour(kf_u),Flavour(kf_d,true));
    chk("LightestPair > Lightest for u dbar",
        dt->GetLightestMass(ud) > st->GetLightestMass(ud));
  }

  {
    //! the iso-flagged mesons are the 0++ scalars, the pi0 a pseudoscalar
    hadpars->SetMultipletWeight(MultipletNameOf(9000111),1.);
    Multiplet_Table tab; tab.Init();
    const Hadron_Entry * a0(tab.Entry(Flavour(9000111UL)));
    const Hadron_Entry * pi0(tab.Entry(Flavour(111UL)));
    chk("a_0(980) is classified 0++ (L = 1, S = 1)",
        a0!=NULL && a0->twoJ==0 && a0->L==1 && a0->twoS==2 && a0->P==1 && a0->C==1);
    chk("pi0 stays 0-+ (L = 0, S = 0)",
        pi0!=NULL && pi0->twoJ==0 && pi0->L==0 && pi0->twoS==0 && pi0->P==-1 && pi0->C==1);
    hadpars->SetMultipletWeight(MultipletNameOf(9000111),0.);
  }

  // the critical mass a fixed margin above the lowest pair, for light and
  // heavy content alike
  {
    hadpars->Set("fission_delta",1.);
    Cluster_Fission dlt; dlt.Init();
    const Flavour u(kf_u), db(kf_d,true), cq(kf_c);
    const double low = dt->GetLightestMass(Flavour_Pair(u,db));
    const double clow = dt->GetLightestMass(Flavour_Pair(cq,db));
    const double ml = crit(dlt,kf_u,false,kf_d,true);
    const double mc = crit(dlt,kf_c,false,kf_d,true);
    printf("  m_low + 1 GeV: u dbar %.3f -> %.3f, c dbar %.3f -> %.3f\n",
           low,ml,clow,mc);
    chk("delta: m_crit = m_low + delta, light and heavy",
        std::fabs(ml-low-1.)<1.e-9 && std::fabs(mc-clow-1.)<1.e-9);
    hadpars->Set("fission_delta_heavy",1.5);
    Cluster_Fission dh; dh.Init();
    hadpars->Set("fission_delta_heavy",1.);
    const double mlh = crit(dh,kf_u,false,kf_d,true);
    const double mch = crit(dh,kf_c,false,kf_d,true);
    printf("  heavy margin 1.5 GeV: u dbar -> %.3f, c dbar -> %.3f\n",mlh,mch);
    chk("delta_heavy: c dbar gets the heavy margin, u dbar keeps delta",
        std::fabs(mlh-low-1.)<1.e-9 && std::fabs(mch-clow-1.5)<1.e-9);
  }

  // peeling: a hadron off one end, the remainder above its lightest pair,
  // four-momentum and charge kept; with peel_kt the hadron's pT against the
  // axis has <pT^2> about width^2, times 1 + <u^2> for the two steps
  for (const auto & mode : std::vector<std::pair<double,double> >{
         {0.,0.},{1.,0.},{0.,1.},{1.,1.},{2.,1.},{0.,2.},{2.,2.}}) {
    const double zmode = mode.first, ktmode = mode.second;
    hadpars->Set("peel_z",zmode);
    hadpars->Set("peel_kt",ktmode);
    hadpars->Set("peel_kt_width",0.35);
    Cluster_Fission peel; peel.Init();
    hadpars->Set("peel_z",0.);
    hadpars->Set("peel_kt",0.);
    int npeeled = 0, nbad = 0, ncharge = 0, nthr = 0;
    double pt2 = 0.;
    for (int i=0;i<300;i++) {
      Proto_Particle * a = new Proto_Particle(Flavour(kf_u),
                                              Vec4D(1.5,0.,0.,1.5));
      Proto_Particle * b = new Proto_Particle(Flavour(kf_d,true),
                                              Vec4D(1.5,0.,0.,-1.5));
      a->SetCurrentMass(0.); b->SetCurrentMass(0.);
      Cluster cl(a,b);
      const Vec4D P = cl.Momentum();
      const double q0 = a->Flavour().IntCharge()+b->Flavour().IntCharge();
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!peel.PeelOnce(&cl,out,hadrons)) { delete a; delete b; continue; }
      npeeled++;
      Cluster * r = out.front();
      Proto_Particle * h = hadrons.front();
      const Vec4D dP = P-r->Momentum()-h->Momentum();
      if (Vec3D(dP).Abs()+std::fabs(dP[0])>1.e-9) nbad++;
      const double q1 = h->Flavour().IntCharge()+(*r)[0]->Flavour().IntCharge()+
                        (*r)[1]->Flavour().IntCharge();
      if (std::fabs(q1-q0)>1.e-9) ncharge++;
      const double R = dt->GetLightestMass(OrderedPair((*r)[0]->Flavour(),
                                                       (*r)[1]->Flavour()));
      if (sqrt(Max(r->Momentum().Abs2(),0.))<R-1.e-9) nthr++;
      pt2 += sqr(h->Momentum()[1])+sqr(h->Momentum()[2]);
      delete (*r)[0]; delete (*r)[1]; delete r; delete h;
    }
    pt2 /= Max(double(npeeled),1.);
    printf("  peel_z %.0f, peel_kt %.0f: peeled %d of 300: four-momentum off %d,"
           " charge off %d, remainder below its pair %d, <pT^2> %.3f\n",
           zmode,ktmode,npeeled,nbad,ncharge,nthr,pt2);
    chk("peeling keeps four-momentum and charge, the remainder above its pair",
        npeeled>250 && nbad==0 && ncharge==0 && nthr==0);
    if (ktmode==0.) chk("without peel_kt the hadron moves along the axis",pt2<1.e-18);
    else if (ktmode==1.) chk("with peel_kt 1 <pT^2> is about width^2 (1 + <u^2>)",
                             pt2>0.4*0.1225 && pt2<1.6*0.1225);
    else {
      //! dk^2/(k^2 + w^2) below kmax = 1: <k^2> = (kmax^2 - w^2 L)/L per step,
      //! L = ln((kmax^2 + w^2)/w^2), about 0.29 GeV^2
      const double L = log((1.+0.1225)/0.1225), k2 = (1.-0.1225*L)/L;
      chk("with peel_kt 2 <pT^2> is about <k^2> (1 + <u^2>), below 2 kmax^2",
          pt2>0.4*k2 && pt2<1.6*1.4*k2);
    }
  }

  // peel_end: 0 inside-out, the end with the smaller E/max(m, Lambda)
  // always; 1 either at 50/50; 2 the slow u with gamma_d/(gamma_u + gamma_d),
  // here 8/9 with Lambda = 1
  for (int mode=0;mode<3;mode++) {
    hadpars->Set("peel_end",double(mode));
    Cluster_Fission peel; peel.Init();
    peel.SetEvent(Vec4D(91.2,0.,0.,0.));
    int nslow = 0, ntot = 0;
    for (int i=0;i<200;i++) {
      Proto_Particle * u = new Proto_Particle(Flavour(kf_u),
                                              Vec4D(1.,0.,0.6,0.8));
      Proto_Particle * d = new Proto_Particle(Flavour(kf_d,true),
                                              Vec4D(8.,0.,0.,-8.));
      u->SetCurrentMass(0.); d->SetCurrentMass(0.);
      Cluster cl(u,d);
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!peel.PeelOnce(&cl,out,hadrons)) { delete u; delete d; continue; }
      ntot++;
      Cluster * r = out.front();
      if ((*r)[0]==d || (*r)[1]==d) nslow++;
      delete (*r)[0]; delete (*r)[1]; delete r; delete hadrons.front();
    }
    printf("  peel_end %d, u (1 GeV) dbar (8 GeV): peeled %d times, the slow"
           " u end %d times\n",mode,ntot,nslow);
    const double f = ntot>0 ? double(nslow)/ntot : 0.;
    if (mode==0) chk("inside-out peels the end that hadronises first",
                     ntot>150 && nslow==ntot);
    else if (mode==1) chk("peel_end random peels the slow end about half the time",
                          ntot>150 && f>0.38 && f<0.62);
    else chk("peel_end weighted peels the slow end about 8/9 of the time",
             ntot>150 && f>0.80 && f<0.96);
  }
  hadpars->Set("peel_end",0.);

  // peeling spins: the end's projection s_e, the popped pair opposite along
  // the axis, an S-wave meson's antiquark by |CG|^2 -- a pseudoscalar leaves
  // the daughter at +s_e, a vector at -s_e with 2/3
  {
    Cluster_Fission peel; peel.Init();
    peel.SetEvent(Vec4D(91.2,0.,0.,0.));
    int nps = 0, npsok = 0, nv = 0, nvopp = 0;
    for (int i=0;i<4000;i++) {
      const Vec4D pu(1.,0.,0.6,0.8);
      Proto_Particle * u = new Proto_Particle(Flavour(kf_u),pu);
      Proto_Particle * d = new Proto_Particle(Flavour(kf_d,true),
                                              Vec4D(8.,0.,0.,-8.));
      u->SetCurrentMass(0.); d->SetCurrentMass(0.);
      const Vec3D n = Vec3D(pu)/Vec3D(pu).Abs();
      u->Spin().SetSpinState(1,n);
      Cluster cl(u,d);
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!peel.PeelOnce(&cl,out,hadrons)) { delete u; delete d; continue; }
      Proto_Particle * h = hadrons.front();
      Cluster * r = out.front();
      Proto_Particle * x = (*r)[0]==d ? (*r)[1] : (*r)[0];
      const long kf = labs(long(h->Flavour().Kfcode()));
      if ((kf/10000)%10==0 && !h->Flavour().IsBaryon() &&
          x->Spin().HasHelicity()) {
        const int sx = x->Spin().Helicity()*(x->Spin().Axis()*n>0. ? 1 : -1);
        if (h->Flavour().IntSpin()==0) { nps++; if (sx==1) npsok++; }
        if (h->Flavour().IntSpin()==2) { nv++; if (sx==-1) nvopp++; }
      }
      delete (*r)[0]; delete (*r)[1]; delete r; delete h;
    }
    const double fv = nv ? double(nvopp)/nv : 0.;
    printf("  pseudoscalars %d, daughter at +s_e %d; vectors %d, daughter at"
           " -s_e %.3f (2/3)\n",nps,npsok,nv,fv);
    chk("peeling spins: pseudoscalar daughter at +s_e, vector -s_e at 2/3",
        nps>100 && npsok==nps && nv>100 &&
        std::fabs(fv-2./3.)<4.*sqrt(2./9./nv));
  }

  // the two-step peel off a fast b ubar cluster: the light hadron keeps
  // about the ubar's momentum, so it takes less of the cluster's energy than
  // with the splitting function in the window
  {
    double share[2] = {0.,0.};
    for (int mode=0;mode<2;mode++) {
      hadpars->Set("peel_z",double(mode));
      Cluster_Fission peel; peel.Init();
      hadpars->Set("peel_z",0.);
      int n = 0;
      for (int i=0;i<2000;i++) {
        Proto_Particle * b = new Proto_Particle(Flavour(kf_b),
                                  Vec4D(sqrt(900.+sqr(4.8)),0.,0.,30.));
        Proto_Particle * u = new Proto_Particle(Flavour(kf_u,true),
                                                Vec4D(3.4,2.,0.,2.75));
        b->SetCurrentMass(4.8); u->SetCurrentMass(0.);
        Cluster cl(b,u);
        peel.SetEvent(Vec4D(91.2,0.,0.,0.));
        std::list<Cluster *> out;
        std::list<Proto_Particle *> hadrons;
        if (!peel.PeelOnce(&cl,out,hadrons)) { delete b; delete u; continue; }
        share[mode] += hadrons.front()->Momentum()[0]/cl.Momentum()[0];
        n++;
        Cluster * r = out.front();
        delete (*r)[0]; delete (*r)[1]; delete r; delete hadrons.front();
      }
      share[mode] = n ? share[mode]/n : 0.;
    }
    printf("  b ubar peels: light hadron's energy share %.3f (splitting"
           " function), %.3f (two steps), the ubar's %.3f\n",share[0],share[1],
           3.4/(sqrt(900.+sqr(4.8))+3.4));
    chk("two-step peel: the light hadron takes less than in the window",
        share[1]>0. && share[1]<share[0]);
  }

  printf("  %s\n",bad?"FAILURES":"fission anchor behaves as specified");
  return bad;
}
