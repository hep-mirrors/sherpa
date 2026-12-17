/*
   The decays C -> h C' of clusters above their critical mass.  The critical
   mass is anchored on the lightest two hadrons of the content, not the
   lightest single hadron, so that C' never lands where only one hadron can
   be made.  Then the decay itself: four-momentum, charge and the floor of C',
   the hadron's pT with decay_kt and its mass scaling, the end chosen by
   decay_end, the spins, and the two-step z.
*/
#include "SPINDLE++/Decays/Cluster_To_Hadron_Cluster.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "ATOOLS/Math/Poincare.H"
#include "SPINDLE++/Tools/Double_Transitions.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Formation_Time.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <set>
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Cluster_Spin.H"
namespace ATOOLS { Random * ran = new Random(12); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
// The mock keeps its live Proto_Particles in a static set; every executable
// that links the mock has to define it.
using namespace SPINDLE; using namespace ATOOLS;

static int bad = 0;
static void chk(const char * n,bool ok){
  printf("  %-58s %s\n",n,ok?"ok":"<-- FAILED"); if(!ok) bad++;
}
static double crit(Cluster_To_Hadron_Cluster & f,kf_code a,bool aa,kf_code b,bool ba){
  Proto_Particle p1(Flavour(a,aa),Vec4D(1.,0.,0., 1.));
  Proto_Particle p2(Flavour(b,ba),Vec4D(1.,0.,0.,-1.));
  Cluster cl(&p1,&p2); cl.SetMomentum(Vec4D(2.,0.,0.,0.));
  return f.CriticalMass(&cl);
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
    hadpars->SetMultipletWeight(Multiplet_Table::MultipletNameOf(9000111),1.);
    Multiplet_Table tab; tab.Init();
    const Hadron_Entry * a0(tab.Entry(Flavour(9000111UL)));
    const Hadron_Entry * pi0(tab.Entry(Flavour(111UL)));
    chk("a_0(980) is classified 0++ (L = 1, S = 1)",
        a0!=NULL && a0->twoJ==0 && a0->L==1 && a0->twoS==2 && a0->P==1 && a0->C==1);
    chk("pi0 stays 0-+ (L = 0, S = 0)",
        pi0!=NULL && pi0->twoJ==0 && pi0->L==0 && pi0->twoS==0 && pi0->P==-1 && pi0->C==1);
    hadpars->SetMultipletWeight(Multiplet_Table::MultipletNameOf(9000111),0.);
  }

  // the critical mass a fixed margin above the lowest pair, for light and
  // heavy content alike
  {
    hadpars->Set("decay_delta",1.);
    Cluster_To_Hadron_Cluster dlt; dlt.Init();
    const Flavour u(kf_u), db(kf_d,true), cq(kf_c);
    const double low = dt->GetLightestMass(Flavour_Pair(u,db));
    const double clow = dt->GetLightestMass(Flavour_Pair(cq,db));
    const double ml = crit(dlt,kf_u,false,kf_d,true);
    const double mc = crit(dlt,kf_c,false,kf_d,true);
    printf("  m_low + 1 GeV: u dbar %.3f -> %.3f, c dbar %.3f -> %.3f\n",
           low,ml,clow,mc);
    chk("delta: m_crit = m_low + delta, light and heavy",
        std::fabs(ml-low-1.)<1.e-9 && std::fabs(mc-clow-1.)<1.e-9);
    hadpars->Set("decay_delta_heavy",1.5);
    Cluster_To_Hadron_Cluster dh; dh.Init();
    hadpars->Set("decay_delta_heavy",1.);
    const double mlh = crit(dh,kf_u,false,kf_d,true);
    const double mch = crit(dh,kf_c,false,kf_d,true);
    printf("  heavy margin 1.5 GeV: u dbar -> %.3f, c dbar -> %.3f\n",mlh,mch);
    chk("delta_heavy: c dbar gets the heavy margin, u dbar keeps delta",
        std::fabs(mlh-low-1.)<1.e-9 && std::fabs(mch-clow-1.5)<1.e-9);
  }

  // C -> h C': a hadron from one end, C' above its lightest pair,
  // four-momentum and charge kept; with decay_kt the hadron's pT against the
  // axis has <pT^2> about width^2, times 1 + <u^2> for the two steps
  for (const auto & mode : std::vector<std::pair<double,double> >{
         {0.,0.},{1.,0.},{0.,1.},{1.,1.},{2.,1.},{0.,2.},{2.,2.}}) {
    const double zmode = mode.first, ktmode = mode.second;
    hadpars->Set("decay_z",zmode);
    hadpars->Set("decay_kt",ktmode);
    hadpars->Set("decay_kt_width",0.35);
    Cluster_To_Hadron_Cluster dec; dec.Init();
    hadpars->Set("decay_z",0.);
    hadpars->Set("decay_kt",0.);
    int ndecayed = 0, nbad = 0, ncharge = 0, nthr = 0;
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
      if (!dec.DecayOnce(&cl,out,hadrons)) { delete a; delete b; continue; }
      ndecayed++;
      Cluster * r = out.front();
      Proto_Particle * h = hadrons.front();
      const Vec4D dP = P-r->Momentum()-h->Momentum();
      if (Vec3D(dP).Abs()+std::fabs(dP[0])>1.e-9) nbad++;
      const double q1 = h->Flavour().IntCharge()+(*r)[0]->Flavour().IntCharge()+
                        (*r)[1]->Flavour().IntCharge();
      if (std::fabs(q1-q0)>1.e-9) ncharge++;
      const double R = dt->GetLightestMass(Flavour_Tools::OrderedPair((*r)[0]->Flavour(),
                                                       (*r)[1]->Flavour()));
      if (sqrt(Max(r->Momentum().Abs2(),0.))<R-1.e-9) nthr++;
      pt2 += sqr(h->Momentum()[1])+sqr(h->Momentum()[2]);
      delete (*r)[0]; delete (*r)[1]; delete r; delete h;
    }
    pt2 /= Max(double(ndecayed),1.);
    printf("  decay_z %.0f, decay_kt %.0f: decayed %d of 300: four-momentum off %d,"
           " charge off %d, C' below its pair %d, <pT^2> %.3f\n",
           zmode,ktmode,ndecayed,nbad,ncharge,nthr,pt2);
    chk("C -> h C' keeps four-momentum and charge, C' above its pair",
        ndecayed>250 && nbad==0 && ncharge==0 && nthr==0);
    if (ktmode==0.) chk("without decay_kt the hadron moves along the axis",pt2<1.e-18);
    else if (ktmode==1.) chk("with decay_kt 1 <pT^2> is about width^2 (1 + <u^2>)",
                             pt2>0.4*0.1225 && pt2<1.6*0.1225);
    else {
      //! dk^2/(k^2 + w^2) below kmax = 1: <k^2> = (kmax^2 - w^2 L)/L per step,
      //! L = ln((kmax^2 + w^2)/w^2), about 0.29 GeV^2
      const double L = log((1.+0.1225)/0.1225), k2 = (1.-0.1225*L)/L;
      chk("with decay_kt 2 <pT^2> is about <k^2> (1 + <u^2>), below 2 kmax^2",
          pt2>0.4*k2 && pt2<1.6*1.4*k2);
    }
  }

  // decay_end: 0 inside-out, the end with the smaller E/max(m, Lambda)
  // always; 1 either at 50/50; 2 the slow u with gamma_d/(gamma_u + gamma_d),
  // here 8/9 with Lambda = 1
  for (int mode=0;mode<3;mode++) {
    hadpars->Set("decay_end",double(mode));
    Cluster_To_Hadron_Cluster dec; dec.Init();
    dec.SetEvent(Vec4D(91.2,0.,0.,0.));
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
      if (!dec.DecayOnce(&cl,out,hadrons)) { delete u; delete d; continue; }
      ntot++;
      Cluster * r = out.front();
      if ((*r)[0]==d || (*r)[1]==d) nslow++;
      delete (*r)[0]; delete (*r)[1]; delete r; delete hadrons.front();
    }
    printf("  decay_end %d, u (1 GeV) dbar (8 GeV): decayed %d times, the slow"
           " u end %d times\n",mode,ntot,nslow);
    const double f = ntot>0 ? double(nslow)/ntot : 0.;
    if (mode==0) chk("inside-out decays from the end that hadronises first",
                     ntot>150 && nslow==ntot);
    else if (mode==1) chk("decay_end random takes the slow end about half the time",
                          ntot>150 && f>0.38 && f<0.62);
    else chk("decay_end weighted takes the slow end about 8/9 of the time",
             ntot>150 && f>0.80 && f<0.96);
  }
  hadpars->Set("decay_end",0.);

  // decay_end 3: random for light ends, as above; weighted if an end is
  // heavy, here a c of gamma = 2 against a dbar of gamma = 8, so the c end
  // goes into the hadron about 8/10 of the time
  for (int heavy=0;heavy<2;heavy++) {
    hadpars->Set("decay_end",3.);
    Cluster_To_Hadron_Cluster dec; dec.Init();
    dec.SetEvent(Vec4D(91.2,0.,0.,0.));
    int nslow = 0, ntot = 0;
    for (int i=0;i<300;i++) {
      const double mq = heavy ? 1.5 : 0., E = heavy ? 3. : 1.;
      const double p = sqrt(E*E-mq*mq);
      Proto_Particle * u = new Proto_Particle(Flavour(heavy ? kf_c : kf_u),
                                              Vec4D(E,0.,0.6*p,0.8*p));
      Proto_Particle * d = new Proto_Particle(Flavour(kf_d,true),
                                              Vec4D(8.,0.,0.,-8.));
      u->SetCurrentMass(mq); d->SetCurrentMass(0.);
      Cluster cl(u,d);
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!dec.DecayOnce(&cl,out,hadrons)) { delete u; delete d; continue; }
      ntot++;
      Cluster * r = out.front();
      if ((*r)[0]==d || (*r)[1]==d) nslow++;
      delete (*r)[0]; delete (*r)[1]; delete r; delete hadrons.front();
    }
    const double f = ntot>0 ? double(nslow)/ntot : 0.;
    printf("  decay_end 3, %s end against dbar (8 GeV): decayed %d times, the"
           " slow end %d times\n",heavy ? "c" : "u",ntot,nslow);
    if (heavy) chk("decay_end mixed weighs the ends of a heavy cluster",
                   ntot>200 && f>0.70 && f<0.90);
    else chk("decay_end mixed takes either end of a light cluster at 50/50",
             ntot>200 && f>0.38 && f<0.62);
  }
  hadpars->Set("decay_end",0.);

  // decay_kt_scaling 1: width and maximum times sqrt(M/M_0); a 3 GeV cluster
  // with M_0 = 2 has <pT^2> 1.5 times the fixed one
  {
    double pt2[2] = {0.,0.};
    for (int scaled=0;scaled<2;scaled++) {
      hadpars->Set("decay_kt",1.);
      hadpars->Set("decay_kt_width",0.35);
      hadpars->Set("decay_kt_scaling",double(scaled));
      hadpars->Set("decay_kt_m0",2.);
      Cluster_To_Hadron_Cluster dec; dec.Init();
      int n = 0;
      for (int i=0;i<2000;i++) {
        Proto_Particle * a = new Proto_Particle(Flavour(kf_u),Vec4D(1.5,0.,0.,1.5));
        Proto_Particle * b = new Proto_Particle(Flavour(kf_d,true),Vec4D(1.5,0.,0.,-1.5));
        a->SetCurrentMass(0.); b->SetCurrentMass(0.);
        Cluster cl(a,b);
        std::list<Cluster *> out;
        std::list<Proto_Particle *> hadrons;
        if (!dec.DecayOnce(&cl,out,hadrons)) { delete a; delete b; continue; }
        n++;
        Proto_Particle * h = hadrons.front();
        pt2[scaled] += sqr(h->Momentum()[1])+sqr(h->Momentum()[2]);
        Cluster * r = out.front();
        delete (*r)[0]; delete (*r)[1]; delete r; delete h;
      }
      pt2[scaled] /= Max(double(n),1.);
    }
    hadpars->Set("decay_kt",0.);
    hadpars->Set("decay_kt_scaling",0.);
    const double ratio = pt2[1]/Max(pt2[0],1.e-12);
    printf("  decay_kt_scaling, 3 GeV cluster: <pT^2> %.3f fixed, %.3f scaled,"
           " ratio %.2f\n",pt2[0],pt2[1],ratio);
    chk("decay_kt_scaling multiplies <pT^2> by M/M_0",ratio>1.3 && ratio<1.7);
  }

  // the spins: the end's projection s_e, the popped pair opposite along
  // the axis, an S-wave meson's antiquark by |CG|^2 -- a pseudoscalar leaves
  // the daughter at +s_e, a vector at -s_e with 2/3
  {
    Cluster_To_Hadron_Cluster dec; dec.Init();
    dec.SetEvent(Vec4D(91.2,0.,0.,0.));
    int nps = 0, npsok = 0, nv = 0, nvopp = 0;
    for (int i=0;i<4000;i++) {
      const Vec4D pu(1.,0.,0.6,0.8);
      Proto_Particle * u = new Proto_Particle(Flavour(kf_u),pu);
      Proto_Particle * d = new Proto_Particle(Flavour(kf_d,true),
                                              Vec4D(8.,0.,0.,-8.));
      u->SetCurrentMass(0.); d->SetCurrentMass(0.);
      const Vec3D n = Vec3D(pu)/Vec3D(pu).Abs();
      u->Spin().SetSpinState(1,n);
      // u, the end, is deleted by the decay
      const Vec4D P = u->Momentum()+d->Momentum();
      Vec4D uc = u->Momentum(); Poincare(P).Boost(uc);
      Cluster cl(u,d);
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!dec.DecayOnce(&cl,out,hadrons)) { delete u; delete d; continue; }
      Proto_Particle * h = hadrons.front();
      Cluster * r = out.front();
      Proto_Particle * x = (*r)[0]==d ? (*r)[1] : (*r)[0];
      const long kf = labs(long(h->Flavour().Kfcode()));
      if ((kf/10000)%10==0 && !h->Flavour().IsBaryon() &&
          x->Spin().HasHelicity()) {
        // the pair's axis: u's direction in the cluster's rest frame,
        // carried to x's canonical frame
        const Vec3D nx = Spin_Transport::FromFrame(Vec3D(uc)/Vec3D(uc).Abs(),
                                                   x->Momentum(),P);
        const int sx = x->Spin().Helicity()*(x->Spin().Axis()*nx>0. ? 1 : -1);
        if (h->Flavour().IntSpin()==0) { nps++; if (sx==1) npsok++; }
        if (h->Flavour().IntSpin()==2) { nv++; if (sx==-1) nvopp++; }
      }
      delete (*r)[0]; delete (*r)[1]; delete r; delete h;
    }
    const double fv = nv ? double(nvopp)/nv : 0.;
    printf("  pseudoscalars %d, daughter at +s_e %d; vectors %d, daughter at"
           " -s_e %.3f (2/3)\n",nps,npsok,nv,fv);
    chk("spins: pseudoscalar daughter at +s_e, vector -s_e at 2/3",
        nps>100 && npsok==nps && nv>100 &&
        std::fabs(fv-2./3.)<4.*sqrt(2./9./nv));
  }

  // the two-step z for a fast b ubar cluster: the light hadron keeps
  // about the ubar's momentum, so it takes less of the cluster's energy than
  // with the splitting function in the window
  {
    double share[2] = {0.,0.};
    for (int mode=0;mode<2;mode++) {
      hadpars->Set("decay_z",double(mode));
      Cluster_To_Hadron_Cluster dec; dec.Init();
      hadpars->Set("decay_z",0.);
      int n = 0;
      for (int i=0;i<2000;i++) {
        Proto_Particle * b = new Proto_Particle(Flavour(kf_b),
                                  Vec4D(sqrt(900.+sqr(4.8)),0.,0.,30.));
        Proto_Particle * u = new Proto_Particle(Flavour(kf_u,true),
                                                Vec4D(3.4,2.,0.,2.75));
        b->SetCurrentMass(4.8); u->SetCurrentMass(0.);
        Cluster cl(b,u);
        dec.SetEvent(Vec4D(91.2,0.,0.,0.));
        std::list<Cluster *> out;
        std::list<Proto_Particle *> hadrons;
        if (!dec.DecayOnce(&cl,out,hadrons)) { delete b; delete u; continue; }
        share[mode] += hadrons.front()->Momentum()[0]/cl.Momentum()[0];
        n++;
        Cluster * r = out.front();
        delete (*r)[0]; delete (*r)[1]; delete r; delete hadrons.front();
      }
      share[mode] = n ? share[mode]/n : 0.;
    }
    printf("  b ubar decays: light hadron's energy share %.3f (splitting"
           " function), %.3f (two steps), the ubar's %.3f\n",share[0],share[1],
           3.4/(sqrt(900.+sqr(4.8))+3.4));
    chk("two-step z: the light hadron takes less than in the window",
        share[1]>0. && share[1]<share[0]);
  }

  // C' takes its J from its own geometry: l' and S' couple to it
  {
    Cluster_Spin spin; spin.Init();
    Cluster_To_Hadron_Cluster dec; dec.Init();
    dec.SetEvent(Vec4D(91.2,0.,0.,0.));
    int n = 0, nok = 0;
    for (int i=0;i<2000;i++) {
      Proto_Particle * a = new Proto_Particle(Flavour(kf_u),Vec4D(sqrt(2.25+0.09),0.,0.,1.5));
      Proto_Particle * b = new Proto_Particle(Flavour(kf_d,true),Vec4D(sqrt(2.25+0.09),0.,0.,-1.5));
      a->SetCurrentMass(0.3); b->SetCurrentMass(0.3);
      a->SetPosition(Vec4D(0.,1.5,0.,0.)); b->SetPosition(Vec4D(0.,0.,0.,0.));
      Cluster cl(a,b);
      spin(&cl);
      std::list<Cluster *> out;
      std::list<Proto_Particle *> hadrons;
      if (!dec.DecayOnce(&cl,out,hadrons)) { delete a; delete b; continue; }
      Cluster * r = out.front();
      const int J = r->TwoJ(), L2 = 2*int(r->L()), S2 = r->TwoS();
      n++;
      if (J>=abs(L2-S2) && J<=L2+S2 && int(r->Amplitudes().size())==J+1) nok++;
      delete (*r)[0]; delete (*r)[1]; delete r; delete hadrons.front();
    }
    printf("  C' spin: %d decays, %d with J' from its own l' and S'\n",n,nok);
    chk("C -> h C': C' takes J from its own l' and S'",n>1000 && nok==n);
  }

  printf("  %s\n",bad?"FAILURES":"decays into a hadron and a cluster behave as specified");
  return bad;
}
