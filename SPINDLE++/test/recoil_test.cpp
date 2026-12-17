/*
   The recoil donors: the colourless products of the hadron decay that made
   a blob's partons, which take recoil when the blob alone cannot.

   A lone c ubar singlet from a B decay, below its lightest hadron pair and
   with nothing to recoil against, fails without donors -- in the singlet
   rescue at low mass, in the single-hadron recoil above it.  With the
   decay's pi+ and K- offered as donors it hadronises, and the hadrons and
   the donors' new momenta carry the partons' and donors' total.  Commit
   enters every moved donor into the fragmentation blob, the original as
   incoming and decayed, a copy as outgoing; Uncommit takes that back.
*/
#include "SPINDLE++/Formation/Singlet_Former.H"
#include "SPINDLE++/Formation/Singlet_Mass_Shifter.H"
#include "SPINDLE++/Formation/Gluon_Decayer.H"
#include "SPINDLE++/Formation/Recoil_Donors.H"
#include "SPINDLE++/Decays/Cluster_Decays.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "ATOOLS/Phys/Blob.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include <cstdio>
namespace ATOOLS { Random * ran = new Random(20261210); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;

static int g_fail(0);
static void chk(const char * what,bool ok) {
  printf("  %-62s %s\n",what,ok?"ok":"<-- FAILED");
  if (!ok) g_fail++;
}

static double Off(const Vec4D & a,const Vec4D & b) {
  return dabs(a[0]-b[0])+dabs(a[1]-b[1])+dabs(a[2]-b[2])+dabs(a[3]-b[3]);
}

//! the stages of a blob's formation and decays, as Spindle runs them
struct Stages {
  Multiplet_Table table;
  Formation_Time ft;
  Parton_Translator tr;
  std::list<Singlet *> singlets;
  Cluster_List clusters;
  std::list<Proto_Particle *> hadrons;
  Singlet_Former former;
  Singlet_Mass_Shifter shifter;
  Split_Tools tools;
  Gluon_Decayer decayer;
  Cluster_Decays decays;
  Stages() : tr(&ft), former(&singlets,&tr), shifter(&singlets,&hadrons),
             decayer(&clusters), decays(&clusters,&hadrons) {
    table.Init(); ft.Init(); tr.Init(); former.Init(); shifter.Init();
    tools.Init(&ft); decayer.Init(tools); Angular_Momentum::Init();
    decays.Init(&table);
  }
  bool Run(Blob * blob) {
    return former(blob) && shifter() && decayer(&singlets) && decays();
  }
  void Clear() {
    for (Proto_Particle * x : hadrons) delete x;
    hadrons.clear();
    for (Singlet * x : singlets) delete x;
    singlets.clear();
    Cluster::DeleteAll(clusters);
  }
};

/*!
  B+ -> c ubar pi+ K-: the hadron decay's blob, and the fragmentation blob
  of its two partons at invariant mass M.
*/
struct Event {
  Particle * B, * c, * u, * pi, * K;
  Blob decay, frag;
  Event(const double & M) {
    const double pz = 0.3;
    c  = new Particle(-1,Flavour(kf_c),Vec4D(sqrt(M*M/4+pz*pz),0.,0.,pz));
    u  = new Particle(-1,Flavour(kf_u).Bar(),Vec4D(sqrt(M*M/4+pz*pz),0.,0.,-pz));
    c->SetFlow(1,501); u->SetFlow(2,501);
    pi = new Particle(-1,Flavour(kf_pi_plus),Vec4D(sqrt(0.6*0.6+0.13957*0.13957),0.6,0.,0.));
    K  = new Particle(-1,Flavour(static_cast<kf_code>(321),true),Vec4D(sqrt(0.7*0.7+0.493677*0.493677),-0.2,0.67,0.));
    pi->SetStatus(part_status::active); K->SetStatus(part_status::active);
    B  = new Particle(-1,Flavour(static_cast<kf_code>(521)),c->Momentum()+u->Momentum()+
                                            pi->Momentum()+K->Momentum());
    decay.SetType(btp::Hadron_Decay);
    decay.AddToInParticles(B);
    for (Particle * p : {c,u,pi,K}) decay.AddToOutParticles(p);
    frag.SetType(btp::Fragmentation);
    frag.AddToInParticles(c); frag.AddToInParticles(u);
  }
  ~Event() {
    frag.DeleteOutParticles();
    for (Particle * p : {B,c,u,pi,K}) delete p;
  }
};

int main() {
  printf("\n=== SPINDLE++ recoil donors from the parent hadron decay ===\n\n");
  Spindle_Analysis::Instance().Init(false);
  Stages st;
  Recoil_Donors donors;
  st.shifter.SetRecoilDonors(donors.Donors());
  st.decays.SetRecoilDonors(donors.Donors());
  for (double M : {1.25,1.70}) {
    int nwithout = 0, nwith = 0, nbal = 0;
    bool commit = true;
    for (int i=0;i<20;i++) {
      Event ev(M);
      donors.Reset();
      if (st.Run(&ev.frag)) nwithout++;
      st.Clear();
      donors.Collect(&ev.frag);
      if (donors.Donors()->size()!=2) commit = false;
      const Vec4D before = ev.c->Momentum()+ev.u->Momentum()+
                           ev.pi->Momentum()+ev.K->Momentum();
      if (st.Run(&ev.frag)) {
        nwith++;
        Vec4D after(0.,0.,0.,0.);
        for (Proto_Particle * h : st.hadrons) after += h->Momentum();
        for (Proto_Particle * d : *donors.Donors()) after += d->Momentum();
        if (Off(before,after)<1.e-6*before[0]) nbal++;
        const size_t n = donors.Commit(&ev.frag);
        bool ok = n>0 && ev.frag.NInP()==2+n && ev.frag.NOutP()==n;
        for (Particle * p : ev.frag.GetOutParticles())
          ok = ok && p->ProductionBlob()==&ev.frag && p->DecayBlob()==NULL;
        for (Particle * p : {ev.pi,ev.K})
          if (p->DecayBlob()==&ev.frag) ok = ok && p->Status()==part_status::decayed;
        donors.Uncommit(&ev.frag);
        ok = ok && ev.frag.NInP()==2 && ev.pi->DecayBlob()==NULL &&
             ev.K->DecayBlob()==NULL && ev.pi->Status()==part_status::active &&
             ev.K->Status()==part_status::active;
        commit = commit && ok;
      }
      st.Clear();
    }
    printf("  c ubar at %.2f GeV: %d of 20 without donors, %d of 20 with\n",M,nwithout,nwith);
    char buf[128];
    snprintf(buf,sizeof(buf),"c ubar at %.2f GeV: hadronises with the decay's donors",M);
    chk(buf,nwith==20);
    chk("  four-momentum of partons and donors conserved",nbal==nwith);
    chk("  the moved donors enter the blob and leave it again",commit);
  }
  printf("\n  %d failed\n",g_fail);
  return g_fail ? 1 : 0;
}
