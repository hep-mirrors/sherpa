/*
   Where a blob comes from: a decay's partons, through a shower blob, are
   traced to the decaying hadron (Singlet_Former::DecayingHadron) and the
   hard process to none; the source classes; and a blob from a b decay fills
   both a histogram and its _decb twin, the hard process the histogram alone,
   with the parton-level histograms filled from the former.
*/
#include "SPINDLE++/Formation/Singlet_Former.H"
#include "SPINDLE++/Formation/Parton_Translator.H"
#include "SPINDLE++/Tools/Formation_Time.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Phys/Blob.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <fstream>
#include <string>

namespace ATOOLS { Random * ran = new Random(3); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE; using namespace ATOOLS;

static int bad = 0;
static void chk(const char * n,bool ok) {
  printf("  %-62s %s\n",n,ok?"ok":"<-- FAILED"); if (!ok) bad++;
}

//! the entries a written histogram reports in its first line
static double Entries(const std::string & name) {
  std::ifstream in("Spindle_Analysis/"+name+".dat");
  std::string hash, nm, word; double n = -1.;
  in>>hash>>nm>>word>>n;
  return n;
}

/*!
  A u ubar pair, each quark carrying the colour line of the other, as a
  decay's shower hands it over: produced by a shower blob whose incoming
  partons the decay of a hadron kf made (kf 0: no decay above the shower).
*/
struct Chain {
  Blob decay, shower, frag;
  std::vector<Particle *> parts;
  Chain(const long & kf) {
    decay.SetType(kf!=0 ? btp::Hadron_Decay : btp::Fragmentation);
    Particle * had = new Particle(Flavour(kf!=0 ? static_cast<kf_code>(kf) : static_cast<kf_code>(kf_photon)),
                                  Vec4D(6.,0.,0.,3.));
    decay.AddToInParticles(had); parts.push_back(had);
    Particle * sin = new Particle(Flavour(kf_u),Vec4D(3.,0.,0.,3.));
    sin->SetProductionBlob(&decay); shower.AddToInParticles(sin);
    parts.push_back(sin);
    const Vec4D mom[2] = {Vec4D(2.,0.3,0.,1.9),Vec4D(2.,-0.3,0.,-1.6)};
    for (int i=0;i<2;i++) {
      Particle * p = new Particle(-1,Flavour(kf_u,i==1),mom[i]);
      p->SetFlow(1,i==0 ? 501 : 0); p->SetFlow(2,i==1 ? 501 : 0);
      p->SetTProd(i==0 ? 1.5 : 0.);
      p->SetXProd(Vec4D(0.,1.e-13*i,0.,0.));
      p->SetProductionBlob(&shower);
      frag.AddToInParticles(p); parts.push_back(p);
    }
  }
  ~Chain() { for (Particle * p : parts) delete p; }
};

int main() {
  Chain fromB(521), fromD(421), hard(0);
  printf("  traced: B chain %ld, D chain %ld, hard %ld\n",
         Singlet_Former::DecayingHadron(&fromB.frag),
         Singlet_Former::DecayingHadron(&fromD.frag),
         Singlet_Former::DecayingHadron(&hard.frag));
  chk("a decay's blob is traced through its shower to the hadron",
      Singlet_Former::DecayingHadron(&fromB.frag)==521 &&
      Singlet_Former::DecayingHadron(&fromD.frag)==421);
  chk("the hard process traces to none",
      Singlet_Former::DecayingHadron(&hard.frag)==0);
  typedef Spindle_Analysis::Source S;
  chk("sources: B and Lambda_b b, D and Lambda_c c, K other, 0 hard",
      Spindle_Analysis::SourceOf(521)==S::b_decay &&
      Spindle_Analysis::SourceOf(5122)==S::b_decay &&
      Spindle_Analysis::SourceOf(421)==S::c_decay &&
      Spindle_Analysis::SourceOf(4122)==S::c_decay &&
      Spindle_Analysis::SourceOf(321)==S::other_decay &&
      Spindle_Analysis::SourceOf(0)==S::hard);
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  ana.Init(true);
  Formation_Time ft; ft.Init();
  Parton_Translator tr(&ft); tr.Init();
  for (Chain * c : {&fromB,&hard}) {
    std::list<Singlet *> sl;
    Singlet_Former sf(&sl,&tr); sf.Init();
    sf(&c->frag);
    for (Singlet * s : sl) delete s;
  }
  ana.Fill("M_primary",1.);
  ana.Write();
  printf("  source %g, blob_mass %g / _decb %g, parton_log_dx %g / _decb %g,"
         " M_primary %g / _decb %g / _decc %g\n",Entries("source"),
         Entries("blob_mass"),Entries("blob_mass_decb"),Entries("parton_log_dx"),
         Entries("parton_log_dx_decb"),Entries("M_primary"),
         Entries("M_primary_decb"),Entries("M_primary_decc"));
  chk("one source entry per blob",Entries("source")==2.);
  chk("blob and parton histograms: both blobs, the B blob in its twin",
      Entries("blob_mass")==2. && Entries("blob_mass_decb")==1. &&
      Entries("parton_log_dx")==4. && Entries("parton_log_dx_decb")==2. &&
      Entries("parton_log_tprod_decb")==2.);
  chk("the source holds until the next blob: hard fills no twin",
      Entries("M_primary")==1. && Entries("M_primary_decb")==0. &&
      Entries("M_primary_decc")==0.);
  printf(bad ? "\n  %d FAILED\n" : "\n  all ok\n",bad);
  return bad ? 1 : 0;
}
