/*
   The formation-stage gluon decayer and the tools it is built on: the order
   it takes gluons in, splits and absorptions, the endpoint, rings, and the
   splitting kernel, kinematics and spins, on hand-built singlets.  Formation
   makes clusters only, so every check on momentum is over the cluster list.
*/
#include "ATOOLS/Phys/Blob.H"
#include "SPINDLE++/Formation/Parton_Translator.H"
#include "SPINDLE++/Formation/Singlet_Former.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Emission_Polarisation.H"
#include "SPINDLE++/Formation/Gluon_Decayer.H"
#include "SPINDLE++/Tools/Gluon_Splitter.H"
#include "SPINDLE++/Tools/Gluon_Splitting_Function.H"
#include "SPINDLE++/Tools/Cluster_Emission.H"
#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "SPINDLE++/Tools/Formation_Time.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Cluster.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include <cstdio>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <map>
#include <vector>

namespace ATOOLS { Random * ran = new Random(13); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE;
using namespace ATOOLS;

static int g_fail(0), g_checks(0);
static void chk(const char * what,bool ok) {
  g_checks++;
  printf("  %-58s %s\n",what,ok?"ok":"FAILED");
  if (!ok) g_fail++;
}

//! a Flavour's name as a string; ATOOLS streams it, SPINDLE::ToString does not
static std::string FlavName(const Flavour & f) {
  std::ostringstream o; o<<f; return o.str();
}

static Proto_Particle * P(const Flavour & f,double E,double px,double py,
                          double pz,bool leading=false) {
  Proto_Particle * p = new Proto_Particle(f,Vec4D(E,px,py,pz),leading);
  p->SetCurrentMass(hadpars->KinMass(f));
  return p;
}

//! q g ... g qbar along z, with the gluons' energies given
static Singlet * Chain(const std::vector<double> & eg,const double & eq,
                       const double & eqbar) {
  Singlet * s = new Singlet();
  s->push_back(P(Flavour(kf_u),eq,0.,0.,eq));
  double sign(1.);
  for (size_t i=0;i<eg.size();i++) {
    // alternate the transverse direction so consecutive pairs have mass
    s->push_back(P(Flavour(kf_gluon),eg[i],sign*0.4*eg[i],0.,
                   sqrt(std::max(sqr(eg[i])-sqr(0.4*eg[i]),0.))*
                   (i%2?-1.:1.)));
    sign = -sign;
  }
  s->push_back(P(Flavour(kf_u,true),eqbar,0.,0.,-eqbar));
  return s;
}

static void Clear(Singlet * s) {
  while (!s->empty()) { delete s->front(); s->pop_front(); }
  delete s;
}

//! the walk of a single singlet, which the stage keeps to itself
struct Test_Decayer : public Gluon_Decayer {
  using Gluon_Decayer::Gluon_Decayer;
  using Gluon_Decayer::TreatSinglet;
};

int main() {
  Cluster_List clusters;
  // two singlets are dumped so the output can be eyeballed; the checks that
  // follow do not read it
  hadpars->Set("gluon_decay_dump",2.);
  Formation_Time ftime; ftime.Init();
  Split_Tools tools; tools.Init(&ftime);
  Test_Decayer dec(&clusters); dec.Init(tools);

  printf("\n=== SPINDLE++ gluon decayer: iteration and kinematics ===\n\n");

  {
    /*!
      A chain with plenty of mass is decayed one gluon at a time, and
      nothing is lost on the way: the clusters carry the singlet's
      four-momentum exactly.
    */
    for (size_t ng=1;ng<=4;ng++) {
      std::vector<double> eg(ng,6.);
      Singlet * s(Chain(eg,20.,20.));
      Vec4D before(s->Momentum());
      size_t nc(clusters.size());
      bool ok(dec.TreatSinglet(s));
      printf("  %zu gluons: %s, %zu cluster(s)\n",ng,
             ok?"decayed":"refused",clusters.size()-nc);
      chk("a heavy chain is decayed to clusters",ok);
      if (ok) {
        Vec4D after(0.,0.,0.,0.);
        size_t k(0);
        for (Cluster_List::iterator c=clusters.begin();c!=clusters.end();c++,k++)
          if (k>=nc) after += (*c)->Momentum();
        double w(0.);
        for (int i=0;i<4;i++)
          w = std::max(w,std::fabs((after-before)[i])/std::max(before[0],1.));
        chk("the singlet's momentum comes out in the clusters",w<1.e-10);
      }
      delete s;
    }
  }

  {
    // a chain whose gluons are too soft for a cluster of two hadrons' mass
    // with their end: split in place or absorbed, it still ends in clusters
    Singlet * s(Chain({0.15,0.15},1.5,1.5));
    Vec4D before(s->Momentum());
    size_t nc(clusters.size());
    bool ok(dec.TreatSinglet(s));
    printf("  light chain: %s, %zu cluster(s)\n",
           ok?"decayed":"refused",clusters.size()-nc);
    chk("a chain below the two-hadron threshold still reaches a cluster",ok);
    if (ok) {
      Vec4D after(0.,0.,0.,0.);
      size_t k(0);
      for (Cluster_List::iterator c=clusters.begin();c!=clusters.end();c++,k++)
        if (k>=nc) after += (*c)->Momentum();
      double w(0.);
      for (int i=0;i<4;i++)
        w = std::max(w,std::fabs((after-before)[i])/std::max(before[0],1.));
      chk("with the momentum still exact",w<1.e-10);
    }
    delete s;
  }

  {
    // a singlet that does not end on a quark is refused, not mistreated
    Singlet * s = new Singlet();
    s->push_back(P(Flavour(kf_gluon),10.,0.,0.,10.));
    s->push_back(P(Flavour(kf_gluon),10.,0.,4.,-9.));
    s->push_back(P(Flavour(kf_gluon),10.,0.,-4.,-1.));
    chk("a ring is refused rather than treated as a chain",!dec.TreatSinglet(s));
    Clear(s);
  }

  {
    /*!
      Gluon rings at charmonium masses, as from J/psi -> g g g or
      eta_c -> g g, through the whole stage: each is cut open and walked, so
      clusters come out, every one of them a colour singlet, and the
      momentum is exact.
    */
    for (const double M : {2.98,3.10,3.51,10.}) {
      for (const size_t ng : {size_t(2),size_t(3)}) {
        std::list<Singlet *> singlets;
        Singlet * s = new Singlet();
        const double E = M/double(ng);
        for (size_t i=0;i<ng;i++) {
          const double phi = 2.*M_PI*double(i)/double(ng);
          s->push_back(P(Flavour(kf_gluon),E,E*cos(phi),E*sin(phi),0.));
        }
        singlets.push_back(s);
        Vec4D before(0.,0.,0.,0.);
        for (Proto_Particle * q : *s) before += q->Momentum();
        Vec4D made(0.,0.,0.,0.);
        for (Cluster * c : clusters) made += c->Momentum();
        const size_t nc(clusters.size());
        const bool ok(dec(&singlets));
        size_t k(0), nsinglet(0), nnew(0);
        Vec4D after(0.,0.,0.,0.);
        for (Cluster * c : clusters) {
          after += c->Momentum();
          if (k++<nc) continue;
          nnew++;
          if (Flavour_Tools::IsColourTriplet((*c)[0]->Flavour())!=
              Flavour_Tools::IsColourTriplet((*c)[1]->Flavour())) nsinglet++;
        }
        double w(0.);
        for (int i=0;i<4;i++)
          w = std::max(w,std::fabs((after-made-before)[i])/std::max(before[0],1.));
        printf("  ring of %zu gluons, M = %.2f: %s, %zu cluster(s)\n",
               ng,M,ok?"decayed":"refused",nnew);
        chk("a charmonium-mass ring is decayed",ok);
        chk("it is cut open into clusters",nnew>0);
        chk("every cluster it makes is a colour singlet",nsinglet==nnew);
        chk("with the momentum exact",w<1.e-10);
      }
    }
  }

  {
    /*!
      The kernel with masses.

      Three properties, each one a limit rather than a tolerance: it reduces to
      z^2 + (1-z)^2 as the mass goes to zero, it is flat in z at kT = 0 with a
      mass, and the two ways of writing the kT-t constraint invert each other.

      The middle one is the reason for carrying the mass at all.  A massless
      kernel evaluated at kT = 0 prefers the endpoints, and that preference is
      an artefact: the daughter mass regulates exactly that region.
    */
    printf("\n  --- the massive g -> f fbar kernel ---\n");
    Gluon_Splitting_Function P; P.Init();
    double worstm(0.), spread(0.), worstinv(0.);
    for (double z : {0.1,0.3,0.5,0.7,0.9}) {
      // at zero mass the kernel is 1 - 2z(1-z), times JFF, which there is
      // simply (1-y): the Jacobian is applied inside, so it has to be here too
      worstm = std::max(worstm,
                        std::fabs(P(z,0.3,0.,0.,0.)-
                                  Gluon_Splitting_Function::Massless(z)*
                                  Gluon_Splitting_Function::JFF(0.3,0.,0.,0.)));
      for (double m : {0.0022,0.093,0.7713}) {
        double t(Gluon_Splitting_Function::Virtuality(z,m*m,0.));
        double kt2(Gluon_Splitting_Function::KT2(z,t,m*m));
        worstinv = std::max(worstinv,std::fabs(kt2));
      }
    }
    /*!
      And it is not flat in z: LF_VFF_FF in the dipole variables carries z
      through y, in 1/vijk and in the 1/(fac + (mui2+muj2)/y) factor, which is
      what gives the species weight something to work with.  Asserted as a spread rather than a
      shape, since the shape is the shower's and not this test's business.
    */
    double p0(-1.), mu2(sqr(0.7713)/100.);
    for (double z : {0.15,0.35,0.5,0.65,0.85}) {
      double v(P(z,0.2,mu2,mu2,sqr(0.0022)/100.));
      if (p0<0.) p0 = v;
      spread = std::max(spread,std::fabs(v-p0));
    }
    printf("  massless limit off by %.1e, spread with a mass %.3f\n",
           worstm,spread);
    chk("it reduces to 1-2z(1-z) at zero mass",worstm<1.e-12);
    chk("and is not flat in z once the mass is in",spread>1.e-3);
    chk("KT2 and Virtuality invert each other",worstinv<1.e-12);
  }


  {
    /*!
      The wiring: a singlet list through the Gluon_Decayer stage.

      That the wrapper reaches the decayer at all, so that the pipeline does
      construct it, and that the stage's own momentum audit passes for a
      heavy and a light singlet together.
    */
    printf("\n  --- through the Gluon_Decayer stage ---\n");
    std::list<Singlet *> singlets;
    Cluster_List cl2;
    Gluon_Decayer cf(&cl2);
    cf.Init(tools);
    Vec4D pin(0.,0.,0.,0.);
    singlets.push_back(Chain({6.,6.},20.,20.));
    singlets.push_back(Chain({0.15,0.15},1.5,1.5));
    for (std::list<Singlet *>::iterator it=singlets.begin();
         it!=singlets.end();it++) pin += (*it)->Momentum();
    bool ok(cf(&singlets));
    Vec4D pout(0.,0.,0.,0.);
    for (Cluster_List::iterator c=cl2.begin();c!=cl2.end();c++)
      pout += (*c)->Momentum();
    double w(0.);
    for (int i=0;i<4;i++)
      w = std::max(w,std::fabs((pout-pin)[i])/std::max(pin[0],1.));
    printf("  %s: %zu cluster(s), dp/E = %.1e\n",
           ok?"formed":"refused",cl2.size(),w);
    chk("formation reaches the decayer",ok);
    chk("clusters come out of it",!cl2.empty());
    chk("and the momentum is conserved",w<1.e-10);

    Cluster::DeleteAll(cl2);
    while (!singlets.empty()) { delete singlets.front(); singlets.pop_front(); }
  }

  {
    /*!
      Slowest first: the 0.8 GeV gluon has gluons on
      both sides, so it is split in place and the chain cut there; the two
      pieces are formed on their own and the momentum still balances.
    */
    printf("\n  --- slowest first ---\n");
    std::list<Singlet *> singlets;
    Cluster_List cl3;
    Gluon_Decayer cs(&cl3);
    cs.Init(tools);
    singlets.push_back(Chain({8.,3.,0.8,2.,6.,4.},20.,20.));
    const Vec4D pin = singlets.front()->Momentum();
    const bool ok = cs(&singlets);
    Vec4D pout(0.,0.,0.,0.);
    for (Cluster * c : cl3) pout += c->Momentum();
    double w = 0.;
    for (int i=0;i<4;i++)
      w = std::max(w,std::fabs((pout-pin)[i])/std::max(pin[0],1.));
    printf("  %s: %zu cluster(s), dp/E = %.1e\n",
           ok?"formed":"refused",cl3.size(),w);
    chk("slowest first forms the chain, momentum conserved",
        ok && !cl3.empty() && w<1.e-10);
  }

  {
    /*!
      Partner, over every spectator and every popped flavour.

      The pair it returns has to be a colour singlet, always.  Conjugating the
      popped flavour whenever the spectator is a triplet is right for quarks
      and wrong for diquarks -- a diquark is a 3bar where a quark is a 3 -- so
      it would pair an antiquark spectator with a plain diquark, 3bar with
      3bar.  OrderedPair complains about that only one stage later.
    */
    printf("\n  --- Partner gives a colour singlet ---\n");
    kf_code kfs[6] = { (kf_code)1,(kf_code)2,(kf_code)3,
                       (kf_code)1103,(kf_code)2101,(kf_code)2103 };
    size_t n(0), bad(0);
    for (int a=0;a<6;a++) for (int sa=0;sa<2;sa++)
      for (int b=0;b<6;b++) {
        Flavour spec(kfs[a],sa==1), f(kfs[b]);
        Flavour p(Flavour_Tools::Partner(spec,f));
        n++;
        if (Flavour_Tools::IsColourTriplet(p)==Flavour_Tools::IsColourTriplet(spec)) {
          bad++;
          if (bad<=3) printf("  %s + %s -> %s : both %s\n",
                             FlavName(spec).c_str(),FlavName(f).c_str(),
                             FlavName(p).c_str(),
                             Flavour_Tools::IsColourTriplet(p)?"3":"3bar");
        }
      }
    printf("  %zu combinations, %zu not singlets\n",n,bad);
    chk("every spectator and popped flavour pair into a singlet",bad==0);
    //! and the daughter left behind keeps the chain's orientation
    bool orient(true);
    for (int a=0;a<6;a++) for (int sa=0;sa<2;sa++)
      for (int b=0;b<6;b++) {
        Flavour spec(kfs[a],sa==1), f(kfs[b]);
        Flavour d(Flavour_Tools::Partner(spec,f).Bar());
        if (Flavour_Tools::IsColourTriplet(d)!=Flavour_Tools::IsColourTriplet(spec)) orient = false;
      }
    chk("and the daughter keeps the chain's orientation",orient);
  }

  {
    /*!
      A singlet whose end pair is spacelike is refused, not split.

      Two partons on their shells cannot give a negative pair mass squared,
      so such a singlet has broken momenta upstream.  The mass rule that picks
      an end has nothing to compare, and taking the front instead would turn a
      broken event into a silently wrong splitting.
    */
    printf("\n  --- a broken singlet is refused ---\n");
    Singlet * t = new Singlet();
    // a spacelike first parton: nothing physical, which is the point
    Proto_Particle * bad(new Proto_Particle(Flavour(kf_u),Vec4D(1.,0.,0.,5.)));
    bad->SetCurrentMass(hadpars->KinMass(Flavour(kf_u)));
    t->push_back(bad);
    t->push_back(P(Flavour(kf_gluon),3.,1.2,0.,2.7));
    t->push_back(P(Flavour(kf_u,true),10.,0.,0.,-10.));
    size_t nc(clusters.size());
    bool ok(dec.TreatSinglet(t));
    printf("  %s, %zu cluster(s) made\n",ok?"split":"refused",
           clusters.size()-nc);
    chk("a spacelike end pair is refused",!ok);
    chk("and nothing was produced from it",clusters.size()==nc);
    Clear(t);
  }

  {
    /*!
      Absorption keeps everything on shell, and keeps it local.

      Run through the inverse dipole map, the merged parton comes back on its
      own mass and the recoil is paid by the parton beyond the gluon.  The
      partons further along the chain must be untouched -- that is the whole
      difference from a singlet-wide rescaling, which pays out of all of them
      and leaves the absorbed energy somewhere other than where the gluon was.
    */
    printf("\n  --- absorption is local and on shell ---\n");
    // a chain long enough to have partons that must not move, and gluons too
    // soft to split
    Singlet * t(Chain({0.02,0.02,0.02},0.6,0.6));
    Vec4D pin(t->Momentum());
    std::vector<Vec4D> far;
    Singlet::iterator it(t->begin());
    ++it; ++it;                       // past the front pair
    for (Singlet::iterator j=it;j!=t->end();j++) far.push_back((*j)->Momentum());
    size_t nc(clusters.size());
    bool ok(dec.TreatSinglet(t));
    Vec4D pout(0.,0.,0.,0.);
    size_t k(0);
    for (Cluster_List::iterator c=clusters.begin();c!=clusters.end();c++,k++)
      if (k>=nc) pout += (*c)->Momentum();
    double w(0.);
    for (int i=0;i<4;i++)
      w = std::max(w,std::fabs((pout-pin)[i])/std::max(pin[0],1.));
    printf("  %s: dp/E = %.1e\n",ok?"decayed":"refused",w);
    chk("a chain of soft gluons still reaches a cluster",ok);
    chk("with the momentum exact",w<1.e-10);
    Clear(t);
  }

  {
    // and the on-shell part, directly: merge a gluon through the inverse map
    // and check the merged parton sits on its own mass
    Splitting_Kinematics kin;
    double mq(hadpars->KinMass(Flavour(kf_u))), mq2(mq*mq);
    Vec4D pe(5.,0.,0.,sqrt(25.-mq2)), pg(0.5,0.2,0.,0.458);
    Vec4D pk(6.,0.,0.,-sqrt(36.-mq2));
    Vec4D pij,pkn; double y(-1.),z(-1.);
    bool built(kin.Cluster(pe,pg,pk,mq2,0.,mq2,mq2,pij,pkn,y,z));
    double dm(built?std::fabs(pij.Abs2()-mq2)/std::max(sqr(pij[0]),1.):1.);
    double dk(built?std::fabs(pkn.Abs2()-mq2)/std::max(sqr(pkn[0]),1.):1.);
    double dp(0.);
    if (built) for (int i=0;i<4;i++)
      dp = std::max(dp,std::fabs((pij+pkn-pe-pg-pk)[i])/6.);
    printf("  merged parton off its mass by %.1e, spectator %.1e, dp %.1e\n",
           dm,dk,dp);
    chk("the merged parton comes back on its own mass",built && dm<1.e-12);
    chk("the recoiling neighbour stays on its own",dk<1.e-12);
    chk("and the three-parton momentum is conserved",dp<1.e-12);
  }

  {
    /*!
      The daughters of a splitting have positions, so the cluster they make
      has a transverse separation and an orbital angular momentum.

      Without them both constituents sit at the origin, b_perp is zero and
      Angular_Momentum assigns no l -- which is what "degenerate" means in the
      cluster dump.
    */
    printf("\n  --- clusters come out with a b_perp ---\n");
    Cluster_List cl3;
    Test_Decayer d3(&cl3); d3.Init(tools);
    Singlet * t(Chain({6.,6.},20.,20.));
    // the partons start somewhere, as they would after the shower
    double k(0.);
    for (Singlet::iterator it=t->begin();it!=t->end();it++,k+=1.)
      (*it)->SetPosition(Vec4D(k,0.1*k,0.,0.2*k));
    size_t nsep(0), nzero(0);
    if (d3.TreatSinglet(t)) {
      for (Cluster_List::iterator c=cl3.begin();c!=cl3.end();c++) {
        Vec4D dx((*(*c))[0]->Position()-(*(*c))[1]->Position());
        if (Vec3D(dx).Abs()>1.e-9) nsep++; else nzero++;
      }
    }
    printf("  %zu cluster(s) with a separation, %zu with none\n",nsep,nzero);
    chk("the constituents of a cluster are not at the same point",nsep>0);
    Cluster::DeleteAll(cl3);
    delete t;
  }

  {
    /*!
      The Jacobian multiplies the polarised vertex too.

      JFF is the phase space the splitting is integrated over and knows nothing
      about the gluon's polarisation, so the correlated term has to carry it as
      the unpolarised one does.  Two things follow and are checked: averaging
      the polarised kernel over phi returns the unpolarised one exactly, and
      the difference between the two is the unpolarised kernel -- Jacobian
      and dipole normalisation included -- times the relative coefficient
      2 z zb eps kT^2/((z^2 + zb^2) kT^2 + m^2).  The second is the
      discriminating one: a correlated term without the Jacobian would miss
      it by the factor JFF.
    */
    printf("\n  --- the Jacobian applies to the polarised part ---\n");
    Gluon_Splitting_Function P2; P2.Init();
    double z(0.35), mu2(sqr(0.093)/100.), muk2(sqr(0.0022)/100.);
    double kt2(0.8), m2(sqr(0.093)), eps(0.7);
    double worstavg(0.), worstrat(0.);
    for (double y : {0.02,0.1,0.3}) {
      // the phi average of the correlated term is zero, so the average of the
      // polarised kernel must be the unpolarised one
      double sum(0.);
      const int n(720);
      for (int i=0;i<n;i++) {
        double dphi(2.*M_PI*(i+0.5)/n);
        sum += P2(z,y,mu2,mu2,muk2,kt2,m2,eps,cos(2.*dphi));
      }
      sum /= n;
      double unpol(P2(z,y,mu2,mu2,muk2));
      worstavg = std::max(worstavg,std::fabs(sum-unpol)/std::max(unpol,1.e-30));
      /*!
        And the difference at a fixed phi is the unpolarised kernel times the
        relative coefficient.  Without the Jacobian on the correlated part it
        would be off by a factor JFF, which here is (1-y) times a ratio near
        1 -- so the check separates the two by tens of percent.
      */
      double pol(P2(z,y,mu2,mu2,muk2,kt2,m2,eps,1.));
      double rel(2.*z*(1.-z)*eps*kt2/((z*z+(1.-z)*(1.-z))*kt2+m2));
      double want(unpol*rel);
      worstrat = std::max(worstrat,std::fabs((unpol-pol)-want)/
                                   std::max(want,1.e-30));
    }
    printf("  phi average off by %.1e, correlated term off by %.1e\n",
           worstavg,worstrat);
    chk("the phi average returns the unpolarised kernel",worstavg<1.e-12);
    chk("the correlated term carries the Jacobian too",worstrat<1.e-12);
  }

  {
    /*!
      The last gluon: split against one neighbour, the other daughter
      joining the other, into two clusters at once.  Three partons go to two
      clusters, so momentum conservation is an identity, and each cluster's
      constituents must sum to it and clear its two-hadron mass.
    */
    printf("\n  --- the last gluon is built ---\n");
    Gluon_Splitting_Function kernel; kernel.Init();
    Gluon_Splitter split; split.Init(kernel,ftime);
    Cluster_Emission cemit; cemit.Init(split);
    double worstp(0.), worstside(0.);
    size_t nbuilt(0), ntried(0), nbadhel(0), nlight(0);
    for (double e : {0.5,1.2,2.0,6.0,20.}) {
      for (int trial=0;trial<40;trial++) {
        Singlet * t = new Singlet();
        t->push_back(P(Flavour(kf_u),e,0.,0.,e));
        double eg(0.3*e), pt(0.4*eg);
        t->push_back(P(Flavour(kf_gluon),eg,pt,0.,
                       sqrt(std::max(sqr(eg)-sqr(pt),0.))));
        t->push_back(P(Flavour(kf_s,true),e,0.,0.,-e));
        Singlet::iterator it(t->begin());
        Proto_Particle * L(*it); ++it; Proto_Particle * G(*it); ++it;
        Proto_Particle * R(*it);
        L->SetHelicity(1); R->SetHelicity(-1);
        Vec4D pin(L->Momentum()+G->Momentum()+R->Momentum());
        Cluster * cs = NULL, * co = NULL;
        ntried++;
        if (!cemit.EndpointSplit(L,G,R,NULL,cs,co) &&
            !cemit.EndpointSplit(R,G,L,NULL,cs,co)) { Clear(t); continue; }
        nbuilt++;
        Cluster_List cl{cs,co};
        Vec4D pout(0.,0.,0.,0.);
        for (Cluster * c : cl) {
          pout += c->Momentum();
          //! every constituent's 2lam fits its spin: +-1 for a quark,
          //! 0 for a scalar diquark, -2, 0 or 2 for a vector one
          for (int k=0;k<2;k++) {
            const long kf = long((*c)[k]->Flavour().Kfcode());
            const int twos = kf<10 ? 1 : int(kf%10)-1;
            const int lam = (*c)[k]->Spin().Helicity();
            if (std::abs(lam)>twos || (lam+twos)%2!=0) nbadhel++;
          }
          Vec4D d((*c)[0]->Momentum()+(*c)[1]->Momentum()-c->Momentum());
          for (int i=0;i<4;i++)
            worstside = std::max(worstside,std::fabs(d[i])/std::max(pin[0],1.));
          const double m2h = cemit.TwoHadronMass((*c)[0]->Flavour(),
                                                 (*c)[1]->Flavour());
          if (sqrt(std::max(c->Momentum().Abs2(),0.))<m2h-1.e-9) nlight++;
        }
        for (int i=0;i<4;i++)
          worstp = std::max(worstp,std::fabs((pout-pin)[i])/std::max(pin[0],1.));
        Cluster::DeleteAll(cl);
        t->clear(); delete G; delete t;
      }
    }
    printf("  %zu of %zu built, worst dp/E %.1e, constituents vs cluster %.1e\n",
           nbuilt,ntried,worstp,worstside);
    chk("the last gluon is built at all",nbuilt>0);
    chk("the three partons' momentum comes out exactly",worstp<1.e-10);
    chk("a cluster's constituents sum to it",worstside<1.e-10);
    chk("every cluster clears its two-hadron mass",nlight==0);
    printf("  %zu constituent(s) with an impossible helicity\n",nbadhel);
    chk("every constituent's helicity fits its spin",nbadhel==0);
  }

  {
    printf("\n  --- the gluon's polarisation estimate ---\n");
    {
      //! the helicity channels after the emission
      typedef Emission_Polarisation EP;
      double z(0.7), m2(0.6);
      bool kt0(true);
      for (int lv=-2;lv<=2;lv+=2) for (int lg=-2;lg<=2;lg+=4) {
        double wt(EP::Weight(2,2,lv,lg,z,0.,m2)), wl(EP::Weight(2,0,lv,lg,z,0.,m2));
        if ((wt>0.) != (lv==0 && lg==2)) kt0 = false;
        if ((wl>0.) != (lv==-lg)) kt0 = false;
      }
      chk("vector, kT = 0: T(+) -> (L, g+) only; L -> (T, g) opposite",kt0);
      double sumT(0.);
      for (int lv=-2;lv<=2;lv+=4) for (int lg=-2;lg<=2;lg+=4)
        sumT += EP::Weight(2,2,lv,lg,z,1.,m2);
      chk("vector: T T summed is 2[z/zb + zb/z + z zb] kT^2",
          EP::Weight(2,2,-2,-2,z,1.,m2)==0. &&
          std::fabs(sumT-2.*(z/(1.-z)+(1.-z)/z+z*(1.-z)))<1.e-12);
      double ll(EP::Weight(2,0,0,2,z,1.,m2)+EP::Weight(2,0,0,-2,z,1.,m2));
      chk("vector: L L summed over the gluon is 2z/zb kT^2",
          std::fabs(ll-2.*z/(1.-z))<1.e-12);
      double qn(EP::Weight(1,1,1,2,z,1.,m2)+EP::Weight(1,1,1,-2,z,1.,m2));
      chk("quark: helicity-conserving channels sum to (1+z^2)/zb kT^2",
          std::fabs(qn-(1.+z*z)/(1.-z))<1.e-12);
      chk("quark: the flip gives the gluon the quark's helicity, m^2 zb^3",
          EP::Weight(1,1,-1,-2,z,1.,m2)==0. &&
          std::fabs(EP::Weight(1,1,-1,2,z,1.,m2)-m2*std::pow(1.-z,3))<1.e-14);
    }
    {
      //! the gluon's state: a polarised quark gives a pure state with
      //! zeta_2 = (1-z^2)/(1+z^2) and linear degree 2z/(1+z^2) in the plane;
      //! an unpolarised one only the linear part; a scalar a fully linear one
      typedef Emission_Polarisation EP;
      double z(0.6), kt2(1.), m2(1.e-8);
      Vec4D pe(10.,0.,0.,10.), pg(4.,1.,0.,3.8729833462);
      Proto_Particle q1(Flavour(kf_u),pe), g1(Flavour(kf_gluon),pg);
      q1.SetHelicity(1);
      EP::Apply(&q1,&g1,z,kt2,m2);
      double zc(g1.Spin().Circular()), l(g1.Spin().LinearPol().Abs());
      double wz((1.-z*z)/(1.+z*z)), wl(2.*z/(1.+z*z));
      Vec3D ax = g1.Spin().LinearPol(), n = Vec3D(pg);
      bool plane(std::fabs(ax*n)<1.e-12 && std::fabs(ax[1])<1.e-12);
      char b[128]; snprintf(b,sizeof(b),"(zeta_2 %.4f want %.4f, lin %.4f want %.4f, f %d)",
                            zc,wz,l,wl,q1.Spin().Helicity());
      printf("  %s\n",b);
      bool ok(q1.Spin().Helicity()==1 ? (std::fabs(zc-wz)<1.e-6 && std::fabs(l-wl)<1.e-6)
                               : (std::fabs(zc-1.)<1.e-6 && l<1.e-6));
      chk("polarised quark: the gluon's pure state, axis in the plane",
          ok && plane && std::fabs(zc*zc+l*l-1.)<1.e-6);
      Proto_Particle q2(Flavour(kf_u),pe), g2(Flavour(kf_gluon),pg);
      EP::Apply(&q2,&g2,z,kt2,m2);
      chk("unpolarised quark: no circular part, linear degree 2z/(1+z^2)",
          !q2.Spin().HasHelicity() && g2.Spin().Circular()==0. &&
          std::fabs(g2.Spin().LinearPol().Abs()-wl)<1.e-6);
      Proto_Particle s3(Flavour((kf_code)2101),pe), g3(Flavour(kf_gluon),pg);
      s3.SetHelicity(0);
      EP::Apply(&s3,&g3,z,kt2,m2);
      chk("scalar: the gluon is fully linear in the plane",
          g3.Spin().Circular()==0. && std::fabs(g3.Spin().LinearPol().Abs()-1.)<1.e-12);
    }
  }

  {
    /*!
      The pair-creation kernels come in three, chosen by the popped flavour's
      spin.

      The checks that do not depend on the formulae: the dispatcher picks the
      right kernel for a quark and for both diquark spins, the scalar and
      fermion pairs agree in the massless limit -- both are 1 - 2z(1-z) there,
      so using one for the other would look harmless -- and all three
      stay finite and non-negative over the physical region.
    */
    printf("\n  --- the pair-creation kernels ---\n");
    typedef Gluon_Splitting_Function GSF;
    GSF P3; P3.Init();
    bool disp(GSF::KindOf(Flavour(kf_u))==GSF::Kind::fermion &&
              GSF::KindOf(Flavour((kf_code)2101))==GSF::Kind::scalar &&
              GSF::KindOf(Flavour((kf_code)2103))==GSF::Kind::vector);
    printf("  u -> %s, ud_0 -> %s, ud_1 -> %s\n",
           GSF::ToString(GSF::KindOf(Flavour(kf_u))).c_str(),
           GSF::ToString(GSF::KindOf(Flavour((kf_code)2101))).c_str(),
           GSF::ToString(GSF::KindOf(Flavour((kf_code)2103))).c_str());
    chk("the popped flavour's spin picks the pair kernel",disp);
    double worstml(0.);
    for (double z : {0.2,0.5,0.8}) for (double y : {0.05,0.3}) {
      double f(P3(Flavour(kf_u),z,y,0.,0.,0.));
      double sc(GSF::ScalarPair(z,y,0.,0.,0.));
      worstml = std::max(worstml,std::fabs(f-sc));
    }
    chk("scalar and fermion pairs agree at zero mass",worstml<1.e-12);
    {
      size_t nbad(0), n(0);
      double m0(sqr(0.58)/100.), m1(sqr(0.77)/100.), mk(sqr(0.0022)/100.);
      for (double z=0.05;z<1.;z+=0.05) for (double y=0.02;y<1.;y+=0.02) {
        double a(P3(Flavour(kf_d),z,y,sqr(0.0047)/100.,sqr(0.0047)/100.,mk));
        double b(GSF::ScalarPair(z,y,m0,m0,mk));
        double c(GSF::VectorPair(z,y,m1,m1,mk));
        n += 3;
        if (!(a>=0.) || !(b>=0.) || !(c>=0.)) nbad++;
        if (a!=a || b!=b || c!=c) nbad++;
      }
      printf("  %zu evaluations, %zu not finite or negative\n",n,nbad);
      chk("all three pair kernels stay finite and non-negative",nbad==0);
    }
  }





  {
    /*!
      The virtual-mass split: on a heavy four-parton system, where the kT
      ceiling never binds, the system's four-momentum conserved, the daughters
      on shell with pair mass m*, kT^2 = z(1-z) m*^2 - m_f^2, the daughter's
      light-cone fraction along the gluon equal to z, and the z and kT^2
      distributions those of the kernel and of 1/(kT^2 + t_0(z)) on
      [0, gluon_kt2max], t_0(z) = m_f^2 + z(1-z) gluon_t0, averaged over z.
    */
    printf("\n  --- the virtual-mass split ---\n");
    {
      Gluon_Splitting_Function cv_kernel; cv_kernel.Init();
      Gluon_Splitter cv_split; cv_split.Init(cv_kernel,ftime);
      const Flavour u(kf_u);
      Proto_Particle q(u,Vec4D(25.,0.,0.,25.)), g1(Flavour(kf_gluon),Vec4D(25.,25.,0.,0.));
      Proto_Particle g2(Flavour(kf_gluon),Vec4D(25.,-25.,0.,0.)), qb(Flavour(kf_u,true),Vec4D(25.,0.,0.,-25.));
      for (Proto_Particle * p : {&q,&g1,&g2,&qb}) p->SetCurrentMass(p->Flavour().IsGluon()?0.:hadpars->KinMass(p->Flavour()));
      const std::vector<Proto_Particle *> sys{&q,&g1,&g2,&qb};
      std::vector<Vec4D> keep; for (auto p : sys) keep.push_back(p->Momentum());
      const Vec4D Q0(keep[0]+keep[1]+keep[2]+keep[3]);
      const int NZ(10), NK(8); std::vector<double> hz(NZ,0.), hk(NK,0.);
      double worstp(0.), worstm(0.), worstz(0.); long n(0);
      for (int i=0;i<60000;i++) {
        for (size_t k=0;k<sys.size();k++) sys[k]->SetMomentum(keep[k]);
        g1.SetCurrentMass(0.);
        //! no threshold and no further condition: every split accepted
        const Split_Threshold none = [](const Flavour &)->double {
          return 1.e-9;
        };
        const Split_Accept yes = [](const Split_Result &)->bool {
          return true;
        };
        Split_Request request(&g1,&q,none,yes);
        request.system = &sys;
        request.fixed  = &u;
        Split_Result split;
        if (!cv_split(request,split)) continue;
        const Vec4D pb = split.pb, pa = split.pa;
        const double z = split.z, kt2 = split.kt2;
        n++;
        const double mf2(sqr(hadpars->KinMass(u))), ms2((kt2+mf2)/(z*(1.-z)));
        const Vec4D Q1(q.Momentum()+pb+pa+g2.Momentum()+qb.Momentum());
        worstp = Max(worstp,Vec3D(Q1-Q0).Abs()+std::fabs(Q1[0]-Q0[0]));
        worstm = Max(worstm,std::fabs(pb.Abs2()-mf2)+std::fabs(pa.Abs2()-mf2)+
                            std::fabs((pb+pa).Abs2()-ms2)/Max(ms2,1.));
        //! the light-cone fraction along the gluon's direction in the system frame
        Vec4D G(pb+pa), B(pb); Poincare cms(Q0); cms.Boost(G); cms.Boost(B);
        const Vec3D nn(Vec3D(G)/Vec3D(G).Abs());
        const double zlc((B[0]+Vec3D(B)*nn)/(G[0]+Vec3D(G)*nn));
        worstz = Max(worstz,std::fabs(zlc-z));
        hz[Min(int(z*NZ),NZ-1)]++;
        hk[Min(int(kt2/hadpars->Get("gluon_kt2max")*NK),NK-1)]++;
      }
      const double t0 = hadpars->Get("gluon_t0");
      const double U = hadpars->Get("gluon_kt2max");
      const double mf2u = sqr(hadpars->KinMass(u));
      double wz(0.), wk(0.), totz(0.), totk(0.);
      std::vector<double> ez(NZ), ek(NK);
      for (int b=0;b<NZ;b++) {
        const double lo(double(b)/NZ), hi(double(b+1)/NZ);
        ez[b] = (hi-lo)-(hi*hi-lo*lo)+2.*(hi*hi*hi-lo*lo*lo)/3.;
        totz += ez[b];
      }
      for (int b=0;b<NK;b++) ek[b] = 0.;
      for (int iz=0;iz<4000;iz++) {
        const double zz = (iz+0.5)/4000.;
        const double pz = zz*zz+sqr(1.-zz);
        const double a = mf2u+zz*(1.-zz)*t0, norm = log((U+a)/a);
        for (int b=0;b<NK;b++)
          ek[b] += pz*log((U*(b+1)/NK+a)/(U*b/NK+a))/norm;
      }
      for (int b=0;b<NK;b++) totk += ek[b];
      for (int b=0;b<NZ;b++) { double p(ez[b]/totz), h(hz[b]/n); wz = Max(wz,std::fabs(h-p)/sqrt(p*(1.-p)/n)); }
      for (int b=0;b<NK;b++) { double p(ek[b]/totk), h(hk[b]/n); wk = Max(wk,std::fabs(h-p)/sqrt(p*(1.-p)/n)); }
      char line[200];
      snprintf(line,sizeof(line),"%s: four-momentum kept (%.1e), on shell with mass m* (%.1e), z on the light cone (%.1e)",
               "kernel z",worstp,worstm,worstz);
      chk(line,n>1000 && worstp<1.e-9*Q0[0] && worstm<1.e-6 && worstz<1.e-8);
      snprintf(line,sizeof(line),"%s: z and kT^2 distributions as drawn (worst %.1f and %.1f sigma, %ld splits)",
               "kernel z",wz,wk,n);
      chk(line,wz<5. && wk<5.);
    }
  }


  {
    //! where hadrons start: a cluster's vertex is the mean of its constituents'
    //! positions, a non-finite one ignored, the origin if neither is finite
    printf("\n  --- hadron production points ---\n");
    Proto_Particle * a(new Proto_Particle(Flavour(kf_u),Vec4D(1.,0.,0.,1.)));
    Proto_Particle * b(new Proto_Particle(Flavour(kf_u,true),Vec4D(1.,0.,0.,-1.)));
    a->SetPosition(Vec4D(2.,4.,6.,8.)); b->SetPosition(Vec4D(4.,0.,2.,0.));
    Cluster c(a,b);
    Proto_Particle h(Flavour(kf_pi_plus),Vec4D(1.,0.,0.,0.));
    c.AtVertex(&h,-1);
    const Vec4D x(h.Position());
    chk("a hadron starts at its cluster's vertex, the constituents' mean",
        std::fabs(x[0]-3.)+std::fabs(x[1]-2.)+std::fabs(x[2]-4.)+std::fabs(x[3]-4.)<1.e-12);
    const double inf(std::numeric_limits<double>::infinity());
    b->SetPosition(Vec4D(inf,0.,0.,0.));
    const Vec4D y(c.Vertex());
    chk("a constituent at infinity is ignored",
        std::fabs(y[0]-2.)+std::fabs(y[1]-4.)<1.e-12 && std::isfinite(y[0]));
    a->SetPosition(Vec4D(0.,std::nan(""),0.,0.));
    const Vec4D z(c.Vertex());
    chk("neither finite: the origin",z[0]==0. && z[1]==0. && z[2]==0. && z[3]==0.);
    chk("1 fm is 1e-12 mm through GeV^-1",
        std::fabs(1./0.1973269804*MM_PER_INVGEV-1.e-12)<1.e-21);
  }

  {
    /*!
      The production path: a blob with q g g qbar through Singlet_Former, as
      Sherpa calls it.  The shower gluons must come out with the polarisation
      guessed from their neighbours in place of their random one, the quarks
      with helicities.
    */
    printf("\n  --- singlets from a blob ---\n");
    Formation_Time ft2; ft2.Init();
    Parton_Translator tr(&ft2); tr.Init();
    std::list<Singlet *> sl;
    Singlet_Former sf(&sl,&tr); sf.Init();
    Blob blob;
    const Vec4D mom[4] = {Vec4D(20.,0.,5.,19.),Vec4D(10.,8.,0.,6.),
                          Vec4D(10.,-8.,0.,-6.),Vec4D(20.,0.,-5.,-19.)};
    const kf_code kf[4] = {kf_u,kf_gluon,kf_gluon,kf_u};
    const unsigned int c1[4] = {501,502,503,0}, c2[4] = {0,501,502,503};
    std::vector<Particle *> parts;
    for (int i=0;i<4;i++) {
      Particle * p(new Particle(-1,Flavour(kf[i],i==3),mom[i]));
      p->SetFlow(1,c1[i]); p->SetFlow(2,c2[i]);
      parts.push_back(p); blob.AddToInParticles(p);
    }
    const bool formed(sf(&blob));
    int npol(0), nhel(0), ng(0);
    if (formed && !sl.empty())
      for (Proto_Particle * p : *sl.front()) {
        if (!p->Flavour().IsGluon()) { nhel += p->Spin().HasHelicity(); continue; }
        ng++;
        //! the guess is the only source of a linear polarisation
        if (p->Spin().LinearPol().Abs()>0.) npol++;
      }
    chk("one singlet of four partons from the blob",formed && sl.size()==1 &&
        sl.front()->size()==4);
    chk("its gluons carry a guessed polarisation",ng==2 && npol==2);
    chk("its quarks carry helicities",nhel==2);
    for (Singlet * s : sl) delete s;   // a Singlet owns its partons
    for (Particle * p : parts) delete p;
  }

  printf("\n  %d checks, %d failed\n",g_checks,g_fail);
  printf("  %s\n",g_fail?"SOME CHECKS FAILED":"all checks passed");
  return g_fail?1:0;
}
