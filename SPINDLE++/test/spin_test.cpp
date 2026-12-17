/*!
  Cluster_Spin on its own: every cluster leaves with a consistent set of
  quantum numbers, whatever it was handed.

    1. An unset helicity is unpolarised.  Two unset quarks must give the
       unpolarised weights w_S = 1/4, 3/4 with M_S uniform, and never fail:
       read as a helicity, the unset value 0 is one a quark cannot carry, and
       Couple would refuse it.
    2. Definite helicities still give what they did: equal helicities put the
       spins opposite along e2 (S = 0 with 1/2), opposite ones parallel (pure
       S = 1, M_S = 0 with 1/2).  This guards the polarised path.
    3. b = 0 is a regular point.  Prob(l) there is the b -> 0 limit of the
       neighbouring configurations, not a forced l = 0 with the spin skipped.
       In the minimum-uncertainty mode the limit is a pure S-wave.
    4. A cluster with no direction at all, p* = 0, still gets S, J, P and C:
       l = 0, unpolarised spins, J = S, P = -1 for a q qbar pair.
    6. The spin axis reaches the cluster frame through the parton's rest
       frame: no Wigner rotation for a boost along the motion (so a reversed
       momentum flips the helicity), the axis along the momentum as m -> 0,
       and spin-1 partons kept on their momentum.
    7. The packet: a part of b along p* enters Prob(l) through v and |w|,
       and two partons of unequal widths make a mixed relative state, whose
       <l(l+1)> the sampled clusters reproduce.
    5. Throughout, |l - S| <= J <= l + S and P = +-1.
*/
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spin_Density.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Emission_Polarisation.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Cluster_Spin.H"
#include "SPINDLE++/Tools/Angular_Momentum.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <set>

namespace ATOOLS  { Random * ran = new Random(20260930); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE;
using namespace ATOOLS;

static int g_fail(0), g_checks(0), g_bad(0);
static void chk(const char * what,bool ok,const char * extra="") {
  g_checks++;
  printf("  %-60s %s %s\n",what,ok?"ok":"FAILED",extra);
  if (!ok) g_fail++;
}

//! a u ubar pair in its rest frame: p* along z, separation b along x
static Cluster * Pair(const double & p,const double & b,
                      const int & lam0,const int & lam1,
                      const bool & set0,const bool & set1) {
  const double m(0.3), E(sqrt(p*p+m*m));
  Proto_Particle * q(new Proto_Particle(Flavour(kf_u),Vec4D(E,0.,0.,p)));
  Proto_Particle * a(new Proto_Particle(Flavour(kf_u).Bar(),Vec4D(E,0.,0.,-p)));
  q->SetPosition(Vec4D(0.,b,0.,0.));
  a->SetPosition(Vec4D(0.,0.,0.,0.));
  if (set0) q->SetHelicity(lam0);
  if (set1) a->SetHelicity(lam1);
  return new Cluster(q,a);
}

//! the consistency every cluster must have, whatever else is tested
static void Consistent(Cluster * cl) {
  int l2(2*int(cl->L())), S2(cl->TwoS()), J2(cl->TwoJ());
  bool ok(J2>=abs(l2-S2) && J2<=l2+S2 && (cl->P()==1 || cl->P()==-1)
          && (S2==0 || S2==2) && abs(cl->TwoMS())<=S2);
  if (!ok) g_bad++;
}

struct Counts { double n, s1, ms[3]; Counts() : n(0), s1(0) { ms[0]=ms[1]=ms[2]=0; } };

static Counts Run(const Cluster_Spin & spin,const int & N,
                  const double & p,const double & b,
                  const int & l0,const int & l1,const bool & s0,const bool & s1) {
  Counts c;
  for (int i=0;i<N;i++) {
    Cluster * cl(Pair(p,b,l0,l1,s0,s1));
    spin(cl);
    Consistent(cl);
    c.n++;
    if (cl->TwoS()==2) { c.s1++; c.ms[(cl->TwoMS()+2)/2]++; }
    delete (*cl)[0]; delete (*cl)[1]; delete cl;
  }
  return c;
}

static bool Near(const double & x,const double & want,const double & n) {
  //! five binomial standard deviations
  return std::fabs(x-want) < 5.*sqrt(want*(1.-want)/n)+1.e-12;
}

int main() {
  Angular_Momentum::Init();
  Cluster_Spin spin; spin.Init();
  const int N(40000);
  char buf[128];

  printf("=== 1. unset helicities are unpolarised ===\n");
  Counts u(Run(spin,N,0.5,1.5,0,0,false,false));
  snprintf(buf,sizeof(buf),"(P(S=1) = %.4f)",u.s1/u.n);
  chk("P(S=1) = 3/4",Near(u.s1/u.n,0.75,u.n),buf);
  bool flat(true);
  for (int k=0;k<3;k++) flat = flat && Near(u.ms[k]/u.s1,1./3.,u.s1);
  chk("M_S uniform within S = 1",flat);
  Counts bad(Run(spin,N/10,0.5,1.5,0,0,true,true));
  chk("a helicity a quark cannot carry is treated as unpolarised",
      Near(bad.s1/bad.n,0.75,bad.n));

  printf("=== 2. definite helicities unchanged ===\n");
  Counts eq(Run(spin,N,0.5,1.5,1,1,true,true));
  snprintf(buf,sizeof(buf),"(P(S=0) = %.4f)",1.-eq.s1/eq.n);
  chk("equal helicities: P(S=0) = 1/2",Near(1.-eq.s1/eq.n,0.5,eq.n),buf);
  chk("equal helicities: no (1,0)",eq.ms[1]==0);
  Counts op(Run(spin,N,0.5,1.5,1,-1,true,true));
  chk("opposite helicities: pure S = 1",op.s1==op.n);
  chk("opposite helicities: P(M_S=0) = 1/2",Near(op.ms[1]/op.s1,0.5,op.s1));

  printf("=== 3. b = 0 is a regular point ===\n");
  {
    Cluster * c0(Pair(0.5,0.,1,1,true,true)), * ce(Pair(0.5,1.e-9,1,1,true,true));
    Angular_Momentum & a0(c0->AngularMomentum()), & ae(ce->AngularMomentum());
    bool g0(a0.SetGeometry((*c0)[0]->Position(),(*c0)[0]->Momentum(),
                           (*c0)[1]->Position(),(*c0)[1]->Momentum()));
    ae.SetGeometry((*ce)[0]->Position(),(*ce)[0]->Momentum(),
                   (*ce)[1]->Position(),(*ce)[1]->Momentum());
    a0.SetWidth(1./0.5); ae.SetWidth(1./0.5);
    chk("b = 0 has a valid triad",g0 && a0.Valid());
    double d(0.);
    size_t n(std::min(a0.Waves().size(),ae.Waves().size()));
    for (size_t l=0;l<n;l++) d = std::max(d,std::fabs(a0.Waves()[l]-ae.Waves()[l]));
    snprintf(buf,sizeof(buf),"(max |dP| = %.1e, P(0) = %.3f)",d,a0.Waves()[0]);
    chk("Prob(l) at b = 0 equals its b -> 0 limit",d<1.e-6,buf);
    chk("... which is not a pure S-wave for sigma = 1/p*",a0.Waves()[0]<0.5);
    chk("e3 is perpendicular to p*",std::fabs(a0.E3()*a0.E2())<1.e-12);
    delete (*c0)[0]; delete (*c0)[1]; delete c0;
    delete (*ce)[0]; delete (*ce)[1]; delete ce;
    Counts z(Run(spin,N,0.5,0.,0,0,false,false));
    chk("b = 0: spin still assigned, unpolarised",Near(z.s1/z.n,0.75,z.n));
  }
  {
    Cluster_Spin su; su.Init();
    Cluster * c(Pair(0.5,0.,1,1,true,true));
    su(c);
    chk("b = 0, sigma^2 = b/2p*: pure S-wave",
        c->L()==0 && c->AngularMomentum().Valid()
        && c->AngularMomentum().Waves().size()==1);
    Consistent(c);
    delete (*c)[0]; delete (*c)[1]; delete c;
  }

  printf("=== 4. no direction at all, p* = 0 ===\n");
  {
    int n(0), nS1(0), okJ(0);
    for (int i=0;i<4000;i++) {
      Proto_Particle * q(new Proto_Particle(Flavour(kf_u),Vec4D(1.,0.,0.,0.8)));
      Proto_Particle * a(new Proto_Particle(Flavour(kf_u).Bar(),Vec4D(1.,0.,0.,0.8)));
      q->SetHelicity(1); a->SetHelicity(1);
      Cluster * cl(new Cluster(q,a));
      spin(cl);
      Consistent(cl);
      n++; if (cl->TwoS()==2) nS1++;
      if (cl->L()==0 && cl->TwoJ()==cl->TwoS() && cl->P()==-1) okJ++;
      delete q; delete a; delete cl;
    }
    chk("l = 0, J = S, P = -1 on every cluster",okJ==n);
    chk("spins unpolarised: P(S=1) = 3/4",Near(double(nS1)/n,0.75,n));
  }

  printf("=== 6. the spin axis in the cluster frame (Wigner rotation) ===\n");
  {
    //! the axis the triad angles describe, in cluster-frame coordinates
    struct Axis {
      static Vec3D Of(const Angular_Momentum & am,const double & th,const double & ph) {
        return sin(th)*cos(ph)*am.E1()+sin(th)*sin(ph)*am.E2()+cos(th)*am.E3();
      }
    };
    //! a slow quark along +z, overtaken by the pair along +z: its momentum
    //! reverses in the cluster frame, its spin does not, so it ends up with
    //! the opposite helicity.  A boost along the motion has no Wigner rotation.
    const double m(0.3);
    Proto_Particle * q(new Proto_Particle(Flavour(kf_u),Vec4D(sqrt(0.04+m*m),0.,0.,0.2)));
    Proto_Particle * a(new Proto_Particle(Flavour(kf_u).Bar(),Vec4D(sqrt(36.+m*m),0.,0.,6.)));
    q->SetPosition(Vec4D(0.,0.5,0.,0.)); a->SetPosition(Vec4D(0.,0.,0.,0.));
    q->SetHelicity(1); a->SetHelicity(1);
    Cluster * cl(new Cluster(q,a));
    Angular_Momentum & am(cl->AngularMomentum());
    am.SetGeometry(q->Position(),q->Momentum(),a->Position(),a->Momentum());
    double th(0.), ph(0.);
    spin.AxisAngles(q,0,am,th,ph);
    Vec3D n(Axis::Of(am,th,ph));
    Vec4D qc(q->Momentum()); Poincare cms(am.PairMomentum()); cms.Boost(qc);
    snprintf(buf,sizeof(buf),"(n.z = %.6f, p_C.z = %.3f)",n[2],qc[3]);
    chk("collinear boost: the spin stays along +z",std::fabs(n[2]-1.)<1.e-9,buf);
    chk("... while the momentum reverses, so the helicity flips",qc[3]<0.);
    delete q; delete a; delete cl;
    //! nearly massless: the axis follows the momentum in any frame
    Proto_Particle * q2(new Proto_Particle(Flavour(kf_u),Vec4D(sqrt(9.+1.e-8),0.,3.,0.)));
    Proto_Particle * a2(new Proto_Particle(Flavour(kf_u).Bar(),Vec4D(sqrt(4.+1.e-8),1.,0.,sqrt(3.))));
    q2->SetPosition(Vec4D(0.,0.,0.,0.4)); a2->SetPosition(Vec4D(0.,0.,0.,0.));
    q2->SetHelicity(1); a2->SetHelicity(1);
    Cluster * c2(new Cluster(q2,a2));
    Angular_Momentum & a2m(c2->AngularMomentum());
    a2m.SetGeometry(q2->Position(),q2->Momentum(),a2->Position(),a2->Momentum());
    spin.AxisAngles(q2,0,a2m,th,ph);
    double nz(Axis::Of(a2m,th,ph)*a2m.E2());
    snprintf(buf,sizeof(buf),"(n.e2 = %.8f)",nz);
    chk("m -> 0: the axis is the momentum direction, +e2",std::fabs(nz-1.)<1.e-6,buf);
    //! a gluon or vector diquark keeps its helicity along its momentum
    Proto_Particle * g(new Proto_Particle(Flavour(kf_gluon),q2->Momentum()));
    g->SetHelicity(2);
    spin.AxisAngles(g,1,a2m,th,ph);
    chk("spin 1: helicity along the momentum, -e2 for parton 1",
        std::fabs(Axis::Of(a2m,th,ph)*a2m.E2()+1.)<1.e-12);
    delete q2; delete a2; delete c2; delete g;
  }

  printf("=== 7. the packet's width: b along p* ===\n");
  {
    //! a pure packet with a part of b along p*: <l(l+1)> = |b x p|^2 + 2v,
    //! with v taking the whole of b
    const double p(0.5), sig(1.7), bperp(1.2), bpar(0.9);
    Cluster * c(Pair(p,bperp,1,1,true,true));
    Angular_Momentum & am(c->AngularMomentum());
    am.SetGeometry((*c)[0]->Position(),(*c)[0]->Momentum(),
                   (*c)[1]->Position(),(*c)[1]->Momentum(),Vec3D(0.,0.,bpar));
    am.SetWidth(sig);
    double ll(0.), norm(0.);
    for (size_t l=0;l<am.Waves().size();l++) { ll += l*(l+1.)*am.Waves()[l]; norm += am.Waves()[l]; }
    double want(bperp*bperp*p*p+2.*am.V());
    snprintf(buf,sizeof(buf),"(%.6f vs %.6f, b_par = %.2f)",ll/norm,want,am.BPar());
    //! Prob(l) stops once its norm is within 1e-4 and is renormalised, which
    //! costs <l(l+1)> a few 1e-4 at b_par = 0 too; the tolerance is that
    chk("b along p*: <l(l+1)> = |b x p|^2 + 2v",std::fabs(ll/norm-want)<1.e-3*want,buf);
    snprintf(buf,sizeof(buf),"(%.12f vs %.12f)",std::cosh(am.Eta()),am.V()/std::fabs(am.W()));
    chk("... and cosh(eta) = v/|w| still holds",
        std::fabs(std::cosh(am.Eta())-am.V()/std::fabs(am.W()))<1.e-9,buf);
    delete (*c)[0]; delete (*c)[1]; delete c;
  }

  printf("=== 8. vector-diquark pair kernel ===\n");
  {
    typedef Pair_Kernel VPK;
    VPK::Pair k; k.z = 0.3; k.kt2 = 0.5; k.ma2 = k.mb2 = 0.64;
    const double z(k.z), zb(1.-k.z), kt4(sqr(VPK::KTilde2(k)));
    VPK::Parent up;                                  // unpolarised
    VPK::Parent pl; pl.zc = 1.;                      // helicity +1
    //! T T summed, for a definite parent helicity: the massless kernel
    //! 2[z/zb + zb/z + z zb] times the mass rescaling kT^2/kt^4
    double tt(0.);
    for (int a=-2;a<=2;a+=4) for (int b=-2;b<=2;b+=4)
      tt += VPK::Weight(2,a,b,k,pl);
    double want(2.*(z/zb+zb/z+z*zb)*k.kt2/kt4);
    snprintf(buf,sizeof(buf),"(%.6f, want %.6f)",tt,want);
    chk("T T summed is the rescaled 2[z/zb+zb/z+z zb]",
        std::fabs(tt-want)<1.e-12*want,buf);
    chk("T T: (-lam,-lam) has no weight",VPK::Weight(2,-2,-2,k,pl)==0.);
    //! the mixed channels: the transverse daughter keeps the parent helicity
    chk("L T: b keeps the parent helicity",
        VPK::Weight(2,0,-2,k,pl)==0. && VPK::Weight(2,0,2,k,pl)>0.);
    chk("T L: a keeps the parent helicity",
        VPK::Weight(2,-2,0,k,pl)==0. && VPK::Weight(2,2,0,k,pl)>0.);
    double lt(VPK::Weight(2,0,2,k,pl)), tl(VPK::Weight(2,2,0,k,pl));
    snprintf(buf,sizeof(buf),"(%.6f %.6f)",lt*kt4,tl*kt4);
    chk("L T = 2 m^2 zb/z and T L = 2 m^2 z/zb, over kt^4",
        std::fabs(lt*kt4-2.*0.64*zb/z)<1.e-12 &&
        std::fabs(tl*kt4-2.*0.64*z/zb)<1.e-12,buf);
    double ll(VPK::Weight(2,0,0,k,up));
    chk("L L = kT^2 z zb over kt^4",std::fabs(ll*kt4-k.kt2*z*zb)<1.e-12);
    //! linear polarisation: T T gains 2 z zb cos(2 dphi), L L z zb cos(2 dphi)
    VPK::Parent lin0; lin0.lin = 1.; lin0.cos2dphi = 1.;
    VPK::Parent lin90(lin0); lin90.cos2dphi = -1.;
    double tt0(0.), tt90(0.);
    for (int a=-2;a<=2;a+=4) for (int b=-2;b<=2;b+=4) {
      tt0 += VPK::Weight(2,a,b,k,lin0); tt90 += VPK::Weight(2,a,b,k,lin90);
    }
    snprintf(buf,sizeof(buf),"(%.6f, want %.6f)",(tt0-tt90)*kt4/k.kt2,4.*z*zb);
    chk("T T: cos(2 dphi) coefficient 2 z zb",
        std::fabs((tt0-tt90)*kt4/k.kt2-4.*z*zb)<1.e-12,buf);
    double ll0(VPK::Weight(2,0,0,k,lin0)), ll90(VPK::Weight(2,0,0,k,lin90));
    snprintf(buf,sizeof(buf),"(%.6f %.6f)",ll0*kt4/k.kt2,ll90);
    chk("L L: 2 z zb cos^2(dphi), zero across the plane",
        std::fabs(ll0*kt4/k.kt2-2.*z*zb)<1.e-12 && ll90==0.,buf);
    chk("L T: no linear-polarisation term",
        VPK::Weight(2,0,2,k,lin0)==VPK::Weight(2,0,2,k,lin90));
    //! a polarisation beyond the physical bound is clamped, never negative
    VPK::Parent bad; bad.zc = 0.8; bad.lin = 1.; bad.cos2dphi = -1.;
    bool nonneg(true);
    for (int a=-2;a<=2;a+=2) for (int b=-2;b<=2;b+=2)
      if (VPK::Weight(2,a,b,k,bad)<0.) nonneg = false;
    chk("weights stay non-negative for |zeta| > 1",nonneg);
    //! the draw: at kT = 0 only the mixed channels, in the ratio (zb/z)^2,
    //! with the transverse daughter at the gluon's helicity
    Proto_Particle g(Flavour(kf_gluon),Vec4D(10.,0.,0.,10.));
    g.Spin().SetCircular(1.);
    const double E(sqrt(9.+0.64)), Eb(sqrt(49.+0.64));
    Vec4D pa(E,0.,0.,3.), pb(Eb,0.,0.,7.);
    long nlt(0), ntl(0), nother(0), nwrong(0); const int N(200000);
    for (int i=0;i<N;i++) {
      int la(0), lb(0);
      VPK::Draw(2,&g,pa,pb,0.8,0.8,la,lb);
      if (la==0 && lb!=0) { nlt++; if (lb!=2) nwrong++; }
      else if (la!=0 && lb==0) { ntl++; if (la!=2) nwrong++; }
      else nother++;
    }
    double r(double(nlt)/double(ntl)), rw(sqr(0.7/0.3));
    double er(r*sqrt(1./nlt+1./ntl));
    snprintf(buf,sizeof(buf),"(L T / T L = %.3f +- %.3f, want %.3f)",r,er,rw);
    chk("kT = 0: L T / T L = (zb/z)^2",std::fabs(r-rw)<5.*er,buf);
    chk("kT = 0: no T T or L L, transverse at the gluon's helicity",
        nother==0 && nwrong==0);
  }

  printf("=== 9. 3P0 pairs ===\n");
  {
    typedef Pair_Spin TPZ;
    Vec3D k(0.,0.6,0.8), n1(k), n2(1.,0.,0.);             // n2 . k = 0
    Vec3D r1(TPZ::Reflect(n1,k)), r2(TPZ::Reflect(n2,k));
    chk("reflection: along k reversed, across k kept",
        (r1+k).Abs()<1.e-12 && (r2-n2).Abs()<1.e-12);
    Vec3D n3(0.6,0.,0.8), r3(TPZ::Reflect(n3,k));
    chk("reflection keeps the length and reverses the k component",
        std::fabs(r3.Abs()-1.)<1.e-12 && std::fabs(r3*k+n3*k)<1.e-12);
    //! the pair axis: a's direction in the pair's rest frame
    Vec4D pa(sqrt(1.09),0.3,0.,1.), pb(sqrt(4.09),-0.3,0.,2.);
    Vec4D ac(pa); Poincare cms(pa+pb); cms.Boost(ac);
    Vec3D kk(TPZ::RelativeAxis(pa,pb)), want(Vec3D(ac)/Vec3D(ac).Abs());
    chk("pair axis: a's direction in the pair frame",(kk-want).Abs()<1.e-12);
    //! the link: both ends, broken by SetHelicity, not copied, cleared on delete
    Proto_Particle * a(new Proto_Particle(Flavour(kf_u),pa));
    Proto_Particle * b(new Proto_Particle(Flavour(kf_u).Bar(),pb));
    TPZ::Link3P0(a,b,pa,pb);
    bool both(a->Spin().Partner()==&b->Spin() && b->Spin().Partner()==&a->Spin() &&
              (a->Spin().PairAxis()-kk).Abs()<1e-15 && (b->Spin().PairAxis()-kk).Abs()<1e-15);
    const Spin_State c(a->Spin().Save());
    bool nocopy(c.Partner()==NULL && a->Spin().Partner()==&b->Spin());
    b->SetHelicity(1);
    bool broken(a->Spin().Partner()==NULL && b->Spin().Partner()==NULL);
    TPZ::Link3P0(a,b,pa,pb); delete b;
    bool deleted(a->Spin().Partner()==NULL);
    chk("link: both ends, not copied, broken by SetHelicity and by delete",
        both && nocopy && broken && deleted);
    delete a;
    //! the conditional state
    Proto_Particle * x(new Proto_Particle(Flavour(kf_u),pa));
    Proto_Particle * y(new Proto_Particle(Flavour(kf_u).Bar(),pb));
    TPZ::Link3P0(x,y,pa,pb);
    TPZ::Resolve(x,n3,-1);
    chk("resolve: a fixed, b along the reflection of -n, link cleared",
        x->Spin().Helicity()==-1 && (x->Spin().Axis()-n3).Abs()<1e-12 &&
        y->Spin().HasHelicity() && y->Spin().Helicity()==1 &&
        (y->Spin().Axis()-TPZ::Reflect((-1.)*n3,kk)).Abs()<1e-12 &&
        x->Spin().Partner()==NULL && y->Spin().Partner()==NULL);
    delete x; delete y;
    //! through Cluster_Spin: a linked quark is resolved on its cluster's e3,
    //! sign 50/50, and its partner takes the reflected state, reflected in
    //! the pair's rest frame
    const double m(0.3);
    long nplus(0), nbad(0), nround(0); const int N(4000);
    for (int i=0;i<N;i++) {
      Proto_Particle * q(new Proto_Particle(Flavour(kf_u),Vec4D(sqrt(0.25+m*m),0.1,0.2,0.4)));
      Proto_Particle * s(new Proto_Particle(Flavour(kf_u).Bar(),Vec4D(sqrt(9.+m*m),0.,0.3,-2.98)));
      Proto_Particle * w(new Proto_Particle(Flavour(kf_u).Bar(),Vec4D(sqrt(1.+m*m),0.5,0.,0.86)));
      q->SetPosition(Vec4D(0.,0.4,0.1,0.)); s->SetPosition(Vec4D(0.,0.,0.,0.));
      s->SetHelicity(1);
      TPZ::Link3P0(q,w,q->Momentum(),w->Momentum());
      Vec3D kq(q->Spin().PairAxis());
      Cluster * cl(new Cluster(q,s));
      spin(cl);
      if (!q->Spin().HasHelicity() || q->Spin().Partner()!=NULL || w->Spin().Partner()!=NULL) nbad++;
      else {
        if (q->Spin().Helicity()>0) nplus++;
        double th(0.), ph(0.);
        spin.AxisAngles(q,0,cl->AngularMomentum(),th,ph);
        if (std::fabs(th)>1.e-6) nround++;            // +e3: theta = 0
        //! the reflection in the pair's rest frame, each spin seen from its
        //! own canonical frame (Pair_Spin::ToCanonical)
        const Vec4D P(q->Momentum()+w->Momentum());
        const Vec3D hq(Spin_Transport::ToFrame(double(q->Spin().Helicity())*
                                               q->Spin().Axis(),q->Momentum(),P));
        Vec3D wantb(Spin_Transport::FromFrame(TPZ::Reflect(hq,kq),w->Momentum(),P));
        if (!w->Spin().HasHelicity() || w->Spin().Helicity()!=1 ||
            (w->Spin().Axis()-wantb).Abs()>1.e-9) nbad++;
      }
      delete q; delete s; delete w; delete cl;
    }
    snprintf(buf,sizeof(buf),"(%ld of %d positive, %ld off e3, %ld bad)",nplus,N,nround,nbad);
    chk("Cluster_Spin: resolved on e3, partner reflected",
        nbad==0 && nround==0 && std::fabs(nplus-N/2.)<5.*sqrt(N/4.),buf);
  }

  printf("=== 10. spin transport and gluon estimates ===\n");
  {
    typedef Spin_Transport ST;
    const double m(0.3);
    Vec4D q(sqrt(1.25+m*m),0.5,0.,1.), Q(6.,0.4,0.3,-0.5);
    Vec3D n(0.6,0.,0.8);
    Vec3D back(ST::FromFrame(ST::ToFrame(n,q,Q),q,Q));
    chk("ToFrame and FromFrame invert each other",(back-n).Abs()<1.e-12);
    //! a helicity state under a recoil that turns the momentum in Q's frame
    Proto_Particle * p(new Proto_Particle(Flavour(kf_u),q));
    p->SetHelicity(1);
    Vec4D qc(q), pc; Poincare cms(Q); cms.Boost(qc);
    Vec3D d(qc), dn(0.3,-0.2,1.); dn = dn/dn.Abs();
    double pm(1.3*Vec3D(qc).Abs());
    pc = Vec4D(sqrt(pm*pm+m*m),pm*dn); cms.BoostBack(pc);
    ST::Move(p,pc,Q,true);
    Vec3D nq(ST::ToFrame(p->Spin().Axis(),p->Momentum(),Q));
    Vec4D pq(p->Momentum()); cms.Boost(pq);
    Vec3D ph(Vec3D(pq)/Vec3D(pq).Abs());
    Vec3D h0(ST::ToFrame(Vec3D(q)/Vec3D(q).Abs(),q,Q));
    Vec3D d0(d/d.Abs());
    snprintf(buf,sizeof(buf),"(before %.6f, after %.6f)",h0*d0,nq*ph);
    chk("recoil keeps the helicity seen from the dipole",
        std::fabs(nq*ph-h0*d0)<1.e-9 && p->Spin().Helicity()==1,buf);
    Proto_Particle * r(new Proto_Particle(Flavour(kf_u),q));
    r->SetHelicity(1);
    Vec3D a0(r->Spin().Axis());
    ST::Move(r,pc,Q,false);
    chk("switched off, the canonical axis stays",(r->Spin().Axis()-a0).Abs()<1.e-15);
    delete p; delete r;
    //! a shower gluon guessed from a massless quark of helicity h
    Proto_Particle * e(new Proto_Particle(Flavour(kf_u),Vec4D(3.,0.,0.,3.)));
    Proto_Particle * g(new Proto_Particle(Flavour(kf_gluon),Vec4D(1.,0.,0.6,0.8)));
    bool okz(true);
    for (int h=-1;h<=1;h+=2) for (double z=0.2;z<0.95;z+=0.25) {
      e->SetHelicity(h);
      double zeta(0.); Vec3D lp;
      Emission_Polarisation::Estimate(e,g->Momentum(),z,0.5,0.,zeta,lp);
      const double lin(lp.Abs());
      if (std::fabs(zeta-h*(1.-z*z)/(1.+z*z))>1.e-12 ||
          std::fabs(lin-2.*z/(1.+z*z))>1.e-12) okz = false;
    }
    chk("estimate from a quark: zeta2 = h(1-z^2)/(1+z^2), l = 2z/(1+z^2)",okz);
    delete e; delete g;
    //! from a gluon of circular degree c: its two final helicities weighted by
    //! (1 +- c)/2, so the gluon's zeta2 scales with c and its linear degree not
    Proto_Particle * eg(new Proto_Particle(Flavour(kf_gluon),Vec4D(3.,0.,0.,3.)));
    Proto_Particle * g2(new Proto_Particle(Flavour(kf_gluon),Vec4D(1.,0.,0.6,0.8)));
    bool okg(true);
    for (double z=0.2;z<0.95;z+=0.25) {
      double z1(0.), zc(0.); Vec3D l1, lc;
      eg->Spin().SetCircular(1.);
      Emission_Polarisation::Estimate(eg,g2->Momentum(),z,0.5,0.,z1,l1);
      for (double c : {-1.,-0.4,0.,0.7}) {
        eg->Spin().SetCircular(c);
        if (!Emission_Polarisation::Estimate(eg,g2->Momentum(),z,0.5,0.,zc,lc) ||
            std::fabs(zc-c*z1)>1.e-12 || std::fabs(lc.Abs()-l1.Abs())>1.e-12) okg = false;
      }
    }
    chk("estimate from a gluon: zeta2 scales with the emitter's, the linear degree not",okg);
    delete eg; delete g2;
  }

  printf("=== 11. entangled pairs and density matrices ===\n");
  {
    typedef std::complex<double> Cx;
    //! the exact g -> q qbar state against the kernel's channels, collinear
    const double m(0.005), E(1000.), z(0.3), kt(0.05);
    Vec4D pq(sqrt(sqr(z*E)+kt*kt+m*m),kt,0.,z*E), pb(sqrt(sqr((1.-z)*E)+kt*kt+m*m),-kt,0.,(1.-z)*E);
    Proto_Particle g(Flavour(kf_gluon),pq+pb); g.Spin().SetCircular(1.);
    std::shared_ptr<Pair_State> st(Pair_Spin::Build(&g,pq,pb));
    double w[3] = {std::norm(st->a[0][1]),std::norm(st->a[1][0]),std::norm(st->a[0][0])};
    double W[3] = {kt*kt*z*z,kt*kt*(1.-z)*(1.-z),m*m}, sw(w[0]+w[1]+w[2]), sW(W[0]+W[1]+W[2]);
    snprintf(buf,sizeof(buf),"(+- %.5f/%.5f, -+ %.5f/%.5f, ++ %.5f/%.5f)",w[0]/sw,W[0]/sW,w[1]/sw,W[1]/sW,w[2]/sw,W[2]/sW);
    chk("g+ -> q qbar: exact populations are the kernel's, collinear",
        std::fabs(w[0]/sw-W[0]/sW)<1.e-3 && std::fabs(w[1]/sw-W[1]/sW)<1.e-3 &&
        std::fabs(w[2]/sw-W[2]/sW)<1.e-3,buf);
    //! linear polarisation: the rate's azimuthal factor
    double worst(0.);
    for (double dphi : {0.,0.5,1.0,1.4}) {
      const double k10(10.);
      Vec4D a(sqrt(sqr(z*k10)+kt*kt+m*m),kt*cos(dphi),kt*sin(dphi),z*k10);
      Vec4D b(sqrt(sqr((1.-z)*k10)+kt*kt+m*m),-kt*cos(dphi),-kt*sin(dphi),(1.-z)*k10);
      Vec3D k(Vec3D(a)+Vec3D(b)); k = k/k.Abs();
      Vec3D e(1.,0.,0.); e -= (e*k)*k; e = e/e.Abs(); Vec3D ey(cross(k,e));
      Cx ex3[3] = {e[0],e[1],e[2]}, ey3[3] = {ey[0],ey[1],ey[2]}, M[2][2];
      double rx(0.), ry(0.);
      Pair_Spin::Amplitudes(a,b,ex3,e,ey,k,M);
      for (auto & r : M) for (auto & c : r) rx += std::norm(c);
      Pair_Spin::Amplitudes(a,b,ey3,e,ey,k,M);
      for (auto & r : M) for (auto & c : r) ry += std::norm(c);
      double want(1.-2.*z*(1.-z)*cos(2.*dphi)*kt*kt/((z*z+sqr(1.-z))*kt*kt+m*m));
      worst = std::max(worst,std::fabs(rx/(0.5*(rx+ry))-want));
    }
    snprintf(buf,sizeof(buf),"(worst %.1e)",worst);
    chk("linear polarisation: the azimuthal factor of the kernel",worst<1.e-3,buf);
    //! Born-rule resolution and the conditional state
    Proto_Particle * x(new Proto_Particle(Flavour(kf_u),pq));
    Proto_Particle * y(new Proto_Particle(Flavour(kf_u).Bar(),pb));
    Vec3D n(0.6,0.,0.8), b0(st->Marginal(0));
    double pu(0.5*(1.+b0*n));
    long up(0); const int N(20000); bool cond(true);
    for (int i=0;i<N;i++) {
      x->Spin().Link(y->Spin(),st,0);
      Vec3D bu, bd; st->Project(0,n,0,bu); st->Project(0,n,1,bd);
      int h(Pair_Spin::Resolve(x,n));
      if (h>0) up++;
      if (!y->Spin().HasHelicity() || (y->Spin().Axis()-(h>0 ? bu : bd)/(h>0 ? bu : bd).Abs()).Abs()>1.e-9)
        cond = false;
      delete x; delete y;
      x = new Proto_Particle(Flavour(kf_u),pq); y = new Proto_Particle(Flavour(kf_u).Bar(),pb);
    }
    snprintf(buf,sizeof(buf),"(up %.4f, (1+b.n)/2 = %.4f)",double(up)/N,pu);
    chk("resolution: Born probability, partner in the conditional state",
        cond && std::fabs(double(up)/N-pu)<5.*sqrt(pu*(1.-pu)/N),buf);
    //! a slot rotated with its frame keeps its Bloch vector in that frame
    std::shared_ptr<Pair_State> s2(new Pair_State(*st));
    Vec3D bx(s2->InFrame(s2->Marginal(1)));
    Vec3D fz(0.,0.6,0.8), fx(1.,0.,0.); fx -= (fx*fz)*fz; fx = fx/fx.Abs();
    s2->RotateSlot(1,fx,cross(fz,fx),fz);
    Vec3D after(s2->Marginal(1)), want3(bx[0]*fx+bx[1]*cross(fz,fx)+bx[2]*fz);
    chk("a rotated slot carries its Bloch vector with the frame",(after-want3).Abs()<1.e-12);
    //! a broken link hands the partner its marginal
    long alongb(0); Vec3D b1(st->Marginal(1)); const double r1(b1.Abs());
    for (int i=0;i<N;i++) {
      x->Spin().Link(y->Spin(),st,0);
      x->SetHelicity(1);
      if (y->Spin().HasHelicity() && y->Spin().Helicity()>0 && (y->Spin().Axis()-b1/r1).Abs()<1.e-9) alongb++;
      delete x; delete y;
      x = new Proto_Particle(Flavour(kf_u),pq); y = new Proto_Particle(Flavour(kf_u).Bar(),pb);
    }
    snprintf(buf,sizeof(buf),"(along b %.4f, (1+|b|)/2 = %.4f)",double(alongb)/N,0.5*(1.+r1));
    chk("a broken link gives the partner its reduced state",
        std::fabs(double(alongb)/N-0.5*(1.+r1))<5.*sqrt(0.25/N),buf);
    delete x; delete y;
    //! a density matrix rotated into the event frame
    std::vector<Cx> up2 = {1.,0.,0.,0.};
    Vec3D Z(0.6,0.,0.8), X(0.8,0.,-0.6);
    Spin_Density sd(Spin_Density::FromFrame(1,up2,X,cross(Z,X),Z));
    //! rho = (1 + sigma.Z)/2: rho_00 = (1+Zz)/2, rho_01 = (Zx - i Zy)/2
    chk("spin density: a pure state rotated with its frame",
        std::fabs(sd(0,0).real()-0.5*(1.+Z[2]))<1.e-12 &&
        std::abs(sd(0,1)-Cx(0.5*Z[0],-0.5*Z[1]))<1.e-12);
  }

  printf("=== 5. consistency on every cluster above ===\n");
  snprintf(buf,sizeof(buf),"(%d inconsistent)",g_bad);
  chk("|l-S| <= J <= l+S and P = +-1 throughout",g_bad==0,buf);

  printf("\n%d checks, %d failed\n",g_checks,g_fail);
  return g_fail ? 1 : 0;
}
