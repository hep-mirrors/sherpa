#ifndef SPINDLE_Tools_Pair_Spin_H
#define SPINDLE_Tools_Pair_Spin_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include <complex>
#include <memory>
#include <cmath>

namespace SPINDLE {
  /*!
    The spins of the pairs a gluon splits into: the exact state of a quark
    pair, built, linked and resolved (Pair_Spin), the helicities of a quark or
    vector-diquark pair from the polarised kernels (Pair_Kernel), and the
    choice between them (Pair_Spin::Assign).
  */
  class Pair_Spin {
  public:
    /*!
      The linear polarisation a gluon's split uses: the gluon's own with
      linear_gluon_polarisation on, none without.  The gluon keeps it either
      way, as the record of its emission plane.
    */
    static ATOOLS::Vec3D UsedLinearPol(const ATOOLS::Vec3D & lpol) {
      return hadpars->Switch("linear_gluon_polarisation") ?
             lpol : ATOOLS::Vec3D(0.,0.,0.);
    }

    static ATOOLS::Vec3D UsedLinearPol(const Proto_Particle * g) {
      return UsedLinearPol(g->Spin().LinearPol());
    }

    /*!
      The spin state of a quark pair from a polarised gluon, g -> q qbar: the
      tree-level amplitude with massive spinors quantised along the pair's
      direction, weighted by the gluon's density matrix from its Stokes
      parameters.
    */
    typedef std::complex<double> C;

    //! the amplitudes M(s_q, s_qbar) for a gluon in the pure state eps
    static void Amplitudes(const ATOOLS::Vec4D & pq,const ATOOLS::Vec4D & pqb,
                           const C eps[3],const ATOOLS::Vec3D & ex,
                           const ATOOLS::Vec3D & ey,const ATOOLS::Vec3D & ez,
                           C M[2][2]) {
      C U[2][2]; Pair_State::SU2(ex,ey,ez,U);
      const C chi[2][2] = {{U[0][0],U[1][0]},{U[0][1],U[1][1]}};
      //! eta_s = -i sigma_2 chi_s^* = U (-i sigma_2) e_s
      const C eta[2][2] = {{U[0][1],U[1][1]},{-U[0][0],-U[1][0]}};
      for (int s=0;s<2;s++) for (int t=0;t<2;t++) {
        C u[4], v[4];
        Spinor(pq,chi[s],false,u); Spinor(pqb,eta[t],true,v);
        M[s][t] = Current(u,eps,v);
      }
    }

    /*!
      The pair's state, the quark in slot 0 and the antiquark in slot 1.  A
      null pointer if the momenta leave no direction.
    */
    static std::shared_ptr<Pair_State> Build(const Proto_Particle * g,
                                             const ATOOLS::Vec4D & pq,
                                             const ATOOLS::Vec4D & pqb) {
      ATOOLS::Vec3D k(ATOOLS::Vec3D(pq)+ATOOLS::Vec3D(pqb));
      if (k.Abs()<=0.) return std::shared_ptr<Pair_State>();
      k = k/k.Abs();
      ATOOLS::Vec3D e(UsedLinearPol(g));
      double l(std::min(e.Abs(),1.));
      e -= (e*k)*k;
      if (e.Abs()<1.e-9 || l<1.e-12) {
        ATOOLS::Vec3D t(std::fabs(k[2])<0.9 ? ATOOLS::Vec3D(0.,0.,1.)
                        : ATOOLS::Vec3D(1.,0.,0.));
        e = cross(t,k); l = 0.;
      }
      e = e/e.Abs();
      const ATOOLS::Vec3D ey(cross(k,e));
      double zc(g->Spin().Circular());
      //! rho in the (e, ey) basis and one of its eigenstates
      const double a(0.5*(1.+l)), d(0.5*(1.-l));
      const C b(0.,-0.5*zc);
      const double hm(0.5*(a-d)), r(std::sqrt(hm*hm+std::norm(b)));
      const double lp(0.5*(a+d)+r);
      const bool up(ATOOLS::ran->Get()<lp);
      const double lam(up ? lp : 0.5*(a+d)-r);
      C cx, cy;
      if (std::abs(b)>1.e-14) { cx = b; cy = lam-a; }
      else if (up==(a>=d)) { cx = 1.; cy = 0.; }
      else { cx = 0.; cy = 1.; }
      const double cn(std::sqrt(std::norm(cx)+std::norm(cy)));
      cx /= cn; cy /= cn;
      const C eps[3] = {cx*e[0]+cy*ey[0],cx*e[1]+cy*ey[1],cx*e[2]+cy*ey[2]};
      std::shared_ptr<Pair_State> st(new Pair_State());
      st->ex = e; st->ey = ey; st->ez = k;
      Amplitudes(pq,pqb,eps,e,ey,k,st->a);
      double nn(0.);
      for (int s=0;s<2;s++) for (int t=0;t<2;t++) nn += std::norm(st->a[s][t]);
      if (!(nn>0.)) return std::shared_ptr<Pair_State>();
      for (int s=0;s<2;s++) for (int t=0;t<2;t++) st->a[s][t] /= std::sqrt(nn);
      return st;
    }

    /*!
      The spin state of a quark pair created in the 3P0 model: the triplet
      |1,0> along the pair's relative momentum in its rest frame, each
      parton alone unpolarised, and each parton's spin Wigner-rotated to its
      own canonical frame.
    */
    //! pair_spin_model
    enum Model3P0 { perturbative = 0, three_p_zero = 1, below_scale = 2 };

    //! does 3P0 apply to a pair of spin s2/2 with this kT^2?
    static bool Applies3P0(const int & model,const int & s2,const double & kt2,
                           const double & scale) {
      if (s2!=1) return false;
      if (model==three_p_zero) return true;
      return model==below_scale && kt2<scale;
    }

    //! the direction of a's momentum in the pair's rest frame
    static ATOOLS::Vec3D RelativeAxis(const ATOOLS::Vec4D & pa,
                                      const ATOOLS::Vec4D & pb) {
      ATOOLS::Vec4D P = pa+pb, a = pa;
      if (P.Abs2()>0.) { ATOOLS::Poincare cms(P); cms.Boost(a); }
      ATOOLS::Vec3D k = ATOOLS::Vec3D(a);
      const double n = k.Abs();
      return n>0. ? (1./n)*k : ATOOLS::Vec3D(0.,0.,0.);
    }

    //! n reflected in the plane perpendicular to the unit vector k
    static ATOOLS::Vec3D Reflect(const ATOOLS::Vec3D & n,
                                 const ATOOLS::Vec3D & k) {
      return n-(2.*(n*k))*k;
    }

    /*!
      Link a and b, the pair just made with momenta pa and pb: |1,0> along
      their relative direction k in the pair's rest frame, each slot's spin
      then carried to its parton's canonical frame (ToCanonical).
    */
    static void Link3P0(Proto_Particle * a,Proto_Particle * b,
                        const ATOOLS::Vec4D & pa,const ATOOLS::Vec4D & pb) {
      const ATOOLS::Vec3D k(RelativeAxis(pa,pb));
      if (!(k.Abs()>0.)) return;
      std::shared_ptr<Pair_State> st(State3P0(k));
      ToCanonical(*st,0,pa,pa+pb);
      ToCanonical(*st,1,pb,pa+pb);
      a->Spin().Link(b->Spin(),st,0);
    }

    /*!
      Slot k of a state given in the rest frame of P, its parton at event-
      frame momentum p: the frame's axes as the parton's rest frame reached
      from the event sees them (Spin_Transport::FromFrame), and the slot's
      spin rotated onto them, the Wigner rotation of the boost out of P.
    */
    static void ToCanonical(Pair_State & st,const int & k,const ATOOLS::Vec4D & p,
                            const ATOOLS::Vec4D & P) {
      ATOOLS::Vec3D fz = Spin_Transport::FromFrame(st.ez,p,P);
      ATOOLS::Vec3D fx = Spin_Transport::FromFrame(st.ex,p,P);
      fx = fx-(fx*fz)*fz;
      if (!(fx.Abs()>1.e-12)) return;
      fx = fx/fx.Abs();
      st.RotateSlot(k,fx,cross(fz,fx),fz);
    }

    /*!
        Resolving an entangled pair (Pair_State): the parton p is found with its
        spin up or down along the event-frame axis n -- with the Born
        probability of its share of the state, or as `forced` (+1 or -1) -- and
        its partner, if still unpolarised, is left in the conditional pure state.
        The link is cleared.  Returns p's outcome, 0 if p carries no state.
      */
    static int Resolve(Proto_Particle * p,const ATOOLS::Vec3D & n,
                       const int & forced=0) {
      const Pair_State * st(p->Spin().Pair());
      if (st==NULL) return 0;
      const int slot(p->Spin().Slot());
      Spin_State * q(p->Spin().Partner());
      ATOOLS::Vec3D bu, bd;
      const double pu(st->Project(slot,n,0,bu)), pd(st->Project(slot,n,1,bd));
      int h(forced);
      if (h==0) h = (ATOOLS::ran->Get()*(pu+pd)<pu) ? 1 : -1;
      const ATOOLS::Vec3D b(h>0 ? bu : bd);
      p->Spin().SetSpinState(h,n);
      if (q!=NULL && !q->HasHelicity() && b.Abs()>0.) q->SetSpinState(1,b);
      p->Spin().Unlink();
      return h;
    }

    /*!
      Link a quark pair x, y in the exact spin state of g -> q qbar at px, py
      (Build), the quark in slot 0.  False if the momenta leave no state.
    */
    static bool LinkPerturbative(const Proto_Particle * gluon,
                                 Proto_Particle * x,const ATOOLS::Vec4D & px,
                                 Proto_Particle * y,const ATOOLS::Vec4D & py);

    /*!
      The spins of a pair a, b the gluon split into, at momenta pa, pb with
      masses ma, mb and relative kT^2 kt2: a 3P0 pair unpolarised and linked
      (pair_spin_model, pair_3p0_kt2 = scale); a quark pair linked in its
      perturbative state (pair_entanglement = entangle); otherwise both
      helicities from the polarised kernels, along pa and pb, unset only for
      a degenerate pair; a scalar diquark pair helicity 0.
    */
    static void Assign(const Proto_Particle * gluon,Proto_Particle * a,
                       Proto_Particle * b,const ATOOLS::Vec4D & pa,
                       const ATOOLS::Vec4D & pb,const double & ma,
                       const double & mb,const double & kt2,const int & model,
                       const double & scale,const bool & entangle);

  private:
    //! sigma.v times a two-spinor, for a complex three-vector v
    static void SigmaDot(const C v[3],const C in[2],C out[2]) {
      out[0] = v[2]*in[0]+(v[0]-C(0.,1.)*v[1])*in[1];
      out[1] = (v[0]+C(0.,1.)*v[1])*in[0]-v[2]*in[1];
    }

    //! the Dirac spinor u (or v) of momentum p for the two-spinor c
    static void Spinor(const ATOOLS::Vec4D & p,const C c[2],const bool & anti,
                       C out[4]) {
      const double m(std::sqrt(std::max(p.Abs2(),0.)));
      const double E(p[0]), n(std::sqrt(E+m));
      const C pv[3] = {p[1],p[2],p[3]};
      C sp[2]; SigmaDot(pv,c,sp);
      for (int i=0;i<2;i++) {
        if (!anti) { out[i] = n*c[i];         out[i+2] = n*sp[i]/(E+m); }
        else       { out[i] = n*sp[i]/(E+m);  out[i+2] = n*c[i]; }
      }
    }

    //! ubar(u) gamma.eps v for a purely spatial eps:
    //! -(u_up^+ s.e v_dn + u_dn^+ s.e v_up)
    static C Current(const C u[4],const C eps[3],const C v[4]) {
      C a[2], b[2];
      const C vdn[2] = {v[2],v[3]}, vup[2] = {v[0],v[1]};
      SigmaDot(eps,vdn,a); SigmaDot(eps,vup,b);
      return -(std::conj(u[0])*a[0]+std::conj(u[1])*a[1]+
               std::conj(u[2])*b[0]+std::conj(u[3])*b[1]);
    }

    //! the 3P0 state: |1,0> along k, in a frame with ez = k
    static std::shared_ptr<Pair_State> State3P0(const ATOOLS::Vec3D & k) {
      std::shared_ptr<Pair_State> st(new Pair_State());
      st->ez = k;
      ATOOLS::Vec3D t(std::fabs(k[2])<0.9 ? ATOOLS::Vec3D(0.,0.,1.)
                      : ATOOLS::Vec3D(1.,0.,0.));
      st->ex = cross(t,k); st->ex = st->ex/st->ex.Abs();
      st->ey = cross(k,st->ex);
      st->a[0][1] = st->a[1][0] = 1./std::sqrt(2.);
      return st;
    }
  };

  /*!
    The helicities of a pair a polarised gluon splits into, quarks (s2 = 1)
    or vector diquarks (s2 = 2), from the polarised massive splitting kernels
    and the gluon's density matrix.  The kernels are written out in the
    algorithm note.
  */
  class Pair_Kernel {
  public:
    //! the parent's polarisation: circular zeta_2, and the linear degree l
    //! together with the cosine of 2 dphi for this pair's orientation
    struct Parent {
      double zc, lin, cos2dphi;
      Parent() : zc(0.), lin(0.), cos2dphi(0.) {}
    };
    //! the pair's kinematics
    struct Pair {
      double z, kt2, ma2, mb2;
      Pair() : z(0.5), kt2(0.), ma2(0.), mb2(0.) {}
    };
    //! the rescaled denominator kt^2, Eq. 4.6 with a massless parent
    static double KTilde2(const Pair & k) {
      return k.kt2+(1.-k.z)*k.ma2+k.z*k.mb2;
    }
    //! W for one parent helicity lam = +-1, as in the tables above
    static double W(const int & s2,const int & lam,const int & la2,
                    const int & lb2,const Pair & k) {
      const double z = k.z, zb = 1.-k.z, m2 = 0.5*(k.ma2+k.mb2);
      if (z<=0. || zb<=0.) return 0.;
      if (s2==1) {
        if (la2==lam && lb2==-lam)  return k.kt2*z*z;
        if (la2==-lam && lb2==lam)  return k.kt2*zb*zb;
        if (la2==lam && lb2==lam)   return m2;
        return 0.;
      }
      const int ta = la2/2, tb = lb2/2;     // +-1 transverse, 0 longitudinal
      if (ta!=0 && tb!=0) {
        if (ta==lam && tb==lam)   return k.kt2/(z*zb);
        if (ta==lam && tb==-lam)  return k.kt2*z*z*z/zb;
        if (ta==-lam && tb==lam)  return k.kt2*zb*zb*zb/z;
        return 0.;
      }
      if (ta==0 && tb!=0) return tb==lam ? 2.*m2*zb/z : 0.;
      if (ta!=0 && tb==0) return ta==lam ? 2.*m2*z/zb : 0.;
      return k.kt2*z*zb;
    }
    /*!
      dP/dz dkT^2 for the final helicities 2lam_a = la2 and 2lam_b = lb2 of a
      spin-s2/2 pair, up to the coupling
      and colour factor: the parent-averaged W plus the linear-polarisation
      interference, over kt^4.
    */
    static double Weight(const int & s2,const int & la2,const int & lb2,
                         const Pair & k,const Parent & p) {
      const double kt2t = KTilde2(k);
      if (kt2t<=0.) return 0.;
      const double pp = 0.5*(1.+p.zc), pm = 0.5*(1.-p.zc);
      double w = pp*W(s2,1,la2,lb2,k)+pm*W(s2,-1,la2,lb2,k);
      const bool both = (la2==-lb2 && la2!=0) || (la2==0 && lb2==0);
      if (both) {
        const double lmax = std::sqrt(std::max(0.,1.-p.zc*p.zc));
        const double l = std::min(std::fabs(p.lin),lmax);
        const double sign = s2==1 ? -1. : 1.;
        w += sign*l*k.kt2*k.z*(1.-k.z)*p.cos2dphi;
      }
      return w>0. ? w/(kt2t*kt2t) : 0.;
    }
    //! the final states a vector pair can reach besides (0,0), and the four
    //! a quark pair can, as (2lam_a, 2lam_b)
    static const int (&States())[8][2] {
      static const int s[8][2] = {{2,2},{2,-2},{-2,2},{-2,-2},
                                  {0,2},{0,-2},{2,0},{-2,0}};
      return s;
    }
    static const int (&QuarkStates())[4][2] {
      static const int s[4][2] = {{1,-1},{-1,1},{1,1},{-1,-1}};
      return s;
    }
    //! the pair's z and kT^2 from the two momenta, z the three-momentum
    //! fraction of a (Chen-Han-Tweedie Eq. 2.4)
    static Pair Kinematics(const ATOOLS::Vec4D & pa,const ATOOLS::Vec4D & pb,
                           const double & ma,const double & mb) {
      Pair k;
      const double qa = ATOOLS::Vec3D(pa).Abs(), qb = ATOOLS::Vec3D(pb).Abs();
      k.z   = (qa+qb>0.) ? qa/(qa+qb) : 0.5;
      k.kt2 = Splitting_Kinematics::PairKT2(pa,pb);
      k.ma2 = ma*ma; k.mb2 = mb*mb;
      return k;
    }
    /*!
      The gluon's polarisation as seen by this pair: its circular degree
      zeta_2; the linear degree of the polarisation the split uses
      (Pair_Spin::UsedLinearPol), and the cosine of 2 dphi between that axis
      and a's kT, both projected transverse to the pair.
    */
    static Parent Polarisation(const Proto_Particle * g,
                               const ATOOLS::Vec4D & pa,
                               const ATOOLS::Vec4D & pb) {
      Parent p;
      if (g==NULL) return p;
      p.zc = g->Spin().Circular();
      if (p.zc>1.) p.zc = 1.;
      if (p.zc<-1.) p.zc = -1.;
      const ATOOLS::Vec3D P = ATOOLS::Vec3D(pa+pb), lp = Pair_Spin::UsedLinearPol(g);
      const double P2 = P*P, l = lp.Abs();
      if (P2<=0. || l<=0.) return p;
      const ATOOLS::Vec3D a = ATOOLS::Vec3D(pa);
      const ATOOLS::Vec3D kt = a-((a*P)/P2)*P, et = lp-((lp*P)/P2)*P;
      const double nk = kt.Abs(), ne = et.Abs();
      if (nk<=0. || ne<=0.) return p;
      const double c = (kt*et)/(nk*ne);
      p.lin = l; p.cos2dphi = 2.*c*c-1.;
      return p;
    }
    /*!
      Draw 2lam_a and 2lam_b for the spin-s2/2 pair (a, b) the gluon g split
      into.  One random number.  False, with both left at 0, if no state has
      weight -- only for a degenerate pair at z = 0 or 1.
    */
    static bool Draw(const int & s2,const Proto_Particle * g,
                     const ATOOLS::Vec4D & pa,const ATOOLS::Vec4D & pb,
                     const double & ma,const double & mb,int & la2,int & lb2) {
      la2 = lb2 = 0;
      const Pair k = Kinematics(pa,pb,ma,mb);
      const Parent p = Polarisation(g,pa,pb);
      if (s2==1) {
        double w[4];
        for (int i=0;i<4;i++)
          w[i] = Weight(1,QuarkStates()[i][0],QuarkStates()[i][1],k,p);
        const size_t i = Weighted_Draw::Index(w,4);
        if (i>=4) return false;
        la2 = QuarkStates()[i][0]; lb2 = QuarkStates()[i][1];
        return true;
      }
      double w[9];
      for (int i=0;i<8;i++) w[i] = Weight(2,States()[i][0],States()[i][1],k,p);
      w[8] = Weight(2,0,0,k,p);
      const size_t i = Weighted_Draw::Index(w,9);
      if (i>=9) return false;
      if (i<8) { la2 = States()[i][0]; lb2 = States()[i][1]; }
      return true;
    }
  };

  inline bool Pair_Spin::LinkPerturbative(const Proto_Particle * gluon,
                                          Proto_Particle * x,const ATOOLS::Vec4D & px,
                                          Proto_Particle * y,const ATOOLS::Vec4D & py) {
    const bool xq = !x->Flavour().IsAnti();
    std::shared_ptr<Pair_State> st = xq ? Build(gluon,px,py)
                                        : Build(gluon,py,px);
    if (!st) return false;
    if (xq) x->Spin().Link(y->Spin(),st,0); else y->Spin().Link(x->Spin(),st,0);
    return true;
  }

  //! after Pair_Kernel, whose Draw it uses
  inline void Pair_Spin::Assign(const Proto_Particle * gluon,Proto_Particle * a,
                                Proto_Particle * b,const ATOOLS::Vec4D & pa,
                                const ATOOLS::Vec4D & pb,const double & ma,
                                const double & mb,const double & kt2,const int & model,
                                const double & scale,const bool & entangle) {
    const int s2 = Spin_Coupling::TwoSpin(a->Flavour());
    if (Applies3P0(model,s2,kt2,scale)) { Link3P0(a,b,pa,pb); return; }
    if (s2==1 && entangle && LinkPerturbative(gluon,a,pa,b,pb)) return;
    if (s2==1 || s2==2) {
      int la2 = 0, lb2 = 0;
      if (Pair_Kernel::Draw(s2,gluon,pa,pb,ma,mb,la2,lb2)) {
        a->Spin().SetHelicity(la2,ATOOLS::Vec3D(pa));
        b->Spin().SetHelicity(lb2,ATOOLS::Vec3D(pb));
      }
      return;
    }
    a->Spin().SetHelicity(0,ATOOLS::Vec3D(pa));
    b->Spin().SetHelicity(0,ATOOLS::Vec3D(pb));
  }
}
#endif
