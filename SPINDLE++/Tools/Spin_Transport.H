#ifndef SPINDLE_Tools_Spin_Transport_H
#define SPINDLE_Tools_Spin_Transport_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include "ATOOLS/Math/Poincare.H"
#include <cmath>

namespace SPINDLE {
  /*!
    The spin of a parton whose momentum a recoil changes: the canonical
    axis carried through the recoil's Lorentz transformation, a rotation of
    the momentum's direction in the frame of the system Q it happens in
    followed by a collinear boost, i.e. the Wigner rotation of the recoil.
    With spin_recoil_rotation off the axis is kept; a massless parton's spin
    follows its momentum.
  */
  class Spin_Transport {
  public:
    //! the canonical axis n of a parton with momentum q, seen from the rest
    //! frame of Q: s = L(q)(0,n), boosted, and the boost to rest undone there
    static ATOOLS::Vec3D ToFrame(const ATOOLS::Vec3D & n,
                                 const ATOOLS::Vec4D & q,
                                 const ATOOLS::Vec4D & Q) {
      const double m2(q.Abs2());
      if (m2<=1.e-12) return n;
      const double m(std::sqrt(m2));
      ATOOLS::Vec3D pv(q);
      const double pn(pv*n);
      ATOOLS::Vec4D s(pn/m,n+(pn/(m*(q[0]+m)))*pv), qc(q);
      ATOOLS::Poincare cms(Q);
      cms.Boost(s); cms.Boost(qc);
      ATOOLS::Vec3D nc(ATOOLS::Vec3D(s)-(s[0]/(qc[0]+m))*ATOOLS::Vec3D(qc));
      const double a(nc.Abs());
      return a>0. ? nc/a : n;
    }

    //! the inverse: a canonical axis in Q's frame back to the event frame,
    //! for a parton of event-frame momentum q
    static ATOOLS::Vec3D FromFrame(const ATOOLS::Vec3D & nc,
                                   const ATOOLS::Vec4D & q,
                                   const ATOOLS::Vec4D & Q) {
      const double m2(q.Abs2());
      if (m2<=1.e-12) return nc;
      const double m(std::sqrt(m2));
      ATOOLS::Poincare cms(Q);
      ATOOLS::Vec4D qc(q);
      cms.Boost(qc);
      ATOOLS::Vec3D pc(qc);
      const double pn(pc*nc);
      ATOOLS::Vec4D s(pn/m,nc+(pn/(m*(qc[0]+m)))*pc);
      cms.BoostBack(s);
      ATOOLS::Vec3D n(ATOOLS::Vec3D(s)-(s[0]/(q[0]+m))*ATOOLS::Vec3D(q));
      const double a(n.Abs());
      return a>0. ? n/a : nc;
    }

    /*!
      Give p the momentum pnew, transporting its spin, or its slot of an
      entangled pair's state, through the recoil in the frame of Q when
      rotate is on.  Partons without a spin state, and a massless parton's
      helicity, need nothing but the new direction.
    */
    static void Move(Proto_Particle * p,const ATOOLS::Vec4D & pnew,
                     const ATOOLS::Vec4D & Q,const bool & rotate) {
      //! a parton still entangled with its partner carries its share of the
      //! pair's state: that slot is rotated by the same Wigner rotation
      if (rotate && !p->Spin().HasHelicity() && p->Spin().PairMutable()!=NULL &&
          p->Momentum().Abs2()>1.e-12 && pnew.Abs2()>1.e-12 && Q.Abs2()>0.) {
        Pair_State * st(p->Spin().PairMutable());
        const ATOOLS::Vec4D pold(p->Momentum());
        ATOOLS::Vec3D fx(Carry(st->ex,pold,pnew,Q));
        const ATOOLS::Vec3D fz(Carry(st->ez,pold,pnew,Q));
        fx -= (fx*fz)*fz; fx = fx/fx.Abs();
        st->RotateSlot(p->Spin().Slot(),fx,cross(fz,fx),fz);
        p->SetMomentum(pnew);
        return;
      }
      if (!rotate || !p->Spin().HasHelicity() || p->Spin().Axis().Abs()<=0.) {
        p->SetMomentum(pnew);
        return;
      }
      const ATOOLS::Vec4D pold(p->Momentum());
      const int h(p->Spin().Helicity());
      if (pold.Abs2()<=1.e-12 || pnew.Abs2()<=1.e-12 || Q.Abs2()<=0.) {
        p->SetMomentum(pnew);
        if (pnew.Abs2()<=1.e-12) p->Spin().SetSpinState(h,ATOOLS::Vec3D(pnew));
        return;
      }
      const ATOOLS::Vec3D n(Carry(p->Spin().Axis(),pold,pnew,Q));
      p->SetMomentum(pnew);
      p->Spin().SetSpinState(h,n);
    }

  private:
    //! v rotated by the rotation that takes the unit vector a onto b
    static ATOOLS::Vec3D Rotate(const ATOOLS::Vec3D & v,const ATOOLS::Vec3D & a,
                                const ATOOLS::Vec3D & b) {
      ATOOLS::Vec3D k(cross(a,b));
      const double s(k.Abs()), c(a*b);
      if (s<1.e-14) return c>0. ? v : (-1.)*v+(2.*(v*a))*a;
      k = k/s;
      return c*v+s*cross(k,v)+((1.-c)*(k*v))*k;
    }

    //! a unit canonical axis of a parton moving from pold to pnew, transported
    static ATOOLS::Vec3D Carry(const ATOOLS::Vec3D & v,
                               const ATOOLS::Vec4D & pold,
                               const ATOOLS::Vec4D & pnew,
                               const ATOOLS::Vec4D & Q) {
      ATOOLS::Vec3D nq(ToFrame(v,pold,Q));
      ATOOLS::Vec4D a(pold), b(pnew);
      ATOOLS::Poincare cms(Q);
      cms.Boost(a); cms.Boost(b);
      ATOOLS::Vec3D ah(a), bh(b);
      if (ah.Abs()>0. && bh.Abs()>0.) nq = Rotate(nq,ah/ah.Abs(),bh/bh.Abs());
      return FromFrame(nq,pnew,Q);
    }
  };
}
#endif
