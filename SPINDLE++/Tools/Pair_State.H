#ifndef SPINDLE_Tools_Pair_State_H
#define SPINDLE_Tools_Pair_State_H

#include "ATOOLS/Math/Vector.H"
#include <complex>
#include <cmath>

namespace SPINDLE {
  /*!
    The spin state of a pair of spin-1/2 partons created together, while it
    is still entangled: a pure state

        |psi> = sum_{s0,s1} a[s0][s1] |s0>|s1> ,

    with |s> the canonical spin states quantised along ez of the frame
    (ex, ey, ez), given in event coordinates; index 0 is spin +1/2, 1 is
    -1/2.  Slot 0 and slot 1 are the two partons.  ex fixes the phases of the
    spin-down states, so a state with frame Bloch vector (bx, by, bz) has the
    event-frame Bloch vector bx ex + by ey + bz ez.
  */
  class Pair_State {
  public:
    std::complex<double> a[2][2];
    ATOOLS::Vec3D ex, ey, ez;

    Pair_State() : ex(1.,0.,0.), ey(0.,1.,0.), ez(0.,0.,1.) {
      for (int i=0;i<2;i++) for (int j=0;j<2;j++) a[i][j] = 0.;
    }
    std::complex<double> A(const int & k,const int & s,const int & t) const {
      return k==0 ? a[s][t] : a[t][s];
    }
    //! the frame components of an event-frame vector
    ATOOLS::Vec3D InFrame(const ATOOLS::Vec3D & v) const {
      return ATOOLS::Vec3D(v*ex,v*ey,v*ez);
    }
    //! the event-frame vector of frame components
    ATOOLS::Vec3D OutOfFrame(const ATOOLS::Vec3D & b) const {
      return b[0]*ex+b[1]*ey+b[2]*ez;
    }
    //! the spin-up (s = 0) or spin-down (s = 1) spinor along frame direction n
    static void Spinor(const ATOOLS::Vec3D & n,const int & s,
                       std::complex<double> c[2]) {
      const double r(n.Abs());
      const double ct(r>0. ? n[2]/r : 1.);
      const double th(std::acos(std::max(-1.,std::min(1.,ct))));
      const double ph(std::atan2(n[1],n[0]));
      const std::complex<double> e(std::cos(ph),std::sin(ph));
      if (s==0) { c[0] = std::cos(th/2.);            c[1] = e*std::sin(th/2.); }
      else {
        c[0] = -std::conj(e)*std::sin(th/2.);
        c[1] = std::cos(th/2.);
      }
    }
    //! the event-frame Bloch vector of a single-spin state (b0, b1)
    ATOOLS::Vec3D Bloch(const std::complex<double> b[2]) const {
      const double nn(std::norm(b[0])+std::norm(b[1]));
      if (!(nn>0.)) return ATOOLS::Vec3D(0.,0.,0.);
      const std::complex<double> x(std::conj(b[0])*b[1]);
      return OutOfFrame(ATOOLS::Vec3D(2.*x.real()/nn,2.*x.imag()/nn,
                                      (std::norm(b[0])-std::norm(b[1]))/nn));
    }
    //! the event-frame Bloch vector of slot k's reduced state
    ATOOLS::Vec3D Marginal(const int & k) const {
      std::complex<double> r01(0.);
      double r00(0.), r11(0.);
      for (int t=0;t<2;t++) {
        r00 += std::norm(A(k,0,t)); r11 += std::norm(A(k,1,t));
        r01 += A(k,0,t)*std::conj(A(k,1,t));
      }
      const double tr(r00+r11);
      if (!(tr>0.)) return ATOOLS::Vec3D(0.,0.,0.);
      return OutOfFrame(ATOOLS::Vec3D(2.*r01.real()/tr,-2.*r01.imag()/tr,
                                      (r00-r11)/tr));
    }
    //! the SU(2) matrix of the rotation taking (x, y, z) onto (ex, ey, ez)
    static void SU2(const ATOOLS::Vec3D & ex,const ATOOLS::Vec3D & ey,
                    const ATOOLS::Vec3D & ez,std::complex<double> U[2][2]) {
      const double R[3][3] = {{ex[0],ey[0],ez[0]},{ex[1],ey[1],ez[1]},
                              {ex[2],ey[2],ez[2]}};
      double w, x, y, z;
      const double t(R[0][0]+R[1][1]+R[2][2]);
      if (t>0.) {
        const double s(2.*std::sqrt(t+1.));
        w = 0.25*s; x = (R[2][1]-R[1][2])/s; y = (R[0][2]-R[2][0])/s;
        z = (R[1][0]-R[0][1])/s;
      }
      else if (R[0][0]>R[1][1] && R[0][0]>R[2][2]) {
        const double s(2.*std::sqrt(1.+R[0][0]-R[1][1]-R[2][2]));
        w = (R[2][1]-R[1][2])/s; x = 0.25*s; y = (R[0][1]+R[1][0])/s;
        z = (R[0][2]+R[2][0])/s;
      }
      else if (R[1][1]>R[2][2]) {
        const double s(2.*std::sqrt(1.+R[1][1]-R[0][0]-R[2][2]));
        w = (R[0][2]-R[2][0])/s; x = (R[0][1]+R[1][0])/s; y = 0.25*s;
        z = (R[1][2]+R[2][1])/s;
      }
      else {
        const double s(2.*std::sqrt(1.+R[2][2]-R[0][0]-R[1][1]));
        w = (R[1][0]-R[0][1])/s; x = (R[0][2]+R[2][0])/s;
        y = (R[1][2]+R[2][1])/s; z = 0.25*s;
      }
      typedef std::complex<double> Cx;
      U[0][0] = Cx(w,-z);  U[0][1] = Cx(-y,-x);
      U[1][0] = Cx(y,-x);  U[1][1] = Cx(w,z);
    }
    /*!
      Rotate slot k's spin by the rotation that takes this frame's axes onto
      (fx, fy, fz): the single-spin unitary U(F)^+ U(F') in the frame basis,
      so a state whose event-frame Bloch vector was F b becomes F' b.
    */
    void RotateSlot(const int & k,const ATOOLS::Vec3D & fx,
                    const ATOOLS::Vec3D & fy,const ATOOLS::Vec3D & fz) {
      std::complex<double> U0[2][2], U1[2][2], W[2][2];
      SU2(ex,ey,ez,U0); SU2(fx,fy,fz,U1);
      for (int i=0;i<2;i++) for (int j=0;j<2;j++)
        W[i][j] = std::conj(U0[0][i])*U1[0][j]+std::conj(U0[1][i])*U1[1][j];
      std::complex<double> b[2][2];
      for (int s=0;s<2;s++) for (int t=0;t<2;t++) {
        b[s][t] = 0.;
        for (int r=0;r<2;r++)
          b[s][t] += (k==0) ? W[s][r]*a[r][t] : W[t][r]*a[s][r];
      }
      for (int s=0;s<2;s++) for (int t=0;t<2;t++) a[s][t] = b[s][t];
    }
    /*!
      Slot k found with spin s (0 up, 1 down) along the event-frame axis n:
      the probability of that outcome, and the partner's state then, as an
      event-frame unit Bloch vector.
    */
    double Project(const int & k,const ATOOLS::Vec3D & n,const int & s,
                   ATOOLS::Vec3D & partner) const {
      std::complex<double> c[2], b[2];
      Spinor(InFrame(n),s,c);
      double tot(0.);
      for (int i=0;i<2;i++) for (int j=0;j<2;j++) tot += std::norm(a[i][j]);
      for (int t=0;t<2;t++)
        b[t] = std::conj(c[0])*A(k,0,t)+std::conj(c[1])*A(k,1,t);
      const double p((std::norm(b[0])+std::norm(b[1]))/(tot>0. ? tot : 1.));
      partner = Bloch(b);
      return p;
    }
  };
}
#endif
