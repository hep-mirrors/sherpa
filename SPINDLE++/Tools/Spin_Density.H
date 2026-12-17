#ifndef SPINDLE_Tools_Spin_Density_H
#define SPINDLE_Tools_Spin_Density_H

#include "SPINDLE++/Tools/Spin_Coupling.H"
#include "ATOOLS/Math/Vector.H"
#include <complex>
#include <vector>
#include <cmath>

namespace SPINDLE {
  /*!
    The spin density matrix of a hadron, in the canonical basis quantised
    along the event frame's z axis, with x fixing the phases: the rest-frame
    spin reached from the event frame by a pure boost, the convention every
    spin axis in SPINDLE uses.  rho is (2J+1) x (2J+1), row-major, row and
    column i standing for 2m = twoJ - 2i.  twoJ < 0 means no density matrix.

    It is handed to the event record by Spindle::FillOutgoingParticles as one
    Blob_Data<std::vector<double> > named "SPINDLE_SpinDensities": for each
    outgoing hadron that has one, its Particle::Number(), its 2J, and the
    (2J+1)^2 entries as (Re, Im) pairs in the order above.
  */
  class Spin_Density {
  public:
    typedef std::complex<double> C;
    int twoJ = -1;
    std::vector<C> rho;

    bool Valid() const { return twoJ>=0 && int(rho.size())==(twoJ+1)*(twoJ+1); }
    C operator()(const int & i,const int & k) const {
      return rho[i*(twoJ+1)+k];
    }
    /*!
      The Wigner D-matrix D^J_{m lam} = <J m|R|J lam> of the rotation R taking
      (x, y, z) onto the right-handed orthonormal frame (X, Y, Z), from its
      zyz Euler angles: D_{m lam} = e^{-i m alpha} d_{m lam}(beta)
      e^{-i lam gamma}.  Row-major, row and column i standing for
      2m = twoJ - 2i.
    */
    static std::vector<C> DMatrix(const int & twoJ,const ATOOLS::Vec3D & X,
                                  const ATOOLS::Vec3D & Y,
                                  const ATOOLS::Vec3D & Z) {
      const int n = twoJ+1;
      std::vector<C> D(n>0 ? n*n : 0);
      if (n<=0) return D;
      double al = 0., be = std::acos(std::max(-1.,std::min(1.,Z[2]))), ga = 0.;
      if (std::sin(be)>1.e-10) {
        al = std::atan2(Z[1],Z[0]);
        ga = std::atan2(Y[2],-X[2]);
      }
      else if (Z[2]>0.) al = std::atan2(X[1],X[0]);
      else              al = std::atan2(-X[1],-X[0]);
      for (int i=0;i<n;i++) for (int k=0;k<n;k++) {
        const int m2 = twoJ-2*i, l2 = twoJ-2*k;
        const double ph = -0.5*(m2*al+l2*ga);
        D[i*n+k] = C(std::cos(ph),std::sin(ph))*
                   Spin_Coupling::WignerD(twoJ,m2,l2,be);
      }
      return D;
    }
    /*!
      The density matrix given in the basis |j, lam> quantised along Z of the
      frame (X, Y, Z) -- event-frame unit vectors -- rotated into the canonical
      event basis: rho = D rho_frame D^+, with D the Wigner D-matrix of the
      rotation taking (x, y, z) onto (X, Y, Z) (DMatrix).
    */
    static Spin_Density FromFrame(const int & twoJ,const std::vector<C> & rf,
                                  const ATOOLS::Vec3D & X,
                                  const ATOOLS::Vec3D & Y,
                                  const ATOOLS::Vec3D & Z) {
      Spin_Density out;
      const int n = twoJ+1;
      if (twoJ<0 || int(rf.size())!=n*n) return out;
      const std::vector<C> D = DMatrix(twoJ,X,Y,Z);
      std::vector<C> T(n*n,C(0.));
      for (int i=0;i<n;i++) for (int k=0;k<n;k++)
        for (int r=0;r<n;r++) T[i*n+k] += D[i*n+r]*rf[r*n+k];
      out.twoJ = twoJ; out.rho.assign(n*n,C(0.));
      for (int i=0;i<n;i++) for (int k=0;k<n;k++)
        for (int r=0;r<n;r++) out.rho[i*n+k] += T[i*n+r]*std::conj(D[k*n+r]);
      return out;
    }
  };
}
#endif
