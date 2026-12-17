#ifndef SPINDLE_Tools_Splitting_Kinematics_H
#define SPINDLE_Tools_Splitting_Kinematics_H

#include "PHASIC++/Channels/CSS_Kinematics.H"
#include "ATOOLS/Math/Vector.H"

namespace SPINDLE {
  /*!
    The final-final dipole map, for one splitter against one spectator.
    A wrapper and not a reimplementation: Split calls PHASIC's
    ConstructFFDipole and its inverse ClusterFFDipole, so SPINDLE's
    kinematics is the shower's, exactly, and cannot drift from it.
    The translation between the variables -- SPINDLE thinks in
    (kT^2, z), the map wants (y, z) -- is treated in the wrapper.
  */
  class Splitting_Kinematics {
  public:
    //! the daughters' kT^2 relative to the pair's direction of flight
    static double PairKT2(const ATOOLS::Vec4D & pa,const ATOOLS::Vec4D & pb) {
      const ATOOLS::Vec3D P(pa+pb), a(pa);
      const double P2(P*P);
      if (P2<=0.) return 0.;
      const double along(a*P), k2(a*a-along*along/P2);
      return k2>0. ? k2 : 0.;
    }
    //! Y obtained from kT^2 - yields a negative value if the pair (kT^2, z)
    //! is not reachable for these masses.
    static double Y(const double & Q2,const double & kt2,const double & z,
                    const double & mi2,const double & mj2,const double & mk2);
    //! and back to kT2 from y.
    static double KT2(const double & Q2,const double & y,const double & z,
                      const double & mi2,const double & mj2,
                      const double & mk2);
    /*!
      A gluon splitting with kinematics pij -> pi + pj recoiling against the
      spectator pk.
      mi2, mj2 are the daughter masses, mij2 the splitter's, mk2 the
      spectator's.  phi is the azimuth about the dipole axis.
    */
    bool Split(const ATOOLS::Vec4D & pij,const ATOOLS::Vec4D & pk,
               const double & mij2,const double & mi2,const double & mj2,
               const double & mk2,const double & kt2,const double & z,
               const double & phi,
               ATOOLS::Vec4D & pi,ATOOLS::Vec4D & pj,
               ATOOLS::Vec4D & pknew) const;
    /*!
      The inverse: (pi, pj, pk) back to (pij, pk), with the y and z that
      produced them.  This is what the gluon absorption uses.
    */
    bool Cluster(const ATOOLS::Vec4D & pi,const ATOOLS::Vec4D & pj,
                 const ATOOLS::Vec4D & pk,
                 const double & mi2,const double & mj2,const double & mij2,
                 const double & mk2,
                 ATOOLS::Vec4D & pij,ATOOLS::Vec4D & pknew,
                 double & y,double & z) const;
  };
}
#endif
