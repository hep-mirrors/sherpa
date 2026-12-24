#ifndef CSSHOWER_Calculators_Quarkonia_Kinematics_H
#define CSSHOWER_Calculators_Quarkonia_Kinematics_H

namespace CSSHOWER {
  inline bool QuarkoniaFFAllowed(double z, double y, double Q2, double mi2,
                                 double mj2, double mk2)
  {
    if (!(z > 0. && z < 1. && y > 0. && y < 1.)) return false;
    const double D = Q2 - mi2 - mj2 - mk2;
    const double delta = y * D;
    const double sij = mi2 + mj2 + delta;
    const double recoil = (1. - y) * D;
    const double lambda = delta * delta - 4. * mi2 * mj2;
    if (D <= 0. || lambda < 0. || recoil * recoil <= 4. * sij * mk2)
      return false;

    // ConstructFFDipole requires nonnegative transverse momentum squared
    // in the rescaled z variable. Express that condition in shower z.
    const double kt2 =
        z * (1. - z) * delta - (1. - z) * (1. - z) * mi2 - z * z * mj2;
    return kt2 * recoil * recoil >= mk2 * lambda;
  }
} // namespace CSSHOWER

#endif
