#ifndef SPINDLE_Tools_Mass_Shifter_H
#define SPINDLE_Tools_Mass_Shifter_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include <string>
#include <vector>

namespace SPINDLE {
  //! why a set of partons could not be put on shell
  enum class Shift_Status {
    ok             = 0,  //!< every parton on its mass-shell
    spacelike      = 1,  //!< M^2 <= 0: a broken momentum, not a light system
    dead           = 2,  //!< M <= sum_i m_i: no on-shell configuration exists
    no_momentum    = 3,  //!< no spatial momentum in the rest frame to scale
    no_convergence = 4   //!< the solver missed its target; a bug, not physics
  };

  // the outcome of a shift: its status and, if ok, the common factor xi
  struct Shift_Result {
    Shift_Status status = Shift_Status::ok;
    double       xi     = -1.;
    bool ok() const { return status==Shift_Status::ok; }
  };

  /*!
    Kinematics only: put any set of partons on their current-mass shells
    (MASS_KIN_<tag>, through Hadronisation_Parameters::KinMass), conserving
    the set's four-momentum exactly, or balance two systems against each
    other.  Which partons, and what to do when it fails, is the caller's.

    In the rest frame the total three-momentum vanishes, so a common
    rescaling p_i -> xi p_i leaves it vanishing and only the energy has to
    be matched:

        f(xi) = sum_i sqrt( m_i^2 + xi^2 |p_i|^2 )  =  M .

    f is monotonic and convex with f(0) = sum_i m_i, so a unique root exists
    iff M > sum_i m_i -- which is also the exact statement that the system is
    kinematically dead.  Two partons are solved in closed form,

       |p*| = sqrt(lambda(M^2,m_1^2,m_2^2))/2M,

    more in two steps: sum_i x|p_i| = M is linear and gives x = M/sum_i|p_i|
    directly, then safeguarded Newton for y in the bracket [0,1], which
    needs no search.  The common factor is xi = x y.
  */
  class Mass_Shifter {
  private:
    size_t m_maxiter;
    double m_accu;
    //! spin_recoil_rotation: transport the partons' spins (Spin_Transport)
    bool m_spinrot;

    /*!
      The set's total momentum Q and mass M, the sum of its masses, and each
      parton in the rest frame of Q: momentum, |p|^2 and m^2.
    */
    void ToRestFrame(const std::vector<Proto_Particle *> & parts,
                     ATOOLS::Vec4D & Q,double & M,double & msum,
                     std::vector<ATOOLS::Vec4D> & prest,
                     std::vector<double> & p2,std::vector<double> & m2) const;

    /*!
      The three ways there is no root: a spacelike set, a dead one, or one
      with no spatial momentum to rescale.
    */
    Shift_Status Check(const ATOOLS::Vec4D & Q,const double & M,
                       const double & msum,
                       const std::vector<double> & p2) const;

    /*!
      The rescaled momenta back into the lab, with the spins, and a check
      that the total did not move.
    */
    Shift_Status WriteBack(const std::vector<Proto_Particle *> & parts,
                           const std::vector<ATOOLS::Vec4D> & prest,
                           const std::vector<double> & m2,
                           const ATOOLS::Vec4D & Q,const double & x) const;

    /*!
      The factor xi for the set: SolveTwo or SolveMany.
    */
    double Solve(const double & M,const std::vector<double> & p2,
                 const std::vector<double> & m2,Shift_Status & st) const;

    /*!
      Two partons: the closed form for |p*|, as the factor xi.
    */
    double SolveTwo(const double & M,const std::vector<double> & p2,
                    const std::vector<double> & m2,Shift_Status & st) const;

    /*!
      More partons: the massless solution, then back onto the masses.
    */
    double SolveMany(const double & M,const std::vector<double> & p2,
                     const std::vector<double> & m2,Shift_Status & st) const;

    /*!
      Safeguarded Newton for y in its bracket [0,1].
    */
    double Iterate(const double & M,const double & x0,
                   const std::vector<double> & p2,
                   const std::vector<double> & m2,double y) const;

    /*!
      The function SolveMany finds the root of, in y with xi = x0 y:
      sum_i sqrt(m_i^2 + (x0 y)^2 |p_i|^2) - M, increasing and convex.
    */
    static double EnergyExcess(const double & y,const double & x0,
                               const std::vector<double> & p2,
                               const std::vector<double> & m2,
                               const double & M);

    /*!
      Its derivative in y, for the Newton steps.
    */
    static double EnergyExcessSlope(const double & y,const double & x0,
                                    const std::vector<double> & p2,
                                    const std::vector<double> & m2);
  public:
    Mass_Shifter();
    void Init();

    //! the status by name, for messages
    static std::string ToString(const Shift_Status & s);

    /*!
      Put the partons on their mass-shells as one system.  On any failure
      to do so, their momenta are left untouched, and the status says why
      massification failed.
    */
    Shift_Result operator()(const std::vector<Proto_Particle *> & parts) const;

    /*!
      An isotropic two-body decay of Q into masses m1 and m2; false below
      m1 + m2.
    */
    static bool TwoBody(const ATOOLS::Vec4D & Q,const double & m1,
                        const double & m2,ATOOLS::Vec4D & p1,
                        ATOOLS::Vec4D & p2);

    /*!
      Two systems rebalanced against each other: A, of momentum PA, goes to
      the mass mA, and B keeps its mass, its partons moved by the one Lorentz
      transformation that takes its total momentum to the new one.  Two-body
      kinematics in the common rest frame along the axis the two already
      have, the closed form of SolveTwo, in both directions.  PA_new is A's
      momentum after; B is left untouched on any failure.
    */
    Shift_Status Rebalance(const ATOOLS::Vec4D & PA,const double & mA,
                           const std::vector<Proto_Particle *> & B,
                           ATOOLS::Vec4D & PA_new) const;
  };
}
#endif
