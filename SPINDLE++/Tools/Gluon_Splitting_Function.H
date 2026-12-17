#ifndef SPINDLE_Tools_Gluon_Splitting_Function_H
#define SPINDLE_Tools_Gluon_Splitting_Function_H

#include "ATOOLS/Phys/Flavour.H"
#include <string>

namespace SPINDLE {
  /*!
    The g -> f fbar splitting kernel, in the Catani-Seymour variables.
    The unpolarised part is CSSHOWER's LF_VFF_FF::operator(), taken from there
    rather than rederived so the two cannot disagree.  Two things are different:
    - The couplings and the longitudinal term are dropped: there is no alpha_s
      here, and 2 alpha_s x massive + alpha_s' x 0.5 becomes massive once the
      common factor is taken out.
    - JFF, the massive phase-space Jacobian from SF_LOrentz, is applied, verbatim.

    The polarised part is an addition from outside the CSSHOWER:
        P -> P_unpol - 2 zt(1-zt) |eps| cos 2(phi - phi_eps) x kT^2/(kT^2+m^2),
    which averages over phi to P_unpol and reduces to the textbook massless
    form when the mass goes to zero.  Its relative normalisation against the
    CS Lorentz factor is an assumption: the correlated term is quasi-collinear
    and the unpolarised one is not.  The phi average is exact either way, so
    the unpolarised limit is safe whatever that normalisation is.

    JFF multiplies the whole vertex, polarised part included: it is the phase
    space the splitting is integrated over and knows nothing about the gluon's
    polarisation.  So Lorentz() is the factor without it and both operators
    apply it once, at the end.
  */
  class Gluon_Splitting_Function {
  private:
    double m_t0; 
  public:
    /*!
      Which pair-creation kernel the popped flavour calls for.  A quark pair
      is g -> f fbar, a spin-0 diquark pair g -> S S, a spin-1 diquark pair
      g -> V V; the three have different Lorentz structures and using the
      fermion one for all of them, which is what this did, gets the diquarks
      wrong in both spin cases.
    */
    enum class Kind { fermion = 0, scalar, vector, none };
    static Kind KindOf(const ATOOLS::Flavour & popped);
    static std::string ToString(const Kind & k);
  private:
  public:
    Gluon_Splitting_Function();
    void Init();
    //! LF_VFF_FF's Lorentz factor alone, without the Jacobian
    static double Lorentz(const double & z,const double & y,
                          const double & mui2,const double & muj2,
                          const double & muk2);
    //! The unpolarised splitting function for a quark pair, Lorentz x JFF.
    double operator()(const double & z,const double & y,const double & mui2,
                      const double & muj2,const double & muk2) const;
    //! and dispatched on the popped flavour, which is what a caller that
    //! draws over flavours wants
    double operator()(const ATOOLS::Flavour & popped,const double & z,
                      const double & y,const double & mui2,
                      const double & muj2,const double & muk2) const;
    /*!
      LF_VSS_FF: a gluon into a pair of scalars, for spin-0 diquarks.
    */
    static double ScalarPair(const double & z,const double & y,
                             const double & mui2,const double & muj2,
                             const double & muk2);
    /*!
      A gluon into a pair of vectors, for spin-1 diquarks, from the two colour
      orderings of LF_VVV_FF summed.

      Those are written for massless vectors -- gluons -- so a spin-1
      diquark's own mass enters only through JFF and the phase space, not
      through the Lorentz factor.  The shower has no massive-vector pair
      kernel to take instead, which makes this the least well founded of the
      three; six of the nine diquarks are spin 1, so it bears on the baryon
      rate directly.
    */
    static double VectorPair(const double & z,const double & y,
                             const double & mui2,const double & muj2,
                             const double & muk2);
    //! The same with the azimuthal correlation of a linearly polarised gluon;
    //! eps is the degree and cos2dphi the cosine of twice the angle between
    //! the pair's transverse momentum and the polarisation axis
    double operator()(const double & z,const double & y,const double & mui2,
                      const double & muj2,const double & muk2,
                      const double & kt2,const double & m2,
                      const double & eps,const double & cos2dphi) const;
    //! Its massless limit, 1 - 2z(1-z)
    static double Massless(const double & z);

    //! The phase-space Jacobean.
    static double JFF(const double & y,const double & mui2,const double & muj2,
                      const double & muk2,const double & muij2=0.);
    //! Lambda(a,b,c) = a^2+b^2+c^2-2(ab+ac+bc), as SF_Lorentz has it
    static double Lambda(const double & a,const double & b,const double & c);
    //! kT^2 at this (z, t) and daughter mass; negative means closed there
    static double KT2(const double & z,const double & t,const double & m2);
    //! the virtuality this (z, kT) implies; <= 0 if z is outside (0,1)
    static double Virtuality(const double & z,const double & m2,
                             const double & kt2);
    /*!
      The regulator, in kT.

          t_0(z) = m_f^2 + z(1-z) t_0 ,   t_0 = GLUON_T0

      Everything that samples a splitting samples kT, so the splitting's
      measure is written in kT too.  It is the regulated dt/(t + t_0) of the
      propagator; with t = (kT^2 + m_f^2)/z(1-z) and dkT^2 = z(1-z) dt at
      fixed z,

          dt/(t + t_0) = dkT^2 / (kT^2 + t_0(z)) ,

      whose density is Propagator below.  There is one regulator and one form
      of it: an offset in kT^2 with no m_f^2 and no z dependence is not the
      gluon line and is not offered.
    */
    double T0(const double & z,const double & mf2) const;
    //! the splitting's density in kT^2 at this (kT^2, z): 1/(kT^2 + t_0(z))
    double Propagator(const double & kt2,const double & z,
                      const double & mf2) const;
  };
}
#endif
