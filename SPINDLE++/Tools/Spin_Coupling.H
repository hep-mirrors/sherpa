#ifndef SPINDLE_Tools_Spin_Coupling_H
#define SPINDLE_Tools_Spin_Coupling_H

#include "ATOOLS/Phys/Flavour.H"
#include <complex>
#include <vector>

namespace SPINDLE {
  /*!
    Couple L + S1 + S2 -> J on the intrinsic e3 axis (Sec. 5).

    The partons carry helicity, i.e. spin projection on their own momentum,
    which is +-e2.  L is quantised on e3 = e1 x e2.  Those axes are orthogonal,
    so the change of basis is a Wigner rotation through beta = pi/2 exactly --
    maximal mixing (Sec. 5.2):

        |s lambda>_{+-e2} = sum_ms exp(-+ i ms pi/2) d^s_{ms lambda}(pi/2)
                            |s ms>_{e3}

    with parton 2 taking the lower sign.  Any scheme that quantises spin and
    orbit on the same axis is misusing one of them.

    All angular momenta are passed doubled (2j, 2m) so half-integers stay exact.
  */
  class Spin_Coupling {
  public:
    //! log(n!), -1e300 for n < 0
    static double LnFac(const int & n);

    //! Wigner d^j_{m'm}(beta), arguments doubled.
    static double WignerD(const int & j2,const int & mp2,const int & m2,
                          const double & beta);

    /*!
      Wigner 6j, all arguments doubled, in Racah's single-sum form; the
      triangle conditions are checked first.  The 6j is the coupling of
      three angular momenta a, b, c into a total abc, by the two routes
      (ab)c and a(bc):

          { a    b    ab }
          { c    abc  bc }

      and its four triangles are exactly the four couplings that occur:
      (a,b,ab), (a,abc,bc), (c,b,bc), (c,abc,ab), which the argument names
      spell out.
    */
    static double SixJ(int twoa,int twob,int twoab,
                       int twoc,int twoabc,int twobc);

    /*!
      Wigner 9j, all arguments doubled, as the standard sum over 6j.  The 9j
      is the overlap between the two ways of coupling four angular momenta
      a, b, c, d to a total J:

          { a    b    ab }      rows:    (a,b,ab)  (c,d,cd)  (ac,bd,J)
          { c    d    cd }      columns: (a,c,ac)  (b,d,bd)  (ab,cd,J)
          { ac   bd   J  }

      i.e. couple a with b and c with d (the row scheme), or a with c and b
      with d (the column scheme).  Every triangle condition checked below is
      one of those six couplings, and the argument names say which.
    */
    static double NineJ(int twoa,int twob,int twoab,
                        int twoc,int twod,int twocd,
                        int twoac,int twobd,int twoJ);

    /*!
      LS -> jj coupling, cached.  All arguments doubled.

        <(s1 s2)S, (l1 l2)Lint; J | (s1 l1)j1, (s2 l2)j2; J>
            = sqrt((2S+1)(2Lint+1)(2j1+1)(2j2+1)) x 9j{ s1 s2 S ;
                                                        l1 l2 Lint ;
                                                        j1 j2 J }

      In the 9j naming above this is a = s1, b = s2, c = l1, d = l2, so the
      rows are the LS scheme -- spins coupled to S, orbits to Lint -- and the
      columns are the jj scheme: ac = s1 x l1 = j1 and bd = s2 x l2 = j2.  The
      prefactor is the product of the four multiplicities that are not on the
      outer corners, which is where sqrt((2S+1)(2Lint+1)(2j1+1)(2j2+1)) comes
      from.

      l1 and l2 are the two hadrons' own orbital angular momenta, and they are
      not free parameters: the PDG code carries them.  n_R n_L q q q (2J+1)
      spells out n_L, absent meaning zero -- which is why every pseudoscalar,
      vector, octet and decuplet has l = 0.  Multiplet_Table::Classify already
      extracts them into Hadron_Entry::L and ::twoS, so the caller passes what
      the table knows and nothing has to be modelled.

      With l1 = l2 = 0 the middle row is (0,0,Lint), whose triangle condition
      forces Lint = 0, and the symbol collapses to a delta.
      So for the four multiplets currently loaded -- all of them L = 0 -- this
      weight is trivial and changes nothing.  It only does work when the L=1 and L=2
      mesons are switched on.
    */
    static double Recoupling(int twos1,int twos2,int twoS,
                             int twol1,int twol2,int twoLint,
                             int twoj1,int twoj2,int twoJ);

    //! Clebsch-Gordan <j1 m1; j2 m2 | J M>, all arguments doubled
    static double CG(const int & j1,const int & m1,const int & j2,const int & m2,
                     const int & J,const int & M);

    //! 2*spin of a parton (quark 1, scalar diquark 0, vector diquark 2)
    static int    TwoSpin(const ATOOLS::Flavour & fl);

    /*!
      Sample S and J for a cluster with orbital (l,m) and partons of helicity
      lam1, lam2 (doubled) along +e2 and -e2 respectively.  pol1 = false or
      pol2 = false marks that parton unpolarised, whatever its lam says; a
      helicity the parton cannot carry is reported and treated the same way.
      S2, MS2 and J2 come back doubled.  Returns false only if no channel is
      open, which for consistent input does not happen.
    */
    static bool Couple(const int & l,const int & m,
                       const ATOOLS::Flavour & f1,const int & lam1,
                       const ATOOLS::Flavour & f2,const int & lam2,
                       int & S2,int & MS2,int & J2,
                       bool pol1=true,bool pol2=true);

    /*!
      The same with each parton's spin axis given by its polar and azimuthal
      angles in the triad (e1,e2,e3), theta from e3 and phi from e1: lam is
      then the projection on that axis.  The form above is the massless case,
      the axes along +e2 and -e2.
    */
    static bool Couple(const int & l,const int & m,
                       const ATOOLS::Flavour & f1,const int & lam1,
                       const double & th1,const double & ph1,
                       const ATOOLS::Flavour & f2,const int & lam2,
                       const double & th2,const double & ph2,
                       int & S2,int & MS2,int & J2,
                       bool pol1,bool pol2);

    //! can a parton of spin s2/2 carry helicity lam2/2?
    static bool Carries(const int & s2,const int & lam2);

    /*!
      2*lambda for a constituent made in a gluon split, from the sign the
      split drew: +-1 for a quark, +-2 for a vector diquark (transverse, as
      the gluon), 0 for a scalar diquark.  The sign is the only choice; the
      magnitude is the flavour's.
    */
    static int  Transverse(const ATOOLS::Flavour & f,const int & sign);

    //! P and C of a cluster.  C = 0 when it is not defined.
    static void QuantumNumbers(const ATOOLS::Flavour & f1,
                               const ATOOLS::Flavour & f2,
                               const int & l,const int & S2,int & P,int & C);

    //! the triangle rule on doubled arguments, with an integer perimeter
    static bool Tri(const int & a,const int & b,const int & c);

    /*!
      CG, memoised for arguments up to 96 in magnitude; larger ones are
      computed each time, so the table stays bounded over a run.
    */
    static double CGCached(const int & j1,const int & m1,const int & j2,
                           const int & m2,const int & J,const int & M);
  private:
    //! n!, exact up to 170; beyond that it fails loudly.  See the definition.
    static double Fac(const int & n);

    //! CG's Racah sum, each term relative to the largest, whose log goes
    //! into lmax
    static double CGSeries(const int & j1,const int & m1,const int & j2,
                           const int & m2,const int & J,double & lmax);

    //! the two steps of Couple: s1 x s2 -> (S, MS), then L x S -> J
    static bool CoupleS(const int & s1,const std::vector<std::complex<double> > & c1,
                        const int & s2,const std::vector<std::complex<double> > & c2,
                        int & S2,int & MS2);

    static bool CoupleJ(const int & l,const int & m,const int & S2,const int & MS2,
                        int & J2);

    //! one parton's spin on e3, polarised along n(theta,phi) or unpolarised
    static void SpinOnE3(const int & s2,const int & lam2,
                         const double & theta,const double & phi,
                         const bool & polarised,
                         std::vector<std::complex<double> > & c);

    //! Racah's Delta, as a log
    static double LnDelta(const int & a,const int & b,const int & c);

  };
}
#endif
