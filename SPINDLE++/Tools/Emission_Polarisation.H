#ifndef SPINDLE_Tools_Emission_Polarisation_H
#define SPINDLE_Tools_Emission_Polarisation_H

#include "SPINDLE++/Tools/Proto_Particle.H"
#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "ATOOLS/Math/Random.H"
#include <cmath>

namespace SPINDLE {
  /*!
    The polarisation of an emitter of spin 0, 1/2 or 1 and of its gluon
    after an emission, from the helicity-resolved massive kernels (Chen, Han
    and Tweedie, arXiv:1611.00788); each emitter's channels sum to its
    massive Catani-Seymour kernel.  A polarised emitter's final helicity is
    drawn from the summed weights and the gluon takes the pure state of the
    two amplitudes reaching it (circular and linear degree, its axis in the
    emission plane); an unpolarised emitter gives the gluon the average.
    The table of weights is in the algorithm note.
  */
  class Emission_Polarisation {
  public:
    /*!
      The weight of the final helicities 2lam_e' = le2 and 2lam_g = lg2,
      from an emitter of spin s2/2 and helicity twolam, at fixed z, kT^2 and
      emitter mass squared m2, up to the common 1/kt^4.
    */
    static double Weight(const int & s2,const int & twolam,const int & le2,
                         const int & lg2,const double & z,const double & kt2,
                         const double & m2) {
      const double zb = 1.-z;
      if (z<=0. || zb<=0. || (lg2!=2 && lg2!=-2)) return 0.;
      const int g = lg2/2;
      if (s2==1) {
        const int h = twolam>0 ? 1 : -1;
        if (le2==h && g==h)   return kt2/zb;
        if (le2==h && g==-h)  return kt2*z*z/zb;
        if (le2==-h && g==h)  return m2*zb*zb*zb;
        return 0.;
      }
      if (s2==0) return le2==0 ? kt2*z/zb : 0.;
      if (s2!=2) return 0.;
      const int v = le2/2;
      if (twolam!=0) {
        const int lam = twolam>0 ? 1 : -1;
        if (v==lam && g==lam)   return kt2/(z*zb);
        if (v==lam && g==-lam)  return kt2*z*z*z/zb;
        if (v==-lam && g==lam)  return kt2*zb*zb*zb/z;
        if (v==0 && g==lam)     return 2.*m2*zb*zb*zb/z;
        return 0.;
      }
      if (v==0)  return kt2*z/zb;
      if (v==-g) return 2.*m2*zb*zb*zb/z;
      return 0.;
    }

    /*!
      the weights a_+- of (in -> f) into ap, am -- averaged if not polarised --
      and their interference 2 sqrt(a_+ a_-) into lin
    */
    static void Add(const int & s2,const int & in,const int & f,
                    const double & z,const double & k2,const double & m2,
                    const bool & polarised,double & ap,double & am,double & lin,
                    const double & w=1.) {
      const double p = Weight(s2,in,f, 2,z,k2,m2);
      const double q = Weight(s2,in,f,-2,z,k2,m2);
      lin += w*2.*std::sqrt(p*q);
      ap  += w*(polarised ? p : 0.5*(p+q));
      am  += w*(polarised ? q : 0.5*(p+q));
    }

    /*!
      Polarise the emitter and the gluon after an accepted emission at
      (z, kT^2), the momenta already set: the emitter takes its drawn final
      helicity if it has one, the gluon its circular degree and linear
      polarisation, no definite helicity.
    */
    static void Apply(Proto_Particle * emitter,Proto_Particle * gluon,
                      const double & z,const double & kt2,const double & m2) {
      int fnew(3); double circ(0.); ATOOLS::Vec3D lpol;
      const bool ok(Emitted(emitter,emitter->Momentum(),gluon->Momentum(),z,kt2,m2,
                            fnew,circ,lpol));
      if (fnew!=3) emitter->SetHelicity(fnew);
      if (!ok) return;
      gluon->Spin().SetCircular(circ);
      gluon->Spin().SetLinearPol(lpol);
    }

    /*!
      Estimating the state of a gluon emitted perturbatively, of momentum pg,
      based on a (potentially assumed) emitter and its present state: a quark
      or diquark's helicity is the final one, the one before the emission,
      unknown, summed over incoherently; a gluon emitter's two final
      helicities are weighted by (1 +- zeta_2)/2, its circular degree, and
      its helicity before the emission runs over +-1 only, a gluon having no
      helicity 0; an emitter without either gives the unpolarised average.  Returns the
      state in circ and lpol, false if there is none.
    */
    static bool Estimate(const Proto_Particle * emitter,const ATOOLS::Vec4D & pg,
                         const double & z,const double & kt2,const double & m2,
                         double & circ,ATOOLS::Vec3D & lpol) {
      const int s2 = Spin_Coupling::TwoSpin(emitter->Flavour());
      if (s2>2) return false;
      const double k2 = kt2>0. ? kt2 : 0.;
      double ap = 0., am = 0., lin = 0.;
      if (emitter->Flavour().IsGluon()) {
        const double zc(emitter->Spin().Circular());
        for (int f : {2,-2}) {
          const double w(0.5*(1.+0.5*f*zc));
          if (w<=0.) continue;
          for (int in=-s2;in<=s2;in+=Step(s2,true)) Add(s2,in,f,z,k2,m2,true,ap,am,lin,w);
        }
      }
      else if (emitter->Spin().HasHelicity())
        for (int in=-s2;in<=s2;in+=Step(s2,Massless(emitter)))
          Add(s2,in,emitter->Spin().Helicity(),z,k2,m2,true,ap,am,lin);
      else Unpolarised(s2,Massless(emitter),z,k2,m2,ap,am,lin);
      return Result(emitter->Momentum(),pg,ap,am,lin,circ,lpol);
    }

  private:
    //! a gluon has no helicity 0
    static bool Massless(const Proto_Particle * p) {
      return p->Flavour().IsGluon();
    }
    //! the step between the helicities a parton of twice its spin s2 runs
    //! over: 2, or 2 s2 for a massless one, which has only +-s2
    static int Step(const int & s2,const bool & massless) {
      return (massless && s2>0) ? 2*s2 : 2;
    }

    /*!
      The normalised 3-vector perpendicular to two spatial momenta: the
      emitter's momentum with its part along the gluon removed, the gluon's
      linear-polarisation axis in the emission plane.
    */
    static ATOOLS::Vec3D PlaneAxis(const ATOOLS::Vec4D & pe,
                                   const ATOOLS::Vec4D & pg) {
      const ATOOLS::Vec3D a = ATOOLS::Vec3D(pe), n = ATOOLS::Vec3D(pg);
      const double n2 = n*n;
      if (n2<=0.) return ATOOLS::Vec3D(0.,0.,0.);
      const ATOOLS::Vec3D t = a-((a*n)/n2)*n;
      const double tt = t.Abs();
      return tt>0. ? (1./tt)*t : ATOOLS::Vec3D(0.,0.,0.);
    }

    //! an unpolarised emitter: the average over its helicities
    static void Unpolarised(const int & s2,const bool & massless,const double & z,
                            const double & k2,const double & m2,double & ap,
                            double & am,double & lin) {
      const int st = Step(s2,massless);
      for (int in=-s2;in<=s2;in+=st)
        for (int f=-s2;f<=s2;f+=st) Add(s2,in,f,z,k2,m2,false,ap,am,lin);
    }

    //! the emitter's final helicity from in, by its summed weights, with one
    //! random number; 3 if none can be reached
    static int DrawFinal(const int & s2,const bool & massless,const int & in,
                         const double & z,const double & k2,const double & m2) {
      double w[3];
      for (int i=0;i<=s2;i++) {
        const int f = s2-2*i;
        if (massless && f==0 && s2>0) { w[i] = 0.; continue; }
        w[i] = Weight(s2,in,f,2,z,k2,m2)+Weight(s2,in,f,-2,z,k2,m2);
      }
      const size_t i = Weighted_Draw::Index(w,size_t(s2+1));
      return i>size_t(s2) ? 3 : s2-2*int(i);
    }

    //! the emitted gluon's circular degree zeta_2 and linear polarisation
    //! from the sums; false if they are empty
    static bool Result(const ATOOLS::Vec4D & pe,const ATOOLS::Vec4D & pg,
                       const double & ap,const double & am,const double & lin,
                       double & circ,ATOOLS::Vec3D & lpol) {
      const double norm = ap+am;
      if (!(norm>0.)) return false;
      circ = (ap-am)/norm;
      lpol = lin/norm*PlaneAxis(pe,pg);
      return true;
    }

    /*!
      What an emission at (z, kT^2) does, the emitter's momentum pe and the
      gluon's pg already known, without changing anything: a polarised
      emitter's final helicity fnew, drawn from the summed weights with one
      random number (3 if it has no helicity), and the gluon's circular degree
      and linear polarisation.  False if no state can be reached.
    */
    static bool Emitted(const Proto_Particle * emitter,const ATOOLS::Vec4D & pe,
                        const ATOOLS::Vec4D & pg,const double & z,
                        const double & kt2,const double & m2,int & fnew,
                        double & circ,ATOOLS::Vec3D & lpol) {
      fnew = 3;
      const int s2 = Spin_Coupling::TwoSpin(emitter->Flavour());
      if (s2>2) return false;
      const double k2 = kt2>0. ? kt2 : 0.;
      double ap = 0., am = 0., lin = 0.;
      if (emitter->Spin().HasHelicity()) {
        const int in = emitter->Spin().Helicity();
        fnew = DrawFinal(s2,Massless(emitter),in,z,k2,m2);
        if (fnew==3) return false;
        Add(s2,in,fnew,z,k2,m2,true,ap,am,lin);
      }
      else Unpolarised(s2,Massless(emitter),z,k2,m2,ap,am,lin);
      return Result(pe,pg,ap,am,lin,circ,lpol);
    }
  };
}
#endif
