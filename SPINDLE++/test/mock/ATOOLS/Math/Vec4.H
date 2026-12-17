#ifndef MOCK_VEC4_H
#define MOCK_VEC4_H
#include <cmath>
#include <iostream>
#include "ATOOLS/Math/MathTools.H"
namespace ATOOLS {
  class Vec3 {
    double m[3];
  public:
    Vec3(double x=0,double y=0,double z=0){m[0]=x;m[1]=y;m[2]=z;}
    double  operator[](int i) const {return m[i];}
    double &operator[](int i)       {return m[i];}
    Vec3 operator+(const Vec3&o)const{return Vec3(m[0]+o[0],m[1]+o[1],m[2]+o[2]);}
    Vec3 operator-(const Vec3&o)const{return Vec3(m[0]-o[0],m[1]-o[1],m[2]-o[2]);}
    double operator*(const Vec3&o)const{return m[0]*o[0]+m[1]*o[1]+m[2]*o[2];}
    Vec3 operator*(double s)const{return Vec3(m[0]*s,m[1]*s,m[2]*s);}
    Vec3 operator/(double s)const{return Vec3(m[0]/s,m[1]/s,m[2]/s);}
    Vec3 operator-()const{return Vec3(-m[0],-m[1],-m[2]);}
    Vec3&operator-=(const Vec3&o){for(int i=0;i<3;i++)m[i]-=o[i];return *this;}
    /*!
      Harness repair.  Production ATOOLS::Vec3 has += and always had; the mock
      had only -=, so Parton_Translator.C's isotropic smearing branch
      (d += sig*g*n) does not compile here -- and Parton_Translator.C is in the
      harness source list, so no test target built at all.
    */
    Vec3&operator+=(const Vec3&o){for(int i=0;i<3;i++)m[i]+=o[i];return *this;}
    Vec3&operator*=(double s){for(int i=0;i<3;i++)m[i]*=s;return *this;}
    double Sqr()const{return (*this)*(*this);}
    double Abs()const{return std::sqrt(Sqr());}
  };
  inline Vec3 operator*(double s,const Vec3&v){return v*s;}
  inline Vec3 cross(const Vec3&a,const Vec3&b){
    return Vec3(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]);}
  class Vec4 {
    double m[4];
  public:
    //! the unit vector along z, as ATOOLS::Vec4D has it: the axis
    //! the formation stages rotate against
    static const Vec4 ZVEC;
    Vec4(double e=0,double x=0,double y=0,double z=0){m[0]=e;m[1]=x;m[2]=y;m[3]=z;}
    Vec4(double e,const Vec3&v){m[0]=e;for(int i=0;i<3;i++)m[i+1]=v[i];}
    double  operator[](int i) const {return m[i];}
    double &operator[](int i)       {return m[i];}
    Vec4 operator+(const Vec4&o)const{return Vec4(m[0]+o[0],m[1]+o[1],m[2]+o[2],m[3]+o[3]);}
    Vec4 operator-(const Vec4&o)const{return Vec4(m[0]-o[0],m[1]-o[1],m[2]-o[2],m[3]-o[3]);}
    Vec4 operator*(double s)const{return Vec4(m[0]*s,m[1]*s,m[2]*s,m[3]*s);}
    Vec4&operator+=(const Vec4&o){for(int i=0;i<4;i++)m[i]+=o[i];return *this;}
    bool operator==(const Vec4&o)const{
      for(int i=0;i<4;i++) if(std::fabs(m[i]-o[i])>1e-12) return false; return true;}
    /*!
      Minkowski product.  Production ATOOLS::Vec4 has had this all along; the
      mock did not, which is the only reason SPINDLE grew a private Dot4()
      helper and carried it through three files.  Adding it here lets the code
      be written the way Sherpa writes it, a*b, and removes the helper.
    */
    double operator*(const Vec4&o)const
    { return m[0]*o[0]-m[1]*o[1]-m[2]*o[2]-m[3]*o[3]; }
    Vec4 operator-()const{return Vec4(-m[0],-m[1],-m[2],-m[3]);}
    Vec4&operator-=(const Vec4&o){for(int i=0;i<4;i++)m[i]-=o[i];return *this;}
    Vec4&operator*=(double s){for(int i=0;i<4;i++)m[i]*=s;return *this;}
    Vec4 operator/(double s)const{return Vec4(m[0]/s,m[1]/s,m[2]/s,m[3]/s);}
    /*!
      The production form, and it is not cosmetic.  Sherpa writes

          (E+pz)(E-pz) - px^2 - py^2

      not E^2 - px^2 - py^2 - pz^2.  For a near-lightlike parton the two differ
      in floating point by orders of magnitude: at E = 10, pz = 9.999 the naive
      form subtracts two numbers of order 100 to get 0.02, so the ~1e-14
      relative error on 100 lands as ~1e-12 absolute on a quantity of order
      0.01, while the factorised form only ever loses precision on the small
      difference itself.  SPINDLE is full of light quarks close to the light
      cone and Abs2() is its most-called Vec4 method (36 sites), so the harness
      was running at a different numerical accuracy from production in exactly
      the regime where it matters.
    */
    double Abs2()const
    { return (m[0]+m[3])*(m[0]-m[3])-m[1]*m[1]-m[2]*m[2]; }
    double Abs()const{return std::sqrt(Abs2());}
    //! production returns sqrt(|Abs2|), not 0 for spacelike -- match it
    double Mass()const{return std::sqrt(std::fabs(Abs2()));}
    double PPerp2()const{return m[1]*m[1]+m[2]*m[2];}
    double PPerp()const{return std::sqrt(PPerp2());}
    double PSpat2()const{return m[1]*m[1]+m[2]*m[2]+m[3]*m[3];}
    double PSpat()const{return std::sqrt(PSpat2());}
    double PPlus()const{return m[0]+m[3];}
    double PMinus()const{return m[0]-m[3];}
    double Y()const{return 0.5*std::log(PPlus()/PMinus());}
    operator Vec3()const{return Vec3(m[1],m[2],m[3]);}
  };
  inline Vec4 operator*(double s,const Vec4&v){return v*s;}
  inline std::ostream& operator<<(std::ostream&s,const Vec4&v){
    s<<"("<<v[0]<<","<<v[1]<<","<<v[2]<<","<<v[3]<<")";return s;}
  inline const Vec4 Vec4::ZVEC = Vec4(1.,0.,0.,1.);
}
#endif
