#ifndef MOCK_MATHTOOLS_H
#define MOCK_MATHTOOLS_H
#include <cmath>
#include <algorithm>
namespace ATOOLS {
  inline double Sign(const double & x) { return x<0.?-1.:1.; }
  //! as ATOOLS has it: within an absolute tolerance of zero
  inline bool IsZero(const double & a,const double & crit=1.e-12)
  { return (a<crit && a>-crit); }
  inline double sqr(double x){return x*x;}
  inline double Min(double a,double b){return a<b?a:b;}
  inline double Max(double a,double b){return a>b?a:b;}
  inline double dabs(double x){return x<0.?-x:x;}
  inline bool IsEqual(double a,double b,double e=1.e-12){return dabs(a-b)<=e*(dabs(a)+dabs(b))+e;}
}
#endif
