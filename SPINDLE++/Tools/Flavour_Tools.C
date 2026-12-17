#include "SPINDLE++/Tools/Flavour_Tools.H"
#include "ATOOLS/Org/Message.H"
#include <cstdlib>

using namespace SPINDLE;
using namespace ATOOLS;

bool Flavour_Tools::IsColourTriplet(const Flavour & f) {
  return f.IsDiQuark() ? f.IsAnti() : !f.IsAnti();
}

bool Flavour_Tools::IsColourSinglet(const Flavour & a,const Flavour & b) {
  return IsColourTriplet(a)!=IsColourTriplet(b);
}

/*!
  The triplet first; a pair that is not a colour singlet is reported, at
  most five times, and returned ordered as far as that goes.
*/
Flavour_Pair Flavour_Tools::OrderedPair(const Flavour & a,const Flavour & b) {
  if (!IsColourSinglet(a,b)) {
    static long nwarn = 0;
    if (nwarn++<5)
      msg_Error()<<METHOD<<": ("<<a<<","<<b<<") is not a colour singlet -- "
                 <<(IsColourTriplet(a)?"both 3":"both 3bar")<<".  The caller "
                 <<"has paired the wrong two flavours; the lookup that follows "
                 <<"will say \"no hadron of that content\" and mean something "
                 <<"else.\n";
  }
  return IsColourTriplet(a) ? Flavour_Pair(a,b) : Flavour_Pair(b,a);
}

Flavour Flavour_Tools::Partner(const Flavour & spec,const Flavour & f) {
  return IsColourTriplet(f)!=IsColourTriplet(spec) ? f : f.Bar();
}

/*!
  The kf code's own digit for a quark, its two leading digits for a diquark.
*/
bool Flavour_Tools::IsHeavyFlavour(const Flavour & fl) {
  const long kf = labs(long(fl.Kfcode()));
  if (kf==4 || kf==5) return true;
  if (kf>1000)
    for (int d=0;d<2;d++) {
      const long q = (d==0) ? (kf/1000)%10 : (kf/100)%10;
      if (q==4 || q==5) return true;
    }
  return false;
}
