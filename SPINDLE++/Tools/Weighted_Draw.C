#include "SPINDLE++/Tools/Weighted_Draw.H"
#include "ATOOLS/Math/Random.H"

using namespace SPINDLE;
using namespace ATOOLS;

/*!
  The sum is formed here, in the order of the list, so the running sum
  reaches it exactly at the last positive weight and a draw below it always
  lands; that last positive weight stands only against rounding in the draw
  itself.
*/
size_t Weighted_Draw::Index(const double * w,const size_t & n) {
  double tot = 0.;
  for (size_t i=0;i<n;i++) tot += w[i];
  if (n==0 || !(tot>0.)) return n;
  const double r = ran->Get()*tot;
  double acc = 0.;
  size_t last = 0;
  for (size_t i=0;i<n;i++) {
    if (w[i]>0.) last = i;
    acc += w[i];
    if (r<acc) return i;
  }
  return last;
}
