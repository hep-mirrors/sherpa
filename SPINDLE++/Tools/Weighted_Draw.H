#ifndef SPINDLE_Tools_Weighted_Draw_H
#define SPINDLE_Tools_Weighted_Draw_H

#include <cstddef>
#include <vector>

namespace SPINDLE {
  /*!
    The one draw from a list of weights that every stage uses: an index i
    with probability w_i/sum_j w_j.
  */
  class Weighted_Draw {
  public:
    /*!
      The index, by the running sum against a uniform draw in [0, sum);
      n if the sum is not positive.  A weight that is not positive is never
      drawn.
    */
    static size_t Index(const double * w,const size_t & n);

    //! the same for a vector
    static size_t Index(const std::vector<double> & w) {
      return Index(w.data(),w.size());
    }
  };
}
#endif
