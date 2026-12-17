#ifndef MOCK_ATOOLS_Phys_Momenta_Stretcher_H
#define MOCK_ATOOLS_Phys_Momenta_Stretcher_H
/*!
  Declarations only, so Hadronisation_Parameters.C can be syntax-checked.

  That file is where a `*` followed by a `/` inside a block comment silently
  ended the comment and turned the rest of it into code -- a Sherpa-only build
  failure, in the one Tools source that was still outside every local check.

  Not defined: a harness that linked this would get a stretcher that does
  nothing, and the AHADIC massification it belongs to is already known to
  compose to the same common rescaling Mass_Shifter applies (see the
  two-step check in Mass_Shifter::TwoStepRescaling).  Syntax only.
*/
#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Math/Poincare.H"   // as production Momenta_Stretcher.H does
#include <vector>
namespace ATOOLS {
  class Momenta_Stretcher {
  public:
    bool MassThem(const int,const int,Vec4D *,const double *,const double=-1.e-14);
    bool MassThem(const int,std::vector<Vec4D>&,std::vector<double>,const double=-1.e-14);
    bool ZeroThem(const int,const int,Vec4D *,const double=-1.e-14);
    bool ZeroThem(const int,std::vector<Vec4D>&,const double=1.e-14);
  };
}
#endif
