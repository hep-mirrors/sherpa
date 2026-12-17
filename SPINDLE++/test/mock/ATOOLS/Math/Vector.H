#ifndef MOCK_VECTOR_H
#define MOCK_VECTOR_H
// Mirrors Sherpa's layout: Vec3.H / Vec4.H declare the classes, the "D"
// typedefs live here.  Including Vec4.H alone gives you Vec4 but not Vec4D --
// which is exactly the error the real build produced, so the mock now
// reproduces it instead of hiding it.
#include "ATOOLS/Math/Vec4.H"
namespace ATOOLS {
  typedef Vec3 Vec3D;
  typedef Vec4 Vec4D;
}
#endif
