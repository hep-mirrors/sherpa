// Cancellation-free kinematics of the YFS Comix currents
// (METOOLS/Currents/YFS_Stable_Current.H). A photon nearly collinear to a
// massive leg makes p.k a small difference of large numbers in double; the
// exact light-cone dot product and the invariant table must not lose it.
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "METOOLS/Currents/YFS_Stable_Current.H"

#include <cmath>
#include <vector>

using ATOOLS::DDouble;
using ATOOLS::Vec4D;
using METOOLS::YFSExactLCDot;
typedef ATOOLS::Vec4<DDouble> Vec4DD;

namespace {

  Vec4DD Wide(const Vec4D &p)
  { return Vec4DD(DDouble(p[0]), DDouble(p[1]), DDouble(p[2]), DDouble(p[3])); }

  DDouble WideDot(const Vec4DD &p, const Vec4DD &q)
  { return p[0]*q[0] - p[1]*q[1] - p[2]*q[2] - p[3]*q[3]; }

  Vec4D OnShell(double m, double px, double py, double pz)
  { return Vec4D(std::sqrt(m*m + px*px + py*py + pz*pz), px, py, pz); }

}

TEST_CASE("Exact light-cone dot product for a collinear photon",
          "[METOOLS][YFS_Stable_Current]") {
  // electron along +z, photon at angle th to it
  const double m(0.000511), P(45.6), w(1.0), th(1e-7);
  const double E(std::sqrt(P*P + m*m));
  const Vec4D p(E, 0., 0., P), k(w, w*std::sin(th), 0., w*std::cos(th));
  // reference without cancellation: p.k = w (E - P cos th)
  //   = w (m^2/(E+P) + 2 P sin^2(th/2))
  const double s(std::sin(th/2.));
  const double ref(w*(m*m/(E + P) + 2.*P*s*s));
  const double exact((double)YFSExactLCDot(Wide(p), DDouble(m*m),
                                           Wide(k), DDouble(0.0)));
  CHECK(exact == Catch::Approx(ref).epsilon(1e-12));
  // and the naive double product really does fail here
  const double naive(p*k);
  CHECK(std::abs(naive/ref - 1.) > 1e-9);
}

TEST_CASE("Exact light-cone dot product agrees for generic momenta",
          "[METOOLS][YFS_Stable_Current]") {
  const Vec4D p(OnShell(0.105, 3., -1., 40.)), q(OnShell(0.105, -2., 1.5, -38.));
  const double exact((double)YFSExactLCDot(Wide(p), DDouble(0.105*0.105),
                                           Wide(q), DDouble(0.105*0.105)));
  CHECK(exact == Catch::Approx(p*q).epsilon(1e-12));
}
