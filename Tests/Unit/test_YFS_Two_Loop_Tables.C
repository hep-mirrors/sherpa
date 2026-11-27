#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "YFS/Main/Beta0_2_Boxes.H"
#include "YFS/Main/Beta0_2_Vertex.H"

#include <cmath>
#include <vector>

using Catch::Approx;

/*
  The tabulated two-loop pieces of BETA0_2, between the table nodes, against
  their sources evaluated directly there:
  - the photonic two-loop vertex, from yfs-helpers/two-loop-muon-vertex/hqff_lib.wl
    (arXiv:1712.09889, HPLs with GiNaC), at q2 = exp(l0 + d) half way between nodes;
  - the massless e+e- -> l+l- box remainder N(h, x), from
    yfs-helpers/two-loop-boxes/nonfact.py (arXiv:2411.07063, GiNaC), at
    y = ln(x/(1-x)) half way between nodes.
  The tables are Catmull-Rom interpolated: the vertex agrees to ~2e-6 relative, the
  boxes to ~2e-7.
*/

namespace {

  struct VertexPoint {
    double q2, lnF1, rho1, rho2;
  };

  std::vector<VertexPoint> VertexPoints()
  {
    return {
      {2.111534442254007e-05, -9.25590908696681587e-06, 0.499998240395395718, -0.344166611748649419},
      {2.315578684539485e-02, -0.0100843536839502184,   0.498079243488394706, -0.344408266243540674},
      {1.035091099863543,     -0.349084307073067601,    0.428376528068015303, -0.348966894411563420},
      {8.430906923126287e+01, -0.562121588874782373,    0.0516631424715696767, -0.135107862162715578},
      {3.077596915026290e+04,  3.02011143544865028,     3.35777659533066634e-04, -2.40373504446118121e-03},
      {1.123438184971344e+07,  6.92940590872516527,     1.44507165121253668e-06, -1.75264554220624480e-05},
    };
  }

  // the one-loop Pauli form factor, F2^(1) = -x ln x/(1 - x^2) (alpha/pi)
  double SchwingerF2(double q2)
  {
    const double a(std::sqrt(q2 + 4.)), b(std::sqrt(q2)), x((a - b)/(a + b));
    return -x*std::log(x)/(1. - x*x);
  }

}

TEST_CASE("Two-loop vertex: the table reproduces the form factors between its nodes",
          "[YFS][Beta0_2]") {
  for (const VertexPoint &v : VertexPoints()) {
    INFO("q2 = " << v.q2);
    CHECK(YFS::TwoLoopVertexLnF1(v.q2) == Approx(v.lnF1).epsilon(5e-6).margin(1e-12));
    CHECK(YFS::OneLoopVertexRho(v.q2) == Approx(v.rho1).epsilon(5e-6).margin(1e-12));
    CHECK(YFS::TwoLoopVertexRho(v.q2) == Approx(v.rho2).epsilon(5e-6).margin(1e-12));
  }
}

TEST_CASE("Two-loop vertex: the one-loop Pauli term is Schwinger's",
          "[YFS][Beta0_2]") {
  // at large q2 rho is small and falls like ln(q2)/q2, and the interpolation's
  // relative error grows to ~1e-5 (1e-9 absolute at q2 = 1e5)
  for (double q2 : {1e-5, 1e-3, 0.1, 1., 7.3, 50., 1e3, 1e5}) {
    INFO("q2 = " << q2);
    CHECK(YFS::OneLoopVertexRho(q2) == Approx(SchwingerF2(q2)).epsilon(2e-5).margin(1e-12));
  }
}

TEST_CASE("Two-loop vertex: continuation below the table", "[YFS][Beta0_2]") {
  // F1 - 1 vanishes like q2, so [ln F1]^(2) is continued linearly
  CHECK(YFS::TwoLoopVertexLnF1(1e-8)/1e-8
        == Approx(YFS::TwoLoopVertexLnF1(1e-7)/1e-7).epsilon(1e-9));
  CHECK(YFS::TwoLoopVertexLnF1(1e-8) < 0.);
  // rho at its q2 -> 0 values: 1/2 (Schwinger) and -0.344166
  CHECK(YFS::OneLoopVertexRho(1e-9) == Approx(0.5).margin(1e-5));
  CHECK(YFS::TwoLoopVertexRho(1e-9) == Approx(-0.344166).margin(1e-5));
}

namespace {

  struct BoxPoint {
    double x;
    double same_re, same_im, opp_re, opp_im;
  };

  // same: "-+-+" (e- and l- of the same helicity), opp: "-++-"
  std::vector<BoxPoint> BoxPoints()
  {
    return {
      {0.0024117211072216932, -433.4099337579981, 54.461687071788965,
                              -320.5235424965857, 670.8328763571884},
      {0.17872642365885047,   -48.034008056520975, -23.327683235794375,
                                8.376962239365785, 31.72373199105008},
      {0.6165665045213193,     17.028469167586845, -2.3966092015370464,
                               12.163521127326451, 9.653961730385667},
      {0.9536908501514997,     87.93366549094571, 252.59941945473747,
                              -43.21439480644503, 132.2596148817238},
    };
  }

}

TEST_CASE("Two-loop e+e- -> l+l- boxes: the table reproduces N(h, x) between its nodes",
          "[YFS][Beta0_2]") {
  for (const BoxPoint &b : BoxPoints()) {
    INFO("x = " << b.x);
    const Complex same(YFS::TwoLoopPhotonicN(true, b.x)), opp(YFS::TwoLoopPhotonicN(false, b.x));
    const double ns(std::abs(Complex(b.same_re, b.same_im)));
    const double no(std::abs(Complex(b.opp_re, b.opp_im)));
    CHECK(std::abs(same - Complex(b.same_re, b.same_im)) < 1e-6*ns);
    CHECK(std::abs(opp - Complex(b.opp_re, b.opp_im)) < 1e-6*no);
  }
  // outside 0 < x < 1 there is nothing
  CHECK(YFS::TwoLoopPhotonicN(true, 0.) == Complex(0., 0.));
  CHECK(YFS::TwoLoopPhotonicN(false, 1.) == Complex(0., 0.));
}

TEST_CASE("Two-loop mu e boxes: domain, saturation and charge classes",
          "[YFS][Beta0_2]") {
  // s = s/M^2 and t = t/M^2 of mu e -> mu e; tmin = -(s - 1)^2/s
  const double s(14.73196), tmin(-(s - 1.)*(s - 1.)/s);
  // nothing outside the physical region
  CHECK(YFS::MuEPhotonicTwoLoopD(0.5, 0.5*tmin, 1.) == 0.);
  CHECK(YFS::MuEPhotonicTwoLoopD(s, 0.1, 1.) == 0.);
  // D = even + qQ odd: linear in the charge product
  for (double xi : {1e-3, 0.1, 0.5, 0.9}) {
    INFO("t/tmin = " << xi);
    const double t(xi*tmin);
    CHECK(YFS::MuEPhotonicTwoLoopD(s, t, 1.) + YFS::MuEPhotonicTwoLoopD(s, t, -1.)
          == Approx(2.*YFS::MuEPhotonicTwoLoopD(s, t, 0.)).epsilon(1e-12).margin(1e-14));
  }
  // at t -> tmin D has saturated: the table's edge value is used
  CHECK(YFS::MuEPhotonicTwoLoopD(s, (1. - 1e-14)*tmin, 1.)
        == YFS::MuEPhotonicTwoLoopD(s, (1. - 1e-13)*tmin, 1.));
  // continuous across an s node
  const double s0(10.), xi(0.3);
  auto D = [&](double ss) { return YFS::MuEPhotonicTwoLoopD(ss, -xi*(ss - 1.)*(ss - 1.)/ss, -1.); };
  CHECK(D(s0*(1. - 1e-9)) == Approx(D(s0*(1. + 1e-9))).epsilon(1e-6));
}
