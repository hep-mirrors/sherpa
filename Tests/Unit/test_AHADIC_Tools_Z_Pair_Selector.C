#include "AHADIC++/Tools/Z_Pair_Selector.H"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

TEST_CASE("Z_Pair_Selector peak location",
          "[AHADIC][Z_Pair_Selector]") {
  // stationary point of alpha ln z + beta ln(1-z) - c/z
  const double alpha = 2.5, beta = 0.13, c = 3.;
  const double zp = AHADIC::Z_Pair_Selector::Peak(alpha,beta,c,1.e-4,0.9999);
  const double d  = 1.e-6;
  const auto f = [&](double z){
    return alpha*std::log(z)+beta*std::log1p(-z)-c/z; };
  CHECK(f(zp) > f(zp+d));
  CHECK(f(zp) > f(zp-d));
  // c = 0 gives the Beta mode alpha/(alpha+beta)
  CHECK_THAT(AHADIC::Z_Pair_Selector::Peak(alpha,beta,0.,1.e-4,0.9999),
             Catch::Matchers::WithinRel(alpha/(alpha+beta),1.e-10));
}

// reference for P_z, written independently: 8-point Gauss-Legendre on 2*NH
// panels, geometric towards both ends of the interval, F1 as a running sum,
// and the z1 window from z0 (1-z1) >= a0, z1 (1-z0) >= a1, converged to
// ~1e-13 here
namespace {

  const double glx[8] = {
    -9.60289856497536176e-01, -7.96666477413626728e-01,
    -5.25532409916328991e-01, -1.83434642495649780e-01,
     1.83434642495649780e-01,  5.25532409916328991e-01,
     7.96666477413626728e-01,  9.60289856497536176e-01};
  const double glw[8] = {
    1.01228536290376689e-01, 2.22381034453374343e-01,
    3.13706645877887047e-01, 3.62683783378361768e-01,
    3.62683783378361768e-01, 3.13706645877887047e-01,
    2.22381034453374343e-01, 1.01228536290376689e-01};

  class Running_Integral {
    double m_alpha, m_beta, m_c, m_emax;
    std::vector<double> m_edge, m_sum;
    double L(const double z) const {
      return m_alpha*std::log(z)+m_beta*std::log1p(-z)-m_c/z;
    }
    double Panel(const double a, const double b) const {
      double sum = 0.;
      for (int i=0; i<8; ++i)
        sum += 0.5*(b-a)*glw[i]*std::exp(L(0.5*(a+b)+0.5*(b-a)*glx[i])-m_emax);
      return sum;
    }
  public:
    Running_Integral(const double a, const double b, const double alpha,
                     const double beta, const double c, const int NH) :
      m_alpha(alpha), m_beta(beta), m_c(c), m_edge(2*NH+1), m_sum(2*NH+1,0.) {
      const double h = 0.5*(b-a);
      m_edge[0] = a; m_edge[NH] = a+h; m_edge[2*NH] = b;
      for (int k=1; k<NH; ++k) {
        const double d = h*std::exp(-27.6*(1.-double(k)/NH));
        m_edge[k] = a+d; m_edge[2*NH-k] = b-d;
      }
      m_emax = L(a);
      for (const double z : m_edge) m_emax = std::max(m_emax,L(z));
      for (size_t p=0; p+1<m_edge.size(); ++p)
        m_sum[p+1] = m_sum[p]+Panel(m_edge[p],m_edge[p+1]);
    }
    double LogTotal() const { return m_emax+std::log(m_sum.back()); }
    double operator()(const double t) const {
      if (!(t>m_edge.front())) return 0.;
      if (!(t<m_edge.back()))  return m_sum.back();
      const size_t p =
        std::upper_bound(m_edge.begin(),m_edge.end(),t)-m_edge.begin()-1;
      return m_sum[p]+Panel(m_edge[p],t);
    }
    template <class G> double LogIntegral(const G & g) const {
      double sum = 0.;
      for (size_t p=0; p+1<m_edge.size(); ++p) {
        const double a = m_edge[p], b = m_edge[p+1];
        for (int i=0; i<8; ++i) {
          const double z = 0.5*(a+b)+0.5*(b-a)*glx[i];
          sum += 0.5*(b-a)*glw[i]*std::exp(L(z)-m_emax)*g(z);
        }
      }
      return m_emax+std::log(sum);
    }
  };

  double reference_pz(const double Q2, const double kt2, const double * mdec2,
                      const double * zmin, const double * zmax,
                      const double * alpha, const double * beta,
                      const double * c) {
    const int NH = 500;
    const double a0 = (mdec2[0]+2.*kt2)/Q2, a1 = (mdec2[1]+2.*kt2)/Q2;
    const auto lo = [&](const double z0) { return std::max(zmin[1],a1/(1.-z0)); };
    const auto hi = [&](const double z0) { return std::min(zmax[1],1.-a0/z0); };
    // the window width is concave in z0: its maximum by ternary search, then
    // the z0 where it closes by bisection
    const auto W = [&](const double z0) { return hi(z0)-lo(z0); };
    double l = zmin[0], r = zmax[0];
    for (int it=0; it<200; ++it) {
      const double m1 = l+(r-l)/3., m2 = r-(r-l)/3.;
      if (W(m1)<W(m2)) l = m1; else r = m2;
    }
    double ends[2] = {zmin[0],zmax[0]};
    for (double & e : ends) {
      if (W(e)>0.) continue;
      double in = 0.5*(l+r), out = e;
      for (int it=0; it<200; ++it) {
        const double m = 0.5*(in+out);
        (W(m)>0. ? in : out) = m;
      }
      e = in;
    }
    const Running_Integral N0(zmin[0],zmax[0],alpha[0],beta[0],c[0],NH);
    const Running_Integral f0(ends[0],ends[1],alpha[0],beta[0],c[0],NH);
    const Running_Integral f1(zmin[1],zmax[1],alpha[1],beta[1],c[1],NH);
    const double N1 = f1(zmax[1]);
    return std::exp(f0.LogIntegral([&](const double z0) {
      return W(z0)>0. ? (f1(hi(z0))-f1(lo(z0)))/N1 : 0.;
    })-N0.LogTotal());
  }
}

TEST_CASE("Z_Pair_Selector P_z over the AHADIC variation ranges",
          "[AHADIC][Z_Pair_Selector]") {
  struct Type { double alpha, beta, gamma; };
  const Type types[4] = {
    {2.904,0.5394,0.3594}, {0.9437,1.028,0.07544},
    {3.761,0.5405,0.02235}, {14.2,1.6,8.1}};
  struct Cluster { double Q, kt, mmin[2], mdec[2]; int type[2]; double scale; };
  const std::vector<Cluster> clusters = {
    { 1.6,0.3,{0.14,0.14},{0.28,0.28},{0,0},  1.09},
    { 3.0,0.4,{0.14,0.94},{0.28,1.08},{0,2},  1.16},
    {12.0,0.6,{5.28,0.14},{5.42,0.28},{1,0},100.},
    {20.0,1.0,{0.94,0.14},{1.08,0.28},{3,0},  2.}};
  struct Var { double alpha, beta, gamma, kt0; };
  const std::vector<Var> vars = {
    {1.,1.,1.,1.32}, {0.7,1.,1.,1.32}, {1.3,1.,1.,1.32}, {1.,0.5,1.,1.32},
    {1.,2.,1.,1.32}, {1.,1.,0.2,1.32}, {1.,1.,1.8,1.32}, {1.,1.,1.,0.5},
    {1.,1.,1.,1.5}};

  double worst = 0.;
  AHADIC::Z_Pair_Selector pairs;
  for (const Cluster & cl : clusters) {
    const double Q2 = cl.Q*cl.Q, kt2 = cl.kt*cl.kt;
    double m2min[2], mdec2[2], zmin[2], zmax[2];
    for (int k=0; k<2; ++k) {
      m2min[k] = cl.mmin[k]*cl.mmin[k];
      mdec2[k] = cl.mdec[k]*cl.mdec[k];
    }
    const double lambda =
      std::sqrt((Q2-m2min[0]-m2min[1])*(Q2-m2min[0]-m2min[1])-
                4.*(m2min[0]+kt2)*(m2min[1]+kt2));
    for (int k=0; k<2; ++k) {
      zmin[k] = (Q2-m2min[1-k]+m2min[k]-lambda)/(2.*Q2);
      zmax[k] = (Q2-m2min[1-k]+m2min[k]+lambda)/(2.*Q2);
    }
    pairs.SetRegion(Q2,kt2,mdec2,zmin,zmax);
    REQUIRE(pairs.Live(0));
    std::vector<double> alpha[2], beta[2], c[2], pz;
    for (const Var & v : vars) {
      for (int k=0; k<2; ++k) {
        const Type & t = types[cl.type[k]];
        alpha[k].push_back(t.alpha*v.alpha);
        beta[k].push_back(t.beta*v.beta);
        c[k].push_back(AHADIC::Z_Pair_Selector::Exponent(t.gamma*v.gamma,
                                                         v.kt0*v.kt0,cl.scale));
      }
    }
    pairs.Pz(alpha,beta,c,pz);
    std::vector<double> ref(vars.size());
    for (size_t n=0; n<vars.size(); ++n) {
      const double al[2] = {alpha[0][n],alpha[1][n]};
      const double be[2] = {beta[0][n],beta[1][n]};
      const double cc[2] = {c[0][n],c[1][n]};
      ref[n] = reference_pz(Q2,kt2,mdec2,zmin,zmax,al,be,cc);
    }
    for (size_t n=1; n<vars.size(); ++n) {
      const double bias = std::log(pz[n]/pz[0])-std::log(ref[n]/ref[0]);
      worst = std::max(worst,std::abs(bias));
    }
  }
  // P_z resolves the closing of the z1 window, near the ends of the live z0
  // interval, only coarsely, up to 1e-3 for a b cluster and KT_0 = 0.5
  INFO("worst log-weight bias over the scan: " << worst);
  CHECK(worst < 2.e-3);
}
