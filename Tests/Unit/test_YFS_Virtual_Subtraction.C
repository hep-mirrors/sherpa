/*
  The virtual subtraction B in dimensional regularisation does not depend on the
  loop provider's IR scale mu or on its eps scheme. The scale enters as
    B_fin(mu) - B_fin(mu_0) = -B_IR ln(mu^2/mu_0^2),
  B_IR Sherpa's IR slot, minus the coefficient of 1/eps. A loop with the same
  pole moves by the same amount, so loop - B is fixed, and so is the exponent,
  B plus the real B~.
*/
#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>

#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Phys/KF_Table.H"
#include "MODEL/Main/Model_Base.H"
#include "PHASIC++/Process/Process_Info.H"
#include "PHASIC++/Process/Virtual_ME2_Base.H"
#include "YFS/Main/Define_Dipoles.H"
#include "YFS/Main/Dipole.H"
#include "YFS/Main/YFS_Form_Factor.H"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

using ATOOLS::Vec4D;
using Catch::Approx;
using METOOLS::DivArrD;

namespace {

  const double alpha0(1./137.03599976);
  const std::vector<double> scales({1e-3, 1., 91.1876, 1e5});

  // YFS_Base reads alpha_QED from the model; nothing else of it is needed
  class Alpha_Only_Model : public MODEL::Model_Base {
  public:
    Alpha_Only_Model() : Model_Base(true) { (*p_constants)["alpha_QED"] = alpha0; }
    void InitVertices() override {}
    void ParticleInit() override {}
    bool ModelInit() override { return true; }
  };

  // a loop provider that has nothing but its scale
  class Scale_Only_Loop : public PHASIC::Virtual_ME2_Base {
  public:
    Scale_Only_Loop() : Virtual_ME2_Base(Info(), ATOOLS::Flavour_Vector()) {}
    void Calc(const ATOOLS::Vec4D_Vector &) override {}
    double Eps_Scheme_Factor(const ATOOLS::Vec4D_Vector &) override { return m_eps; }
    void SetScale(double mu, double eps) { m_IRscale = mu; m_eps = eps; }
  private:
    double m_eps = 4.*M_PI;
    static const PHASIC::Process_Info &Info()
    { static const PHASIC::Process_Info info; return info; }
  };

  class Form_Factor_At_Scale : public YFS::YFS_Form_Factor {
    Scale_Only_Loop m_loop;
  public:
    explicit Form_Factor_At_Scale(int fullform = 1)
    { p_virt = &m_loop; m_fullform = fullform; }
    void SetScale(double mu, double eps = 4.*M_PI) { m_loop.SetScale(mu, eps); }
  };

  void InitYFS(const std::string &settings = "")
  {
    if (!ATOOLS::msg) ATOOLS::msg = new ATOOLS::Message();
    if (!ATOOLS::rpa) ATOOLS::rpa = new ATOOLS::Run_Parameter();
    ATOOLS::Settings::InitializeMainSettings(settings);
    if (!MODEL::s_model) MODEL::s_model = new Alpha_Only_Model();
    if (ATOOLS::s_kftable.find(kf_e) == ATOOLS::s_kftable.end())
      ATOOLS::AddParticle(kf_e, 0.000511, .0, .0, -3, 0, 1, 0, 1, 1, 0, "e-", "e+", "e-", "e+");
    ATOOLS::Flavour(kf_e).SetMass(0.00051099895);
    ATOOLS::Flavour(kf_e).SetMassOn(true);
  }

  Vec4D OnShell(double m, double px, double py, double pz)
  {
    return Vec4D(std::sqrt(m*m + px*px + py*py + pz*pz), px, py, pz);
  }

  struct Line {
    const char *name;
    YFS::dipoletype::code type;
    Vec4D p1, p2;
    double m1, m2;
  };

  YFS::Dipole MakeDipole(const Line &l)
  {
    // B has no charges in it: the flavours only fill the dipole
    const ATOOLS::Vec4D_Vector p({l.p1, l.p2});
    const ATOOLS::Flavour_Vector fl(2, ATOOLS::Flavour(kf_e));
    YFS::Dipole d(fl, p, p, l.type, alpha0);
    d.SetMass(0, l.m1);
    d.SetMass(1, l.m2);
    return d;
  }

  std::vector<Line> Lines()
  {
    const double me(0.00051099895), mmu(0.1056583755), mtau(1.77693);
    return {
      {"initial e+e- at 10.58 GeV", YFS::dipoletype::initial,
       OnShell(me, 0., 0., 5.29), OnShell(me, 0., 0., -5.29), me, me},
      {"final mu+mu- at 10.58 GeV", YFS::dipoletype::final,
       OnShell(mmu, 3., 0., 4.), OnShell(mmu, -3., 0., -4.), mmu, mmu},
      {"final mu tau, boosted", YFS::dipoletype::final,
       OnShell(mmu, 3., 1., 9.), OnShell(mtau, -2., 0., 4.), mmu, mtau},
      {"initial-final mu -> mu", YFS::dipoletype::ifi,
       OnShell(mmu, 0., 0., 5.), OnShell(mmu, 3., 0., 4.), mmu, mmu},
      {"initial-final e -> mu", YFS::dipoletype::ifi,
       OnShell(me, 0., 0., 5.), OnShell(mmu, 3., 0., -4.), me, mmu},
    };
  }

  // the virtual B with a photon mass
  double PhotonMassB(YFS::YFS_Form_Factor &ff, const Line &l, double lambda)
  {
    if (l.type != YFS::dipoletype::ifi)
      return ff.BVV_full_impl(l.p1, l.p2, l.m1, l.m2, lambda, 0);
    const double p1p2(l.p1*l.p2);
    return alpha0/M_PI*((p1p2*ff.A(p1p2, l.m1, l.m2) - 1.)*std::log(lambda*lambda/(l.m1*l.m2))
                        + ff.BVirtTExactFinite((l.p1 - l.p2).Abs2(), l.m1, l.m2));
  }

}

TEST_CASE("YFS virtual subtraction: mu enters with the coefficient of the pole",
          "[YFS][VirtualSubtraction]") {
  InitYFS();
  Form_Factor_At_Scale ff;
  for (const Line &l : Lines()) {
    INFO(l.name);
    YFS::Dipole d(MakeDipole(l));
    ff.SetScale(1.);
    const DivArrD ref(ff.BVirtEps(d));
    REQUIRE(std::abs(ref.GetIR()) > 1e-4);
    CHECK(ref.GetIR2() == 0.);
    for (double mu : scales) {
      INFO("mu = " << mu);
      ff.SetScale(mu);
      const DivArrD b(ff.BVirtEps(d));
      CHECK(b.GetIR() == Approx(ref.GetIR()).epsilon(1e-14));
      CHECK(b.GetFinite() + b.GetIR()*std::log(mu*mu) == Approx(ref.GetFinite()).margin(1e-12));
    }
  }
}

TEST_CASE("YFS virtual subtraction: dim. reg. at mu is the photon mass at lambda = mu",
          "[YFS][VirtualSubtraction]") {
  InitYFS();
  Form_Factor_At_Scale ff;
  for (const Line &l : Lines()) {
    INFO(l.name);
    YFS::Dipole d(MakeDipole(l));
    for (double mu : scales) {
      INFO("mu = " << mu);
      ff.SetScale(mu);
      CHECK(ff.BVirtEps(d).GetFinite() == Approx(PhotonMassB(ff, l, mu)).margin(1e-12));
    }
  }
}

/*
  e+e- -> X with m_e^2 << s: the one-loop vertex on the Born, 2 Re F_1, is
    alpha/pi [(L - 1) ln(lambda^2/m^2) - L^2/2 + 3 L/2 - 2 + 2 pi^2/3],
  L = ln(s/m^2), and less B it leaves the hard part alpha/pi (L - 1).
*/
TEST_CASE("YFS virtual subtraction: one-loop vertex - B is alpha/pi (L - 1) at any mu",
          "[YFS][VirtualSubtraction]") {
  InitYFS();
  Form_Factor_At_Scale ff;
  const Line l(Lines()[0]);
  const double L(std::log((l.p1 + l.p2).Abs2()/(l.m1*l.m1)));
  for (double eps : {4.*M_PI, 1., 30.}) {
    INFO("eps scheme factor = " << eps);
    for (double mu : scales) {
      INFO("mu = " << mu);
      ff.SetScale(mu, eps);
      YFS::Dipole d(MakeDipole(l));
      const DivArrD lambda2(0., -1., 0., std::log(4.*M_PI*mu*mu/(l.m1*l.m1)/eps), 0., 0.);
      const DivArrD loop((lambda2*(L - 1.) + (-0.5*L*L + 1.5*L - 2. + 2.*M_PI*M_PI/3.))
                         *(alpha0/M_PI));
      const DivArrD hard(loop - ff.BVirtEps(d));
      CHECK(hard.GetIR() == Approx(0.).margin(1e-8));
      CHECK(hard.GetFinite() == Approx(alpha0/M_PI*(L - 1.)).margin(1e-8));
    }
  }
}

TEST_CASE("YFS virtual subtraction: virtual + real has no pole and no mu",
          "[YFS][VirtualSubtraction]") {
  InitYFS();
  Form_Factor_At_Scale ff;
  for (const Line &l : Lines()) {
    INFO(l.name);
    YFS::Dipole d(MakeDipole(l));
    const double kmax(0.01*l.p1[0]), lambda(1e-10);
    // the same sum with a photon mass
    const double y(ff.BVR_full(l.p1*l.p2, l.p1[0], l.p2[0], l.m1, l.m2, kmax, lambda, 0)
                   + PhotonMassB(ff, l, lambda));
    for (double mu : scales) {
      INFO("mu = " << mu);
      ff.SetScale(mu);
      const DivArrD sum(ff.BVirtEps(d) + ff.BVR_full_eps(d, kmax, 0));
      CHECK(sum.GetIR() == Approx(0.).margin(1e-14));
      CHECK(sum.GetFinite() == Approx(y).margin(1e-11));
    }
  }
}

TEST_CASE("YFS exponent: no FULL_FORM depends on mu", "[YFS][VirtualSubtraction]") {
  InitYFS();
  for (int fullform : {1, 2, 3}) {
    INFO("FULL_FORM " << fullform);
    Form_Factor_At_Scale ff(fullform);
    for (const Line &l : Lines()) {
      // the initial-final exponent has its own function, IFForFac
      if (l.type == YFS::dipoletype::ifi) continue;
      INFO(l.name);
      YFS::Dipole d(MakeDipole(l));
      const double kmax(0.01*l.p1[0]);
      ff.SetScale(1.);
      const double ref(ff.BVR_full(d, kmax));
      for (double mu : scales) {
        INFO("mu = " << mu);
        ff.SetScale(mu);
        CHECK(ff.BVR_full(d, kmax) == Approx(ref).margin(1e-11));
      }
    }
  }
}

/*
  The event's sum over the initial, final and initial-final dipoles with their
  charges. RealSoftSum is the real B~ of the same dipoles.
*/
TEST_CASE("YFS virtual subtraction: the sum over the dipoles of an event has no mu",
          "[YFS][VirtualSubtraction]") {
  InitYFS("YFS: {MODE: ISRFSR}");
  const double m(ATOOLS::Flavour(kf_e).Mass()), E(5.29), p(std::sqrt(E*E - m*m));
  const ATOOLS::Flavour em(kf_e), ep(kf_e, true);
  const ATOOLS::Flavour_Vector fl({em, ep, em, ep});
  const ATOOLS::Vec4D_Vector mom({Vec4D(E, 0., 0., p), Vec4D(E, 0., 0., -p),
                                  Vec4D(E, 0.6*p, 0., 0.8*p), Vec4D(E, -0.6*p, 0., -0.8*p)});
  YFS::Define_Dipoles dipoles;
  Scale_Only_Loop loop;
  dipoles.p_yfsFormFact->p_virt = &loop;
  dipoles.MakeDipolesII(fl, mom, mom);
  dipoles.MakeDipoles(fl, mom, mom);
  dipoles.MakeDipolesIF(fl, mom, mom);
  auto subtraction = [&](double mu, double eps) {
    loop.SetScale(mu, eps);
    return dipoles.CalculateVirtualSub();
  };
  const double msbar(4.*M_PI), kmax(0.05);
  const double ref(subtraction(1., msbar)), pole(dipoles.Get_E1());
  const double exponent(ref + dipoles.RealSoftSum(kmax));
  REQUIRE(std::abs(pole) > 1e-2);
  for (double eps : {msbar, 1.}) {
    INFO("eps scheme factor = " << eps);
    for (double mu : scales) {
      INFO("mu = " << mu);
      const double b(subtraction(mu, eps));
      CHECK(dipoles.Get_E1() == Approx(pole).epsilon(1e-13));
      CHECK(b + pole*std::log(mu*mu*msbar/eps) == Approx(ref).margin(1e-11));
      CHECK(b + dipoles.RealSoftSum(kmax) == Approx(exponent).margin(1e-11));
    }
  }
}
