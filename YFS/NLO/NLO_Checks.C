#include "YFS/NLO/NLO_Base.H"
#include "YFS/NLO/NLO_Base_Internal.H"
#include "MODEL/Main/Model_Base.H"
#include "PHASIC++/Process/ME_Generator_Base.H"

#include "ATOOLS/Math/Histogram_2D.H"
#include "ATOOLS/Math/Histogram.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Math/MathTools.H"

#include <algorithm>
#include <fstream>
#include <iomanip>

using namespace ATOOLS;
using namespace YFS;
using namespace std;

// Diagnostic streams and residual accumulator for the checks below.
std::ofstream out_sub, out_real, out_finite;
std::ofstream out_virtual;

struct SubCheckAccumulator {
  size_t n = 0;
  double e_first = 0, e_last = 0, r_first = 0, r_last = 0, r_min = 0, r_max = 0;
  void Add(double e, double r) {
    if (n == 0) {
      e_first = e;
      r_first = r;
      r_min = r_max = r;
    }
    e_last = e;
    r_last = r;
    r_min = ATOOLS::Min(r_min, r);
    r_max = ATOOLS::Max(r_max, r);
    ++n;
  }
  void Print(const std::string &label) const {
    if (n == 0) {
      msg_Info() << om::brown << label << ": no points evaluated." << om::reset << "\n";
      return;
    }
    const bool converged = r_last < 1e-3 * ATOOLS::Max(r_first, 1e-300);
    msg_Info() << om::bold << "=== " << label << " ===" << om::reset << "\n"
               << "  points             : " << n << "\n"
               << "  photon energy      : " << e_first << " -> " << e_last << "\n"
               << "  |residual|/Born    : " << (converged ? om::green : om::red)
               << r_first << " -> " << r_last << om::reset
               << "  (range [" << r_min << ", " << r_max << "])\n";
    if (r_first > 0. && !IsZero(r_last))
      msg_Info() << "  suppression factor : " << (r_first / r_last) << "x\n";
    msg_Info() << "  " << (converged ? om::green : om::red) << om::bold
               << (converged
                       ? "OK: residual -> 0 in the soft limit"
                       : "WARNING: residual does not appear to vanish in the "
                         "soft limit - check the subtraction!")
               << om::reset << "\n";
  }
};


void NLO_Base::WriteHistograms() {
  if (!(m_check_real_sub || m_check_poles))
    return;
    string name;
    for (auto &hit : m_histograms2d) {
      name = string(m_debugDIR_NLO) + "/" + hit.first + string(".dat");
      hit.second->Finalize();
      hit.second->Output(name);
    }
    for (auto &hit : m_histograms1d) {
      name = string(m_debugDIR_NLO) + "/" + hit.first + string(".dat");
      hit.second->MPISync();
      hit.second->Finalize();
      hit.second->Output(name);
    }
    // Owned by the maps; nothing to delete.
}


void NLO_Base::CheckRealSub(Vec4D k, int mode) {
  double real;
  const std::string gen(p_real?p_real->ActiveGenName():"none");
  std::string tag(gen);
  for (auto f : m_flavs) { tag += "_"; tag += f.IDName(); }
  std::string filename  = "Real_subtracted_" + tag + ".txt";
  std::string filename1 = "Sub_term_"        + tag + ".txt";
  std::string filename2 = "Real_ME_"         + tag + ".txt";
  if (ATOOLS::FileExists(filename))
    ATOOLS::Remove(filename);
  if (ATOOLS::FileExists(filename1))
    ATOOLS::Remove(filename1);
  if (ATOOLS::FileExists(filename2))
    ATOOLS::Remove(filename2);
  out_finite.open(filename, std::ios_base::app);
  out_sub.open(filename1, std::ios_base::app);
  out_real.open(filename2, std::ios_base::app);
  SubCheckAccumulator acc;
  for (double i = 1; i < 20; i += 0.1) {
    k = k / i;
    real = CalculateReal(k, /*raw*/mode >= 3);
    if (k.E() <= m_isrcut*sqrt(m_s))
      break;
    out_finite << k.E() << "," << fabs(real) / m_born << std::endl;
    out_real << k.E() << "," << (m_real)*p_nlodipoles->CalculateFlux(k)
             << std::endl;
    out_sub << k.E() << "," << m_subloc * m_born / m_rescale_alpha << std::endl;
    acc.Add(k.E(), fabs(real) / m_born);
  }
  acc.Print("Real subtraction check (" + filename + ")");
  out_finite.close();
  out_real.close();
  out_sub.close();
  exit(0);
}

/*!
  The soft-limit expectation (SubCheckAccumulator's "residual -> 0") does not
  apply here: the electron mass regulates the collinear region rather than
  removing it, so the subtracted residual approaches a FINITE value, not
  zero, as theta -> 0. The meaningful test is the one used throughout the
  Comix collinear-precision work this session: the eikonal theorem forces
  the raw real ME, divided by the closed-form massive eikonal S, to be FLAT
  in theta. That ratio is column 2 of the primary output file; a numerically
  unstable generator shows up as a departure from flat, not as a blow-up.
*/
void NLO_Base::CheckRealCollinearSub(Vec4D k, int mode) {
  double real;
  const std::string gen(p_real?p_real->ActiveGenName():"none");
  std::string tag(gen);
  for (auto f : m_flavs) { tag += "_"; tag += f.IDName(); }
  std::string filename  = "RealCollinear_subtracted_" + tag + ".txt";
  std::string filename1 = "SubCollinear_term_"        + tag + ".txt";
  std::string filename2 = "RealCollinear_ME_"         + tag + ".txt";
  if (ATOOLS::FileExists(filename))  ATOOLS::Remove(filename);
  if (ATOOLS::FileExists(filename1)) ATOOLS::Remove(filename1);
  if (ATOOLS::FileExists(filename2)) ATOOLS::Remove(filename2);
  out_finite.open(filename,  std::ios_base::app);
  out_sub.open(filename1,    std::ios_base::app);
  out_real.open(filename2,   std::ios_base::app);

  // p1, p2: the two beams. The eikonal S needs mass and energy from the same leg.
  const Vec4D p1(m_plab[0]), p2(m_plab[1]);
  const double me(m_flavs[0].Mass()), Eb(p1[0]), Eg(k.E());
  const double mth(me>0.0 && Eb>0.0 ? me/Eb : 1e-5);
  if (Eg<=0.0 || me<=0.0) {
    msg_Error()<<METHOD<<"(): bad trigger point (Eg="<<Eg<<" me="<<me<<").\n";
    out_finite.close(); out_sub.close(); out_real.close();
    exit(0);
  }

  // Scan window: 7 decades of theta from 0.1x to 1e6x the mass angle m_e/E.
  static constexpr int SCAN_POINTS = 25;
  static constexpr double SCAN_DECADES = 7.0;
  static constexpr double SCAN_MIN_DECADE_OFFSET = -1.0;  // starts at 10^-1 x mth

  SubCheckAccumulator acc;
  double firstratio(0.0);
  for (int it(0); it<SCAN_POINTS; ++it) {
    const double th(mth*pow(10.0, SCAN_MIN_DECADE_OFFSET
                                   + SCAN_DECADES*it/(SCAN_POINTS-1)));
    if (th<=0.0 || th>=M_PI) continue;
    const Vec4D kk(Eg, Eg*sin(th), 0.0, Eg*cos(th));
    real = CalculateReal(kk, /*raw*/mode >= 3);
    // eikonal of the two charged initial-state legs, mass terms included
    const double pk1(p1*kk), pk2(p2*kk), p12(p1*p2);
    const double S(2.0*p12/(pk1*pk2)-me*me/(pk1*pk1)-me*me/(pk2*pk2));
    const double ratio(S!=0.0 ? m_real/S : 0.0);
    if (it==0) firstratio = ratio;
    out_finite << th << "," << ratio << std::endl;
    out_real   << th << "," << (m_real)*p_nlodipoles->CalculateFlux(kk) << std::endl;
    out_sub    << th << "," << fabs(real)/m_born << std::endl;
    acc.Add(th, ratio);
  }
  // Flat is the correct answer here, so report the spread of the ratio directly.
  if (firstratio!=0.0)
    msg_Info()<<om::bold<<"=== Real collinear-limit check ("<<filename<<") ===\n"
              <<om::reset<<"  eikonal ratio range over the scan : ["
              <<acc.r_min<<", "<<acc.r_max<<"]  (flat = numerically stable)\n"
              <<"  first/last                        : "<<acc.r_first<<" / "<<acc.r_last<<"\n";
  out_finite.close();
  out_real.close();
  out_sub.close();
  exit(0);
}

void NLO_Base::CheckMassReg() {
  double virt;
  if (m_check_mass_reg == 1 && !m_realvirt) {
    out_sub.open("yfs-sub.txt", std::ios_base::app);
    out_virtual.open("virtual-res.txt",
                    std::ios_base::app); // append instead of overwrite
    out_finite.open("yfs-finite.txt", std::ios_base::app);
    if (!HasISR())
      virt = p_virt->Calc(m_bornMomenta, m_born);
    else
      virt = p_virt->Calc(m_plab, m_born);
    if (!IsEqual(m_born, p_virt->p_loop_me->ME_Born() * m_rescale_alpha,
                 1e-6)) {
      msg_Error() << METHOD
                  << "\n Warning! Loop provider's born is different! YFS "
                     "Subtraction likely fails\n"
                  << "Loop Provider " << ":  " << p_virt->p_loop_me->ME_Born()
                  << "Sherpa" << ":  " << m_born;
    }
    double sub = p_dipoles->CalculateVirtualSub();
    std::cout << setprecision(15);
    out_sub << setprecision(15) << m_photonMass << ","
            << -sub * m_born / m_rescale_alpha << std::endl;
    out_virtual << setprecision(15) << m_photonMass << "," << virt << std::endl;
    out_finite << setprecision(15) << m_photonMass << ","
               << virt - sub * m_born / m_rescale_alpha << std::endl;
    out_sub.close();
    out_virtual.close();
    exit(0);
  }
}

void NLO_Base::RecordSubScatter(const Vec4D &k, double residual,
                                const std::string &tag, double eik) {
  if (!m_subscatter.is_open()) {
    // per-rank filename so MPI ranks do not clobber a shared file.
    int rank = 0;
#ifdef USING__MPI
    if (mpi->Size() > 1) rank = mpi->Rank();
#endif
    // tag == "rr": double-real record, otherwise single-real.
    const std::string gen(tag=="rr"
      ? (p_realreal?p_realreal->ActiveGenName():"none")
      : (p_real?p_real->ActiveGenName():"none"));
    std::string fn = "sub_angle_energy_" + gen;
    for (auto f : m_flavs) { fn += "_"; fn += f.IDName(); }
    fn += "_rank" + std::to_string(rank) + ".txt";
    if (ATOOLS::FileExists(fn)) ATOOLS::Remove(fn);
    m_subscatter.open(fn.c_str(), std::ios_base::app);
    m_subscatter << "# tag  E_gamma  pT_gamma  theta_charged[rad]  nearest_kf  "
                 << "residual  eik(S~product)\n";
  }
  // angle of the photon k to the nearest charged particle
  const Vec4D_Vector &mom =
      (m_reallab.size() >= m_flavs.size() ? m_reallab : m_plab);
  double th(-1.);
  int ni(-1);
  for (size_t j(0); j < m_flavs.size() && j < mom.size(); ++j) {
    if (m_flavs[j].IntCharge() == 0) continue;
    double t = k.Theta(mom[j]);
    if (th < 0. || t < th) { th = t; ni = j; }
  }
  m_subscatter << std::setprecision(10) << tag << " " << k.E() << " "
               << k.PPerp() << " " << th << " "
               << (ni >= 0 ? (m_flavs[ni].IsAnti() ? -(long)m_flavs[ni].Kfcode()
                                                   : (long)m_flavs[ni].Kfcode())
                           : 0)
               << " " << residual << " " << eik << "\n";
}

void NLO_Base::CheckMasses(Vec4D_Vector &p, int realmode) {
  bool allonshell = true;
  std::vector<double> masses;
  Flavour_Vector flavs = m_flavs;
  if (realmode >= 1)
    flavs.push_back(Flavour(kf_photon));
  if (realmode >= 2)
    flavs.push_back(Flavour(kf_photon));
  if (p.size() != flavs.size())
    msg_Error() << "Mismatch between mass and flavour vectors in " << METHOD
                << std::endl;
  for (int i = 0; i < p.size(); ++i) {
    masses.push_back(flavs[i].Mass());
    if (!IsEqual(p[i].Mass(), flavs[i].Mass()) && flavs[i].Mass() != 0) {
      allonshell = false;
    }
  }
  if (!allonshell) {
    m_stretcher.StretchMomenta(p, masses);
  }
}

bool NLO_Base::CheckMomentumConservation(Vec4D_Vector p) {
  Vec4D incoming = p[0] + p[1];
  Vec4D outgoing;
  for (int i = 2; i < p.size(); ++i) {
    if (p[i].E() < 0 || IsBad(p[i].E())) {
      msg_Error() << "Energy less than zero!: " << p[i] << std::endl;
      return false;
    }
    outgoing += p[i];
  }
  Vec4D diff = incoming - outgoing;
  if (!IsEqual(incoming, outgoing, 1e-8)) {
    msg_Error() << METHOD << std::endl
                << "Momentum not conserverd in YFS NLO" << std::endl
                << "Incoming momentum = " << incoming << std::endl
                << "Outgoing momentum = " << outgoing << std::endl
                << "Difference = " << diff << std::endl
                << "Vetoing Event " << std::endl;
    return false;
  }
  return true;
}


// YFS: VIRTUAL_CHECK: the loops checked in a second frame and dropped
void NLO_Base::ReportVirtualCheck()
{
  static const bool vchk(ATOOLS::Settings::GetMainSettings()["YFS"]
                         ["VIRTUAL_CHECK"].SetDefault(false).Get<bool>());
  if (vchk)
    msg_Out()<<"YFS: VIRTUAL_CHECK (this rank): Born-level loops checked in a second "
             <<"frame "<<m_vLoopChecked<<", dropped as unstable "<<m_vLoopUnstable
             <<" (their share of the sum of m_born: "
             <<(m_vLoopBornSum > 0. ? m_vLoopUnstableBorn/m_vLoopBornSum : 0.)
             <<")"<<std::endl;
  if (m_vLoopRmin > 0)
    msg_Out()<<"YFS: VIRTUAL_RMIN (this rank): Born-level loops dropped for a Born photon "
             <<"near a beam "<<m_vLoopRmin<<" (their share of the sum of m_born: "
             <<(m_vLoopBornSum > 0. ? m_vLoopRminBorn/m_vLoopBornSum : 0.)<<")"<<std::endl;
  if (m_vFracEvaluated + m_vFracSkipped > 0)
    msg_Out()<<"YFS: VIRTUAL_FRACTION (this rank): Born-level loop evaluated on "
             <<m_vFracEvaluated<<" events, v = v0 on "<<m_vFracSkipped
             <<"; mean evaluated v "<<(m_vFracEvaluated > 0 ? m_vFracSum/m_vFracEvaluated : 0.)
             <<", final v0 "<<VirtualFractionV0()<<std::endl;
  if (m_rvFracEvaluated + m_rvFracSkipped > 0)
    msg_Out()<<"ACRAIC: RV_FRACTION (this rank): exact real-virtual loops on "
             <<m_rvFracEvaluated<<" events, skipped on "<<m_rvFracSkipped<<std::endl;
}

