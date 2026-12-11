#include "METOOLS/HadronCurrents/FormFactors/Line_Shapes.H"
#include "METOOLS/HadronCurrents/FormFactors/F0_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Rho_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Omega_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/A1_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Kstar_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/K1_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/A0_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/K_0_800_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/NStar_Decays.H"
#include "METOOLS/HadronCurrents/FormFactors/Delta_Decays.H"
#include "ATOOLS/Org/Message.H"


using namespace METOOLS;
using namespace ATOOLS;
using namespace std;


/////////////////////////////////////////////////////////////
//
// Wrapper class around all lineshapes (i.e. total widths)
//
/////////////////////////////////////////////////////////////

namespace METOOLS {
  Line_Shapes * LineShapes(NULL);
}

Line_Shapes::Line_Shapes() {}

void Line_Shapes::Init() {
  msg_Tracking()<<"=================================================\n";
  Add(Flavour(kf_f_0_600),          new F_0_500_Lineshape());
  Add(Flavour(kf_rho_770),          new Rho_770_0_Lineshape());
  Add(Flavour(kf_rho_770_plus),     new Rho_770_plus_Lineshape());
  Add(Flavour(kf_omega_782),        new Omega_782_Lineshape());
  Add(Flavour(kf_rho_1450),         new Rho_1450_0_Lineshape());
  Add(Flavour(kf_rho_1450_plus),    new Rho_1450_plus_Lineshape());
  Add(Flavour(kf_rho_1700),         new Rho_1700_0_Lineshape());
  Add(Flavour(kf_rho_1700_plus),    new Rho_1700_plus_Lineshape());
  Add(Flavour(kf_omega_1420),       new Omega_1420_Lineshape());
  Add(Flavour(kf_omega_1600),       new Omega_1600_Lineshape());
  Add(Flavour(kf_a_1_1260_plus),    new A1_1260_plus_Lineshape());
  Add(Flavour(kf_a_1_1260),         new A1_1260_0_Lineshape());
  // The NEUTRAL K*(892) and K*(1410) lineshapes were already
  // implemented in Kstar_Decays.C but never registered here, so
  // LineShapes->Get(K*(892)^0) returned NULL and any caller asking for
  // 313 either threw or silently fell back on the charged partner.
  // They differ from the charged ones in more than a label: the
  // neutral K*(892) has K gamma at 0.246% against 0.098% for the
  // charged one, and the K pi running widths use the K0/K+ and
  // pi0/pi+ mass splittings.
  Add(Flavour(kf_K_star_892),       new Kstar_892_0_Lineshape());
  Add(Flavour(kf_K_star_892_plus),  new Kstar_892_plus_Lineshape());
  Add(Flavour(kf_K_star_1410),      new Kstar_1410_0_Lineshape());
  Add(Flavour(kf_K_star_1410_plus), new Kstar_1410_plus_Lineshape());
  Add(Flavour(kf_K_0_star_1430),      new Kstar0_1430_0_Lineshape());
  Add(Flavour(kf_K_0_star_1430_plus), new Kstar0_1430_plus_Lineshape());
  Add(Flavour(kf_K_0_800),            new K_0_800_0_Lineshape());
  Add(Flavour(kf_K_0_800_plus),       new K_0_800_plus_Lineshape());
  Add(Flavour(kf_K_star_1680),        new Kstar_1680_0_Lineshape());
  Add(Flavour(kf_K_star_1680_plus),   new Kstar_1680_plus_Lineshape());
  Add(Flavour(kf_K_1_1270),      new K1_1270_0_Lineshape());
  Add(Flavour(kf_K_1_1270_plus), new K1_1270_plus_Lineshape());
  Add(Flavour(kf_K_1_1400),      new K1_1400_0_Lineshape());
  Add(Flavour(kf_K_1_1400_plus), new K1_1400_plus_Lineshape());
  Add(Flavour(kf_a_0_980),        new A0_980_0_Lineshape());
  Add(Flavour(kf_a_0_980_plus),   new A0_980_plus_Lineshape());
  Add(Flavour(kf_a_0_1450),       new A0_1450_0_Lineshape());
  Add(Flavour(kf_a_0_1450_plus),  new A0_1450_plus_Lineshape());
  // phi(1020): kf_phi_1020=333, confirmed against the real
  // ATOOLS/Phys/Flavour_Tags.H.
  Add(Flavour(kf_phi_1020),      new Phi_1020_Lineshape());
  Add(Flavour(kf_N_1440),         new N_1440_0_Lineshape());
  Add(Flavour(kf_N_1440_plus),    new N_1440_plus_Lineshape());
  Add(Flavour(kf_N_1535),         new N_1535_0_Lineshape());
  Add(Flavour(kf_N_1535_plus),    new N_1535_plus_Lineshape());
  Add(Flavour(kf_Delta_1232_minus),     new Delta_1232_minus_Lineshape());
  Add(Flavour(kf_Delta_1232),           new Delta_1232_0_Lineshape());
  Add(Flavour(kf_Delta_1232_plus),      new Delta_1232_plus_Lineshape());
  Add(Flavour(kf_Delta_1232_plus_plus), new Delta_1232_plus_plus_Lineshape());
  Add(Flavour(kf_N_1520),         new N_1520_0_Lineshape());
  Add(Flavour(kf_N_1520_plus),    new N_1520_plus_Lineshape());
  msg_Tracking()<<"Initialised "<<m_lineshapes.size()<<" lineshapes.\n"
	   <<"=================================================\n";
}

Line_Shapes::~Line_Shapes() {
  while (!m_lineshapes.empty()) {
    m_lineshapes.begin()->second->OutputLineshape(0.,3.,300);
    delete m_lineshapes.begin()->second;
    m_lineshapes.erase(m_lineshapes.begin());
  }
}

Total_Width_Base * Line_Shapes::Get(const ATOOLS::Flavour & inflav) {
  long int kfcode = inflav.Kfcode();
  map<long int,Total_Width_Base *>::iterator lsit=m_lineshapes.find(kfcode);
  if (lsit==m_lineshapes.end()) return NULL;
  return lsit->second;
}

void Line_Shapes::Add(const ATOOLS::Flavour & inflav,
		      Total_Width_Base * lineshape) {
  long int kfcode = inflav.Kfcode();
  map<long int,Total_Width_Base *>::iterator lsit=m_lineshapes.find(kfcode);
  if (lsit==m_lineshapes.end()) m_lineshapes[kfcode] = lineshape;
  else {
    delete lsit->second;
    lsit->second = lineshape;
  }
}
