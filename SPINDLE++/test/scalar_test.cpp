/*
   The light scalar nonet: f_0(980) (9010221) is named with a_0(980), K_0*
   and f_0(500), not as an L = 1 state, and no other iso code is folded in;
   and at the default Mixing_0++ (ideal mixing) the octet-like slot, which
   f_0(980) takes, is s sbar and the singlet-like one, f_0(500)'s, is
   (u ubar + d dbar)/sqrt 2, by the constructor's wave-function weights.
*/
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>

namespace ATOOLS { Random * ran = new Random(5); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE;

static int bad = 0;
static void chk(const char * n,bool ok) {
  printf("  %-62s %s\n",n,ok?"ok":"<-- FAILED"); if (!ok) bad++;
}

int main() {
  const std::string a0 = Multiplet_Table::MultipletNameOf(9000111);
  printf("  a_0(980) %s, K_0* %s, f_0(500) %s, f_0(980) %s, eta(1405) %s\n",
         a0.c_str(),Multiplet_Table::MultipletNameOf(9000311).c_str(),
         Multiplet_Table::MultipletNameOf(9000221).c_str(),Multiplet_Table::MultipletNameOf(9010221).c_str(),
         Multiplet_Table::MultipletNameOf(9020221).c_str());
  chk("f_0(980) is in the light scalars' multiplet",
      a0=="M_I1_R0_L0_J0" && Multiplet_Table::MultipletNameOf(9010221)==a0 &&
      Multiplet_Table::MultipletNameOf(-9010221)==a0);
  chk("so are K_0* and f_0(500)",
      Multiplet_Table::MultipletNameOf(9000311)==a0 && Multiplet_Table::MultipletNameOf(9000221)==a0);
  chk("only f_0(980) is folded: 9020221 keeps its own name",
      Multiplet_Table::MultipletNameOf(9020221)=="M_I1_R0_L2_J0" && !Multiplet_Table::IsSecondScalar(9020221));
  //! the weights of Multiplet_Constructor's Octet- and SingletMesonWaveFunction
  const double th = hadpars->Get("Mixing_Angle_0++"), c = cos(th), s = sin(th);
  const double oct_n = c/sqrt(6.)-s/sqrt(3.), oct_s = -2.*c/sqrt(6.)-s/sqrt(3.);
  const double sin_n = s/sqrt(6.)+c/sqrt(3.), sin_s = -2.*s/sqrt(6.)+c/sqrt(3.);
  printf("  Mixing_0++ %.4f rad: octet-like n %.3f s %.3f, singlet-like n %.3f"
         " s %.3f\n",th,oct_n,oct_s,sin_n,sin_s);
  chk("ideal mixing: f_0(980) is s sbar",
      std::fabs(oct_n)<1.e-9 && std::fabs(std::fabs(oct_s)-1.)<1.e-9);
  chk("ideal mixing: f_0(500) is (u ubar + d dbar)/sqrt 2",
      std::fabs(sin_s)<1.e-9 && std::fabs(sin_n-1./sqrt(2.))<1.e-9);
  printf(bad ? "\n  %d FAILED\n" : "\n  all ok\n",bad);
  return bad ? 1 : 0;
}
