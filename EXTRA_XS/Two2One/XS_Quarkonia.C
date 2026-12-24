#include "EXTRA_XS/Main/ME2_Base.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Phys/Flow.H"
#include "ATOOLS/Phys/LDME.H"
#include "MODEL/Main/Model_Base.H"
#include "MODEL/UFO/UFO_Model.H"
#include "PHASIC++/Process/External_ME_Args.H"

using namespace ATOOLS;
using namespace PHASIC;

namespace EXTRAXS {

  class XS_gg_1S0 : public ME2_Base {
    bool m_octet;
    double m_born;

  public:
    XS_gg_1S0(const External_ME_Args &args, const double ldme)
      : ME2_Base(args), m_octet(args.m_outflavs[0].IsOctetMeson())
    {
      m_oqcd = 2;
      m_oew = 0;
      const auto &onium = args.m_outflavs[0];
      const double mass = m_octet ? 2.0 * Flavour(kf_c).Mass(true) : onium.Mass();
      const double alpha_s = MODEL::s_model->ScalarConstant("alpha_S");
      // Cho and Leibovich, hep-ph/9511315, Eq. (2.24), for the octet.
      // Petrelli et al., hep-ph/9707223, Eq. (251), uses the singlet
      // LDME |R(0)|^2/(4*pi). Sherpa stores 9*|R(0)|^2/(2*pi),
      // as used by the singlet 2 -> 2 processes and VV1S0 kernels.
      // The octet LDME needs no conversion (Petrelli et al., Eq. (236)).
      const double coefficient = m_octet ? 5.0 / 192.0 : 1.0 / 12.0;
      const double production_ldme = m_octet ? ldme : ldme / 18.0;
      m_born = coefficient * sqr(4.0 * M_PI * alpha_s) * production_ldme / mass;
    }

    double operator()(const Vec4D_Vector &) override
    {
      return m_born * CouplingFactor(2, 0);
    }

    bool SetColours(const Vec4D_Vector &) override
    {
      if (m_octet) {
        const size_t side = ran->Get() < 0.5 ? 0 : 1;
        m_colours[0][side] = m_colours[1][1-side] = Flow::Counter();
        m_colours[0][1-side] = m_colours[2][1-side] = Flow::Counter();
        m_colours[1][side] = m_colours[2][side] = Flow::Counter();
      }
      else {
        m_colours[0][0] = m_colours[1][1] = Flow::Counter();
        m_colours[0][1] = m_colours[1][0] = Flow::Counter();
      }
      return true;
    }
  };

}

DECLARE_TREEME2_GETTER(EXTRAXS::XS_gg_1S0, "1XS_gg_1S0")

Tree_ME2_Base *ATOOLS::Getter<Tree_ME2_Base, External_ME_Args, EXTRAXS::XS_gg_1S0>::
operator()(const External_ME_Args &args) const
{
  if (dynamic_cast<UFO::UFO_Model *>(MODEL::s_model)) return nullptr;
  if (args.m_inflavs.size() != 2 || args.m_outflavs.size() != 1 ||
      args.m_orders.size() < 2 || args.m_orders[0] != 2 || args.m_orders[1] != 0 ||
      !args.m_inflavs[0].IsGluon() || !args.m_inflavs[1].IsGluon()) return nullptr;
  const kf_code kf = args.m_outflavs[0].Kfcode();
  if (kf != kf_eta_c_1S && kf != kf_eta_b && kf != kf_1S0_c) return nullptr;
  const double ldme = GetLDME(kf);
  if (IsZero(ldme)) return nullptr;
  return new EXTRAXS::XS_gg_1S0(args, ldme);
}
