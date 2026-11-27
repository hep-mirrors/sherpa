#ifndef YFS_NLO_NC_Weak_H
#define YFS_NLO_NC_Weak_H

#include "ATOOLS/Math/Vector.H"
#include "ATOOLS/Phys/Flavour.H"

#include <complex>
#include <vector>

namespace YFS {

  /*
    The purely weak one-loop correction to neutral-current l f -> l f
    (l = e-, e+; f = d u s c b and antiquarks) for electron-ion running:
      delta = sum_hel 2 Re(M0^* M1_weak) / sum_hel |M0|^2,
  */
  class NC_Weak {
  public:
    //! false when Sherpa was built without SHERPA_ENABLE_YFS_WEAK
    static bool Available();
    //! l f -> l f with the lepton on beam lep, the parton on beam had
    static bool Applies(const ATOOLS::Flavour_Vector &fl, size_t lep, size_t had);

    NC_Weak();
    //! delta_Gmu on the Born l(pin) f(pq) -> l(pout) f
    double Delta(const ATOOLS::Flavour &lepton, const ATOOLS::Flavour &parton,
                 const ATOOLS::Vec4D &pin, const ATOOLS::Vec4D &pq,
                 const ATOOLS::Vec4D &pout);
    double AlphaGmu() const { return m_alpha; }

  private:
    double m_mz, m_mw, m_mh, m_mt, m_mb;
    //! alpha_Gmu with the real W and Z masses, as in the loop calculation
    double m_alpha;
    double m_cache_s = -1., m_cache_t = 1., m_cache_deltar = 0.;
    std::vector<std::complex<double> > m_masters;
    std::vector<double> m_masters_uv;
    void FillMasters(double s, double t);
  };

}

#endif
