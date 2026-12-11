#ifndef MODEL_SM_TwoPhoton_FormFactor_H
#define MODEL_SM_TwoPhoton_FormFactor_H
#include "ATOOLS/Math/MyComplex.H"
#include "ATOOLS/Phys/Flavour.H"

namespace METOOLS {

  //! TWO_PHOTON_FORM_FACTOR: <P>: Model, the transition form factor of the
  //! gamma gamma P vertex: vmd, the factorised P(q1^2) P(q2^2) of fixed-width
  //! Breit-Wigners, or ckt (pi0 and eta), the resonance chiral model with
  //! three vector octets of Czyz, Kisza, Tracz, arXiv:1711.00820, Table II
  //! fit 1 or fit 2 (TWO_PHOTON_FORM_FACTOR: <P>: CKTFit: Fit1 or Fit2,
  //! default Fit1); with ckt the coupling f defaults to the model's own F(0, 0)
  enum class TwoPhotonFFModel { vmd, ckt };
  TwoPhotonFFModel ReadTwoPhotonFFModel(const kf_code & ps);
  const char * TwoPhotonFFModelName(const TwoPhotonFFModel & model);

  /*!
    The transition form factor T(q1^2, q2^2) of pi0, eta, eta' at photon
    virtualities q1^2, q2^2, normalised to T(0, 0) = 1, as on the gamma gamma P
    vertex (FFTFF): P(q1^2) P(q2^2) for Model: vmd, F(q1^2, q2^2)/F(0, 0) for
    Model: ckt.  For callers outside a Comix vertex, e.g. one-loop virtuals
    with a pseudoscalar exchange.
  */
  Complex TransitionFormFactor(const kf_code & ps, const double & q1sq,
                               const double & q2sq);

  /*!
    g_{gamma gamma P} = alpha/(pi f_P) of the gamma gamma P vertex, f_P from
    TWO_PHOTON_FORM_FACTOR: <P>: f (or g_gammagammaP), as on the vertex.
  */
  double TwoPhotonCoupling(const kf_code & ps, const double & alpha);

}

#endif
