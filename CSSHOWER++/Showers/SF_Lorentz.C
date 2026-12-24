#include "CSSHOWER++/Showers/SF_Lorentz.H"

#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "CSSHOWER++/Showers/Splitting_Function_Base.H"
#include "MODEL/Main/Single_Vertex.H"

using namespace CSSHOWER;
using namespace ATOOLS;

double SF_Lorentz::s_kappa=2.0/3.0;

SF_Lorentz::SF_Lorentz(const SF_Key &key):
  p_ms(NULL), p_cf(key.p_cf), m_col(0),
  m_disablepdfrescaling(
      Settings::GetMainSettings()["SHOWER"]["DISABLE_PDF_RESCALING"].Get<bool>()),
  m_pdfmin{ key.m_pdfmin }
{
  m_flavs[0]=key.p_v->in[0].Bar();
  if (key.m_mode==0) {
    m_flavs[1]=key.p_v->in[1];
    m_flavs[2]=key.p_v->in[2];
  }
  else {
    m_flavs[1]=key.p_v->in[2];
    m_flavs[2]=key.p_v->in[1];
  }
}

SF_Lorentz::~SF_Lorentz() {}

double SF_Lorentz::Lambda
(const double &a,const double &b,const double &c) const
{
  return a*a+b*b+c*c-2.*(a*b+a*c+b*c);
}

double SF_Lorentz::Scale(const double z,const double y,
			 const double scale,const double Q2) const
{
  return scale;
}

double SF_Lorentz::JFF(const double &y,const double &mui2,
		       const double &muj2,const double &muk2,
		       const double &muij2)
{
  m_lastJ = (1.-y)*sqr(1.0-mui2-muj2-muk2)/sqrt(Lambda(1.0,muij2,muk2));
  return m_lastJ;
}

double SF_Lorentz::JFI(const double &y,const double &eta,
		       const double &scale)
{
  if (scale < 0. || m_disablepdfrescaling) {
    m_lastJ = 1.0;
  } else {
    // shower cutoff does not take into account spectator flavour
    // so need to freeze PDF at its minimum defined scale
    // nb. initial state leptons have their own prescription in PDF_Electron.
    double q2min(p_sf->PDF()[m_beam]->Q2Min());
    const double scalea(Max(scale,q2min)), scaleb(Max(scale,q2min));
    const double fresh = p_sf->GetXPDF(scalea,eta/(1.0-y),m_flspec,m_beam);
    const double old = p_sf->GetXPDF(scaleb,eta,m_flspec,m_beam);
    if (fresh < 0.0 || old < 0.0 || !PDFValueAllowedAsDenominator(old, eta))
      m_lastJ = 0.0;
    else
      m_lastJ = (1.0 - y) * fresh / old;
  }
  return m_lastJ;
}

double SF_Lorentz::JIF(const double &z,const double &y,const double &eta,
		       const double &scale)
{
  if (scale < 0. || m_disablepdfrescaling) {
    m_lastJ = 1.0 / z;
  } else {
    const double scalea(scale), scaleb(scale);
    const double fresh = p_sf->GetXPDF(scalea,eta/z,m_flavs[0],m_beam);
    const double old = p_sf->GetXPDF(scaleb,eta,m_flavs[1],m_beam);
    if (fresh < 0.0 || old < 0.0 || !PDFValueAllowedAsDenominator(old, eta))
      m_lastJ = 0.0;
    else
      m_lastJ = fresh / old;
  }
  return m_lastJ;
}

double SF_Lorentz::JII(const double &z, const double &y, const double &eta,
                       const double &scale, const double Q2)
{
  return JIIWithRecoil(z, eta, scale, 1.);
}

double SF_Lorentz::MassiveIIRecoilFactor(const double Q2) const
{
  if (!(Q2 > 0.) || p_ms->Mass2(m_flavs[0]) != 0. ||
      p_ms->Mass2(m_flavs[1]) != 0. || p_ms->Mass2(m_flspec) != 0.)
    return 1.;
  // ConstructIIDipole gives s_ab = (Q2 - m_j^2) / z for massless beams.
  return 1. - p_ms->Mass2(m_flavs[2]) / Q2;
}

double SF_Lorentz::JIIMassive(const double z, const double y,
                             const double eta, const double scale,
                             const double Q2)
{
  if (scale < 0. || m_disablepdfrescaling)
    return SF_Lorentz::JII(z, y, eta, scale, Q2);
  const double recoil = MassiveIIRecoilFactor(Q2);
  if (!(recoil > 0.)) return m_lastJ = 0.;
  // Divide out the recoil in x*f(x) to retain the dz/z measure.
  return JIIWithRecoil(z, eta, scale, recoil);
}

double SF_Lorentz::JIIWithRecoil(const double z, const double eta,
                                const double scale, const double recoil)
{
  if (scale < 0. || m_disablepdfrescaling) {
    m_lastJ = 1.0 / z;
  } else {
    const double scalea(scale), scaleb(scale);
    const double fresh = p_sf->GetXPDF(scalea, recoil * eta / z, m_flavs[0], m_beam);
    const double old = p_sf->GetXPDF(scaleb, eta, m_flavs[1], m_beam);
    if (fresh < 0.0 || old < 0.0 || !PDFValueAllowedAsDenominator(old, eta))
      m_lastJ = 0.0;
    else
      m_lastJ = fresh / old / recoil;
  }
  return m_lastJ;
}

bool SF_Lorentz::PDFValueAllowedAsDenominator(const double& val,
                                              const double& eta)
{
  const double dynamic_pdf_threshold{
    m_pdfmin.first * log(1.0 - eta) / log(1.0 - m_pdfmin.second) };
  return (std::abs(val) > dynamic_pdf_threshold);
}

int SF_Lorentz::NumSpecs()
{
  return p_sf->NumSpecs();
}
