#include "CSSHOWER++/Showers/Splitting_Function_Base.H"
#include "ATOOLS/Math/Random.H"
#include "MODEL/Main/Single_Vertex.H"
#include "ATOOLS/Phys/LDME.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Org/Exception.H"
#include "PDF/Main/PDF_Base.H"

#include <algorithm>
#include <vector>

#define ZMIN 1e-9
#define ZMAX 1.

namespace CSSHOWER {

class VV1S0PDFProposal {
  // Fixed-scale experimental envelope in the mapped PDF argument x_a.
  // Density is constant in x on log-spaced edges, with partial-bin CDFs.
  // Histogram::GeneratePoint instead samples uniformly in its bin coordinate.
  struct PDFEnvelope {
    const PDF::PDF_Base *pdf=nullptr;
    double rescale=0.;
    std::vector<double> edges, upper, cumulative;
    size_t Bin(double x) const;
    double Integral(double x) const;
    double Inverse(double area) const;
  };
  PDFEnvelope m_pdfenvelopes[2];
  const PDFEnvelope *p_envelope=nullptr;
  double m_xaz, m_pdfnorm, m_area_lo, m_area_hi;

public:
  void Reset() { p_envelope=nullptr; }
  bool Active() const { return p_envelope!=nullptr; }
  double Prepare(double zmin, double zmax, double eta, double recoil,
                 double pdfscale, double old, Splitting_Function_Base *sf,
                 const ATOOLS::Flavour &flavour, int beam);
  double Bound(double z) const;
  double Generate(double r) const;
};

class LF_VV1S0_Quarkonia_FF : public SF_Lorentz {
public:
  inline LF_VV1S0_Quarkonia_FF(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_VV1S0_Quarkonia_FI : public SF_Lorentz {

protected:
  double m_Jmax;

public:
  inline LF_VV1S0_Quarkonia_FI(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_VV1S0_Quarkonia_IF : public SF_Lorentz {

  double m_pdfscale;

  VV1S0PDFProposal m_proposal;
  bool m_pdfproposal;

protected:
  double m_Jmax;

public:
  inline LF_VV1S0_Quarkonia_IF(const SF_Key &key)
    : SF_Lorentz(key), m_pdfscale(Splitting_Function_Base::FixedPDFScale2()),
      m_pdfproposal(ATOOLS::Settings::GetMainSettings()["SHOWER"]
        ["VV1S0_IF_PDF_PROPOSAL"].SetDefault(false).Get<bool>())
  {
    if (m_pdfproposal && (m_pdfscale<=0. || m_disablepdfrescaling))
      THROW(fatal_error,"VV1S0_IF_PDF_PROPOSAL requires SHOWER: FIXED_PDF_SCALE2 and PDF rescaling");
  }

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_VV1S0_Quarkonia_II : public SF_Lorentz {

  double m_pdfscale;

  VV1S0PDFProposal m_proposal;
  bool m_pdfproposal;


protected:
  double m_Jmax;

public:
  inline LF_VV1S0_Quarkonia_II(const SF_Key &key)
    : SF_Lorentz(key), m_pdfscale(Splitting_Function_Base::FixedPDFScale2()),
      m_pdfproposal(ATOOLS::Settings::GetMainSettings()["SHOWER"]
        ["VV1S0_II_PDF_PROPOSAL"].SetDefault(false).Get<bool>())
  {
    if (m_pdfproposal && (m_pdfscale <= 0. || m_disablepdfrescaling))
      THROW(fatal_error,"VV1S0_II_PDF_PROPOSAL requires SHOWER: FIXED_PDF_SCALE2 and PDF rescaling");
  }

  double JII(const double &z, const double &y, const double &eta,
             const double &scale, const double Q2) override;
  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverIntegrated(const double, const double, const double, const double,
                        const double Q2) override;
  double OverEstimated(const double, const double);
  double Z();
};

class LF_V1S0V_Quarkonia_FF : public SF_Lorentz {
public:
  inline LF_V1S0V_Quarkonia_FF(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_V1S0V_Quarkonia_FI : public SF_Lorentz {

protected:
  double m_Jmax;
public:
  inline LF_V1S0V_Quarkonia_FI(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};


} // namespace CSSHOWER

#include "ATOOLS/Math/Random.H"
#include "MODEL/Main/Single_Vertex.H"

using namespace CSSHOWER;
using namespace ATOOLS;

namespace {

// LO g -> g + 1S0 normalization (see VV1S0_Quarkonia.md).
// Fixed factors live in OverIntegrated, as in LF_FF1S0_Quarkonia.C;
// operator()/OverEstimated() is the reduced, colour-independent veto ratio.
double VV1S0Prefactor(const Flavour &onium)
{
  // Standard NRQCD SDC ratio C8/C1 = 15/8. Here L1 = 3*<O1>,
  // while L8 = <O8>, giving 45/8 per stored LDME. CF_QCD supplies
  // alpha_s/4 (singlet) or 3*alpha_s/2 (octet), so divide by 6^2.
  const double colour = onium.StrongCharge() == 0 ? 1. : 5./32.;
  return 64.*M_PI/27 * GetLDME(onium.Kfcode())/onium.Mass(true) * colour;
}

} // namespace

double LF_VV1S0_Quarkonia_FF::operator()(
    const double z, const double y, const double eta, const double scale,
    const double Q2) { 
    const double mj  =  m_flavs[2].Mass();
    const double mk  =  m_flspec.Mass();
    const double muj2 = sqr(m_flavs[2].Mass(true))/Q2;
    const double muk2 = sqr(m_flspec.Mass(true))/Q2;
    const double sij = y * (Q2 - sqr(mk)) + (1-y)*(sqr(mj));
    const double M = mj; //2*Flavour((m_flavs[2].Kfcode() / 10) % 10).Mass(true);
    double value = 0;
    value  = sqr(sij) + sqr(sqr(M)) - 2 * (1 - z) * (sij + sqr(M))*sij + 2*sqr(sij*(1-z));
    value /= sij*sqr(sij-sqr(M));
    value *= 1. / ( (1 - muj2 - muk2) + 1./ y * ( muj2 ) );
    value *= 1. / (1 + sqr(z) * sqr(mj) / scale);
    return sqr(p_cf->Coupling(scale, 0)) * value * JFF(y, 0, muj2, muk2, 0);
}

double LF_VV1S0_Quarkonia_FF::OverIntegrated(const double zmin, const double zmax,
                                           const double scale,
                                           const double xbj) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  if (m_zmax <= m_zmin) return 0.;
  // Braaten-Yuan, PRL 71 (1993) 1673, Eq. (8), with
  // LDME = 9 |R(0)|^2/(2 pi). Includes compensation for CF_QCD's
  // colour factor, polarization averaging and the dt/(2 pi t) measure;
  // the inclusive parent-gluon rate sums both colour neighbours.
  const double prefactor = VV1S0Prefactor(m_flavs[2]);
  return prefactor * OverEstimated(0.5, 0.) * (m_zmax - m_zmin);
}

double LF_VV1S0_Quarkonia_FF::OverEstimated(const double z, const double y) {
  return sqr(p_cf->MaxCoupling(0) / m_flavs[2].Mass(true));
}

double LF_VV1S0_Quarkonia_FF::Z() {
  return m_zmin + (m_zmax - m_zmin) * ran->Get();
}

double LF_VV1S0_Quarkonia_FI::operator()(
  double z, const double y, const double eta, const double scale,
  const double Q2) {
  const double M = m_flavs[2].Mass(true);
  const double ma2 = sqr(p_ms->Mass(m_flspec.Kfcode()));
  const double yt = ((Q2+ma2)/(Q2+ma2+sqr(M))-(1-y))/(1-y);
  const double sij = sqr(M)*(1+yt)+yt*(Q2+ma2);
  if (sij < sqr(M)/(1-z)) return 0.;
  double value = sqr(sij) + sqr(sqr(M))
    - 2*(1-z)*(sij+sqr(M))*sij + 2*sqr(sij*(1-z));
  value /= sij*sqr(sij-sqr(M));
  // Convert the paper's ds measure to the shower's dt/t measure.
  value *= scale/(z*(1-z)*sij);
  return sqr(p_cf->Coupling(scale, 0))*value*JFI(y, eta, scale);
}

double LF_VV1S0_Quarkonia_FI::OverIntegrated(const double zmin, const double zmax,
                                           const double scale,
                                           const double xbj) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,ZMAX);
  m_Jmax = 5.;
  if (m_zmax <= m_zmin) return 0.;
  // Same normalization as FF, with the appropriate singlet/octet
  // CF_QCD compensation, polarization averaging and dt/(2 pi t).
  // The inclusive parent-gluon rate sums both colour neighbours.
  const double prefactor = VV1S0Prefactor(m_flavs[2]);
  return prefactor * OverEstimated(0.5, 0.) * (m_zmax - m_zmin);
}

double LF_VV1S0_Quarkonia_FI::OverEstimated(const double z, const double y) {
  const double M = m_flavs[2].Mass(true);
  return sqr(p_cf->MaxCoupling(0)) /sqr(M) * m_Jmax;
}

double LF_VV1S0_Quarkonia_FI::Z() {
  return m_zmin + (m_zmax - m_zmin) * ran->Get();
}

double LF_VV1S0_Quarkonia_IF::operator()(
  const double z, const double y, const double eta, const double scale,
  const double Q2) {
  const double M2 = sqr(m_flavs[2].Mass(true));
  const double mk2 = p_ms->Mass2(m_flspec);
  // Spacelike invariant, reconstructed without selecting an evolution scheme.
  const double V = (Q2 + M2 + mk2)*y/z - M2;
  // Physical support of the collinear crossed expression.
  if (IsBad(V) || !(V >= z*M2/(1-z))) return 0.;
  const double r = (1-z) - z*M2/V;
  // Cross s*F_T with -z, then convert dV to dt/t; dV/dt=1/(1-z)
  // for the supported IF gluon evolution schemes. JIF supplies flux/PDF once.
  const double value = scale*(1+sqr(r))/(z*(1-z)*sqr(V+M2));
  const double pdf=JIF(z,y,eta,scale);
  if (m_proposal.Active() && pdf>m_proposal.Bound(z)*(1.+1.e-10))
    THROW(fatal_error,"VV1S0 IF trial exceeds the fixed-scale PDF envelope");
  return sqr(p_cf->Coupling(scale, 0))*value*pdf;
}

double LF_VV1S0_Quarkonia_IF::OverIntegrated(
  const double zmin, const double zmax, const double scale, const double xbj) {
  m_proposal.Reset();
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  m_Jmax = m_disablepdfrescaling ? 1. : 5.;
  // Same colour, polarization and dt/(2*pi*t) convention as FF/FI 1S0;
  const double prefactor = VV1S0Prefactor(m_flavs[2]);
  if (m_pdfproposal) {
    if (m_zmin>=m_zmax) return 0.;
    const double old=p_sf->GetXPDF(m_pdfscale,xbj,m_flavs[1],m_beam);
    if (!(old>0. && PDFValueAllowedAsDenominator(old,xbj))) return 0.;
    const double integral=m_proposal.Prepare(m_zmin,m_zmax,xbj,1.,
      m_pdfscale,old,p_sf,m_flavs[0],m_beam);
    return prefactor*4.*sqr(p_cf->MaxCoupling(0)/m_flavs[2].Mass(true))*integral;
  }
  return prefactor * 0.25 * OverEstimated(0.5, 0.) * (m_zmax-m_zmin)/(m_zmin*m_zmax);
}

double LF_VV1S0_Quarkonia_IF::OverEstimated(const double z, const double y) {
  // Including PDF-free JIF=1/z, one envelope covers all supported gluon
  //  schemes: t <= (1-z)*(V+M^2)+M^2 and V >= z*M^2/(1-z).
  const double jac=m_proposal.Active() ? m_proposal.Bound(z) : m_Jmax;
  return 4.*sqr(p_cf->MaxCoupling(0)/m_flavs[2].Mass(true))*jac/sqr(z);
}

double LF_VV1S0_Quarkonia_IF::Z() {
  const double r = ran->Get();
  if (m_proposal.Active()) return m_proposal.Generate(r);
  return 1./((1-r)/m_zmin+r/m_zmax);
}



size_t VV1S0PDFProposal::PDFEnvelope::Bin(double x) const
{
  const auto it=std::upper_bound(edges.begin()+1,edges.end(),x);
  return std::min(size_t(it-edges.begin()-1),upper.size()-1);
}

double VV1S0PDFProposal::PDFEnvelope::Integral(double x) const
{
  const size_t i=Bin(x);
  return cumulative[i]+upper[i]*(x-edges[i]);
}

double VV1S0PDFProposal::PDFEnvelope::Inverse(double area) const
{
  const auto it=std::upper_bound(cumulative.begin()+1,cumulative.end(),area);
  const size_t i=std::min(size_t(it-cumulative.begin()-1),upper.size()-1);
  return edges[i]+(area-cumulative[i])/upper[i];
}

double VV1S0PDFProposal::Prepare(double zmin, double zmax, double eta,
                                double recoil, double pdfscale, double old,
                                Splitting_Function_Base *sf,
                                const Flavour &flavour, int beam)
{
  auto *pdf=sf->PDF()[beam];
  if (!pdf) THROW(fatal_error,"VV1S0 PDF proposal needs a beam PDF");
  PDFEnvelope &env=m_pdfenvelopes[beam];
  const double xmin=pdf->XMin(), xmax=pdf->XMax()*pdf->RescaleFactor();
  if (!(xmin > 0. && xmax > xmin))
    THROW(fatal_error,"Invalid VV1S0 II PDF envelope range");
  if (env.pdf!=pdf || env.rescale!=pdf->RescaleFactor()) {
    constexpr size_t bins=256, probes=16;
    env.edges.resize(bins+1);
    env.upper.resize(bins);
    env.cumulative.assign(bins+1,0.);
    const double step=log(xmax/xmin)/bins;
    for (size_t i=0;i<bins;++i) {
      const double lo=env.edges[i]=i ? xmin*exp(step*i) : xmin;
      const double hi=i+1==bins ? xmax : xmin*exp(step*(i+1));
      double maxpdf=0.;
      for (size_t j=0;j<=probes;++j)
        maxpdf=std::max(maxpdf,sf->GetXPDF(pdfscale,
          lo+(hi-lo)*j/probes,flavour,beam));
      // A positive floor preserves support between samples. Evaluation
      // below checks the envelope at every physical veto trial.
      env.upper[i]=std::max(1.e-12,1.25*maxpdf);
      env.cumulative[i+1]=env.cumulative[i]+(hi-lo)*env.upper[i];
    }
    env.edges.back()=xmax;
    env.pdf=pdf;
    env.rescale=pdf->RescaleFactor();
  }
  m_xaz=recoil*eta;
  const double lo=std::max(xmin,m_xaz/zmax);
  const double hi=std::min(xmax,m_xaz/zmin);
  if (!(hi>lo)) return 0.;
  m_pdfnorm=1./(recoil*old);
  m_area_lo=env.Integral(lo);
  m_area_hi=env.Integral(hi);
  p_envelope=&env;
  // The absolute Jacobian of the change from z to x_a is x_a/z.
  // In particular, dz/z^2 = |dx_a|/(c*eta).
  return m_pdfnorm*(m_area_hi-m_area_lo)/m_xaz;
}

double VV1S0PDFProposal::Bound(double z) const
{
  return p_envelope->upper[p_envelope->Bin(m_xaz/z)]*m_pdfnorm;
}

double VV1S0PDFProposal::Generate(double r) const
{
  return m_xaz/p_envelope->Inverse(m_area_lo+r*(m_area_hi-m_area_lo));
}

double LF_VV1S0_Quarkonia_II::JII(const double &z, const double &y,
                                const double &eta, const double &scale,
                                const double Q2)
{
  return JIIMassive(z,y,eta,scale,Q2);
}

double LF_VV1S0_Quarkonia_II::operator()(
  const double z, const double y, const double eta, const double scale, const double Q2) {
  if (!(z > 0. && z < 1. && y > 0. && y < 1-z && scale > 0.)) return 0.;
  const double M2 = sqr(m_flavs[2].Mass(true));
  const double mb2 = p_ms->Mass2(m_flspec);
  if (!(Q2 > M2+mb2)) return 0.;
  // ConstructIIDipole: V=-(pa-pH)^2=y*(sab-mb^2)-M^2.
  // Reconstruct the invariant without selecting an evolution scheme.
  const double V = (Q2-M2-mb2)*y/z-M2;
  if (IsBad(V) || !(V >= z*M2/(1-z))) return 0.;
  // For massless incoming legs, ConstructIIDipole uses zt=z+y.
  // Exclude impossible recoil before the enhanced accept/reject step.
  if (mb2 == 0. && p_ms->Mass2(m_flavs[0]) == 0. &&
      p_ms->Mass2(m_flavs[1]) == 0. && (V+M2)*(1-z-y) < M2) return 0.;
  const double r = (1-z)-z*M2/V;
  // Same collinear -z crossing as IF, with dV converted to dt/t.
  const double value = scale*(1+sqr(r))/(z*(1-z)*sqr(V+M2));
  const double pdf=JII(z,y,eta,scale,Q2);
  if (m_proposal.Active() && pdf>m_proposal.Bound(z)*(1.+1.e-10))
    THROW(fatal_error,"VV1S0 II trial exceeds the fixed-scale PDF envelope");
  return sqr(p_cf->Coupling(scale, 0))*value*pdf;
}

double LF_VV1S0_Quarkonia_II::OverIntegrated(
  const double zmin, const double zmax,  const double scale, const double xbj) {
  return OverIntegrated(zmin,zmax,scale,xbj,0.);
}

double LF_VV1S0_Quarkonia_II::OverIntegrated(
    const double zmin, const double zmax, const double scale, const double xbj,
    const double Q2) {
  m_proposal.Reset();
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  if (m_zmin >= m_zmax) return 0.;
  const double recoil = MassiveIIRecoilFactor(Q2);
  if (!(recoil > 0.)) return 0.;
  // The PDF envelope bounds the x*f ratio. Include its 1/c conversion
  // in both the pointwise bound and the integral used to draw the scale.
  m_Jmax = m_disablepdfrescaling ? 1. : 5./recoil;
  // Same per-colour-connection normalization as IF; do not count the
  // second incoming leg here. L, spin and evolution constants enter once.
  const double prefactor = VV1S0Prefactor(m_flavs[2]);
  if (Q2>0. && recoil<1.) {
    // At the exact massive II endpoint the final hard system and octet
    // are both at rest in their common centre-of-mass frame.
    m_zmax=std::min(m_zmax,recoil*Q2/sqr(sqrt(Q2)+m_flavs[2].Mass(true)));
    if (m_zmin>=m_zmax) return 0.;
  }
  if (m_pdfproposal && Q2>0. && recoil<1.) {
    const double old=p_sf->GetXPDF(m_pdfscale,xbj,m_flavs[1],m_beam);
    if (!(old>0. && PDFValueAllowedAsDenominator(old,xbj))) return 0.;
    const double integral=m_proposal.Prepare(m_zmin,m_zmax,xbj,recoil,
      m_pdfscale,old,p_sf,m_flavs[0],m_beam);
    return prefactor*4.*sqr(p_cf->MaxCoupling(0)/m_flavs[2].Mass(true))*integral;
  }
  return prefactor * 0.25 * OverEstimated(0.5, 0.)
    * (m_zmax-m_zmin)/(m_zmin*m_zmax);
}

double LF_VV1S0_Quarkonia_II::OverEstimated(const double z, const double y) {
  if (!(z > 0. && z < 1.)) return 0.;
  // All current gluon schemes obey t <= (1-z)*(V+M^2)+M^2.
  // Together with V >= z*M^2/(1-z), this bounds PDF-free JII=1/z.
  const double jac=m_proposal.Active() ? m_proposal.Bound(z) : m_Jmax;
  return 4.*sqr(p_cf->MaxCoupling(0)/m_flavs[2].Mass(true))*jac/sqr(z);
}

double LF_VV1S0_Quarkonia_II::Z() {
  const double r = ran->Get();
  if (m_proposal.Active()) return m_proposal.Generate(r);
  return 1./((1-r)/m_zmin+r/m_zmax);
}

double LF_V1S0V_Quarkonia_FF::operator()(const double z, const double y, const double eta, const double scale, const double Q2) { 
    const double mi  =  m_flavs[1].Mass();
    const double mk  =  m_flspec.Mass();
    const double mui2 = mi/Q2;
    const double muk2 = sqr(m_flspec.Mass(true))/Q2;
    const double sij = y * (Q2 - sqr(mk)) + (1-y)*(sqr(mi));
    const double M = 2*Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
    double value = 0;
    value  = sqr(sij) + sqr(sqr(M)) - 2 * (z) * (sij + sqr(M))*sij + 2*sqr(sij*(z));
    value /= sij*sqr(sij-sqr(M));
    value *= 1. / ( (1 - mui2 - muk2) + 1./ y * ( mui2 ) );
    value *= 1. / (1 + sqr(1-z) * sqr(mi) / scale);
    return sqr(p_cf->Coupling(scale, 0)) * value * JFF(y, 0, mui2, muk2, 0);
}

double LF_V1S0V_Quarkonia_FF::OverIntegrated(const double zmin, const double zmax, const double scale, const double xbj) {
  m_zmin = std::max(zmin,0.);
  m_zmax = std::min(zmax,1.-ZMIN);
  const double m = Flavour((m_flavs[2].Kfcode() / 10) % 10).Mass(true);
  const double prefactor = 4./27*GetLDME(m_flavs[1].Kfcode())/m;
  return prefactor * sqr(p_cf->MaxCoupling(0)) / sqr(2*m) * (m_zmax - m_zmin);
}

double LF_V1S0V_Quarkonia_FF::OverEstimated(const double z, const double y) {
  const double m = Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  return sqr(p_cf->MaxCoupling(0)) /sqr(2*m);
}

double LF_V1S0V_Quarkonia_FF::Z() {
  return m_zmin + (m_zmax - m_zmin) * ran->Get();
}

double LF_V1S0V_Quarkonia_FI::operator()(const double z, const double y, const double eta, const double scale, const double Q2) {
  const double mi  =  m_flavs[1].Mass();
  const double mk  =  m_flspec.Mass();
  const double mui2 = mi/Q2;
  const double muk2 = sqr(m_flspec.Mass(true))/Q2;
  const double sij = (Q2 + sqr(mi)) * y / (1 - y) + sqr(mi);
  const double M = 2*Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  double value = 0;
  value  = sqr(sij) + sqr(sqr(M)) - 2 * (z) * (sij + sqr(M))*sij + 2*sqr(sij*(z));
  value /= sij*sqr(sij-sqr(M));
  value *= 1. / ( (1 - mui2 - muk2) + 1./ y * ( mui2 ) );
  value *= 1. / (1 + sqr(1-z) * sqr(mi) / scale);
  return sqr(p_cf->Coupling(scale, 0)) * value * JFI(y, eta, scale);
}

double LF_V1S0V_Quarkonia_FI::OverIntegrated(const double zmin, const double zmax, const double scale, const double xbj) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  m_Jmax = 5.;//?
  const double m = Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  const double prefactor = 4./27*GetLDME(m_flavs[1].Kfcode())/m;
  return prefactor * sqr(p_cf->MaxCoupling(0)) / sqr(2*m) * (zmax - zmin) * m_Jmax;
}

double LF_V1S0V_Quarkonia_FI::OverEstimated(const double z, const double y) {
  const double m = Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  return sqr(p_cf->MaxCoupling(0)) /sqr(2*m) * m_Jmax;
}

double LF_V1S0V_Quarkonia_FI::Z() {
  return m_zmin + (m_zmax - m_zmin) * ran->Get();
}

DECLARE_GETTER(LF_VV1S0_Quarkonia_FF, "VV1S0_Quarkonia", SF_Lorentz, SF_Key);

SF_Lorentz *ATOOLS::Getter<SF_Lorentz, SF_Key, LF_VV1S0_Quarkonia_FF>::operator()(
    const Parameter_Type &args) const {
  if (args.m_col < 0)
    return NULL;
  if ((args.m_mode == 0 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 2 && args.p_v->in[2].IntSpin() == 0) ||
      (args.m_mode == 1 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 0 && args.p_v->in[2].IntSpin() == 2)) {
    switch (args.m_type) {
    case cstp::FF: return new LF_VV1S0_Quarkonia_FF(args);
    case cstp::FI: return new LF_VV1S0_Quarkonia_FI(args);
    case cstp::IF: return new LF_VV1S0_Quarkonia_IF(args);
    case cstp::II: return new LF_VV1S0_Quarkonia_II(args);
    case cstp::none:
      break;
    }
  }
if ((args.m_mode == 0 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 0 && args.p_v->in[2].IntSpin() == 2) ||
      (args.m_mode == 1 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 2 && args.p_v->in[2].IntSpin() == 0)) {
    switch (args.m_type) {
    case cstp::FF: return new LF_V1S0V_Quarkonia_FF(args);
    case cstp::FI: return new LF_V1S0V_Quarkonia_FI(args);
    case cstp::IF: NULL;
    case cstp::II: NULL;
    case cstp::none:
      break;
    }
  }
  return NULL;
}

void ATOOLS::Getter<SF_Lorentz, SF_Key, LF_VV1S0_Quarkonia_FF>::PrintInfo(
    std::ostream &str, const size_t width) const {
  str << "VV1S0 lorentz functions";
}
