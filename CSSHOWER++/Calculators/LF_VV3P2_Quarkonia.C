#include "CSSHOWER++/Showers/Splitting_Function_Base.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Phys/LDME.H"
#include "MODEL/Main/Single_Vertex.H"

#define ZMIN 1e-6

namespace CSSHOWER {

class LF_VV3P2_Quarkonia_FF : public SF_Lorentz {
public:
  inline LF_VV3P2_Quarkonia_FF(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_VV3P2_Quarkonia_FI : public SF_Lorentz {

protected:
  double m_Jmax;
public:
  inline LF_VV3P2_Quarkonia_FI(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_VV3P2_Quarkonia_IF : public SF_Lorentz {

protected:
  double m_Jmax;
public:
  inline LF_VV3P2_Quarkonia_IF(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_VV3P2_Quarkonia_II : public SF_Lorentz {

protected:
  double m_Jmax;

public:
  inline LF_VV3P2_Quarkonia_II(const SF_Key &key) : SF_Lorentz(key) {}

  double JII(const double &z, const double &y, const double &eta,
             const double &scale, const double Q2) override {
    return JIIMassive(z,y,eta,scale,Q2);
  }
  double OverIntegrated(const double, const double, const double, const double,
                        const double Q2) override;
  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_V3P2V_Quarkonia_FF : public SF_Lorentz {
public:
  inline LF_V3P2V_Quarkonia_FF(const SF_Key &key) : SF_Lorentz(key) {}

  double operator()(const double, const double, const double, const double,
                    const double);
  double OverIntegrated(const double, const double, const double, const double);
  double OverEstimated(const double, const double);
  double Z();
};

class LF_V3P2V_Quarkonia_FI : public SF_Lorentz {

protected:
  double m_Jmax;
public:
  inline LF_V3P2V_Quarkonia_FI(const SF_Key &key) : SF_Lorentz(key) {}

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

double LF_VV3P2_Quarkonia_FF::operator()(
    const double z, const double y, const double eta, const double scale,
    const double Q2) { 
    const double mj  = m_flavs[2].Mass(true);
    const double mk  = m_flspec.Mass(true);
    const double sij = scale/z/(1-z) + sqr(mj)/(1-z);
    const double M = mj;
    const double muj2 = sqr(mj)/Q2, muk2 = sqr(mk)/Q2;
    double value = 0.0;
    value = 2 * ( sqr(sij - sqr(M)) * (sqr(sij) + 6 * sqr(sqr(M))) - 2*z*((1-z)*sij - sqr(M))*sij*(sqr(sij) -6*sij*sqr(M) + 6*sqr(sqr(M))) );
    value /= sqr(sqr(( sij - sqr(M))));
    value *= sqr(M/2)/sij;
    value *= 1. / ( (1 - muj2 - muk2) + 1./ y * ( muj2 ) );
    value *= 1. / (1 + sqr(z) * sqr(mj) / scale);
    const double prefactor = 32./243*GetLDME(m_flavs[2].Kfcode())/pow(M/2,5);
    return prefactor * sqr(p_cf->Coupling(scale, 0)) * value * JFF(y, 0, muj2, muk2, 0);
}

double LF_VV3P2_Quarkonia_FF::OverIntegrated(const double zmin, const double zmax,
                                           const double scale,
                                           const double xbj) {
  m_zmin = std::max(zmin, ZMIN); //safety cut to catch singularity at z=0
  m_zmax = std::min(zmax, 1.);
  if (m_zmax <= m_zmin) return 0.;
  // PRD 50 (1994) 3176, Eqs. (1),(4),(8); L includes 2J+1=5.
  // Correct the trial rate only; preserve the kernel/envelope ratio.
  return 9.*M_PI/5 * OverEstimated(0.5, 0.) * 0.5 * log(m_zmax / m_zmin);
}

double LF_VV3P2_Quarkonia_FF::OverEstimated(const double z, const double y) {
  if (z <= 0. || z >= 1.) return 0.;
  const double M = m_flavs[2].Mass(true);
  const double prefactor = 32./243*GetLDME(m_flavs[2].Kfcode())/pow(M/2,5);
  // Equal-mass FF kernel is bounded by (21/4)/z before its prefactor.
  return prefactor * sqr(p_cf->MaxCoupling(0)) * (21./4.) / z;
}

double LF_VV3P2_Quarkonia_FF::Z() {
  return m_zmin * pow(m_zmax / m_zmin, ran->Get());
}

double LF_VV3P2_Quarkonia_FI::operator()(
  const double z, const double y, const double eta, const double scale,
  const double Q2) {
  if (z <= 0. || z >= 1. || y >= 1. || scale <= 0.) return 0.;
  const double M = m_flavs[2].Mass(true);
  const double ma2 = sqr(p_ms->Mass(m_flspec.Kfcode()));
  const double yt = ((Q2+ma2)/(Q2+ma2+sqr(M))-(1-y))/(1-y);
  const double sij = sqr(M)*(1+yt)+yt*(Q2+ma2);
  if (sij < sqr(M)/(1-z)) return 0.;
  double value = 0.0;
  value = 2 * ( sqr(sij - sqr(M)) * (sqr(sij) + 6 * sqr(sqr(M))) - 2*z*((1-z)*sij - sqr(M))*sij*(sqr(sij) -6*sij*sqr(M) + 6*sqr(sqr(M))) );
  value /= sqr(sqr(( sij - sqr(M))));
  value *= sqr(M/2)/sij;
  // Convert the paper's ds measure to the shower's dt/t measure.
  value *= scale/(z*(1-z)*sij);
  return sqr(p_cf->Coupling(scale, 0))*value*JFI(y, eta, scale);
}

double LF_VV3P2_Quarkonia_FI::OverIntegrated(const double zmin, const double zmax,
                                           const double scale,
                                           const double xbj) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  m_Jmax = m_disablepdfrescaling ? 1. : 5.;
  if (m_zmax <= m_zmin) return 0.;
  const double M = m_flavs[2].Mass(true);
  // PRD 50 (1994) 3176: L=(2J+1)*H1*(M/2)^4.
  // Include alpha_s/4, dt/(2*pi*t), polarization /2 and both neighbours.
  const double prefactor = 32.*M_PI/(27.*5.)
    *GetLDME(m_flavs[2].Kfcode())/pow(M/2,5);
  return prefactor * 0.5 * OverEstimated(0.5, 0.) * log(m_zmax/m_zmin);
}

double LF_VV3P2_Quarkonia_FI::OverEstimated(const double z, const double y) {
  if (z <= 0. || z >= 1.) return 0.;
  // For M=mj and scheme 0, the PDF-free kernel is bounded by 1/z.
  return sqr(p_cf->MaxCoupling(0))*m_Jmax/z;
}

double LF_VV3P2_Quarkonia_FI::Z() {
  return m_zmin * pow(m_zmax/m_zmin, ran->Get());
}

double LF_VV3P2_Quarkonia_IF::operator()(
  const double z, const double y, const double eta,
  const double scale, const double Q2) {
  const double M = m_flavs[2].Mass(true), M2 = sqr(M);
  const double V = (Q2+M2+p_ms->Mass2(m_flspec))*y/z-M2;
  if (IsBad(V) || !(V >= z*M2/(1-z))) return 0.;
  const double u = M2/(V+M2), v = V/(V+M2);
  // Cross the time-like density at s=-V, x=1-1/z. This positive form
  // retains the physical quarkonium mass and avoids polynomial cancellation.
  const double density = 2*sqr(M/2/V)
    * (sqr(v)+6*sqr(u)
       +2*(1-z)*(v+z*u)*v*(sqr(v)+6*v*u+6*sqr(u))/sqr(z));
  // -z crossing of s*F_T, followed by dV -> dt/t. JIF supplies flux/PDF once.
  const double value = scale*z/(1-z)*density;
  return sqr(p_cf->Coupling(scale, 0))*value*JIF(z, y, eta, scale);
}

double LF_VV3P2_Quarkonia_IF::OverIntegrated(
  const double zmin, const double zmax,
  const double scale, const double xbj) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  m_Jmax = m_disablepdfrescaling ? 1. : 5.;
  const double M = m_flavs[2].Mass(true);
  // Same paper normalization as FI: L includes the 2J+1 spin multiplicity.
  // Include alpha_s/4, dt/(2*pi*t), polarization /2 and both neighbours.
  const double prefactor = 32.*M_PI/(27.*5.)
    *GetLDME(m_flavs[2].Kfcode())/pow(M/2,5);
  return prefactor * 0.25 * OverEstimated(0.5, 0.)
    * (m_zmax-m_zmin)/(m_zmin*m_zmax);
}

double LF_VV3P2_Quarkonia_IF::OverEstimated(const double z, const double y) {
  if (!(z > 0. && z < 1.)) return 0.;
  // PDF-free bound uses V >= z*M^2/(1-z) and
  // t <= (1-z)*(V+M^2)+M^2 for all supported IF gluon schemes.
  return 31.*sqr(p_cf->MaxCoupling(0))*m_Jmax/sqr(z);
}

double LF_VV3P2_Quarkonia_IF::Z() {
  const double r = ran->Get();
  return 1./((1-r)/m_zmin+r/m_zmax);
}

double LF_VV3P2_Quarkonia_II::operator()(
  const double z, const double y, const double eta,
  const double scale, const double Q2) {
  const double M = m_flavs[2].Mass(true), M2 = sqr(M);
  const double mb2 = p_ms->Mass2(m_flspec);
  if (!(Q2 > M2+mb2)) return 0.;
  // ConstructIIDipole invariant; independent of the evolution scheme.
  const double V = (Q2-M2-mb2)*y/z-M2;
  if (IsBad(V) || !(V >= z*M2/(1-z))) return 0.;
  // Exclude impossible massless-incoming recoil before weighted acceptance.
  if (mb2 == 0. && p_ms->Mass2(m_flavs[0]) == 0. &&
      p_ms->Mass2(m_flavs[1]) == 0. && (V+M2)*(1-z-y) < M2) return 0.;
  const double u = M2/(V+M2), v = V/(V+M2);
  // Cross the time-like density at s=-V, x=1-1/z. This positive form
  // retains the physical quarkonium mass and avoids polynomial cancellation.
  const double density = 2*sqr(M/2/V)
    * (sqr(v)+6*sqr(u)
       +2*(1-z)*(v+z*u)*v*(sqr(v)+6*v*u+6*sqr(u))/sqr(z));
  // -z crossing of s*F_T, followed by dV -> dt/t. JII supplies flux/PDF once.
  const double value = scale*z/(1-z)*density;
  return sqr(p_cf->Coupling(scale, 0))*value*JII(z, y, eta, scale,Q2);
}

double LF_VV3P2_Quarkonia_II::OverIntegrated(
  const double zmin, const double zmax, const double scale, const double xbj) {
  return OverIntegrated(zmin,zmax,scale,xbj,0.);
}

double LF_VV3P2_Quarkonia_II::OverIntegrated(
  const double zmin, const double zmax,
  const double scale, const double xbj,
  const double Q2) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  if (m_zmin >= m_zmax) return 0.;
  const double recoil = MassiveIIRecoilFactor(Q2);
  if (!(recoil > 0.)) return 0.;
  m_Jmax = m_disablepdfrescaling ? 1. : 5./recoil;
  const double M = m_flavs[2].Mass(true);
  // Same paper normalization as FI: L includes the 2J+1 spin multiplicity.
  // Include alpha_s/4, dt/(2*pi*t), polarization /2 and both neighbours.
  // This is per colour connection; the other incoming leg is counted by
  // shower competition, not by another factor in this coefficient.
  const double prefactor = 32.*M_PI/(27.*5.)
    *GetLDME(m_flavs[2].Kfcode())/pow(M/2,5);
  return prefactor * 0.25 * OverEstimated(0.5, 0.)
    * (m_zmax-m_zmin)/(m_zmin*m_zmax);
}

double LF_VV3P2_Quarkonia_II::OverEstimated(const double z, const double y) {
  if (!(z > 0. && z < 1.)) return 0.;
  // PDF-free bound uses V >= z*M^2/(1-z) and
  // t <= (1-z)*(V+M^2)+M^2 for all supported II gluon schemes.
  return 31.*sqr(p_cf->MaxCoupling(0))*m_Jmax/sqr(z);
}

double LF_VV3P2_Quarkonia_II::Z() {
  const double r = ran->Get();
  return 1./((1-r)/m_zmin+r/m_zmax);
}

double LF_V3P2V_Quarkonia_FF::operator()(const double z, const double y, const double eta, const double scale, const double Q2) { 
    const double mi  =  m_flavs[1].Mass();
    const double mk  =  m_flspec.Mass();
    const double mui2 = mi/Q2;
    const double muk2 = sqr(m_flspec.Mass(true))/Q2;
    const double sij = y * (Q2 - sqr(mk)) + (1-y)*(sqr(mi));
    const double M = 2*Flavour((m_flavs[2].Kfcode() / 10) % 10).Mass(true);
    double value = 0;
    value = 2 * ( sqr(sij - sqr(M)) * (sqr(sij) + 6 * sqr(sqr(M))) - 2*(1-z)*((z)*sij - sqr(M))*sij*(sqr(sij) -6*sij*sqr(M) + 6*sqr(sqr(M))) );
    value /= sqr(sqr(( sij - sqr(M))));
    value *= sqr(M/2)/sij;
    value *= 1. / ( (1 - mui2 - muk2) + 1./ y * ( mui2 ) );
    value *= 1. / (1 + sqr(1-z) * sqr(mi) / scale);
    return sqr(p_cf->Coupling(scale, 0)) * value * JFF(y, 0, mui2, muk2, 0);
}

double LF_V3P2V_Quarkonia_FF::OverIntegrated(const double zmin, const double zmax, const double scale, const double xbj) {
  m_zmin = std::max(zmin,0.);
  m_zmax = std::min(zmax,1.1-ZMIN);
  const double m = Flavour((m_flavs[2].Kfcode() / 10) % 10).Mass(true);
  const double prefactor = 4./27*GetLDME(m_flavs[2].Kfcode())/m;
  return prefactor * sqr(p_cf->MaxCoupling(0)) / sqr(2*m) * 1.5 * (m_zmax - m_zmin);
}

double LF_V3P2V_Quarkonia_FF::OverEstimated(const double z, const double y) {
  const double m = Flavour((m_flavs[2].Kfcode() / 10) % 10).Mass(true);
  return sqr(p_cf->MaxCoupling(0)) /sqr(2*m) * 1.5;
}

double LF_V3P2V_Quarkonia_FF::Z() {
  return m_zmin + (m_zmax - m_zmin) * ran->Get();
}

double LF_V3P2V_Quarkonia_FI::operator()(const double z, const double y, const double eta, const double scale, const double Q2) {
  const double mi  =  m_flavs[1].Mass();
  const double mk  =  m_flspec.Mass();
  const double mui2 = mi/Q2;
  const double muk2 = sqr(m_flspec.Mass(true))/Q2;
  const double sij = (Q2 + sqr(mi)) * y / (1 - y) + sqr(mi);
  const double M = 2*Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  double value = 0;
  value = 2 * ( sqr(sij - sqr(M)) * (sqr(sij) + 6 * sqr(sqr(M))) - 2*(1-z)*((z)*sij - sqr(M))*sij*(sqr(sij) -6*sij*sqr(M) + 6*sqr(sqr(M))) );
  value /= sqr(sqr(( sij - sqr(M))));
  value *= sqr(M/2)/sij;
  value *= 1. / ( (1 - mui2 - muk2) + 1./ y * ( mui2 ) );
  value *= 1. / (1 + sqr(1-z) * sqr(mi) / scale);
  return sqr(p_cf->Coupling(scale, 0)) * value * JFI(y, eta, scale);
}

double LF_V3P2V_Quarkonia_FI::OverIntegrated(const double zmin, const double zmax, const double scale, const double xbj) {
  m_zmin = std::max(zmin,ZMIN);
  m_zmax = std::min(zmax,1.);
  m_Jmax = 5.;//?
  const double m = Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  const double prefactor = 4./27*GetLDME(m_flavs[2].Kfcode())/m;
  return prefactor * sqr(p_cf->MaxCoupling(0)) / sqr(2*m) * (zmax - zmin) * m_Jmax;
}

double LF_V3P2V_Quarkonia_FI::OverEstimated(const double z, const double y) {
  const double m = Flavour((m_flavs[1].Kfcode() / 10) % 10).Mass(true);
  return sqr(p_cf->MaxCoupling(0)) /sqr(2*m) * m_Jmax;
}

double LF_V3P2V_Quarkonia_FI::Z() {
  return m_zmin + (m_zmax - m_zmin) * ran->Get();
}

DECLARE_GETTER(LF_VV3P2_Quarkonia_FF, "VV3P2_Quarkonia", SF_Lorentz, SF_Key);

SF_Lorentz *ATOOLS::Getter<SF_Lorentz, SF_Key, LF_VV3P2_Quarkonia_FF>::operator()(
    const Parameter_Type &args) const {
  if (args.m_col < 0)
    return NULL;
  if ((args.m_mode == 0 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 2 && args.p_v->in[2].IntSpin() == 4) ||
      (args.m_mode == 1 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 4 && args.p_v->in[2].IntSpin() == 2)) {
    switch (args.m_type) {
    case cstp::FF:  return new LF_VV3P2_Quarkonia_FF(args);
    case cstp::FI:  return new LF_VV3P2_Quarkonia_FI(args);
    case cstp::IF:  return new LF_VV3P2_Quarkonia_IF(args);
    case cstp::II:  return new LF_VV3P2_Quarkonia_II(args);
    case cstp::none:
      break;
    }
  }
  if ((args.m_mode == 0 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 4 && args.p_v->in[2].IntSpin() == 2) ||
      (args.m_mode == 1 && args.p_v->in[0].IntSpin() == 2 &&
       args.p_v->in[1].IntSpin() == 2 && args.p_v->in[2].IntSpin() == 4)) {
    switch (args.m_type) {
    case cstp::FF:  return new LF_V3P2V_Quarkonia_FF(args);
    case cstp::FI:  return new LF_V3P2V_Quarkonia_FI(args);
    case cstp::IF:  return NULL;
    case cstp::II:  return NULL;
    case cstp::none:
      break;
    }
  }
  return NULL;
}

void ATOOLS::Getter<SF_Lorentz, SF_Key, LF_VV3P2_Quarkonia_FF>::PrintInfo(
    std::ostream &str, const size_t width) const {
  str << "VV3P2 lorentz functions";
}
