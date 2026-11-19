#include "AHADIC++/Tools/Fragmentation_Norm.H"
#include "AHADIC++/Tools/Z_Pair_Selector.H"
#include "ATOOLS/Math/Gauss_Integrator.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include <algorithm>
#include <cmath>
#include <limits>

using namespace AHADIC;
using namespace ATOOLS;

namespace {
  // 8 Gauss-Legendre nodes on [-1,1] per panel
  struct Gauss_Legendre {
    double x[8], w[8];
    Gauss_Legendre() { Gauss_Integrator::GauLeg(x,w,8); }
  };
  const Gauss_Legendre s_gl;
  const int s_gln = 8;
  // base grid: one panel per factor e^1.25 in z (below the centre) or in
  // 1-z (above it), 4 to 12 panels on each side
  const double s_lograding     = 1.25;
  const int    s_minhalfpanels = 4;
  const int    s_maxhalfpanels = 12;
}

Fragmentation_Norm::Fragmentation_Norm() :
  m_nnodes(0), m_maxdphi(6.), m_grading(1.4), m_refrange(20.),
  m_maxpanels(96)
{}

void Fragmentation_Norm::SetGrid(const double maxdphi, const double grading,
                                 const double refrange, const int maxpanels) {
  m_maxdphi   = maxdphi;
  m_grading   = grading;
  m_refrange  = refrange;
  m_maxpanels = maxpanels;
}

void Fragmentation_Norm::SetRange(const double zmin, const double zmax,
                                  const double alpha, const double beta,
                                  const double cmin, const double cmax) {
  m_edge.clear();

  // base grid, geometric in z up to the centre and in 1-z beyond it
  const double zc   = 0.5*(zmin+zmax);
  const double span = Max(std::log(zc/zmin), std::log((1.-zc)/(1.-zmax)));
  const int nhalf   = Max(s_minhalfpanels,
                          Min(s_maxhalfpanels, int(span/s_lograding)+1));
  m_edge.push_back(zmin);
  for (int k=1; k<nhalf; ++k)
    m_edge.push_back(zmin*std::pow(zc/zmin, double(k)/nhalf));
  m_edge.push_back(zc);
  for (int k=1; k<nhalf; ++k)
    m_edge.push_back(1.-(1.-zmax)*
                     std::pow((1.-zc)/(1.-zmax), double(nhalf-k)/nhalf));
  m_edge.push_back(zmax);

  // refine where exp(-cmax/z) changes too much across a panel
  bool refine = false;
  for (size_t ip=0; ip+1<m_edge.size(); ++ip) {
    if (cmax*(1./m_edge[ip] - 1./m_edge[ip+1]) > m_maxdphi) {
      refine = true;
      break;
    }
  }

  // steps in u = 1/z away from the peak, growing until the least peaked
  // variation has died away (cmin = 0: until the interval or budget ends)
  if (refine) {
    const double zpeak = Z_Pair_Selector::Peak(alpha, beta, cmax, zmin, zmax);
    const double upeak = 1./zpeak, ulo = 1./zmax, uhi = 1./zmin;
    const double reach = cmin > 0. ? m_refrange/cmin :
                         std::numeric_limits<double>::max();
    int budget = m_maxpanels - int(m_edge.size()) + 1;
    for (const double dir : {1., -1.}) {
      double du = m_maxdphi/cmax;
      while (budget > 0 && du <= reach) {
        const double u = upeak + dir*du;
        if (u <= ulo || u >= uhi) break;
        m_edge.push_back(1./u);
        --budget;
        du *= m_grading;
      }
    }
    std::sort(m_edge.begin(), m_edge.end());
  }

  // drop degenerate panels
  std::vector<double>::iterator last = m_edge.begin();
  for (std::vector<double>::iterator it=m_edge.begin()+1;
       it!=m_edge.end(); ++it) {
    if (*it - *last > 1.e-14*Max(std::abs(*last), std::abs(*it))) {
      ++last;
      *last = *it;
    }
  }
  m_edge.erase(last+1, m_edge.end());

  BuildNodes();
}

void Fragmentation_Norm::BuildNodes() {
  const size_t npanels = m_edge.size()-1;
  const size_t n = npanels*s_gln;
  if (m_w.size() < n) {
    m_w.resize(n); m_logz.resize(n); m_log1mz.resize(n); m_invz.resize(n);
    m_e.resize(n);
  }
  size_t i = 0;
  for (size_t ip=0; ip<npanels; ++ip) {
    const double a = m_edge[ip], b = m_edge[ip+1];
    const double mid = 0.5*(a+b), half = 0.5*(b-a);
    for (int k=0; k<s_gln; ++k, ++i) {
      const double z = mid + half*s_gl.x[k];
      m_w[i]      = half*s_gl.w[k];
      m_logz[i]   = std::log(z);
      m_log1mz[i] = std::log1p(-z);
      m_invz[i]   = 1./z;
    }
  }
  m_nnodes = i;
}

double Fragmentation_Norm::operator()(const double alpha, const double beta,
                                      const double c) const {
  // log sum_i w_i f(z_i) = E + log sum_i w_i exp(e_i - E), E = max_i e_i
  double emax = -std::numeric_limits<double>::max();
  for (size_t i=0; i<m_nnodes; ++i) {
    m_e[i] = alpha*m_logz[i] + beta*m_log1mz[i] - c*m_invz[i];
    if (m_e[i] > emax) emax = m_e[i];
  }
  double sum = 0.;
  for (size_t i=0; i<m_nnodes; ++i) sum += m_w[i]*std::exp(m_e[i]-emax);
  return emax + std::log(sum);
}

void Fragmentation_Norm::CheckResolution(
    const std::vector<std::vector<double> > & alpha,
    const std::vector<std::vector<double> > & beta,
    const std::vector<std::vector<double> > & gamma,
    const std::vector<double> & kt0) {
  // An error in N_var/N_nom enters the weight of every splitting; it would
  // also show in the mean weights and the ESS, so this only warns.
  static const double zmins[] =
    {1.e-6,1.e-5,1.e-4,1.e-3,1.e-2,0.05,0.1,0.2,0.4};
  static const double zmaxs[] = {0.2,0.3,0.5,0.7,0.9,0.99,0.999,0.9999};
  // scale = kt^2 + M^2
  static const double scales[] = {1.,4.,25.,100.,400.,1000.,2500.};
  // factors on beta, DecayThreshold/m_Q <= 1 in Cluster_Splitter
  static const double bfacs[] = {1.,0.3,0.1,0.03,0.01};
  static const char* names[] = {"L","H","D","B"};
  static const double s_warn = 1.e-3;

  // kt0 may hold more variations, for the kt selection
  const size_t nvar = alpha.front().size();
  Fragmentation_Norm prod, ref;
  ref.SetGrid(1.0,1.1,30.,2000);
  double worst = 0.;
  std::string worstcfg;
  std::vector<double> cs(nvar);

  for (const double bfac : bfacs) {
    for (size_t t=0; t<alpha.size(); ++t) {
      const std::vector<double> & al = alpha[t], & be = beta[t], & ga = gamma[t];
      for (const double zmin : zmins) {
        for (const double zmax : zmaxs) {
          if (zmax<=3.*zmin) continue;
          for (const double scale : scales) {
            double cmin = std::numeric_limits<double>::max(), cmax = 0.;
            size_t ipeak = 0;
            for (size_t ivar=0; ivar<nvar; ++ivar) {
              cs[ivar] = Z_Pair_Selector::Exponent(ga[ivar],sqr(kt0[ivar]),scale);
              const double ac = dabs(cs[ivar]);
              if (ac<cmin) cmin = ac;
              if (ac>cmax) { cmax = ac; ipeak = ivar; }
            }
            prod.SetRange(zmin,zmax,al[ipeak],bfac*be[ipeak],cmin,cmax);
            ref.SetRange(zmin,zmax,al[ipeak],bfac*be[ipeak],cmin,cmax);
            const double dnom = prod(al[0],bfac*be[0],cs[0])
                              - ref(al[0],bfac*be[0],cs[0]);
            for (size_t ivar=1; ivar<nvar; ++ivar) {
              const double bias =
                dnom - (prod(al[ivar],bfac*be[ivar],cs[ivar])
                        - ref(al[ivar],bfac*be[ivar],cs[ivar]));
              if (dabs(bias)>dabs(worst)) {
                worst    = bias;
                worstcfg = std::string("type ")+names[t]+
                  ", variation "+ToString(ivar)+
                  ", zmin="+ToString(zmin)+", zmax="+ToString(zmax)+
                  ", kt2+masses^2="+ToString(scale)+", beta factor="+ToString(bfac)+
                  ", c_nom="+ToString(cs[0])+", c_var="+ToString(cs[ivar]);
              }
            }
          }
        }
      }
    }
  }

  if (dabs(worst)>s_warn) {
    msg_Error()<<METHOD<<": the reweighting quadrature reaches d(log w) = "
               <<worst<<" at "<<worstcfg<<".\n"
               <<"   This compounds over the splittings of an event; check the "
               <<"mean weights and ESS of these variations, or narrow their "
               <<"range (alpha/beta/gamma, KT_0).\n";
  }
}
