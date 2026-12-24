#include "AMISIC++/Perturbative/MI_Integrator.H"
#include "AMISIC++/Perturbative/MI_Processes.H"
#include "AMISIC++/Tools/Matter_Overlap.H"
#include "AMISIC++/Tools/MI_Parameters.H"
#include "ATOOLS/Org/Run_Parameter.H"

using namespace AMISIC;
using namespace ATOOLS;

MI_Integrator::MI_Integrator(MI_Processes * procs) :
  p_procs(procs), m_pt2min(1.), m_xsmax(-1.), m_xstriggermax(-1.),
  m_target_acc(0.01), m_integPoint{-1.,-1.} { }

void MI_Integrator::Initialize(PDF::ISR_Handler * isr) {
  ////////////////////////////////////////////////////////////////////////////
  // Minimal pt2, maximal b, and minimal and maximal x from the PDFs
  ////////////////////////////////////////////////////////////////////////////
  m_pt2min    = p_procs->PT2Min();
  for (size_t i=0;i<2;i++) {
    m_xmin[i] = Max(   1.e-6,isr->PDF(i)->XMin());
    m_xmax[i] = Min(1.-1.e-6,isr->PDF(i)->XMax());
  }
  ////////////////////////////////////////////////////////////////////////////
  // Target relative accuracy for the MC integration.
  ////////////////////////////////////////////////////////////////////////////
  m_target_acc = (*mipars)("xs_accuracy");
}

bool MI_Integrator::TrialEvent(const double & s,Matter_Overlap * mo) {
  ////////////////////////////////////////////////////////////////////////////
  // Producing a trial event to define kinematics and impact parameter in
  // the first scatter.  The impact parameter dependence is captured
  // by the matter overlap and in the explicitly impact-parameter dependent
  // Sudakov rejection algorithm.
  ////////////////////////////////////////////////////////////////////////////
  if (4.*m_pt2min>=(1.-1.e-6)*s) return false;
  double invpt2min = 1./m_pt2min, invpt2max = 4./s;
  double pt2vol    = invpt2min-invpt2max;
  double bwt, wt;
  size_t trials    = 0;
  do {
    m_pt2 = 1./(invpt2min-ran->Get()*pt2vol);
    ////////////////////////////////////////////////////////////////////////////
    // Do a pre-test and Generate integration points. The actual kinematics is generated 
    // for each process with different mass inside Integrated()
    ////////////////////////////////////////////////////////////////////////////
    if(MakeKinematics(m_pt2,s, 0., GenerateIntegrationPoint()))
      wt  = (*p_procs).Integrated()*sqr(m_pt2)*pt2vol/m_xsmax;
    else wt = 0.;
    if((wt-1.)>0.01) msg_Error()<<"Weight in "<<METHOD<<" exceeds 1."<<'\n'
    <<"Consider increasing the integration accuracy. Weight: "<<wt<<'\n';
    if (++trials>1000) return false;
  } while (wt<ran->Get());
  return true;
}

double MI_Integrator::
operator()(const double & s,Matter_Overlap * mo,const double & b) {
  ////////////////////////////////////////////////////////////////////////////
  // MC-integrated total cross section sigma_hard in 1/GeV^2
  // 1/(16 pi) int dpt^2 int_{-ymax}^{+ymax} dy_1 dy_2  dsigma/dpt^2
  // with dsigma/dpt^2 given as below as
  // dsigma/dpt^2 = x_1 f(x_1, muF_1) x_2 f(x_2, muF_2)
  //                |M(shat,that,uhat)|^2 / shat^2
  ////////////////////////////////////////////////////////////////////////////
  if (4.*m_pt2min>=(1.-1.e-6)*s) return 0.;
  double pt2max = sqr(s)/(4.*s);
  double invpt2min = 1./m_pt2min, invpt2max = 1./pt2max;
  double pt2vol    = invpt2min-invpt2max;
  double sum  = 0., sum2 = 0., xs, xstrigger;
  double mowt = mo ? ( mo->IsDynamic() ? 0. : (*mo)(b)) : 1.;
  unsigned int sumtrials = 0;
  ////////////////////////////////////////////////////////////////////////////
  // Keep integrating until the relative uncertainty reaches the target
  // accuracy. Minimum number of points avoids premature termination, and a
  // hard cap acts as a safeguard against non-converging configurations.
  ////////////////////////////////////////////////////////////////////////////
  const unsigned int min_points  = 10000;
  const unsigned int check_every = 1000;
  const unsigned int max_points  = 10000000;
  m_xsec = m_uncert = 0.;
  do {
    ////////////////////////////////////////////////////////////////////////
    // Select pt^2 according to 1/pt^4 and calculate the Jacobean
    ////////////////////////////////////////////////////////////////////////
    m_pt2  = 1./(invpt2min-ran->Get()*pt2vol);
    ////////////////////////////////////////////////////////////////////////
    // Fix the rest of the kinematics: rapidities, x's, Mandelstams.
    ////////////////////////////////////////////////////////////////////////
    if (MakeKinematics(m_pt2,s, 0., GenerateIntegrationPoint())) {
      if (mo && mo->IsDynamic()) {
	mo->FixDynamicRadius(m_x[0],m_x[1]);
	mowt = (*mo)(b);
      }
      xs = (*p_procs).Integrated()* pt2vol * sqr(m_pt2); 
      if (xs>m_xsmax) m_xsmax = xs;
      sum  += xs * mowt;
      sum2 += sqr(xs * mowt);
    }
    sumtrials++;
    if (sumtrials>=min_points && sumtrials%check_every==0) {
      m_xsec   = sum/double(sumtrials);
      m_uncert = sqrt(sum2 - sqr(m_xsec))/double(sumtrials);
      if (m_xsec>0. && m_uncert/m_xsec < m_target_acc) break;
    }
  } while (sumtrials<max_points);
  m_xsec   = sum/double(sumtrials);
  m_uncert = sqrt(sum2 - sqr(m_xsec))/double(sumtrials);
  if (m_xsec>0. && m_uncert/m_xsec > m_target_acc) {
    msg_Error()<<"Warning in "<<METHOD<<"(s = "<<s<<"):\n"
	       <<"   MC integration did not reach target accuracy "<<m_target_acc
	       <<" after "<<sumtrials<<" points. "
	       <<"Final accuracy: xs_uncert/xs = "<<(m_uncert/m_xsec)<<".\n";
  }
  msg_Debugging()<<"*** "<<METHOD<<"(E = "<<std::setprecision(6)<<sqrt(s)<<", "
		 <<"mo = "<<mowt<<") "
		 <<"--> xs = "<<(m_xsec*rpa->Picobarn())
		 <<" ["<<(pt2vol*m_yvol*rpa->Picobarn())<<"] pb "
		 <<"+/- "<<(100.*m_uncert/m_xsec)<<"%.\n";
  return m_xsec;
}


bool MI_Integrator::
MakeKinematics(const double & pt2,const double & s, const double & mass, std::array<double,2> integPoint) {
  ////////////////////////////////////////////////////////////////////////////
  // Kinematics for 2 to 2, with maximum one of the outgoing particle being massive
  ////////////////////////////////////////////////////////////////////////////
  double mass2 = sqr(mass);
  m_pt2 = pt2;
  m_s = s;
  double mt2 = pt2+mass2;
  double xt = (sqrt(pt2)+sqrt(mt2))/sqrt(s);
  if (xt>1.) return false;
  //////////////////////////////////////////////////////////////////////////
  // Use pre-generated points to calculate rapidities. The integration points
  // can be reused to allow for different masses in the processes.
  ////////////////////////////////////////////////////////////////////////////
  double ymax = log(1./xt*(1.+sqrt(1.-xt*xt)));
  for (size_t i=0;i<2;i++) {
    if((integPoint[i]<0.)||(integPoint[i]>1.)) THROW(fatal_error,"Integration point in MakeKinematics not set!");
    m_y[i] = ymax*(-1.+2.*integPoint[i]);
  }
  m_yvol = sqr(2.*ymax);
  ////////////////////////////////////////////////////////////////////////////
  // Obtain Bjorken-x from the trial rapidities and make sure they are
  // still smaller than the residual x in the remnants.  Will enter the
  // exact PDF calculation in the exact differential cross section.
  ////////////////////////////////////////////////////////////////////////////
  m_x[0] = (sqrt(mt2) *exp( m_y[0]) + sqrt(pt2)*exp( m_y[1]))/sqrt(s);
  m_x[1] = (sqrt(mt2) *exp(-m_y[0]) + sqrt(pt2)*exp(-m_y[1]))/sqrt(s);
  ////////////////////////////////////////////////////////////////////////////
  // TODO: Misses term for incoming masses, we will hope for the best by
  //       treating them as massless - that could be improved in the future.
  ////////////////////////////////////////////////////////////////////////////
  if (m_x[0]<=m_xmin[0] || m_x[0]>=m_xmax[0] ||
      m_x[1]<=m_xmin[1] || m_x[1]>=m_xmax[1] ||
      m_x[0]*m_x[1]<xt*xt)  return false;
  ////////////////////////////////////////////////////////////////////////////
  // Mandelstams for the exact matrix element.
  ////////////////////////////////////////////////////////////////////////////
  m_shat = m_x[0] * m_x[1] * s;
  m_cost = sqrt(1.-Min(1.,4*m_shat*m_pt2/sqr(m_shat-mass2)));
  m_that = -0.5 * (m_shat-mass2) * (1.-m_cost);
  m_uhat = -0.5 * (m_shat-mass2) * (1.+m_cost);
  return true;
}

std::array<double,2> MI_Integrator::GenerateIntegrationPoint()
{
  ////////////////////////////////////////////////////////////////////////////
  // Generates the integration points used in MakeKinematics.
  ////////////////////////////////////////////////////////////////////////////
    m_integPoint[0] = ran->Get();
    m_integPoint[1] = ran->Get();
    return m_integPoint;
}
