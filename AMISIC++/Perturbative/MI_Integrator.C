#include "AMISIC++/Perturbative/MI_Integrator.H"
#include "AMISIC++/Perturbative/MI_Processes.H"
#include "AMISIC++/Tools/Matter_Overlap.H"
#include "AMISIC++/Tools/MI_Parameters.H"
#include "ATOOLS/Org/Run_Parameter.H"

using namespace AMISIC;
using namespace ATOOLS;

MI_Integrator::MI_Integrator(MI_Processes * procs) :
  p_procs(procs), m_pt2min(1.), m_xsmax(-1.), m_xstriggermax(-1.),
  m_target_acc(0.01), m_ranPoints{-1.,-1.}, m_mass(-1.), m_kinematicsCache() { }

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
  GetKinematicsCache().clear();
  do {
    m_pt2 = 1./(invpt2min-ran->Get()*pt2vol);
    if(MakeKinematics(m_pt2,s, 0., GenerateRandomNumbers())) //This is just a pre-test. The actual kinematics is generated for each process with different mass in the Integrated()
      wt  = (*p_procs).Integrated(true)*sqr(m_pt2)*pt2vol/m_xstriggermax;
    else wt = 0.;
    if(wt>1) std::cout<<"weight: "<<wt<<'\n';
    if (trials>10000) {std::cout<<"returning false"<<wt<<"\n"; return false;}
    ++trials;
  } while (wt<ran->Get());
  return true;
}

double MI_Integrator::
operator()(const double & s,Matter_Overlap * mo,const double & b, const double & mass) {
  ////////////////////////////////////////////////////////////////////////////
  // MC-integrated total cross section sigma_hard in 1/GeV^2
  // 1/(16 pi) int dpt^2 int_{-ymax}^{+ymax} dy_1 dy_2  dsigma/dpt^2
  // with dsigma/dpt^2 given as below as
  // dsigma/dpt^2 = x_1 f(x_1, muF_1) x_2 f(x_2, muF_2)
  //                |M(shat,that,uhat)|^2 / shat^2
  ////////////////////////////////////////////////////////////////////////////
  if (4.*m_pt2min>=(1.-1.e-6)*s) return 0.;
  double mass2 = sqr(mass);
  // for(size_t i = 2; i < 4; i++) if(flavs[i].IsMassive()) m_mass = flavs[i].Mass(), m_mass2 = sqr(m_mass);
  double pt2max = sqr(s-mass2)/(4.*s);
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
    GetKinematicsCache().clear();
    if (MakeKinematics(m_pt2,s, mass, GenerateRandomNumbers())) {
      // THROW(fatal_error,"MakeKinematics in MI_Integrator::operator()!");
      if (mo && mo->IsDynamic()) {
	mo->FixDynamicRadius(m_x[0],m_x[1]);
	mowt = (*mo)(b);
      }
      xs = (*p_procs).Integrated()* pt2vol * sqr(m_pt2); //m_yvol is the culprit.
      xstrigger = (*p_procs).Integrated(true)*pt2vol *sqr(m_pt2);
      if (xs>m_xsmax) m_xsmax = xs;
      if (xstrigger>m_xstriggermax) m_xstriggermax = xstrigger; 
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
MakeKinematics(const double & pt2,const double & s, const double & mass, std::array<double,2> rand) {
  // std::cout<<"MakeKinematics was called with pt2 = "<<pt2<<", s = "<<s<<" Valid: "<<m_valid<<" mass: "<<m_mass<<"\n";
  // std::cout << std::setprecision(17)
  //         << "mass=" << mass
  //         << " m_mass=" << m_mass
  //         << " pt2=" << pt2
  //         << " m_pt2=" << m_pt2
  //         << " valid=" << m_valid
  //         << std::endl;
  ////////////////////////////////////////////////////////////////////////////
  // Kinematics for 2 to 2, with one massive outgoing particle
  ////////////////////////////////////////////////////////////////////////////
  // for(size_t i = 2; i < 4; i++) if(flavs[i].IsMassive()) m_mass = flavs[i].Mass();
  for (const auto &cache : m_kinematicsCache) {
    if (cache.pt2 == pt2 && cache.s == s && cache.mass == mass && cache.rand == rand) {
      m_pt2 = cache.pt2;
      m_s = cache.s;
      m_mass = cache.mass;
      m_ranPoints = cache.rand;
      m_shat = cache.shat;
      m_that = cache.that;
      m_uhat = cache.uhat;
      for(size_t i = 0; i < 2; i++){
        m_x[i] = cache.x[i];
        m_y[i] = cache.y[i];
      }
      m_yvol = cache.yvol;
      return cache.allowed;
    }
  }
  bool allowed = false;
  double mass2 = sqr(mass);
  m_pt2 = pt2;
  m_s = s;
  double mt2 = m_pt2+mass2;
  double xt = (sqrt(m_pt2)+sqrt(mt2))/sqrt(s);
  // double xtalt = sqrt(4.*m_pt2/s);
  if (xt>1.){m_kinematicsCache.push_back({m_pt2, m_s, mass, rand, allowed, -1, -1, -1, 0.,  {-1,-1},{-1,-1}});
  std::cout<<"Kinematics not allowed! xt: "<<xt<<std::endl; return false;}
  //////////////////////////////////////////////////////////////////////////
  // Generate two trial rapidities and keep the integration volume.
  ////////////////////////////////////////////////////////////////////////////
  double ymax = log(1./xt*(1.+sqrt(1.-xt*xt)));
  for (size_t i=0;i<2;i++) {
    if((rand[i]<0.)||(rand[i]>1.)) THROW(fatal_error,"Random numbers in MI_Integrator::MakeKinematics() not set!");
    m_y[i] = ymax*(-1.+2.*rand[i]);
  }
  m_yvol = sqr(2.*ymax);
  ////////////////////////////////////////////////////////////////////////////
  // Obtain Bjorken-x from the trial rapidities and make sure they are
  // still smaller than the residual x in the remnants.  Will enter the
  // exact PDF calculation in the exact differential cross section.
  ////////////////////////////////////////////////////////////////////////////
  m_x[0] = (sqrt(mt2) *exp( m_y[0]) + sqrt(pt2)*exp( m_y[1]))/sqrt(s);
  m_x[1] = (sqrt(mt2) *exp(-m_y[0]) + sqrt(pt2)*exp(-m_y[1]))/sqrt(s);
  // double m_x1 = xtalt*(exp(m_y[0])+exp(m_y[1]))/2.;
  // double m_x2 = xtalt*(exp(-m_y[0])+exp(-m_y[1]))/2.;
  ////////////////////////////////////////////////////////////////////////////
  // TODO: Misses term for incoming masses, we will hope for the best by
  //       treating them as massless - that could be improved in the future.
  ////////////////////////////////////////////////////////////////////////////
  if (m_x[0]<=m_xmin[0] || m_x[0]>=m_xmax[0] ||
      m_x[1]<=m_xmin[1] || m_x[1]>=m_xmax[1] ||
      m_x[0]*m_x[1]<xt*xt) {
        m_kinematicsCache.push_back({pt2, s, mass, rand, allowed, -1, -1, -1, 0., {-1,-1},{-1,-1}});
        return false;}
  ////////////////////////////////////////////////////////////////////////////
  // Mandelstams for the exact matrix element.
  ////////////////////////////////////////////////////////////////////////////
  allowed = true;
  m_shat = m_x[0] * m_x[1] * s;
  m_cost = sqrt(1.-Min(1.,4*m_shat*m_pt2/sqr(m_shat-mass2)));
  m_that = -0.5 * (m_shat-mass2) * (1.-m_cost);
  m_uhat = -0.5 * (m_shat-mass2) * (1.+m_cost);
  m_kinematicsCache.push_back({pt2, s, mass, rand, allowed, m_shat, m_that, m_uhat, m_yvol, {m_x[0],m_x[1]}, {m_y[0],m_y[1]}});
  return true;
}

std::array<double,2> MI_Integrator::GenerateRandomNumbers()
{
    m_ranPoints[0] = ran->Get();
    m_ranPoints[1] = ran->Get();
    return m_ranPoints;
}
