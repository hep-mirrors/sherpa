#include "AMISIC++/Perturbative/MI_Process_Group.H"
#include "AMISIC++/Perturbative/QCD_Processes.H"
#include "AMISIC++/Perturbative/QED_Processes.H"
#include "AMISIC++/Tools/MI_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Exception.H"

using namespace AMISIC;
using namespace ATOOLS;
using namespace std;

///////////////////////////////////////////////////////////////////////////////
// Base class
// A container for sufficiently similar processes to be clustered for joint
// integration and generation of scatters
///////////////////////////////////////////////////////////////////////////////

MI_Process_Group::MI_Process_Group(const std::string & name) :
  m_name(name), m_lastxs(0.), m_pref(M_PI)
{
  m_pt02       = sqr((*mipars)("pt_0"));
}

MI_Process_Group::~MI_Process_Group() {
  while (!m_processes.empty()) {
    delete m_processes.back();
    m_processes.pop_back();
  }
  while (!m_me2s.empty()) {
    delete m_me2s.back();
    m_me2s.pop_back();
  }
}

void MI_Process_Group::
FilterTriggerProcesses(const vector<vector<int>> & triggers,
                       list<MI_Process *> * triggerprocs) {
  for (list<MI_Process *>::iterator pit=m_processes.begin();
       pit!=m_processes.end();pit++) {
    bool add = false;
    for (size_t i=0; i<triggers.size(); i++) {
      bool match = true;
      for (size_t k=0; k<triggers[i].size(); k++) {
        Flavour test = Flavour((kf_code)(abs(triggers[i][k])));
        if (triggers[i][k]<0) test = test.Bar();
        bool found = false;
        for (size_t j=2; j<4; j++) {
          if (test==(*pit)->Flav(j)) {found = true; break; }
        }
        if (!found) {match = false; break; }
      }
      if (match) {add = true; break; }
    }
    if (add) {
      msg_Info()<< "Found trigger process: "<<(*pit)->Name()<<"\n";
      triggerprocs->push_back(*pit);
    }
  }
}

void MI_Process_Group::CalcPDFs(const double & x1,const double & x2) {
  ///////////////////////////////////////////////////////////////////////////
  // Calculate both sets of PDFs at the relevant x and Q^2
  ///////////////////////////////////////////////////////////////////////////
  p_pdf[0]->Calculate(x1,Max(m_Q2min[0],m_muF2));
  p_pdf[1]->Calculate(x2,Max(m_Q2min[1],m_muF2));
}


double MI_Process_Group::
operator()(const double & pt2, const double & s, MI_Integrator & integrator, 
  const std::array<double,2> & integrationPoints, const bool massiveKinematics, bool const integrated) {
  ///////////////////////////////////////////////////////////////////////////
  // This calculates dsigma/dpt^2 in units of 1/GeV^4
  // It is given by
  // pi/shat^2 * f_1(x_1) f_2(x_2) * alpha_{S,QED}^2 *
  //             |ME|^2 * [pt^2/(pt^2+pt0^2)]^2
  // where the last term regularises the t/u-channel singluarities
  ///////////////////////////////////////////////////////////////////////////;
  bool haveKinematics = false;
  double lastmass = -1.;
  double tot = 0.; double xs = 0.;
  double Ehat, pref, mass, yvol;
  /////////////////////////
  // Reset all processes
  /////////////////////////
  for (MI_Process * proc : m_processes) proc->SetLast(0.);
  if(!integrator.MakeKinematics(pt2, s, 0., integrationPoints)){
    m_lastxs = 0.;
    return m_lastxs;
  }
  yvol = integrator.Yvol();
  CalcPDFs(integrator.X(0), integrator.X(1));
  if(massiveKinematics){
    for (list<MI_Process * >::iterator mit=m_processes.begin();
        mit!=m_processes.end();mit++) {
        ///////////////////////////////////////////////////////////////////////////
        // Explicitly assume only massive outgoing particle. Approximate by the most massive
        ///////////////////////////////////////////////////////////////////////////
        mass = 0.;
        for(int i = 2; i < 4; i++) {
            if((*mit)->Flav(i).Mass() > 0.) mass = ATOOLS::Max(mass,(*mit)->Flav(i).Mass());
          }
        ///////////////////////////////////////////////////////////////////////////
        // For processes with the same mass reuse kinematics
        ///////////////////////////////////////////////////////////////////////////
        if(!haveKinematics||(std::abs(mass - lastmass) > 1.e-5)){
          if(!integrator.MakeKinematics(pt2, s, mass, integrationPoints)) continue;
          m_shat = integrator.SHat(); m_that = integrator.THat(); m_uhat = integrator.UHat();
          CalcPDFs(integrator.X(0), integrator.X(1));
          Ehat = sqrt(m_shat);
          PreCalculate();
          pref = ( m_pref/sqr(m_shat) * Coupling() *
          SoftCorrection(m_that*m_uhat/m_shat) );
          yvol = integrator.Yvol();
          haveKinematics = true;
          lastmass = mass;
        }
        if (!(*mit)->AllowedKinematics(Ehat)) continue;
        xs = ( ATOOLS::Max(0.,p_pdf[0]->GetXPDF((*mit)->Flav(0))) *
        ATOOLS::Max(0.,p_pdf[1]->GetXPDF((*mit)->Flav(1))) *
        pref * (**mit)() );
        (*mit)->SetLast(xs);
        if(integrated) tot += xs*yvol;
        else tot += xs;
      }     
  }
  else{
    ///////////////////////////////////////////////////////////////////////////
    // Only massless kinematics
    ///////////////////////////////////////////////////////////////////////////
    m_shat = integrator.SHat(); m_that = integrator.THat(); m_uhat = integrator.UHat();
    PreCalculate();
    pref = ( m_pref/sqr(m_shat) * Coupling() * SoftCorrection(m_that*m_uhat/m_shat) );
    Ehat = sqrt(m_shat);
    for (list<MI_Process * >::iterator mit=m_processes.begin();
       mit!=m_processes.end();mit++) {
      (*mit)->SetLast(0.);
      if (!(*mit)->AllowedKinematics(Ehat)) continue;
      xs = ( ATOOLS::Max(0.,p_pdf[0]->GetXPDF((*mit)->Flav(0))) *
		  ATOOLS::Max(0.,p_pdf[1]->GetXPDF((*mit)->Flav(1))) *
		  pref * (**mit)() );
      (*mit)->SetLast(xs);
      if(integrated) tot += xs*yvol;
      else tot += xs;
    }
  }
  if (std::isnan(tot)) tot = 0.;
  m_lastxs = tot;
  return m_lastxs;
}

void MI_Process_Group::PreCalculate() {
  ///////////////////////////////////////////////////////////////////////////
  // Calculating the squared MEs depending on the Mandelstam variables.
  // They do not include couplings, flux factors, pdf's, and are in units of 1.
  ///////////////////////////////////////////////////////////////////////////
  for (list<XS_Base * >::iterator xsit=m_me2s.begin();
       xsit!=m_me2s.end();xsit++)
    (*xsit)->Calc(m_shat,m_that,m_uhat);
}

double MI_Process_Group::SoftCorrection(const double & pt2) const {
  ///////////////////////////////////////////////////////////////////////////
  // Getting rid of the t/u-channel singularities
  ///////////////////////////////////////////////////////////////////////////
  return sqr(pt2/(pt2+m_pt02));
}

void MI_Process_Group::Output() const {
  msg_Out()<<"Group: "<<Name()<<":\n";
  for (list<MI_Process * >::const_iterator mit=m_processes.begin();
       mit!=m_processes.end();mit++)
    msg_Out()<<"   *** "<<(*mit)->Name()<<"\n";
}

MI_Process * MI_Process_Group::SelectProcess() {
  ///////////////////////////////////////////////////////////////////////////
  // Selects a process according to the relative differential cross sections
  // at the given kinematic configuration.
  ///////////////////////////////////////////////////////////////////////////
  double tot = 0., Ehat = sqrt(m_shat);
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    if (!(*mipit)->AllowedKinematics(Ehat)) continue;
    tot += (Max(0., p_pdf[0]->GetXPDF((*mipit)->Flav(0))) *
	    Max(0., p_pdf[1]->GetXPDF((*mipit)->Flav(1))) * (**mipit)());
  }
  tot *= ran->Get();
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    if (!(*mipit)->AllowedKinematics(Ehat)) continue;
    tot -= (Max(0., p_pdf[0]->GetXPDF((*mipit)->Flav(0))) *
	    Max(0., p_pdf[1]->GetXPDF((*mipit)->Flav(1))) * (**mipit)());
    if (tot<=0.) return (*mipit);
  }
  return m_processes.back();
}

///////////////////////////////////////////////////////////////////////////////
// GG initiated processes
///////////////////////////////////////////////////////////////////////////////

MI_GG_Processes::MI_GG_Processes() :
  MI_Process_Group("MPI_gg_processes") {
  XS_Base * gg2gg(new gg_gg()), * gg2qqbar(new gg_qqbar());
  m_me2s.push_back(gg2gg);
  m_me2s.push_back(gg2qqbar);

  vector<Flavour> flavs;
  Flavour gluon(kf_gluon);
  for (size_t i=0;i<4;i++) flavs.push_back(gluon);
  m_processes.push_back(new MI_Process(flavs));
  m_processes.back()->SetME2(gg2gg);
  // add five identical copies for gg -> qq.
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    flavs[2] = Flavour(i); flavs[3] = flavs[2].Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(gg2qqbar);
  }
}

double MI_GG_Processes::Coupling() const {
  return sqr((*p_alphaS)(Max(m_pt02,m_scale)));
}

MI_Process * MI_GG_Processes::SelectProcess() {
  double tot  = 0.;
  list<MI_Process * >::iterator mit;
  for (mit=m_processes.begin();mit!=m_processes.end();mit++) tot += (**mit)();
  tot *= ran->Get();
  mit = m_processes.begin();
  for(; mit != m_processes.end(); mit++) {
    tot -= (**mit)();
    if(tot<=0.) break;
  }
  if(mit == m_processes.end()) mit = m_processes.begin();
  return (*mit);
}

///////////////////////////////////////////////////////////////////////////////
// qqbar and qbarq initiated processes
///////////////////////////////////////////////////////////////////////////////

MI_QQB_Processes::MI_QQB_Processes():
  MI_Process_Group("MPI_qqb_processes") {
  XS_Base * qqbar2qqbar(new qqbar_qqbar()), * qqbar2gg(new qqbar_gg()),
    *q1q1bar2q2q2bar(new q1q1bar_q2q2bar());
  m_me2s.push_back(qqbar2qqbar);
  m_me2s.push_back(qqbar2gg);
  m_me2s.push_back(q1q1bar2q2q2bar);

  vector<Flavour> flavs;
  flavs.resize(4);
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    // q qbar -> q qbar
    flavs[0] = flavs[2] = Flavour(i);
    flavs[1] = flavs[3] = flavs[0].Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qqbar2qqbar);
    // qbar q -> qbar q
    for (size_t j=0;j<4;j++) flavs[j] = flavs[j].Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qqbar2qqbar);
    // qbar q -> g g
    flavs[0] = Flavour(i);
    flavs[1] = flavs[0].Bar();
    flavs[2] = flavs[3] = Flavour(kf_gluon);
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qqbar2gg);
    // q qbar -> gg
    flavs[1] = Flavour(i);
    flavs[0] = flavs[1].Bar();
    flavs[2] = flavs[3] = Flavour(kf_gluon);
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qqbar2gg);
    // now loop over all flavours, where i and j are different
    for (size_t j=1;j<6;j++) {
      if (i==j) continue;
      // q1 q1bar -> q2 q2bar
      flavs[0] = Flavour(i);
      flavs[1] = flavs[0].Bar();
      flavs[2] = Flavour(j);
      flavs[3] = flavs[2].Bar();
      m_processes.push_back(new MI_Process(flavs));
      m_processes.back()->SetME2(q1q1bar2q2q2bar);
      // q1bar q1 -> q2bar q2
      for (size_t k=0;k<4;k++) flavs[k] = flavs[k].Bar();
      m_processes.push_back(new MI_Process(flavs));
      m_processes.back()->SetME2(q1q1bar2q2q2bar);
    }
  }
}

double MI_QQB_Processes::Coupling() const {
  return sqr((*p_alphaS)(Max(m_pt02,m_scale)));
}

///////////////////////////////////////////////////////////////////////////////
// qq and qbar qbar initiated processes
///////////////////////////////////////////////////////////////////////////////

MI_QQ_Processes::MI_QQ_Processes():
  MI_Process_Group("MPI_qq_processes") {
  XS_Base * qq2qq(new qq_qq());
  m_me2s.push_back(qq2qq);

  vector<Flavour> flavs;
  flavs.resize(4);
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    flavs[0] = flavs[1] = flavs[2] = flavs[3] = Flavour(i);
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qq2qq);
    flavs[0] = flavs[1] = flavs[2] = flavs[3] = Flavour(i).Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qq2qq);
  }
}

double MI_QQ_Processes::Coupling() const {
  return sqr((*p_alphaS)(Max(m_pt02,m_scale)));
}

MI_Process * MI_QQ_Processes::SelectProcess() {
  double pdf = 0.;
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    MI_Process * mip = (*mipit);
    pdf += p_pdf[0]->GetXPDF(mip->Flav(0)) * p_pdf[1]->GetXPDF(mip->Flav(1));
  }
  pdf *= ran->Get();
  for (auto mipit : m_processes) {
    pdf -= p_pdf[0]->GetXPDF(mipit->Flav(0)) *
           p_pdf[1]->GetXPDF(mipit->Flav(1));
    if (pdf<=0.) return mipit;
  }
  return m_processes.back();
}

///////////////////////////////////////////////////////////////////////////////
// qg and gq initiated processes
///////////////////////////////////////////////////////////////////////////////


MI_QG_Processes::MI_QG_Processes():
  MI_Process_Group("MPI_qg_processes") {
  XS_Base * qg2qg(new qg_qg());
  m_me2s.push_back(qg2qg);

  vector<Flavour> flavs;
  flavs.resize(4);
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    flavs[0] = flavs[2] = Flavour(kf_gluon);
    flavs[1] = flavs[3] = Flavour(i);
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg2qg);
    flavs[1] = flavs[3] = Flavour(i).Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg2qg);

    flavs[1] = flavs[3] = Flavour(kf_gluon);
    flavs[0] = flavs[2] = Flavour(i);
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg2qg);
    flavs[0] = flavs[2] = Flavour(i).Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg2qg);
  }
}

double MI_QG_Processes::Coupling() const {
  return sqr((*p_alphaS)(Max(m_pt02,m_scale)));
}

MI_Process * MI_QG_Processes::SelectProcess() {
  double pdf = 0.;
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    MI_Process * mip = (*mipit);
    pdf += p_pdf[0]->GetXPDF(mip->Flav(0))*p_pdf[1]->GetXPDF(mip->Flav(1));
  }
  pdf *= ran->Get();
  for (auto mipit : m_processes) {
    pdf -= p_pdf[0]->GetXPDF(mipit->Flav(0)) *
           p_pdf[1]->GetXPDF(mipit->Flav(1));
    if (pdf<=0.) return mipit;
  }
  return m_processes.back();
}

///////////////////////////////////////////////////////////////////////////////
// qq', qqbar', qbar q', and qbar qbar' initiated processes
///////////////////////////////////////////////////////////////////////////////

MI_Q1Q2_Processes::MI_Q1Q2_Processes():
  MI_Process_Group("MPI_q1q2_processes") {
  XS_Base * q1q22q1q2(new q1q2_q1q2());
  m_me2s.push_back(q1q22q1q2);

  vector<Flavour> flavs;
  flavs.resize(4);
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    for (size_t j=1;j<6;j++) {
      if (i==j || Flavour(j).Mass()>0.) continue;
      flavs[0] = flavs[2] = Flavour(i);
      flavs[1] = flavs[3] = Flavour(j);
      m_processes.push_back(new MI_Process(flavs));
      m_processes.back()->SetME2(q1q22q1q2);
      flavs[0] = flavs[2] = Flavour(i).Bar();
      flavs[1] = flavs[3] = Flavour(j);
      m_processes.push_back(new MI_Process(flavs));
      m_processes.back()->SetME2(q1q22q1q2);
      flavs[0] = flavs[2] = Flavour(i);
      flavs[1] = flavs[3] = Flavour(j).Bar();
      m_processes.push_back(new MI_Process(flavs));
      m_processes.back()->SetME2(q1q22q1q2);
      flavs[0] = flavs[2] = Flavour(i).Bar();
      flavs[1] = flavs[3] = Flavour(j).Bar();
      m_processes.push_back(new MI_Process(flavs));
      m_processes.back()->SetME2(q1q22q1q2);
    }
  }
}

double MI_Q1Q2_Processes::Coupling() const {
  return sqr((*p_alphaS)(Max(m_pt02,m_scale)));
}

MI_Process * MI_Q1Q2_Processes::SelectProcess() {
  double pdf = 0.;
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    MI_Process * mip = (*mipit);
    pdf += p_pdf[0]->GetXPDF(mip->Flav(0))*p_pdf[1]->GetXPDF(mip->Flav(1));
  }
  pdf *= ran->Get();
  for (auto mipit : m_processes) {
    pdf -= p_pdf[0]->GetXPDF(mipit->Flav(0)) *
           p_pdf[1]->GetXPDF(mipit->Flav(1));
    if (pdf<=0.) return mipit;
  }
  return m_processes.back();
}

///////////////////////////////////////////////////////////////////////////////
// qg initiated photon production
///////////////////////////////////////////////////////////////////////////////

MI_QG_QGamma_Processes::MI_QG_QGamma_Processes() :
  MI_Process_Group("MPI_qg_qgamma_processes") {
  XS_Base * qg_qgam(new qg_qgamma());
  m_me2s.push_back(qg_qgam);

  vector<Flavour> flavs;
  flavs.resize(4);
  Flavour gluon(kf_gluon), photon(kf_photon);
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    flavs[0] = flavs[2] = Flavour(i);
    flavs[1] = gluon;
    flavs[3] = photon;
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg_qgam);
    flavs[0] = flavs[2] = Flavour(i).Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg_qgam);
    flavs[1] = flavs[3] = Flavour(i);
    flavs[0] = gluon;
    flavs[2] = photon;
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg_qgam);
    flavs[1] = flavs[3] = Flavour(i).Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qg_qgam);
  }
}

double MI_QG_QGamma_Processes::Coupling() const {
  return ( (*p_alphaS)(Max(m_pt02,m_scale)) * (*p_alpha)(Max(m_pt02,m_scale)) );
}

MI_Process * MI_QG_QGamma_Processes::SelectProcess() {
  double pdf = 0.;
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    MI_Process * mip = (*mipit);
    pdf += p_pdf[0]->GetXPDF(mip->Flav(0))*p_pdf[1]->GetXPDF(mip->Flav(1)) *
      sqr(mip->Flav(0).IsQuark()?mip->Flav(0).Charge():mip->Flav(1).Charge());
  }
  pdf *= ran->Get();
  for (auto mipit : m_processes) {
    pdf -= p_pdf[0]->GetXPDF(mipit->Flav(0)) *
           p_pdf[1]->GetXPDF(mipit->Flav(1)) *
           sqr(mipit->Flav(0).IsQuark()?mipit->Flav(0).Charge()
                                           :mipit->Flav(1).Charge());
    if (pdf<=0.) return mipit;
  }
  return m_processes.back();
}

///////////////////////////////////////////////////////////////////////////////
// qqbar initated photon proudction
///////////////////////////////////////////////////////////////////////////////

MI_QQ_GGamma_Processes::MI_QQ_GGamma_Processes() :
  MI_Process_Group("MPI_qqbar_ggamma_processes") {
  XS_Base * qq_ggam(new qqbar_ggamma());
  m_me2s.push_back(qq_ggam);

  vector<Flavour> flavs;
  flavs.resize(4);
  flavs[2] = Flavour(kf_gluon);
  flavs[3] = Flavour(kf_photon);
  for (size_t i=1;i<6;i++) {
    if (Flavour(i).Mass()>0.) continue;
    flavs[0] = Flavour(i);
    flavs[1] = flavs[0].Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qq_ggam);
    flavs[0] = Flavour(i).Bar();
    flavs[1] = flavs[0].Bar();
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(qq_ggam);
  }
}

double MI_QQ_GGamma_Processes::Coupling() const {
  return ( (*p_alphaS)(Max(m_pt02,m_scale)) * (*p_alpha)(Max(m_pt02,m_scale)) );
}

MI_Process * MI_QQ_GGamma_Processes::SelectProcess() {
  double pdf = 0.;
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    MI_Process * mip = (*mipit);
    pdf += ( p_pdf[0]->GetXPDF(mip->Flav(0))*p_pdf[1]->GetXPDF(mip->Flav(1)) *
	     sqr(mip->Flav(0).Charge()) );
  }
  pdf *= ran->Get();
  for (auto mipit : m_processes) {
    pdf -= ( p_pdf[0]->GetXPDF(mipit->Flav(0)) * p_pdf[1]->GetXPDF(mipit->Flav(1)) *
	     sqr(mipit->Flav(0).Charge()) );
    if (pdf<=0.) return mipit;
  }
  return m_processes.back();
}

///////////////////////////////////////////////////////////////////////////////
// QUARKONIA
///////////////////////////////////////////////////////////////////////////////

MI_Quarkonium_Processes::MI_Quarkonium_Processes():
  MI_Process_Group("MPI_quarkonium_Processes") {
  vector<Flavour> flavs(4, Flavour(kf_gluon));
  auto add_process = [&](XS_Base *me2) {
    m_me2s.push_back(me2);
    m_processes.push_back(new MI_Process(flavs));
    m_processes.back()->SetME2(me2);
  };
  //Singlets
  std::list<Flavour> onia1S0 = {kf_eta_c_1S, kf_eta_b};
  for(auto f : onia1S0){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g1S0(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q1S0(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g1S0(flavs));
  }}
  Flavour gluon(kf_gluon);
  for (size_t i=0;i<2;i++) flavs[i] = Flavour(kf_gluon);
  std::list<Flavour> onia3S1 = {kf_J_psi_1S, kf_psi_2S, kf_Upsilon_1S, kf_Upsilon_2S, kf_Upsilon_3S};
  for(auto f : onia3S1){
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3S1(flavs));
  }
  std::list<Flavour> onia3P0 = {kf_chi_c0_1P, kf_chi_b0_1P, kf_chi_b0_2P};
  for(auto f : onia3P0){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3P0(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3P0(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3P0(flavs));
  }}
  std::list<Flavour> onia3P1 = {kf_chi_c1_1P, kf_chi_b1_1P, kf_chi_b1_2P};
  for(auto f : onia3P1){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3P1(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3P1(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3P1(flavs));
  }}
  std::list<Flavour> onia3P2 = {kf_chi_c2_1P, kf_chi_b2_1P, kf_chi_b2_2P};
  for(auto f : onia3P2){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3P2(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3P2(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3P2(flavs));
  }}

  //Octets
  std::list<Flavour> oct1S0 = {kf_1S0_c, kf_1S0_b};
  for(auto f : oct1S0){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g1S0_oct(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q1S0_oct(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g1S0_oct(flavs));
  }}
  std::list<Flavour> oct3S1 = {kf_3S1_c, kf_3S1_b};
  for(auto f : oct3S1){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3S1_oct(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3S1_oct(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3S1_oct(flavs));
  }}
  std::list<Flavour> oct3P0 = {kf_3P0_c, kf_3P0_b};
  for(auto f : oct3P0){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3P0_oct(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3P0_oct(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3P0_oct(flavs));
  }}
  std::list<Flavour> oct3P1 = {kf_3P1_c, kf_3P1_b};
  for(auto f : oct3P1){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3P1_oct(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3P1_oct(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3P1_oct(flavs));
  }}
  std::list<Flavour> oct3P2 = {kf_3P2_c, kf_3P2_b};
  for(auto f : oct3P2){
    flavs[0] = flavs[1] = Flavour(kf_gluon);
    flavs[2] = Flavour(f); flavs[3] = Flavour(kf_gluon);
    add_process(new XS_gg_g3P2_oct(flavs));
    flavs[1] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[3] = flavs[0];
      add_process(new XS_qg_q3P2_oct(flavs));
    }
    flavs[3] = Flavour(kf_gluon);
    for (size_t i=1;i<6;i++) {
      flavs[0] = Flavour(i); flavs[1] = flavs[0].Bar();
      add_process(new XS_qqbar_g3P2_oct(flavs));
  }}
  msg_Debugging()<<"Finished adding quarkonium processes.\n";
}

double MI_Quarkonium_Processes::Coupling() const {
  return pow((*p_alphaS)(Max(m_pt02,m_scale)),3);
}

MI_Process * MI_Quarkonium_Processes::SelectProcess() {
  MI_Parameters params;
  double tot = 0., Ehat = sqrt(m_shat);
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    if (!(*mipit)->AllowedKinematics(Ehat)) continue;
    tot += (Max(0., p_pdf[0]->GetXPDF((*mipit)->Flav(0))) *
	    Max(0., p_pdf[1]->GetXPDF((*mipit)->Flav(1))) * (**mipit)()*params.EFac((*mipit)->Name()));
  }
  tot *= ran->Get();
  for (list<MI_Process *>::iterator mipit=m_processes.begin();
       mipit!=m_processes.end();mipit++) {
    if (!(*mipit)->AllowedKinematics(Ehat)) continue;
    tot -= (Max(0., p_pdf[0]->GetXPDF((*mipit)->Flav(0))) *
	    Max(0., p_pdf[1]->GetXPDF((*mipit)->Flav(1))) * (**mipit)()*params.EFac((*mipit)->Name()));
    if (tot<=0.) return (*mipit);
  }
  return m_processes.back();
}
