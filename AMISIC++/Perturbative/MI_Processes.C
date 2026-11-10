#include "AMISIC++/Perturbative/MI_Processes.H"
#include "AMISIC++/Tools/MI_Parameters.H"
#include "EXTRA_XS/Main/Single_Process.H"
#include "BEAM/Main/Beam_Base.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include <chrono>

using namespace AMISIC;
using namespace ATOOLS;
using namespace PHASIC;

MI_Processes::MI_Processes() :
  ME_Generator_Base("Amisic"),
  m_integrator(MI_Integrator(this)),
  p_xsecs(NULL), m_massiveKinematics(false) {}

MI_Processes::~MI_Processes() {
  while (!m_groups.empty()) {
    delete m_groups.back();
    m_groups.pop_back();
  }
  m_groups.clear();
}

bool MI_Processes::Initialize(MODEL::Model_Base* const          model,
                              BEAM::Beam_Spectra_Handler* const beam,
                              PDF::ISR_Handler* const           isr,
                              YFS::YFS_Handler* const           yfs)
{
  ///////////////////////////////////////////////////////////////////////////
  // Get PDFs and couplings
  ///////////////////////////////////////////////////////////////////////////
  m_muF_scheme  = mipars->GetScaleFScheme();
  m_muF_fac     = sqr((*mipars)("FacScale_Factor"));
  m_muR_scheme  = mipars->GetScaleRScheme();
  m_muR_fac     = sqr((*mipars)("RenScale_Factor"));
  p_alphaS      = dynamic_cast<MODEL::Running_AlphaS *>
    (model->GetScalarFunction("alpha_S"))->GetAs(PDF::isr::hard_subprocess);
  p_alpha       = dynamic_cast<MODEL::Running_AlphaQED *>
    (model->GetScalarFunction("alpha_QED"));
  m_pdfnorm     = 1.;
  for (size_t i=0;i<2;i++) {
    p_pdf[i]      = isr->PDF(i);
    m_xmin[i]     = p_pdf[i]->XMin();
    m_xmax[i]     = p_pdf[i]->XMax();
    m_Q2min[i]    = p_pdf[i]->Q2Min();
    p_remnants[i] = isr->GetRemnant(i);
    if (p_remnants[i]->Flav()==Flavour(kf_photon))
      m_pdfnorm  *= 1./p_alpha->AqedThomson();
    m_resx[i]     = 1.;
  }
  ///////////////////////////////////////////////////////////////////////////
  // Initialize model parameters:
  // - pt_0, the IR regulator in the propagator and in the strong coupling
  // - pt_min, the IR cut-off for the 2->2 scatters
  // - Ecms, the cms energy of the hadron collision
  ///////////////////////////////////////////////////////////////////////////
  m_pt02        = sqr((*mipars)("pt_0"));
  m_ptmin2      = sqr((*mipars)("pt_min"));
  m_ecms        = rpa->gen.Ecms();
  m_Emin        = (*mipars)("E_min");
  m_S           = m_ecms*m_ecms;
  ///////////////////////////////////////////////////////////////////////////
  // Now check if we have processes to trigger on.
  // Initialize all 2->2 scatters and the integrator ...
  ///////////////////////////////////////////////////////////////////////////
  m_triggers = mipars->GetTriggerFlavs();
  InitializeAllProcesses();
  m_integrator.Initialize(isr);
  ///////////////////////////////////////////////////////////////////////////
  // ... and integrate away.
  ///////////////////////////////////////////////////////////////////////////
  UpdateS(m_S);
  ///////////////////////////////////////////////////////////////////////////
  // Mass scheme for the subsequent parton shower.
  ///////////////////////////////////////////////////////////////////////////
  m_massmode = 1;
  SetPSMasses();
  return true;
}

bool MI_Processes::InitializeAllProcesses() {
  ///////////////////////////////////////////////////////////////////////////
  // The following pure QCD processes should be included by default
  // - gg-initial states:  gg->gg, gg->qqb
  // - qq', qbqb', qqb'-initial states: qq'->qq' and friends
  // - qqb initial states: qqb -> qqb, qqb->gg
  // - qq, qbqb initial states: qq->qq, qbqb->qbqb
  // - gq, gqb initial states: gq->gq, gqb->gqb
  // - qg, qbg initial states: qg->qg, qbg->qbg
  // They are clustered according to their initial states to optimize
  // the calls to PDFs and to make sure we have to evaluate the |ME|^2
  // that depend on the partons only once
  ///////////////////////////////////////////////////////////////////////////
  m_groups.push_back(new MI_GG_Processes());
  m_groups.push_back(new MI_Q1Q2_Processes());
  m_groups.push_back(new MI_QQB_Processes());
  m_groups.push_back(new MI_QQ_Processes());
  m_groups.push_back(new MI_QG_Processes());

  ///////////////////////////////////////////////////////////////////////////
  // The following processes should depend on switches.  At the moment we
  // just add them without further ado.
  // - qg-initiated photon production
  // - qqbar-initiated photon production
  // We are missing di-photon production here:
  // - gg->gamma gamma and qqbar->gamma gamma
  ///////////////////////////////////////////////////////////////////////////
  //m_groups.push_back(new MI_QG_QGamma_Processes());
  //m_groups.push_back(new MI_QQ_GGamma_Processes());
  ///////////////////////////////////////////////////////////////////////////
  // We are missing the production of (heavy quarkonia) mesons MQQ in
  // - singlet production qqbar -> MQQ, gg -> MQQ, gq -> MQQ+q etc.
  // - octet production gg -> MQQ^(8)+g, qqbar->MQQ^(8)+g etc.
  MI_Parameters flags;
  if(flags["QuarkoniaOn"]==1) {
    std::cout<<"\33[031m"<<"Quarkonia added to MPI"<<"\033[0m"<<std::endl;
    m_groups.push_back(new MI_Quarkonium_Processes());
    m_massiveKinematics = true;
  }
  // We could also add production of gauge bosons:
  // - qqbar->Z, qqbar'->W
  // - gq->Zq, gq->Wq', etc.
  ///////////////////////////////////////////////////////////////////////////
  if (m_triggers.size()>0) FilterTriggerProcesses();
  SetPDFs();
  SetAlphaS();
  return true;
}

void MI_Processes::FilterTriggerProcesses() {
  for (list<MI_Process_Group * >::iterator git=m_groups.begin();
       git!=m_groups.end();git++)
    (*git)->FilterTriggerProcesses(m_triggers,&m_triggerprocs);
}


// double MI_Processes::operator()() {
//   ///////////////////////////////////////////////////////////////////////////
//   // Assuming the mandelstam parameters etc. have already been determined
//   // in the integrator, we can just call extract them.
//   ///////////////////////////////////////////////////////////////////////////
//   double shat = m_integrator.SHat();
//   double that = m_integrator.THat();
//   double uhat = m_integrator.UHat();
//   double x1   = m_integrator.X(0);
//   double x2   = m_integrator.X(1);
//   // std::cout<<"PT2: "<<m_pt2<<"\n";
//   // THROW(fatal_error,"MI_Processes::operator()");
//   return (*this)(m_integrator);
// }

double MI_Processes::
operator()() {
  m_pt2 = m_integrator.PT2();
  // std::cout<<"m_pt2 in operator: "<<m_pt2<<'\n';
  ///////////////////////////////////////////////////////////////////////////
  // Return the total parton-level scattering cross section, summed over all
  // contributing processes.
  // Note: This implicitly assumes that the PDFs have already been set.
  ///////////////////////////////////////////////////////////////////////////
  m_lastxs   = 0.;
  // std::cout<<"PT2 at the second step: "<<m_pt2<<"\n";
  // std::cout<<"X1: "<<x1<<" X2: "<<x2<<"\n";
  CalcScales(m_pt2);
  // double pt2 = (that*uhat/shat);
  m_integrator.GetKinematicsCache().clear();
  // std::cout<<"GOT HERE TO MI_PROCESS OPERATOR\n";
  // std::cout<<"POINTS: "<<m_integrator.GetPoints()[0]<<"\n";
  // if(IsMassiveKinematics()){
  // if (!m_integrator.MakeKinematics(m_pt2, m_S, 0., m_integrator.GetPoints())) {
    // return 0.;
  // }}
  double x1 = m_integrator.X(0);
  double x2 = m_integrator.X(1);
  if(!IsMassiveKinematics()) {
    if (x1<=m_xmin[0]/m_resx[0] || x1>=m_xmax[0] ||
      x2<=m_xmin[1]/m_resx[1] || x2>=m_xmax[1]) return 0.;
    CalcPDFs(x1,x2);}
  /////////////////////////////////////////////////////////////////////////
  // This is the sum over the matrix elements, grouped by parton content:
  // [x_1 f_i(x_1, mu^2) x_2 f(x_2, mu^2)]  [pi / shat^2] *
  //         {alpha_S, alpha alpha_S, alpha}^2 |M_ij(shat,that,uhat)|^2
  // where the couplings alpha reflect the string/eletromagnetic coupling
  // and the |M_{ij}|^2 are given by the operators of the underlying
  // XS_Base realised e.g. in QCD_Processes.C, and include colour factors.
  /////////////////////////////////////////////////////////////////////////
  for (auto mig : m_groups) {
    mig->SetScale(m_muR2);
    if(IsMassiveKinematics()) mig->SetPDFScale(m_muF2, m_Q2min);
    m_lastxs += (*mig)(m_pt2, m_S, m_integrator, m_integrator.GetPoints(), IsMassiveKinematics());
    // std::cout<<"Total cross section for the group: "<<m_lastxs<<'\n';
  }
  //  THROW(fatal_error,"Stopping here");
  // std::cout<<"Second time X1: "<<x1<<" X2: "<<x2<<"\n";
  // std::cout<<"FROM NORMAL: "<<m_lastxs<<'\n';
  return m_lastxs;
}

double MI_Processes::
operator()(const double & pt2,const std::array<double,2> & integrationPoints) {
  ///////////////////////////////////////////////////////////////////////////
  // Return the total parton-level scattering cross section, summed over all
  // contributing processes.  
  // Note: This implicitly assumes that the PDFs have already been set.
  ///////////////////////////////////////////////////////////////////////////
  m_lastxs   = 0.;
  CalcScales(pt2);
  double x1, x2;
  m_integrator.GetKinematicsCache().clear();
  if(!IsMassiveKinematics()){
    if (!m_integrator.MakeKinematics(pt2, m_S, 0., integrationPoints)) {
      return 0.;}
  
    x1 = m_integrator.X(0);
    x2 = m_integrator.X(1);
    if (x1<=m_xmin[0]/m_resx[0] || x1>=m_xmax[0] ||
        x2<=m_xmin[1]/m_resx[1] || x2>=m_xmax[1]){std::cout<<" oh oh \n"; return 0.;}
  }
  if(!IsMassiveKinematics()) CalcPDFs(x1,x2);
  /////////////////////////////////////////////////////////////////////////
  // This is the sum over the matrix elements, grouped by parton content:
  // [x_1 f_i(x_1, mu^2) x_2 f(x_2, mu^2)]  [pi / shat^2] *
  //         {alpha_S, alpha alpha_S, alpha}^2 |M_ij(shat,that,uhat)|^2
  // where the couplings alpha reflect the string/eletromagnetic coupling
  // and the |M_{ij}|^2 are given by the operators of the underlying
  // XS_Base realised e.g. in QCD_Processes.C, and include colour factors.
  /////////////////////////////////////////////////////////////////////////
  for (auto mig : m_groups) {
    mig->SetScale(m_muR2);
    if(IsMassiveKinematics())  mig->SetPDFScale(m_muF2, m_Q2min);
    m_lastxs += (*mig)(pt2, m_S, m_integrator, integrationPoints, IsMassiveKinematics());
  }
  return m_lastxs;
}

double MI_Processes::
Integrated() {
  m_pt2 = m_integrator.PT2();
  ///////////////////////////////////////////////////////////////////////////
  // Return the total parton-level scattering cross section, summed over all
  // contributing processes.  
  // Note: This implicitly assumes that the PDFs have already been set.
  ///////////////////////////////////////////////////////////////////////////
  m_lastxs   = 0.;
  double x1, x2;
  CalcScales(m_pt2);
  m_integrator.GetKinematicsCache().clear();
  if(!IsMassiveKinematics()){
  if (!m_integrator.MakeKinematics(m_pt2, m_S, 0., m_integrator.GetPoints())) {
    return 0.;
  }
  x1 = m_integrator.X(0);
  x2 = m_integrator.X(1);
  if (x1<=m_xmin[0]/m_resx[0] || x1>=m_xmax[0] ||
      x2<=m_xmin[1]/m_resx[1] || x2>=m_xmax[1]) return 0.;}
  if(!IsMassiveKinematics()) CalcPDFs(x1,x2);
  /////////////////////////////////////////////////////////////////////////
  // This is the sum over the matrix elements, grouped by parton content:
  // [x_1 f_i(x_1, mu^2) x_2 f(x_2, mu^2)]  [pi / shat^2] *
  //         {alpha_S, alpha alpha_S, alpha}^2 |M_ij(shat,that,uhat)|^2
  // where the couplings alpha reflect the string/eletromagnetic coupling
  // and the |M_{ij}|^2 are given by the operators of the underlying
  // XS_Base realised e.g. in QCD_Processes.C, and include colour factors.
  /////////////////////////////////////////////////////////////////////////
  for (auto mig : m_groups) {
    mig->SetScale(m_muR2);
    if(IsMassiveKinematics()) mig->SetPDFScale(m_muF2, m_Q2min);
    m_lastxs += (*mig).Integrated(m_pt2, m_S, m_integrator, m_integrator.GetPoints(), IsMassiveKinematics());
  }
  return m_lastxs;
}

int MI_Processes::FillHardScatterBlob(Blob *&  blob,const double & pt2veto) {
  ///////////////////////////////////////////////////////////////////////////
  // Selecting a process for the hard collision and, if allowed, returning
  // a new blob for the perturbative scatter, filled with scales and incoming
  // and outgoing particles.
  ///////////////////////////////////////////////////////////////////////////
  MI_Process * proc = SelectProcess();
  if (proc==nullptr) msg_Error()<<"Warning in "<<METHOD<<": no proc selected.\n";
  double maxmass = 0.;
  double firstpt2 = m_integrator.PT2();
  double masssquared = m_integrator.SHat() + m_integrator.THat() + m_integrator.UHat();
  // std::cout<<"1 Process: "<<proc->Name()<<" m^2 ?= s+t+u:  "<<sqr(maxmass)<<" ?="<<masssquared<<'\n';
  
  for(int i = 2; i < proc->m_masses.size(); i++)
    {
      if(proc->Flav(i).Mass()>maxmass) maxmass = proc->Flav(i).Mass();
    }
  if(!m_integrator.MakeKinematics(m_pt2, m_S, maxmass, m_integrator.GetPoints())) return 0;
  // std::cout<<"FILLHARDSCATTERBLOB PT2: "<<m_integrator.PT2()<<" Operator: "<<(*this)()<<'\n';
  masssquared = m_integrator.SHat() + m_integrator.THat() + m_integrator.UHat();
  // std::cout<<"2 Process: "<<proc->Name()<<" m^2 ?= s+t+u:  "<<sqr(maxmass)<<" ?="<<masssquared<<'\n';
 double secondpt2 = m_integrator.PT2();
 if(firstpt2 != secondpt2) THROW(fatal_error, "Wrong pt2");
  if (proc==nullptr ||
      !proc->MakeKinematics(&m_integrator,p_remnants) ||
      !proc->SetColours()) return 0;
  if (pt2veto>0. && m_integrator.PT2()>pt2veto) return -1;
  FillScatterBlob(blob,proc);
  return 1;
}

void MI_Processes::FillScatterBlob(Blob * blob,MI_Process * proc) {
  ///////////////////////////////////////////////////////////////////////////
  // Common blob filling for hard-scatter and trigger blobs: incoming and
  // outgoing particles, scales, type spec and PDF info.
  ///////////////////////////////////////////////////////////////////////////
  array<int,2> inflavs;
  Weights_Map wmap;
  MI_Parameters params;
  for (size_t i=0;i<2;i++) {
    Particle * part = proc->GetParticle(i);
    // std::cout << "FILL SCATTER: i=" << i
    //           << " KF=" << part->Flav()
    //           << " p=" << part->Momentum()
    //           << '\n';
    blob->AddToInParticles(part);
    inflavs[i] = (part->Flav().IsAnti() ? -1 : 1) * part->Flav().Kfcode();
  }
  for (size_t i=2;i<4;i++) {
    auto p = proc->GetParticle(i);
    blob->AddToOutParticles(p);
  }
  double enh = params.EFac(proc->Name());
  if (!IsZero(enh)) wmap["MPIEnhancement"] = 1./enh;
  blob->AddData("WeightsMap",new Blob_Data<Weights_Map>(wmap));
  blob->AddData("Renormalization_Scale",new Blob_Data<double>(m_muR2));
  blob->AddData("Factorization_Scale",new Blob_Data<double>(m_muF2));
  blob->AddData("Resummation_Scale",new Blob_Data<double>(Max(m_muR2,m_muF2)));
  blob->SetTypeSpec("AMISIC++ 1.1");
  PDF_Info info(inflavs[0],inflavs[1],
		m_integrator.X(0),m_integrator.X(1),
		m_muF2,m_muF2);
  blob->AddData("PDFInfo",new Blob_Data<PDF_Info>(info));
}

double MI_Processes::MakeTriggerBlob(ATOOLS::Blob *& blob) {
  ///////////////////////////////////////////////////////////////////////////
  // Select a "trigger" process for the biased min-bias generation from the
  // list of the available processes.
  // Generate the process kinematics and fill the (new) blob.
  ///////////////////////////////////////////////////////////////////////////
  MI_Process * proc;
  size_t trials = 0;
  double maxmass;
  do {
    proc = SelectTrigger();
    if(proc != nullptr){
      maxmass = 0.;
      for(int i = 2; i < proc->m_masses.size(); i++)
      {if(proc->Flav(i).Mass()>maxmass) maxmass = proc->Flav(i).Mass();}
    }
    if(trials++>(2*TrigSize())) return 0; //this is not exactly right because we choose the trigger by a weighted random distribution
  } while (proc==nullptr ||
     !m_integrator.MakeKinematics(m_pt2, m_S, maxmass, m_integrator.GetPoints()) ||
	   !proc->MakeKinematics(&m_integrator,p_remnants) ||
	   !proc->SetColours());
  // std::cout<<"exited the loop\n";
  blob = new Blob();
  blob->SetType(btp::Hard_Collision);
  blob->SetStatus(blob_status::needs_showers);
  blob->SetId();
  // std::cout<<"BlobID: "<<blob->Id()<<'\n';
  array<int,2> inflavs;
  FillScatterBlob(blob,proc);
  // std::cout<<"FilledScatterBlob\n";
  double fullUExs = (*this)();
  double wt;
  if(fullUExs==0) {
    std::cout<<"division by zero\n"; proc = nullptr; wt = 0.;}
  else wt = m_triggerxs/fullUExs;
  if(wt==0)std::cout<<"m_triggerxs: "<<m_triggerxs<<" proc: "<<proc->Name()<<'\n';
  // std::cout<<"WEIGHT: "<<wt<<'\n';
  return wt;
}

double MI_Processes::TotalCrossSection(const double & s,const bool & output) {
  ///////////////////////////////////////////////////////////////////////////
  // Calculate the hard cross section first, by iterating over the pt2 bins.
  // m_xshard is calculated as the total hard cross section at fixed s.
  // Effects from the matter overlap are implicitly integrated over as its
  // b-integration yields unity.
  ///////////////////////////////////////////////////////////////////////////
  m_integrator.SetPT2min(mipars->CalculatePTmin2(s));
  if (output) { msg_Info()<<"   "<<std::string(85,'-')<<"\n"; }
  m_xshard      = m_integrator(s,nullptr,0.);
  if (output) {
    msg_Info()
	      <<"   | "<<METHOD<<": xs_pert = "
	      <<std::setprecision(4)<<std::setw(10)
	      <<(m_xshard*rpa->Picobarn()/1.e9)<<" mb "
	      <<"+- "<<std::setprecision(3)<<std::setw(8)
	      <<(100.*m_integrator.Uncertainty()/m_xshard)
	      <<"%."<<std::string(12,' ')<<"|\n";
  }
  return m_xshard;
}

double MI_Processes::TotalCrossSection(const double & s,const bool & output,
                                       size_t ivar) {
  ///////////////////////////////////////////////////////////////////////////
  // Calculate the hard cross section with a specific PT_Min and PT_0 variation.
  ///////////////////////////////////////////////////////////////////////////
  double ptmin2_var = mipars->CalculatePTmin2(s, ivar);
  double pt02_var   = mipars->CalculatePT02(s, ivar);
  m_integrator.SetPT2min(ptmin2_var);
  for (list<MI_Process_Group *>::iterator mig = m_groups.begin();
       mig!=m_groups.end();mig++)  (*mig)->SetPT02(pt02_var);
  double xshard_var = m_integrator(s,nullptr,0.);
  if (output) {
    msg_Info()<<"   | "<<std::string(26,' ')<<"v"<<std::setw(4)<<ivar<<": xs_pert = "
              <<std::setprecision(4)<<std::setw(10)
              <<(xshard_var*rpa->Picobarn()/1.e9)<<" mb "
              <<"+- "<<std::setprecision(3)<<std::setw(8)
              <<(100.*m_integrator.Uncertainty()/xshard_var)
              <<"%."<<std::string(12,' ')<<"|\n";
  }
  m_integrator.SetPT2min(m_ptmin2);
  for (list<MI_Process_Group *>::iterator mig = m_groups.begin();
       mig!=m_groups.end();mig++)  (*mig)->SetPT02(m_pt02);
  return xshard_var;
}

void MI_Processes::
CalcScales(const double & shat,const double & that,const double & uhat) {
  ///////////////////////////////////////////////////////////////////////////
  // Scale choices - at the moment it is only pT
  ///////////////////////////////////////////////////////////////////////////
  double pt2 = that*uhat/shat;
  switch (m_muR_scheme) {
  case scale_scheme::PT_with_Raps:
    THROW(fatal_error,"Scale scheme PT_with_Raps not implemented yet!")
  case scale_scheme::PT:
  default:
    m_muR2 = m_muR_fac*(pt2 + m_pt02);
  }

  switch (m_muF_scheme) {
  case scale_scheme::PT_with_Raps:
    THROW(fatal_error,"Scale scheme PT_with_Raps not implemented yet!")
  case scale_scheme::PT:
  default:
    m_muF2 = m_muF_fac*pt2;
  }
}

void MI_Processes::
CalcScales(const double & pt2) {
  ///////////////////////////////////////////////////////////////////////////
  // Scale choices - at the moment it is only pT
  ///////////////////////////////////////////////////////////////////////////
  switch (m_muR_scheme) {
  case scale_scheme::PT_with_Raps:
    THROW(fatal_error,"Scale scheme PT_with_Raps not implemented yet!")
  case scale_scheme::PT:
  default:
    m_muR2 = m_muR_fac*(pt2 + m_pt02);
  }

  switch (m_muF_scheme) {
  case scale_scheme::PT_with_Raps:
    THROW(fatal_error,"Scale scheme PT_with_Raps not implemented yet!")
  case scale_scheme::PT:
  default:
    m_muF2 = m_muF_fac*pt2;
  }
}

void MI_Processes::CalcPDFs(const double & x1,const double & x2) {
  ///////////////////////////////////////////////////////////////////////////
  // Calculate both sets of PDFs at the relevant x and Q^2
  ///////////////////////////////////////////////////////////////////////////
  p_pdf[0]->Calculate(x1,Max(m_Q2min[0],m_muF2));
  p_pdf[1]->Calculate(x2,Max(m_Q2min[1],m_muF2));
}

void MI_Processes::SetAlphaS() {
  ///////////////////////////////////////////////////////////////////////////
  // The couplings for the process groups.
  ///////////////////////////////////////////////////////////////////////////
  for (list<MI_Process_Group *>::iterator mig = m_groups.begin();
       mig!=m_groups.end();mig++) {
    (*mig)->SetAlphaS(p_alphaS);
    (*mig)->SetAlpha(p_alpha);
  }
}

void MI_Processes::SetPDFs() {
  ///////////////////////////////////////////////////////////////////////////
  // The PDFs for the process groups.
  ///////////////////////////////////////////////////////////////////////////
  for (list<MI_Process_Group *>::iterator mig = m_groups.begin();
       mig!=m_groups.end();mig++)
    (*mig)->SetPDFs(p_pdf[0],p_pdf[1]);
}

MI_Process * MI_Processes::SelectProcess() {
  ///////////////////////////////////////////////////////////////////////////
  // Sum over all cross sections of all groups and select one of the groups.
  // Then select one of the processes within the group.
  ///////////////////////////////////////////////////////////////////////////
  double totalweighted_xs = 0;
  MI_Parameters params;
  bool enhanced = (params.GetEFac().size()==0)? 0 : 1;
  for(auto group : m_groups){
    if(enhanced){
      for(auto process : group->Processes()){
        totalweighted_xs += process->LastXS()*params.EFac(process->Name());
        // msg_Out()<<"Enhanced "<<process->Name()<<" by a factor of "<<params.EFac(process->Name())<<'\n';
        // std::cout<<"LastXS: "<<process->LastXS()<<'\n';
      }
    }
    else{
      totalweighted_xs += group->LastXS();
    }
  }
  double diff = totalweighted_xs * ran->Get();
  double gdiff;
  list<MI_Process_Group *>::iterator mig = m_groups.begin();
  while (mig!=m_groups.end()) {
    if(enhanced){
      gdiff = 0;
      for(auto process : (*mig)->Processes()){
        gdiff += process->LastXS()*params.EFac(process->Name());
      }
      diff -= gdiff;
      if(diff<0.) break;
      mig++;
    }
    else{
      diff -= (*mig)->LastXS();
      if (diff<0.) break;
      mig++;
    }
  }
  if (mig==m_groups.end()) mig--;
  return (*mig)->SelectProcess();
}

MI_Process * MI_Processes::SelectTrigger() {
  ///////////////////////////////////////////////////////////////////////////
  // Sum over all cross sections of all groups and select one of the groups.
  // Then select one of the processes within the group.
  ///////////////////////////////////////////////////////////////////////////
  m_triggerxs = 0.;
  for (auto tpi : m_triggerprocs) m_triggerxs += tpi->LastXS();
  double disc = 0.9999999999 * m_triggerxs * ran->Get();
  for (auto tpi : m_triggerprocs) {
    disc -= tpi->LastXS();
    if (disc<0.) return tpi;
  }
  return (nullptr);
}

void MI_Processes::UpdateS(const double & s) {
  ///////////////////////////////////////////////////////////////////////////
  // Update c.m. energy for variable centre-of-mass energies:
  // relevant for processes involving EPA photons etc..
  // Recalculate the non-diffractive and other cross sections
  ///////////////////////////////////////////////////////////////////////////
  m_S      = s;
  m_ecms   = sqrt(m_S);
  m_pt02   = mipars->CalculatePT02(m_S);
  m_ptmin2 = mipars->CalculatePTmin2(m_S);
  m_ptmin  = sqrt(m_ptmin2);
  m_integrator.SetPT2min(m_ptmin2);
  (*p_xsecs)(m_S);
  ///////////////////////////////////////////////////////////////////////////
  // need to upate pt02 and ptmin2 for new s as well.
  ///////////////////////////////////////////////////////////////////////////
  for (list<MI_Process_Group *>::iterator mig = m_groups.begin();
       mig!=m_groups.end();mig++)  (*mig)->SetPT02(m_pt02);
}
