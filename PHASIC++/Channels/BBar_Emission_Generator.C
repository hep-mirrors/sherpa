#include "PHASIC++/Channels/BBar_Emission_Generator.H"

#include "PHASIC++/Channels/CS_Dipoles.H"
#include "PHASIC++/Main/Process_Integrator.H"
#include "PHASIC++/Main/Phase_Space_Handler.H"
#include "ATOOLS/Org/Integration_Info.H"
#include "ATOOLS/Phys/NLO_Subevt.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Shell_Tools.H"
#include "ATOOLS/Org/Data_Reader.H"
#include "ATOOLS/Org/Data_Writer.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "PHASIC++/Channels/Vegas.H"
#include "ATOOLS/Org/My_MPI.H"

using namespace ATOOLS;
using namespace PHASIC;

const size_t s_noptmin(10);

BBar_Emission_Generator::BBar_Emission_Generator():
  p_active(NULL), m_opt(5), m_weight(0.0)
{
  auto& s = Settings::GetMainSettings();
  m_omode = s["EEG"]["OMODE"].SetDefault(2).Get<size_t>();
  m_opt   = s["EEG"]["OSTEP"].SetDefault(5).Get<size_t>();
  m_Q2min = s["EEG"]["Q2MIN"].SetDefault(1e-6).Get<double>();
  m_amin  = s["DIPOLES"]["AMIN"].Get<double>();
}

BBar_Emission_Generator::~BBar_Emission_Generator()
{
  for (size_t i(0);i<m_dipoles.size();++i) delete m_dipoles[i];
}

Process_Base *BBar_Emission_Generator::FindBorn
(Process_Base *const bviproc,const NLO_subevt *const sub) const
{
  const Flavour_Vector cfl(sub->p_fl,&sub->p_fl[sub->m_n]);
  Process_Base *bproc(NULL);
  for (size_t i(0);i<bviproc->Size();++i) {
    if ((*bviproc)[i]->Flavours()==cfl) {
      if (bproc) THROW(fatal_error,"Doubled Born process");
      bproc=(*bviproc)[i];
    }
  }
  return bproc;
}

bool BBar_Emission_Generator::AddDipole
(Process_Base *const bviproc,CS_Dipole *const dip)
{
  Process_Base *sproc
    (static_cast<Process_Base*>(dip->GetSubEvt()->p_proc));
  Process_Base *bproc(FindBorn(bviproc,dip->GetSubEvt()));
  if (bproc==NULL)
    THROW(fatal_error,
	  "Missing Born process for '"+sproc->Name()+"'");
  for (size_t i(0);i<m_dipoles.size();++i)
    if (dip->IsMapped(m_dipoles[i])) {
      m_pmap[m_dipoles[i]][bproc].push_back(sproc);
      delete dip;
      return false;
    }
  dip->InitVegas("");
  dip->SetAMin(m_amin);
  dip->SetQ2Min(m_Q2min);
  m_dipoles.push_back(dip);
  m_pmap[dip][bproc].push_back(sproc);
  return true;
}

bool BBar_Emission_Generator::InitDipoles
(Process_Base *const bviproc,Process_Base *const sproc,
 Phase_Space_Handler *const psh)
{
  DEBUG_FUNC("");
  m_nin=sproc->NIn();
  for (size_t i(0);i<sproc->Size();++i) {
    NLO_subevtlist *subs((*sproc)[i]->GetSubevtList());
    for (size_t j(0);j<subs->size()-1;++j) {
      NLO_subevt *sub((*subs)[j]);
      // skip QED dipoles that don't have an underlying Born
      if (sub->m_stype==sbt::qed && FindBorn(bviproc,sub)==NULL) {
        msg_Debugging()<<"Skipping QED dipole for "<<sproc->Name()<<", no underlying Born found\n";
        continue;
      }
      if (sub->m_i<m_nin) {
        if (sub->m_k<m_nin) AddDipole(bviproc,new II_Dipole(sub,psh));
        else AddDipole(bviproc,new IF_Dipole(sub,psh));
      }
      else {
        if (sub->m_k<m_nin) AddDipole(bviproc,new FI_Dipole(sub,psh));
        else AddDipole(bviproc,new FF_Dipole(sub,psh));
      }
    }
  }
  for (size_t i(0);i<m_dipoles.size();++i)
    m_dipoles[i]->SetAlpha(1.0/m_dipoles.size());
  if (msg_LevelIsDebugging()) {
    for (size_t i(0);i<m_dipoles.size();++i) {
      msg_Debugging()<<*m_dipoles[i]<<std::endl;
      msg_Indent();
      const std::map<Process_Base*,Process_Vector>
	&pmap(m_pmap[m_dipoles[i]]);
      for (std::map<Process_Base*,Process_Vector>::const_iterator
	     pit(pmap.begin());pit!=pmap.end();++pit) {
	msg_Debugging()<<pit->first->Name()<<" {\n";
	for (size_t j(0);j<pit->second.size();++j)
	  msg_Debugging()<<"  "<<pit->second[j]->Name()<<"\n";
	msg_Debugging()<<"}\n";
      }
    }
  }
  for (size_t i(0);i<bviproc->Size();++i)
    for (std::map<CS_Dipole*,std::map<Process_Base*,Process_Vector> >::
	   iterator pit(m_pmap.begin());pit!=m_pmap.end();++pit)
      if (pit->second.find((*bviproc)[i])==pit->second.end()) {
	msg_Debugging()<<"Add process "<<(*bviproc)[i]->Name()
		       <<" in dipole "<<pit->first->Id()<<"\n";
	pit->second[(*bviproc)[i]]=Process_Vector();
      }
  return true;
}

Dipole_Params BBar_Emission_Generator::Active
(Process_Base *const bviproc) const
{
  if (p_active==NULL) return Dipole_Params();
  return Dipole_Params(p_active,m_pmap.find(p_active)
		       ->second.find(bviproc)->second,
		       &m_p,m_weight);
}

void BBar_Emission_Generator::SetPoint(ATOOLS::NLO_subevt *sub)
{
  DEBUG_FUNC(sub);
  p_active=NULL;
  m_p.resize(sub->m_n);
  for (size_t i(0);i<sub->m_n;++i) m_p[i]=sub->p_mom[i];
  msg_Debugging()<<"Set point ("<<sub->m_ijt<<","<<sub->m_kt<<")->("
		 <<sub->m_i<<","<<sub->m_j<<","<<sub->m_k<<") {\n";
  for (size_t j(0);j<m_p.size();++j)
    msg_Debugging()<<"  "<<m_p[j]<<"\n";
  msg_Debugging()<<"}\n";
  for (size_t i(0);i<m_dipoles.size();++i)
    if (IDip_ID(*m_dipoles[i]->GetSubEvt())==IDip_ID(*sub) &&
	DDip_ID(*m_dipoles[i]->GetSubEvt())==DDip_ID(*sub)) {
      p_active=m_dipoles[i];
      break;
    }
  if (p_active==NULL) THROW(fatal_error,"Internal error");
  m_weight=sub->m_result;
  msg_Debugging()<<"selected "<<p_active->Id()<<"\n";
  msg_Debugging()<<"w = "<<m_weight<<"\n";
}

bool BBar_Emission_Generator::GeneratePoint
(const Vec4D_Vector &p,Cut_Data *const cuts)
{
  DEBUG_FUNC("");
  m_p.clear();
  p_active=NULL;
  double rns[4];
  for (size_t i(0);i<4;++i) rns[i]=ran->Get();
  msg_Debugging()<<"in EEG: ";
  msg_Debugging()<<"#1 = "<<rns[1]<<", #2 = "<<rns[2]
                 <<", #3 = "<<rns[3]<<"\n";
  msg_Debugging()<<"Born point {\n";
  for (size_t j(0);j<p.size();++j)
    msg_Debugging()<<"  "<<p[j]<<"\n";
  msg_Debugging()<<"}\n";
  double asum(0.0);
  CSDipole_Vector cdips;
  for (size_t i(0);i<m_dipoles.size();++i) {
    if (!m_dipoles[i]->ValidPoint(p)) {
      msg_Debugging()<<"invalid for "<<m_dipoles[i]->Id()<<"\n";
      continue;
    }
    cdips.push_back(m_dipoles[i]);
    asum+=cdips.back()->Alpha(1);
  }
  if (cdips.empty()) return false;
  double disc(rns[0]*asum), psum(0.0);
  for (size_t i(0);i<cdips.size();++i)
    if ((psum+=cdips[i]->Alpha(1))>=disc) {
      p_active=cdips[i];
      break;
    }
  if (p_active==NULL) THROW(fatal_error,"Internal error");
  msg_Debugging()<<"selected "<<p_active->Id()<<"\n";
  m_p=p_active->GeneratePoint(p,cuts,&rns[1]);
  return true;
}

bool BBar_Emission_Generator::GenerateWeight
(Cut_Data *const cuts,bool activeonly)
{
  DEBUG_FUNC("");
  if (p_active==NULL) {
    msg_Debugging()<<"Invalid Born\n";
    return false;
  }
  msg_Debugging()<<"Dipole "<<p_active->Id()<<" {\n";
  double wgt(p_active->GenerateWeight(m_p,cuts));
  msg_Debugging()<<"} -> w = "<<wgt
		 <<" ( a = "<<p_active->Alpha(1)<<" )\n";
  double asum(0.0);
  for (size_t i(0);i<m_dipoles.size();++i)
    if (m_dipoles[i]->On()) asum+=m_dipoles[i]->Alpha(1);
  m_weight=wgt?wgt*asum/p_active->Alpha(1):0.0;
  return true;
}

void BBar_Emission_Generator::AddPoint(const double &value)
{
  if (p_active==NULL) return;
  double rssum(0.0);
  const std::map<Process_Base*,Process_Vector> &procs(m_pmap[p_active]);
  for (std::map<Process_Base*,Process_Vector>::const_iterator
	 pit(procs.begin());pit!=procs.end();++pit)
    for (Process_Vector::const_iterator spit(pit->second.begin());
	 spit!=pit->second.end();++spit) rssum-=(*spit)->Last()*m_weight;
  p_active->AddPoint(value*rssum,m_weight,1);
  for (size_t i(0);i<m_dipoles.size();++i)
    if (m_dipoles[i]!=p_active)
      m_dipoles[i]->AddPoint(0.0,m_weight,0);
}

void BBar_Emission_Generator::Optimize()
{
  msg_Tracking()<<"Optimize EEG ("<<m_opt<<") {\n";
  size_t off(0);
  {
    msg_Indent();
    bool aopt(true);
    double csum(0.0), wmean(0.0), nc(0.0);
    for (size_t i(0);i<m_dipoles.size();++i)
      if (m_dipoles[i]->N()<s_noptmin) {
	aopt=false;
	msg_Tracking()<<"Too few points in channel "<<i
		      <<" ( "<<m_dipoles[i]->N()<<" vs. "<<s_noptmin
		      <<" ).\nSkip \\alpha optimization in this step.\n";
	break;
      }
    for (size_t i(0);i<m_dipoles.size();++i) {
      CS_Dipole *v(m_dipoles[i]);
      msg_Debugging()<<v->Id()<<" : alpha = "<<v->Alpha()<<std::endl;
      if (v->Alpha()<=0.0) ++off;
      else {
	if (m_opt==1 && (m_omode&2)) v->Optimize();
	if ((m_omode&1) && aopt) {
	  v->SetOldAlpha(v->Alpha());
  	  v->SetAlpha(v->Alpha()*sqrt(dabs(v->Mean())));
	  csum+=v->Alpha();
	  wmean+=dabs(v->Mean());
	  ++nc;
	}
      }
    }
    wmean/=nc;
    if (aopt) {
    msg_Tracking()<<std::string(116,'-')<<"\n";
    for (size_t i(0);i<m_dipoles.size();++i) {
      CS_Dipole *v(m_dipoles[i]);
      if (v->Alpha()>0.0) {
 	if (nc>0.0) v->SetAlpha(v->Alpha()/csum);
	double dev(int((v->Alpha()/v->OldAlpha()-1.0)*10000)/100.0);
	double re(int(v->Sigma()/v->Mean()*10000)/100.0);
	if (v->N()<2) re=100.0;
	if (v->Alpha()) {
	msg_Tracking()<<std::left<<std::setw(14)<<v->Id()
		      <<": n = "<<std::right<<std::setw(5)
		      <<v->N()<<"  w' = "<<std::setw(15)
		      <<(nc>0.0?v->Mean()/wmean:v->Mean())
		      <<" +- "<<std::setw(6)<<re
		      <<" %  =>  a = "<<std::setw(15)<<v->OldAlpha()
		      <<" -> "<<std::setw(15)<<v->Alpha()
		      <<" ( "<<std::setw(6)<<std::right
		      <<dev<<std::left<<" % )\n";
	}
 	v->Reset();
      }
    }
    msg_Tracking()<<std::string(116,'-')<<"\n";
    }
  }
  msg_Tracking()<<"}";
  if (off) msg_Tracking()<<" "<<off<<" channels off";
  msg_Tracking()<<"\n";
  if (m_opt>1) --m_opt;
}

void BBar_Emission_Generator::EndOptimize()
{
  for (size_t i(0);i<m_dipoles.size();++i)
    m_dipoles[i]->EndOptimize();
  m_opt=0;
}

void BBar_Emission_Generator::MPISync()
{
#ifdef USING__MPI
  std::vector<double> sv;
  for (size_t i(0), j(0);i<m_dipoles.size();++i)
    m_dipoles[i]->MPICollect(sv,j);
  if (mpi->Size())
    mpi->Allreduce(sv.data(),sv.size(),MPI_DOUBLE,MPI_SUM);
  for (size_t i(0), j(0);i<m_dipoles.size();++i)
    m_dipoles[i]->MPIReturn(sv,j);
#endif
  for (size_t i(0);i<m_dipoles.size();++i)
    m_dipoles[i]->MPISync();
}

void BBar_Emission_Generator::WriteOut(std::string pid)
{
  MakeDir(pid,false);
  pid+="_CS";
  std::vector<std::vector<std::string> > pvds(m_dipoles.size());
  for (size_t i(0);i<m_dipoles.size();++i)
    m_dipoles[i]->WriteOut(pid,pvds[i]);
  pvds.push_back(std::vector<std::string>(1,ToString(m_opt)));
  Data_Writer writer;
  writer.SetOutputPath(pid);
  writer.SetOutputFile("_EEG_PV");
  writer.MatrixToFile(pvds);
}

bool BBar_Emission_Generator::ReadIn(std::string pid)
{
  pid+="_CS";
  Data_Reader reader;
  reader.SetInputPath(pid);
  reader.SetInputFile("_EEG_PV");
  std::vector<std::vector<std::string> > pvds;
  if (!reader.MatrixFromFile(pvds)) return false;
  if (m_dipoles.size()>pvds.size()-1)
    THROW(fatal_error,"Corrupted input file");
  for (size_t i(0);i<m_dipoles.size();++i)
    m_dipoles[i]->ReadIn(pid,pvds[i]);
  if (pvds.back().size()!=1)
    THROW(fatal_error,"Corrupted input file");
  m_opt=ToType<int>(pvds.back().front());
  return true;
}

void BBar_Emission_Generator::Print()
{
  msg_Tracking()<<"EEG with "<<m_dipoles.size()<<" dipoles\n";
  for (size_t i(0);i<m_dipoles.size();++i) {
    msg_Tracking()<<"  "<<m_dipoles[i]->Id()<<" : "
		  <<m_dipoles[i]->Alpha()<<"\n";
  }
  msg_Tracking()<<"----------------------------------------------\n";
}

namespace PHASIC
{
  std::ostream &operator<<(std::ostream &ostr,const Dipole_Params &dp)
  {
    ostr<<*dp.p_dip<<"\n";
    for (size_t i(0);i<dp.m_procs.size();++i)
      ostr<<"  "<<dp.m_procs[i]->Name()<<"\n";
    for (size_t i(0);i<(dp.p_p?dp.p_p->size():0);++i)
      ostr<<"  "<<(*dp.p_p)[i]<<"\n";
    ostr<<"-> "<<dp.m_weight<<"\n";
    return ostr;
  }
}

