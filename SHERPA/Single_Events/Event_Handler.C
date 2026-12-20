#include "SHERPA/Single_Events/Event_Handler.H"
#include "SHERPA/Main/Filter.H"
#include "ATOOLS/Org/CXXFLAGS.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/My_Limits.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/My_MPI.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Org/RUsage.H"
#include "SHERPA/Single_Events/Signal_Processes.H"

#include <signal.h>
#include <unistd.h>
#include <algorithm>

#include <cassert>
#include <cmath>
#include <sstream>

using namespace SHERPA;
using namespace ATOOLS;

static int s_retrymax(100);

Event_Handler::Event_Handler():
  m_lastparticlecounter(0), m_lastblobcounter(0),
  m_n(0), m_mn(0), m_addn(0), m_maxweight(0.0),
  m_wgtmapsum{0.0}, m_wgtmapsumsqr{0.0},
  m_mwgtmapsum{0.0}, m_mwgtmapsumsqr{0.0},
  m_rewsum{0.0}, m_rewsumsqr{0.0},
  m_mrewsum{0.0}, m_mrewsumsqr{0.0},
  p_filter(NULL), p_variations(NULL)
{
  p_phases  = new Phase_List;
  Settings& s = Settings::GetMainSettings();
  m_checkweight = s["CHECK_WEIGHT"].SetDefault(0).Get<int>();
  m_varstats = s["VARIATION_STATISTICS"].SetDefault("Ratio").Get<std::string>();
  if (m_varstats!="Ratio" && m_varstats!="Total" && m_varstats!="None")
    THROW(fatal_error,"Unknown VARIATION_STATISTICS '"+m_varstats+"'.");
  m_decayer = s["DECAYER"].SetDefault(kf_none).Get<int>();
  m_checkmassshell = s["CHECK_MASS_SHELL"].SetDefault(1).Get<int>();
  m_lastrss=0;
  s_objects.push_back(this);
}

Event_Handler::~Event_Handler()
{
  Reset();
  m_blobs.Clear();
  EmptyEventPhases();

  if (p_phases)   { delete p_phases;   p_phases   = NULL; }
}

// Why a final-state particle is not on its mass shell; empty if it is.
// - non-finite momentum;
// - spacelike, p^2 < -tol: never physical; with pT ~ 0 it also means
//   E < |pz|, i.e. a NaN rapidity in analyses;
// - particles with negligible width: p^2 neither at the hadron nor at the
//   pole mass squared; p^2 = 0 is accepted only for particles that are
//   massless in the matrix element or the shower (not massive), e.g. the
//   scattered lepton in DIS or light quarks.
// Broad resonances are not checked for their mass.
// tol = 1e-11 E^2 + 1e-14 Emax^2 covers the rounding of E^2-|p|^2 after
// boosts. Emax is the largest energy of the production blob: a particle
// carries the rounding of the frames it was boosted through, which is set
// by the energy of the whole blob, not by its own. Partons from the shower
// reach 5 eps Emax^2 (eps = 2.2e-16, Emax up to 6.5 TeV), soft photons from
// B* -> B gamma 1e-14 GeV^2; the tolerance is 45 eps Emax^2. The bugs this
// check found are at 2e3 eps Emax^2 and above, except for LEP ISR remnant
// photons, whose deviation goes continuously to 0 for soft photons.
std::string Event_Handler::MassShellProblem(const Particle *part,
                                            const double &emax) const
{
  const Vec4D &mom(part->Momentum());
  for (size_t i(0);i<4;++i)
    if (!std::isfinite(mom[i])) return "non-finite momentum";
  const Flavour &fl(part->Flav());
  const double p2(mom.Abs2()), m2(sqr(fl.HadMass()));
  const double tol(1.0e-11*sqr(mom[0])+1.0e-14*sqr(emax));
  if (p2<-tol) return "spacelike";
  if (fl.Width()>1.0e-6*fl.HadMass()) return "";
  if (std::abs(p2-m2)<=tol || std::abs(p2-sqr(fl.Mass(true)))<=tol ||
      (!fl.IsMassive() && std::abs(p2)<=tol)) return "";
  return "off shell";
}

// CHECK_MASS_SHELL, in all event types: false if the event is to be
// rejected (mode 2)
bool Event_Handler::MassShellCheck()
{
  if (!m_checkmassshell || FinalStateOnMassShell()) return true;
  if (m_checkmassshell<2) return true;
  msg_Error()<<METHOD<<"(): "
             <<"Final state not on its mass shell. Rejecting event.\n";
  return false;
}

bool Event_Handler::FinalStateOnMassShell()
{
  bool ok(true);
  for (Blob *blob : m_blobs) {
    // the tolerance grows with Emax: compute Emax only for a blob with a
    // particle that fails without it
    double emax(-1.0);
    for (int i(0);i<blob->NOutP();++i) {
      Particle *part(blob->OutParticle(i));
      // final state as in the HepMC output: no decay blob, no documentation
      // line (SP:ADD_DOC); not part_status::active, because the scattered
      // lepton of a photon flux and the proton of a Pomeron flux are
      // 'decayed' without a decay blob
      if (part->DecayBlob()!=NULL ||
          part->Status()==part_status::documentation) continue;
      std::string problem(MassShellProblem(part,0.0));
      if (problem.empty()) continue;
      if (emax<0.0) {
        emax=0.0;
        for (int j(0);j<blob->NInP();++j)
          emax=std::max(emax,blob->InParticle(j)->Momentum()[0]);
        for (int j(0);j<blob->NOutP();++j)
          emax=std::max(emax,blob->OutParticle(j)->Momentum()[0]);
      }
      problem=MassShellProblem(part,emax);
      if (problem.empty()) continue;
      ok=false;
      std::ostringstream typestr;
      typestr<<blob->Type();
      std::string type(typestr.str());
      type.erase(type.find_last_not_of(' ')+1);
      if (++m_massshellfails[type]<=5) {
        std::ostringstream mom;
        mom.precision(12);
        mom<<part->Momentum()<<" (p^2 = "<<part->Momentum().Abs2()
           <<", m = "<<part->Flav().HadMass()<<")";
        msg_Error()<<"Event_Handler: "<<problem<<" final-state "
                   <<part->Flav()<<" "<<mom.str()<<" from "<<type<<" ["
                   <<blob->ShortProcessName()<<"] ("
                   <<m_massshellfails[type]<<")\n";
      }
    }
  }
  return ok;
}

void Event_Handler::AddEventPhase(Event_Phase_Handler * phase)
{
  eph::code type   = phase->Type();
  std::string name = phase->Name();
  for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit) {
    if ((type==(*pit)->Type()) && (name==(*pit)->Name())) {
      msg_Info()<<"WARNING in Event_Handler::AddEventPhase"
		<<"("<<type<<":"<<name<<") "
		<<"already included."<<std::endl;
      return;
    }
  }
  msg_Tracking()<<"Event_Handler::AddEventPhase"
		<<"("<<type<<":"<<name<<")."<<std::endl;
  p_phases->push_back(phase);
}

void Event_Handler::EmptyEventPhases()
{
  if (p_phases) {
    while (!p_phases->empty()) {
      delete p_phases->back();
      p_phases->pop_back();
    }
  }
}

void Event_Handler::PrintGenericEventStructure()
{
  if (!msg_LevelIsInfo()) return;

  MyStrStream line;
  line << om::bold << om::green
                    << "SHERPA generates events with the following structure:"
                    << om::reset;
  msg_Info() << Frame_Header{}
             << Frame_Line{line.str()};
  line.str("");
  line << std::left << std::setw(24) << "Event generation"
       << "  " << std::left << std::setw(42);
  switch (ToType<size_t>(rpa->gen.Variable("EVENT_GENERATION_MODE"))) {
  case 0:
    line<<"Weighted";
    break;
  case 1:
    line<<"Unweighted";
    break;
  case 2:
    line<<"Partially unweighted";
    break;
  default:
    line<<"Unknown";
    break;
  }
  msg_Info()<<Frame_Line{line.str()};

  for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit) {
    line.str("");
    line << std::left << std::setw(24) << (*pit)->Type() << "  " << std::left
         << std::setw(42) << (*pit)->Name();
    msg_Info() << Frame_Line{line.str()};
  }
  if (p_variations && !p_variations->GetParametersVector()->empty()) {
    line.str("");
    line << std::left << std::setw(24) << "Reweighting"
         << "  " << std::left << std::setw(42)
         << (ToString<size_t>(p_variations->GetParametersVector()->size()) +
             " variations");
    msg_Info() << Frame_Line{line.str()};
  }

  msg_Info() << Frame_Footer{};
}

void Event_Handler::Reset()
{
  m_sblobs.Clear();
  for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit)
    (*pit)->CleanUp();
  m_blobs.Clear();
  if (Particle::Counter()>m_lastparticlecounter ||
      Blob::Counter()>m_lastblobcounter) {
    msg_Error()<<METHOD<<"(): "<<Particle::Counter()
               <<" particles and "<<Blob::Counter()
               <<" blobs undeleted. Continuing.\n";
    m_lastparticlecounter=Particle::Counter();
    m_lastblobcounter=Blob::Counter();
  }
  Blob::Reset();
  Particle::Reset();
  Flow::ResetCounter();
}

void Event_Handler::ResetNonPerturbativePhases()
{
  for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit) {
    if ((*pit)->Type()==eph::Hadronization) {
      // mode 1: the event is retried from the parton shower
      (*pit)->CleanUp(1);
    }
  }
}

bool Event_Handler::GenerateEvent(eventtype::code mode)
{
  DEBUG_FUNC(rpa->gen.NumberOfGeneratedEvents());
  ATOOLS::ran->SaveStatus();
  if (m_checkweight&4 && rpa->gen.NumberOfGeneratedEvents()==0)
    WriteRNGStatus("random","");
  if (!rpa->gen.CheckTime()) {
    msg_Error()<<ATOOLS::om::bold
                     <<"\n\nEvent_Handler::GenerateEvent("<<mode<<"): "
                     <<ATOOLS::om::reset<<ATOOLS::om::red
                     <<"Timeout. Interrupt event generation."
                     <<ATOOLS::om::reset<<std::endl;
    kill(getpid(),SIGINT);
  }
  switch (mode) {
  case eventtype::StandardPerturbative:
  case eventtype::EventReader:
    return GenerateStandardPerturbativeEvent(mode);
  case eventtype::MinimumBias:
    return GenerateMinimumBiasEvent(mode);
  case eventtype::HadronDecay:
    return GenerateHadronDecayEvent(mode);
  }
  return false;
}

void Event_Handler::InitialiseSeedBlob(ATOOLS::btp::code type,
				       ATOOLS::blob_status::code status) {
  p_signal=new Blob();
  p_signal->SetType(type);
  p_signal->SetId();
  p_signal->SetStatus(status);
  p_signal->AddData("Trials",new Blob_Data<double>(0));
  p_signal->AddData("WeightsMap",new Blob_Data<Weights_Map>({}));
  p_signal->AddData("Weight_Norm",new Blob_Data<double>(1.));
  m_blobs.push_back(p_signal);
}

bool Event_Handler::AnalyseEvent() {
  for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit) {
    if ((*pit)->Type()==eph::Analysis) {
      switch ((*pit)->Treat(&m_blobs)) {
      case Return_Value::Nothing :
	break;
      case Return_Value::Success :
        Return_Value::IncCall((*pit)->Name());
	break;
      case Return_Value::Error :
        Return_Value::IncCall((*pit)->Name());
        Return_Value::IncError((*pit)->Name());
        return false;
      case Return_Value::New_Event :
	{
	  double trials=(*p_signal)["Trials"]->Get<double>();
	  const auto& lastwgtmap = (*p_signal)["WeightsMap"]->Get<Weights_Map>();
	  m_n -= trials;
	  m_addn = trials;
	  m_wgtmapsum -= lastwgtmap;
	  m_wgtmapsumsqr -= lastwgtmap*lastwgtmap;
	  AddReweightingFactors(lastwgtmap, true);
	  Return_Value::IncCall((*pit)->Name());
	  Return_Value::IncNewEvent((*pit)->Name());
	  Reset();
	  return false;
	}
      default:
	msg_Error()<<"Error in "<<METHOD<<":\n"
		   <<"  Unknown return value for 'Treat',\n"
		   <<"  Will continue and hope for the best.\n";
	return false;
      }
    }
  }
  return true;
}

int Event_Handler::IterateEventPhases(eventtype::code & mode) {
  Phase_Iterator pit=p_phases->begin();
  int retry = 0;
  bool hardps = true, filter = p_filter!=NULL;
  do {
    if ((*pit)->Type()==eph::Analysis || (*pit)->Type()==eph::Userhook) {
      ++pit;
      continue;
    }
    if ((*pit)->Type()==eph::Hadronization && filter) {
      msg_Debugging()<<"Filter kicks in now: "<<m_blobs.back()->Type()<<".\n";
      if ((*p_filter)(&m_blobs)) {
	msg_Debugging()<<METHOD<<": filters accepts event.\n";
	filter = false;
      }
      else {
	msg_Debugging()<<METHOD<<": filter rejects event.\n";
	Return_Value::IncNewEvent("Filter");
	if (p_signal) m_addn+=(*p_signal)["Trials"]->Get<double>();
	Reset();
	return 2;
      }
    }
    DEBUG_INFO("Treating "<<(*pit)->Name());
    Return_Value::code rv((*pit)->Treat(&m_blobs));
    if (rv!=Return_Value::Nothing)
      msg_Tracking()<<METHOD<<"(): run '"<<(*pit)->Name()<<"' -> "
                    <<rv<<std::endl;
      msg_Debugging()<<" -> "<<rv<<" ("<<m_blobs.size()<<" blobs)"<<std::endl;
    switch (rv) {
    case Return_Value::Success :
      if (mode==eventtype::StandardPerturbative &&
	  (*pit)->Name().find("Jet_Evolution")==0 && hardps) {
	m_sblobs.Clear();
	m_sblobs=m_blobs.Copy();
	hardps=false;
      }
      Return_Value::IncCall((*pit)->Name());
      msg_Debugging()<<m_blobs;
      pit=p_phases->begin();
      break;
    case Return_Value::Nothing :
      ++pit;
      break;
    case Return_Value::Retry_Phase :
      Return_Value::IncCall((*pit)->Name());
      Return_Value::IncRetryPhase((*pit)->Name());
      break;
    case Return_Value::Retry_Event :
      if (retry <= s_retrymax) {
        retry++;
        Return_Value::IncCall((*pit)->Name());
        Return_Value::IncRetryEvent((*pit)->Name());
        ResetNonPerturbativePhases();
	if (mode==eventtype::StandardPerturbative) {
	  m_blobs.Clear();
	  m_blobs=m_sblobs.Copy();
	  p_signal=m_blobs.FindFirst(btp::Signal_Process);
	  if (p_signal) {
	    pit=p_phases->begin();
	    break;
	  }
	}
      }
      else {
	msg_Error()<<METHOD<<"(): No success after "<<s_retrymax
		   <<" trials. Request new event.\n";
      }
    case Return_Value::New_Event :
      Return_Value::IncCall((*pit)->Name());
      Return_Value::IncNewEvent((*pit)->Name());
      if (p_signal) m_addn+=(*p_signal)["Trials"]->Get<double>();
      Reset();
      return 2;
    case Return_Value::Error :
      if (rpa->gen.NumberOfEvents()==
	  rpa->gen.NumberOfGeneratedEvents()) return 0;
      Return_Value::IncCall((*pit)->Name());
      Return_Value::IncError((*pit)->Name());
      return 3;
    default:
      THROW(fatal_error,"Invalid return value");
    }
  } while (pit!=p_phases->end());
  msg_Tracking()<<METHOD<<": Event phases ended normally.\n";

  msg_Tracking()<<METHOD<<": Running user hooks now.\n";
  for (size_t i=0; i<p_phases->size(); ++i) {
    Event_Phase_Handler* phase=(*p_phases)[i];
    if (phase->Type()!=eph::Userhook) continue;

    Return_Value::code rv(phase->Treat(&m_blobs));
    if (rv!=Return_Value::Nothing)
      msg_Tracking()<<METHOD<<"(): ran '"<<phase->Name()<<"' -> "
		    <<rv<<std::endl;
    switch (rv) {
    case Return_Value::Success :
      Return_Value::IncCall(phase->Name());
      msg_Debugging()<<m_blobs;
      break;
    case Return_Value::Nothing :
      break;
    case Return_Value::New_Event :
      Return_Value::IncCall(phase->Name());
      Return_Value::IncNewEvent(phase->Name());
      if (p_signal) m_addn+=(*p_signal)["Trials"]->Get<double>();
      Reset();
      return 2;
    case Return_Value::Error :
      Return_Value::IncCall(phase->Name());
      Return_Value::IncError(phase->Name());
      return 3;
    default:
      THROW(fatal_error,"Invalid return value");
    }
  }
  msg_Tracking()<<METHOD<<": User hooks ended normally.\n";

  if (p_signal && (*p_signal)["WeightsMap"]) {
    auto wgtmap = (*p_signal)["WeightsMap"]->Get<Weights_Map>();
    SeedSoftPhysicsVariations(wgtmap);
    p_signal->AddData("WeightsMap", new Blob_Data<Weights_Map>(wgtmap));
  }

  return 0;
}

bool Event_Handler::GenerateStandardPerturbativeEvent(eventtype::code &mode)
{
  DEBUG_FUNC(mode);
  bool run(true);

  InitialiseSeedBlob(ATOOLS::btp::Signal_Process,
		     ATOOLS::blob_status::needs_signal);
  do {
    switch (IterateEventPhases(mode)) {
    case 3:
      return false;
    case 2:
      InitialiseSeedBlob(ATOOLS::btp::Signal_Process,
			 ATOOLS::blob_status::needs_signal);
      break;
    case 1:
      m_blobs.Clear(p_signal);
      p_signal->SetStatus(blob_status::internal_flag |
			  blob_status::needs_signal);
      break;
    case 0:
      run = false;
      break;
    }
  } while (run);

  if (mode==eventtype::EventReader ||
      rpa->gen.NumberOfEvents()==rpa->gen.NumberOfGeneratedEvents()) {
    if (p_signal->NOutP()==0) return false;
  }
  else {
    if (!m_blobs.FourMomentumConservation()) {
      msg_Debugging()<<m_blobs<<"\n";
      msg_Error()<<METHOD<<"(): "
		 <<"Four momentum not conserved. Rejecting event.\n";
      return false;
    }
    for (auto bit=m_blobs.begin(); bit!=m_blobs.end();++bit) {
      if (fabs((*bit)->CheckChargeConservation())>1e-12) {
	msg_Error()<<"Charge conservation failed for "<<(*bit)->Type()<<": "
                   <<(*bit)->CheckChargeConservation()<<". Rejecting event.\n";
	return false;
      }
    }
    if (!MassShellCheck()) return false;
  }

  double trials((*p_signal)["Trials"]->Get<double>());
  p_signal->AddData("Trials",new Blob_Data<double>(trials+m_addn));

  Weights_Map wgtmap((*p_signal)["WeightsMap"]->Get<Weights_Map>());

  if (!WeightsAreGood(wgtmap)) {
    PRINT_INFO("Invalid weight w="<<wgtmap.Nominal()<<". Rejecting event.");
    return false;
  }
  m_n      += trials+m_addn;
  m_addn    = 0.0;
  m_wgtmapsum += wgtmap;
  m_wgtmapsumsqr += wgtmap*wgtmap;
  AddReweightingFactors(wgtmap);

  return AnalyseEvent();
}

bool Event_Handler::GenerateMinimumBiasEvent(eventtype::code & mode) {
  bool run(true);
  InitialiseSeedBlob(ATOOLS::btp::Soft_Collision,
		     ATOOLS::blob_status::needs_minBias);
  do {
    switch (IterateEventPhases(mode)) {
    case 3:
      return false;
    case 2:
    case 1:
      for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit) {
        (*pit)->CleanUp();
      }
      m_blobs.Clear();
      if (Particle::Counter()>m_lastparticlecounter ||
	  Blob::Counter()>m_lastblobcounter) {
	msg_Error()<<METHOD<<"(): "<<Particle::Counter()
		   <<" particles and "<<Blob::Counter()
		   <<" blobs undeleted. Continuing.\n";
	m_lastparticlecounter=Particle::Counter();
	m_lastblobcounter=Blob::Counter();
      }
      InitialiseSeedBlob(ATOOLS::btp::Soft_Collision,
			 ATOOLS::blob_status::needs_minBias);
      break;
    case 0:
      run = false;
      break;
    }
  } while (run);

  if (!MassShellCheck()) return false;

  Weights_Map wgtmap((*p_signal)["WeightsMap"]->Get<Weights_Map>());
  m_n++;
  m_wgtmapsum += wgtmap;
  m_wgtmapsumsqr += wgtmap*wgtmap;
  AddReweightingFactors(wgtmap);

  return AnalyseEvent();
}


bool Event_Handler::GenerateHadronDecayEvent(eventtype::code & mode) {
  bool run(true);
  if (m_decayer == kf_none) {
    THROW(fatal_error,"Didn't find DECAYER=<PDG_CODE> in parameters.");
  }
  Flavour mother_flav(m_decayer);
  mother_flav.SetStable(false);
  rpa->gen.SetEcms(mother_flav.HadMass());

  InitialiseSeedBlob(ATOOLS::btp::Hadron_Decay,
                     ATOOLS::blob_status::needs_hadrondecays);
  Vec4D mom(mother_flav.HadMass(), 0., 0., 0.);
  Particle* mother_in_part=new Particle(1, mother_flav, mom);
  Particle* mother_part=new Particle(1, mother_flav, mom);
  mother_part->SetTime();
  mother_part->SetFinalMass(mother_flav.HadMass());
  mother_in_part->SetStatus(part_status::decayed);
  p_signal->SetStatus(blob_status::needs_hadrondecays);
  p_signal->AddToInParticles(mother_in_part);
  p_signal->AddToOutParticles(mother_part);

  do {
    switch (IterateEventPhases(mode)) {
    case 3:
      return false;
    case 2:
      InitialiseSeedBlob(ATOOLS::btp::Hadron_Decay,
                         ATOOLS::blob_status::needs_hadrondecays);
      mother_in_part=new Particle(1, mother_flav, mom);
      mother_part=new Particle(1, mother_flav, mom);
      mother_part->SetTime();
      mother_part->SetFinalMass(mother_flav.HadMass());
      mother_in_part->SetStatus(part_status::decayed);
      p_signal->SetStatus(blob_status::needs_hadrondecays);
      p_signal->AddToInParticles(mother_in_part);
      p_signal->AddToOutParticles(mother_part);
      break;
    case 1:
      m_blobs.Clear(p_signal);
      p_signal->SetStatus(blob_status::internal_flag |
                          blob_status::needs_minBias);
      break;
    case 0:
      run = false;
      break;
    }
  } while (run);

  if (!MassShellCheck()) return false;

  return AnalyseEvent();
}

void Event_Handler::Finish() {
  while (Communicate(1)<0);
  msg_Info()<<"Summarizing the run may take some time ...\n";
  for (Phase_Iterator pit=p_phases->begin();pit!=p_phases->end();++pit) {
    (*pit)->Finish(std::string("Results"));
    (*pit)->CleanUp();
  }
  m_blobs.Clear();
  m_sblobs.Clear();
  if (Particle::Counter()>m_lastparticlecounter ||
      Blob::Counter()>m_lastblobcounter) {
    msg_Error()<<"ERROR in "<<METHOD<<":\n"
	       <<"   After event : "<<Particle::Counter()
	       <<" / "<<Blob::Counter()
	       <<" particles / blobs undeleted !\n"
	       <<"   Continue and hope for the best.\n";
    m_lastparticlecounter=Particle::Counter();
    m_lastblobcounter=Blob::Counter();
  }
  Blob::Reset();
  // Obtain absolute (variation) weights.
  Weights_Map xs_wgtmap = TotalXSMPI();
  Weights_Map err_wgtmap = TotalErrMPI();
  std::map<std::string, double> xs_wgts;
  xs_wgtmap.FillVariations(xs_wgts, Variations_Source::all,
                           Variations_Name_Type::human_readable);
  std::map<std::string, double> err_wgts;
  err_wgtmap.FillVariations(err_wgts, Variations_Source::all,
                            Variations_Name_Type::human_readable);
  if (Settings::GetMainSettings()["OUTPUT_ME_ONLY_VARIATIONS"].Get<bool>()) {
    xs_wgtmap.FillVariations(xs_wgts, Variations_Source::main,
                             Variations_Name_Type::human_readable);
    err_wgtmap.FillVariations(err_wgts, Variations_Source::main,
                              Variations_Name_Type::human_readable);
  }

  // Obtain the sums of the reweighting factors (or of the total weights) and
  // of their squares.
  const bool totalweightstats {m_varstats == "Total"};
  const Weights_Map& rewsum {totalweightstats ? m_mwgtmapsum : m_mrewsum};
  const Weights_Map& rewsumsqr {totalweightstats ? m_mwgtmapsumsqr
                                                 : m_mrewsumsqr};
  std::map<std::string, double> rew_sums;
  rewsum.FillVariations(rew_sums, Variations_Source::all,
                        Variations_Name_Type::human_readable);
  std::map<std::string, double> rew_sumsqrs;
  rewsumsqr.FillVariations(rew_sumsqrs, Variations_Source::all,
                           Variations_Name_Type::human_readable);
  if (Settings::GetMainSettings()["OUTPUT_ME_ONLY_VARIATIONS"].Get<bool>()) {
    rewsum.FillVariations(rew_sums, Variations_Source::main,
                          Variations_Name_Type::human_readable);
    rewsumsqr.FillVariations(rew_sumsqrs, Variations_Source::main,
                             Variations_Name_Type::human_readable);
  }
  const double rew_n {m_mrewsum.Nominal()};
  const bool print_rew {!xs_wgts.empty() && m_varstats != "None"};

  // Find longest weights name
  static const std::string name_column_title {"Nominal or variation name"};
  size_t max_weight_name_size {name_column_title.size()};
  for (const auto& kv : xs_wgts)
    max_weight_name_size = std::max(max_weight_name_size, kv.first.size());

  // Calculate columns widths
  const int xs_size {12};
  const int reldev_size {12};
  const int abserr_size {13};
  const int relerr_size {12};
  const int rewavg_size {15};
  const int rewess_size {15};
  const int table_size{static_cast<int>(max_weight_name_size) + xs_size +
                       reldev_size + abserr_size + relerr_size +
                       (print_rew ? rewavg_size + rewess_size : 0) + 4};

  // Print cross section table header.
  msg_Out() << Frame_Header{table_size};
  MyStrStream line;
  line << std::left << std::setw(max_weight_name_size)
       << "Nominal or variation name" << std::right << std::setw(12)
       << "XS [pb]" << std::right << std::setw(12) << "RelDev" << std::right
       << std::setw(13) << "AbsErr [pb]" << std::right << std::setw(12)
       << "RelErr";
  if (print_rew)
    line << std::setw(rewavg_size)
         << (totalweightstats ? "AvgWeight" : "RewAvgWeight")
         << std::setw(rewess_size) << (totalweightstats ? "Ess" : "RewEss");
  msg_Out() << Frame_Line{line.str(), table_size};
  msg_Out() << Frame_Separator{table_size};
  // Define table row printer.
  auto printxs = [table_size, max_weight_name_size, xs_size, reldev_size,
                  abserr_size, relerr_size, print_rew, rewavg_size,
                  rewess_size](const std::string &name,
                               double xs, double nom, double err,
                               const std::string &rewavg,
                               const std::string &rewess) {
    MyStrStream line;
    line << om::bold << std::left << std::setw(max_weight_name_size)
	 << name << om::reset << std::right << om::blue << om::bold
	 << std::setw(xs_size) << xs << om::reset << om::brown
	 << std::setw(reldev_size - 2)
	 << ((int((xs - nom) / nom * 10000)) / 100.0) << " %" << om::red
	 << std::setw(abserr_size) << err << std::setw(relerr_size - 2)
	 << ((int(err / xs * 10000)) / 100.0) << " %" << om::reset;
    if (print_rew)
      line << om::brown << std::setw(rewavg_size) << rewavg
           << std::setw(rewess_size) << rewess << om::reset;
    msg_Out() << Frame_Line{line.str(), table_size};
  };

  auto rewstats = [rew_n](double sum, double sumsqr)
      -> std::pair<std::string, std::string> {
    if (rew_n <= 0.0 || sumsqr <= 0.0) return {"-", "-"};
    MyStrStream avgstr, essstr;
    avgstr << sum / rew_n;
    essstr << std::fixed << std::setprecision(6)
           << 100.0 * sum * sum / (rew_n * sumsqr) << " %";
    return {avgstr.str(), essstr.str()};
  };

  // Print nominal cross section and variations.
  double nom = xs_wgtmap.Nominal();
  std::pair<std::string, std::string> nomrew {"-", "-"};
  if (totalweightstats)
    nomrew = rewstats(rewsum.Nominal(), rewsumsqr.Nominal());
  printxs("Nominal", nom, nom, err_wgtmap.Nominal(), nomrew.first,
          nomrew.second);
  for (const auto& kv : xs_wgts) {
    const double xs = kv.second;
    const double err = err_wgts[kv.first];
    const auto rew = rewstats(rew_sums[kv.first], rew_sumsqrs[kv.first]);
    printxs(kv.first, xs, nom, err, rew.first, rew.second);
  }

  // Print cross section table footer.
  msg_Out() << Frame_Footer{table_size};

  if (!m_massshellfails.empty() && msg_LevelIsInfo()) {
    msg_Out()<<"Final-state mass-shell fail statistics:\n";
    for (const auto &fail : m_massshellfails)
      msg_Out()<<"  "<<fail.first<<": "<<fail.second<<" particles\n";
  }
}

void Event_Handler::MPISync()
{
  m_mn = m_n;
#ifdef USING__MPI
  if (mpi->Size() > 1) {
    mpi->Allreduce(&m_mn, 1, MPI_DOUBLE, MPI_SUM);
    if (!(m_checkweight & 2))
      mpi->Allreduce(&m_maxweight, 1, MPI_DOUBLE, MPI_MAX);
  }
#endif
  m_mwgtmapsum = m_wgtmapsum;
  m_mwgtmapsumsqr = m_wgtmapsumsqr;
  m_mrewsum = m_rewsum;
  m_mrewsumsqr = m_rewsumsqr;
#ifdef USING__MPI
  if (mpi->Size() > 1) {
    m_mwgtmapsum.MPI_Allreduce();
    m_mwgtmapsumsqr.MPI_Allreduce();
    m_mrewsum.MPI_Allreduce();
    m_mrewsumsqr.MPI_Allreduce();
  }
#endif
}

void Event_Handler::PerformMemoryMonitoring()
{
  size_t currentrss=GetCurrentRSS();
  if (m_lastrss==0) m_lastrss=currentrss;
  else if (currentrss>m_lastrss+ToType<int>
      (rpa->gen.Variable("MEMLEAK_WARNING_THRESHOLD"))) {
    msg_Error()<<"\n"<<om::bold<<"    Memory usage increased by "
	       <<(currentrss-m_lastrss)/(1<<20)<<" MB,"
	       <<" now "<<currentrss/(1<<20)<<" MB.\n"
	       <<om::red<<"    This might indicate a memory leak!\n"
	       <<"    Please monitor this process closely."<<om::reset<<std::endl;
    m_lastrss=currentrss;
  }
}

Uncertain<double> Event_Handler::TotalNominalXS()
{
  if (m_n == 0.0)
    return {0.0, 0.0};

  const double sum_nominal {m_wgtmapsum.Nominal()};
  const double xs {sum_nominal / m_n};
  if (m_n <= 1)
    return {xs, xs};

  const double sumsqr_nominal {m_wgtmapsumsqr.Nominal()};
  if (ATOOLS::IsEqual(sumsqr_nominal * m_n, sum_nominal * sum_nominal, 1.0e-6))
    return {xs, 0.0};

  const double numerator {sumsqr_nominal * m_n - sum_nominal * sum_nominal};
  return {xs, sqrt(numerator / (m_n - 1) / (m_n * m_n))};
}

Uncertain<double> Event_Handler::TotalNominalXSMPI()
{
  while (Communicate(1)<0);
  if (m_mn == 0.0)
    return {0.0, 0.0};

  double sum_nominal {m_wgtmapsum.Nominal()};
#ifdef USING__MPI
  if (mpi->Size() > 1)
    mpi->Allreduce(&sum_nominal, 1, MPI_DOUBLE, MPI_SUM);
#endif
  const double xs {sum_nominal / m_mn};
  if (m_mn <= 1)
    return {xs, xs};

  double sumsqr_nominal {m_wgtmapsumsqr.Nominal()};
#ifdef USING__MPI
  if (mpi->Size() > 1)
    mpi->Allreduce(&sumsqr_nominal, 1, MPI_DOUBLE, MPI_SUM);
#endif
  if (ATOOLS::IsEqual(sumsqr_nominal * m_mn, sum_nominal * sum_nominal, 1.0e-6))
    return {xs, 0.0};

  const double numerator {sumsqr_nominal * m_mn - sum_nominal * sum_nominal};
  return {xs, sqrt(numerator / (m_mn - 1) / (m_mn * m_mn))};
}

Weights_Map Event_Handler::TotalXS()
{
  if (m_n==0.0) return 0.0;
  return m_wgtmapsum/m_n;
}

Weights_Map Event_Handler::TotalErr()
{
  if (m_n<=1) return TotalXS();
  auto numerator = m_wgtmapsumsqr*m_n - m_wgtmapsum*m_wgtmapsum;
  numerator.SetZeroIfCloseToZero(1.0e-6);
  return sqrt(numerator/(m_n-1)/(m_n*m_n));
}

Weights_Map Event_Handler::TotalXSMPI()
{
  if (m_mn==0.0) return 0.0;
  return m_mwgtmapsum/m_mn;
}

Weights_Map Event_Handler::TotalErrMPI()
{
  if (m_mn<=1) return TotalXSMPI();
  auto numerator = m_mwgtmapsumsqr*m_mn - m_mwgtmapsum*m_mwgtmapsum;
  numerator.SetZeroIfCloseToZero(1.0e-6);
  return sqrt(numerator/(m_mn-1)/(m_mn*m_mn));
}

void Event_Handler::WriteRNGStatus
(const std::string &file,const std::string &message) const
{
  std::string ranfilename=file+".dat";
  if (m_checkweight&2) ranfilename=file+"."+rpa->gen.Variable("RNG_SEED")+".dat";
  if (ATOOLS::msg->LogFile()!="") ranfilename=ATOOLS::msg->LogFile()+"."+ranfilename;
  ATOOLS::ran->WriteOutSavedStatus(ranfilename.c_str());
  std::ofstream outstream(ranfilename.c_str(), std::fstream::app);
  outstream<<"\n"<<message<<"\n";
  outstream.close();
}

bool Event_Handler::WeightsAreGood(const Weights_Map& wgtmap)
{
  const auto weight = wgtmap.Nominal();
  if (IsBad(weight)) return false;

  if (m_checkweight && fabs(weight)>m_maxweight) {
    m_maxweight=fabs(weight);
    WriteRNGStatus("maxweight","# Wrote status for weight="+ToString(weight)+
		   " in event "+ToString(rpa->gen.NumberOfGeneratedEvents()+1)+
		   " trial "+ToString(rpa->gen.NumberOfTrials()-1));
  }
  if (m_checkweight & 8) {
    for (auto type : s_variations->ManagedVariationTypes()) {
      auto it {wgtmap.find(type)};
      if (it != wgtmap.end()) {
        const Weights& weights {it->second};
        const auto relfac = wgtmap.NominalIgnoringVariationType(type);
        const auto num_variations = s_variations->Size(type);
        for (auto i = 0; i < num_variations; ++i) {
          const auto varweight = weights.Variation(i) * relfac;
          const std::string& name = s_variations->Parameters(i).Name();
          if (m_maxweights.find(name) == m_maxweights.end()) {
            m_maxweights[name] = 0.0;
          }
          if (fabs(varweight) > m_maxweights[name]) {
            m_maxweights[name] = fabs(varweight);
            WriteRNGStatus("maxweight." + name,
                "# Wrote status for weight=" + ToString(varweight) +
                " in event " +
                ToString(rpa->gen.NumberOfGeneratedEvents() + 1) +
                " trial " + ToString(rpa->gen.NumberOfTrials() - 1));
          }
        }
      }
    }
  }

  return true;
}

void Event_Handler::AddReweightingFactors(const Weights_Map& wgtmap,
                                          const bool subtract)
{
  const double nominal {wgtmap.Nominal()};
  if (nominal == 0.0 || IsBad(nominal)) return;
  const Weights_Map rewmap {wgtmap / nominal};
  if (subtract) {
    m_rewsum -= rewmap;
    m_rewsumsqr -= rewmap*rewmap;
  }
  else {
    m_rewsum += rewmap;
    m_rewsumsqr += rewmap*rewmap;
  }
}

std::string Event_Handler::CurrentProcess() const
{
  if (p_signal) return p_signal->TypeSpec();
  return "<unknown>";
}

