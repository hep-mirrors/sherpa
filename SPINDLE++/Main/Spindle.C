#include <cmath>
#include "SPINDLE++/Main/Spindle.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "ATOOLS/Phys/Blob.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include <vector>

using namespace SPINDLE;
using namespace ATOOLS;

Spindle::Spindle(std::string shower) :
  m_translator(Parton_Translator(&m_formation)),
  m_sformer(Singlet_Former(&m_singlet_list,&m_translator)),
  m_massshifter(Singlet_Mass_Shifter(&m_singlet_list,&m_hadron_list)),
  m_gluondecayer(&m_cluster_list),
  m_clusterdecays(Cluster_Decays(&m_cluster_list,&m_hadron_list)),
  m_maxretries(4)
{
  rpa->gen.AddCitation(1,"Spindle is described in \\cite{Chahal:2022rid}.");
  ReadMassParameters();
  //! hadpars is the module's one parameter set, made once
  if (!hadpars) {
    hadpars = new Hadronisation_Parameters();
    hadpars->Init(shower);
  }
  InitStages();
  Spindle_Analysis::Instance().Init(hadpars->Switch("analysis"));
}

void Spindle::InitStages() {
  m_formation.Init();
  m_multiplets.Init();
  m_translator.Init();
  m_sformer.Init();
  m_massshifter.Init();
  m_tools.Init(&m_formation);
  m_gluondecayer.Init(m_tools);
  Angular_Momentum::Init();
  m_clusterdecays.Init(&m_multiplets);
  m_massshifter.SetRecoilDonors(m_recoil.Donors());
  m_clusterdecays.SetRecoilDonors(m_recoil.Donors());
}

Spindle::~Spindle() {
  Spindle_Analysis::Instance().Write();
  Reset();
  if (hadpars) { delete hadpars; hadpars = nullptr; }
}

Return_Value::code Spindle::Hadronize(Blob_List * blobs) {
  Return_Value::code result = Return_Value::Nothing;
  for (Blob_List::iterator blit=blobs->begin();blit!=blobs->end();blit++) {
    if (!(*blit)->Has(blob_status::needs_hadronization)) continue;
    result = Hadronize(*blit);
    if (result!=Return_Value::Success) return result;
  }
  return result;
}

/*!
  One blob, tried up to m_maxretries times with fresh random numbers; a
  failure that persists is deterministic in the partons, and the event is
  replaced rather than retried.  For a blob that a hadron decay made, the
  decay's other products are offered as recoil partners in every attempt;
  those that were moved enter the blob (Recoil_Donors::Commit).
*/
Return_Value::code Spindle::Hadronize(Blob * blob) {
  for (int attempt=0;attempt<m_maxretries;attempt++) {
    Reset();
    m_recoil.Collect(blob);
    const int failed = RunStages(blob);
    if (failed!=0) {
      Spindle_Analysis::Instance().Fill("attempt_result",double(failed));
      continue;
    }
    blob->UnsetStatus(blob_status::needs_hadronization);
    blob->SetStatus(blob_status::needs_hadrondecays);
    blob->SetType(btp::Fragmentation);
    blob->SetTypeSpec("SPINDLE-1.0");
    blob->SetId();
    FillOutgoingParticles(blob);
    m_recoil.Commit(blob);
    const bool ok = CheckOutput(blob);
    Spindle_Analysis::Instance().Fill("attempt_result",ok ? 0. : 5.);
    if (ok) { m_recoil.Reset(); return Return_Value::Success; }
    m_recoil.Uncommit(blob);
    blob->DeleteOutParticles();
  }
  msg_Error()<<METHOD<<": giving up on this blob after "<<m_maxretries
             <<" attempts.\n";
  Reset();
  return Return_Value::New_Event;
}

/*!
  The four stages.  Returns 0, or the number of the stage that failed:
  1 singlets, 2 massification and rescue, 3 gluon decays, 4 cluster
  decays.
*/
int Spindle::RunStages(Blob * blob) {
  if (!m_sformer(blob)) return 1;
  if (!m_massshifter()) return 2;
  if (!m_gluondecayer(&m_singlet_list)) return 3;
  if (!m_clusterdecays()) return 4;
  return 0;
}

//! four-momentum conserved and every hadron a known flavour
bool Spindle::CheckOutput(Blob * blob) {
  if (dabs(blob->CheckMomentumConservation()[0])>1.e-3) {
    msg_Error()<<METHOD<<": four-momentum not conserved by "
               <<blob->CheckMomentumConservation()<<".\n";
    return false;
  }
  for (Particle * p : blob->GetOutParticles())
    if (p->Flav().IsNone()) return false;
  return true;
}

/*!
  The hadrons into the blob, each with its production point (SPINDLE's
  GeV^-1 to Sherpa's mm, a non-finite one replaced by the blob's), and their
  spin density matrices as one Blob_Data<std::vector<double> >
  "SPINDLE_SpinDensities": for each hadron that has one, its Number(), its
  2J and the (2J+1)^2 entries as (Re, Im), in the canonical event basis.
*/
void Spindle::FillOutgoingParticles(Blob * blob) {
  std::vector<double> rhos;
  for (Proto_Particle * pp : m_hadron_list) {
    Particle * part = new Particle(-1,pp->Flavour(),pp->Momentum(),'P');
    part->SetNumber();
    const Vec4D x = pp->Position();
    const bool finite = std::isfinite(x[0]) && std::isfinite(x[1]) &&
                        std::isfinite(x[2]) && std::isfinite(x[3]);
    part->SetPosition(finite ? x*MM_PER_INVGEV : blob->Position());
    blob->AddToOutParticles(part);
    const Spin_Density & r = pp->Spin().Density();
    if (!r.Valid()) continue;
    rhos.push_back(double(part->Number()));
    rhos.push_back(double(r.twoJ));
    for (size_t i=0;i<r.rho.size();i++) {
      rhos.push_back(r.rho[i].real()); rhos.push_back(r.rho[i].imag());
    }
  }
  for (Proto_Particle * pp : m_hadron_list) delete pp;
  m_hadron_list.clear();
  if (!rhos.empty())
    blob->AddData("SPINDLE_SpinDensities",
                  new Blob_Data<std::vector<double> >(rhos));
}

void Spindle::Reset() {
  //! a Singlet owns its partons and deletes them
  for (Singlet * s : m_singlet_list) delete s;
  m_singlet_list.clear();
  Cluster::DeleteAll(m_cluster_list);
  for (Proto_Particle * p : m_hadron_list) delete p;
  m_hadron_list.clear();
  m_recoil.Reset();
}

DEFINE_FRAGMENTATION_GETTER(Spindle,"Spindle")
