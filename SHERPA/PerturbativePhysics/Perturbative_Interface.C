#include "SHERPA/PerturbativePhysics/Perturbative_Interface.H"

#include "SHERPA/PerturbativePhysics/Shower_Handler.H"
#include "SHERPA/PerturbativePhysics/Matrix_Element_Handler.H"
#include "SHERPA/Single_Events/Decay_Handler_Base.H"
#include "SHERPA/PerturbativePhysics/Hard_Decay_Handler.H"
#include "SHERPA/PerturbativePhysics/MI_Handler.H"
#include "SHERPA/SoftPhysics/Soft_Collision_Handler.H"
#include "PDF/Main/Shower_Base.H"
#include "ATOOLS/Phys/Cluster_Amplitude.H"
#include "PHASIC++/Main/Process_Integrator.H"
#include "PHASIC++/Process/Single_Process.H"
#include "PHASIC++/Process/ME_Generator_Base.H"
#include "PHASIC++/Process/MCatNLO_Process.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include "YFS/Main/YFS_Handler.H"

#include <cassert>

using namespace SHERPA;
using namespace PHASIC;
using namespace ATOOLS;

namespace {

  /*
    The Lorentz map that takes the amplitude's final-state momenta `from` to
    the signal blob's `to`: boost each set to its rest frame, then two
    rotations, the first aligning one momentum, the second (in the plane
    transverse to it) a second one. With ISR only the hard system is moved as a
    whole, so one map serves every momentum of the clustering history.
  */
  class Frame_Map {
  public:
    Frame_Map(const std::vector<Vec4D> &from, const std::vector<Vec4D> &to)
    {
      Vec4D P, Q;
      for (const Vec4D &p : from) P += p;
      for (const Vec4D &q : to) Q += q;
      m_from = Poincare(P);
      m_to = Poincare(Q);
      const Vec4D a1(InRestFrame(m_from, from[0])), b1(InRestFrame(m_to, to[0]));
      m_aligned = Parallel(a1, b1);
      if (!m_aligned) m_align = Poincare(a1, b1);
      const Vec4D a2(Transverse(Aligned(from[1]), b1)),
                  b2(Transverse(InRestFrame(m_to, to[1]), b1));
      m_twisted = Parallel(a2, b2);
      if (!m_twisted) m_twist = Poincare(a2, b2);
    }

    Vec4D operator()(const Vec4D &p) const
    {
      Vec4D v(Aligned(p));
      if (!m_twisted) m_twist.Rotate(v);
      m_to.BoostBack(v);
      return v;
    }

  private:
    Poincare m_from, m_to, m_align, m_twist;
    // Poincare(a, b) is no rotation at all for a parallel to b (its axis is
    // then arbitrary and its sine not zero): those cases are the identity
    bool m_aligned, m_twisted;

    static bool Parallel(const Vec4D &a, const Vec4D &b)
    {
      const Vec3D u(Vec3D(a)/a.PSpat()), w(Vec3D(b)/b.PSpat());
      return cross(u, w).Abs() < 1e-12 && u*w > 0.;
    }

    static Vec4D InRestFrame(const Poincare &boost, Vec4D p)
    { boost.Boost(p); return p; }

    Vec4D Aligned(Vec4D p) const
    { m_from.Boost(p); if (!m_aligned) m_align.Rotate(p); return p; }

    // the spatial part of p orthogonal to the direction of `axis`
    static Vec4D Transverse(const Vec4D &p, const Vec4D &axis)
    {
      const Vec3D n(Vec3D(axis)/axis.PSpat());
      const Vec3D t(Vec3D(p) - (Vec3D(p)*n)*n);
      return Vec4D(0., t);
    }
  };

  std::vector<Vec4D> FinalStateMomenta(const Cluster_Amplitude *ampl)
  {
    std::vector<Vec4D> p;
    for (size_t i(ampl->NIn()); i < ampl->Legs().size(); ++i)
      p.push_back(ampl->Leg(i)->Mom());
    return p;
  }

}

/*
  With YFS the signal blob is not the matrix element's point: the ISR
  photons take momentum from the incoming leptons, and the hard final state
  is the Born's moved by a Lorentz transform (Signal_Processes::FillYFSBlobs).
  The amplitude is Sherpa's own clustered one, as without YFS (its partons on
  the shower's mass shell where the matrix element has them massless): every
  level of it is moved by that transform, takes the blob's incoming momenta,
  and gets the photons as colourless legs (no colour, so no emission and no
  recoil), the way a photon of the hard process is a leg of its amplitude.

  The transform is the one that takes the matrix element's final state to
  the blob's hard final state. An amplitude without a history instead takes
  the blob's momenta leg by leg: Single_Process::Cluster copies the scale
  setter's amplitude from the channel's last evaluation, which with ACRAIC
  can be one of its partition points rather than the event (a history is
  not affected: ACRAIC evaluates the underlying 2 -> 2 Born only), and YFS
  FSR off a coloured final state (MODE ISRFSR) puts post-FSR partons into
  the blob, which no transform of the Born reaches. With a history the
  latter cannot be handed to the shower.
*/
static bool IsLorentzMap
(const Frame_Map &map, const std::vector<Vec4D> &from, const std::vector<Vec4D> &to);
static void MoveLevel(Blob *const blob, Cluster_Amplitude *level, const Frame_Map &map);
static void SetLegsFromBlob(Blob *const blob, Cluster_Amplitude *ampl);

void Perturbative_Interface::DressAmplitudeForYFS()
{
  Cluster_Amplitude *const ampl(p_ampl);
  if (ampl->Prev())
    THROW(fatal_error, "YFS: the amplitude handed to the shower is not the top"
          " of its clustering history.");
  const Vec4D_Vector &pme(p_me->Process()->Integrator()->Momenta());
  const Flavour_Vector &flme(p_me->Process()->Flavours());
  std::vector<Particle*> photons;
  std::vector<Vec4D> from, to;
  MatchMEToBlob(pme, flme, ampl->NIn(), from, to, photons);
  /*
    Electron-ion running (MC@NLO H events, S events after the MC@NLO
    emission): the lepton-line photons recoil on the hadronic final state,
    which no Lorentz transform of the matrix element's reaches. The lower
    levels are the matrix element's clusterings and stay as they are; the
    top level takes the blob's momenta and the photons. The photons are
    colourless, so the levels are still linked through the partons' ids.
  */
  const bool lowerlevels(ampl->Next() && !p_me->GetYFS()->LeptonHadron());
  if (lowerlevels) {
    const Frame_Map map(from, to);
    if (!IsLorentzMap(map, from, to))
      THROW(fatal_error, "YFS: the signal blob's hard final state is not a"
            " Lorentz transform of the matrix element's (FSR photons off"
            " coloured partons), so a clustering history cannot be handed to"
            " the shower.");
    for (Cluster_Amplitude *level(ampl); level; level = level->Next())
      MoveLevel(p_hard, level, map);
  }
  else SetLegsFromBlob(p_hard, ampl);
  // photon ids follow the top level's legs, the same at every level
  const size_t ntop(ampl->Legs().size());
  for (Cluster_Amplitude *level(ampl); level; level = lowerlevels ? level->Next() : nullptr)
    for (size_t j(0); j < photons.size(); ++j)
      level->CreateLeg(photons[j]->Momentum(), photons[j]->Flav(), ColorID(0, 0),
                       size_t(1) << (ntop + j));
}

/*
  Pairs the matrix element's final-state momenta (from) with the signal
  blob's outgoing particles (to), the closest one of the same flavour, and
  returns the outgoing particles no leg took, which must all be photons.
*/
void Perturbative_Interface::MatchMEToBlob
(const Vec4D_Vector &pme, const Flavour_Vector &flme, const size_t nin,
 std::vector<Vec4D> &from, std::vector<Vec4D> &to, std::vector<Particle*> &photons)
{
  Blob *const blob(p_hard);
  std::vector<bool> used(blob->NOutP(), false);
  for (size_t i(nin); i < pme.size(); ++i) {
    int best(-1);
    double dbest(std::numeric_limits<double>::max());
    for (size_t j(0); j < (size_t)blob->NOutP(); ++j) {
      const Particle *part(blob->OutParticle(j));
      if (used[j] || part->Flav() != flme[i]) continue;
      const double d((part->Momentum() - pme[i]).PSpat2());
      if (d < dbest) { dbest = d; best = j; }
    }
    if (best < 0)
      THROW(fatal_error, "YFS: no particle in the signal blob for the matrix"
            " element's " + flme[i].IDName() + ".");
    used[best] = true;
    from.push_back(pme[i]);
    to.push_back(blob->OutParticle(best)->Momentum());
  }
  for (size_t j(0); j < (size_t)blob->NOutP(); ++j) {
    Particle *part(blob->OutParticle(j));
    if (used[j] || part->DecayBlob()) continue;
    if (!part->Flav().IsPhoton())
      THROW(fatal_error, "YFS: an unmatched " + part->Flav().IDName()
            + " in the signal blob.");
    photons.push_back(part);
  }
}

static bool IsLorentzMap
(const Frame_Map &map, const std::vector<Vec4D> &from, const std::vector<Vec4D> &to)
{
  if (from.size() < 2) return false;
  for (size_t i(0); i < from.size(); ++i) {
    const Vec4D d(map(from[i]) - to[i]);
    if (std::abs(d[0]) + d.PSpat() > 1e-6*to[i][0]) return false;
  }
  return true;
}

/*
  One level of the clustering history in the blob's frame: the incoming legs
  take the blob's incoming momenta (the same at every level, the leptons are
  not clustered), the final-state legs the map.
*/
static void MoveLevel(Blob *const blob, Cluster_Amplitude *level, const Frame_Map &map)
{
  for (size_t i(0); i < level->NIn(); ++i) {
    Cluster_Leg *cl(level->Leg(i));
    const Flavour fl(cl->Flav().Bar());   // incoming legs are crossed
    int match(-1);
    for (size_t j(0); j < (size_t)blob->NInP(); ++j)
      if (blob->InParticle(j)->Flav() == fl) { match = j; break; }
    if (match < 0)
      THROW(fatal_error, "YFS: no incoming particle in the signal blob for an"
            " amplitude leg of flavour " + fl.IDName() + ".");
    cl->SetMom(-blob->InParticle(match)->Momentum());
  }
  for (size_t i(level->NIn()); i < level->Legs().size(); ++i)
    level->Leg(i)->SetMom(map(level->Leg(i)->Mom()));
}

/*
  An amplitude without a history: every leg takes the momentum of its
  particle in the signal blob, the closest one of the same flavour.
*/
static void SetLegsFromBlob(Blob *const blob, Cluster_Amplitude *ampl)
{
  const size_t nin(ampl->NIn());
  std::vector<bool> usedin(blob->NInP(), false), usedout(blob->NOutP(), false);
  for (size_t i(0); i < ampl->Legs().size(); ++i) {
    Cluster_Leg *cl(ampl->Leg(i));
    const bool is(i < nin);
    // incoming legs are crossed: flavour and momentum enter with a sign
    const Flavour fl(is ? cl->Flav().Bar() : cl->Flav());
    const Vec4D p(is ? -cl->Mom() : cl->Mom());
    int best(-1);
    double dbest(std::numeric_limits<double>::max());
    const size_t n(is ? blob->NInP() : blob->NOutP());
    for (size_t j(0); j < n; ++j) {
      const Particle *part(is ? blob->InParticle(j) : blob->OutParticle(j));
      if ((is ? usedin[j] : usedout[j]) || part->Flav() != fl) continue;
      const double d((part->Momentum() - p).PSpat2());
      if (d < dbest) { dbest = d; best = j; }
    }
    if (best < 0)
      THROW(fatal_error, "YFS: no particle in the signal blob for an"
            " amplitude leg of flavour " + fl.IDName() + ".");
    (is ? usedin : usedout)[best] = true;
    const Vec4D q(is ? blob->InParticle(best)->Momentum()
                     : blob->OutParticle(best)->Momentum());
    cl->SetMom(is ? -q : q);
  }
}

std::ostream & SHERPA::operator<<(std::ostream & s,
                                  const SHERPA::mets_bbar_mode::code & mm)
{
  if (mm==mets_bbar_mode::none)         s<<"none";
  if (mm&mets_bbar_mode::enabled)       s<<"Enabled";
  if (mm&mets_bbar_mode::lowestmulti)   s<<"LowestMulti";
  if (mm&mets_bbar_mode::exclcluster)   s<<"ExclCluster";
  return s;
}

std::istream &SHERPA::operator>>(std::istream &s,
                                 SHERPA::mets_bbar_mode::code &mm)
{
  std::string tag;
  getline(s,tag);
  mm=mets_bbar_mode::none;
  if (tag.find("Enabled")!=std::string::npos)
    mm|=mets_bbar_mode::enabled;
  if (tag.find("LowestMulti")!=std::string::npos)
    mm|=mets_bbar_mode::lowestmulti;
  if (tag.find("ExclCluster")!=std::string::npos)
    mm|=mets_bbar_mode::exclcluster;
  return s;
}

Perturbative_Interface::Perturbative_Interface(Matrix_Element_Handler *const meh,
                                               Hard_Decay_Handler*const dec,
                                               Shower_Handler *const psh):
  p_me(meh), p_dec(dec), p_mi(NULL), p_hd(NULL), p_sc(NULL), p_shower(psh),
  p_ampl(NULL), m_globalkfac(0.), m_maxkfac(0.),
  m_bbarmode(mets_bbar_mode::none),
  m_fails_Moms(0), m_fails_Ampls(0), m_fails_Masses(0)
{
  Settings& s  = Settings::GetMainSettings();
  m_bbarmode = s["METS_BBAR_MODE"].SetDefault(mets_bbar_mode::enabled|
                                              mets_bbar_mode::exclcluster)
                                  .Get<mets_bbar_mode::code>();
  m_globalkfac = s["GLOBAL_KFAC"].SetDefault(0.0).Get<double>();
  m_maxkfac    = s["MENLOPS_MAX_KFAC"].SetDefault(10.0).Get<double>();
  m_nmaxkfac   = s["MEPSNLO_NMAX_KFAC"].SetDefault(10).Get<int>();
}

Perturbative_Interface::Perturbative_Interface
(MI_Handler *const mi,Shower_Handler *const psh):
  p_me(NULL), p_mi(mi), p_hd(NULL), p_sc(NULL), p_shower(psh),
  p_ampl(NULL), m_fails_Moms(0), m_fails_Ampls(0), m_fails_Masses(0) {}

Perturbative_Interface::Perturbative_Interface
(Decay_Handler_Base *const hdh,Shower_Handler *const psh):
  p_me(NULL), p_mi(NULL), p_hd(hdh), p_sc(NULL), p_shower(psh),
  p_ampl(NULL), m_fails_Moms(0), m_fails_Ampls(0), m_fails_Masses(0) {}

Perturbative_Interface::Perturbative_Interface
(Soft_Collision_Handler *const sch,Shower_Handler *const psh):
  p_me(NULL), p_mi(NULL), p_hd(NULL), p_sc(sch), p_shower(psh),
  p_ampl(NULL), m_fails_Moms(0), m_fails_Ampls(0), m_fails_Masses(0) {}

Perturbative_Interface::~Perturbative_Interface()
{
  if (p_ampl) {
    Cluster_Amplitude *campl(p_ampl);
    while (campl->Prev()) campl=campl->Prev();
    campl->Delete();
  }
  if (m_fails_Moms>0 || m_fails_Ampls>0 || m_fails_Masses>0) {
    msg_Out()<<"Perturbative Interface (";
    if (p_me) msg_Out()<<"Matrix Elements";
    else if (p_mi) msg_Out()<<"Multiple Interactions";
    else if (p_hd) msg_Out()<<"Hard Decays";
    else if (p_sc) msg_Out()<<"Soft Collisions";
    msg_Out()<<"):";
    if (m_fails_Moms>0)   { msg_Out()<<"\n  "<<"frame ill-defined: "<<m_fails_Moms; }
    if (m_fails_Ampls>0)  { msg_Out()<<"\n  "<<"clustering failed: "<<m_fails_Ampls; }
    if (m_fails_Masses>0) { msg_Out()<<"\n  "<<"massify failed: "<<m_fails_Masses; }
    msg_Out()<<"\n";
  }
}

Return_Value::code
Perturbative_Interface::DefineInitialConditions(ATOOLS::Blob* blob,
                                                ATOOLS::Blob_List* bloblist)
{
  if (blob==NULL) {
    msg_Error()<<METHOD<<"(): Signal process not found."<<std::endl;
    return Return_Value::Error;
  }
  p_hard=blob;
  p_bloblist=bloblist;
  if (!p_shower->On() ||
      (p_me && p_me->Process()->Info().m_nlomode==nlo_mode::fixedorder)) {
    m_weightsmap.Clear();
    m_lkfweightsmap.Clear();
    return Return_Value::Success;
  }
  if (p_ampl) {
    Cluster_Amplitude *campl(p_ampl);
    while (campl->Prev()) campl=campl->Prev();
    campl->Delete();
    p_ampl=NULL;
  }
  p_shower->CleanUp();
  msg_Indent();
  if (p_mi) {
    p_ampl=p_mi->ClusterConfiguration(blob);
    if (p_ampl==NULL) return Return_Value::Retry_Event;
    if (p_ampl->Leg(0)->Mom()[3]*p_ampl->Leg(1)->Mom()[3]>0.0) {
      m_fails_Moms++;
      return Return_Value::Retry_Event;
    }
    p_mi->SetMassMode(1);
    int stat(p_mi->ShiftMasses(p_ampl));
    if (stat<0) {
      m_fails_Masses++;
      return Return_Value::Retry_Event;
    }
    if (stat==1) {
      stat=p_mi->Shower()->GetShower()->GetClusterDefinitions()->ReCluster(p_ampl);
      if (stat!=1) {
	m_fails_Ampls++;
	return Return_Value::Retry_Event;
      }
    }
    if (!p_shower->GetShower()->PrepareShower(p_ampl))
      return Return_Value::New_Event;
    return Return_Value::Success;
  }
  if (p_hd) {
    p_ampl=p_hd->ClusterConfiguration(blob);
    if (!p_shower->GetShower()->PrepareShower(p_ampl)) {
      m_fails_Ampls++;
      return Return_Value::New_Event;
    }
    return Return_Value::Success;
  }
  if (p_sc) {
    p_ampl=p_sc->ClusterConfiguration(blob);
    if (p_ampl==NULL) {
      m_fails_Ampls++;
      return Return_Value::New_Event;
    }
    if (!p_shower->GetShower()->PrepareShower(p_ampl,true)) {
      m_fails_Ampls++;
      return Return_Value::New_Event;
    }
    return Return_Value::Success;
  }
  assert(p_me != NULL);
  p_ampl=p_me->Process()->Get<Single_Process>()->Cluster
    (p_me->Process()->Integrator()->Momenta());
  if (p_ampl==NULL) {
    m_fails_Ampls++;
    return Return_Value::New_Event;
  }
  if (p_me->GetYFS() && p_me->GetYFS()->Mode()!=YFS::yfsmode::off)
    DressAmplitudeForYFS();
  if (p_ampl->Leg(0)->Mom()[3]*p_ampl->Leg(1)->Mom()[3]>0.0) {
    m_fails_Moms++;
    return Return_Value::New_Event;
  }
  m_weightsmap.Clear();
  m_lkfweightsmap.Clear();
  if (p_me->Process()->Info().m_ckkw&1) {
    if ((m_bbarmode&mets_bbar_mode::enabled) && p_me->HasNLO() &&
        p_me->Process()->Parent()->Info().m_fi.NLOType()==nlo_type::lo) {
      if (!LocalKFactor(p_ampl)) DEBUG_INFO("Process not found");
    }
  }
  p_me->Process()->Generator()->SetMassMode(1);
  size_t cmax(0);
  for (size_t i(0);i<p_ampl->Legs().size();++i)
    cmax=Max(cmax,(size_t)p_ampl->Leg(i)->Col().m_i);
  while (Flow::Counter()<cmax);
  p_me->Process()->Parent()->SetRBMap(p_ampl);
  if (p_dec) {
    p_dec->SetCluster(p_me->Shower()->GetShower()->GetClusterDefinitions());
    if (!p_dec->DefineInitialConditions(p_ampl, blob)) {
      m_fails_Ampls++;
      return Return_Value::Retry_Event;
    }
  }
  while (p_ampl->Prev()) p_ampl=p_ampl->Prev();
  if (p_me->Process()->Info().m_ckkw&1) {
    auto wgtmap = (*p_hard)["WeightsMap"]->Get<Weights_Map>();
    wgtmap *= m_lkfweightsmap;
    p_hard->AddData("WeightsMap",new Blob_Data<Weights_Map>(wgtmap));
    if (p_me->EventGenerationMode()!=0) {
      const auto disc = ran->Get();
      const auto abswgt = std::abs(m_lkfweightsmap.Nominal());
      if (abswgt < disc) {
        return Return_Value::New_Event;
      }
      m_lkfweightsmap /= Min(1.0, abswgt);
      wgtmap /= Min(1.0, abswgt);
    }
    p_hard->AddData("WeightsMap",new Blob_Data<Weights_Map>(wgtmap));
  }
  if (!p_shower->GetShower()->PrepareShower(p_ampl)) {
    m_fails_Ampls++;
    return Return_Value::New_Event;
  }
  return Return_Value::Success;
}

Return_Value::code
Perturbative_Interface::DefineTrivialInitialConditions(ATOOLS::Blob* blob)
{
  if (blob==NULL) {
    msg_Error()<<METHOD<<"(): Signal process not found."<<std::endl;
    return Return_Value::Error;
  }
  if (blob->NInP()==2 && blob->NOutP()==2) {
    if (!blob->InParticle(0)->Flav().Strong() &&
	!blob->InParticle(1)->Flav().Strong() &&
	blob->OutParticle(0)->Flav().Strong() &&
	blob->OutParticle(1)->Flav().Strong()) {
      if (blob->OutParticle(0)->Flav().IsQuark() &&
	  !blob->OutParticle(0)->Flav().IsAnti()) {
	blob->OutParticle(0)->SetFlow(1,-1);
	blob->OutParticle(1)->SetFlow(2,blob->OutParticle(0)->GetFlow(1));
      }
      else if (blob->OutParticle(0)->Flav().IsGluon()) {
	for (size_t i=0;i<2;i++) {
	  blob->OutParticle(0)->SetFlow(i+1,-1);
	  blob->OutParticle(1)->SetFlow(2-i,blob->OutParticle(0)->GetFlow(i+1));
	}
      }
    }
  }
  return Return_Value::Nothing;
}


bool Perturbative_Interface::LocalKFactor(ATOOLS::Cluster_Amplitude* ampl)
{
  if (m_globalkfac) {
    m_lkfweightsmap *= m_globalkfac;
    return true;
  }
  DEBUG_FUNC(ampl->Legs().size());
  Process_Vector procs(p_me->AllProcesses());
  Process_Base::SortFlavours(ampl);
  while (ampl->Next()!=NULL) {
    ampl=ampl->Next();
    Process_Base::SortFlavours(ampl);
    if (m_bbarmode&mets_bbar_mode::lowestmulti) {
      if (ampl->Next() && ampl->Legs().size()>m_nmaxkfac) continue;
      Single_Process *proc(ampl->Proc<Single_Process>());
      if (ampl->Legs().size()-ampl->NIn()>
	  proc->Info().m_fi.NMinExternal()) break;
    }
    for (int i=procs.size()-1; i>=0; --i) {
      MCatNLO_Process* mcnloproc=dynamic_cast<MCatNLO_Process*>(procs[i]);
      if (mcnloproc) {
        Weights_Map K = mcnloproc->LocalKFactor(*ampl);
	if (K.Nominal()==0.0 || dabs(K.Nominal())>m_maxkfac) continue;
        m_lkfweightsmap *= K;
        return true;
      }
    }
  }
  // no process found along ampl
  return false;
}

bool Perturbative_Interface::FillBlobs()
{
  if (p_hard==NULL) return false;
  Blob *sblob = new Blob();
  sblob->SetType(btp::Shower);
  sblob->SetStatus(blob_status::needs_showers);
  sblob->SetId();
  sblob->SetPosition(p_hard->Position());
  if (p_shower->On()) {
    if (!p_hd) {
      for (int i(0);i<p_hard->NInP();++i)
	sblob->AddToOutParticles(p_hard->InParticle(i));
      for (size_t j(0);j<p_bloblist->size();++j) {
        Blob *cb((*p_bloblist)[j]);
        if (cb->Has(blob_status::needs_showers))
          for (int i(0);i<cb->NOutP();++i)
            if (cb->OutParticle(i)->DecayBlob()==NULL)
              sblob->AddToInParticles(cb->OutParticle(i));
      }
    }
    else {
      for (int i(0);i<p_hard->NOutP();++i) {
	if (!(p_hard->OutParticle(i)->GetFlow(1)==0 &&
	      p_hard->OutParticle(i)->GetFlow(2)==0))
	  sblob->AddToInParticles(p_hard->OutParticle(i));
      }
    }
  }
  p_bloblist->push_back(sblob);
  p_shower->FillBlobs(p_bloblist);
  // leptons YFS radiated from go to their QED_Radiation blob, not the shower
  for (int i(0);i<p_hard->NOutP();++i) {
    const Particle *rad(p_hard->OutParticle(i));
    const Blob *qed(rad->DecayBlob());
    if (qed==NULL || qed->Type()!=btp::QED_Radiation ||
        qed->TypeSpec()!="YFS_FSR") continue;
    for (int j(0);j<sblob->NOutP();++j) {
      Particle *copy(sblob->OutParticle(j));
      if (copy->Flav()==rad->Flav() &&
          IsEqual(copy->Momentum(),rad->Momentum(),1.e-6)) {
        sblob->DeleteOutParticle(copy);
        break;
      }
    }
  }
  return true;
}

int Perturbative_Interface::PerformShowers()
{
  PDF::Shower_Base *csh(p_shower->GetShower());
  int stat=csh->PerformShowers();
  if ((*p_hard)["WeightsMap"]!=NULL) {
    m_weightsmap["Sudakov"] = csh->WeightsMap()["Sudakov"];
    m_weightsmap["QCUT"]    = csh->WeightsMap()["QCUT"];
    m_weightsmap["All"]     = csh->WeightsMap()["Sudakov"];
    m_weightsmap["Main"]    = Weights {Variations_Type::qcd,
                                       csh->WeightsMap()["Sudakov"].Nominal()};
    auto wgtmap = (*p_hard)["WeightsMap"]->Get<Weights_Map>();
    wgtmap *= m_weightsmap;
    p_hard->AddData("WeightsMap",new Blob_Data<Weights_Map>(wgtmap));
  }
  return stat;
}

int Perturbative_Interface::PerformDecayShowers()
{
  return p_shower->GetShower()->PerformDecayShowers();
}

void Perturbative_Interface::CleanUp()
{
  if (p_me && p_me->Process())
    p_me->Process()->Generator()->SetMassMode(0);
  if (p_mi && p_mi->Process())
    p_mi->Process()->Generator()->SetMassMode(0);
  p_shower->CleanUp();
}

