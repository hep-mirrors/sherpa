#include "ATOOLS/Phys/Flavour.H"
#include "ATOOLS/Phys/NLO_Types.H"
#include "PHASIC++/Process/Process_Info.H"
#include "PHASIC++/Process/YFS_Process.H"

#include "ATOOLS/Phys/Cluster_Amplitude.H"
#include "PHASIC++/Main/Process_Integrator.H"
#include "PHASIC++/Main/Phase_Space_Handler.H"
#include "PHASIC++/Process/ME_Generator_Base.H"
#include "PHASIC++/Process/ME_Generators.H"
#include "PHASIC++/Scales/Scale_Setter_Base.H"
#include "PHASIC++/Selectors/Combined_Selector.H"
#include "PHASIC++/Process/Single_Process.H"
#include "MODEL/Main/Running_AlphaS.H"
#include "MODEL/Main/Single_Vertex.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include <set>
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Phys/Hard_Process_Variation_Generator.H"
#include "ATOOLS/Phys/Weight_Info.H"
#include "SHERPA/SoftPhysics/Resonance_Finder.H"


#include <cassert>
#include <cstddef>

using namespace ATOOLS;
using namespace PHASIC;
using namespace PDF;

using namespace SHERPA;
using namespace MODEL;
using namespace std;

YFS_Process::YFS_Process
(ME_Generators& gens, NLOTypeStringProcessMap_Map *pmap):
  m_gens(gens), p_yfs(NULL),
  p_bornproc(NULL), p_realproc(NULL), p_virtproc(NULL),
  p_realvirtproc(NULL), p_realrealproc(NULL), p_vv(NULL),
  p_yfsvirt(NULL), p_yfsreal(NULL), p_yfsrealvirt(NULL), p_yfsrealreal(NULL),
  p_yfsvv(NULL)
{
  m_lastxs= 0.0;
  RegisterDefaults();
  static bool ref(false);
  p_apmap = pmap;
}

YFS_Process::~YFS_Process() {
  // CalculateTotalXSec borrows the born process's integrator. Otherwise the
  // integrator created by Process_Base is still owned by the base class.
  if (p_bornproc && p_int == p_bornproc->Integrator()) p_int = NULL;
  if (p_bornproc) delete p_bornproc;
  if (p_realproc) delete p_realproc;
  if (p_virtproc) delete p_virtproc;
  if (p_realrealproc) delete p_realrealproc;
  if (p_realvirtproc) delete p_realvirtproc;
  if (p_vv) delete p_vv;
  // ME providers for this process's YFS corrections; the shared NLO_Base only
  // borrows them, so they are released here.
  if (p_yfsvirt) delete p_yfsvirt;
  if (p_yfsreal) delete p_yfsreal;
  if (p_yfsrealvirt) delete p_yfsrealvirt;
  if (p_yfsrealreal) delete p_yfsrealreal;
  for (size_t n(0); n < m_yfsrealn.size(); ++n)
    if (m_yfsrealn[n]) delete m_yfsrealn[n];
  for (size_t n(0); n < m_realnprocs.size(); ++n)
    if (m_realnprocs[n]) delete m_realnprocs[n];
  if (p_yfsvv) delete p_yfsvv;
  // p_yfs is NOT deleted: every process is handed the one handler owned by
  // Initialization_Handler, so deleting it here was a double free as soon as
  // there was more than one process.
  if (p_apmap) delete p_apmap;
}

namespace {

  std::string FlavourKey(const ATOOLS::Flavour_Vector &fl)
  {
    std::string key;
    for (const ATOOLS::Flavour &f : fl) key += ATOOLS::ToString((long)f) + ",";
    return key;
  }

  //! every YFS process of the run by its flavours, for UnderlyingBorn()
  std::map<std::string, PHASIC::YFS_Process*> &YFSProcesses()
  {
    static std::map<std::string, PHASIC::YFS_Process*> procs;
    return procs;
  }

  /*
    The flavours of the 2 -> 2 Born under a final state with QCD partons: the
    beams and the one quark pair, with the gluons dropped. Empty when there is
    nothing to drop. More than one quark pair has no unique underlying Born
    without a clustering history: refused.
  */
  ATOOLS::Flavour_Vector UnderlyingBornFlavours(const ATOOLS::Flavour_Vector &fl)
  {
    ATOOLS::Flavour_Vector born(fl.begin(), fl.begin() + 2);
    // a container multiplicity (e.g. 93 93 93): the container 2 -> 2, the
    // channel's quark pair is picked per event (Underlying_Born::ChannelFlavours)
    bool allcontainer(fl.size() > 4);
    for (size_t i(2); i < fl.size(); ++i)
      if (fl[i].Size() < 2 || !fl[i].Includes(ATOOLS::Flavour(kf_gluon))) allcontainer = false;
    if (allcontainer) {
      born.push_back(fl[2]);
      born.push_back(fl[3]);
      return born;
    }
    size_t ngluons(0);
    for (size_t i(2); i < fl.size(); ++i) {
      if (fl[i].IsGluon()) ++ngluons;
      else born.push_back(fl[i]);
    }
    if (ngluons == 0) return ATOOLS::Flavour_Vector();
    size_t nquarks(0);
    for (size_t i(2); i < born.size(); ++i) if (born[i].Strong()) ++nquarks;
    if (born.size() != 4 || nquarks != 2 || born[2] != born[3].Bar())
      THROW(not_implemented, "YFS ISR on an underlying Born needs a final state of"
            " one quark pair and gluons.");
    return born;
  }

}

void YFS_Process::Init(const Process_Info &pi,
                       BEAM::Beam_Spectra_Handler *const beam,
                       PDF::ISR_Handler *const isr,
                       YFS::YFS_Handler *const yfs, const int mode)
{
  for (size_t beam=0;beam<2;++beam) {
      yfs->SetInFlav(pi.ExtractFlavours()[beam]);
  }
  Process_Info mpi(pi);
  mpi.m_special+=" YFS";
  m_gens.InitializeProcess(mpi, true);
  p_yfs = yfs;
  PRINT_VAR(pi.ExtractFlavours());
  p_yfs->resetparticles();
  p_yfs->SetFlavours(pi.ExtractFlavours());
  Process_Info ypi(pi), vpi(pi);
  if (pi.m_fi.m_nlocpl[0] != 0) THROW(not_implemented, "YFS cannot do NLO QCD.");
  if (pi.Has(nlo_type::rsub) || pi.Has(nlo_type::vsub)) {
    THROW(fatal_error, "YFS subtraction terms cannot be seperated. Only use BVR in NLO_Part");
  }
  m_name = GenerateName(ypi.m_ii, ypi.m_fi);
  Process_Base::Init(ypi, beam, isr, yfs);
  // The Born process is always constructed -- the phase space is generated
  // from it. But when 'B' is absent from NLO_Part the Born must not enter the
  // YFS weight: that happens when an additional process with explicit extra
  // photons is added to supply RR/RV, where this process's Born is already
  // counted as the real correction of the Born-level process.
  // NB nlo_type::lo is 0, so a plain LO process (no NLO_Part given) has no
  // 'B' bit set either -- it must not be caught here.
  m_noborn = pi.m_fi.m_nlotype != nlo_type::lo && !pi.Has(nlo_type::born);
  p_bornproc = InitProcess(ypi, nlo_type::born, false);
  p_yfs->SetNLOType(nlo_type::born);
  if (pi.Has(nlo_type::real)) {
    Process_Info rpi(pi); // real process info
    for (size_t i = 0; i < pi.m_fi.m_nlocpl.size(); ++i)
    {
      rpi.m_maxcpl[i] += rpi.m_fi.m_nlocpl[i];
    }
    // electron-ion running: the real photon couples to the lepton line only
    // (QED on the lepton line, no quark-line or interference pieces)
    rpi.m_fi.m_ps.push_back(Subprocess_Info(p_yfs->LeptonHadron() ? kf_ISR_photon
                                                                : kf_photon, "", ""));
    p_realproc = InitProcess(rpi, nlo_type::real, false);
    // The real correction evaluates one partonic subprocess, which
    // YFS_Handler::SetChannelFlavours picks per channel, but only with ISR
    // (see there); the final-state masses enter the photon phase space
    // otherwise.
    if (p_realproc->IsGroup() && p_realproc->Size() > 1 &&
        p_yfs->Mode() != YFS::yfsmode::isr && !p_yfs->LeptonHadron())
      THROW(not_implemented, "YFS real corrections with a container final "
            "state (e.g. 93) need YFS: MODE: ISR; otherwise list the "
            "processes one by one (e.g. 11 -11 -> 1 -1, 11 -11 -> 2 -2, ...).");
    p_realproc->SetParent(this);
    if (p_yfs->EnsureNLO()->NeedsRealProvider()) {
      p_yfsreal = new YFS::Real(rpi);
      p_yfsreal->SetProc(p_realproc);
    }
    p_yfs->SetNLOType(nlo_type::real);
  }
  if (pi.Has(nlo_type::loop)) {
    vpi.m_fi.SetNLOType(nlo_type::loop);
    // Process_Base::Init(vpi, beam, isr, yfs);
    p_virtproc = InitProcess(vpi, nlo_type::loop, false);
    p_virtproc->FillProcessMap(p_apmap);
    // p_virtproc->p_mapproc=NULL
    p_virtproc->SetParent(this);
    p_virtproc->SetLookUp(false);
    // "Internal" is the Process_Info default, i.e. no Loop_Generator in the
    // card; anything else is a real external provider the user asked for.
    const bool extloop(vpi.m_loopgenerator != "" &&
                       vpi.m_loopgenerator != "Internal");
    /*
      A single-emitter YFS: MODE builds only that side's dipoles (in ISR mode
      YFS_Handler::CalculateFSR returns before MakeDipoles: no FF, no IF), so
      the virtual subtraction removes only that side's IR structure, while an
      external provider's one-loop amplitude has both vertices and the
      initial-final boxes. Refused: the O(alpha) virtual would carry
      unsubtracted final- (or initial-) state pieces. ACRAIC's own virtual
      (ACRAIC_Virtual: acraic, no Loop_Generator) follows the mode.
    */
    // only when the switched-off side is charged: MODE ISR is the right
    // physics for a neutral final state (nu nu, gamma gamma, H nu nu)
    const Flavour_Vector vfl(vpi.ExtractFlavours());
    const size_t vnin(vpi.m_ii.NExternal());
    bool chargedin(false), chargedout(false);
    for (size_t i(0); i < vfl.size(); ++i)
      if (vfl[i].Charge() != 0.) (i < vnin ? chargedin : chargedout) = true;
    // Loop_Generator ISR (EXTRA_XS/NLO/ISRVirtual.C) is the initial-state vertex
    // only, which is what MODE ISR subtracts
    const bool fullloop(extloop && vpi.m_loopgenerator != "ISR");
    if (fullloop && ((p_yfs->Mode() == YFS::yfsmode::isr && chargedout) ||
                     (p_yfs->Mode() == YFS::yfsmode::fsr && chargedin)))
      THROW(fatal_error, std::string("YFS: MODE ") +
            (p_yfs->Mode() == YFS::yfsmode::isr ? "ISR" : "FSR") +
            " with Loop_Generator " + vpi.m_loopgenerator + ": the loop "
            "provider computes the full one-loop amplitude (both vertices and "
            "the initial-final boxes) but only the " +
            (p_yfs->Mode() == YFS::yfsmode::isr ? "initial" : "final") +
            "-state dipoles are subtracted. Use MODE ISRFSR, or drop the "
            "Loop_Generator and use ACRAIC's own virtual (ACRAIC_Virtual: acraic).");
    p_yfs->EnsureNLO()->SetVirtualRequested(true);
    if (p_yfs->EnsureNLO()->NeedsVirtualProvider(extloop)) {
      p_yfsvirt = new YFS::Virtual(vpi);
      p_yfsvirt->SetProc(p_bornproc);
    }
    p_yfs->SetNLOType(nlo_type::loop);
  }
  if (pi.Has(nlo_type::rvirt)) {
    Process_Info rvpi(pi);
    for (size_t i = 0; i < pi.m_fi.m_nlocpl.size(); ++i)
    {
      rvpi.m_maxcpl[i] += rvpi.m_fi.m_nlocpl[i];
      rvpi.m_mincpl[i] += rvpi.m_fi.m_nlocpl[i];
    }
    rvpi.m_fi.m_ps.push_back(Subprocess_Info(kf_photon, "", ""));
    p_realvirtproc = InitProcess(rvpi, nlo_type::rvirt, false);
    p_yfsrealvirt = new YFS::RealVirtual(rvpi);
    p_yfsrealvirt->SetProc(p_realvirtproc);
    p_yfs->SetNLOType(nlo_type::loop);
  }
  if (pi.Has(nlo_type::realreal)) {
    Process_Info rrpi(pi);
    for (size_t i = 0; i < pi.m_fi.m_nlocpl.size(); ++i)
    {
      rrpi.m_maxcpl[i] += rrpi.m_fi.m_nlocpl[i]+rrpi.m_fi.m_nlocpl[i];
      rrpi.m_mincpl[i] += rrpi.m_fi.m_nlocpl[i]+rrpi.m_fi.m_nlocpl[i];
    }
    rrpi.m_fi.m_ps.push_back(Subprocess_Info(kf_photon, "", ""));
    rrpi.m_fi.m_ps.push_back(Subprocess_Info(kf_photon, "", ""));
    p_realrealproc = InitProcess(rrpi, nlo_type::real, false);
    if (!p_yfsreal) {
      msg_Error() << "No real corrections matrix element provider found.\n"
                  << "    Double-real (RR) subtraction terms for NNLO cannot be\n"
                  << "    constructed without them. Check that the real correction\n"
                  << "    process has been set up and linked correctly before\n"
                  << "    initialising the NNLO subtraction.\n";
      THROW(fatal_error, "Missing real corrections provider for NNLO RR subtraction");
    }
    p_yfsrealreal = new YFS::RealReal(rrpi);
    p_realrealproc->SetParent(this);
    p_yfsrealreal->SetProc(p_realrealproc);
    p_yfs->SetNLOType(nlo_type::realreal);

    /*
      Everything above the double real, built by the SAME recipe with a
      different number of photon legs. There is deliberately no new nlo_type
      bit: nlo_type::realreal already means "fixed-order real corrections
      beyond one photon", and how far beyond is a YFS question, answered by
      YFS: NLO_MAX_PHOTONS (default 2, i.e. nothing new is built unless asked).

      Comix supplies these matrix elements - measured, e+e- -> mu-mu+ 3gamma
      builds and integrates - so the ceiling here is cost and numerical
      conditioning, not availability.
    */
    // ACRAIC: TREE_BETA_MAX can ask for more than YFS.NLO's R_n uses
    const size_t nmax(YFS::NLO_Base::RequestedMaxProviderPhotons());
    m_yfsrealn.resize(nmax+1, NULL);
    m_realnprocs.resize(nmax+1, NULL);
    for (size_t n(3); n <= nmax; ++n) {
      Process_Info npi(pi);
      for (size_t i(0); i < pi.m_fi.m_nlocpl.size(); ++i) {
        npi.m_maxcpl[i] += n * npi.m_fi.m_nlocpl[i];
        npi.m_mincpl[i] += n * npi.m_fi.m_nlocpl[i];
      }
      for (size_t j(0); j < n; ++j)
        npi.m_fi.m_ps.push_back(Subprocess_Info(kf_photon, "", ""));
      Process_Base *proc(InitProcess(npi, nlo_type::real, false));
      if (proc == NULL) {
        msg_Error()<<METHOD<<"(): could not build the "<<n
                   <<"-photon real process; stopping at "<<(n-1)<<".\n";
        break;
      }
      proc->SetParent(this);
      YFS::Real_Correction *rc(new YFS::Real_Correction(npi, n));
      rc->SetProc(proc);
      m_realnprocs[n] = proc;
      m_yfsrealn[n]   = rc;
      msg_Info()<<METHOD<<"(): built the "<<n<<"-photon real correction.\n";
    }
  }
  if (pi.Has(nlo_type::rvirt)) {
    /*
      ACRAIC: LOOP_BETA_MAX >= 2: the one-loop amplitude with n real photons,
      by the same recipe (RealVirtual takes the photons from the
      Process_Info and adds the loop order itself). Its process is for the
      NLO cuts only; the value comes from RV_Generator (Recola in practice:
      OpenLoops has no e+e- -> f fbar gamma gamma loop library).
    */
    const size_t nl(YFS::NLO_Base::RequestedMaxLoopPhotons());
    m_yfsrealvirtn.resize(nl+1, NULL);
    m_realvirtnprocs.resize(nl+1, NULL);
    for (size_t n(2); n <= nl; ++n) {
      Process_Info npi(pi);
      for (size_t i(0); i < pi.m_fi.m_nlocpl.size(); ++i) {
        npi.m_maxcpl[i] += n * npi.m_fi.m_nlocpl[i];
        npi.m_mincpl[i] += n * npi.m_fi.m_nlocpl[i];
      }
      for (size_t j(0); j < n; ++j)
        npi.m_fi.m_ps.push_back(Subprocess_Info(kf_photon, "", ""));
      // the cuts process: the n-photon tree the double real (n = 2) or the
      // real-n providers (n >= 3) already built, so that no new process is
      // initialised - a new Comix process consumes random numbers and moved
      // every later event (LOOP_BETA_MAX 2 vs 1 not bit-identical, 2026-10-10)
      Process_Base *proc(n == 2 ? p_realrealproc
                         : (n < m_realnprocs.size() ? m_realnprocs[n] : NULL));
      const bool own(proc == NULL);
      if (own) proc = InitProcess(npi, nlo_type::real, false);
      if (proc == NULL)
        THROW(fatal_error, "ACRAIC: LOOP_BETA_MAX "+ToString(nl)+": could not build the "
              +ToString(n)+"-photon process for the one-loop provider's cuts.");
      if (own) proc->SetParent(this);
      m_realvirtnprocs[n] = proc;
      m_yfsrealvirtn[n] = new YFS::RealVirtual(npi);   // throws if no provider
      m_yfsrealvirtn[n]->SetProc(proc);
      msg_Info()<<METHOD<<"(): built the "<<n<<"-photon one-loop provider ("
                <<m_yfsrealvirtn[n]->ActiveGenName()<<").\n";
    }
  }
  if(pi.Has(nlo_type::vv)) {
    Process_Info vvpi(pi);
    for(size_t i=0;  i < pi.m_fi.m_nlocpl.size(); ++i)
    {
      vvpi.m_maxacpl[i] += vvpi.m_fi.m_nlocpl[i]+vvpi.m_fi.m_nlocpl[i];
      vvpi.m_mincpl[i] += vvpi.m_fi.m_nlocpl[i]+vvpi.m_fi.m_nlocpl[i];
    }
    // no process of its own: the double virtual lives on the Born
    // kinematics, so the Born process supplies the cuts (a separate Comix
    // process of type vv at the doubled couplings does not exist)
    p_yfsvv = new YFS::VirtualVirtual(vvpi);
    p_yfsvv->SetProc(p_bornproc);
  }
  p_bornproc->SetLookUp(false);
  p_bornproc->SetSelected(this);
  YFSProcesses()[FlavourKey(Flavours())] = this;
  if (p_yfs->UseACRAIC() && p_yfs->Mode() == YFS::yfsmode::isr)
    m_underlyingflavs = UnderlyingBornFlavours(Flavours());
  // The handler is shared with every other process, so hand it this process's
  // providers now and again whenever this process becomes the selected one.
  // The underlying Born may not be set up yet: it is looked up on first use.
  // the shared handler's NLO type is this process's from here on (ActivateProviders)
  m_yfsnlotype = p_yfs->NLOType();
  ActivateProviders();
  p_yfs->NoteProcessParts();
  p_yfs->resetparticles();
  p_yfs->SetFlavours(Flavours());
  FindResonances();
}

void YFS_Process::MakeActive()
{
  // Everything the shared YFS_Handler holds that is process specific is
  // (re)pointed here: the flavours/particles and the NLO ME providers. Keep
  // these two in step -- a handler carrying one process's flavours and
  // another's loop ME is how the multi-process breakage showed up.
  // The providers and groups go first: setting the flavours points ACRAIC and
  // the real providers at this process's channel inside them, and with
  // several process blocks the handler still holds the previous block's.
  p_yfs->SetUnderlyingBorn(UnderlyingBorn());
  ActivateProviders();
  p_yfs->resetparticles();
  p_yfs->SetFlavours(Flavours());
}

void YFS_Process::ActivateProviders()
{
  p_yfs->SetNLOType(m_yfsnlotype);
  p_yfs->EnsureNLO()->SetProviders(p_yfsvirt, p_yfsreal, p_yfsrealvirt,
                             p_yfsrealreal, p_yfsvv);
  for (size_t n(3); n < m_yfsrealn.size(); ++n)
    p_yfs->EnsureNLO()->SetRealProvider(n, m_yfsrealn[n]);
  for (size_t n(2); n < m_yfsrealvirtn.size(); ++n)
    p_yfs->EnsureNLO()->SetRealVirtualProvider(n, m_yfsrealvirtn[n]);
  // Processes whose Comix amplitudes ACRAIC can use instead of hand-coding the
  // spin structure (see Acraic_Base::ComixBornAmplitude).
  p_yfs->SetAcraicProcs(p_bornproc, p_realproc);
  p_yfs->SetNoBorn(m_noborn);
}

double YFS_Process::BornXS(const Vec4D_Vector &p, const Flavour_Vector &fl)
{
  // As the underlying Born of another process this one never sees its own
  // events, so its selectors are run here: Comix evaluates nothing (and
  // ACRAIC's Born spin amplitudes would be stale) while their result is false.
  Process_Base *born(BornChannel(p_bornproc, fl));
  if (!born->Trigger(p)) return 0.;
  return born->Get<Single_Process>()->Partonic(p, Variations_Mode::nominal_only);
}

/*
  The member of the Born group proc with the flavours fl (the final state as
  a set): a container process (e.g. 93 93) is a group of partonic channels.
  A single process is returned as it is.
*/
Process_Base *YFS_Process::BornChannel(Process_Base *proc, const Flavour_Vector &fl)
{
  if (!proc->IsGroup()) return proc;
  std::multiset<long> want;
  for (size_t i(2); i < fl.size(); ++i) want.insert((long)fl[i]);
  for (size_t i(0); i < proc->Size(); ++i) {
    Process_Base *c(BornChannel((*proc)[i], fl));
    if (c == nullptr || c->IsGroup()) continue;
    const Flavour_Vector &cf(c->Flavours());
    if (cf.size() != fl.size() || cf[0] != fl[0] || cf[1] != fl[1]) continue;
    std::multiset<long> have;
    for (size_t j(2); j < cf.size(); ++j) have.insert((long)cf[j]);
    if (have == want) return c;
  }
  if (proc == p_bornproc)
    THROW(fatal_error, "YFS: " + proc->Name() + " has no channel with the "
          "underlying Born's flavours.");
  return nullptr;
}

const YFS::YFS_Handler::Underlying_Born *YFS_Process::UnderlyingBorn()
{
  if (m_underlyingflavs.empty()) return nullptr;
  if (!m_underlying) {
    auto donor(YFSProcesses().find(FlavourKey(m_underlyingflavs)));
    if (donor == YFSProcesses().end())
      THROW(fatal_error, "YFS: " + Name() + " takes its QED weight from the"
            " underlying Born, which is not a process of this run. Add it (with"
            " multi-jet merging, the lowest multiplicity).");
    YFS_Process *born(donor->second);
    m_underlying.reset(new YFS::YFS_Handler::Underlying_Born);
    m_underlying->m_flavs = m_underlyingflavs;
    m_underlying->m_activate = [born]() { born->ActivateProviders(); };
    m_underlying->m_restore = [this]() { ActivateProviders(); };
    m_underlying->m_born = [born](const Vec4D_Vector &p, const Flavour_Vector &fl)
      { return born->BornXS(p, fl); };
  }
  return m_underlying.get();
}

Process_Base* YFS_Process::InitProcess
(const Process_Info &pi, nlo_type::code nlotype, const bool real)
{
  Process_Info cpi(pi);
  cpi.m_fi.SetNLOType(nlotype);
  /*
    Every process YFS builds gets the YFS Comix currents
    (METOOLS/Currents/YFS_Stable_Current.H). YFS: COMIX_STABLE_PROPAGATORS:
    the real-emission processes also take their propagators' p^2 from
    cancellation-free external invariants (arXiv:2406.07671).
  */
  static const bool stable(Settings::GetMainSettings()["YFS"]
                           ["COMIX_STABLE_PROPAGATORS"].SetDefault(false).Get<bool>());
  cpi.m_special+=" YFS";
  if (stable && nlotype==nlo_type::real) cpi.m_special+=" YFSStable";
  Process_Base* proc = m_gens.InitializeProcess(cpi, false);
  if (!proc)
  {
    std::stringstream msg;
    msg_Error()<< METHOD <<": Unable to initialize process:\n" << cpi;
    THROW(fatal_error,  msg.str());
  }
  return proc;
}

bool YFS_Process::CalculateTotalXSec(const std::string &resultpath,
                                     const bool create)
{
  if (p_int != p_bornproc->Integrator()) delete p_int;
  p_int = p_bornproc->Integrator();
  p_int->Reset();
  auto psh = p_int->PSHandler();
  MakeActive();
  psh->InitCuts();
  psh->CreateIntegrators();
  p_int->SetResultPath(resultpath);
  p_int->ReadResults();
  exh->AddTerminatorObject(p_int);
  double var(p_int->TotalVar());
  msg_Info() << METHOD << "(): Calculate xs for '"
             << m_name <<  std::endl;
  double totalxsborn(psh->Integrate() / rpa->Picobarn());
  // With YFS: Integrate_NLO false (default) CalculateBeta() returns at once
  // while integrating, so the number above is crude x e^Y (the YFS.LO level):
  // no ACRAIC or YFS.NLO correction. Say so next to it.
  if (p_yfs && p_yfs->Mode() != YFS::yfsmode::off && !p_yfs->IntegrateNLO())
    msg_Info()<<METHOD<<"(): YFS: this integrated cross section is the crude "
              <<"YFS level (crude x e^Y) without the ACRAIC / YFS.NLO "
              <<"correction, which is applied in event generation "
              <<"(YFS: Integrate_NLO false). The corrected cross section is "
              <<"the mean event weight of the generated events."
              <<std::endl;
  if (!IsEqual(totalxsborn, p_int->TotalResult())) {
    msg_Error() << "Result of PS-Integrator and summation do not coincide!\n"
                << "  '" << m_name << "': " << totalxsborn
                << " vs. " << p_int->TotalResult() << std::endl;
    }
  if (p_int->Points()) {
    p_int->SetTotal();
    if (var == p_int->TotalVar()) {
      exh->RemoveTerminatorObject(p_int);
      return 1;
    }
    p_int->StoreResults();
    exh->RemoveTerminatorObject(p_int);
    return 1;
    }
  exh->RemoveTerminatorObject(p_int);
  return 0;
}


 ATOOLS::Weights_Map YFS_Process::Differential(const Vec4D_Vector& p,
                                         Variations_Mode varmode) {
  THROW(fatal_error,"Invalid function call");
}

void YFS_Process::InitPSHandler(const double &maxerror,
                                const std::string eobs,
                                const std::string efunc) {
  if (!p_bornproc) return;
  p_bornproc->InitPSHandler(maxerror, eobs, efunc);
  p_bornproc->Integrator()->SetPSHandler
  (p_bornproc->Integrator()->PSHandler());
}


Cluster_Amplitude *YFS_Process::CreateAmplitude(const NLO_subevt *sub) const
{
  Cluster_Amplitude *ampl = Cluster_Amplitude::New();
  ampl->SetNIn(m_nin);
  PRINT_INFO(p_realproc->Generator());
  ampl->SetMS(p_realproc->Generator());
  ampl->SetMuF2(sub->m_mu2[stp::fac]);
  ampl->SetMuR2(sub->m_mu2[stp::ren]);
  Int_Vector ci(sub->m_n, 0), cj(sub->m_n, 0);
  for (size_t i = 0; i < sub->m_n; ++i) {
    ampl->CreateLeg(i < m_nin ? -sub->p_mom[i] : sub->p_mom[i],
                    i < m_nin ? sub->p_fl[i].Bar() : sub->p_fl[i],
                    ColorID(ci[i], cj[i]), sub->p_id[i]);
    if (!sub->IsReal() && sub->p_id[i] & (1 << sub->m_i)) {
      if ((sub->p_id[i] & (1 << sub->m_j)) == 0)
        THROW(fatal_error, "Internal error");
      ampl->Legs().back()->SetK(1 << sub->m_k);
    }
  }
  ampl->Decays() = *sub->p_dec;
  return ampl;
}




/*
  The share of the group's event weight that the selected channel carries:
  its part of the nominal, Last(channel)/Last(group). An event the nominal
  vetoes (MEPS: a jet resolved between Q_cut x 0.5 and Q_cut) has a zero
  nominal but non-zero variation columns (QCUT0.5). Its nominal share is
  undefined, and setting it to zero erased those columns; the channel's
  selection probability is used instead. Any share that sums to one over
  the channels keeps every column unbiased, as the Matrix_Element_Handler
  divides by the selection probability.
*/
double YFS_Process::ChannelShare(Process_Base *group, Process_Base *channel,
                                 const double selprob) const
{
  if (group->Last() != 0.0) return channel->Last() / group->Last();
  return selprob;
}

void YFS_Process::SelectBornChannel(Weight_Info *winfo, const int wmode)
{
  /*
    The Born group is integrated as a whole, so Process_Group::OneEvent never
    picks a partonic channel, and the shower interface and the event blob need
    a Single_Process with the right flavours and colours. Pick one here the
    way Process_Group::OneEvent does: with probability SelectionWeight(child) /
    sum of them, the children's integrators being filled from the group's
    points by Process_Integrator::AddPoint. The event then carries the child's
    share of the group weight, Last(child)/Last(group), and the
    Matrix_Element_Handler divides by the child's selection weight as for any
    group, which together reproduces the group sum on average.

    YFS: CHANNEL_SELECTION picks the child:
      point_weight (default): with probability |Last(child)| / sum |Last| at
        this phase-space point, the event carrying Last(child)/Last(group) / p
        and SelectionWeight(leaf)/SelectionWeight(this process), which undoes
        the Matrix_Element_Handler's division by the leaf's selection weight.
        All children are evaluated at the point anyway, so the choice adds no
        variance. A child whose integrated cross section is near zero or
        negative (fitted charm at a frozen low PDF scale in e p) is otherwise
        starved of events while being sizeable where the analysis looks.
      selection_weight: as Process_Group::OneEvent, with probability
        SelectionWeight(child) / sum of them.
  */
  enum class channel_selection { point_weight, selection_weight };
  static const channel_selection chsel(
    Settings::GetMainSettings()["YFS"]["CHANNEL_SELECTION"]
    .SetDefault("point_weight").Get<std::string>() == "selection_weight"
    ? channel_selection::selection_weight : channel_selection::point_weight);
  Process_Base *sel(p_bornproc);
  double share(1.0);
  bool pointsel(chsel == channel_selection::point_weight);
  while (sel->IsGroup() && pointsel) {
    double asum(0.0);
    for (size_t i(0); i<sel->Size(); ++i)
      if ((*sel)[i]->Integrator()->SelectionWeight(wmode) > 0.0)
        asum+=std::abs((*sel)[i]->Last());
    if (!(asum>0.0) || sel->Last()==0.0) break;
    Process_Base *next(NULL);
    double disc(asum*ran->Get()), pnext(0.0);
    for (size_t i(0); i<sel->Size(); ++i) {
      if (!((*sel)[i]->Integrator()->SelectionWeight(wmode) > 0.0)) continue;
      const double a(std::abs((*sel)[i]->Last()));
      if (!(a>0.0)) continue;
      next=(*sel)[i];
      pnext=a/asum;
      disc-=a;
      if (disc<=0.0) break;
    }
    share*=next->Last()/sel->Last()/pnext;
    sel=next;
  }
  if (pointsel && !sel->IsGroup() && sel!=p_bornproc)
    share*=sel->Integrator()->SelectionWeight(wmode)
      /Integrator()->SelectionWeight(wmode);
  while (sel->IsGroup()) {
    double sum(0.0);
    for (size_t i(0); i<sel->Size(); ++i)
      sum+=Max(0.0,(*sel)[i]->Integrator()->SelectionWeight(wmode));
    if (!(sum>0.0))
      THROW(fatal_error,"No channel of "+sel->Name()+" has a selection weight.");
    Process_Base *next(NULL);
    double nextsw(0.0);
    double disc(sum*ran->Get());
    for (size_t i(0); i<sel->Size(); ++i) {
      const double sw((*sel)[i]->Integrator()->SelectionWeight(wmode));
      if (!(sw>0.0)) continue;
      next=(*sel)[i];
      nextsw=sw;
      disc-=sw;
      if (disc<=0.0) break;
    }
    share*=ChannelShare(sel,next,nextsw/sum);
    sel=next;
  }
  p_bornproc->SetSelected(sel);
  const Vec4D_Vector &p(p_bornproc->Integrator()->Momenta());
  sel->Integrator()->SetMomenta(p);
  /*
    Single_Process::Cluster takes the amplitude of the channel's scale
    setter, which processes mapped onto each other share and which last saw
    whichever channel the group evaluated last, or an ACRAIC partition point.
    Recompute it here for this channel at the event, as evaluating the
    selected channel would in Process_Group::OneEvent.
  */
  Scale_Setter_Base *scale(sel->ScaleSetter(1));
  if (scale) {
    Process_Base *owner(scale->Process());
    owner->SetCaller(sel);
    scale->CalculateScale(p);
    owner->SetCaller(owner);
  }
  winfo->m_weightsmap*=share;
  winfo->m_dxs=sel->LastXS();
}

Weight_Info *YFS_Process::OneEvent(const int wmode,ATOOLS::Variations_Mode varmode,
                                   const int mode)
{
  auto psh = p_int->PSHandler();
  psh->InitCuts();
  MakeActive();
  p_selected = p_bornproc;
  Weight_Info *winfo(NULL);
  winfo = p_int->PSHandler()->OneEvent(this, varmode, mode);
  if (winfo) SelectBornChannel(winfo, wmode);
  return winfo;
}


void YFS_Process::FindResonances() {
  std::map<std::string, MODEL::Vertex_List> restab_map;
  Vertex_List vlist;
  FindProcessPossibleResonances(m_flavs, vlist);
  msg_Debugging() << "Process: " << this->Name() << " -> "
            << vlist.size() << " non-QCD resonances.\n";
  for (size_t k = 0; k < vlist.size(); ++k) msg_Out() << vlist[k] << endl;
  restab_map[this->Name()] = vlist;
  p_yfs->Dipoles()->SetProcResMap(restab_map);
  if(p_yfs->NLO()) p_yfs->NLO()->p_nlodipoles->SetProcResMap(restab_map);
}

void YFS_Process::OneRealEvent(){
  Weight_Info *winfo(NULL);
}



void YFS_Process::FindProcessPossibleResonances
(const Flavour_Vector& fv, MODEL::Vertex_List& vlist)
{
  const Vertex_Table *vtab(s_model->VertexTable());
  Flavour_Vector fslep;
  for (size_t i(2); i < fv.size(); ++i) {
    if (!fv[i].Strong()) fslep.push_back(fv[i]);
  }
  for (Vertex_Table::const_iterator it(vtab->begin()); it != vtab->end(); ++it) {
    if (it->first.IsOn()      && !it->first.Strong() &&
        it->first.IsMassive() && !it->first.IsDummy()) {
      for (size_t i(0); i < it->second.size(); ++i) {
        bool on(true);
        double m(it->first.Mass());
        if(it->first.Width()==0) {on = false; break;}
        Single_Vertex * v(it->second[i]);
        for (size_t j(1); j < v->in.size(); ++j) {
          if (v->dec)        { on = false; break; }
          if (v->in[j] == v->in[0].Bar()) { on = false; break; }
          if (v->in[j].IsDummy())      { on = false; break; }
          if ((m -= v->in[j].Mass()) < 0.) { on = false; break; }
          bool flavfound(false);
          for (size_t k(0); k < fslep.size(); ++k)
            if (v->in[j] == fslep[k])    { flavfound = true; break; }
          if (!flavfound)              { on = false; break; }
        }
        if (on) vlist.push_back(v);
      }
    }
  }
}


void YFS_Process::SetLookUp(const bool lookup) {
  return;
}

bool YFS_Process::InitScale() {
  return true;
}
void YFS_Process::SetScale(const Scale_Setter_Arguments &scale) {
  if (p_bornproc) p_bornproc->SetScale(scale);
  if (p_realproc) p_realproc->SetScale(scale);
  if (p_realrealproc) p_realrealproc->SetScale(scale);
  for (size_t n(0); n < m_realnprocs.size(); ++n)
    if (m_realnprocs[n]) m_realnprocs[n]->SetScale(scale);
}


void YFS_Process::SetKFactor(const KFactor_Setter_Arguments &args) {
  if (p_bornproc) p_bornproc->SetKFactor(args);
}


void YFS_Process::RegisterDefaults() {
  Scoped_Settings s{ Settings::GetMainSettings()["ISR_YFS"] };
  s["QEDMODE"].SetDefault(0);
}


void YFS_Process::SetFixedScale(const std::vector<double> &s)
{
  if (p_bornproc) p_bornproc->SetFixedScale(s);
}

bool YFS_Process::IsGroup() const
{
  return false;
}

size_t YFS_Process::Size() const
{

  return 1;
}

Process_Base *YFS_Process::operator[](const size_t &i)
{
  if (i == 1) return p_realproc;
  return p_bornproc;
}

void YFS_Process::SetSelector(const Selector_Key &key)
{
  if (p_bornproc) p_bornproc->SetSelector(key);
  if (p_realproc) p_realproc->SetSelector(key);
  if (p_realrealproc) p_realrealproc->SetSelector(key);
  for (size_t n(0); n < m_realnprocs.size(); ++n)
    if (m_realnprocs[n]) m_realnprocs[n]->SetSelector(key);
  if (p_realvirtproc) p_realvirtproc->SetSelector(key);
}



void YFS_Process::SetShower(PDF::Shower_Base *const ps)
{
  p_shower = ps;
  if (p_bornproc) p_bornproc->SetShower(ps);
  if (p_realproc) p_realproc->SetShower(ps);
  if (p_realrealproc) p_realrealproc->SetShower(ps);
  for (size_t n(0); n < m_realnprocs.size(); ++n)
    if (m_realnprocs[n]) m_realnprocs[n]->SetShower(ps);
}

void YFS_Process::SetNLOMC(PDF::NLOMC_Base *const mc)
{
  p_nlomc = mc;
  if (p_bornproc) p_bornproc->SetNLOMC(mc);
  if (p_realproc) p_realproc->SetNLOMC(mc);
  if (p_realrealproc) p_realrealproc->SetNLOMC(mc);
  for (size_t n(0); n < m_realnprocs.size(); ++n)
    if (m_realnprocs[n]) m_realnprocs[n]->SetNLOMC(mc);
}

void YFS_Process::InitializeTheReweighting(ATOOLS::Variations_Mode mode)
{
  if (mode == Variations_Mode::nominal_only)
    return;
  // Parse settings for hard process variation generators; note that this can
  // not be done in the ctor, because the matrix element handler has not yet
  // fully configured the process at this point, and some variation generators
  // might require that (an example would be EWSud)
  Settings& s = Settings::GetMainSettings();
  for (auto varitem : s["VARIATIONS"].GetItems()) {
    if (varitem.IsScalar()) {
      const auto name = varitem.Get<std::string>();
      if (name == "None") {
        return;
      } else {
        m_hard_process_variation_generators.push_back(
            Hard_Process_Variation_Generator_Getter_Function::
            GetObject(name, Hard_Process_Variation_Generator_Arguments{this})
            );
      }
    }
  }
}
