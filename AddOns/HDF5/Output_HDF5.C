#include "ATOOLS/Org/CXXFLAGS.H"

#include "SHERPA/Tools/Output_Base.H"
#include "SHERPA/Initialization/Initialization_Handler.H"
#include "SHERPA/PerturbativePhysics/Matrix_Element_Handler.H"
#include "PHASIC++/Process/Process_Base.H"
#include "PHASIC++/Process/MCatNLO_Process.H"
#include "PHASIC++/Process/ME_Generator_Base.H"
#include "PHASIC++/Main/Process_Integrator.H"
#include "PHASIC++/Main/Color_Integrator.H"
#include "PHASIC++/Main/Event_Reader.H"
#include "PHASIC++/Channels/Multi_Channel.H"
#include "PDF/Main/PDF_Base.H"
#include "MODEL/Main/Running_AlphaS.H"
#include "MODEL/Main/Model_Base.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Phys/Variations.H"
#include "ATOOLS/Org/My_MPI.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Exception.H"

#include <algorithm>

#include <highfive/H5DataSet.hpp>
#include <highfive/H5DataSpace.hpp>
#include <highfive/H5File.hpp>

using namespace SHERPA;
using namespace PHASIC;
using namespace ATOOLS;
using namespace HighFive;

namespace SHERPA {

  class Output_HDF5 : public Output_Base {

    File *p_file;
    std::map<std::string,DataSet> m_dss;
    std::vector<std::vector<double> > m_ecache, m_pcache;
    std::vector<std::vector<double> > m_necache, m_npcache;
    ATOOLS::Weights_Map m_xs, m_err;
    double m_max, m_trials;
    // sums of the nominal weights, their squares, and the trials of all
    // events, before any unweighting for the output
    double m_sumw, m_sumw2, m_sumtrials;
    std::string m_basename;
    int m_setcol, m_ncache, m_events, m_unweight, m_offset, m_nmax;
    size_t m_nweights, m_neprops, m_npprops, m_clabel;
    size_t m_nneprops, m_nnpprops;
    Matrix_Element_Handler *p_me;
    Variations *p_vars;
    std::vector<std::pair<Variations_Type,size_t> > m_wvars;
    bool m_hasnlo;

  public:

    Output_HDF5(const Output_Arguments &args):
      Output_Base("HDF5"), m_max(1.0),
      m_trials(0.0), m_sumw(0.0), m_sumw2(0.0), m_sumtrials(0.0),
      m_events(0), m_offset(0), m_nmax(0),
      m_basename(args.m_outpath+"/"+args.m_outfile)
    {
      Settings& s {Settings::GetMainSettings()};
      m_setcol = s["HDF5_SET_COLORS"].SetDefault(1).Get<int>();
      m_ncache = s["HDF5_CACHE_SIZE"].SetDefault(10000).Get<int>();
      m_unweight = s["HDF5_UNWEIGHT"].SetDefault(0).Get<int>();
      m_clabel = s["HDF5_START_COLOR_LABEL"].SetDefault(500).Get<int>();

      m_ncache=std::min(m_ncache,(int)rpa->gen.NumberOfEvents());
      p_me=args.p_init->GetMatrixElementHandler();

#if defined(USING__MPI) && defined(H5_HAVE_PARALLEL)
      MPI_Info info;
      MPI_Info_create(&info);
      for (const auto& key : s["HDF5_MPIIO_PARAMS"].GetKeys()) {
        const auto val {
            s["HDF5_MPIIO_PARAMS"][key].SetDefault("").Get<std::string>()};
	msg_Info()<<METHOD<<"(): Add MPIIO parameters '"
		  <<key<<"' -> '"<<val<<"'\n";
	MPI_Info_set(info,key.c_str(),val.c_str());
      }
      FileAccessProps fapl;
      fapl.add(MPIOFileAccess{MPI_COMM_WORLD,info});
      fapl.add(MPIOCollectiveMetadata{});
      p_file = new File(m_basename + ".hdf5",
                        File::ReadWrite | File::Create | File::Truncate, fapl);
#else
      p_file = new File(m_basename + ".hdf5",
                        File::ReadWrite | File::Create | File::Truncate);
#endif

      // Guard against a setting that will, in general, cause synchronization
      // to break in MPI runs, such that the entire run stalls.
      bool m_printmpixs {s["PRINT_MPI_XS"].Get<bool>()};
      if (m_printmpixs && mpi->MySize() > 1) {
        THROW(invalid_input,
              "`PRINT_MPI_XS: true` cannot be used when writing parton-level "
              "events to an HDF5 file. Please use `PRINT_MPI_XS: false`.");
      }
    }

    ~Output_HDF5()
    {
      m_dss.clear();
      delete p_file;
    }

    void SetXS(const ATOOLS::Weights_Map &xs,
               const ATOOLS::Weights_Map &err) override
    {
      m_xs = xs;
      m_err = err;
      m_max = 1.;
    }

    bool SetSumSqrColorsWithoutReader(Cluster_Amplitude *const ampl)
    {
      Process_Base *proc(ampl->Proc<Process_Base>());
      // The squared amplitudes of the colour orderings must be evaluated
      // in full: for an event read in, COMIX:SKIP_ME_FOR_READ_EVENTS would
      // replace them by the coupling factor, the same for all orderings.
      Event_Reader *const read(proc->EventReader());
      proc->SetEventReader(NULL);
      const bool result(SetSumSqrColors(ampl,proc));
      proc->SetEventReader(read);
      return result;
    }

    bool SetSumSqrColors(Cluster_Amplitude *const ampl,
                         Process_Base *const proc)
    {
      std::shared_ptr<Color_Integrator> colint{
          proc->Integrator()->ColorIntegrator()};
      colint->GenerateOrders();
      const Idx_Matrix &orders(colint->Orders());
      std::vector<double> psum(orders.size());
      double csum(0.0);
      for (int i(0);i<orders.size();++i) {
	int last(0), first(-1), counter(m_clabel);
	for (size_t j(0);j<orders[i].size();++j) {
	  Cluster_Leg *cl(ampl->Leg((size_t)orders[i][j]));
	  if (cl->Flav().StrongCharge()==3) {
	    last=++counter;
	    cl->SetCol(ColorID(last,0));
	  }
	  else if (cl->Flav().StrongCharge()==-3) {
	    cl->SetCol(ColorID(0,last));
	    last=0;
	  }
	  else if (cl->Flav().StrongCharge()==8) {
	    int nlast(last);
	    last=++counter;
	    cl->SetCol(ColorID(last,nlast));
	    if (nlast==0) first=j;
	  }
	  else {
	    cl->SetCol(ColorID(0,0));
	  }
	}
	if (first>=0) {
	  Cluster_Leg *fl(ampl->Leg((size_t)orders[i][first]));
	  fl->SetCol(ColorID(fl->Col().m_i,last));
	}
	msg_Debugging()<<"odering "<<orders[i]<<", first = "<<first<<"\n";
	msg_Debugging()<<*ampl<<"\n";
	if ((m_setcol&2) && first) continue;
	int valid(true);
	for (size_t j(0);j<ampl->Legs().size();++j) {
	  Cluster_Leg *fl(ampl->Leg(j));
	  if (fl->Flav().Strong() &&
	      fl->Col().m_i==fl->Col().m_j) valid=false;
	}
	if (!valid) continue;
        csum += psum[i] = dabs(
            proc->Differential(*ampl, Variations_Mode::nominal_only, 1 | 2 | 4)
                .Nominal());
        msg_Debugging()<<"sc: csum = "<<psum[i]<<"\n";
      }
      if (csum==0.0) return false;
      double disc(csum*ran->Get()), sum(0.0);
      for (size_t i(0);i<orders.size();++i)
	if ((sum+=psum[i])>=disc) {
	  msg_Debugging()<<"selected ordering "<<i<<" -> "<<orders[i]<<"\n";
	  int last(0), first(-1), counter(m_clabel);
	  for (size_t j(0);j<orders[i].size();++j) {
	    Cluster_Leg *cl(ampl->Leg((size_t)orders[i][j]));
	    if (cl->Flav().StrongCharge()==3) {
	      last=++counter;
	      cl->SetCol(ColorID(last,0));
	    }
	    else if (cl->Flav().StrongCharge()==-3) {
	      cl->SetCol(ColorID(0,last));
	      last=0;
	    }
	    else if (cl->Flav().StrongCharge()==8) {
	      int nlast(last);
	      last=++counter;
	      cl->SetCol(ColorID(last,nlast));
	      if (nlast==0) first=j;
	    }
	    else {
	      cl->SetCol(ColorID(0,0));
	    }
	  }
	  if (first>=0) {
	    Cluster_Leg *fl(ampl->Leg((size_t)orders[i][first]));
	    fl->SetCol(ColorID(fl->Col().m_i,last));
	  }
	  return true;
	}
      THROW(fatal_error,"Internal error");
    }

    void SetColors(Blob_List* blobs)
    {
      Blob *sp(blobs->FindFirst(btp::Signal_Process));
      Process_Base *proc((*sp)["Process"]->Get<Process_Base*>());
      std::shared_ptr<Color_Integrator> ci{
          proc->Integrator()->ColorIntegrator()};
      if (ci == nullptr) {
        THROW(not_implemented,
              "The matrix-element generator \"" + proc->Generator()->Name() +
                  "\" has no color integrator, which is required to select a "
                  "color for the HDF5 output. Please use e.g. \"Comix\" "
                  "instead.");
      }
      Cluster_Amplitude *ampl(Cluster_Amplitude::New());
      ampl->SetNIn(sp->NInP());
      ampl->SetProc(proc);
      ampl->SetMuF2((*sp)["Factorisation_Scale"]->Get<double>());
      ampl->SetMuR2((*sp)["Renormalization_Scale"]->Get<double>());
      for (size_t i(0);i<sp->NInP();++i) {
	Particle *p(sp->InParticle(i));
	ColorID col(0,0);
	if (ci!=NULL) col=ColorID(ci->I()[i],ci->J()[i]);
	ampl->CreateLeg(-p->Momentum(),p->Flav().Bar(),col);
      }
      for (size_t i(0);i<sp->NOutP();++i) {
	Particle *p(sp->OutParticle(i));
	ColorID col(0,0);
	if (ci!=NULL) col=ColorID(ci->I()[sp->NInP()+i],ci->J()[sp->NInP()+i]);
	ampl->CreateLeg(p->Momentum(),p->Flav(),col);
      }
      msg_Debugging()<<"before color setting "<<*ampl<<"\n";
      while (!SetSumSqrColorsWithoutReader(ampl)) {
	msg_Debugging()<<"color setting failed. generate new point\n";
	while (!ci->GeneratePoint());
	const PHASIC::Int_Vector &ni(ci->I()), &nj(ci->J());
	for (size_t i(0);i<ampl->Legs().size();++i)
	  ampl->Leg(i)->SetCol(ColorID(ni[i],nj[i]));
      }
      msg_Debugging()<<"after color setting "<<*ampl<<"\n";
      for (size_t i(0);i<sp->NInP();++i) {
	Particle *p(sp->InParticle(i));
	p->SetFlow(1,ampl->Leg(i)->Col().m_j);
	p->SetFlow(2,ampl->Leg(i)->Col().m_i);
      }
      for (size_t i(0);i<sp->NOutP();++i) {
	Particle *p(sp->OutParticle(i));
	p->SetFlow(1,ampl->Leg(sp->NInP()+i)->Col().m_i);
	p->SetFlow(2,ampl->Leg(sp->NInP()+i)->Col().m_j);
      }      
      ampl->Delete();
    }
    
    // The phase-space generator of events that have been read in is passed
    // on, such that their origin is not lost when they are written out
    // again. Sherpa's own phase-space generator is reported otherwise.
    static std::string PhaseSpaceGenerator(const PHASIC::Process_Vector &procs)
    {
      std::vector<std::string> names;
      for (const auto proc : procs) {
	const Event_Reader *read(proc->EventReader());
	const std::string name(read?read->PhaseSpaceGenerator():"Sherpa");
	if (std::find(names.begin(),names.end(),name)==names.end())
	  names.push_back(name);
      }
      std::string res;
      for (const auto& name : names) {
	if (!res.empty()) res+=", ";
	res+=name.empty()?"Unknown":name;
      }
      return names.size()==1?names.front():res;
    }

    void Header() override
    {
      // the variations are only initialised after the outputs are constructed
      p_vars=s_variations;
      auto xfer_props = DataTransferProps{};
#if defined(USING__MPI) && defined(H5_HAVE_PARALLEL)
      xfer_props.add(UseCollectiveIO{});
#endif
      std::vector<int> versionno = {2, 7, 0};
      m_dss["version"]=p_file->createDataSet<int>
	("version",DataSpace::From(versionno));
      m_dss["version"].write(versionno, xfer_props);
      std::vector<double> idata;
      std::vector<std::string> inames;
      inames.push_back("beamA");
      idata.push_back((long int)rpa->gen.Beam1());
      inames.push_back("beamB");
      idata.push_back((long int)rpa->gen.Beam2());
      inames.push_back("energyA");
      idata.push_back(rpa->gen.PBeam(0)[0]);
      inames.push_back("energyB");
      idata.push_back(rpa->gen.PBeam(1)[0]);
      inames.push_back("PDFgroupA");
      idata.push_back(0);
      inames.push_back("PDFgroupB");
      idata.push_back(0);
      inames.push_back("PDFsetA");
      idata.push_back(rpa->gen.PDF(0)?rpa->gen.PDF(0)->LHEFNumber():-1);
      inames.push_back("PDFsetB");
      idata.push_back(rpa->gen.PDF(1)?rpa->gen.PDF(1)->LHEFNumber():-1);
      inames.push_back("weightingStrategy");
      // events are unweighted if Sherpa generates them unweighted, or if they
      // are unweighted for the HDF5 output only
      const bool unweighted
	(ToType<int>(rpa->gen.Variable("EVENT_GENERATION_MODE"))!=0 ||
	 m_unweight);
      const PHASIC::Process_Vector procs(p_me->AllProcesses());
      // as in the Les Houches Accord, a negative weighting strategy signals
      // that weights can be negative, which can never be ruled out, e.g. for
      // PDFs with negative values, even at LO
      idata.push_back(unweighted?-3:-1);
      // unweighting needs the maximum weight, which weighted input lacks
      if (m_unweight)
	for (const auto proc : procs)
	  if (proc->EventReader() && !proc->EventReader()->HasMaxWeight())
	    THROW(invalid_input,
		  "`HDF5_UNWEIGHT` cannot be used for events read in from an "
		  "LHEH5 source that does not provide their maximum weight.");
      inames.push_back("numProcesses");
      idata.push_back(procs.size());
      DataSetCreateProps props;
      m_dss["init"]=p_file->createDataSet<double>
	("init",DataSpace::From(idata));
      m_dss["init"].write(idata, xfer_props);
      m_dss["init"].createAttribute<std::string>
	("properties",DataSpace::From(inames)).write(inames);
      const std::string gname("Sherpa");
      const std::string gversion(SHERPA_VERSION "." SHERPA_SUBVERSION);
      const std::string psgen(PhaseSpaceGenerator(procs));
      const std::string description;
      m_dss["init"].createAttribute<std::string>
	("generatorName",DataSpace::From(gname)).write(gname);
      m_dss["init"].createAttribute<std::string>
	("generatorVersion",DataSpace::From(gversion)).write(gversion);
      m_dss["init"].createAttribute<std::string>
	("phasespaceGenerator",DataSpace::From(psgen)).write(psgen);
      m_dss["init"].createAttribute<std::string>
	("description",DataSpace::From(description)).write(description);
      std::vector<std::vector<double> > pdata
	(procs.size(),std::vector<double>(7,0));
      std::vector<std::string> pnames(7);
      pnames[0]="procId";
      pnames[1]="npLO";
      pnames[2]="npNLO";
      pnames[3]="xSection";
      pnames[4]="error";
      pnames[5]="unitWeight";
      // random numbers are not written, which is signalled by -1
      pnames[6]="numRandomNumbers";
      m_hasnlo=false;
      for (size_t i(0);i<pdata.size();++i) {
	pdata[i][0]=i+1;
	pdata[i][1]=pdata[i][2]=-1;
	if (procs[i]->Info().Has(nlo_type::real))
	  pdata[i][2]=procs[i]->NIn()+procs[i]->NOut()-1;
	else pdata[i][1]=procs[i]->NIn()+procs[i]->NOut();
	if (procs[i]->Get<MCatNLO_Process>()) {
	  pdata[i][3]=(*procs[i])[0]->Integrator()->TotalXS()+
	    (*procs[i])[1]->Integrator()->TotalXS();
	  pdata[i][4]=sqrt(sqr((*procs[i])[0]->Integrator()->TotalError())+
		      sqr((*procs[i])[1]->Integrator()->TotalError()));
	  m_hasnlo=true;
	}
	else {
	  pdata[i][3]=procs[i]->Integrator()->TotalXS();
	  pdata[i][4]=procs[i]->Integrator()->TotalError();
	}
	pdata[i][3]*=rpa->Picobarn();
	pdata[i][4]*=rpa->Picobarn();
	pdata[i][5]=procs[i]->Integrator()->Max()*rpa->Picobarn();
	pdata[i][6]=-1;
	m_nmax=std::max(m_nmax,int(procs[i]->NIn()+procs[i]->NOut()));
      }
      m_dss["procInfo"]=p_file->createDataSet<double>
	("procInfo",DataSpace::From(pdata));
      m_dss["procInfo"].write(pdata, xfer_props);
      m_dss["procInfo"].createAttribute<std::string>
	("properties",DataSpace::From(pnames)).write(pnames);
      Initialize(m_nmax);
    }

    void ChangeFile() override
    {
    }

    void Footer() override
    {
      Write(1);
      WriteGeneratedResult();
    }

    // Write the total cross section and its error, as estimated from all
    // events generated across all ranks.
    void WriteGeneratedResult()
    {
      auto xfer_props = DataTransferProps{};
      std::vector<double> sums{m_sumw,m_sumw2,m_sumtrials};
#if defined(USING__MPI) && defined(H5_HAVE_PARALLEL)
      xfer_props.add(UseCollectiveIO{});
      mpi->Allreduce(&sums[0],sums.size(),MPI_DOUBLE,MPI_SUM);
#endif
      const double sumw(sums[0]), sumw2(sums[1]), n(sums[2]);
      std::vector<double> result{0.0,0.0};
      if (n>0.0) result[0]=sumw/n;
      if (n>1.0) {
	const double num(sumw2*n-sumw*sumw);
	if (num>0.0) result[1]=sqrt(num/(n-1.0))/n;
      }
      const std::vector<std::string> rnames{"xSection","error"};
      m_dss["generatedResult"]=p_file->createDataSet<double>
	("generatedResult",DataSpace::From(result));
      m_dss["generatedResult"].write(result,xfer_props);
      m_dss["generatedResult"].createAttribute<std::string>
	("properties",DataSpace::From(rnames)).write(rnames);
    }

    void Initialize(const size_t &nup)
    {
      size_t size(mpi->Size());
      std::vector<size_t> min(1,size);
      min.front()*=m_unweight?1:rpa->gen.NumberOfEvents();
      std::vector<size_t> max(min);
      DataSetCreateProps props;
      if (m_unweight) max.front()=DataSpace::UNLIMITED;
      // the matrix-element and phase-space components of the nominal weight,
      // defined as for the HepMC3 output
      std::vector<std::string> wnames
	{"NOMINAL","EXTRA__MEWeight","EXTRA__PSWeight"};
      if (p_vars) {
	// use the same order as FillVariations, and skip duplicate names, as
	// is done for the HepMC3 output
	for (const auto type : p_vars->ManagedVariationTypes())
	  for (size_t i(0);i<p_vars->Size(type);++i) {
	    const std::string name(p_vars->GetVariationNameAt(i,type));
	    if (std::find(wnames.begin(),wnames.end(),name)!=wnames.end())
	      continue;
	    wnames.push_back(name);
	    m_wvars.push_back({type,i});
	  }
      }
      m_nweights=wnames.size();
      // LHEF event information
      std::vector<std::string> enames((m_neprops=9)+m_nweights);
      enames[0]="pid";
      enames[1]="nparticles";
      enames[2]="start";
      enames[3]="trials";
      enames[4]="scale";
      enames[5]="fscale";
      enames[6]="rscale";
      enames[7]="aqed";
      enames[8]="aqcd";
      for (size_t i(0);i<wnames.size();++i)
	enames[m_neprops+i]=wnames[i];
      min.push_back(enames.size());
      max.push_back(enames.size());
      if (m_unweight) {
	props=DataSetCreateProps();
	props.add(Chunking({m_unweight*size,m_neprops+m_nweights}));
      }
      m_dss["events"]=p_file->createDataSet<double>
	("events",DataSpace(min,max),props);
      m_ecache.reserve(m_ncache);
      m_dss["events"].createAttribute<std::string>
	("properties",DataSpace::From(enames)).write(enames);
      if (m_hasnlo) {
	// LHEF bbar event information
	std::vector<std::string> nenames(m_nneprops=9);
	nenames[0]="ijt";
	nenames[1]="kt";
	nenames[2]="i";
	nenames[3]="j";
	nenames[4]="k";
	nenames[5]="z1";
	nenames[6]="z2";
	nenames[7]="bbpsw";
	nenames[8]="tlpsw";
	min.back()=nenames.size();
	max.back()=nenames.size();
	if (m_unweight) {
	  props=DataSetCreateProps();
	  props.add(Chunking({m_unweight*size,m_nneprops}));
	}
	m_dss["ctevents"]=p_file->createDataSet<double>
	  ("ctevents",DataSpace(min,max),props);
	m_necache.reserve(m_ncache);
	m_dss["ctevents"].createAttribute<std::string>
	  ("properties",DataSpace::From(nenames)).write(nenames);
      }
      min.front()*=nup;
      if (!m_unweight) max.front()*=nup;
      // LHEF particle information
      std::vector<std::string> pnames(m_npprops=13);
      pnames[0]="id";
      pnames[1]="status";
      pnames[2]="mother1";
      pnames[3]="mother2";
      pnames[4]="color1";
      pnames[5]="color2";
      pnames[6]="px";
      pnames[7]="py";
      pnames[8]="pz";
      pnames[9]="e";
      pnames[10]="m";
      pnames[11]="lifetime";
      pnames[12]="spin";
      min.back()=pnames.size();
      max.back()=pnames.size();
      if (m_unweight) {
	props=DataSetCreateProps();
	props.add(Chunking({m_unweight*size*nup,m_npprops}));
      }
      m_dss["particles"]=p_file->createDataSet<double>
	("particles",DataSpace(min,max),props);
      m_pcache.reserve(m_ncache*nup);
      m_dss["particles"].createAttribute<std::string>
	("properties",DataSpace::From(pnames)).write(pnames);
      if (m_hasnlo) {
	// LHEF bbar particle information
	std::vector<std::string> npnames(m_nnpprops=4);
	npnames[0]="px";
	npnames[1]="py";
	npnames[2]="pz";
	npnames[3]="e";
	min.back()=npnames.size();
	max.back()=npnames.size();
	if (m_unweight) {
	  props=DataSetCreateProps();
	  props.add(Chunking({m_unweight*size*nup,m_nnpprops}));
	}
	m_dss["ctparticles"]=p_file->createDataSet<double>
	  ("ctparticles",DataSpace(min,max),props);
	m_npcache.reserve(m_ncache*nup);
	m_dss["ctparticles"].createAttribute<std::string>
	  ("properties",DataSpace::From(npnames)).write(npnames);
      }
    }

    void Write(const int &mode=0)
    {
      auto xfer_props = DataTransferProps{};
#if defined(USING__MPI) && defined(H5_HAVE_PARALLEL)
      xfer_props.add(UseCollectiveIO{});
#endif
      if (mode!=1 && m_events<m_ncache) return;
      if (m_trials>0) {
	std::vector<double> eprops(m_neprops+m_nweights,-1.);
	eprops[0]=1;
	eprops[1]=m_nmax;
	eprops[2]=(m_ecache.size()+m_offset)*m_nmax;
	for (size_t i(0);i<m_nweights;++i) eprops[m_neprops+i]=0.;
	eprops[3]=m_trials;
	m_ecache.push_back(eprops);
	m_trials=0.0;
	for (size_t i(0);i<m_nmax;++i)
	  m_pcache.push_back(std::vector<double>(m_npprops,0.));
	if (m_hasnlo) {
	  std::vector<double> neprops(m_nneprops,-1.);
	  m_necache.push_back(neprops);
	  for (size_t i(0);i<m_nmax;++i)
	    m_npcache.push_back(std::vector<double>(m_nnpprops,0.));
	}
      }
      m_events=0;
      size_t ncache(m_ecache.size());
      std::size_t size(mpi->Size());
      std::size_t crank(mpi->Rank());
      std::vector<int> ncaches(size,ncache);
#if defined(USING__MPI) && defined(H5_HAVE_PARALLEL)
      mpi->Allgather(MPI_IN_PLACE,0,MPI_DATATYPE_NULL,&ncaches[0],1,MPI_INT);
#endif
      size_t sumcache(0), rank(0);
      for (size_t i(0);i<size;++i) sumcache+=ncaches[i];
      for (size_t i(0);i<crank;++i) rank+=ncaches[i];
      if (sumcache==0) return;
      for (size_t i(0);i<m_ecache.size();++i) m_ecache[i][2]+=rank*m_nmax;
      if (m_unweight) {
	m_dss["events"].resize({m_offset+sumcache,m_neprops+m_nweights});
	m_dss["particles"].resize({(m_offset+sumcache)*m_nmax,m_npprops});
      }
      if (m_hasnlo) {
	if (m_unweight) {
	  m_dss["ctevents"].resize({m_offset+sumcache,m_nneprops});
	  m_dss["ctparticles"].resize({(m_offset+sumcache)*m_nmax,m_nnpprops});
	}
      }
      rank+=m_offset;
      m_offset+=sumcache;
      // use the fixed column counts rather than reading them off the caches,
      // which can be empty on this rank while others still have data
      m_dss["events"].select({rank,0},{ncache,m_neprops+m_nweights}).write(m_ecache, xfer_props);
      m_ecache.clear();
      m_dss["particles"].select({rank*m_nmax,0},{ncache*m_nmax,m_npprops}).write(m_pcache,xfer_props);
      m_pcache.clear();
      if (m_hasnlo) {
	m_dss["ctevents"].select({rank,0},{ncache,m_nneprops}).write(m_necache,xfer_props);
	m_necache.clear();
	m_dss["ctparticles"].select({rank*m_nmax,0},{ncache*m_nmax,m_nnpprops}).write(m_npcache,xfer_props);
	m_npcache.clear();
      }
    }

    void Output(Blob_List* blobs) override
    {
      DEBUG_FUNC(m_basename);
      ++m_events;
      double wratio(1.0);
      const auto weight(blobs->Weight());
      Blob *sp(blobs->FindFirst(btp::Signal_Process));
      const auto trials((*sp)["Trials"]->Get<double>());
      Process_Base *proc((*sp)["Process"]->Get<Process_Base*>());
      m_sumw+=weight;
      m_sumw2+=weight*weight;
      m_sumtrials+=trials;
      if (m_unweight) {
        double weight((*sp)["WeightsMap"]->Get<Weights_Map>().Nominal());
        double max((*sp)["Max"]->Get<double>());
	const auto disc = max * ran->Get();
	if (std::abs(weight) < disc) {
	  m_trials+=trials;
	  Write();
	  return;
	}
	if (std::abs(weight)<max) wratio=max/std::abs(weight);
      }
      if (weight!=0.0 && m_setcol) SetColors(blobs);
      size_t nup(sp->NInP()+sp->NOutP());
      m_ecache.push_back(std::vector<double>(m_neprops,-1));
      m_ecache.back().push_back(weight*wratio);
      Blob_Data_Base *mewgt((*sp)["MEWeight"]);
      const double me(mewgt?mewgt->Get<double>():0.0);
      m_ecache.back().push_back(me);
      m_ecache.back().push_back(me?weight*wratio/me:0.0);
      if (p_vars) {
	// fill the variations in the order of the weight names written in
	// Initialize()
	const Weights_Map& wgtmap((*sp)["WeightsMap"]->Get<Weights_Map>());
	for (const auto& var : m_wvars) {
	  const auto it(wgtmap.find(var.first));
	  // fall back to the nominal if the weight was not varied
	  if (it==wgtmap.end() || var.second+1>=it->second.Size()) {
	    m_ecache.back().push_back(wgtmap.Nominal()*wratio);
	    continue;
	  }
	  m_ecache.back().push_back
	    (it->second.Variation(var.second)
	     *wgtmap.NominalIgnoringVariationType(var.first)*wratio);
	}
      }
      m_ecache.back()[0]=0;
      if (proc) {
	Process_Base *cproc(proc);
	while (cproc->Parent()!=cproc) cproc=cproc->Parent();
	const PHASIC::Process_Vector procs(p_me->AllProcesses());
	for (size_t i(0);i<procs.size();++i)
	  if (procs[i]==cproc) m_ecache.back()[0]=i+1;
      }
      m_ecache.back()[1]=nup;
      m_ecache.back()[3]=m_trials+trials;
      m_trials=0.0;
      double mur2=(*sp)["Renormalization_Scale"]->Get<double>();
      double muf2=(*sp)["Factorisation_Scale"]->Get<double>();
      double muq2=muf2?muf2:mur2;
      if ((*sp)["Resummation_Scale"])
	muq2=(*sp)["Resummation_Scale"]->Get<double>();
      m_ecache.back()[4]=sqrt(muq2);
      m_ecache.back()[5]=sqrt(muf2);
      m_ecache.back()[6]=sqrt(mur2);
      m_ecache.back()[7]=MODEL::s_model->ScalarConstant("alpha_QED");
      m_ecache.back()[8]=mur2?(*MODEL::as)(mur2):-1.0;
      for (int i=0;i<sp->NInP();++i) {
	Vec4D p(sp->InParticle(i)->Momentum());
	m_pcache.push_back(std::vector<double>(m_npprops,0));
	m_pcache.back()[9]=p[0];
	m_pcache.back()[6]=p[1];
	m_pcache.back()[7]=p[2];
	m_pcache.back()[8]=p[3];
	m_pcache.back()[10]=sp->InParticle(i)->FinalMass();
	m_pcache.back()[0]=(long int)sp->InParticle(i)->Flav();
	m_pcache.back()[12]=sp->InParticle(i)->Flav().IntSpin();
	m_pcache.back()[4]=sp->InParticle(i)->GetFlow(1);
	m_pcache.back()[5]=sp->InParticle(i)->GetFlow(2);
	m_pcache.back()[1]=-1;
	m_pcache.back()[2]=0;
	m_pcache.back()[3]=0;
	m_pcache.back()[11]=0.;
      }
      for (int k=0;k<sp->NOutP();++k) {
	int i(k+sp->NInP());
	Vec4D p(sp->OutParticle(k)->Momentum());
	m_pcache.push_back(std::vector<double>(m_npprops,0));
	m_pcache.back()[9]=p[0];
	m_pcache.back()[6]=p[1];
	m_pcache.back()[7]=p[2];
	m_pcache.back()[8]=p[3];
	m_pcache.back()[10]=sp->OutParticle(k)->FinalMass();
	m_pcache.back()[0]=(long int)sp->OutParticle(k)->Flav();
	m_pcache.back()[12]=sp->OutParticle(k)->Flav().IntSpin();
	m_pcache.back()[4]=sp->OutParticle(k)->GetFlow(1);
	m_pcache.back()[5]=sp->OutParticle(k)->GetFlow(2);
	m_pcache.back()[1]=1;
	m_pcache.back()[2]=1;
	m_pcache.back()[3]=2;
	m_pcache.back()[11]=0.;
      }
      size_t rank(m_ecache.size()-1);
      m_ecache.back()[2]=(m_offset+rank)*m_nmax;
      for (size_t i(nup);i<m_nmax;++i)
	m_pcache.push_back(std::vector<double>(m_npprops,0));
      if (m_hasnlo) {
	m_necache.push_back(std::vector<double>(m_nneprops,-1));
	m_necache.back()[8]=weight*wratio/proc->LastXS();
	NLO_subevt *sub(proc->SubEvt());
	if (sub) {
	  PHASIC::Multi_Channel *isr=((Process_Base*)sub->p_proc)
	    ->Integrator()->PSHandler()->ISRIntegrator();
	  m_necache.back()[5]=isr->ERan("z_1");
	  m_necache.back()[6]=isr->ERan("z_2");
	  m_necache.back()[0]=sub->m_ijt;
	  m_necache.back()[1]=sub->m_kt;
	  m_necache.back()[2]=sub->m_i;
	  m_necache.back()[3]=sub->m_j;
	  m_necache.back()[4]=sub->m_k;
	  m_necache.back()[7]=sub->m_result;
	  for (size_t i(0);i<sub->m_n+1;++i) {
	    m_npcache.push_back(std::vector<double>(m_nnpprops,0));
	    m_npcache.back()[0]=sub->p_mom[i][1];
	    m_npcache.back()[1]=sub->p_mom[i][2];
	    m_npcache.back()[2]=sub->p_mom[i][3];
	    m_npcache.back()[3]=sub->p_mom[i][0];
	  }
	  for (size_t i(sub->m_n+1);i<m_nmax;++i)
	    m_npcache.push_back(std::vector<double>(m_nnpprops,0));
	}
	else {
	  for (size_t i(0);i<m_nmax;++i)
	    m_npcache.push_back(std::vector<double>(m_nnpprops,0));
	}
      }
      Write();
    }

  };// end of class Output_HDF5

}// end of namespace SHERPA

DECLARE_GETTER(Output_HDF5,"HDF5",
	       Output_Base,Output_Arguments);

Output_Base *ATOOLS::Getter<Output_Base,Output_Arguments,Output_HDF5>::
operator()(const Output_Arguments &args) const
{
  return new Output_HDF5(args);
}

void ATOOLS::Getter<Output_Base,Output_Arguments,Output_HDF5>::
PrintInfo(std::ostream &str,const size_t width) const
{
  str<<"HDF5 output v2";
}
