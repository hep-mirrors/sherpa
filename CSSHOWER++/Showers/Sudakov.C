#include "CSSHOWER++/Showers/Sudakov.H"

#include "CSSHOWER++/Showers/Splitting_Function_Base.H"
#include "CSSHOWER++/Tools/Singlet.H"
#include "CSSHOWER++/Showers/Shower.H"
#include "MODEL/Main/Single_Vertex.H"
#include "MODEL/Main/Model_Base.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Phys/LDME.H"
#include "ATOOLS/Org/My_Limits.H"
#include "ATOOLS/Org/My_MPI.H"

using namespace CSSHOWER;
using namespace MODEL;
using namespace ATOOLS;
using namespace std;

bool CSSHOWER::Sudakov::s_init=false;

Sudakov::Sudakov(PDF::ISR_Handler *isr,const int qcd,const int qed) :
  m_qcdmode(qcd), m_ewmode(qed), m_enableQuarkonia(-1), m_pdfmin(1.0e-4, 1.0e-2),
  m_reweightscalecutoff {0.0}, m_keeprewinfo {false}
{
  p_pdf = new PDF::PDF_Base*[2];
  for (int i=0;i<2; i++) p_pdf[i] = isr->PDF(i);
}

Sudakov::~Sudakov()
{
  delete [] p_pdf;
  for (size_t i(0);i<m_addsplittings.size();++i) delete m_addsplittings[i];
  for (size_t i(0);i<m_cgets.size();++i) delete m_cgets[i];
  s_init=false;
}

struct FTrip {
public:
  Flavour m_a, m_b, m_c;
public:
  inline FTrip(const Flavour &a,const Flavour &b,const Flavour &c):
    m_a(a), m_b(b), m_c(c) {}
  bool operator<(const FTrip &f) const
  {
    if (m_a<f.m_a) return true;
    if (m_a==f.m_a) {
      if (m_b<f.m_b) return true;
      if (m_b==f.m_b) {
	return m_c<f.m_c;
      }
    }
    return false;
  }
};

void Sudakov::InitSplittingFunctions(MODEL::Model_Base *md,const int kfmode)
{
  m_fixedpdfscale = FixedPDFScale2();
  m_disablepdfrescaling =
      Settings::GetMainSettings()["SHOWER"]["DISABLE_PDF_RESCALING"].Get<bool>();
  if (!s_init) {
    s_init=true;
    SFC_Filler_Getter::Getter_List flist(SFC_Filler_Getter::GetGetters());
    for (SFC_Filler_Getter::Getter_List::const_iterator git(flist.begin());
         git!=flist.end();++git) (*git)->GetObject(SFC_Filler_Key(md,&m_cgets));
    if (msg_LevelIsDebugging()) {
      msg_Out()<<METHOD<<"(): {\n\n"
               <<"   // available coupling calcs\n\n";
      SFC_Getter::PrintGetterInfo(msg->Out(),25);
      msg_Out()<<"\n   // available lorentz calcs\n\n";
      SFL_Getter::PrintGetterInfo(msg->Out(),25);
      msg_Out()<<"\n}"<<std::endl;
    }
  }
  msg_Debugging()<<METHOD<<"(): Init splitting functions {\n";
  msg_Indent();
  std::set<FTrip> sfs;
  const Vertex_Table *vtab(md->VertexTable());
  for (Vertex_Table::const_iterator
	 vlit=vtab->begin();vlit!=vtab->end();++vlit) {
    for (Vertex_List::const_iterator
	   vit=vlit->second.begin();vit!=vlit->second.end();++vit) {
      Single_Vertex *v(*vit);
      if (v->NLegs()>3) continue;
      if (sfs.find(FTrip(v->in[0].Bar(),v->in[1],v->in[2]))!=sfs.end()) continue;
      sfs.insert(FTrip(v->in[0].Bar(),v->in[1],v->in[2]));
      sfs.insert(FTrip(v->in[0].Bar(),v->in[2],v->in[1]));
      msg_Debugging()<<"Add "<<v->in[0].Bar()<<" -> "<<v->in[1]<<" "<<v->in[2]<<" {\n";
      {
	msg_Indent();
	int dmode(0);
	if (v->in[2]==v->in[0].Bar()) dmode=1;
	else if (v->in[1]!=v->in[0].Bar() &&
		 v->in[1].IsAnti() && !v->in[2].IsAnti()) dmode=1;
	Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::FF,kfmode,m_qcdmode,m_ewmode,1,m_pdfmin)));
	Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::FF,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
	Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::FI,kfmode,m_qcdmode,m_ewmode,1,m_pdfmin)));
	Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::FI,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
	if (v->in[0].Bar().Mass()<100.0 && v->in[1].Mass()<100.0 && v->in[2].Mass()<100.0) {
	  Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::IF,kfmode,m_qcdmode,m_ewmode,1,m_pdfmin)));
	  Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::IF,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
	  Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::II,kfmode,m_qcdmode,m_ewmode,1,m_pdfmin)));
	  Add(new Splitting_Function_Base(SF_Key(v,dmode,cstp::II,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
	}
	if (v->in[1]!=v->in[2]) {
	  if (v->in[0].Bar().Mass()<100.0 && v->in[1].Mass()<100.0 && v->in[2].Mass()<100.0) {
	    Add(new Splitting_Function_Base(SF_Key(v,1-dmode,cstp::IF,kfmode,m_qcdmode,m_ewmode,1,m_pdfmin)));
	    Add(new Splitting_Function_Base(SF_Key(v,1-dmode,cstp::IF,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
	    Add(new Splitting_Function_Base(SF_Key(v,1-dmode,cstp::II,kfmode,m_qcdmode,m_ewmode,1,m_pdfmin)));
	    Add(new Splitting_Function_Base(SF_Key(v,1-dmode,cstp::II,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
	  }
	}
      }
      msg_Debugging()<<"}\n";
    }
  }

  auto onia = Settings::GetMainSettings()["QUARKONIA"];
  m_transition_diagnostics = Settings::GetMainSettings()["SHOWER"]
    ["OCTET_TRANSITION_DIAGNOSTICS"].SetDefault(false).Get<bool>();
  m_decouple_octet_scale = Settings::GetMainSettings()["SHOWER"]
    ["OCTET_TRANSITION_DECOUPLE_MASS_SCALE"].SetDefault(false).Get<bool>();
  const string topology = Settings::GetMainSettings()["SHOWER"]
    ["OCTET_TRANSITION_TOPOLOGY"].SetDefault("ALL").Get<string>();
  if (topology!="ALL" && topology!="FF" && topology!="FI")
    THROW(fatal_error,"OCTET_TRANSITION_TOPOLOGY must be ALL, FF or FI");
  m_octet_topology=topology=="FF"?1:topology=="FI"?2:0;
  
  onia["v8_2"].SetDefault(0.21);
  v8_2 = onia["v8_2"].Get<double>();
  onia["Enhance"].SetDefault(1.0);
  tr_efac = onia["Enhance"].Get<double>();
  if (IsBad(tr_efac) || tr_efac <= 0.)
    THROW(fatal_error, "QUARKONIA: Enhance must be finite and positive");


  AddDiQuarkSplittingFunctions(md, kfmode);
  msg_Debugging() << METHOD << ": quarkonia mode = "
                << m_enableQuarkonia << '\n';

  switch (m_enableQuarkonia) {
  case 0:
    AddQuarkoniaSplittingFunctions(md, kfmode);
    AddGluonThresholds(md);
    AddOctetMesonSplittingFunctions(md, kfmode);
    break;
  case 1:
    AddGluonThresholds(md);
    break;
  case 2:
    AddQuarkoniaSplittingFunctions(md, kfmode);
    break;
  case 3:
    AddGluonThresholds(md);
    AddQuarkoniaSplittingFunctions(md, kfmode);
    break;
  case 4:
    AddGluonThresholds(md);
    AddOctetMesonSplittingFunctions(md, kfmode);
    break;
  case 5:
    AddQuarkoniaSplittingFunctions(md, kfmode);
    AddOctetMesonSplittingFunctions(md, kfmode);
    break;
  default:
    break;
  }

  msg_Debugging() << "}\n";
}

void Sudakov::AddDiQuarkSplittingFunctions(MODEL::Model_Base *md,const int kfmode) {
  //msg_Out()<<"============================================================\n"
  //	   <<METHOD<<": so far "<<m_splittings.size()<<" splitting functions\n";
  Kabbala g3("g_3",sqrt(4.*M_PI*md->ScalarConstant("alpha_S")));
  Kabbala cpl0=g3*Kabbala("i",Complex(0.,1.));
  list<kf_code> diquarks = { kf_ud_0, kf_dd_1, kf_ud_1, kf_uu_1 };
    for (list<kf_code>::iterator kfit=diquarks.begin();kfit!=diquarks.end();kfit++) {
    Flavour flav(*kfit);
    //if (!flav.IsOn()) continue; 
    Single_Vertex v;
    v.AddParticle(flav.Bar());
    v.AddParticle(flav);
    v.AddParticle(Flavour(kf_gluon));
    v.Color.push_back(Color_Function(cf::T,3,2,1));
    v.Lorentz.push_back("SSV");
    v.cpl.push_back(cpl0);
    v.order[0]=1;
    Add(new Splitting_Function_Base(SF_Key(&v,0,cstp::FF,kfmode,m_qcdmode,m_ewmode, 1,m_pdfmin)));
    Add(new Splitting_Function_Base(SF_Key(&v,0,cstp::FF,kfmode,m_qcdmode,m_ewmode,-1,m_pdfmin)));
  }
  //msg_Out()<<METHOD<<": by now "<<m_splittings.size()<<" splitting functions\n"
    //	   <<"============================================================\n";
}

void Sudakov::AddQuarkoniaSplittingFunctions(Model_Base* md, const int kfmode)
{
  Kabbala g3("g_3", sqrt(4. * M_PI * md->ScalarConstant("alpha_S")));
  Kabbala cpl0 = g3 * Kabbala("i", Complex(0., 1.));
  Single_Vertex v;

  const string topology =
      Settings::GetMainSettings()["SHOWER"]["QUARKONIA_PRODUCTION_TOPOLOGY"]
          .SetDefault("ALL")
          .Get<string>();
  if (topology != "ALL" && topology != "FINAL" && topology != "INITIAL" &&
      topology != "FF" && topology != "FI" && topology != "IF" &&
      topology != "II")
    THROW(fatal_error, "Invalid SHOWER: QUARKONIA_PRODUCTION_TOPOLOGY");
  // Register only mode 0, with the quarkonium as the emitted daughter.
  // The colour sign is independent of the daughter ordering.
  const auto add = [&](cstp::code type, int colour) {
    const bool final = type == cstp::FF || type == cstp::FI;
    if (topology == "ALL" || topology == (final ? "FINAL" : "INITIAL") ||
        (topology == "FF" && type == cstp::FF) ||
        (topology == "FI" && type == cstp::FI) ||
        (topology == "IF" && type == cstp::IF) ||
        (topology == "II" && type == cstp::II))
      // Fragmentation kernels evaluate both powers of alpha_s at the same scale.
      Add(new Splitting_Function_Base(
          SF_Key(&v, 0, type, kfmode, m_qcdmode, m_ewmode, colour, m_pdfmin),
          Splitting_Function_Base::CouplingPower::Quadratic));
  };
  const auto registerSplittings = [&](std::initializer_list<int> colours) {
    for (const auto type : {cstp::FF, cstp::FI, cstp::II, cstp::IF}) {
      for (const int colour : colours) {
        add(type, colour);
      }
    }
  };
  // This is q -> q quarkonium
  static constexpr std::pair<kf_code, const char*> quarkFragmentation[] = {
      {kf_J_psi_1S, "FF3S1_Quarkonia"},     {kf_eta_c_1S, "FF1S0_Quarkonia"},
      {kf_h_c1, "FF2Sp1P1_Quarkonia"},      {kf_chi_c0_1P, "FF3P0_Quarkonia"},
      {kf_chi_c1_1P, "FF2Sp1P1_Quarkonia"}, {kf_chi_c2_1P, "FF3P2_Quarkonia"},
      {kf_3S1_c, "FF3S1_Quarkonia"},        {kf_1S0_c, "FF1S0_Quarkonia"}
    };
  for (const auto& [kfc, splitting] : quarkFragmentation) {
    const Flavour quarkonium(kfc, false);
    v = Single_Vertex();
    const Flavour Quark_flav = Flavour((quarkonium.Kfcode() / 10) % 10, false);
    v.AddParticle(Quark_flav.Bar());
    v.AddParticle(Quark_flav);
    v.AddParticle(quarkonium);
    if (quarkonium.StrongCharge() == 0)
      v.Color.push_back(Color_Function(cf::D, 1, 2));
    else
      v.Color.push_back(Color_Function(cf::T, 3, 2, 1));
    v.Lorentz.push_back(splitting);
    v.cpl.push_back(cpl0);
    v.order[0] = 1;
    registerSplittings({1, -1});
    // charge conjugation
    v.in[0] = v.in[0].Bar();
    v.in[1] = v.in[1].Bar();
    registerSplittings({1, -1});
    msg_IODebugging() << METHOD << ": added splitting functions for q -> q + "
                      << quarkonium.IDName() << "\n";
  }
  // g -> g + singlet/octet quarkonium.
  const Flavour Gluon_flav(kf_gluon);
  static constexpr std::pair<kf_code, const char*> gluonFragmentation[] = {
      {kf_1S0_c, "VV1S0_Quarkonia"},
      {kf_eta_c_1S, "VV1S0_Quarkonia"},
      {kf_chi_c0_1P, "VV3P0_Quarkonia"},
      {kf_chi_c1_1P, "VV3P1_Quarkonia"},
      {kf_chi_c2_1P, "VV3P2_Quarkonia"}};
  for (const auto& [kfc, splitting] : gluonFragmentation) {
    const Flavour quarkonium(kfc, false);
    v = Single_Vertex();
    v.AddParticle(Gluon_flav);
    v.AddParticle(Gluon_flav);
    v.AddParticle(quarkonium);
    if (quarkonium.StrongCharge() == 0)
      v.Color.push_back(Color_Function(cf::G, 1, 3));
    else
      // Adjoint shower connectivity only; the symmetric d^{abc} rate
      // is supplied by VV1S0Prefactor, not this vertex placeholder.
      v.Color.push_back(Color_Function(cf::F, 1, 2, 3));
    v.Lorentz.push_back(splitting);
    v.cpl.push_back(cpl0);
    v.order[0] = 1;
    registerSplittings({1});
    msg_IODebugging() << METHOD << ": added splitting functions for g -> g + "
                      << quarkonium.IDName() << "\n";
  }
}

void Sudakov::AddOctetMesonSplittingFunctions(Model_Base *md,
                                              const int kfmode) {
  // msg_Out()<<"============================================================\n"
  //	   <<METHOD<<": so far "<<m_splittings.size()<<" splitting functions\n";
  Kabbala g3("g_3", sqrt(4. * M_PI * md->ScalarConstant("alpha_S")));
  Kabbala cpl0 = g3 * Kabbala("i", Complex(0., 1.));
  list<kf_code> octetmesons = {
      kf_1S0_c}; //, kf_chi_b2_3P_oct};
  for (list<kf_code>::iterator kfit = octetmesons.begin();
       kfit != octetmesons.end(); kfit++) {
    Flavour flav(*kfit);
    // if (!flav.IsOn()) continue;
    Single_Vertex v;
    v.AddParticle(flav.Bar());
    v.AddParticle(flav);
    v.AddParticle(Flavour(kf_gluon));
    v.Color.push_back(Color_Function(cf::F, 3, 2, 1));
    v.Lorentz.push_back("SSV");
    v.cpl.push_back(cpl0);
    v.order[0] = 1;
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FF, kfmode, m_qcdmode, m_ewmode, 1, m_pdfmin)));
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FF, kfmode, m_qcdmode, m_ewmode, -1, m_pdfmin)));
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FI, kfmode, m_qcdmode, m_ewmode, 1, m_pdfmin)));
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FI, kfmode, m_qcdmode, m_ewmode, -1, m_pdfmin)));
  }
  Flavour flav(kf_3S1_c);
    // if (!flav.IsOn()) continue;
    Single_Vertex v;
    v.AddParticle(flav.Bar());
    v.AddParticle(flav);
    v.AddParticle(Flavour(kf_gluon));
    v.Color.push_back(Color_Function(cf::F, 3, 2, 1));
    v.Lorentz.push_back("VVV");
    v.cpl.push_back(cpl0);
    v.order[0] = 1;
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FF, kfmode, m_qcdmode, m_ewmode, 1, m_pdfmin)));
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FF, kfmode, m_qcdmode, m_ewmode, -1, m_pdfmin)));
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FI, kfmode, m_qcdmode, m_ewmode, 1, m_pdfmin)));
    Add(new Splitting_Function_Base(
        SF_Key(&v, 0, cstp::FI, kfmode, m_qcdmode, m_ewmode, -1, m_pdfmin)));
  // msg_Out()<<METHOD<<": by now "<<m_splittings.size()<<" splitting
  // functions\n"
  //	   <<"============================================================\n";
}

void Sudakov::AddGluonThresholds(Model_Base* md)
{
  const bool v2_correction =
      Settings::GetMainSettings()["SHOWER"]["OCTET_TRANSITION_V2_CORRECTION"]
          .SetDefault(false)
          .Get<bool>();

  static constexpr kf_code octetVectors[] = {kf_3S1_c};

  const Flavour gluon(kf_gluon);
  auto& transitions = m_stmap[gluon];
  transitions.clear();

  for (const auto kfc : octetVectors) {
    const Flavour octet(kfc, false);

    double m = 0.;
    if (octet.IsB_Hadron())
      m = Flavour(kf_b).Mass(true);
    else if (octet.IsC_Hadron())
      m = Flavour(kf_c).Mass(true);

    // The strong coupling is supplied at evolution time.
    double arg = 0.5 * M_PI / (24 * pow(m, 3)) * GetLDME(kfc);

    if (v2_correction) arg *= 1. - (11. / 6.) * v8_2;

    if (IsBad(arg) || arg < 0.)
      THROW(fatal_error, "Invalid gluon-to-octet transition exponent");

    One2One_Transition_Base transition(gluon, octet, arg, 1);
    transition.SetPDF(p_pdf);
    transition.SetFacScaleFactor(m_facscalefactor);
    transition.SetFixedPDFScale2(m_fixedpdfscale);
    transitions.insert(transition);
  }
}

void Sudakov::SetCoupling(MODEL::Model_Base *md,
			  const double k0sqi[2],const double k0sqf[2],
			  const double &isfac,const double &fsfac,
        const double &k0sq_gsplit_fac)
{
  for (size_t i=0;i<2;++i) {
    m_k0sqi[i]=k0sqi[i];
    m_k0sqf[i]=k0sqf[i];
  }
  m_k0sq_gsplit_fac=k0sq_gsplit_fac;
  for (std::vector<Splitting_Function_Base*>::iterator
	 sit(m_splittings.begin());sit!=m_splittings.end();)
    // we call SetCoupling with the QCD k0sqi/f since CF_QED does not depend on these
    if (!(*sit)->Coupling()->SetCoupling(md,m_k0sqi[0],m_k0sqf[0],isfac,fsfac)) {
      delete *sit;
      sit=m_splittings.erase(sit);
      delete *sit;
      sit = m_splittings.erase(sit);
    } else {
      ++sit;
    }
  for (std::vector<Splitting_Function_Base*>::iterator
	 sit(m_addsplittings.begin());sit!=m_addsplittings.end();)
    // we call SetCoupling with the QCD k0sqi/f since CF_QED does not depend on these
    if (!(*sit)->Coupling()->SetCoupling(md,m_k0sqi[0],m_k0sqf[0],isfac,fsfac)) {
      delete *sit;
      sit = m_addsplittings.erase(sit);
    } else {
      ++sit;
    }
}

void Sudakov::Add(Splitting_Function_Base * split)
{
  if (split->On()<0) {
    delete split;
    return;
  }
  if (split->On()) {
    split->SetFacScaleFactor(m_facscalefactor);
    Splitting_Function_Group::Add(split);
    msg_Debugging()<<" -> add\n";
  }
  AddToMaps(split,!split->On());
}

void Sudakov::AddToMaps(Splitting_Function_Base * split,const int mode)
{
  if (split->On()<0) {
    delete split;
    return;
  }
  split->SetMassThreshold(m_mth);
  split->SetScaleScheme(m_scs);
  split->SetPDF(p_pdf);
  split->SetFixedPDFScale2(m_fixedpdfscale);
  split->SetEFac(p_shower);
  if (mode) {
    m_addsplittings.push_back(split);
    msg_Debugging()<<"\n";
  }
  if (split->GetCol()<0) {
    switch(split->GetType()) {
    case cstp::IF:
      m_fifmap[split->GetFlavourA()]
	[split->GetFlavourC()]
	[split->GetFlavourB()]=split;
      break;
    case cstp::II:
      m_fiimap[split->GetFlavourA()]
	[split->GetFlavourC()]
	[split->GetFlavourB()]=split;
      break;
    default: break;
    }
    if (split->GetCol()<0) return;
  }
  switch(split->GetType()) {
  case cstp::FF:
    m_fffmap[split->GetFlavourB()]
      [split->GetFlavourC()]
      [split->GetFlavourA()]=split;
    if (split->On())
      m_sffmap[split->GetFlavourB()]
	[split->GetFlavourC()]
	[split->GetFlavourA()]=split;
    break;
  case cstp::FI:
    m_ffimap[split->GetFlavourB()]
      [split->GetFlavourC()]
      [split->GetFlavourA()]=split;
    if (split->On())
      m_sfimap[split->GetFlavourB()]
	[split->GetFlavourC()]
	[split->GetFlavourA()]=split;
    break;
  case cstp::IF:
    m_iffmap[split->GetFlavourA()]
      [split->GetFlavourC()]
      [split->GetFlavourB()]=split;
    if (split->On())
      m_sifmap[split->GetFlavourA()]
	[split->GetFlavourC()]
	[split->GetFlavourB()]=split;
    break;
  case cstp::II:
    m_ifimap[split->GetFlavourA()]
      [split->GetFlavourC()]
      [split->GetFlavourB()]=split;
    if (split->On())
      m_siimap[split->GetFlavourA()]
	[split->GetFlavourC()]
	[split->GetFlavourB()]=split;
    break;
  case cstp::none: break;
  }
}

bool Sudakov::Generate(Parton* split, double kt2win)
{
  m_weight=1.0;
  if (m_decouple_octet_scale && split->GetType()==pst::FS) {
    // Freeze the original boundary for each connection. Recomputing it after
    // ResetScales would offer a declined conversion again at every shower step.
    for (int side=0;side<2;++side) {
      double start = Min(split->KtStart(),split->KtSoft(side));
      if (split->GetLeft()==split->GetRight())
        start=Min(start,split->KtSoft(1-side));
      split->SetTransitionStart(side,start);
    }
  }
  int cc(split->GetFlavour().StrongCharge());
  if (((cc==8 || (split->GetType()==pst::FS?cc:-cc)==3) &&
       split->GetLeft()==NULL) ||
      ((cc==8 || (split->GetType()==pst::FS?cc:-cc)==-3) &&
       split->GetRight()==NULL)) {
    msg_Error()<<METHOD<<":\n"<<(*split)<<".\n";
    THROW(fatal_error,"Invalid color flow.");
  }
  m_cfl  = split->GetFlavour();
  m_type = cstp::none;
  std::vector<Parton*> slist;
  msg_IODebugging()<<"---- "<<METHOD<<":\n"
	   <<"   Check spectators for [type = "<<split->GetType()<<"]"
	   <<" ("<<split->GetFlow(1)<<", "<<split->GetFlow(2)<<").\n";
  if (split->GetLeft() && split!=split->GetLeft())  {
    slist.push_back(split->GetLeft());
    msg_IODebugging()<<"   --> add left: "<<split->GetLeft()->GetType()
	     <<" ("<<split->GetLeft()->GetFlow(1)<<", "
	     <<split->GetLeft()->GetFlow(2)<<").\n";
  }
  if (split->GetRight() && split!=split->GetRight()) {
    slist.push_back(split->GetRight());
    msg_IODebugging()<<"   --> add right: "<<split->GetRight()->GetType()
	     <<" ("<<split->GetRight()->GetFlow(1)<<", "
	     <<split->GetRight()->GetFlow(2)<<").\n";
  }
  if (m_ewmode) {
    int sc=split->GetFlavour().IntCharge(); // splitter charge
    Singlet *sing(split->GetSing());
    if (split->GetFlavour().IsPhoton()) {
      // loop over spectators, add charged 
      for (PLiter pit(sing->begin());pit!=sing->end();++pit) {
        if (split == *pit) continue;
        int cc=(*pit)->GetFlavour().IntCharge();
        if (cc!=0) slist.push_back(*pit);
      }
      // keep track of number of possible spectators
      split->SetNumSpecs(slist.size());
    }
    else if (sc!=0) {
      // either add all possible spectators -
      // CSS_QED_SPECTATOR_SCHEME: All
      // or only antiparticle with smallest invariant mass -
      // CSS_QED_SPECTATOR_SCHEME: One (default)
      if (m_oneQEDspec) {
        bool found(false);
        std::map<double,std::pair<Parton*,Parton*>> pairmasses;
        // build all possible OSSF pairs
        for (PLiter piti(sing->begin());piti!=sing->end();++piti) {
          for (PLiter pitk(sing->begin());pitk!=sing->end();++pitk) {
            if (*piti==*pitk) continue;
            // IF/FI should be turned off if one-spectator mode is used
            if ((*piti)->GetType()!=(*pitk)->GetType()) continue;
            if ((*piti)->GetType()+(*pitk)->GetType() == -2 && !m_allowII) continue;
            if ((*piti)->GetFlavour()!=(*pitk)->GetFlavour().Bar()) continue;
            std::pair<Parton*,Parton*> pair(*piti,*pitk);
            double mass(dabs(((*piti)->Momentum()+(*pitk)->Momentum()).Abs2()));
            // if a pair with the same mass has already been filled, shift the bookkeeping mass to not overwrite anything
            // this only affects the priority order of spectator assignment and does not feed back into kinematics
            // the shift is small to minimise physics impact of any change in order
            // by using a negative shift, we ensure that FF dipoles, which are added to the map last, are prioritised
            while (pairmasses[mass].first) mass*=(1.+rpa->gen.Accu());
            pairmasses[mass]=pair;
          }
        }
        // pairs off partons, starting from pair with lowest invariant mass
        std::vector<Parton*> used;
        for (std::map<double,std::pair<Parton*,Parton*>>::const_iterator it=pairmasses.begin();it!=pairmasses.end();++it) {
          bool valid(true);
          for (size_t i(0);i<used.size();++i) {
            if (used[i]==it->second.first || used[i]==it->second.second) {
              // pair involves parton already assigned to a dipole
              valid=false;
              break;
            }
          }
          if (!valid) continue;
          used.push_back(it->second.first);
          used.push_back(it->second.second);
          if (it->second.first!=split && it->second.second!=split) {
            continue; // valid pair that does not include current splitter
          }
          Parton *spec((it->second.first!=split)?it->second.first:it->second.second);
          if (spec!=split->GetLeft() && spec!=split->GetRight()) {
            slist.push_back(spec);
          }
          else split->SetConnectedQEDSpec(true);
          found=true;
          break;
        }
        if (!found) {
          msg_IODebugging()<<" Can't assign OSSF partner. Grouping all unpaired charged partons.\n";
          for (PLiter pitk(sing->begin());pitk!=sing->end();++pitk) {
            if (*pitk==split || !(*pitk)->GetFlavour().Charge()) continue;
            if (split->GetType()+(*pitk)->GetType()==-2) { // II splitting
                if (!m_allowII) continue;
            }
            else if (split->GetType()+(*pitk)->GetType()==0) { // FI splitting
              if (!m_allowFI) continue;
            }
            if (find(used.begin(),used.end(),*pitk)==used.end()) {
              if (*pitk!=split->GetLeft() && *pitk!=split->GetRight()) {
                slist.push_back(*pitk);
              }
              else split->SetConnectedQEDSpec(true);
            }
          }
        }
      }
      else {
        for (PLiter pit(sing->begin());pit!=sing->end();++pit) {
          if (split == *pit) continue;
          int cc=(*pit)->GetFlavour().IntCharge();
          if (cc!=0) {
            bool add = true;
            if (split->GetType()+(*pit)->GetType() == -2) { // II splitting
              if (!m_allowII) add = false;
            }
            else if (split->GetType()+(*pit)->GetType() == 0) { // FI splitting
              if (!m_allowFI) add = false;
            }
            if (add && (*pit!=split->GetLeft() && *pit!=split->GetRight())) { // checks spectator is not same as QCD spectators
              slist.push_back(*pit);
            }
          }
        }
      }
    }
  }
  msg_IODebugging()<<"   ===> found "<<slist.size()<<" spectator(s).\n";
  split->SetNumSpecs(slist.size());
  for (size_t i(0);i<slist.size();i++) {
    msg_IODebugging()<<*slist[i];
  }

  // min of all 4 k0sq's if QED splittings are on, min of QCD k0sqi and k0sqf if not
  double t0 = m_ewmode ? Min(m_k0sqi[1],Min(m_k0sqf[1],Min(m_k0sqi[0],m_k0sqf[0])))
              : Min(m_k0sqi[0],m_k0sqf[0]);
  double t, y, z, phi;
  Parton *spect(NULL);
  Splitting_Function_Base *selected(NULL);
  for (size_t i(0);i<slist.size();++i) {
    int success(Generate(split,slist[i],t0,kt2win,t,y,z,phi));
    if (success!=0) {
      msg_IODebugging()<<"shrink evolution window "<<t0<<" -> "<<t<<"\n";
      m_sy     = y;
      m_sz     = z;
      m_sphi   = phi;
      m_st     = t0 = t;
      spect    = slist[i];
      selected = p_selected;
    }
  }
  split->SetTransition(selected && selected->GetFlavourC() == Flavour(kf_none));
  p_spect = NULL;
  p_selected = NULL;
  if (spect) {
    p_spect=spect;
    p_split->SetSpect(p_spect);
    p_selected=selected;
    msg_IODebugging()<<"selected "<<p_spect<<", t = "<<m_st
		     <<", y = "<<m_sy<<", z = "<<m_sz<<", phi = "<<m_sphi<<"\n";
  }
  ClearSpecs();
  ResetLastInt();
  return (p_spect!=NULL);
}

void Sudakov::TraceTransitionWindow(Parton *split,Parton *spect,
                                  double t0,double kt2win,bool boundaries)
{
  if (!m_transition_diagnostics || split->GetType()!=pst::FS) return;
  const auto channels = m_stmap.find(split->GetFlavour());
  if (channels==m_stmap.end()) return;
  const bool ff = spect->GetType()==pst::FS;
  const double Q2 = ff ? (split->Momentum()+spect->Momentum()).Abs2()
                       : -(split->Momentum()-spect->Momentum()).Abs2();
  double start = split->KtStart();
  if (spect==split->GetLeft()) start=Min(start,split->KtSoft(0));
  if (spect==split->GetRight()) start=Min(start,split->KtSoft(1));
  const double stop = Max(t0,kt2win);
  const double spectator_mass = sqrt(Max(0.,spect->Momentum().Abs2()));
  const size_t call = ++m_transition_diagnostic_call;
  // Raw connection attempts, including boundary failures and no conversion.
  // No PDF evaluation, RNG draw or shower-state modification is performed.
  for (const auto& channel : channels->second) {
    const double mass2 = channel.OutMass2();
    const int side = spect==split->GetLeft()?0:1;
    const double threshold = m_decouple_octet_scale
      ? Min(mass2,std::nextafter(split->TransitionStart(side),0.)) : mass2;
    msg_Out()<<"OCTET_WINDOW event="<<rpa->gen.NumberOfGeneratedEvents()
      <<" trial="<<rpa->gen.NumberOfTrials()<<" call="<<call
      <<" emitter="<<split->Id()<<" spectator="<<spect->Id()
      <<" topology="<<(ff?"FF":"FI")
      <<" pid="<<channel.GetFlavourB().Kfcode()
      <<" pt="<<sqrt(Max(0.,split->Momentum().PPerp2()))
      <<" start2="<<split->KtStart()<<" effective_start2="<<start
      <<" stop2="<<stop<<" winner2="<<kt2win
      <<" mass2="<<mass2<<" threshold2="<<threshold<<" dipole_q2="<<Q2
      <<" upper_ok="<<(threshold<start)
      <<" lower_ok="<<(threshold>stop)
      <<" mass_ok="<<(ff?Q2>sqr(channel.OutMass()+spectator_mass):Q2>0.)
      <<" ordinary_ok="<<boundaries<<"\n";
  }
}

int Sudakov::Generate(Parton *split,Parton *spect,
		      double t0,double kt2win,double &t,double &y,double &z,double &phi)
{
  ClearSpecs();
  ResetLastInt();
  p_split=split;
  p_spect=spect;
  double Q2(0.);
  int beam = -1;
  if (spect == NULL) return false; // guard clause against fake entries
  m_flspec = spect->GetFlavour();
  switch (split->GetType()) {
  case pst::FS:
    if (spect->GetType()==pst::FS) {
      Q2    = (split->Momentum()+spect->Momentum()).Abs2();
      const bool boundaries = DefineFFBoundaries(Q2,1.);
      TraceTransitionWindow(split,spect,t0,kt2win,boundaries);
      if (!boundaries) return false;
      break;
    }
    if (spect->GetType()==pst::IS) {
      Q2       = -(split->Momentum()-spect->Momentum()).Abs2();
      beam     = spect->Beam();
      const bool boundaries = DefineFIBoundaries(Q2,spect->Xbj(),beam);
      TraceTransitionWindow(split,spect,t0,kt2win,boundaries);
      if (!boundaries) return false;
      break;
    }
  case pst::IS:
    if (spect->GetType()==pst::FS) {
      Q2       = -(split->Momentum()-spect->Momentum()).Abs2();
      beam     = split->Beam();
      if (IsNan(Q2)) {
        msg_Error() << METHOD << " has no meaningful Q2 from:\n"
                    << "   " << split->Momentum() << " - " << spect->Momentum()
                    << "\n"
                    << (*split) << (*spect)
                    << "   will return false and hope for the best.\n";
        return false;
      }
      if (!DefineIFBoundaries(Q2,split->Xbj(),beam)) return false;
      break;
    }
    if (spect->GetType()==pst::IS) {
      Q2 = (split->Momentum()+spect->Momentum()).Abs2();
      beam = split->Beam();
      if (!DefineIIBoundaries(Q2,split->Xbj(),beam)) return false;
      break;
    }
  case pst::none:
    msg_Error()<<"Error in Sudakov::Generate : No pst-type for splitter.\n"
	       <<(*split);
    return false;
    Abort();
  }
  if (m_type==cstp::none) {
    msg_Error()<<"Error in Sudakov::Generate : No type for splitter.\n"
	       <<(*split);
    return false;
    Abort();
  }
  const bool can_transition = split->GetType() == pst::FS &&
      m_stmap.count(split->GetFlavour()) &&
      (m_octet_topology != 1 || spect->GetType() == pst::FS) &&
      (m_octet_topology != 2 || spect->GetType() == pst::IS);
  if (m_lastint < 0.0 || IsBad(m_lastint) || (!can_transition && m_lastint == 0.))
    return false;
  double last = 0.0;
  for (size_t i(0); i < m_splittings.size(); ++i)
    m_partint[i] = last += m_splittings[i]->Last();
  if (!m_partint.empty() && !IsEqual(m_partint.back(), m_lastint))
    msg_Error() << METHOD << "(): Error, last = " << m_lastint << " vs. "
                << m_partint.back() << "." << std::endl;
  m_lastint = m_partint.empty() ? 0. : m_partint.back();

  t = split->KtStart();
  msg_IODebugging()<<"starting scale "<<t<<", cutoff scale "<<t0<<"\n";
  if (p_spect==p_split->GetLeft() && t>p_split->KtSoft(0)) {
    msg_IODebugging()<<"reset starting scale "<<t<<" -> "<<split->KtSoft(0)<<"\n";
    t=split->KtSoft(0);
  }
  if (p_spect==p_split->GetRight() && t>p_split->KtSoft(1)) {
    msg_IODebugging()<<"reset starting scale "<<t<<" -> "<<split->KtSoft(1)<<"\n";
    t=split->KtSoft(1);
  }
  double x = 0.0;
  while (t >= Max(t0, kt2win)) {
    const double previous_t = t;
    t = m_lastint > 0. ? ProduceT(t) : 0.;
    p_split->SetForcedSplitting(false);
    if (m_forced_splittings &&
	p_split->GetType()==pst::IS &&
  t<sqr(p_split->GetFlavour().HadMass()) && t>Max(m_k0sqi[0],kt2win)) {
      if (FixOne(Flavour(kf_gluon),p_split->GetFlavour(),
		 p_spect->GetType()==pst::IS ? cstp::II : cstp::IF)) {
	t     = sqr(p_split->GetFlavour().HadMass());
	do {
	  z   = Z();
	} while (pow(z/m_zmax,m_gluon_xscaling_in_forced_splittings)<ran->Get());
	phi   = 2.*M_PI*ran->Get();
	split->SetSpect(p_spect);
	split->SetForcedSplitting(true);
	split->IncForcedTrials();
	if (split->ForcedTrials()>10) {
	  split->SetKtStart(0.0);
	  return false;
	}
	return -1;
      }
    }
    if (can_transition) {
      const auto& transitions = m_stmap.at(split->GetFlavour());
      const double tr_Q2 = p_spect->GetType() == pst::FS
                         ? (p_split->Momentum() + p_spect->Momentum()).Abs2()
                         : -(p_split->Momentum() - p_spect->Momentum()).Abs2();
      for (auto transit = transitions.begin(); transit != transitions.end();
           ++transit) {
        // Keep the ordinary mass atom when accessible. Otherwise place the
        // one-time offer just below the original connection starting boundary.
        const int side = p_spect == split->GetLeft() ? 0 : 1;
        const double threshold =
            m_decouple_octet_scale
                ? Min(transit->OutMass2(),
                      std::nextafter(split->TransitionStart(side), 0.))
                : transit->OutMass2();
        // Process each crossed threshold once, in descending ST_Set order.
        // The first spectator wins exact ties; lower/equal candidates are not
        // sampled.
        if (!(threshold < previous_t && threshold >= t &&
              threshold > Max(t0, kt2win)))
          continue;
        const double tr_mass = transit->OutMass();
        const double mT2 = sqr(tr_mass) + p_split->Momentum().PPerp2();
        if (IsBad(mT2)) continue;
        double tr_phw;
        if (p_spect->GetType() == pst::FS) {
          const double tr_spmass = sqrt(Max(0., p_spect->Momentum().Abs2()));
          if (!(tr_Q2 > sqr(tr_mass + tr_spmass))) continue;
          tr_phw = sqrt(sqr(tr_Q2) + sqr(sqr(tr_mass)) + sqr(sqr(tr_spmass)) -
                        2 * (tr_Q2 * sqr(tr_mass) + tr_Q2 * sqr(tr_spmass) +
                             sqr(tr_mass * tr_spmass))) /
                   fabs(tr_Q2 - sqr(tr_spmass));
        } else {
          const Flavour spec_fl = p_spect->GetFlavour();
          if (spec_fl.Kfcode() == kf_none)
            THROW(fatal_error, "Transition spectator has no flavour.");

          const int beam = p_spect->Beam();
          const double eta = p_spect->Xbj();
          const double r = 1. + sqr(tr_mass) / tr_Q2;
          if (m_disablepdfrescaling) {
            if (!(r * eta <= 1.) || !transit->CheckPDF(r * eta, spec_fl, beam))
              continue;
            // The x factors in the PDF ratio cancel the explicit 1/r.
            tr_phw = 1.;
          } else {
            const double num = transit->GetXPDF(mT2, r * eta, spec_fl, beam);
            const double den = transit->GetXPDF(mT2, eta, spec_fl, beam);
            if (!std::isfinite(num) || !std::isfinite(den) || den == 0. ||
                num == -1. || den == -1.)
              continue;
            tr_phw = num / den / r;
          }
        }
        // For hard event/shower comparison: use the converting gluon's beam
        // pT, not the mass threshold that orders the transition. With Born
        // dijets and METS{H_T2/4}, this equals the hard-event mu_R^2.
        const double alpha_s = (*MODEL::as)(mT2);
        const double physical_arg = tr_phw * transit->SudArg() * alpha_s;
        if (IsBad(physical_arg))
          THROW(fatal_error, "Invalid gluon-to-octet transition probability");
        if (physical_arg <= 0.) continue;
        const double enhanced_arg = tr_efac * physical_arg;
        if (IsBad(enhanced_arg))
          THROW(fatal_error, "Gluon-to-octet enhancement exponent overflow");
        const double physical_probability = -std::expm1(-physical_arg);
        const double enhanced_probability = -std::expm1(-enhanced_arg);
        if (enhanced_probability == 0.)
          THROW(fatal_error,
                "Gluon-to-octet enhancement probability underflow");
        if (enhanced_probability == 1. && physical_probability < 1.)
          THROW(fatal_error, "QUARKONIA: Enhance saturates the transition "
                             "probability; reduce it");
        if (ran->Get() < enhanced_probability) {
          t = threshold;
          y = 0.;
          z = 1;
          phi = 0.;
          split->SetSpect(p_spect);
          p_selected = (Splitting_Function_Base*)(&*transit);
          split->SetTransition(true);
          m_weight *= physical_probability / enhanced_probability;
          return true;
        }
        if (tr_efac != 1.) {
          const double survival_weight = exp(enhanced_arg - physical_arg);
          if (IsBad(survival_weight))
            THROW(fatal_error, "Gluon-to-octet survival weight overflow");
          // Accumulate across spectators as for ordinary vetoes. Keep the
          // scale-resolved correction in case another emitter wins.
          m_weight *= survival_weight;
          // A declined channel precedes an accepted channel at the same mass.
          // Store just above the atom so strict scale cuts retain that
          // decision.
          split->Weights().push_back(std::make_pair(
              std::nextafter(threshold,
                             std::numeric_limits<double>::infinity()),
              survival_weight));
        }
      }
    } // closes transition handling
    if (m_lastint == 0. || (can_transition && t < Max(t0, kt2win))) return 0;
    SelectOne();
    split->SetSpect(p_spect=p_selected->SelectSpec());
    z = Z();
    double k0sq;
    // set k0sq correctly according to QCD or QED splitting
    // quarks should not be involved below k0sq_QCD
    if (p_selected->GetFlavourA().StrongCharge()
        || p_selected->GetFlavourB().StrongCharge()
        || p_selected->GetFlavourC().StrongCharge())
      k0sq = p_split->GetType()==pst::IS?m_k0sqi[0]:m_k0sqf[0];
    else
      k0sq = p_split->GetType()==pst::IS?m_k0sqi[1]:m_k0sqf[1];
    if (t<Max(t0,k0sq))  return false;
    if (p_selected->GetFlavourA().IsGluon() &&
      p_selected->GetFlavourB().IsQuark() &&
      t<k0sq*m_k0sq_gsplit_fac) return false;
    m_flspec  = p_spect->GetFlavour();
    double Q2 = 0.;
    m_type=split->GetType()==pst::FS?
      (split->GetSpect()->GetType()==pst::FS?cstp::FF:cstp::FI):
      (split->GetSpect()->GetType()==pst::FS?cstp::IF:cstp::II);
    const Mass_Selector *ms(p_selected->Lorentz()->MS());
    switch (m_type) {
    case (cstp::FF) : {
      double mi2 = sqr(ms->Mass(((*m_splitter)->GetFlavourB())));
      double mj2 = sqr(ms->Mass(((*m_splitter)->GetFlavourC())));
      double mk2 = sqr(ms->Mass(m_flspec));
      Q2 = (split->Momentum()+split->GetSpect()->Momentum()).Abs2();
      if (Q2<=mi2+mj2+mk2) return false;
      y = p_shower->KinFF()->GetY(Q2,t,z,mi2,mj2,mk2,
				  (*m_splitter)->GetFlavourA(),
				  (*m_splitter)->GetFlavourC());
      x = 0.;
      if (y<0.0 || y>1.0) continue;
    }
      break;
    case (cstp::FI) : {
      double mi2 = sqr(ms->Mass(((*m_splitter)->GetFlavourB())));
      double mj2 = sqr(ms->Mass(((*m_splitter)->GetFlavourC())));
      double ma2 = sqr(ms->Mass(m_flspec));
      double mij2 = sqr(ms->Mass(((*m_splitter)->GetFlavourA())));
      Q2 = -(split->Momentum() - split->GetSpect()->Momentum()).Abs2();
      y = p_shower->KinFI()->GetY(-Q2, t, z, mi2, mj2, ma2,
                                  (*m_splitter)->GetFlavourA(),
                                  (*m_splitter)->GetFlavourC());
      y = 1.0 - y * (-Q2 - mij2 - ma2) / (-Q2 - mi2 - mj2 - ma2);
      x = split->GetSpect()->Xbj();
      if (y<0.0 || y>1.0-x) continue;
    }
      break;
    case (cstp::IF) : {
      double ma2 = sqr(ms->Mass(((*m_splitter)->GetFlavourA())));
      double mi2 = sqr(ms->Mass(((*m_splitter)->GetFlavourC())));
      double mk2 = sqr(ms->Mass(m_flspec));
      Q2 = -(split->Momentum()-split->GetSpect()->Momentum()).Abs2();
      y = p_shower->KinIF()->GetY(-Q2,t,z,ma2,mi2,mk2,
				  (*m_splitter)->GetFlavourB(),
				  (*m_splitter)->GetFlavourC());
      x = split->Xbj();
      double k0sqi = m_ewmode ? Min(m_k0sqi[0],m_k0sqi[1]) : m_k0sqi[0];
      if (t<k0sqi || y<0.0 || y>1.0 || z<x) continue;
    }
      break;
    case (cstp::II) : {
      double ma2 = sqr(ms->Mass(((*m_splitter)->GetFlavourA())));
      double mi2 = sqr(ms->Mass(((*m_splitter)->GetFlavourC())));
      double mb2 = sqr(ms->Mass(m_flspec));
      Q2 = (split->Momentum()+split->GetSpect()->Momentum()).Abs2();
      y = p_shower->KinII()->GetY(Q2,t,z,ma2,mi2,mb2,
				  (*m_splitter)->GetFlavourB(),
				  (*m_splitter)->GetFlavourC());
      x   = split->Xbj();
      double k0sqi = m_ewmode ? Min(m_k0sqi[0],m_k0sqi[1]) : m_k0sqi[0];
      if (t<k0sqi || y<0.0 || y>1.0-z || z<x) continue;
    }
      break;
    default:
      msg_Error()<<"Error in Sudakov::Generate!"<<std::endl;
      Abort();
    }
    const bool veto(Veto(Q2, x,t,y,z));
    if (m_keeprewinfo) {
      double accwgt = Selected()->LastAcceptanceWeight();
      if (Selected()->HasEnhancementFunction()) accwgt /= Selected()->EFac();
      const double lastscale(Selected()->LastScale());
      if (accwgt < 1.0 && accwgt > 0.0 && lastscale > m_reweightscalecutoff) {
        Sudakov_Reweighting_Info info;
        info.accepted = veto;
        info.scale = lastscale;
        info.accwgt = accwgt;
        info.lastj = Selected()->Lorentz()->LastJ();
        info.lastcpl = Selected()->Coupling()->Last();
        info.sf = Selected();
        info.x = x;
        info.y = y;
        info.z = z;
        info.Q2 = Q2;
        info.flspec = Selected()->Lorentz()->FlSpec();
        info.beam = Selected()->Lorentz()->GetBeam();
        p_split->SudakovReweightingInfos().push_back(info);
      }
    }
    if (veto) {
      phi = 2.0*M_PI*ran->Get();
      return 1;
    }
  }
  return 0;
}

bool Sudakov::DefineFFBoundaries(double Q2,double x)
{
  double k0sqf = m_ewmode ? Min(m_k0sqf[0],m_k0sqf[1]) : m_k0sqf[0];
  if (4.*k0sqf>Q2) return false;
  
  m_type=cstp::FF;
  double deltaz(sqrt(1.-4.*k0sqf/Q2));
  m_zmin   = 0.5*(1.-deltaz);
  m_zmax   = 0.5*(1.+deltaz);
  m_scale  = p_split->KtStart();
  double over(OverIntegrated(m_zmin,m_zmax,m_scale,Q2));
  if (over<0. || IsNan(over)) {
    msg_Error()<<"Error in "<<METHOD<<"\n"
    	       <<"   Integral for SF's<0 :"
	       <<"{"<<m_zmin<<","<<m_zmax<<","<<m_scale<<"}"<<endl;
    return false;
  }
  return true;
}

bool Sudakov::DefineFIBoundaries(double Q2,double x,int beam)
{
  double k0sqf = m_ewmode ? Min(m_k0sqf[0],m_k0sqf[1]) : m_k0sqf[0];
  if (p_pdf[beam]==NULL) return false;
  double xmax = p_pdf[beam]->XMax(); 
  double xmin = Max(1.e-6,p_pdf[beam]->XMin());
  if (x>=xmax || x<=xmin)                                   return false;
  if (k0sqf*x>Q2*(1.-x))                                    return false;
  if (Q2<=p_pdf[beam]->Q2Min() || Q2>=p_pdf[beam]->Q2Max()) return false;

  m_type=cstp::FI;
  double deltaz(1.0-4.0*Min(1.0,x/(1.0-x))*(k0sqf/Q2));
  if (deltaz<0.0) return false;
  deltaz=sqrt(deltaz);
  m_zmin   = 0.5*(1.0-deltaz);
  m_zmax   = 0.5*(1.0+deltaz);
  m_scale  = p_split->KtStart();
  double over(OverIntegrated(m_zmin,m_zmax,m_scale,x,beam));
  if (over<0. || IsNan(over)) {
    msg_Error()<<"Error in "<<METHOD<<"\n"
    	       <<"   Integral for SF's<0 :"
	       <<"{"<<m_zmin<<","<<m_zmax<<","<<m_scale<<"}"<<endl;
    return false;
  }
  return true;
}

bool Sudakov::DefineIFBoundaries(double Q2,double x,int beam)
{
  if (p_pdf[beam]==NULL) return false;
  double k0sqi = m_ewmode ? Min(m_k0sqi[0],m_k0sqi[1]) : m_k0sqi[0];
  double xmax = p_pdf[beam]->XMax();
  double xmin = Max(1.e-6,p_pdf[beam]->XMin());
  if (x>=xmax || x<=xmin)                                   return false;
  if (k0sqi>Q2)                                             return false;
  if (Q2<=p_pdf[beam]->Q2Min() || Q2>=p_pdf[beam]->Q2Max()) return false;

  m_type=cstp::IF;
  m_zmin   = x/xmax;
  m_zmax   = Q2/(Q2+k0sqi);
  if (m_zmin>m_zmax) return false;
  m_scale  = p_split->KtStart();
  double over(OverIntegrated(m_zmin,m_zmax,m_scale,x,beam));
  if (over<0. || IsNan(over)) {
    msg_Error()<<"Error in "<<METHOD<<"\n"
    	       <<"   Integral for SF's<0 :"
	       <<"{"<<m_zmin<<","<<m_zmax<<","<<m_scale<<"}"<<endl;
    return false;
  }
  return true;
}

bool Sudakov::DefineIIBoundaries(double Q2,double x,int beam)
{
  if (p_pdf[beam]==NULL) return false;
  double k0sqi = m_ewmode ? Min(m_k0sqi[0],m_k0sqi[1]) : m_k0sqi[0];
  double xmax = p_pdf[beam]->XMax();
  double xmin = Max(1.e-6,p_pdf[beam]->XMin());
  if (x>=xmax || x<=xmin)                                   return false;
  if (k0sqi>Q2)                                             return false;
  if (Q2<=p_pdf[beam]->Q2Min() || Q2>=p_pdf[beam]->Q2Max()) return false;

  m_type=cstp::II;
  m_zmin   = x/xmax;
  m_zmax   = Q2/(Q2+k0sqi);
  if (m_zmin>m_zmax) return false;
  m_scale  = p_split->KtStart();
  double over(OverIntegrated(m_zmin,m_zmax,m_scale,x,beam,Q2));
  if (over<0. || IsNan(over)) {
    msg_Error()<<"Error in "<<METHOD<<"\n"
    	       <<"   Integral for SF's<0 :"
	       <<"{"<<m_zmin<<","<<m_zmax<<","<<m_scale<<"}"<<endl;
    return false;
  }
  return true;
}


double Sudakov::OverIntegrated(const double zmin,const double zmax,
			       const double scale,const double xbj,int beam,
                               const double Q2) {
  for (m_splitter=m_splittings.begin();m_splitter!=m_splittings.end();m_splitter++) {
    if (!IsEqual((*m_splitter)->EFac(),1.))
      msg_Debugging() << "Sudakov::OverIntegrated: m_splitter->EFac() = "<<(*m_splitter)->EFac()<<"\n";
    if ((*m_splitter)->GetType()==m_type && (*m_splitter)->Coupling()->AllowSpec(p_spect->GetFlavour())) {
      if ((*m_splitter)->PureQCD() && 
	  !(p_split->GetLeft()==p_spect || p_split->GetRight()==p_spect)) continue;
    // for quark splitter, check if colour partner is also allowed as a QED spectator
    if (!(*m_splitter)->PureQCD() && p_split->GetFlavour().IsQuark() && m_oneQEDspec && 
        (p_split->GetLeft()==p_spect || p_split->GetRight()==p_spect) && 
        !p_split->ConnectedQEDSpec()) continue;
      bool match=false;
      switch (m_type) {
      case cstp::FF:
      case cstp::FI:
	if ((*m_splitter)->GetFlavourA()==m_cfl) match=true;
	break;
      case cstp::IF:
      case cstp::II:
	if ((*m_splitter)->GetFlavourB()==m_cfl) match=true;
	break;
      case cstp::none:
	THROW(fatal_error,"Internal error");
      }
      if (match) {
	(*m_splitter)->AddSpec(p_spect);
	(*m_splitter)->SetSpec(p_spect);
  (*m_splitter)->SetSplitter(p_split);
	if (beam!=-1) (*m_splitter)->Lorentz()->SetBeam(beam);
	m_lastint += (*m_splitter)->OverIntegrated(zmin,zmax,scale,xbj,Q2);
	if (m_lastint>0. && m_lastint <0.) cout<<(*this);
  if (IsNan(m_lastint) || m_lastint < 0.) {
    msg_Error()<<"m_lastint = "<<m_lastint<<"\n";
  }
      }
    }  
  }
  return m_lastint;
}

double Sudakov::ProduceT(double t) {
  const double ne = 2. * M_PI / m_lastint;
  const double next = t * exp(log(ran->Get()) * Max(ne,2*M_PI/p_shower->OverintCut()));
  if (next >= 0. && next < t) return next;

  THROW(fatal_error,
        "Sudakov scale proposal is invalid or cannot decrease the scale.");
}

bool Sudakov::Veto(double Q2,double x,double t,double y,double z) {
  if (!Splitting(Q2,x,t,y,z))          return false;
  return true;
}

bool Sudakov::Splitting(double Q2,double x,double t,double y,double z) {
  double wt = RejectionWeight(z,y,x,t,Q2);
  const int sign=p_selected->SFSign();
  const double bound=p_selected->EFac();
  const double efac=p_selected->EFac(z,y,x,t,Q2);
  const double physical_acceptance=wt/(sign*bound);
  // Keep the constant-enhancement path numerically unchanged.
  if (efac!=bound) wt*=efac/bound;
  double rn(ran->Get());
  if (rn>wt) {
    if (sign != 1 || !IsEqual(efac, 1.) || efac != bound) {
      m_weight*=(1.0-physical_acceptance)/(1.0-wt);
      p_split->Weights().push_back
	(std::make_pair(t,(1.0-physical_acceptance)/(1.0-wt)));
    }
    return false;
  }
  else {
    m_weight*=1.0/(sign*efac);
  }
  return true;
}

void Sudakov::SetQEDSpectatorScheme(csssp::code mode) {
  if (mode==csssp::code::one) m_oneQEDspec = true;
  else if (mode==csssp::code::all) m_oneQEDspec = false;
  else THROW(fatal_error, "Unknown spectator scheme");
}

// the below functions are never used
const SF_E_Map *Sudakov::HasKernel(const ATOOLS::Flavour &fli,
				   const ATOOLS::Flavour &flj,
				   const cstp::code type) const
{
  const SF_EEE_Map *cmap(&m_sffmap);
  if (type==cstp::FI) cmap=&m_sfimap;
  else if (type==cstp::IF) cmap=&m_sifmap;
  else if (type==cstp::II) cmap=&m_siimap;
  SF_EEE_Map::const_iterator eees(cmap->find(fli));
  if (eees==cmap->end()) return NULL;
  SF_EE_Map::const_iterator ees(eees->second.find(flj));
  if (ees==eees->second.end()) return NULL;
  return &ees->second;
}

int Sudakov::HasKernel(const ATOOLS::Flavour &fli,
                       const ATOOLS::Flavour &flj,
                       const ATOOLS::Flavour &flk,
                       const cstp::code type) const
{
  // find whether a kernel for ij k -> i j k exists and which coupling type
  // it has, i.e. doesn't exist (=0), qcd (=1), ew (=2), qcd and ew (=3)
  // the latter can happen e.g. if  i=q  j=qbar  k=q'  where ij = {G | P}
  int cpl=0;
  const SF_E_Map * sfmap = HasKernel(fli, flj, type);
  if (sfmap==NULL) return 0;
  for (SF_E_Map::const_iterator es=sfmap->begin(); es!=sfmap->end(); ++es) {
    Splitting_Function_Base* sf = es->second;
    if (sf->Coupling()->AllowSpec(flk)) {
      if (sf->PureQCD()) cpl|=1;
      else cpl|=2;
    }
  }
  return cpl;
}

double Sudakov::CplFac(const ATOOLS::Flavour &fli,const ATOOLS::Flavour &flj,
                       const ATOOLS::Flavour &flk,const cstp::code type,
		       const int cpl,const double &mu2) const
{
  const SF_E_Map * sfmap = HasKernel(fli, flj, type);
  if (sfmap==NULL) return 0;
  for (SF_E_Map::const_iterator es=sfmap->begin(); es!=sfmap->end(); ++es) {
    Splitting_Function_Base* sf = es->second;
    if (sf->Coupling()->AllowSpec(flk)) {
      if (cpl==1 && sf->PureQCD()) return sf->Coupling()->CplFac(mu2);
      if (cpl==2 && !sf->PureQCD()) return sf->Coupling()->CplFac(mu2);
    }
  }
  return -1.0;
}
