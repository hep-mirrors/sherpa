#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include <cmath>
#include <fstream>
#include <filesystem>

using namespace SPINDLE;

Spindle_Analysis::Spindle_Analysis() :
  m_esys(0.), m_active(false), m_stage(Stage::formation) {}

Spindle_Analysis & Spindle_Analysis::Instance() {
  static Spindle_Analysis analysis;
  return analysis;
}

const char * const Spindle_Analysis::s_routes[] =
  {"pair","resonance","single","lightest","lightpair","exit"};
const char * const Spindle_Analysis::s_classes[] =
  {"PP","PV","VV","other","baryons"};
const char * const Spindle_Analysis::s_species[] =
  {"pi","rho","omega","eta","etaprime"};
const char * const Spindle_Analysis::s_origins[] =
  {"decay_hh","exit","singlet_rescue","single","decay_hc"};

int Spindle_Analysis::Species(const long & kf) {
  switch (kf) {
  case 111: case 211: return 0;
  case 113: case 213: return 1;
  case 223: return 2;
  case 221: return 3;
  case 331: return 4;
  default: return -1;
  }
}

void Spindle_Analysis::Book(const std::string & name,const double & lo,
                            const double & hi,const size_t & n) {
  m_histos[name] = Histogram{lo,hi,std::vector<double>(n,0.)};
}

void Spindle_Analysis::Init(const bool & active) {
  m_active = active;
  if (!m_active) return;
  for (const char * m : {"M_primary","M_secondary","M_final"}) Book(m,0.,10.,100);
  Book("z_split_formation",0.,1.,50);
  Book("kT_split_formation",0.,3.,60);
  Book("dphi_split_formation",0.,M_PI/2.,30);
  for (const char * s : {"formation","decay"})
    Book(std::string("l_")+s,-0.5,100.5,101);
  Book("massification_group",0.5,40.5,40);
  Book("singlet_rescue",-0.5,5.5,6);
  //! light decays: 0 the cluster's J kept, 1 redrawn, 2 no draw at all
  Book("J_redraw",-0.5,2.5,3);
  for (const char * q : {"c","b"})
    for (const char * r : {"incl","1st","2nd"})
      Book(std::string("x_")+q+"_"+r,0.,1.2,60);
  for (const char * o : s_origins) Book(std::string("x_bhad_")+o,0.,1.2,60);
  Book("x_bhad_all",0.,1.2,60);
  for (const char * st : {"decay_hh","decay_hc"})
    Book(std::string("x_bcl_")+st,0.,1.2,60);
  Book("attempt_result",-0.5,5.5,6);
  Book("gluon_outcome",-0.5,3.5,4);
  BookLight();
  BookLeading();
  BookHadronCluster();
  BookSources();
}

/*!
  The light clusters' decays and the hadrons' origins.
*/
void Spindle_Analysis::BookLight() {
  Book("decay_light",-0.5,5.5,6);
  for (const char * c : {"V","P","P0"})
    for (const char * o : {"hadron","res","none"})
      Book(std::string("M_")+c+"_"+o,0.,3.,150);
  Book("E_budget",-0.5,9.5,10);
  Book("N_budget",-0.5,9.5,10);
  Book("channel_light",-0.5,4.5,5);
  for (const char * r : s_routes) {
    Book(std::string("M_light_")+r,0.,5.,200);
    Book(std::string("JPC_light_")+r,-0.5,65.5,66);
  }
  for (const char * c : s_classes) Book(std::string("M_light_")+c,0.,5.,200);
  Book("M_light_primary",0.,5.,200);
  Book("M_light_secondary",0.,5.,200);
  Book("Mcrit_light",0.,6.,240);
  for (const char * s : {"formation","decay"}) {
    Book(std::string("orbital_")+s,-0.5,4.5,5);
    Book(std::string("log_bperp_")+s,-4.,16.,200);
    Book(std::string("log_lbar_")+s,-4.,16.,200);
    Book(std::string("pstar_")+s,0.,3.,150);
    Book(std::string("sigma_")+s,0.,10.,200);
    Book(std::string("log_position_")+s,-4.,16.,200);
  }
  Book("M_over_crit_light",0.,3.,120);
  Book("dl_light",-10.5,10.5,21);
  for (const char * h : s_species) Book(std::string("origin_")+h,-0.5,4.5,5);
}

void Spindle_Analysis::BookHadronCluster() {
  Book("z_hc",0.,1.,50);
  Book("kt_hc",0.,2.,40);
  for (const char * n : {"all","rho","omega","eta"})
    Book(std::string("M_hc_")+n,0.,6.,120);
}

void Spindle_Analysis::BookSources() {
  Book("source",-0.5,3.5,4);
  Book("blob_mass",0.,10.,200);
  Book("blob_npartons",-0.5,40.5,41);
  Book("blob_ngluons",-0.5,40.5,41);
  Book("parton_estar",0.,5.,100);
  Book("parton_log_tprod",-4.,4.,160);
  Book("parton_log_spread",-4.,8.,240);
  Book("parton_log_dx",-4.,4.,160);
  Book("parton_log_dt",-4.,4.,160);
  Book("parton_sigma",0.,5.,100);
  for (const char * n : {"M_primary","M_secondary","M_final","l_formation",
                         "l_decay","z_split_formation","kT_split_formation",
                         "gluon_outcome","singlet_rescue",
                         "attempt_result","decay_light","channel_light",
                         "N_budget","E_budget","Mcrit_light",
                         "M_over_crit_light","M_light_primary",
                         "M_light_secondary","z_hc","M_hc_all",
                         "origin_pi","sigma_formation","blob_mass",
                         "blob_npartons","blob_ngluons","parton_estar",
                         "parton_log_tprod","parton_log_spread",
                         "parton_log_dx","parton_log_dt","parton_sigma"}) {
    const Histogram & h = m_histos.at(n);
    for (const char * t : {"_decb","_decc"})
      Book(std::string(n)+t,h.lo,h.hi,h.bins.size());
  }
}

/*!
  A b hadron's decay is a b decay even if the hadron also carries c.
*/
Spindle_Analysis::Source Spindle_Analysis::SourceOf(const long & kf) {
  if (kf==0) return Source::hard;
  if (HasB(kf)) return Source::b_decay;
  if (HasC(kf)) return Source::c_decay;
  return Source::other_decay;
}

void Spindle_Analysis::SetSource(const Source & s) {
  m_suffix = s==Source::b_decay ? "_decb" : (s==Source::c_decay ? "_decc" : "");
  FillOne("source",double(int(s)),1.);
}

void Spindle_Analysis::Fill(const std::string & name,const double & x,
                            const double & w) {
  if (!m_active) return;
  FillOne(name,x,w);
  if (!m_suffix.empty()) FillOne(name+m_suffix,x,w);
}

void Spindle_Analysis::FillOne(const std::string & name,const double & x,
                               const double & w) {
  if (!m_active) return;
  std::map<std::string,Histogram>::iterator h(m_histos.find(name));
  if (h==m_histos.end()) return;
  if (x<h->second.lo) { h->second.under += w; return; }
  if (!(x<h->second.hi)) { h->second.over += w; return; }
  const size_t n = h->second.bins.size();
  h->second.bins[size_t((x-h->second.lo)/(h->second.hi-h->second.lo)*n)] += w;
}

/*!
  0 pi, 1 K, 2 eta and eta', 3 light vector, 4 other light meson, 5 octet
  baryon, 6 decuplet baryon, 7 other baryon, 8 with c or b, 9 photon; from
  the code's digits: a baryon has a thousands digit, a ground state no
  ten-thousands digit.
*/
int Spindle_Analysis::BudgetClass(const long & kf) {
  const long k = labs(kf);
  if (k==22) return 9;
  for (const long d : {(k/1000)%10,(k/100)%10,(k/10)%10})
    if (d==4 || d==5) return 8;
  const bool ground = k<10000, baryon = (k/1000)%10!=0;
  if (baryon) return !ground ? 7 : (k%10==2 ? 5 : (k%10==4 ? 6 : 7));
  if (k==111 || k==211) return 0;
  if (k==130 || k==310 || k==311 || k==321) return 1;
  if (k==221 || k==331) return 2;
  if (ground && k%10==3) return 3;
  return 4;
}

void Spindle_Analysis::FillSplit(const double & z,const double & kt) {
  const std::string s = m_stage==Stage::formation ? "formation" : "decay";
  Fill("z_split_"+s,z);
  Fill("kT_split_"+s,kt);
}

void Spindle_Analysis::FillStaged(const std::string & base,const double & x) {
  if (!m_active) return;
  Fill(base+"_"+(m_stage==Stage::formation ? "formation" : "decay"),x);
}

void Spindle_Analysis::FillSplitPlane(const ATOOLS::Vec4D & pg,
                                      const ATOOLS::Vec3D & lpol,
                                      const ATOOLS::Vec4D & pb) {
  if (!m_active) return;
  ATOOLS::Vec3D n = pg;
  if (n.Abs()<1.e-12) return;
  n = n/n.Abs();
  const ATOOLS::Vec3D e = lpol-(lpol*n)*n, t = ATOOLS::Vec3D(pb)-(ATOOLS::Vec3D(pb)*n)*n;
  if (e.Abs()<1.e-12 || t.Abs()<1.e-12) return;
  const double c = std::fabs(e*t)/(e.Abs()*t.Abs());
  Fill(std::string("dphi_split_")+(m_stage==Stage::formation ? "formation" : "decay"),
       std::acos(c<1. ? c : 1.));
}

void Spindle_Analysis::Write() const {
  if (!m_active) return;
  const std::filesystem::path dir = "Spindle_Analysis";
  std::error_code ec;
  std::filesystem::create_directory(dir,ec);
  for (const auto & f : std::filesystem::directory_iterator(dir,ec))
    if (f.is_regular_file()) std::filesystem::remove(f.path(),ec);
  for (const auto & h : m_histos) {
    std::ofstream out((dir/(h.first+".dat")).string());
    const size_t n = h.second.bins.size();
    const double w = (h.second.hi-h.second.lo)/double(n);
    double entries = h.second.under+h.second.over;
    for (double b : h.second.bins) entries += b;
    out<<"# "<<h.first<<": entries "<<entries<<", underflow "<<h.second.under
       <<", overflow "<<h.second.over<<"\n";
    for (size_t i=0;i<n;i++)
      out<<h.second.lo+i*w<<" "<<h.second.lo+(i+1)*w<<" "<<h.second.bins[i]<<"\n";
  }
}

/*!
  1- and 0- clusters by what became of them: one hadron of their J^PC, a
  rho, omega, eta or eta' in the decay's pair, or none.
*/
void Spindle_Analysis::FillResonance(const double & mass,const int & twoJ,
                                     const int & P,const int & C,
                                     const Route & route,const long & kf1,
                                     const long & kf2) {
  if (!m_active || P!=-1 || (twoJ!=0 && twoJ!=2)) return;
  const bool vec = twoJ==2;
  auto res = [&vec](const long & kf) {
    const long k = labs(kf);
    return vec ? (k==113 || k==213 || k==223) : (k==221 || k==331);
  };
  std::string out = "none";
  if (route==Route::resonance || route==Route::single) out = "hadron";
  else if (res(kf1) || res(kf2)) out = "res";
  Fill(std::string(vec ? "M_V_" : "M_P_")+out,mass);
  //! a neutral self-conjugate 0- cluster, the only one an eta can come from
  if (!vec && C!=0) Fill("M_P0_"+out,mass);
}

/*!
  The mass of a cluster decaying into a hadron and a cluster, for every such
  decay and for those whose hadron is a rho, an omega or an eta.
*/
void Spindle_Analysis::FillHadronCluster(const double & mass,const long & kf) {
  if (!m_active) return;
  Fill("M_hc_all",mass);
  const long k = labs(kf);
  if (k==113 || k==213) Fill("M_hc_rho",mass);
  if (k==223) Fill("M_hc_omega",mass);
  if (k==221) Fill("M_hc_eta",mass);
}

void Spindle_Analysis::FillClusterDecay(const double & mass,
                                        const double & mcrit,
                                        const bool & primary,const int & twoJ,
                                        const int & P,const int & C,
                                        const Route & route,const long & kf1,
                                        const long & kf2) {
  FillResonance(mass,twoJ,P,C,route,kf1,kf2);
  if (!m_active) return;
  if (mcrit>0.) {
    Fill("Mcrit_light",mcrit);
    Fill("M_over_crit_light",mass/mcrit);
  }
  const int r = int(route);
  Fill("decay_light",r);
  Fill(std::string("M_light_")+s_routes[r],mass);
  Fill(std::string("JPC_light_")+s_routes[r],6*(twoJ/2)+(P>0 ? 3 : 0)+C+1);
  Fill(primary ? "M_light_primary" : "M_light_secondary",mass);
  if (kf1==0 || kf2==0) return;
  const int c = PairClass(kf1,kf2);
  Fill("channel_light",c);
  Fill(std::string("M_light_")+s_classes[c],mass);
}

/*!
  x_lhad_<origin> and the endpoint trio.
*/
void Spindle_Analysis::BookLeading() {
  for (const char * o : s_origins) Book(std::string("x_lhad_")+o,0.,1.2,60);
  Book("x_lhad_all",0.,1.2,60);
  Book("endpoint_msys",0.,10.,100);
  Book("endpoint_xsys",0.,1.2,60);
}

void Spindle_Analysis::FillEndpoint(const ATOOLS::Vec4D & Q) {
  if (!m_active || !m_suffix.empty() || m_esys<=0.) return;
  FillOne("endpoint_msys",sqrt(ATOOLS::Max(Q.Abs2(),0.)),1.);
  FillOne("endpoint_xsys",2.*ATOOLS::Vec3D(Q).Abs()/m_esys,1.);
}

void Spindle_Analysis::FillHadron(const long & kf,const Origin & origin,
                                  const ATOOLS::Vec4D & p) {
  if (!m_active) return;
  const int bc = BudgetClass(kf);
  Fill("E_budget",double(bc),p[0]);
  Fill("N_budget",double(bc));
  if (HasB(kf) && m_esys>0.) {
    const double x = 2.*ATOOLS::Vec3D(p).Abs()/m_esys;
    Fill(std::string("x_bhad_")+s_origins[int(origin)],x);
    Fill("x_bhad_all",x);
  }
  else if (m_suffix.empty() && !HasC(kf) && m_esys>0.) {
    const double x = 2.*ATOOLS::Vec3D(p).Abs()/m_esys;
    FillOne(std::string("x_lhad_")+s_origins[int(origin)],x,1.);
    FillOne("x_lhad_all",x,1.);
  }
  const int k = Species(kf);
  if (k<0) return;
  Fill(std::string("origin_")+s_species[k],int(origin));
}

void Spindle_Analysis::FillBCluster(const std::string & stage,
                                    const ATOOLS::Vec4D & P,
                                    const long & kf1,const long & kf2) {
  if (!m_active || m_esys<=0. || !(HasB(kf1) || HasB(kf2))) return;
  Fill(std::string("x_bcl_")+stage,2.*ATOOLS::Vec3D(P).Abs()/m_esys);
}

/*!
  A quark 5, a diquark with a 5 among its thousands and hundreds digits, a
  hadron with one among its thousands, hundreds and tens digits.
*/
bool Spindle_Analysis::HasB(const long & kf) {
  const long k = labs(kf);
  if (k==5) return true;
  for (const long d : {(k/1000)%10,(k/100)%10,(k/10)%10}) if (d==5) return true;
  return false;
}

/*!
  As HasB, for 4.
*/
bool Spindle_Analysis::HasC(const long & kf) {
  const long k = labs(kf);
  if (k==4) return true;
  for (const long d : {(k/1000)%10,(k/100)%10,(k/10)%10}) if (d==4) return true;
  return false;
}

/*!
  A baryon has a non-zero thousands digit; a ground-state meson has a code
  below 1000, its last digit 2J+1.
*/
int Spindle_Analysis::PairClass(const long & kf1,const long & kf2) {
  int n[2] = {0,0};
  const long kf[2] = {kf1,kf2};
  for (int i=0;i<2;i++) {
    if ((kf[i]/1000)%10!=0) return 4;
    if (kf[i]<100 || kf[i]>=1000) return 3;
    if (kf[i]%10==3) n[1]++;
    else if (kf[i]%10==1) n[0]++;
    else return 3;
  }
  return n[1];
}

/*!
  Zero lengths go below the log range, into the underflow.
*/
void Spindle_Analysis::FillOrbital(const int & how,const double & bperp,
                                   const double & pstar,const double & sigma,
                                   const double & lbar,const double & xa,
                                   const double & xb) {
  if (!m_active) return;
  const std::string s = m_stage==Stage::formation ? "formation" : "decay";
  auto lg = [](const double & x) { return x>0. ? std::log10(x) : -100.; };
  Fill("orbital_"+s,how);
  if (how==2) return;
  Fill("log_bperp_"+s,lg(bperp));
  Fill("log_lbar_"+s,lg(lbar));
  Fill("pstar_"+s,pstar);
  Fill("sigma_"+s,sigma);
  Fill("log_position_"+s,lg(xa));
  Fill("log_position_"+s,lg(xb));
}
