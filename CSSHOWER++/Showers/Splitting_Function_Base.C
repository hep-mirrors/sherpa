#include "CSSHOWER++/Showers/Splitting_Function_Base.H"

#include "CSSHOWER++/Calculators/CF_QCD.H"
#include "CSSHOWER++/Tools/Parton.H"
#include "MODEL/Main/Color_Function.H"
#include "MODEL/Main/Single_Vertex.H"
#include "ATOOLS/Phys/Cluster_Amplitude.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Shell_Tools.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "CSSHOWER++/Showers/Shower.H"
#include "CSSHOWER++/Showers/Shower_Enhancement.H"

#include <algorithm>

using namespace CSSHOWER;
using namespace MODEL;
using namespace ATOOLS;

double Splitting_Function_Base::FixedPDFScale2()
{
  for (const char *legacy : {"VV1S0_FI_PDF_SCALE2", "VV1S0_IF_PDF_SCALE2",
                             "VV1S0_II_PDF_SCALE2"})
    if (Settings::GetMainSettings()["SHOWER"][legacy].IsSetExplicitly())
      THROW(fatal_error, std::string("Replace SHOWER: ")+legacy+
            " with the shared SHOWER: FIXED_PDF_SCALE2 setting");
  const double scale = Settings::GetMainSettings()["SHOWER"]
    ["FIXED_PDF_SCALE2"].Get<double>();
  if (IsBad(scale) || (scale != -1. && scale <= 0.))
    THROW(fatal_error, "SHOWER: FIXED_PDF_SCALE2 must be -1 or finite and positive");
  return scale;
}

Splitting_Function_Base::Splitting_Function_Base():
  p_lf(NULL), p_cf(NULL), m_type(cstp::none), m_efac(1.0), m_mth(0.0),
  m_on(1), m_qcd(-1)
{
}

void Splitting_Function_Base::SetEFac(Shower *const shower)
{
  std::string id="S{"+ToString(p_lf->FlA())+"}{"
    +ToString(p_lf->FlB())+"}{"+ToString(p_lf->FlC())+"}";
  m_globalefac = PureQCD() ? shower->QCDEFac() : 1.;
  if (p_lf->FlA().Kfcode() == kf_photon ||
      p_lf->FlB().Kfcode() == kf_photon ||
      p_lf->FlC().Kfcode() == kf_photon)
    m_globalefac *= shower->QEDEFac();
  m_efac = m_globalefac * shower->EFac(id);
  m_efunction=shower->EFacFunction(id);
  if (m_efunction && (IsBad(m_efac) || m_efac < 1.))
    THROW(fatal_error, "SHOWER: ENHANCE_FUNCTION requires a finite proposal bound >= 1 for "+id);
  if (m_efac!=1.0) msg_Info()<<"Enhance "<<id<<" with "<<m_efac<<"\n";
  if (m_efac==0.0) m_on=0;
}

void Splitting_Function_Base::SetSign(Parton *const spec)
{
  if (m_qcd) m_sign = 1;
  else {
    int thetas;
    switch(p_cf->Type()) {
      case cstp::FF:
      case cstp::II:
        thetas = 1;
        break;
      case cstp::IF:
      case cstp::FI:
        thetas = -1;
        break;
      default: 
        thetas = 0;
    }
    double chargeCorrelator = thetas * (p_cf->EMCharge()) * (spec->GetFlavour().Charge());
    if (-chargeCorrelator < 0) {
      m_sign = -1.;
    }
    else m_sign = 1;
  }
}

SF_Lorentz*
Splitting_Function_Base::InitLorentzCalc(const MODEL::Single_Vertex& vertex,
                                         const SF_Key& sf_key)
{
  std::vector<int> spins;
  for (const auto& fl : vertex.in)
    spins.push_back(fl.IntSpin());
  std::sort(spins.begin(), spins.end());
  const auto hasDaughter = [&](kf_code kf) {
    return vertex.in[1].Kfcode() == kf || vertex.in[2].Kfcode() == kf;
  };
  SF_Lorentz* lf(nullptr);
  if ((spins[0] == 0 || vertex.in[0].IsDiQuark()) &&
      (spins[1] == 0 || vertex.in[1].IsDiQuark()) && spins[2] == 2) {
    lf = SFL_Getter::GetObject("SSV", sf_key);
  } else if (spins[0] == 2 && spins[1] == 2 && spins[2] == 2 &&
             (hasDaughter(kf_chi_c1_1P))) {
    lf = SFL_Getter::GetObject("VV3P1_Quarkonia", sf_key);
  } else if (spins[0] == 2 && !vertex.in[0].IsDiQuark() && spins[1] == 2 &&
             !vertex.in[1].IsDiQuark() && spins[2] == 2 &&
             !vertex.in[2].IsDiQuark()) {
    lf = SFL_Getter::GetObject("VVV", sf_key);
  } else if (spins[0] == 2 && spins[1] == 2 && spins[2] == 4) {
    if (hasDaughter(kf_chi_c2_1P))
      lf = SFL_Getter::GetObject("VV3P2_Quarkonia", sf_key);
  } else if (spins[0] == 0 && spins[1] == 2 && spins[2] == 2) {
    if (hasDaughter(kf_eta_c_1S) || hasDaughter(kf_1S0_c)) {
      lf = SFL_Getter::GetObject("VV1S0_Quarkonia", sf_key);
    } else if (hasDaughter(kf_chi_c0_1P))
      lf = SFL_Getter::GetObject("VV3P0_Quarkonia", sf_key);
    else
      lf = SFL_Getter::GetObject("HVV", sf_key);
  } else if (spins[0] == 1 && spins[1] == 1 && spins[2] == 2) {
    if (hasDaughter(kf_J_psi_1S) || hasDaughter(kf_3S1_c)) {
      lf = SFL_Getter::GetObject("FF3S1_Quarkonia", sf_key);
    } else if (hasDaughter(kf_chi_c1_1P) || hasDaughter(kf_h_c1)) {
      lf = SFL_Getter::GetObject("FF2Sp1P1_Quarkonia", sf_key);
    } else
      lf = SFL_Getter::GetObject("FFV1", sf_key);
  } else if (spins[0] == 0 && spins[1] == 1 && spins[2] == 1) {
    if (hasDaughter(kf_eta_c_1S) || hasDaughter(kf_1S0_c)) {
      lf = SFL_Getter::GetObject("FF1S0_Quarkonia", sf_key);
    } else if (hasDaughter(kf_chi_c0_1P)) {
      lf = SFL_Getter::GetObject("FF3P0_Quarkonia", sf_key);
    }
  } else if (spins[0] == 1 && spins[1] == 1 && spins[2] == 4) {
    if (hasDaughter(kf_chi_c2_1P)) {
      lf = SFL_Getter::GetObject("FF3P2_Quarkonia", sf_key);
    }
  }
  return lf;
}

Splitting_Function_Base::Splitting_Function_Base(const SF_Key &key,
                                                 CouplingPower power):
  p_lf(NULL), p_cf(NULL), m_type(key.m_type), m_couplingpower(power),
  m_efac(1.0), m_mth(0.0),
  m_on(1), m_qcd(-1)
{
  SF_Key ckey(key);
  ckey.p_cf = p_cf = SFC_Getter::GetObject(ckey.ID(0),ckey);
  if (p_cf==NULL) {
    ckey.p_cf = p_cf = SFC_Getter::GetObject(ckey.ID(1),ckey);
    if (p_cf==NULL) {
      if (ckey.p_v->in[0].IsDiQuark() && ckey.p_v->in[1].IsDiQuark() &&
          ckey.p_v->in[2].IsGluon()) {
        ckey.p_cf = p_cf = new CF_QCD(ckey);
      } else {
        m_on = -1;
        return;
      }
    }
  }
  p_lf = InitLorentzCalc(*ckey.p_v, ckey);
  if (p_lf==NULL) {
    m_on=-1;
    return;
  }
  p_cf->SetLF(p_lf);
  p_lf->SetSF(this);
  m_qcd = ( (p_lf->FlA().Strong()!=0 || p_lf->FlA().IsDiQuark()) &&
	    (p_lf->FlB().Strong()!=0 || p_lf->FlB().IsDiQuark()) &&
	    (p_lf->FlC().Strong()!=0 || p_lf->FlC().IsDiQuark()) );
  m_on=PureQCD()&&(ckey.m_qcdmode&1);// so far only qcd evolution

  if (!m_on && (ckey.m_ewmode>0)) {
      if (p_lf->FlB().IsPhoton() ||
       p_lf->FlC().IsPhoton()) m_on=true;
      if (!m_on && ckey.m_ewmode==1 && // check in "all" mode = 1
       (p_lf->FlA().IsPhoton())) m_on=true;
  }


  auto pss = Settings::GetMainSettings()["SHOWER"];
  m_overint_cut = pss["OVERINTEGRATED_CUTOFF"].Get<double>();
  // if electron structure function, read xmax
  double pdfexmax;
  double cssexmax;
  if (((key.m_type==cstp::IF || key.m_type==cstp::II) &&
          p_lf->FlA().IsLepton() && ckey.m_ewmode>0) || 
          key.m_type==cstp::FI && ckey.m_ewmode>0) {
        Settings& s = Settings::GetMainSettings();
        pdfexmax = 1.-s["PDFE_EPS"].Get<double>();
        cssexmax = 1.-s["PDFE_DELTA"].Get<double>();
  }
  else {
    pdfexmax = 1;
    cssexmax = 1;
  }
  p_lf->SetPDFEXmax(pdfexmax,cssexmax);

  if (key.p_v->in[1].Mass()>10.0 &&
      key.p_v->in[2].Mass()>10.0) m_on=0;
  if (key.p_v->in[1]==key.p_v->in[2] &&
      (key.m_type==cstp::FF || key.m_type==cstp::FI)) m_symf=2.0;
  m_polfac=key.p_v->in[0].IntSpin()+1;
  if (key.p_v->in[0].IntSpin()==2 && IsZero(key.p_v->in[0].Mass())) m_polfac=2.0;
  msg_Debugging()<<"Init("<<m_on<<") "<<p_lf->FlA()<<"->"
		 <<p_lf->FlB()<<","<<p_lf->FlC()
		 <<" => ("<<Demangle(typeid(*p_lf).name()).substr(10)
		 <<","<<Demangle(typeid(*p_cf).name()).substr(10)
		 <<"), sf="<<m_symf<<", polfac="<<m_polfac
		 <<", col="<<p_lf->Col();
}

Splitting_Function_Base::~Splitting_Function_Base()
{
  if (p_lf) delete p_lf;
  if (p_cf) delete p_cf;
}

double Splitting_Function_Base::MEPSWeight
(const double &z,const double &y,const double &eta,
 const double &scale,const double &Q2) const
{
  double ma2(p_lf->MS()->Mass2(p_lf->FlA())), mb2(p_lf->MS()->Mass2(p_lf->FlB()));
  double mk2(p_lf->MS()->Mass2(p_lf->FlSpec())), mc2(p_lf->MS()->Mass2(p_lf->FlC()));
  switch (m_type) {
  case cstp::FF:
    return (8.0*M_PI)/(Q2*y)/p_lf->JFF(y,mb2/Q2,mc2/Q2,mk2/Q2,ma2/Q2);
  case cstp::FI:
    return (8.0*M_PI)/((Q2+mb2+mc2)*y)/p_lf->JFI(y,eta,scale);
  case cstp::IF:
    return (8.0*M_PI)/((Q2+mk2)*y)/p_lf->JIF(z,y,eta,scale);
  case cstp::II:
    return (8.0*M_PI)/(Q2*y)/p_lf->JII(z,y,eta,scale,Q2);
  case cstp::none: break;
  }
  return 0.0;
}

double Splitting_Function_Base::operator()
  (const double z,const double y,const double eta,
   const double _scale,const double Q2)
{
  double scale(_scale);
  if (scale>0.0) scale=p_lf->Scale(z,y,scale,Q2);
  m_lastscale = scale;
  double sf((*p_lf)(z,y,eta,scale,Q2)/m_symf/m_polfac);
  if (IsBad(sf)) {
    PRINT_INFO("Invalid weight in CSS "+
               Demangle(std::string(typeid(*p_lf).name()).substr(12))+"|"+
               Demangle(std::string(typeid(*p_cf).name()).substr(11)));
    return 0.0;
  }
  return Max(0.0,sf);
}

double Splitting_Function_Base::OverIntegrated
(const double zmin,const double zmax,const double scale,const double xbj,
 const double Q2)
{
  if (m_mth && (m_type==cstp::FF || m_type==cstp::FI)) {
    if (p_lf->FlA().Mass(true)<m_mth &&
	sqr(p_lf->FlA().Mass(true))>scale) return 0.0;
    if (p_lf->FlB().Mass(true)<m_mth &&
	p_lf->FlC().Mass(true)<m_mth &&
	sqr(p_lf->FlB().Mass(true)+
	    p_lf->FlC().Mass(true))>scale) return 0.0;
  }
  double lastint = p_lf->OverIntegrated(zmin,zmax,scale,xbj,Q2)/m_symf/m_polfac;
  if (!(IsBad(lastint)||lastint<0.0)) {
    if (m_efac!=1.0) lastint*=m_efac;
    m_lastint+=lastint;
  }
  else {
    msg_Error()<<METHOD<<"(): Integral is "<<lastint<<" in ("<<m_type<<") "
	       <<p_lf->FlA()<<"->"<<p_lf->FlB()<<p_lf->FlC()<<std::endl;
    return 0.0;
  }
  return lastint;
}

double Splitting_Function_Base::EFac() const
{
  return m_efac;
}

double Splitting_Function_Base::EFac(double z, double y, double x, double t, double Q2)
{
  if (!m_efunction) return m_efac;
  const double local = m_globalefac * m_efunction->Evaluate(z, y, x, t, Q2);
  if (IsBad(local) || local <= 0. || local > m_efac)
    THROW(fatal_error, "SHOWER: ENHANCE_FUNCTION must satisfy 0 < local factor <= proposal bound; got "+ToString(local)+" with bound "+ToString(m_efac));
  return local;
}

double Splitting_Function_Base::Overestimated(const double z,const double y) {
  return p_lf->OverEstimated(z,y)/m_symf/m_polfac;
}

double Splitting_Function_Base::Z()
{
  return p_lf->Z();
}
        
double Splitting_Function_Base::RejectionWeight
(const double z,const double y,const double eta,
 const double _scale,const double Q2) 
{
  double scale(_scale);
  if (scale>0.0) scale=p_lf->Scale(z,y,scale,Q2);
  m_lastacceptwgt = operator()(z,y,eta,scale,Q2)/Overestimated(z,y);
#ifdef CHECK_rejection_weight
  if (m_lastacceptwgt > 1.0) {
    msg_Error()<<METHOD<<"(): Weight is "<<m_lastacceptwgt<<" in ("<<m_type<<") "
	       <<p_lf->FlA()<<"->"<<p_lf->FlB()<<p_lf->FlC()
	       <<" at z = "<<z<<", y = "<<y<<", x = "
	       <<eta<<", Q = "<<sqrt(Q2)<<std::endl;
  }
#endif
  return m_lastacceptwgt;
}

void Splitting_Function_Base::SetMS(const ATOOLS::Mass_Selector *const ms)
{
  p_lf->SetMS(ms);
}

Parton *Splitting_Function_Base::SetSplitter(Parton *const split)
{
  return p_split=split;
}

Parton *Splitting_Function_Base::SetSpec(Parton *const spec)
{
  SetFlavourSpec(spec->GetFlavour());
  SetSign(spec);
  return p_spec=spec;
}

Parton *Splitting_Function_Base::SelectSpec()
{
  if (m_specs.empty()) return NULL;
  double disc=ran->Get()*m_specs.size();
  return SetSpec(m_specs[Min(m_specs.size()-1,(size_t)disc)]);
}

void Splitting_Function_Base::ClearSpecs()
{
  m_specs.clear();
}

int Splitting_Function_Base::NumSpecs()
{
  if (p_split) {
    int n = p_split->NumSpecs();
    return n ? n : 1;
  }
  else {
    return 1;
  }
}

double Splitting_Function_Base::GetXPDF
(const double &scale,const double &x,const ATOOLS::Flavour &a,
 const int beam,const int mode)
{
  if (p_pdf[beam]==NULL) return 1.0;
  if (!p_pdf[beam]->Contains(a)) {
    if (a.Strong() || a.Mass()<10.0) return 0.0;
    return 1.0;
  }
  if (mode==1) return m_lpdf==-1.0?0.0:p_pdf[beam]->GetXPDF(a);
  if (IsNan(scale) || IsNan(x)) return 0.0;
  double Q2(PDFScale2(scale));
  if (Q2<p_lf->MS()->Mass2(a) || x<p_pdf[beam]->XMin() ||
      x>p_pdf[beam]->XMax()*p_pdf[beam]->RescaleFactor() ||
      Q2<p_pdf[beam]->Q2Min() || Q2>p_pdf[beam]->Q2Max())
    return m_lpdf=-1.0;
  p_pdf[beam]->Calculate(x,Q2);
  return m_lpdf=p_pdf[beam]->GetXPDF(a);
}

bool Splitting_Function_Base::CheckPDF
(const double &x,const ATOOLS::Flavour &a,const int beam) const
{
  if (p_pdf == nullptr) {
    THROW(fatal_error, "PDF pointer is null for both beams");
  }
  if (p_pdf[beam]==NULL) return true;
  return x<=p_pdf[beam]->XMax()*p_pdf[beam]->RescaleFactor();
}

void Splitting_Function_Base::ResetLastInt()
{
  m_lastint=0.0;
}

double Splitting_Function_Base::Phi(double z) const
{
  return 2.*M_PI*ATOOLS::ran->Get();
}

const Flavour & Splitting_Function_Base::GetFlavourA() const
{
  return p_lf->FlA();
}

const Flavour & Splitting_Function_Base::GetFlavourB() const
{
  return p_lf->FlB();
}

const Flavour & Splitting_Function_Base::GetFlavourC() const
{
  return p_lf->FlC();
}

const Flavour & Splitting_Function_Base::GetFlavourSpec() const
{
  return p_lf->FlSpec();
}

int Splitting_Function_Base::GetCol() const
{
  return p_lf->Col();
}

bool Splitting_Function_Base::PureQCD() const
{ 
  if (m_qcd<0) THROW(fatal_error,"Invalid request");
  return m_qcd;
}

std::string SF_Key::ID(const int mode) const
{
  if ((m_mode==1)^(mode==1))
    return "{"+ToString(p_v->in[0].Bar())+"}{"
      +ToString(p_v->in[2])+"}{"+ToString(p_v->in[1])+"}";
  return "{"+ToString(p_v->in[0].Bar())+"}{"
    +ToString(p_v->in[1])+"}{"+ToString(p_v->in[2])+"}";
}

double One2One_Transition_Base::GetXPDF(const double& scale, const double& x,
                                        const ATOOLS::Flavour& a,
                                        const int beam, const int mode) const
{
  // Transitions have no Lorentz calculator to supply a mass selector.
  if (p_pdf[beam] == NULL) return 1.0;
  if (!p_pdf[beam]->Contains(a)) {
    if (a.Strong() || a.Mass() < 10.0) return 0.0;
    return 1.0;
  }
  if (mode == 1) return m_lpdf == -1.0 ? 0.0 : p_pdf[beam]->GetXPDF(a);
  const double Q2 = PDFScale2(scale);
  if (Q2 < p_pdf[beam]->Q2Min() || Q2 > p_pdf[beam]->Q2Max() ||
      x < p_pdf[beam]->XMin() ||
      x > p_pdf[beam]->XMax() * p_pdf[beam]->RescaleFactor())
    return m_lpdf = -1.0;
  p_pdf[beam]->Calculate(x, Q2);
  return m_lpdf = p_pdf[beam]->GetXPDF(a);
}

namespace CSSHOWER {

  std::ostream &operator<<(std::ostream &str,const SF_Key &k)
  {
    if (k.m_mode==0) 
      return str<<k.m_type<<" "<<k.p_v->in[0].Bar()<<"->"<<k.p_v->in[1]<<","<<k.p_v->in[2];
    return str<<k.m_type<<" "<<k.p_v->in[0].Bar()<<"->"<<k.p_v->in[2]<<","<<k.p_v->in[1];
  }

  std::ostream& operator<<(std::ostream& str, const Splitting_Function_Base &base) {
    str<<"  "<<base.GetFlavourA()<<" -> "<<base.GetFlavourB()<<" + "<<base.GetFlavourC()
       <<" : "<<base.m_lastint<<std::endl;
    return str;
  }

}

