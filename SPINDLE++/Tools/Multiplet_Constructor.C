#include "SPINDLE++/Tools/Multiplet_Constructor.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Phys/KF_Table.H"

using namespace SPINDLE;
using namespace ATOOLS;
using namespace std;

namespace SPINDLE {
  ostream & operator<<(ostream & s,const HadInfo & info)
  {
    s<<" "<<info.flav<<" ["<<info.multiname<<"]:"
     <<info.iso<<" ex_{r,l} = "<<info.exr<<","<<info.exl<<" [";
    if (info.fl3!=0) s<<info.fl3<<",";
    s<<info.fl2<<","<<info.fl1<<"], spin = "<<(info.spin2-1.)/2.;
    return s;
  }
}

// To test the wave function and multiplet construction, together
// with the transitions, set test=true.
// Default is test=false.

Multiplet_Constructor::Multiplet_Constructor(bool test) :
  m_test(test),
  m_singletweight(hadpars->Get("Singlet_Weight")),
  m_etam(hadpars->Get("eta_modifier")),
  m_etapm(hadpars->Get("eta_prime_modifier")),
  m_cse(hadpars->Get("CharmStrange_Enhancement")),
  m_bse(hadpars->Get("BeautyStrange_Enhancement")),
  m_bce(hadpars->Get("BeautyCharm_Enhancement")),
  m_hcbe(hadpars->Get("CharmBaryon_Enhancement")),
  m_hbbe(hadpars->Get("BeautyBaryon_Enhancement")),
  m_sbm(hadpars->Get("Singlet_Baryon_modifier"))
{
  CreateMultiplets();
}

Multiplet_Constructor::~Multiplet_Constructor() {
  while (!m_wavefunctions.empty()) {
    delete m_wavefunctions.begin()->second;
    m_wavefunctions.erase(m_wavefunctions.begin());
  }
  m_wavefunctions.clear();
}

/*!
  Every hadron of a multiplet with a weight: its wave function and its
  multiplet.  Doubly heavy baryons are skipped -- fl3 is 0 for a meson, so a
  single heavy quark passes -- and hadrons without a wave function reported.
*/
void Multiplet_Constructor::CreateMultiplets() {
  for (KFCode_ParticleInfo_Map::const_iterator kfit(s_kftable.begin());
       kfit!=s_kftable.end();++kfit) {
    if (!ExtractInfo(kfit->first) || m_info.multiwt<1.e-6) continue;
    if (m_info.fl3>3 && (m_info.fl2>3 || m_info.fl1>3)) continue;
    if (!ConstructWaveFunction()) { m_nowavefn.push_back(m_info.flav); continue; }
    AddToMultiplets();
  }
  ReportMissing();
}

//! the hadron, its conjugate, and for a baryon the antibaryon's own multiplet
void Multiplet_Constructor::AddToMultiplets() {
  m_multiplets[m_info.multiname].insert(m_info.flav);
  if (m_info.barrable && !m_info.flav.IsBaryon())
    m_multiplets[m_info.multiname].insert(m_info.flav.Bar());
  if (!m_info.flav.IsBaryon()) return;
  if (!ConstructAntiBaryonWaveFunction(m_info.flav)) {
    msg_Error()<<METHOD<<": could not derive the antiparticle wave function for "
               <<m_info.flav<<".\n";
    THROW(fatal_error,"Could not derive anti-particle wave function.");
  }
  m_multiplets[string("Anti-")+m_info.multiname].insert(m_info.flav.Bar());
}

void Multiplet_Constructor::ReportMissing() const {
  if (m_nowavefn.empty()) return;
  msg_Error()<<"SPINDLE Multiplet_Constructor: "<<m_nowavefn.size()
             <<" hadrons in anchored multiplets have no wave function and were"
             <<" not built:\n     ";
  for (const Flavour & f : m_nowavefn) msg_Error()<<f<<" ";
  msg_Error()<<"\n";
}

bool Multiplet_Constructor::ExtractInfo(const kf_code & kfc) {
  Flavour hadron   = Flavour(kfc);
  if (!hadron.IsHadron() || !hadron.IsOn()) return false;
  m_info.flav  = hadron;
  int kf     = int(kfc);
  m_info.iso   = int(kf/9000000);
  kf        -= m_info.iso*9000000;
  m_info.exr   = int(kf/100000);
  kf        -= m_info.exr*100000;
  m_info.exl   = int(kf/10000);
  kf        -= m_info.exl*10000;
  if (Multiplet_Table::IsSecondScalar(long(kfc))) m_info.exl = 0;
  m_info.fl3   = int(kf/1000);
  kf        -= m_info.fl3*1000;
  m_info.fl2   = int(kf/100);
  kf        -= m_info.fl2*100;
  m_info.fl1   = int(kf/10);
  kf        -= m_info.fl1*10;
  m_info.spin2 = int(kf);
  if (m_info.spin2<=0) return false;
  m_info.barrable  = m_info.flav.IsBaryon() || (m_info.fl2!=m_info.fl1);
  m_info.multiname = Multiplet_Table::MultipletNameOf(long(hadron.Kfcode()));
  FillMultipletWeights();
  return (m_info.multiname!=string(""));
}

/*!
  The weight comes from the anchor map, read from
  hadpars->MultipletWeight(Multiplet_Table::MultipletNameOf(kf)).
  A multiplet not claimed by any anchor gets 0 here and is not built.
*/
void Multiplet_Constructor::FillMultipletWeights() {
  m_info.multiwt = hadpars->MultipletWeight(m_info.multiname);
  m_info.extrawt = 1.;
}

bool Multiplet_Constructor::ConstructWaveFunction()
{
  bool constructed = (m_info.fl3==0?
		      ConstructMesonWaveFunction():
		      ConstructBaryonWaveFunction());
  if (m_test && constructed) return true;

  switch (int(m_info.flav.Kfcode())) {
  case 221:
    m_info.extrawt *= m_etam;
    break;
  case 331:
    m_info.extrawt *= m_etapm;
    break;
  default: break;
  }
  if (constructed && m_wavefunctions.find(m_info.flav)!=m_wavefunctions.end()) {
    m_wavefunctions[m_info.flav]->SetMultipletWeight(m_info.multiwt);
    m_wavefunctions[m_info.flav]->SetSpin(m_info.spin2);
    m_wavefunctions[m_info.flav]->SetExtraWeight(m_info.extrawt);
    if (m_info.fl3==0 && m_info.barrable) {
      m_wavefunctions[m_info.flav.Bar()]->SetMultipletWeight(m_info.multiwt);
      m_wavefunctions[m_info.flav.Bar()]->SetSpin(m_info.spin2);
      m_wavefunctions[m_info.flav.Bar()]->SetExtraWeight(m_info.extrawt);
    }
    return true;
  }
  return false;
}

bool Multiplet_Constructor::ConstructMesonWaveFunction() {
  HeavyEnhancement();
  const int f1 = m_info.fl1, f2 = m_info.fl2;
  if (f1!=f2 || f1==4 || f1==5) {
    m_wavefunctions[m_info.flav] = TrivialMesonWaveFunction();
    if (m_info.barrable)
      m_wavefunctions[m_info.flav.Bar()] = m_wavefunctions[m_info.flav]->GetAnti();
  }
  else if (f1==1)
    m_wavefunctions[m_info.flav] = Pi0WaveFunction();
  else if (m_info.iso!=0 && m_info.spin2==1)
    ScalarIsoscalar();
  else if ((f1==2 && m_info.spin2==1) || (f1==3 && m_info.spin2!=1)) {
    const double theta = MixingAngle(), c = cos(theta), sn = sin(theta);
    m_info.extrawt = c*c+sn*sn*m_singletweight;
    m_wavefunctions[m_info.flav] = OctetMesonWaveFunction();
  }
  else if ((f1==3 && m_info.spin2==1) || (f1==2 && m_info.spin2!=1)) {
    const double theta = MixingAngle(), c = cos(theta), sn = sin(theta);
    m_info.extrawt = c*c*m_singletweight+sn*sn;
    m_wavefunctions[m_info.flav] = SingletMesonWaveFunction();
  }
  return m_wavefunctions.find(m_info.flav)!=m_wavefunctions.end();
}

/*!
  The light scalar nonet's isoscalars in the slots the vectors use: f_0(980)
  the octet-like state, f_0(500) the singlet-like one, at Mixing_0++; at
  ideal mixing f_0(980) is s sbar and f_0(500) (u ubar + d dbar)/sqrt 2.
*/
void Multiplet_Constructor::ScalarIsoscalar() {
  const double theta = MixingAngle(), c = cos(theta), sn = sin(theta);
  if (Multiplet_Table::IsSecondScalar(long(m_info.flav.Kfcode()))) {
    m_info.extrawt = c*c+sn*sn*m_singletweight;
    m_wavefunctions[m_info.flav] = OctetMesonWaveFunction();
    return;
  }
  m_info.extrawt = c*c*m_singletweight+sn*sn;
  m_wavefunctions[m_info.flav] = SingletMesonWaveFunction();
}

//! the c-s, b-s and b-c enhancements of mesons with both flavours
void Multiplet_Constructor::HeavyEnhancement() {
  auto has=[&](int q){ return m_info.fl1==q || m_info.fl2==q; };
  if (has(3) && has(4)) m_info.extrawt *= m_cse;
  if (has(3) && has(5)) m_info.extrawt *= m_bse;
  if (has(4) && has(5)) m_info.extrawt *= m_bce;
}

Wave_Function * Multiplet_Constructor::TrivialMesonWaveFunction() {
  bool even = m_info.fl2/2==m_info.fl2/2.;
  Flavour fl1   = Flavour((kf_code)(m_info.fl1));
  Flavour fl2   = Flavour((kf_code)(m_info.fl2));
  Flavour_Pair  * pair         = new Flavour_Pair;
  pair->first   = even?fl2:fl1;
  pair->second  = even?fl1.Bar():fl2.Bar();
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  wavefunction->AddToWaves(pair,1.);
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::Pi0WaveFunction() {
  // Wave function for neutral state with isospin = strangeness = 0
  // Essentially pi^0, rho^0 ... .  Fixed by isospin.
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair  * pair = new Flavour_Pair;
  pair->first  = Flavour(kf_d);
  pair->second = Flavour(kf_d).Bar();
  wavefunction->AddToWaves(pair,-1./sqrt(2.));
  pair = new Flavour_Pair;
  pair->first  = Flavour(kf_u);
  pair->second = Flavour(kf_u).Bar();
  wavefunction->AddToWaves(pair,+1./sqrt(2.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::OctetMesonWaveFunction() {
  // Trivially, for mixing angle = 0, this is the octet state, i.e.
  // 1/sqrt(6) [d dbar + u ubar - 2 s sbar]
  // Unfortunately for all but the pseudoscalars this is the heavier state
  double theta  = MixingAngle(), sinth=sin(theta), costh=cos(theta);
  double weight = costh/sqrt(6.)-sinth/sqrt(3.);
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair  * pair;
  if (dabs(weight)>1.e-3) {
    pair = new Flavour_Pair;
    pair->first  = Flavour(kf_d);
    pair->second = Flavour(kf_d).Bar();
    wavefunction->AddToWaves(pair,weight);
    pair = new Flavour_Pair;
    pair->first  = Flavour(kf_u);
    pair->second = Flavour(kf_u).Bar();
    wavefunction->AddToWaves(pair,weight);
  }
  weight         = -2.*costh/sqrt(6.)-sinth/sqrt(3.);
  if (dabs(weight)>1.e-3) {
    pair = new Flavour_Pair;
    pair->first  = Flavour(kf_s);
    pair->second = Flavour(kf_s).Bar();
    wavefunction->AddToWaves(pair,weight);
  }
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::SingletMesonWaveFunction() {
  // Trivially, for mixing angle = 0, this is the singlet state, i.e.
  // 1/sqrt(3) [d dbar + u ubar + s sbar], up to a phase.
  double theta  = MixingAngle(), sinth = sin(theta), costh = cos(theta);
  double weight = sinth/sqrt(6.)+costh/sqrt(3.);
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair  * pair;
  if (dabs(weight)>1.e-3) {
    pair = new Flavour_Pair;
    pair->first  = Flavour(kf_d);
    pair->second = Flavour(kf_d).Bar();
    wavefunction->AddToWaves(pair,weight);
    pair = new Flavour_Pair;
    pair->first  = Flavour(kf_u);
    pair->second = Flavour(kf_u).Bar();
    wavefunction->AddToWaves(pair,weight);
  }
  weight  = -2.*sinth/sqrt(6.)+costh/sqrt(3.);
  if (dabs(weight)>1.e-3) {
    pair = new Flavour_Pair;
    pair->first  = Flavour(kf_s);
    pair->second = Flavour(kf_s).Bar();
    wavefunction->AddToWaves(pair,weight);
  }
  return wavefunction;
}

double Multiplet_Constructor::MixingAngle()
{
  //! the light scalars and the 0++ of n_L = 1, f_0(1370) and f_0(1710)
  if (m_info.spin2==1 &&
      (m_info.iso!=0 || m_info.multiname.find("_L1_S1_J0")!=std::string::npos))
    return hadpars->Get("Mixing_Angle_0++");
  switch (m_info.spin2) {
  case 5 : return hadpars->Get("Mixing_Angle_2+");
  case 3 : return hadpars->Get("Mixing_Angle_1-");
  case 1 : return hadpars->Get("Mixing_Angle_0+");
  default: break;
  }
  return 0.;
}

bool Multiplet_Constructor::ConstructBaryonWaveFunction() {
  BaryonEnhancement();
  if (m_info.spin2==2 || (m_info.spin2==4 && m_info.exr==1)) {
    OctetLike();
    return true;
  }
  if (m_info.spin2==4) {
    DecupletLike();
    return true;
  }
  msg_Error()<<METHOD<<": no wave function for "<<m_info.flav<<" ["
             <<m_info.fl3<<m_info.fl2<<m_info.fl1<<"].\n";
  return false;
}

/*!
  The heavy-baryon and heavy-strange, heavy-heavy enhancements, the one
  place they enter: Double_Transitions builds its pairs from these weights.
  The wave functions multiply in Singlet_Baryon_modifier for the baryons
  of a spin-0 light diquark, Lambda, Lambda_1 and Lambda_Q.
*/
void Multiplet_Constructor::BaryonEnhancement() {
  const int f1 = m_info.fl1, f2 = m_info.fl2, f3 = m_info.fl3;
  if (f1==4 || f2==4 || f3==4) m_info.extrawt *= m_hcbe;
  if (f1==5 || f2==5 || f3==5) m_info.extrawt *= m_hbbe;
  auto has=[&](int q){ return f3==q || f2==q; };
  if (has(3) && has(4)) m_info.extrawt *= m_cse;
  if (has(3) && has(5)) m_info.extrawt *= m_bse;
  if (has(4) && has(5)) m_info.extrawt *= m_bce;
}

/*!
  Octet-like: the light octet by its ordering of the quark digits, the
  singly heavy ones as Sigma- or Lambda-like; a heavy singlet Lambda has its
  positions 1 and 3 exchanged first.
*/
void Multiplet_Constructor::OctetLike() {
  int & f1 = m_info.fl1, & f2 = m_info.fl2, & f3 = m_info.fl3;
  Wave_Function * & wf(m_wavefunctions[m_info.flav]);
  if (f3<4) {
    if (f3>f2 && f3>f1) {
      if (f2==f1)               wf = NeutronWaveFunction();
      else if (f2>f1)           wf = SigmaWaveFunction();
      else if (f1<4)            wf = LambdaWaveFunction();
      else { std::swap(f1,f3);  wf = LambdaHWaveFunction(); }
    }
    else if (f3==f2 && f2>f1)   wf = ProtonWaveFunction();
    else if (f3==2 && f2==1 && f1==3) wf = Lambda1WaveFunction();
  }
  else if (f2<4 && f1<4)        wf = (f2>=f1) ? SigmaHWaveFunction()
                                              : LambdaHWaveFunction();
  if (wf==NULL) m_wavefunctions.erase(m_info.flav);
}

//! decuplet-like; the heavy ones are practically unknown
void Multiplet_Constructor::DecupletLike() {
  const int f1 = m_info.fl1, f2 = m_info.fl2, f3 = m_info.fl3;
  if (f3<4) {
    if (f3==f2 && f2==f1) m_wavefunctions[m_info.flav] = DeltaPPWaveFunction();
    if (f3==f2 && f2>f1)  m_wavefunctions[m_info.flav] = DeltaPWaveFunction();
    if (f3>f2 && f2==f1)  m_wavefunctions[m_info.flav] = Delta0WaveFunction();
    if (f3>f2 && f2>f1)   m_wavefunctions[m_info.flav] = DecupletSigmaWaveFunction();
  }
  else if (f2<4 && f1<4)
    m_wavefunctions[m_info.flav] = HeavyDecupletWaveFunction();
}

bool Multiplet_Constructor::
ConstructAntiBaryonWaveFunction(Flavour & flav) {
  m_wavefunctions[flav.Bar()] = m_wavefunctions[flav]->GetAnti();
  return (m_wavefunctions[flav.Bar()]!=NULL);
}

Wave_Function * Multiplet_Constructor::NeutronWaveFunction() {
  // kfcode = 2112
  // 1/sqrt{3}[u+ (dd)_1] + 1/sqrt{6}[d+(ud)_1] + 1/\sqrt{2}[d+(ud)_0]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl1*1000+m_info.fl2*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(6.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(2.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::ProtonWaveFunction() {
  // kfcode = 2212
  // 1/sqrt{3}[d+ (uu)_1] + 1/sqrt{6}[u+(ud)_1] + 1/\sqrt{2}[u+(ud)_0]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl2*1000+m_info.fl3*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(6.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(2.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::SigmaWaveFunction() {
  // kfcode = 3212
  // 1/sqrt{3}[s+ (ud)_1] + 1/sqrt{12}[d+(su)_1] + 1/\sqrt{4}[d+(su)_0]
  //                      + 1/sqrt{12}[u+(sd)_1] + 1/\sqrt{4}[u+(sd)_0]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl2*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl2*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(12.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl2*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(4.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(12.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(4.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::LambdaWaveFunction() {
  // kfcode = 3122
  // 1/sqrt{3}[s+ (ud)_0] + 1/sqrt{12}[d+(su)_0] + 1/\sqrt{4}[d+(su)_1]
  //                      + 1/sqrt{12}[u+(sd)_0] + 1/\sqrt{4}[u+(sd)_1]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl1*1000+m_info.fl2*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl2*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(12.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl2*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(4.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+1));
  wavefunction->AddToWaves(pair,+1./sqrt(12.));
  pair         = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(4.));
  m_info.extrawt *= m_sbm;
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::Lambda1WaveFunction() {
  // kfcode = 2132
  // 1/sqrt{3}[s+ (ud)_0] + 1/sqrt{3}[d+(su)_0] + 1/sqrt{3}[u+(sd)_0]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour(kf_d);
  pair->second = Flavour(kf_su_0);
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair = new Flavour_Pair;
  pair->first  = Flavour(kf_u);
  pair->second = Flavour(kf_sd_0);
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair = new Flavour_Pair;
  pair->first  = Flavour(kf_s);
  pair->second = Flavour(kf_ud_0);
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  m_info.extrawt *= m_sbm;
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::SigmaHWaveFunction() {
  // kfcode = 4212 or 4312 or 4322
  // [c+ (ud)_1] or [c + (su)_1] or [c + (sd)_1] (wild guess ...)
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl2*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,1.);
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::LambdaHWaveFunction() {
  // kfcode = 4122 or 4132 or 4232
  // [c+ (ud)_0] or [c + (su)_0] or [c + (sd)_0]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl1*1000+m_info.fl2*100+1));
  wavefunction->AddToWaves(pair,1.);
  m_info.extrawt *= m_sbm;
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::DeltaPPWaveFunction() {
  // kfcode = 1114, 2224, or 3334
  // [q (qq)_1]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl3*1100+3));
  wavefunction->AddToWaves(pair,1.);
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::DeltaPWaveFunction() {
  // kfcode = 2214, 3314, or 3324
  // [q (qq)_1]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl2*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,sqrt(2./3.));
  pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1100+3));
  wavefunction->AddToWaves(pair,1./sqrt(3.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::Delta0WaveFunction() {
  // kfcode = 2114, 3114, or 3224
  // [q (qq)_1]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl2*1100+3));
  wavefunction->AddToWaves(pair,1./sqrt(3.));
  pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl2*100+3));
  wavefunction->AddToWaves(pair,sqrt(2./3.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::DecupletSigmaWaveFunction() {
  // kfcode = 3214
  // 1/sqrt{3}[s+ (ud)_1] + 1/sqrt{3}[d+(su)_1] + 1/sqrt{3}[u+(sd)_1]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl2*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl2));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl1));
  pair->second = Flavour((kf_code)(m_info.fl3*1000+m_info.fl2*100+3));
  wavefunction->AddToWaves(pair,+1./sqrt(3.));
  return wavefunction;
}

Wave_Function * Multiplet_Constructor::HeavyDecupletWaveFunction() {
  // kfcode = 4114, 4214, 4224, 4314, 4324, 4334, or similar for beauties
  // [c+ (ud)_1] or [c + (su)_1] or [c + (sd)_1]
  Wave_Function * wavefunction = new Wave_Function(m_info.flav);
  Flavour_Pair * pair = new Flavour_Pair;
  pair->first  = Flavour((kf_code)(m_info.fl3));
  pair->second = Flavour((kf_code)(m_info.fl2*1000+m_info.fl1*100+3));
  wavefunction->AddToWaves(pair,1.);
  return wavefunction;
}

