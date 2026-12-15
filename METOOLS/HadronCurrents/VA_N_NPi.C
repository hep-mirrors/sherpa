#include "METOOLS/HadronCurrents/VA_N_NPi.H"
#include "METOOLS/HadronCurrents/FormFactors/FF_N_N.H"
#include "METOOLS/HadronCurrents/FormFactors/FF_N_NPi.H"
#include "METOOLS/HadronCurrents/FormFactors/FF_N_Nprime.H"
#include "METOOLS/HadronCurrents/FormFactors/FF_N_Delta.H"
#include "METOOLS/HadronCurrents/FormFactors/FF_Delta_Npi.H"
#include "METOOLS/HadronCurrents/FormFactors/Isospin.H"
#include "METOOLS/HadronCurrents/FormFactors/Line_Shapes.H"
#include "METOOLS/Main/XYZFuncs.H"
#include "MODEL/Main/Model_Base.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include <algorithm>
#include <cmath>

using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

namespace {
  // Vertex form factor names (the first two vector, the rest axial)
  const std::vector<std::string> s_ffN  = { "F1", "F2", "FA", "FP" };
  const std::vector<std::string> s_ffR  = { "F1prime", "F2prime", "FAprime", "FPprime" };
  const std::vector<std::string> s_ff32 = { "G1", "G2", "FA" };

  // Defaults of the current for each implemented resonance (neutral kf):
  // f_R cutoff Lambda [GeV], f_R type (spin 3/2; spin 1/2 uses
  // RESONANCE_LINESHAPE), width (spin 3/2): 0 constant, 1 running, and
  // h = Tools::hD (else from Gamma BR(N pi)). Elsewhere: the implemented
  // list, 2I and parity in Isospin.H, BR(N pi) in the lineshapes
  // (NStar_Decays), the FF models in FF_N_Nprime/FF_N_Delta::DefaultModel.
  struct Res_Defaults {
    kf_code kf;
    double  lambda;
    int     lstype, width;
    bool    hD;
  };
  const std::vector<Res_Defaults> s_resdef = {
    // N(1440), N(1535): Lambda 1.2 GeV (arXiv:1612.05511)
    { kf_N_1440,     1.2,   0, 1, false },
    { kf_N_1535,     1.2,   0, 1, false },
    // Delta(1232): main.tex, pole values, constant width, no f_R;
    // Lambda = 1.121 GeV for RESONANCE_LINESHAPE_2114 1 (main.tex, FDeltaLam)
    { kf_Delta_1232, 1.121, 0, 0, true  },
    // N(1520): Gaussian x dipole, lambda_R3 = 0.8 GeV, arXiv:1612.05511
    // Eq. (54); running width
    { kf_N_1520,     0.8,   3, 1, false }
  };
  const Res_Defaults & ResDefaults(const kf_code kf) {
    static const Res_Defaults none = { 0, 1.2, 0, 1, false };
    for (const Res_Defaults & d : s_resdef) if (d.kf==kf) return d;
    return none;
  }

  // BR(N pi) of a multiplet: sum of the N pi channels of the lineshape of
  // its neutral member, the channels from CG_piNR
  double BRNPi(const Isospin_Multiplet & M) {
    const Flavour R(M.kf[1]);
    Total_Width_Base * ls(LineShapes->Get(R));
    if (!ls) THROW(fatal_error,"No lineshape for "+ToString(R)+".");
    const int QR(R.Charge());
    double BR(0.);
    for (int QN(0);QN<2;++QN) {
      if (CG_piNR(M.twoI,QN,QR)==0.) continue;
      const int Qpi(QR-QN);
      const Flavour pi(Qpi==0 ? Flavour(kf_pi) :
                       (Qpi>0 ? Flavour(kf_pi_plus) : Flavour(kf_pi_plus).Bar()));
      BR += ls->BR({ Flavour(QN==1 ? kf_p_plus : kf_n), pi });
    }
    return BR;
  }
}

VA_N_NPi::VA_N_NPi(const ATOOLS::Flavour_Vector& flavs,
                   const std::vector<int>& indices,
                   const std::string& name) :
  Current_Base(flavs,indices,name),
  p_F1V(NULL), p_gpiNN(NULL), p_FPiPole(NULL),
  m_boson(kf_photon), m_pipolearg(0), m_lstype(0),
  m_mN(0.), m_norm(1.), m_s2(0.), m_gA(0.), m_fpi(0.),
  m_mNP(0.), m_mCNP(0.), m_mex2(0.), m_mpole2(0.),
  m_cNP(0.), m_cCNP(0.), m_cPF(0.), m_cX(0.), m_cCT(0.),
  m_born(false), m_onPF(false), m_wardcheck(true), m_crossing(true)
{
  for (size_t k(0);k<4;++k) p_NP[k] = p_CNP[k] = NULL;
  if (p_i.size()!=3)
    THROW(fatal_error,"Current "+m_name+" needs three legs [N_out, N_in, "
          "pion], got "+ToString(p_i.size())+".");
  for (size_t k(0);k<2;++k) {
    const kf_code kf(m_flavs[p_i[k]].Kfcode());
    if (kf!=kf_p_plus && kf!=kf_n)
      THROW(fatal_error,"Current "+m_name+" needs nucleon legs 0 and 1, got "
            +ToString(m_flavs[p_i[k]])+".");
  }
  const kf_code kfpi(m_flavs[p_i[2]].Kfcode());
  if (kfpi!=kf_pi && kfpi!=kf_pi_plus)
    THROW(fatal_error,"Current "+m_name+" needs a pion as leg 2, got "
          +ToString(m_flavs[p_i[2]])+".");
}

VA_N_NPi::~VA_N_NPi()
{
  for (size_t k(0);k<4;++k) {
    if (p_NP[k])  delete p_NP[k];
    if (p_CNP[k]) delete p_CNP[k];
    for (NStar & R : m_res) {
      if (R.NP[k])  delete R.NP[k];
      if (R.CNP[k]) delete R.CNP[k];
    }
  }
  for (NStar32 & R : m_res32) {
    for (size_t k(0);k<3;++k) {
      if (R.NP[k])  delete R.NP[k];
      if (R.CNP[k]) delete R.CNP[k];
    }
    if (R.piNP)  delete R.piNP;
    if (R.piCNP) delete R.piCNP;
  }
  if (p_F1V) delete p_F1V;
  if (p_gpiNN) delete p_gpiNN;
  if (p_FPiPole) delete p_FPiPole;
}

void VA_N_NPi::CheckTopology() const
{
  if (NIncomingLegs()!=1 || !IsIncoming(p_i[1]))
    THROW(fatal_error,"Current "+m_name+" is the N -> N' pi current: Indices "
          "must be [outgoing nucleon, incoming nucleon, pion], got ["
          +ToString(p_i[0])+", "+ToString(p_i[1])+", "+ToString(p_i[2])+"].");
}

template <class FF>
void VA_N_NPi::MakeVertexFF(FF ** ff,const std::vector<std::string> & names,
                            const int iout,const int iin,
                            const int vff,const int aff,GeneralModel & md)
{
  // FF_N_N: s_ffN, FF_N_Nprime: s_ffR, FF_N_Delta: s_ff32; the first two
  // names are vector (model vff), the rest axial (model aff)
  const std::vector<int> idx = { iout, iin };
  for (size_t k(0);k<names.size();++k) {
    std::map<std::string,double> pmap;
    FF_Parameters params(k<2 ? vff : aff,m_ffflavs,idx,pmap,names[k],&md);
    ff[k] = new FF(params);
  }
}

void VA_N_NPi::SetResonances(const GeneralModel & model,const int QR,
                             const int QRC,GeneralModel & mX)
{
  // RESONANCE (required): Born 0, Inclusive -1, else kf codes (Exchange_ME);
  // any charge state of an Isospin_Multiplets() row selects that row
  size_t nmult;
  const Isospin_Multiplet * table(Isospin_Multiplets(nmult));
  std::string impl;
  for (size_t r(0);r<nmult;++r) {
    impl += " ";
    for (size_t q(0);q<4;++q)
      if (table[r].kf[q]) impl += (impl.back()==' ' ? "" : "/")+ToString(table[r].kf[q]);
  }
  const int nres(int(model("RESONANCE_N",0.)+0.5));
  if (nres==0)
    THROW(fatal_error,"Current "+m_name+" needs RESONANCE: Born, Inclusive, "
          "or a list of these and resonance kf codes, e.g. [Born, 202212]. "
          "Implemented:"+impl+".");
  std::vector<size_t> rows;
  for (int i(0);i<nres;++i) {
    const long int code(std::lround(model("RESONANCE_"+ToString(i),0.)));
    if (code<=0) m_born = true;
    if (code==-1) for (size_t r(0);r<nmult;++r) rows.push_back(r);
    if (code<=0) continue;
    const Isospin_Multiplet * M(Isospin_Find(static_cast<kf_code>(code)));
    if (!M)
      THROW(fatal_error,"Current "+m_name+": RESONANCE "+ToString(code)+
            " is not implemented. Implemented:"+impl+".");
    rows.push_back(M-table);
  }
  std::sort(rows.begin(),rows.end());
  rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
  if (rows.empty()) return;

  if (LineShapes==NULL) { LineShapes = new Line_Shapes(); LineShapes->Init(); }
  // vertex lineshape f_R: type (0 none (f_R=1), 1 dipole, 2 Gaussian, 3 both),
  // crossing 1: f_hat(f_R(s),f_R(u)) on NR and CNR, 0: f_R(s) on NR, f_R(u) on CNR
  m_lstype   = int(model("RESONANCE_LINESHAPE",0.)+0.5);
  m_crossing = model("RESONANCE_CROSSING",1.)>0.5;
  const double mpi(Flavour(kf_pi).HadMass());
  const int QN4(m_flavs[p_i[0]].Charge()), QN2(m_flavs[p_i[1]].Charge());
  for (const size_t r : rows) {
    const Isospin_Multiplet & M(table[r]);
    if (Flavour(M.kf[1]).IntSpin()==3) { SetResonance32(model,M,QR,QRC,mX); continue; }
    const kf_code kf(M.kf[1]);
    NStar R;
    R.kf  = kf;
    R.pos = M.pos;
    for (size_t k(0);k<4;++k) R.NP[k] = R.CNP[k] = NULL;
    R.lsNP = R.lsCNP = NULL;
    // own charge gate (I = 1/2): R -> N' pi (NR) and N -> R pi (CNR) allowed
    R.cNP  = CG_piNR(1,QN4,QR);
    R.cCNP = CG_piNR(1,QN2,QRC);
    if (R.cNP==0. && R.cCNP==0.) continue;
    // R0, R+ appended, so FF_N_Nprime::FixMode sees the vertex
    const kf_code kfp(M.kf[2]);
    const int i0(m_ffflavs.size());
    m_ffflavs.push_back(Flavour(kf));
    m_ffflavs.push_back(Flavour(kfp));
    auto res = [i0](const int Q) { return Q==1 ? i0+1 : i0; };
    R.mR = m_ffflavs[i0].Mass(true);
    // g_piNR from Gamma_R BR(N pi) = 3 g_eff^2 k (E_N -+ m_N)/(4 pi m_R),
    // g_eff = F_piNR (m_R +- m_N)/(m_R + m_N), the |M|^2 of NStar_Lineshape
    const double sg(R.pos ? 1. : -1.), mR(R.mR), mN(m_mN);
    const double k(sqrt((sqr(mR)-sqr(mN+mpi))*(sqr(mR)-sqr(mN-mpi)))/(2.*mR));
    const double EN((sqr(mR)+sqr(mN)-sqr(mpi))/(2.*mR));
    const double g((mR+mN)/(mR+sg*mN)*
                   sqrt(4.*M_PI*mR*Flavour(kf).Width()*BRNPi(M)
                        /(3.*k*(EN-sg*mN))));
    R.gpiNR = model("gpiNR_"+ToString(kf),g); // default from PDG BR(N pi) and Gamma_R
    // Lambda = 1.2 GeV for spin 1/2 (arXiv:1612.05511), vsign = +-1
    R.lambda = model("RESONANCE_LAMBDA_"+ToString(kf),ResDefaults(kf).lambda);
    R.vsign  = model("RESONANCE_VSIGN_"+ToString(kf),1.);
    if (R.vsign!=1. && R.vsign!=-1.)
      THROW(fatal_error,"Current "+m_name+": RESONANCE_VSIGN_"+ToString(kf)+
            " must be +1 or -1.");
    GeneralModel mR_(mX);
    mR_["gpiNR"] = R.gpiNR;
    const int rff(int(model("RESONANCE_VECTOR_FF_"+ToString(kf),
                            FF_N_Nprime::DefaultModel(kf,false))+0.5));
    const int raff(m_boson==kf_photon ? ff_zero :
                   int(model("RESONANCE_AXIAL_FF",FF_N_Nprime::DefaultModel(kf,true))+0.5));
    // NR: N(Q2) + X -> R(QR); CNR: R(QRC) + X -> N'(Q4), legs reversed for
    // FixMode (F1'..FP' are unchanged by the reversal)
    if (R.cNP!=0.) {
      MakeVertexFF(R.NP,s_ffR,res(QR),p_i[1],rff,raff,mR_);
      R.lsNP = LineShapes->Get(m_ffflavs[res(QR)]);
    }
    if (R.cCNP!=0.) {
      MakeVertexFF(R.CNP,s_ffR,res(QRC),p_i[0],rff,raff,mR_);
      R.lsCNP = LineShapes->Get(m_ffflavs[res(QRC)]);
    }
    if ((R.NP[0] && !R.lsNP) || (R.CNP[0] && !R.lsCNP))
      THROW(fatal_error,"Current "+m_name+": no lineshape for "+ToString(Flavour(kf))+".");
    m_res.push_back(R);
    msg_Tracking()<<"### "<<m_name<<": resonance "<<Flavour(kf)<<" ("
                  <<(R.pos ? "1/2+" : "1/2-")<<"), m = "<<R.mR<<", Gamma = "
                  <<Flavour(kf).Width()<<", g_piNR = "<<R.gpiNR<<", NR "
                  <<(R.NP[0]!=NULL)<<", CNR "<<(R.CNP[0]!=NULL)<<", f_R type "
                  <<m_lstype<<" (crossing "<<m_crossing<<"), Lambda = "<<R.lambda
                  <<", vsign = "<<R.vsign<<"\n";
  }
}

void VA_N_NPi::SetResonance32(const GeneralModel & model,const Isospin_Multiplet & M,
                              const int QR,const int QRC,GeneralModel & mX)
{
  // spin-3/2 resonance multiplet M: ND (s channel) N(Q2) + X -> R(QR) -> N'(Q4) pi,
  // CND (u channel) N(Q2) -> R(QRC) pi, R(QRC) + X -> N'(Q4).
  const int QN4(m_flavs[p_i[0]].Charge()), QN2(m_flavs[p_i[1]].Charge());
  auto kfQ = [&M](const int Q) { return Isospin_State(M,Q); };
  const std::string tag(ToString(M.kf[1]));
  const Res_Defaults & def(ResDefaults(M.kf[1]));
  NStar32 R;
  R.kf   = M.kf[1];
  R.pos  = M.pos;
  R.twoI = M.twoI;
  for (size_t k(0);k<3;++k) R.NP[k] = R.CNP[k] = NULL;
  R.piNP = R.piCNP = NULL;
  R.lsNP = R.lsCNP = NULL;
  // own charge gate: the charge state exists and its pi N R factor is non-zero
  R.cNP  = kfQ(QR)  ? CG_piNR(R.twoI,QN4,QR)  : 0.;
  R.cCNP = kfQ(QRC) ? CG_piNR(R.twoI,QN2,QRC) : 0.;
  if (R.cNP==0. && R.cCNP==0.) {
    msg_Tracking()<<"### "<<m_name<<": no charge-allowed diagram for "
                  <<Flavour(R.kf)<<".\n";
    return;
  }
  R.mR = Flavour(R.kf).Mass(true);
  // h from Gamma_R BR(N pi) = S h^2 k^3 (E_N +- m_N)/(12 pi f_pi^2 m_R),
  // S = CG_piNR_Sum = 1 (I = 3/2), 3 (I = 1/2), +- = parity
  // (implementation_res.tex Sec. NRpiVertex); Tools::hD for the Delta.
  const double mR(R.mR), mN(m_mN), mpi(Flavour(kf_pi).HadMass());
  const double sg(R.pos ? 1. : -1.), S(CG_piNR_Sum(R.twoI,0));
  const double k(sqrt((sqr(mR)-sqr(mN+mpi))*(sqr(mR)-sqr(mN-mpi)))/(2.*mR));
  const double EN((sqr(mR)+sqr(mN)-sqr(mpi))/(2.*mR));
  const double hW(sqrt(12.*M_PI*sqr(m_fpi)*mR*Flavour(R.kf).Width()*BRNPi(M)
                       /(S*pow(k,3)*(EN+sg*mN))));
  R.h      = model("hR_"+tag,def.hD ? Tools::hD : hW);
  R.lambda = model("RESONANCE_LAMBDA_"+tag,def.lambda);
  R.lstype = int(model("RESONANCE_LINESHAPE_"+tag,def.lstype)+0.5);
  R.width  = int(model("RESONANCE_WIDTH_"+tag,def.width)+0.5);
  R.vsign  = model("RESONANCE_VSIGN_"+tag,1.);
  if (R.vsign!=1. && R.vsign!=-1.)
    THROW(fatal_error,"Current "+m_name+": RESONANCE_VSIGN_"+tag+" must be +1 or -1.");
  R.bsign  = model("RESONANCE_BSIGN_"+tag,1.);
  if (R.bsign!=1. && R.bsign!=-1.)
    THROW(fatal_error,"Current "+m_name+": RESONANCE_BSIGN_"+tag+" must be +1 or -1.");
  GeneralModel mR_(mX);
  mR_["hR"]   = R.h;
  const int vff(int(model("RESONANCE_VECTOR_FF_"+tag,FF_N_Delta::DefaultModel(R.kf,false))+0.5));
  const int aff(m_boson==kf_photon ? ff_zero :
                int(model("RESONANCE_AXIAL_FF_"+tag,FF_N_Delta::DefaultModel(R.kf,true))+0.5));
  std::map<std::string,double> pmap;
  // R(QR) and R(QRC) appended, so FF_N_Delta::FixMode sees the vertex;
  // the u-channel boson vertex has its legs reversed, [R, N'], as for CNR
  if (R.cNP!=0.) {
    const int iR(m_ffflavs.size());
    m_ffflavs.push_back(Flavour(kfQ(QR)));
    MakeVertexFF(R.NP,s_ff32,iR,p_i[1],vff,aff,mR_);
    const std::vector<int> idx = { iR, p_i[0] };
    FF_Parameters pp(ff_one,m_ffflavs,idx,pmap,"FpiNR",&mR_);
    R.piNP = new FF_Delta_Npi(pp);
    R.lsNP = LineShapes->Get(m_ffflavs[iR]);
  }
  if (R.cCNP!=0.) {
    const int iR(m_ffflavs.size());
    m_ffflavs.push_back(Flavour(kfQ(QRC)));
    MakeVertexFF(R.CNP,s_ff32,iR,p_i[0],vff,aff,mR_);
    const std::vector<int> idx = { iR, p_i[1] };
    FF_Parameters pp(ff_one,m_ffflavs,idx,pmap,"FpiNR",&mR_);
    R.piCNP = new FF_Delta_Npi(pp);
    R.lsCNP = LineShapes->Get(m_ffflavs[iR]);
  }
  if (R.width==1 && ((R.NP[0] && !R.lsNP) || (R.CNP[0] && !R.lsCNP)))
    THROW(fatal_error,"Current "+m_name+": no lineshape for "+ToString(Flavour(R.kf))+".");
  m_res32.push_back(R);
  msg_Tracking()<<"### "<<m_name<<": resonance "<<Flavour(R.kf)<<" (3/2"
                <<(R.pos ? "+" : "-")<<", 2I = "<<R.twoI<<"), m = "<<R.mR
                <<", Gamma = "<<Flavour(R.kf).Width()<<" ("
                <<(R.width ? "running" : "constant")<<"), h = "<<R.h
                <<" (Gamma(N pi) = "<<S*sqr(R.h)*pow(k,3)*(EN+sg*mN)/(12.*M_PI*sqr(m_fpi)*mR)
                <<", input "<<Flavour(R.kf).Width()*BRNPi(M)<<"), ND "<<(R.NP[0]!=NULL)
                <<" (c = "<<R.cNP<<"), CND "<<(R.CNP[0]!=NULL)<<" (c = "<<R.cCNP
                <<"), f_R type "<<R.lstype<<", Lambda = "<<R.lambda
                <<", vsign = "<<R.vsign<<", bsign = "<<R.bsign<<"\n";
}

void VA_N_NPi::SetModelParameters(struct GeneralModel model)
{
  // Exchange_ME calls this a second time with only the default v and a.
  if (p_gpiNN) return;

  const int QN4(m_flavs[p_i[0]].Charge()); 
  const int QN2(m_flavs[p_i[1]].Charge()); 
  const int Qpi(m_flavs[p_i[2]].Charge()); 
  const int QX(QN4+Qpi-QN2); // charge of the exchanged boson calculated from hadron current
  if (std::abs(QX)>1)
    THROW(fatal_error,"Current "+m_name+": no single boson connects these legs.");
  // The boson is the Exchange block's Boson; kf_none (contact term, or built
  // outside Exchange_ME) falls back to W if the legs are charged, else photon.
  m_boson = ExchangedBoson().Kfcode();
  if (m_boson==kf_none) m_boson = QX!=0 ? kf_Wplus : kf_photon;
  if (model.count("BOSON") && std::abs(int(model["BOSON"]))!=int(m_boson))
    THROW(fatal_error,"Current "+m_name+": BOSON is taken from the Exchange "
          "Boson ("+ToString(m_boson)+"); remove BOSON from the current.");
  if (m_boson!=kf_photon && m_boson!=kf_Z && m_boson!=kf_Wplus)
    THROW(fatal_error,"Current "+m_name+": Exchange Boson must be 22, 23 or 24.");
  if ((QX!=0)!=(m_boson==kf_Wplus))
    THROW(fatal_error,"Current "+m_name+": BOSON "+ToString(m_boson)+
          " does not match the charges of the legs.");

  m_mN   = 0.5*(p_masses[0]+p_masses[1]);
  m_s2   = std::abs(MODEL::s_model->ComplexConstant(string("csin2_thetaW")));
  m_norm = (m_boson==kf_Wplus) ?
    std::abs(MODEL::s_model->ComplexConstant(string("CKM_0_0"))) : 1.;
  m_gA   = model("gA",Tools::gA);
  m_fpi  = model("fpi",Tools::fpi)/sqrt(2.);
  m_pipolearg = int(model("PIPOLE_FF_ARG",0.)+0.5);

  // Internal nucleons are appended, so FF_N_N::FixMode sees the vertex.
  m_ffflavs = m_flavs;
  m_ffflavs.push_back(Flavour(kf_p_plus));
  m_ffflavs.push_back(Flavour(kf_n));
  const int ip(m_flavs.size()), in(ip+1);
  auto nuc = [ip,in](const int Q) { return Q==1 ? ip : in; };

  GeneralModel mX(model), mW(model);
  mX["BOSON"] = m_boson;
  mW["BOSON"] = 24.;
  const int vff(int(model("VECTOR_FF",10.)+0.5));
  const int aff(m_boson==kf_photon ? ff_zero : int(model("AXIAL_FF",20.)+0.5));

  // NP: X absorbed by N(Q2) -> N(Q2+QX), then pi emitted.
  const int QR(QN2+QX); // charge of resonance 
  if (QR==0 || QR==1) {
    MakeVertexFF(p_NP,s_ffN,nuc(QR),p_i[1],vff,aff,mX);
    m_mNP = m_ffflavs[nuc(QR)].Mass(true);
    m_cNP = CG_piNR(1,QN4,QR);
  }
  // CNP: pi emitted from N(Q2) -> N(Q2-Qpi), then X absorbed.
  const int QRC(QN2 - Qpi);
  if (QRC==0 || QRC==1) {
    MakeVertexFF(p_CNP,s_ffN,p_i[0],nuc(QRC),vff,aff,mX);
    m_mCNP = m_ffflavs[nuc(QRC)].Mass(true);
    m_cCNP = CG_piNR(1,QN2,QRC);
  }
  // PF: exchanged pion of charge Q2-Q4; no X pi0 pi0 vertex.
  const int Qex(QN2-QN4); 
  m_cPF  = CG_piNR(1,QN4,QN2);
  m_mex2 = sqr(Flavour(Qex==0 ? kf_pi : kf_pi_plus).HadMass());
  if      (m_boson==kf_photon) m_cX = Qpi;
  else if (m_boson==kf_Z)      m_cX = Qpi*(1.-2.*m_s2);
  else                         m_cX = sqrt(2.)*(Qex!=0 ? 1. : -1.);
  m_onPF = (m_cX!=0.);
  // CT: Kroll-Ruderman (+ axial and pion-pole terms for Z, W).
  if (m_boson==kf_Wplus)
    m_cCT = Qpi==0 ? 1. : ((QN2==0)==(QX>0) ? 1. : -1.)/sqrt(2.);
  else m_cCT = Qpi/sqrt(2.);
  m_mpole2 = sqr(Flavour(m_boson==kf_Wplus ? kf_pi_plus : kf_pi).HadMass());

  if (!p_NP[0] && !p_CNP[0] && !m_onPF && m_cCT==0.)
    THROW(fatal_error,"Current "+m_name+": no diagram is charge allowed.");

  // F1V for PF and CT, pi-N-N and F_PiPole couplings: built on the appended
  // p, n pair with BOSON 24, so that FF_N_N gives F^p - F^n and bare F_A.
  const std::vector<int> pn = { ip, in };
  std::map<std::string,double> pmap;
  FF_Parameters pv(vff,m_ffflavs,pn,pmap,"F1",&mW); // params input
  p_F1V = new FF_N_N(pv);
  FF_Parameters pg(int(model("PION_NN_FF",1.)+0.5),m_ffflavs,pn,pmap,"FpiNN",&mW);
  p_gpiNN = new FF_N_NPi(pg);
  FF_Parameters pr(int(model("PIPOLE_FF",11.)+0.5),m_ffflavs,pn,pmap,"FPiPole",&mW);
  p_FPiPole = new FF_N_NPi(pr);

  SetResonances(model,QR,QRC,mX);
  if (!m_born && m_res.empty() && m_res32.empty())
    THROW(fatal_error,"Current "+m_name+": RESONANCE selects no diagram.");

  msg_Tracking()<<"### "<<m_name<<": "<<m_flavs[p_i[1]]<<" -> "
                <<m_flavs[p_i[0]]<<" "<<m_flavs[p_i[2]]<<" via "
                <<Flavour(m_boson)<<", Born "<<m_born<<", diagrams NP "<<(p_NP[0]!=NULL)
                <<", CNP "<<(p_CNP[0]!=NULL)<<", PF "<<m_onPF
                <<", CT "<<(m_cCT!=0.)<<", g_piNN = "<<p_gpiNN->FF_Assigner(0.)
                <<", norm = "<<m_norm<<"\n";
}

void VA_N_NPi::Calc(const ATOOLS::Vec4D_Vector& moms, bool anti)
{
  if (anti)
    THROW(not_implemented,"Current "+m_name+" has no anti-nucleon version.");
  const Vec4D  p4(moms[p_i[0]]), p2(moms[p_i[1]]), p5(moms[p_i[2]]);
  const Vec4D  q(p4+p5-p2), p(p4+p5), pc(p2-p5), K(p2-p4+p5);
  const double m4(p_masses[0]), m2(p_masses[1]), mpi2(p5.Abs2());
  const double Q2(-q.Abs2()), t((p2-p4).Abs2()), m2N(2.*m_mN);
  const double p4p5(p4*p5), p2p5(p2*p5);
  const double s(p.Abs2()), u(pc.Abs2());

  // spin 1/2 poles: one Pole per diagram, the nucleon (Born) first, then
  // each resonance. The intermediate mass m is m_N for the nucleon, and
  // +m_R / -m_R for a 1/2+ / 1/2- resonance (rotated basis).
  //   NP  (s channel): ubar4 g5 (A  + B  p5slash) Gamma^mu u2
  //                    A  = s - m4^2,  B  = m4 + m
  //   CNP (u channel): ubar4 Gamma^mu (Ac + Bc p5slash) g5 u2
  //                    Ac = u - m2^2,  Bc = -(m + m2)
  // A and Ac do not depend on m, so they are the same for every diagram.
  struct Pole {
    double  B;               // B (NP) or Bc (CNP)
    Complex GD;              // G D = c_pi g/den x propagator
    double  F1, F2, FA, FP;  // boson vertex form factors at Q^2
    double  den;             // 2M of the F2, FP terms: 2m_N or m_N + m_R
    bool    tr;              // true: F1 g^mu -> F1 (g^mu - q^mu qslash/q^2)
  };
  const double A(s-sqr(m4)), Ac(u-sqr(m2));
  std::vector<Pole> np, cnp;

  // Born NP: N(p2) + X -> N(p) -> N(p4) + pi(p5), G D = c_pi g_piNN/(2m_N)/(s-m^2)
  if (m_born && p_NP[0]) {
    Pole d;
    d.B   = m4+m_mNP;
    d.GD  = m_cNP*p_gpiNN->FF_Assigner(-mpi2)/m2N/(s-sqr(m_mNP));
    d.F1  = p_NP[0]->FF_Assigner(Q2);  d.F2 = p_NP[1]->FF_Assigner(Q2);
    d.FA  = p_NP[2]->FF_Assigner(Q2);  d.FP = p_NP[3]->FF_Assigner(Q2);
    d.den = m2N;
    d.tr  = false;
    np.push_back(d);
  }
  // Born CNP: N(p2) -> N(p') + pi(p5), N(p') + X -> N(p4)
  if (m_born && p_CNP[0]) {
    Pole d;
    d.B   = -(m_mCNP+m2);
    d.GD  = m_cCNP*p_gpiNN->FF_Assigner(-mpi2)/m2N/(u-sqr(m_mCNP));
    d.F1  = p_CNP[0]->FF_Assigner(Q2);  d.F2 = p_CNP[1]->FF_Assigner(Q2);
    d.FA  = p_CNP[2]->FF_Assigner(Q2);  d.FP = p_CNP[3]->FF_Assigner(Q2);
    d.den = m2N;
    d.tr  = false;
    cnp.push_back(d);
  }
  // Resonances NR, CNR: m = sg m_R, sg = +1 (1/2+) or -1 (1/2-),
  // G D = c_pi g_piNR f/(m_N+m_R)/(x - m_R^2 + i m_R Gamma_R(x)), x = s or u,
  // f = f_R(x) or fhat (Line_Shapes.H); F1', F2' (rotated basis) x vsign.
  for (const NStar & R : m_res) {
    const double sg(R.pos ? 1. : -1.), mR2(sqr(R.mR));
    double fs(f_R(s,mR2,R.lambda,m_lstype)), fu(f_R(u,mR2,R.lambda,m_lstype));
    if (m_crossing) fs = fu = fhat(fs,fu);
    if (R.NP[0]) {
      Pole d;
      d.B   = m4+sg*R.mR;
      d.GD  = R.cNP*R.gpiNR*fs/(m_mN+R.mR)/Complex(s-mR2,R.mR*(*R.lsNP)(s));
      d.F1  = R.vsign*R.NP[0]->FF_Assigner(Q2);  d.F2 = R.vsign*R.NP[1]->FF_Assigner(Q2);
      d.FA  = R.NP[2]->FF_Assigner(Q2);  d.FP = R.NP[3]->FF_Assigner(Q2);
      d.den = m_mN+R.mR;
      d.tr  = true;
      np.push_back(d);
    }
    if (R.CNP[0]) {
      Pole d;
      d.B   = -(sg*R.mR+m2);
      d.GD  = R.cCNP*R.gpiNR*fu/(m_mN+R.mR)/Complex(u-mR2,R.mR*(*R.lsCNP)(u));
      d.F1  = R.vsign*R.CNP[0]->FF_Assigner(Q2);  d.F2 = R.vsign*R.CNP[1]->FF_Assigner(Q2);
      d.FA  = R.CNP[2]->FF_Assigner(Q2);  d.FP = R.CNP[3]->FF_Assigner(Q2);
      d.den = m_mN+R.mR;
      d.tr  = true;
      cnp.push_back(d);
    }
  }
  // PF: everything but Y(g5) and (k1+k2)^mu
  const double F1V((m_onPF || m_cCT!=0.) ? p_F1V->FF_Assigner(Q2) : 0.);
  const double GPF(m_onPF ? m_cPF*p_gpiNN->FF_Assigner(-t)/m2N*(m4+m2)
                            /(t-m_mex2)*m_cX*F1V : 0.);
                            
  // CT: Kroll-Ruderman, and for Z, W the axial + pion-pole terms (F_PiPole)
  const double KR(m_cCT*m_gA/m_fpi*F1V*(m_boson==kf_Z ? 1.-2.*m_s2 : 1.));
  const double FR((m_cCT!=0. && m_boson!=kf_photon) ?
                  m_cCT/m_fpi*p_FPiPole->FF_Assigner(m_pipolearg ? -t : Q2) : 0.);

  // Spin-3/2 resonances ND (s channel), CND (u channel), implementation_res.tex
  // App. B and Eqs. (RaritaProp), (VertexNDA), (VertexNDS), eps^{0123} = +1:
  //   J_ND  = i  A_s D_s [ C_V JVs + C_A JAs ],      A = c h F_piNR/(f_pi m_R) f,
  //   J_CND = -i A_u D_u [ C_V JVu - C_A JAu ],      D = 1/(x - m_R^2 + i m_R Gamma),
  //   C_V = 3/(2 m_N (m_N + m_R)),  C_A = -i FA/m_R,  x = s, u,
  // phases (+-i, pi N R)(-i, propagator)(i, boson vertex); the reversed u-channel
  // boson vertex flips the axial part. c = I_CG or c_pi (CG_piNR, Isospin.H), f = f_R or fhat,
  // G1, G2 (x vsign), FA from FF_N_Delta with the boson x isospin factors.
  struct Pole32 {
    double  mRn;     // numerator mass sg m_R
    double  G1, G2;  // vector couplings at Q^2
    Complex cV, cA;  // coefficients of JV and JA
  };
  std::vector<Pole32> nd, cnd;
  const Complex im(0.,1.);
  for (const NStar32 & R : m_res32) {
    const double sg(R.pos ? 1. : -1.), mR2(sqr(R.mR)), CV(3./(2.*m_mN*(m_mN+R.mR)));
    double fs(f_R(s,mR2,R.lambda,R.lstype)), fu(f_R(u,mR2,R.lambda,R.lstype));
    if (m_crossing) fs = fu = fhat(fs,fu);
    // TODO: complex mass in the numerator, m_R -> sqrt(m_R^2 - i m_R Gamma) in
    // (pslash + m_R), as the complex-mass scheme prescribes (O(Gamma/2m_R) ~ 4%).
    if (R.NP[0]) {
      const double  G(R.width ? (*R.lsNP)(s) : Flavour(R.kf).Width());
      const Complex AD(R.bsign*R.cNP*R.piNP->FF_Assigner(s)*fs/Complex(s-mR2,R.mR*G));
      Pole32 d;
      d.mRn = sg*R.mR;
      d.G1  = R.vsign*R.NP[0]->FF_Assigner(Q2);  d.G2 = R.vsign*R.NP[1]->FF_Assigner(Q2);
      d.cV  = im*AD*CV;
      d.cA  = im*AD*(-im*R.NP[2]->FF_Assigner(Q2)/R.mR);
      nd.push_back(d);
    }
    if (R.CNP[0]) {
      const double  G(R.width ? (*R.lsCNP)(u) : Flavour(R.kf).Width());
      const Complex AD(R.bsign*R.cCNP*R.piCNP->FF_Assigner(u)*fu/Complex(u-mR2,R.mR*G));
      Pole32 d;
      d.mRn = sg*R.mR;
      d.G1  = R.vsign*R.CNP[0]->FF_Assigner(Q2);  d.G2 = R.vsign*R.CNP[1]->FF_Assigner(Q2);
      d.cV  = -im*AD*CV;
      d.cA  =  im*AD*(-im*R.CNP[2]->FF_Assigner(Q2)/R.mR);
      cnd.push_back(d);
    }
  }
  // kinematics of the spin-3/2 parts, p = p4+p5 (s), pc = p2-p5 (u)
  const double p2p4(p2*p4), p5q(p5*q), pq(p*q), pp(p*p);
  const double p4pc(p4*pc), p5pc(p5*pc), pcq(pc*q), pcpc(pc*pc), qpc(q*pc), qq(q*q);
  const Vec4C  p4C(p4), p2C(p2), p5C(p5), pC(p), pcC(pc);
  const Vec4C  As(pq*p5 - p5q*p), Bs((p5*p)*p - pp*p5);
  const double Cs(p5q*pp - (p5*p)*pq);
  const Vec4C  Au(pcq*p5 - p5q*pc), Bu(p5pc*pc - pcpc*p5);
  const double Cu(p5q*pcpc - p5pc*pcq);

  XYZFunc F(moms,m_flavs,anti,p_i);
  Vec4C amp[2][2];
  const Vec4C qC(q);
  // transverse projection, F1 g^mu -> F1 (g^mu - q^mu qslash/q^2)
  auto T = [&](const Vec4C & v,const bool tr)
    { return tr ? v-((qC*v)/q.Abs2())*qC : v; };
  for (int h0=0;h0<2;h0++) {
    for (int h1=0;h1<2;h1++) {
      const Complex Y(F.Y(0,h0,1,h1,1.,1.)),       Y5(F.Y(0,h0,1,h1,1.,-1.));
      const Complex X(F.X(0,h0,p5,1,h1,1.,1.)),    X5(F.X(0,h0,p5,1,h1,1.,-1.));
      const Vec4C   L(F.L(0,h0,1,h1,1.,1.)),       L5(F.L(0,h0,1,h1,1.,-1.));
      const Vec4C   W(F.W(0,h0,p5,1,h1,1.,1.)),    W5(F.W(0,h0,p5,1,h1,1.,-1.));
      Vec4C J(Complex(0.,0.),Complex(0.,0.),Complex(0.,0.),Complex(0.,0.));
      // NP-type diagrams (Born NP, resonance NR)
      for (const Pole & d : np) {
        const double  B(d.B), F1(d.F1), F2(d.F2), FA(d.FA), FP(d.FP), den(d.den);
        // P(chi) = ubar4 g5 (A + B p5slash) g^mu chi u2
        auto P = [&](const Complex & y,const Vec4C & l,const Vec4C & w)
          { return -A*l+(2.*B*y)*p5-B*w; };
        // sigma term: ubar4 g5 (A + B p5slash)(q^mu + m2 g^mu - g^mu p4slash
        //                                      - g^mu p5slash) g5-chirality u2
        const Vec4C sig = (A*Y5-B*X5)*q + m2*P(Y5,L5,W5)
          - ( A*((2.*Y5)*p4-m4*L5)
              + B*((-2.*X5)*p4+2.*p4p5*L5-m4*((2.*Y5)*p5-W5)) )
          - ( A*W5-(2.*B*X5)*p5+B*mpi2*L5 );
        J += d.GD*( F1*T(P(Y5,L5,W5),d.tr) - FA*P(Y,L,W) + (F2/den)*sig
                    - (FP/den*(A*Y-B*X))*q );
      }
      // CNP-type diagrams (Born CNP, resonance CNR)
      for (const Pole & d : cnp) {
        const double  Bc(d.B), F1c(d.F1), F2c(d.F2), FAc(d.FA), FPc(d.FP), den(d.den);
        // sigma term: ubar4 (-q^mu + qslash g^mu)(Ac + Bc p5slash) g5 u2,
        // ubar4 qslash = ubar4 (m4 + p5slash - p2slash)
        const Vec4C sig = (-(Ac*Y5+Bc*X5))*q + m4*(Ac*L5+Bc*W5)
          + Ac*((2.*Y5)*p5-W5) + Bc*((2.*X5)*p5-mpi2*L5)
          - ( Ac*((2.*Y5)*p2+m2*L5)
              + Bc*((2.*X5)*p2-2.*p2p5*L5-m2*W5) );
        J += d.GD*( F1c*T(Ac*L5+Bc*W5,d.tr) - FAc*(Ac*L-Bc*W) + (F2c/den)*sig
                    - (FPc/den*(Ac*Y-Bc*X))*q );
      }
      if (m_born && m_onPF) J += (GPF*Y5)*K;
      if (m_born && m_cCT!=0.) {
        J += Complex(KR,0.)*L5;
        if (m_boson!=kf_photon)
          J += Complex(-FR,0.)*( L+(((m4-m2)*Y+2.*X)/(2.*(Q2+m_mpole2)))*q );
      }

      // SPIN 3/2 currents, written separately as s channel (ND) and u channel
      // (CND), each in 7 parts (see the .H):
      //   vector: 1. G1 g_ab   2. G1 g_a g_b   3. G2 q.p_R (g_ab, part 1)
      //           4. G2 p_R^mu (g_ab, part 2)   5. G2 g_a g_b
      //   axial:  6. FA g_ab   7. FA g_a g_b
      // The parts carry no couplings; those are in d.cV, d.cA. mR is the
      // numerator mass sg m_R (3/2- in the rotated basis, iso_vs_spin.tex).
      // ND (s channel) N(p2) + X(q) -> R(p) -> N(p4) + pi(p5)
      for (const Pole32 & d : nd) {
        const double mR(d.mRn), G1(d.G1), G2(d.G2);
        // Vector terms
        // 1. G1 g_ab
        Vec4C J1s =
            mR * (As*(m4*Y5 + X5) + Bs*((m4+m2)*Y5 + X5) + Cs*L5)
            - As*(m4*X5 + mpi2*Y5)
            - Bs*(m4*X5 + mpi2*Y5)
            + Bs*(2.*p2p5*Y5 + m2*X5)
            - Cs*W5
            + As*((-sqr(m4) - 2.*p4p5)*Y5 + m4*X5)
            + Bs*(((m4*m2) - sqr(m4) + 2.*p2p4 - 2.*p4p5)*Y5 + m4*X5)
            + Cs*(-2.*Y5*p4C + m4*L5);
        // 2. G1 g_a g_b
        const Complex Ds = 2.*im*(m4*(mpi2 + p4p5) + mR*p4p5);
        const Complex Es = -2.*im*(sqr(m4) + p4p5 + m4*mR);
        Vec4C J2s =
            Ds * ((-p2C*m4 + m2*(p4C - p5C))*Y5 + m2*W5 - p2C*X5 + (p2*(p4+p5) - m2*m4)*L5)
          + Es * (-p2C*(2.*p4p5 + mpi2)*Y5 + 2.*p5C*(p2*(p4+p5) + m2*m4)*Y5
                  + m4*p2C*X5 + m2*(p4C + p5C)*X5 - (p2*(p4+p5) + m2*m4)*W5 - m2*(2.*p4p5 + mpi2)*L5);
        // 3. G2 q.p_R (g_ab, part 1)
        Vec4C J3s = pq*(mR*(p4p5*L5 - p4C*X5 + m4*W5 - m4*p5C*Y5)
                          + (p4p5 + sqr(m4))*W5 - (mpi2*p4C + sqr(m4)*p5C)*Y5
                          + m4*(p4p5 + mpi2)*L5 - m4*(p4C + p5C)*X5);
        // 4. G2 p_R^mu (g_ab, part 2)
        Vec4C J4s = pC* (mR*((m4*p2p5-m2*p4p5)*Y5 + (m2*m4 - p2p4)*X5)
                    -(p2p4*mpi2 - 2.*p4p5*p2p5 - p2p5*sqr(m4) + p4p5*m4*m2 + m2*m4*mpi2)*Y5
                    - (m4*p2p4 + m4*p2p5 - m2*p4p5 - m2*sqr(m4))*X5);
        // 5. G2 g_a g_b
        Vec4C J5s = Ds*(pq*L5 - pC*((m4+m2)*Y5 + X5))
                  + Es*(2.*pq*p5C*Y5 - pq*W5 - pC*((2.*p4p5+mpi2)*Y5 + (m2-m4)*X5));
        // Total vector current
        Vec4C JVs = im*G1*J1s - (1./3.)*G1*J2s + im*G2*J3s + im*G2*J4s - G2*(1./3.)*J5s;
        // Axial terms
        // 6. FA g_ab
        Vec4C J6s = (2.*(sqr(m4) + p4p5) + m4*mR)*p5C*X
              + (3.*m4*sqr(m4) + 4.*m4*p4p5 + m4*mpi2 + 3.*mR*sqr(m4) + 2.*mR*p4p5)*p5C*Y
              + (sqr(m4) + m4*mR - mpi2)*p4C*X
              - (2.*m4*(mpi2+p4p5) + mR*mpi2 + 2.*mR*p4p5)*p4C*Y
              - ((m4+mR)*(sqr(m4) + p4p5) + m4*(p4p5 + mpi2))*W
              + (mpi2*(sqr(m4)+p4p5) - (p4p5 + mpi2)*(2.*p4p5 + sqr(m4) + m4*mR))*L;
        // 7. FA g_a g_b
        const double S7s = -2.*(p4p5*(m4+mR) + m4*mpi2);
        const double T7s = 2.*(p4p5 + sqr(m4) + m4*mR);
        Vec4C J7s = 2.*S7s*(W + (p4C - p5C)*Y - m4*L)
              + T7s*(2.*(p5C + p4C)*X - 2.*(mpi2 + 2.*p4p5)*L + 4.*m4*p5C*Y - 2.*m4*W);
        // Total axial current, + pion pole (Z, W): J_A + q (q.J_A)/(Q^2+m_pole^2)
        Vec4C JAs = J6s - (1./3.)*J7s;
        if (m_boson!=kf_photon) JAs = JAs + ((qC*JAs)/(Q2+m_mpole2))*qC;
        J += d.cV*JVs + d.cA*JAs;
      }
      // CND (u channel) N(p2) -> R(pc) + pi(p5), then R(pc) + X(q) -> N(p4)
      for (const Pole32 & d : cnd) {
        const double mR(d.mRn), G1(d.G1), G2(d.G2);
        // Vector terms
        // 1. G1 g_ab
        Vec4C J1u =
            mR * (Au*(-m2*Y5 - X5) + Bu*((m4+m2)*Y5 + X5) + Cu*L5)
          + Au*pcpc*Y5
          + Bu*((m4*(m4+m2) - qq)*Y5 + m4*X5)
          + Cu*(m2*L5 + 2.*pcC*Y5 + W5);
        // 2. G1 g_a g_b
        const Complex Du = 2.*im*(m2*mpi2 -(m2+mR)*p2p5);
        const Complex Eu = 2.*im*(sqr(m2) - p2p5 + m2*mR);
        Vec4C J2u =
            Du * ((p4*(p2-p5) - m2*m4)*L5 + (p4C*m2 + m4*(p5C - p2C))*Y5 - m4*W5 + p4C*X5)
          + Eu * (p4C*(2.*p2p5 - mpi2)*Y5 + (m2*p4C + m4*(pcC))*X5
                   + (-p4pc - m2*m4)*W5 + m4*(-2.*p2p5 + mpi2)*L5);
        // 3. G2 q.p_R (g_ab, part 1)
        Vec4C J3u = qpc*((m2*(m2 + mR) - p2p5)*W5 + ((m2+mR)*p2p5 - m2*mpi2)*L5
                    -((m2+mR)*X5 + mpi2*Y5)*p2C + ((2.*p2p5 - m2*(m2+mR))*Y5 +m2*X5)*p5C);
        // 4. G2 p_R^mu (g_ab, part 2)
        Vec4C J4u = pcC* (((m2 + mR)*p2p4 - m2*p4p5 + m4*p2p5 - m4*m2*(m2+mR))*X5
                          +(p2p4*mpi2 +m2*(mR + m2)*p4p5 - (2.*p4p5 +m4*(m2+mR))*p2p5 + m4*m2*mpi2)*Y5);
        // 5. G2 g_a g_b
        Vec4C J5u = Du*((m4+m2)*pcC*Y5 - qpc*L5 + pcC*X5)
                  + Eu*((2.*p2p5 -mpi2)*pcC*Y5 + qpc*W5 + pcC*(m2-m4)*X5);
        // Total vector current
        Vec4C JVu = im*G1*J1u - (1./3.)*G1*J2u + im*G2*J3u + im*G2*J4u - G2*(1./3.)*J5u;
        // Axial terms
        // 6. FA g_ab
        Vec4C J6u = mR * ((p2C*(mpi2 - 2.*p2p5) + p5C*sqr(m2))*Y + m2*pcC*X
                      +(sqr(m2) - p2p5)*W + m2*(mpi2 - p2p5)*L)
                      +(p2C*(2.*m2*mpi2 - 2.*m2*p2p5) + p5C*m2*(sqr(m2) - mpi2))*Y
                      +(p2C*(sqr(m2) - mpi2) - p5C*(2.*sqr(m2) - 2.*p2p5))*X
                      +m2*(sqr(m2) + mpi2 -2.*p2p5)*W + p2p5*(2.*p2p5 -sqr(m2) - mpi2)*L;
        // 7. FA g_a g_b
        const double F7u = -2.*(m2*mpi2 - p2p5*(m2+mR));
        const double G7u = 2.*(-p2p5 + sqr(m2) + m2*mR);
        Vec4C J7u = 2.*F7u*(-W -pcC*Y + m2*L)
              + G7u*(2.*pcC*X + 2.*(mpi2 - 2.*p2p5)*L + 2.*m2*W);
        // Total axial current, + pion pole (Z, W)
        Vec4C JAu = J6u - (1./3.)*J7u;
        if (m_boson!=kf_photon) JAu = JAu + ((qC*JAu)/(Q2+m_mpole2))*qC;
        J += d.cV*JVu + d.cA*JAu;
      }

      amp[h0][h1] = m_norm*J;
      vector<pair<int,int> > spins;
      spins.push_back(make_pair(0,h0));
      spins.push_back(make_pair(1,h1));
      spins.push_back(make_pair(2,0));
      Insert(amp[h0][h1],spins);
    }
  }
  if (m_wardcheck && m_boson==kf_photon) CheckWard(q,amp);
}

void VA_N_NPi::CheckWard(const ATOOLS::Vec4D & q,const ATOOLS::Vec4C amp[2][2])
{
  // Gauge invariance, unit test 3 of implementation_1.tex: q.J = 0 for the
  // photon. Exact for m_p = m_n; otherwise O((m_n-m_p)/m_N) in the charged
  // channels. Done once.
  m_wardcheck = false;
  double qJ(0.), norm(0.);
  for (int h0=0;h0<2;h0++)
    for (int h1=0;h1<2;h1++) {
      qJ += std::abs(Vec4C(q)*amp[h0][h1]);
      for (size_t k(0);k<4;++k) norm += std::abs(q[k])*std::abs(amp[h0][h1][k]);
    }
  const double ratio(norm>0. ? qJ/norm : 0.);
  msg_Info()<<"### "<<m_name<<": Ward check |q.J|/(|q||J|) = "<<ratio<<" for "
            <<m_flavs[p_i[1]]<<" -> "<<m_flavs[p_i[0]]<<" "<<m_flavs[p_i[2]]<<".\n";
  if (ratio>1.e-2)
    THROW(fatal_error,"Current "+m_name+" fails the photon Ward identity, "
          "|q.J|/(|q||J|) = "+ToString(ratio)+".");
}

DECLARE_GETTER(METOOLS::VA_N_NPi,"VA_N_NPi",
               METOOLS::Current_Base,METOOLS::ME_Parameters);
METOOLS::Current_Base *ATOOLS::Getter<METOOLS::Current_Base,
                                      METOOLS::ME_Parameters,
                                      METOOLS::VA_N_NPi>::
operator()(const ME_Parameters &parameters) const
{
  // A nucleon beam with a PDF hands the hard process partons, never the
  // nucleon this current describes.
  for (size_t b(0);b<2;++b) {
    const Flavour bunch(rpa->gen.Bunch(b));
    if (rpa->gen.PDF(b)==nullptr) continue;
    for (size_t k(0);k<parameters.indices.size();++k)
      if (parameters.flavs[parameters.indices[k]]==bunch)
        THROW(fatal_error,"Current VA_N_NPi needs an intact "+ToString(bunch)
              +" beam, but beam "+ToString(b+1)+" has a PDF. Set PDF_SET: "
              "Intact for that beam.");
  }
  return new METOOLS::VA_N_NPi(parameters.flavs,parameters.indices,"VA_N_NPi");
}

void ATOOLS::Getter<METOOLS::Current_Base,
                    METOOLS::ME_Parameters,METOOLS::VA_N_NPi>::
PrintInfo(std::ostream &st,const size_t width) const {
  st<<"Example: the nucleon-pion side of $e^-p\\rightarrow e^-p\\pi^0$ \n\n"
    <<"Order: 0 = outgoing nucleon, 1 = incoming nucleon, 2 = pion \n\n"
    <<"Nucleon Born terms: nucleon pole, crossed nucleon pole, pion in "
    <<"flight, contact term; spin-1/2 resonances N(1440), N(1535); "
    <<"spin-3/2 resonances $\\Delta$(1232), N(1520). \n\n"
    <<"Parameters: {\\tt RESONANCE} (required: Born, Inclusive, or a list "
    <<"with kf codes), {\\tt BOSON}, {\\tt VECTOR\\_FF}, {\\tt AXIAL\\_FF}, "
    <<"{\\tt PION\\_NN\\_FF}, {\\tt PIPOLE\\_FF}, {\\tt PIPOLE\\_FF\\_ARG}, "
    <<"{\\tt RESONANCE\\_LINESHAPE}, {\\tt RESONANCE\\_CROSSING}, "
    <<"{\\tt RESONANCE\\_LAMBDA\\_<kf>}, {\\tt RESONANCE\\_VSIGN\\_<kf>}; "
    <<"spin 3/2: {\\tt RESONANCE\\_AXIAL\\_FF\\_<kf>}, "
    <<"{\\tt RESONANCE\\_LINESHAPE\\_<kf>}, {\\tt RESONANCE\\_WIDTH\\_<kf>}, "
    <<"{\\tt hR\\_<kf>}. \n"
    <<"The nucleon beam needs {\\tt PDF\\_SET: Intact}. \n"
    <<std::endl;
}
