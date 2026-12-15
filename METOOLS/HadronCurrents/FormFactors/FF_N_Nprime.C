#include "METOOLS/HadronCurrents/FormFactors/FF_N_Nprime.H"
#include "METOOLS/HadronCurrents/Tools.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "MODEL/Main/Model_Base.H"
#include <fstream>
#include <string>

using namespace METOOLS;
using namespace ATOOLS; 
using namespace std;

// write the F1prime/F2prime tables (FF_N_Nprime_*.dat) at construction
static const bool s_writeFFtables = false;

FF_N_Nprime::FF_N_Nprime(const FF_Parameters & params) :
  FormFactor_Base(params), m_vertex(FF_I12_I12_vertex::unknown)
{
  if      (m_name=="F1prime") m_fftype = FFtype::F1prime;
  else if (m_name=="F2prime") m_fftype = FFtype::F2prime;
  else if (m_name=="FAprime") m_fftype = FFtype::FAprime;
  else if (m_name=="FPprime") m_fftype = FFtype::FPprime;
  else THROW(fatal_error,"FF_N_Nprime has no form factor '"+m_name+"'; use "
             "F1prime, F2prime, FAprime or FPprime.");
  ValidateModel();

  GeneralModel empty;
  const GeneralModel & md = p_model ? *p_model : empty;
  FixMode(md);
  m_N  = m_masses[m_pi[1]];
  m_R  = m_masses[m_pi[0]];
  m_mpi = Flavour(kf_pi).HadMass();
  m_s2  = std::abs(MODEL::s_model->ComplexConstant(string("csin2_thetaW")));
  m_FA0 = 2.*md("fpi",Tools::fpi)/sqrt(2.)*md("gpiNR",0.)/(m_R+m_N);
  m_MA  = md("MA_R",1.05); // default from Lalakulich

  // p_model dangles once the owning current's setup returns, as in FF_P_X.
  p_model = NULL;
  msg_Tracking()<<"### FF_N_Nprime '"<<m_name<<"': model "<<m_ffmodel
                <<", F(0) = "<<FF_Assigner(0.)<<", F(1 GeV^2) = "<<FF_Assigner(1.)<<"\n";
  
  if (s_writeFFtables) CreateF1F2Histogram();
}

int FF_N_Nprime::DefaultModel(const kf_code kf, const bool axial)
{
  switch (kf)
  {
  // N(1440) 1/2+
  case kf_N_1440:
  case kf_N_1440_plus:
    return int(axial ? Model::PCAC_Dipole : Model::MAID2009_1440);
  // N(1535) 1/2-
  case kf_N_1535:
  case kf_N_1535_plus:
    return int(axial ? Model::PCAC_Dipole : Model::MAID2009_1535);
  default:
    THROW(fatal_error, "FF_N_Nprime: no default " + string(axial ? "axial" : "vector") +
                           " form factor model for " + ToString(Flavour(kf)) + "; add a case to "
                                                                               "FF_N_Nprime::DefaultModel.");
  }
}

void FF_N_Nprime::FixMode(const GeneralModel & md)
{
  // m_pi = [resonance, nucleon]; as FF_N_N, the boson must match the charges
  const Flavour R(m_flavs[m_pi[0]]), N(m_flavs[m_pi[1]]);
  const kf_code kfN(N.Kfcode());
  const Isospin_Multiplet * M(Isospin_Find(R.Kfcode()));
  if ((kfN!=kf_p_plus && kfN!=kf_n) || !M || M->twoI!=1 || R.IntSpin()!=1)
    THROW(fatal_error,
          "FF_N_Nprime: unsupported nucleon-to-resonance transition "
          "for the supplied particle legs.");
  m_pos = M->pos;
  const bool cc(R.IntCharge()!=N.IntCharge());
  const int  boson(std::abs(int(md("BOSON", cc ? 24. : 22.))));
  m_vertex = Vertex_I12_I12(boson,N,R);
  if (m_vertex==FF_I12_I12_vertex::unknown)
    THROW(fatal_error,"FF_N_Nprime: BOSON "+std::to_string(boson)+
          " does not match the nucleon and resonance legs.");
}

double FF_N_Nprime::Axial(const double & Q2) const
{
  // Q^2 shape of Lalakulich, Paschos, Piranishvili, Eqs. (IV.30), (IV.34)
  const double shape(std::pow(1.+Q2/sqr(m_MA),-2)/(1.+Q2/(3.*sqr(m_MA))));
  switch (GetModel()) {
    case Model::Point:       return m_FA0;
    case Model::PCAC_Dipole: return m_FA0*shape;
    case Model::LPP2006_Axial: return (m_pos ? 0.51 : 0.21)*shape;
    default:                 return 0.;
  }
}

////////////////////////////////////////////////////////////////////////////
// Vector models. 1440
////////////////////////////////////////////////////////////////////////////

void FF_N_Nprime::MAID2009_1440_p(const double & Q2,double & F1,double & F2) const
{
  // Add ref

  const double x(Q2/1); //x = Q^2/(1 GEV^2)
  const double alpha(MODEL::s_model->ScalarConstant("alpha_QED"));
  const double Qp2(sqr(m_R+m_N)+Q2);
  const double Qm2(sqr(m_R - m_N)+Q2);
  const double k((sqrt(Qm2 * Qp2)/(2*m_R)));
  const double K((sqr(m_R)-sqr(m_N))/(2*m_R));
  const double tau(Q2/sqr(m_R + m_N));
  const double R(sqrt((M_PI*alpha*Qm2)/(m_R*m_N*K)));
  const double D((m_R + m_N)*k/(sqrt(2)*Q2));

  const double A(-61.4e-3 *(1.0 + 0.871*x - 3.52*sqr(x) - 0.158*std::pow(x, 4)) * std::exp(-1.36*x));
  const double S(4.2e-3 *(1.0 + 40.0*x + 1.5*std::pow(x, 4)) * std::exp(-1.75*x));

  const double s(S/(R*D));
  const double a(A/R);
  
  F1 = (s+tau*a)/(1.+tau);
  F2 = (a-s)/(1.+tau);
}


void FF_N_Nprime::MAID2009_1440_n(const double & Q2,double & F1,double & F2) const
{
  // add ref

  const double x(Q2/1); //x = Q^2/(1 GEV^2)
  const double alpha(MODEL::s_model->ScalarConstant("alpha_QED"));
  const double Qp2(sqr(m_R+m_N)+Q2);
  const double Qm2(sqr(m_R - m_N)+Q2);
  const double k((sqrt(Qm2 * Qp2)/(2*m_R)));
  const double K((sqr(m_R)-sqr(m_N))/(2*m_R));
  const double tau(Q2/sqr(m_R + m_N));
  const double R(sqrt((M_PI*alpha*Qm2)/(m_R*m_N*K)));
  const double D((m_R + m_N)*k/(sqrt(2)*Q2));

  const double A(54.1e-3 *(1.0 + 0.95*x) * std::exp(-1.77*x));
  const double S(-41.5e-3 *(1.0 + 2.98*x) * std::exp(-1.55*x));

  const double s(S/(R*D));
  const double a(A/R);
  
  F1 = (s+tau*a)/(1.+tau);
  F2 = (a-s)/(1.+tau);
}



////////////////////////////////////////////////////////////////////////////
// Vector models. 1535
////////////////////////////////////////////////////////////////////////////

void FF_N_Nprime::MAID2009_1535_p(const double & Q2,double & F1,double & F2) const
{
  // Add ref

  const double x(Q2/1); //x = Q^2/(1 GEV^2)
  const double alpha(MODEL::s_model->ScalarConstant("alpha_QED"));
  const double e(sqrt(4*M_PI*alpha));
  const double Qp2(sqr(m_R+m_N)+Q2);
  const double Qm2(sqr(m_R-m_N)+Q2);
  const double k((sqrt(Qm2 * Qp2)/(2*m_R)));
  const double d((m_R-m_N)/(m_R+m_N));
  const double b(e*sqrt(Qp2/(8*m_N*(sqr(m_R)-sqr(m_N)))));
  const double tau(Q2/sqr(m_R + m_N));
  const double D((m_R + m_N)*sqrt(2)*k/Q2);

  const double A(66.4e-3 *(1.0 + 1.608*x) * std::exp(-0.7*x));
  const double S(-2.0e-3 *(1.0 + 23.9*x) * std::exp(-0.81*x));

  const double s(S/(b*D));
  const double a(-A/(2*b));
  
  F1 = (d*s+tau*a)/(sqr(d)+tau);
  F2 = (d*a-s)/(sqr(d)+tau);
}


void FF_N_Nprime::MAID2009_1535_n(const double & Q2,double & F1,double & F2) const
{
  // add ref

  const double x(Q2/1); //x = Q^2/(1 GEV^2)
  const double alpha(MODEL::s_model->ScalarConstant("alpha_QED"));
  const double e(sqrt(4*M_PI*alpha));
  const double Qp2(sqr(m_R+m_N)+Q2);
  const double Qm2(sqr(m_R-m_N)+Q2);
  const double k((sqrt(Qm2 * Qp2)/(2*m_R)));
  const double d((m_R-m_N)/(m_R+m_N));
  const double b(e*sqrt(Qp2/(8*m_N*(sqr(m_R)-sqr(m_N)))));
  const double tau(Q2/sqr(m_R + m_N));
  const double D((m_R + m_N)*sqrt(2)*k/Q2);

  const double A(-50.7e-3 *(1.0 + 4.75*x) * std::exp(-1.69*x));
  const double S(28.5e-3 *(1.0 + 0.36*x) * std::exp(-1.55*x));

  const double s(S/(b*D));
  const double a(-A/(2*b));
  
  F1 = (d*s+tau*a)/(sqr(d)+tau);
  F2 = (d*a-s)/(sqr(d)+tau);
}


////////////////////////////////////////////////////////////////////////////
// Vector models. LPP2006, p -> R+ (F^n = -F^p), rotated basis
////////////////////////////////////////////////////////////////////////////

void FF_N_Nprime::LPP2006_p(const double & Q2,double & F1,double & F2,const bool pos) const
{
  // Lalakulich, Paschos, Piranishvili, PRD 74 (2006) 014009,
  // arXiv:hep-ph/0602210, Eqs. (IV.21), (IV.31); pos: N(1440), else N(1535),
  // whose g2 sign is already flipped to our rotated basis.
  const double MV2(sqr(0.84)), DV(sqr(1.+Q2/MV2)), L(std::log(1.+Q2));
  double g1, g2;
  if (pos) {
    g1 = 2.3/(DV*(1.+Q2/(4.3*MV2)));
    g2 = -0.76*(1.-2.8*L)/DV;
  }
  else {
    g1 = 2.0*(1.+7.2*L)/(DV*(1.+Q2/(1.2*MV2)));
    g2 = -0.84*(1.+0.11*L)/DV;
  }
  F1 = Q2/sqr(m_N+m_R)*g1;
  F2 = g2;
}


////////////////////////////////////////////////////////////////////////////
// Model switches: the only place a new model number is wired in.
////////////////////////////////////////////////////////////////////////////
void FF_N_Nprime::Vector(const double & Q2,double & F1primep,double & F2primep,
                    double & F1primen,double & F2primen) const
{
  F1primep = F2primep = F1primen = F2primen = 0.;
  switch (GetModel()) {
    case Model::Point: F1primep = 1.; return;
    case Model::MAID2009_1440: MAID2009_1440_p(Q2,F1primep,F2primep); MAID2009_1440_n(Q2,F1primen,F2primen); return;
    case Model::MAID2009_1535: MAID2009_1535_p(Q2,F1primep,F2primep); MAID2009_1535_n(Q2,F1primen,F2primen);
      // MAID is unrotated: F2 -> -F2 for the 1/2- rotated basis
      F2primep = -F2primep; F2primen = -F2primen; return;
    case Model::LPP2006_1440:
    case Model::LPP2006_1535:
      LPP2006_p(Q2,F1primep,F2primep,GetModel()==Model::LPP2006_1440);
      F1primen = -F1primep; F2primen = -F2primep; return;
    default: return;
  }
}



////////////////////////////////////////////////////////////////////////////
// Boson combinations: this should be the same for any form factor models
////////////////////////////////////////////////////////////////////////////
double FF_N_Nprime::FF_Assigner(const double & Q2) const
{
  // axial
  if (m_fftype==FFtype::FAprime || m_fftype==FFtype::FPprime) {
    const double FA(Isospin_I12_I12(m_vertex,Axial(Q2),0.,m_s2,true));
    return m_fftype==FFtype::FAprime ? FA :
      (m_R+m_N)*((m_pos ? m_R : -m_R)+m_N)/(Q2+sqr(m_mpi))*FA;
  }
  // vector
  double F1primep, F2primep, F1primen, F2primen;
  Vector(Q2,F1primep, F2primep, F1primen, F2primen);
  const double Fp(m_fftype==FFtype::F1prime ? F1primep : F2primep), Fn(m_fftype==FFtype::F1prime ? F1primen : F2primen);
  // I 1/2 -> 1/2 boson combination, shared with FF_N_Delta (Isospin.H)
  return Isospin_I12_I12(m_vertex,Fp,Fn,m_s2);
}


// histogram


void FF_N_Nprime::CreateF1F2Histogram() const
{
  if (m_fftype==FFtype::FAprime || m_fftype==FFtype::FPprime) return;
  const int nBins = 1000;
  const double Q2Min = 1.0e-4;
  const double Q2Max = 2.0;

  const char* modelName = "Unknown";

  switch (GetModel()) {
    case Model::Point:    modelName = "Point"; break;
    case Model::MAID2009_1440: modelName = "MAID2009_1440"; break;
    case Model::MAID2009_1535: modelName = "MAID2009_1535"; break;
    case Model::LPP2006_1440:  modelName = "LPP2006_1440"; break;
    case Model::LPP2006_1535:  modelName = "LPP2006_1535"; break;
    default:
      msg_Error() << "FF_N_Nprime: No histogram implementation for model "
                  << m_ffmodel << std::endl;
      return;
  }

  const int resonanceCode = static_cast<int>(std::round(m_R * 1000.0));

  const std::string prefix =
      std::string("Results/FF_N_Nprime_")
      + std::to_string(resonanceCode) + "_"
      + modelName;

  std::ofstream protonFile(prefix + "_proton.dat");
  std::ofstream neutronFile(prefix + "_neutron.dat");

  if (!protonFile || !neutronFile) {
    msg_Error() << "FF_N_Nprime: Could not create histogram files. "
                << "Check that Results exists." << std::endl;
    return;
  }

  // A1/2, S1/2 use the 1/2+ relations (MAID2009_1440_p); not valid for N(1535)
  protonFile << "# Q2_GeV2 F1primep F2primep A1/2 S1/2\n";
  neutronFile << "# Q2_GeV2 F1primen F2primen A1/2 S1/2\n";

  const double alpha = MODEL::s_model->ScalarConstant("alpha_QED");
  const double K = (sqr(m_R) - sqr(m_N)) / (2.0 * m_R);

  for (int i = 0; i <= nBins; ++i) {
    const double Q2 = Q2Min + (Q2Max - Q2Min) * i / nBins;

    double F1p, F2p, F1n, F2n;
    Vector(Q2, F1p, F2p, F1n, F2n);

    const double Qp2(sqr(m_R+m_N)+Q2);
    const double Qm2(sqr(m_R - m_N)+Q2);
    const double k((sqrt(Qm2 * Qp2)/(2*m_R)));
    const double tau(Q2/sqr(m_R + m_N));
    const double R(sqrt((M_PI*alpha*Qm2)/(m_R*m_N*K)));
    const double D((m_R + m_N)*k/(sqrt(2)*Q2));

    const double A1p = R * (F1p + F2p);
    const double S1p = R * D * (F1p - tau*F2p);

    const double A1n = R * (F1n + F2n);
    const double S1n = R * D * (F1n - tau*F2n);

    protonFile << Q2 << " " << F1p << " " << F2p << " "
               << A1p << " " << S1p << "\n";

    neutronFile << Q2 << " " << F1n << " " << F2n << " "
                << A1n << " " << S1n << "\n";
  }

  msg_Info() << "FF_N_Nprime: Form-factor and helicity-amplitude "
             << "files written for model " << modelName << std::endl;
}





Complex FF_N_Nprime::operator()(const ATOOLS::Vec4D_Vector& moms)
{
  const Vec4D q(moms[m_pi[0]]-moms[m_pi[1]]);
  return Complex(FF_Assigner(-q.Abs2()),0.);
}

DECLARE_FF_GETTER(FF_N_Nprime,"FF_N_Nprime")

FormFactor_Base * ATOOLS::Getter<FormFactor_Base,FF_Parameters,FF_N_Nprime>::
operator()(const METOOLS::FF_Parameters &params) const
{
  if (params.m_pi.size()!=2) return NULL;
  return new FF_N_Nprime(params);
}









