#include "METOOLS/HadronCurrents/FormFactors/FF_N_Delta.H"
#include "METOOLS/HadronCurrents/Tools.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/MyStrStream.H"
#include "MODEL/Main/Model_Base.H"
#include <string>

using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

FF_N_Delta::FF_N_Delta(const FF_Parameters & params) :
  FormFactor_Base(params), m_v12(FF_I12_I12_vertex::unknown),
  m_v32(FF_I12_I32_vertex::unknown),
  m_G1p0(0.), m_G2p0(0.), m_G1n0(0.), m_G2n0(0.)
{
  if      (m_name=="G1") m_fftype = FFtype::G1;
  else if (m_name=="G2") m_fftype = FFtype::G2;
  else if (m_name=="FA") m_fftype = FFtype::FA;
  else THROW(fatal_error,"FF_N_Delta has no form factor '"+m_name+"'; use "
             "G1, G2 or FA.");
  ValidateModel();

  GeneralModel empty;
  const GeneralModel & md = p_model ? *p_model : empty;
  m_N   = m_masses[m_pi[1]];
  m_R   = m_masses[m_pi[0]];
  m_s2  = std::abs(MODEL::s_model->ComplexConstant(string("csin2_thetaW")));
  FixMode(md);
  m_MV2 = md("MV2",0.71);
  m_MA  = md("MA_D",1.05);
  // vector couplings at Q^2 = 0, p -> R+ and n -> R0; G2 -> -G2 converts
  // the main.tex numbers (eps^{0123} = -1) to eps^{0123} = +1 (see .H)
  switch (GetModel()) {
    case Model::Point:
    case Model::Dipole_Delta:
      m_G1p0 = m_G1n0 = md("G1_0",Tools::G1D);
      m_G2p0 = m_G2n0 = -md("G2_0",Tools::G2D);
      break;
    case Model::PDG_1520: PDG_1520(md); break;
    default: break;
  }
  // isovector axial coupling at Q^2 = 0; Isospin_I12_I32 adds sqrt(2/3) for I = 3/2
  const double h(md("hR",0.));
  switch (GetModel()) {
    case Model::Point:     m_FA0 = md("FA_0",m_twoI==3 ? h : 2.*h); break;
    case Model::PL_C5A:    m_FA0 = m_twoI==3 ? h : 2.*h; break;
    case Model::Fixed_C5A: m_FA0 = md("C5A_0",1.2)/(m_twoI==3 ? sqrt(2./3.) : 1.); break;
    default:               m_FA0 = 0.;
  }

  // p_model dangles once the owning current's setup returns, as in FF_P_X.
  p_model = NULL;
  msg_Tracking()<<"### FF_N_Delta '"<<m_name<<"': "<<m_flavs[m_pi[1]]<<" -> "
                <<m_flavs[m_pi[0]]<<", 2I = "<<m_twoI<<", model "<<m_ffmodel
                <<", F(0) = "<<FF_Assigner(0.)<<", F(1 GeV^2) = "<<FF_Assigner(1.);
  if (m_fftype==FFtype::FA)
    msg_Tracking()<<", C5A(0) = "<<(m_twoI==3 ? sqrt(2./3.)*m_FA0 : m_FA0);
  msg_Tracking()<<"\n";
}

int FF_N_Delta::DefaultModel(const kf_code kf,const bool axial)
{
  switch (kf) {
    // Delta(1232) 3/2+
    case kf_Delta_1232_minus:
    case kf_Delta_1232:
    case kf_Delta_1232_plus:
    case kf_Delta_1232_plus_plus:
      return int(axial ? Model::PL_C5A : Model::Dipole_Delta);
    // N(1520) 3/2-
    case kf_N_1520:
    case kf_N_1520_plus:
      return int(axial ? Model::PL_C5A : Model::PDG_1520);
    default:
      THROW(fatal_error,"FF_N_Delta: no default "+string(axial ? "axial" : "vector")+
            " form factor model for "+ToString(Flavour(kf))+"; add a case to "
            "FF_N_Delta::DefaultModel.");
  }
}

void FF_N_Delta::FixMode(const GeneralModel & md)
{
  // m_pi = [resonance, nucleon]; 2I and parity from Isospin.H
  const Flavour R(m_flavs[m_pi[0]]), N(m_flavs[m_pi[1]]);
  const kf_code kfN(N.Kfcode());
  const Isospin_Multiplet * M(Isospin_Find(R.Kfcode()));
  if ((kfN!=kf_p_plus && kfN!=kf_n) || !M || R.IntSpin()!=3)
    THROW(fatal_error,"FF_N_Delta: needs a nucleon and an implemented spin-3/2 "
          "resonance leg, got "+ToString(N)+" -> "+ToString(R)+".");
  m_twoI = M->twoI;
  m_pos  = M->pos;
  const bool cc(R.IntCharge()!=N.IntCharge());
  const int  boson(std::abs(int(md("BOSON", cc ? 24. : 22.))));
  // the reversed vertex (R -> N) has the same real CGC
  bool known;
  if (m_twoI==3) {
    m_v32 = Vertex_I12_I32(boson,N,R);
    known = m_v32!=FF_I12_I32_vertex::unknown;
  }
  else {
    m_v12 = Vertex_I12_I12(boson,N,R);
    known = m_v12!=FF_I12_I12_vertex::unknown;
  }
  if (!known)
    THROW(fatal_error,"FF_N_Delta: BOSON "+std::to_string(boson)+
          " does not match the legs "+ToString(N)+" -> "+ToString(R)+".");
}

void FF_N_Delta::PDG_1520(const GeneralModel & md)
{
  // G1, G2 (p and n) of an I = 1/2, J = 3/2 resonance from its photon decay
  // amplitudes, PDG 2024 Breit-Wigner estimates for N(1520) as defaults
  // (S. Navas et al., PRD 110 (2024) 030001, N(1520) listing, GeV^-1/2).
  // With the vertex of FF_N_Delta.H (eps^{0123} = +1, photon factor
  // e C_V G), in the resonance rest frame (k = (m_R^2 - m_N^2)/(2 m_R),
  // xi = (m_R - m_N)/(m_R + m_N)), helicity amplitudes A = M/sqrt(8 k m_N m_R)
  // (from Gamma(R -> N gamma) = k^2/pi 2m_N/((2J+1) m_R) (|A1/2|^2+|A3/2|^2)):
  //   3/2+:  A3/2 = K (-G1 + xi G2),  A1/2 = K (-G1 - xi G2)/sqrt3
  //   3/2-:  A3/2 = K ( G2 - xi G1),  A1/2 = K ( G2 + xi G1)/sqrt3
  //   K = 3 e m_R k / (2 m_N sqrt(8 k m_N m_R)).
  // (3/2+ with G2 -> -G2 reproduces the main.tex Delta: E2/M1 = -2.45%,
  // |A3/2| = 0.25 GeV^-1/2 for G1 = 3.07, G2 = 1.22, times sqrt(2/3).)
  // The overall sign relative to the pi N R coupling is RESONANCE_VSIGN.
  if (m_twoI!=1)
    THROW(fatal_error,"FF_N_Delta: PDG_1520 is for I = 1/2 resonances.");
  const double alpha(MODEL::s_model->ScalarConstant("alpha_QED"));
  const double e(sqrt(4.*M_PI*alpha)), r3(sqrt(3.));
  const double k((sqr(m_R)-sqr(m_N))/(2.*m_R)), xi((m_R-m_N)/(m_R+m_N));
  const double K(3.*e*m_R*k/(2.*m_N*sqrt(8.*k*m_N*m_R)));
  const double A12[2] = { md("A12_p",-0.025), md("A12_n",-0.050) };
  const double A32[2] = { md("A32_p", 0.140), md("A32_n",-0.115) };
  double G1[2], G2[2];
  for (size_t i(0);i<2;++i) {
    if (m_pos) {
      G1[i] = -(A32[i]+r3*A12[i])/(2.*K);
      G2[i] =  (A32[i]-r3*A12[i])/(2.*K*xi);
    }
    else {
      G1[i] =  (r3*A12[i]-A32[i])/(2.*K*xi);
      G2[i] =  (A32[i]+r3*A12[i])/(2.*K);
    }
  }
  m_G1p0 = G1[0]; m_G2p0 = G2[0]; m_G1n0 = G1[1]; m_G2n0 = G2[1];
  msg_Tracking()<<"### FF_N_Delta: "<<m_flavs[m_pi[0]]<<" from A1/2, A3/2: "
                <<"G1p = "<<m_G1p0<<", G2p = "<<m_G2p0<<", G1n = "<<m_G1n0
                <<", G2n = "<<m_G2n0<<"\n";
}

double FF_N_Delta::Axial(const double & Q2) const
{
  // Paschos-Lalakulich shape, main.tex Eq. (C5Ashape)
  const double shape(std::pow(1.+Q2/sqr(m_MA),-2)/(1.+Q2/(3.*sqr(m_MA))));
  switch (GetModel()) {
    case Model::Point:     return m_FA0;
    case Model::PL_C5A:
    case Model::Fixed_C5A: return m_FA0*shape;
    default:               return 0.;
  }
}

void FF_N_Delta::Vector(const double & Q2,double & G1p,double & G2p,
                        double & G1n,double & G2n) const
{
  // CVC dipole, main.tex Eq. (FVND)
  double FV(0.);
  switch (GetModel()) {
    case Model::Point:        FV = 1.; break;
    case Model::Dipole_Delta:
    case Model::PDG_1520:     FV = 1./(sqr(1.+Q2/m_MV2)*(1.+Q2/(4.*m_MV2))); break;
    default:                  FV = 0.;
  }
  G1p = m_G1p0*FV; G2p = m_G2p0*FV; G1n = m_G1n0*FV; G2n = m_G2n0*FV;
}

double FF_N_Delta::FF_Assigner(const double & Q2) const
{
  if (m_fftype==FFtype::FA)
    return m_twoI==3 ? Isospin_I12_I32(m_v32,Axial(Q2),m_s2,true) :
                       Isospin_I12_I12(m_v12,Axial(Q2),0.,m_s2,true);
  double G1p, G2p, G1n, G2n;
  Vector(Q2,G1p,G2p,G1n,G2n);
  const bool g1(m_fftype==FFtype::G1);
  // I = 3/2: isovector only, G^p = G^n
  return m_twoI==3 ? Isospin_I12_I32(m_v32,g1 ? G1p : G2p,m_s2) :
                     Isospin_I12_I12(m_v12,g1 ? G1p : G2p,g1 ? G1n : G2n,m_s2);
}

Complex FF_N_Delta::operator()(const ATOOLS::Vec4D_Vector& moms)
{
  const Vec4D q(moms[m_pi[0]]-moms[m_pi[1]]);
  return Complex(FF_Assigner(-q.Abs2()),0.);
}

DECLARE_FF_GETTER(FF_N_Delta,"FF_N_Delta")

FormFactor_Base * ATOOLS::Getter<FormFactor_Base,FF_Parameters,FF_N_Delta>::
operator()(const METOOLS::FF_Parameters &params) const
{
  if (params.m_pi.size()!=2) return NULL;
  return new FF_N_Delta(params);
}
