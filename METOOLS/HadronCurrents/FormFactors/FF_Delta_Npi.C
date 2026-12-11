#include "METOOLS/HadronCurrents/FormFactors/FF_Delta_Npi.H"
#include "METOOLS/HadronCurrents/Tools.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"

using namespace METOOLS;
using namespace ATOOLS;
using namespace std;

FF_Delta_Npi::FF_Delta_Npi(const FF_Parameters & params) :
  FormFactor_Base(params), m_coupling(0.)
{
  if (m_name!="FpiNR")
    THROW(fatal_error,"FF_Delta_Npi has no form factor '"+m_name+"'; use FpiNR.");
  ValidateModel();
  GeneralModel empty;
  const GeneralModel & md = p_model ? *p_model : empty;
  const double mR(m_masses[m_pi[0]]), fpi(md("fpi",Tools::fpi)/sqrt(2.));
  // TODO: GTR relation and functiona form. implementation_res.tex gives F_piNDelta(-m_pi^2)
  // ~ 1.04 from the C5A(Q^2)/Goldberger-Treiman ratio; main.tex uses 1,
  // since h_D is fixed from the width at this point. F_piNR = 1 here, and
  // the pion is on shell, so no x dependence is applied.
  if (GetModel()==Model::Point) m_coupling = md("hR",0.)/(fpi*mR);
  p_model = NULL;
  msg_Tracking()<<"### FF_Delta_Npi '"<<m_name<<"': "<<m_flavs[m_pi[0]]
                <<" -> "<<m_flavs[m_pi[1]]<<" pi, h/(f_pi m_R) = "<<m_coupling<<"\n" ;
  msg_Out() << "NOTE: this is only valid for on-shell pions rn. need to implement a choice for off-shell pions for 2 pion prod. \n";
}

double FF_Delta_Npi::FF_Assigner(const double & x) const
{
  return m_coupling;
}

Complex FF_Delta_Npi::operator()(const ATOOLS::Vec4D_Vector& moms)
{
  return Complex(m_coupling,0.);
}

DECLARE_FF_GETTER(FF_Delta_Npi,"FF_Delta_Npi")

FormFactor_Base * ATOOLS::Getter<FormFactor_Base,FF_Parameters,FF_Delta_Npi>::
operator()(const METOOLS::FF_Parameters &params) const
{
  if (params.m_pi.size()!=2) return NULL;
  return new FF_Delta_Npi(params);
}
