#include "PHASIC++/Process/External_ME_Args.H"
#include "PHASIC++/Channels/Rambo.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Run_Parameter.H"
#include "ATOOLS/Org/Exception.H"
#include "ATOOLS/Org/Message.H"
#include "MODEL/Main/Model_Base.H"
#include "MODEL/Main/Running_AlphaS.H"

#include "EXTRA_XS/Main/ME2_Base.H"

#include <map>
#include <string>
#include <vector>

using namespace EXTRAXS;
using namespace MODEL;
using namespace ATOOLS;
using namespace PHASIC;
using namespace std;


/*
   Instanton production I -> partons for the incoming channels gg, qg, qq'
   and qqbar, with q restricted to the light flavours u, d, s.

   Two alternative sets of partonic cross sections are available, selected by
   INSTANTON_MODEL = 1 or 2, corresponding to the two models for the running
   coupling below 1.5 GeV.  For each model there is one table per channel,
   with rows
      sqrt(s') [GeV], sigma [pb], <1/rho> [GeV], alpha_s(<1/rho>), <n_g>,
      P(c cbar), P(b bbar).
   Tables can be supplied in the run card under the tags
      INSTANTON_XSECS_GG, INSTANTON_XSECS_QG, INSTANTON_XSECS_QQ,
      INSTANTON_XSECS_QQBAR,
   each a matrix of rows with the seven entries above; they replace the
   built-in tables of the selected model.  The built-in qqbar table is the qq
   table.

   The final state contains, for each of u, d, s, one quark and one antiquark,
   except for those removed by crossing the incoming quarks into the initial
   state.  Charm and bottom pairs appear only in the final state, with the
   tabulated probabilities; incoming heavy quarks are vetoed.
*/

namespace EXTRAXS {
  struct instantonChannel {
    enum code {
      gg    = 0,
      qg    = 1,
      qq    = 2,
      qqbar = 3,
      none  = 4
    };
  };

  struct instantonScale {
    enum code {
      rho           = 1,
      Ehat          = 2,
      Ehat_by_sqrtN = 3
    };
  };

  struct xsec_data {
    double m_Ehat, m_sigmahat, m_invrho, m_alphaS, m_Ngluons, m_Pcc, m_Pbb;
  };


  /*!
    Light quarks (u, d, s) are the only quarks allowed in the initial state.
  */
  bool IsLightQuark(const Flavour & flav) {
    return flav.IsQuark() && flav.Kfcode()<=3;
  }


  /*!
    Maps the two incoming partons onto a channel.  Two identical incoming
    quarks (or antiquarks) have no instanton contribution, and neither have
    incoming heavy quarks; both return none.
  */
  instantonChannel::code InstantonChannel(const Flavour & a, const Flavour & b) {
    if (a.IsGluon() && b.IsGluon()) return instantonChannel::gg;
    if (a.IsGluon()) return IsLightQuark(b) ? instantonChannel::qg : instantonChannel::none;
    if (b.IsGluon()) return IsLightQuark(a) ? instantonChannel::qg : instantonChannel::none;
    if (!IsLightQuark(a) || !IsLightQuark(b)) return instantonChannel::none;
    if (a==b.Bar()) return instantonChannel::qqbar;
    if (a==b)       return instantonChannel::none;
    return instantonChannel::qq;
  }


  class Data_Table {
  private:
    std::string                 m_name;
    std::map<double, xsec_data> m_data;
    xsec_data                   m_current;
    double                      m_Ehatmin, m_Ehatmax;
  public:
    Data_Table();
    void SetName(const std::string & name) { m_name = name; }
    void Add(const double & E, const double & sigma, const double & invrho,
	     const double & alphaS, const double & Ngluons,
	     const double & Pcc, const double & Pbb);
    bool ReadTable(const std::string & tag);
    void Finalise();
    bool Interpolate(const double & E);
    void Output() const;
    bool Empty() const { return m_data.empty(); }
    size_t Size() const { return m_data.size(); }
    double Energy(const size_t & i) const;
    const std::string & Name()     const { return m_name; }
    const double & Ehatmin()  const { return m_Ehatmin; }
    const double & Ehatmax()  const { return m_Ehatmax; }
    const double & InvRho()   const { return m_current.m_invrho; }
    const double & AlphaS()   const { return m_current.m_alphaS; }
    const double & Ngluons()  const { return m_current.m_Ngluons; }
    const double & Sigmahat() const { return m_current.m_sigmahat; }
    const double & Pcc()      const { return m_current.m_Pcc; }
    const double & Pbb()      const { return m_current.m_Pbb; }
  };


  /*!
    Empty table; it is filled through Add or ReadTable and must be
    finalised before use.
  */
  Data_Table::Data_Table() {
    m_current = xsec_data{ 0., 0., 0., 0., 0., 0., 0. };
    m_Ehatmin = m_Ehatmax = 0.;
  }


  /*!
    Adds one row, with the cross section in pb.
  */
  void Data_Table::Add(const double & E, const double & sigma, const double & invrho,
		       const double & alphaS, const double & Ngluons,
		       const double & Pcc, const double & Pbb) {
    m_data[E] = xsec_data{ E, sigma, invrho, alphaS, Ngluons, Pcc, Pbb };
  }


  /*!
    Reads the table from the run card under the given tag.  Each row needs the
    seven entries (sqrt(s') [GeV], sigma [pb], 1/rho [GeV], alpha_s, <n_g>,
    P(c cbar), P(b bbar)).  Returns false if the tag is absent or badly
    formatted, leaving the table unchanged.
  */
  bool Data_Table::ReadTable(const std::string & tag) {
    Settings& s = Settings::GetMainSettings();
    s.DeclareMatrixSettingsWithEmptyDefault({ tag });
    const auto allxs = s[tag].GetMatrix<double>();
    if (allxs.empty()) return false;
    std::map<double, xsec_data> data;
    for (const auto & xs : allxs) {
      if (xs.size()!=7) {
	msg_Error()<<"Error in "<<METHOD<<":\n"
		   <<"   badly formatted entry under tag "<<tag<<",\n"
		   <<"   needs 7 doubles (E, xsec, 1/rho, alphaS, Ngluons, P(cc), P(bb)).\n"
		   <<"   will use the default table instead.\n";
	return false;
      }
      msg_Tracking()<<"   "<<tag<<": xs("<<xs[0]<<") = "<<xs[1]<<" pb.\n";
      data[xs[0]] = xsec_data{ xs[0], xs[1], xs[2], xs[3], xs[4], xs[5], xs[6] };
    }
    m_data = data;
    return true;
  }


  /*!
    Converts the cross sections from pb to 1/GeV^2 and fixes the energy range.
  */
  void Data_Table::Finalise() {
    if (m_data.size()<2)
      THROW(fatal_error,"Instanton table "+m_name+" needs at least two entries.");
    for (auto & entry : m_data) entry.second.m_sigmahat /= rpa->Picobarn();
    m_Ehatmin = m_data.begin()->first;
    m_Ehatmax = m_data.rbegin()->first;
  }


  /*!
    Interpolates all quantities to the energy E: the cross section
    logarithmically (linearly if one of the neighbouring values vanishes), all
    other quantities linearly.  Returns false outside the tabulated range.
  */
  bool Data_Table::Interpolate(const double & E) {
    m_current = xsec_data{ E, 0., 0., 0., 0., 0., 0. };
    if (E<m_Ehatmin || E>m_Ehatmax) {
      msg_Debugging()<<METHOD<<" yields false for E = "<<E<<".\n";
      return false;
    }
    std::map<double, xsec_data>::const_iterator upper = m_data.upper_bound(E);
    if (upper==m_data.end()) upper--;
    std::map<double, xsec_data>::const_iterator lower = upper;
    lower--;
    const xsec_data & lo = lower->second;
    const xsec_data & up = upper->second;
    const double x  = (E-lo.m_Ehat)/(up.m_Ehat-lo.m_Ehat);
    const double xb = 1.-x;
    if (lo.m_sigmahat>0. && up.m_sigmahat>0.)
      m_current.m_sigmahat = lo.m_sigmahat*pow(up.m_sigmahat/lo.m_sigmahat,x);
    else
      m_current.m_sigmahat = xb*lo.m_sigmahat + x*up.m_sigmahat;
    m_current.m_invrho  = xb*lo.m_invrho  + x*up.m_invrho;
    m_current.m_alphaS  = xb*lo.m_alphaS  + x*up.m_alphaS;
    m_current.m_Ngluons = xb*lo.m_Ngluons + x*up.m_Ngluons;
    m_current.m_Pcc     = xb*lo.m_Pcc     + x*up.m_Pcc;
    m_current.m_Pbb     = xb*lo.m_Pbb     + x*up.m_Pbb;
    return true;
  }


  /*!
    Energy of the i-th table entry.
  */
  double Data_Table::Energy(const size_t & i) const {
    std::map<double, xsec_data>::const_iterator dit = m_data.begin();
    for (size_t j=0;j<i && dit!=m_data.end();j++) dit++;
    return (dit==m_data.end()) ? m_Ehatmax : dit->first;
  }


  /*!
    Prints the table, with cross sections in pb.
  */
  void Data_Table::Output() const {
    msg_Out()<<"Instanton partonic cross sections, channel "<<m_name<<":\n"
	     <<"   with sqrt(s') in ["<<m_Ehatmin<<", "<<m_Ehatmax<<"]\n"
	     <<"--------------------------------------------------------------------\n"
	     <<"E'[GeV]:   sigma[pb]   1/rho[GeV]   alphaS   <Ngluons>   P(cc)   P(bb)\n";
    for (const auto & entry : m_data)
      msg_Out()<<entry.first<<": "
	       <<(entry.second.m_sigmahat*rpa->Picobarn())<<" "
	       <<entry.second.m_invrho<<" "<<entry.second.m_alphaS<<" "
	       <<entry.second.m_Ngluons<<" "
	       <<entry.second.m_Pcc<<" "<<entry.second.m_Pbb<<"\n";
    msg_Out()<<"--------------------------------------------------------------------\n";
  }


  /*!
    Built-in tables of the two models for the gg, qg and qq channels (Tables
    tab:xsec and tab:props of the PRL), rows (sqrt(s') [GeV], sigma [pb],
    1/rho [GeV], alpha_s, <n_g>, P(c cbar), P(b bbar)).  The qq table is also
    used for qqbar.  Quark cross sections are per fixed initial flavour(s).
    For qg and qq, alpha_s is evaluated at the channel's own 1/rho from the gg
    relation between 1/rho and alpha_s, with 1/alpha_s interpolated linearly in
    log(1/rho), and extrapolated from the two largest gg values above them.
  */
  void FillDefaultTable(Data_Table & table, const int & model,
			const instantonChannel::code & channel) {
    static const double gg_model1[][7] = {
      {    5.,   5.17e10, 0.52, 0.350,  5.0, 0.00, 0.00 },
      {    6.,   3.59e10, 0.62, 0.350,  4.9, 0.00, 0.00 },
      {    7.,   2.64e10, 0.72, 0.350,  4.9, 0.00, 0.00 },
      {    8.,   2.04e10, 0.83, 0.350,  4.9, 0.00, 0.00 },
      {    9.,   1.63e10, 0.93, 0.350,  4.9, 0.00, 0.00 },
      {   10.,   1.33e10, 1.03, 0.350,  4.9, 0.01, 0.00 },
      {   11.,   1.11e10, 1.13, 0.350,  4.9, 0.01, 0.00 },
      {   12.,    9.38e9, 1.21, 0.350,  4.9, 0.03, 0.00 },
      {   13.,    7.98e9, 1.29, 0.350,  4.9, 0.05, 0.00 },
      {   14.,    6.68e9, 1.35, 0.350,  5.0, 0.07, 0.00 },
      {   15.,    5.44e9, 1.40, 0.350,  5.2, 0.09, 0.00 },
      {   16.,    4.27e9, 1.45, 0.350,  5.4, 0.12, 0.00 },
      {   17.,    3.23e9, 1.50, 0.345,  5.6, 0.14, 0.00 },
      {   18.,    2.36e9, 1.55, 0.339,  5.8, 0.15, 0.00 },
      {   19.,    1.69e9, 1.61, 0.334,  6.0, 0.17, 0.00 },
      {   20.,    1.20e9, 1.67, 0.329,  6.1, 0.18, 0.00 },
      {   25.,    2.52e8, 1.97, 0.307,  6.6, 0.23, 0.00 },
      {   30.,    6.75e7, 2.26, 0.290,  7.0, 0.28, 0.00 },
      {   40.,    7.86e6, 2.81, 0.268,  7.6, 0.37, 0.00 },
      {   50.,    1.43e6, 3.37, 0.252,  8.1, 0.44, 0.00 },
      {   70.,    1.43e5, 4.43, 0.231,  8.4, 0.56, 0.08 },
      {  100.,    7.58e3, 5.76, 0.215,  9.5, 0.68, 0.17 }
    };
    static const double qg_model1[][7] = {
      {    5.,    4.43e9, 0.57, 0.350,  5.3, 0.00, 0.00 },
      {    6.,    3.10e9, 0.68, 0.350,  5.3, 0.00, 0.00 },
      {    7.,    2.28e9, 0.79, 0.350,  5.3, 0.00, 0.00 },
      {    8.,    1.75e9, 0.90, 0.350,  5.3, 0.00, 0.00 },
      {    9.,    1.39e9, 1.00, 0.350,  5.3, 0.01, 0.00 },
      {   10.,    1.12e9, 1.10, 0.350,  5.3, 0.01, 0.00 },
      {   11.,    9.22e8, 1.19, 0.350,  5.3, 0.02, 0.00 },
      {   12.,    7.62e8, 1.26, 0.350,  5.3, 0.04, 0.00 },
      {   13.,    6.26e8, 1.33, 0.350,  5.4, 0.07, 0.00 },
      {   14.,    5.03e8, 1.39, 0.350,  5.5, 0.09, 0.00 },
      {   15.,    3.90e8, 1.44, 0.350,  5.7, 0.12, 0.00 },
      {   16.,    2.91e8, 1.49, 0.346,  6.0, 0.14, 0.00 },
      {   17.,    2.10e8, 1.53, 0.341,  6.2, 0.16, 0.00 },
      {   18.,    1.47e8, 1.59, 0.336,  6.4, 0.17, 0.00 },
      {   19.,    1.02e8, 1.65, 0.331,  6.6, 0.19, 0.00 },
      {   20.,    7.06e7, 1.71, 0.326,  6.7, 0.20, 0.00 },
      {   25.,    1.33e7, 2.01, 0.304,  7.2, 0.25, 0.00 },
      {   30.,    3.27e6, 2.31, 0.288,  7.6, 0.30, 0.00 },
      {   40.,    3.36e5, 2.88, 0.266,  8.2, 0.39, 0.00 },
      {   50.,    5.61e4, 3.45, 0.250,  8.6, 0.46, 0.00 },
      {   70.,    5.04e3, 4.51, 0.230,  9.0, 0.58, 0.09 },
      {  100.,    2.27e2, 5.88, 0.214,  9.9, 0.70, 0.18 }
    };
    static const double qq_model1[][7] = {
      {    5.,    4.08e8, 0.66, 0.350,  5.8, 0.00, 0.00 },
      {    6.,    2.86e8, 0.77, 0.350,  5.8, 0.00, 0.00 },
      {    7.,    2.10e8, 0.88, 0.350,  5.8, 0.00, 0.00 },
      {    8.,    1.59e8, 0.98, 0.350,  5.7, 0.01, 0.00 },
      {    9.,    1.24e8, 1.08, 0.350,  5.7, 0.01, 0.00 },
      {   10.,    9.75e7, 1.17, 0.350,  5.7, 0.02, 0.00 },
      {   11.,    7.77e7, 1.24, 0.350,  5.7, 0.04, 0.00 },
      {   12.,    6.20e7, 1.31, 0.350,  5.8, 0.06, 0.00 },
      {   13.,    4.87e7, 1.37, 0.350,  5.9, 0.09, 0.00 },
      {   14.,    3.71e7, 1.42, 0.350,  6.1, 0.11, 0.00 },
      {   15.,    2.73e7, 1.47, 0.348,  6.4, 0.14, 0.00 },
      {   16.,    1.94e7, 1.52, 0.343,  6.6, 0.16, 0.00 },
      {   17.,    1.33e7, 1.57, 0.337,  6.8, 0.18, 0.00 },
      {   18.,    8.98e6, 1.63, 0.332,  7.0, 0.19, 0.00 },
      {   19.,    6.01e6, 1.69, 0.327,  7.2, 0.21, 0.00 },
      {   20.,    4.05e6, 1.75, 0.322,  7.3, 0.22, 0.00 },
      {   25.,    6.85e5, 2.06, 0.301,  7.7, 0.27, 0.00 },
      {   30.,    1.55e5, 2.36, 0.285,  8.1, 0.32, 0.00 },
      {   40.,    1.41e4, 2.94, 0.264,  8.7, 0.41, 0.00 },
      {   50.,    2.18e3, 3.53, 0.248,  9.1, 0.49, 0.01 },
      {   70.,    1.75e2, 4.59, 0.229,  9.5, 0.60, 0.10 },
      {  100.,    6.71e0, 6.00, 0.213, 10.4, 0.71, 0.20 }
    };
    static const double gg_model2[][7] = {
      {    5.,   3.53e11, 0.69, 0.541,  2.5, 0.00, 0.00 },
      {    6.,   2.04e11, 0.77, 0.503,  3.0, 0.00, 0.00 },
      {    7.,   1.21e11, 0.84, 0.473,  3.4, 0.00, 0.00 },
      {    8.,   7.38e10, 0.92, 0.449,  3.7, 0.00, 0.00 },
      {    9.,   4.64e10, 0.99, 0.428,  4.0, 0.00, 0.00 },
      {   10.,   3.02e10, 1.07, 0.411,  4.2, 0.01, 0.00 },
      {   11.,   2.05e10, 1.15, 0.396,  4.4, 0.01, 0.00 },
      {   12.,   1.45e10, 1.22, 0.383,  4.6, 0.03, 0.00 },
      {   13.,   1.07e10, 1.29, 0.372,  4.7, 0.05, 0.00 },
      {   14.,    8.02e9, 1.35, 0.363,  4.9, 0.08, 0.00 },
      {   15.,    6.03e9, 1.40, 0.356,  5.1, 0.10, 0.00 },
      {   16.,    4.48e9, 1.45, 0.350,  5.4, 0.12, 0.00 },
      {   17.,    3.26e9, 1.50, 0.344,  5.6, 0.14, 0.00 },
      {   18.,    2.34e9, 1.56, 0.339,  5.8, 0.16, 0.00 },
      {   19.,    1.67e9, 1.61, 0.334,  5.9, 0.17, 0.00 },
      {   20.,    1.19e9, 1.67, 0.329,  6.1, 0.18, 0.00 },
      {   25.,    2.52e8, 1.97, 0.307,  6.6, 0.23, 0.00 },
      {   30.,    6.75e7, 2.26, 0.290,  7.0, 0.28, 0.00 },
      {   40.,    7.86e6, 2.81, 0.268,  7.6, 0.37, 0.00 },
      {   50.,    1.43e6, 3.37, 0.252,  8.1, 0.44, 0.00 },
      {   70.,    1.43e5, 4.43, 0.231,  8.4, 0.56, 0.08 },
      {  100.,    7.58e3, 5.76, 0.215,  9.5, 0.68, 0.17 }
    };
    static const double qg_model2[][7] = {
      {    5.,   5.14e10, 0.71, 0.531,  3.2, 0.00, 0.00 },
      {    6.,   2.60e10, 0.79, 0.494,  3.7, 0.00, 0.00 },
      {    7.,   1.39e10, 0.87, 0.463,  4.0, 0.00, 0.00 },
      {    8.,    7.74e9, 0.95, 0.440,  4.3, 0.00, 0.00 },
      {    9.,    4.51e9, 1.02, 0.421,  4.6, 0.00, 0.00 },
      {   10.,    2.76e9, 1.10, 0.405,  4.8, 0.01, 0.00 },
      {   11.,    1.78e9, 1.18, 0.390,  5.0, 0.02, 0.00 },
      {   12.,    1.20e9, 1.25, 0.378,  5.2, 0.04, 0.00 },
      {   13.,    8.47e8, 1.32, 0.367,  5.3, 0.07, 0.00 },
      {   14.,    6.07e8, 1.38, 0.359,  5.5, 0.10, 0.00 },
      {   15.,    4.35e8, 1.43, 0.352,  5.7, 0.12, 0.00 },
      {   16.,    3.07e8, 1.48, 0.346,  6.0, 0.14, 0.00 },
      {   17.,    2.13e8, 1.53, 0.341,  6.2, 0.16, 0.00 },
      {   18.,    1.47e8, 1.59, 0.336,  6.4, 0.18, 0.00 },
      {   19.,    1.01e8, 1.65, 0.331,  6.5, 0.19, 0.00 },
      {   20.,    6.99e7, 1.71, 0.326,  6.7, 0.20, 0.00 },
      {   25.,    1.33e7, 2.01, 0.304,  7.2, 0.25, 0.00 },
      {   30.,    3.27e6, 2.31, 0.288,  7.6, 0.30, 0.00 },
      {   40.,    3.36e5, 2.88, 0.266,  8.2, 0.39, 0.00 },
      {   50.,    5.61e4, 3.45, 0.250,  8.6, 0.46, 0.00 },
      {   70.,    5.04e3, 4.51, 0.230,  9.0, 0.58, 0.09 },
      {  100.,    2.27e2, 5.88, 0.214,  9.9, 0.70, 0.18 }
    };
    static const double qq_model2[][7] = {
      {    5.,    7.18e9, 0.73, 0.521,  3.9, 0.00, 0.00 },
      {    6.,    3.20e9, 0.82, 0.481,  4.3, 0.00, 0.00 },
      {    7.,    1.53e9, 0.90, 0.455,  4.7, 0.00, 0.00 },
      {    8.,    7.83e8, 0.98, 0.431,  5.0, 0.00, 0.00 },
      {    9.,    4.25e8, 1.06, 0.413,  5.3, 0.01, 0.00 },
      {   10.,    2.46e8, 1.14, 0.398,  5.4, 0.02, 0.00 },
      {   11.,    1.51e8, 1.22, 0.383,  5.6, 0.03, 0.00 },
      {   12.,    9.76e7, 1.29, 0.372,  5.7, 0.06, 0.00 },
      {   13.,    6.55e7, 1.35, 0.363,  5.9, 0.09, 0.00 },
      {   14.,    4.46e7, 1.41, 0.355,  6.1, 0.12, 0.00 },
      {   15.,    3.03e7, 1.46, 0.349,  6.4, 0.14, 0.00 },
      {   16.,    2.04e7, 1.51, 0.343,  6.6, 0.16, 0.00 },
      {   17.,    1.35e7, 1.57, 0.338,  6.8, 0.18, 0.00 },
      {   18.,    8.97e6, 1.63, 0.332,  7.0, 0.20, 0.00 },
      {   19.,    5.98e6, 1.69, 0.327,  7.1, 0.21, 0.00 },
      {   20.,    4.03e6, 1.75, 0.322,  7.2, 0.22, 0.00 },
      {   25.,    6.85e5, 2.06, 0.301,  7.7, 0.27, 0.00 },
      {   30.,    1.55e5, 2.36, 0.285,  8.1, 0.32, 0.00 },
      {   40.,    1.41e4, 2.94, 0.264,  8.7, 0.41, 0.00 },
      {   50.,    2.18e3, 3.53, 0.248,  9.1, 0.49, 0.01 },
      {   70.,    1.75e2, 4.59, 0.229,  9.5, 0.60, 0.10 },
      {  100.,    6.71e0, 6.00, 0.213, 10.4, 0.71, 0.20 }
    };
    const size_t nrows = sizeof(gg_model1)/sizeof(gg_model1[0]);
    const double (*rows)[7] = gg_model1;
    switch (channel) {
    case instantonChannel::gg:
      rows = (model==2) ? gg_model2 : gg_model1;
      break;
    case instantonChannel::qg:
      rows = (model==2) ? qg_model2 : qg_model1;
      break;
    case instantonChannel::qq:
    case instantonChannel::qqbar:
      rows = (model==2) ? qq_model2 : qq_model1;
      break;
    default:
      THROW(fatal_error,"No built-in instanton table for this channel.");
    }
    for (size_t i=0;i<nrows;i++)
      table.Add(rows[i][0], rows[i][1], rows[i][2], rows[i][3],
		rows[i][4], rows[i][5], rows[i][6]);
  }


  class XS_instanton : public ME2_Base {
  private:
    Data_Table   m_tables[4];
    Data_Table * p_table;
    int          m_model;
    double       m_Ehatmin, m_Ehatmax, m_norm, m_Ehat;
    double       m_Ngluons_factor, m_sigmahat_factor, m_alphaS_factor, m_scale_factor;
    double       m_minscale;
    bool         m_modelvariation;
    instantonScale::code m_scalechoice;
    double       m_mean_Ngluons;
    size_t       m_nquarks, m_ngluons, m_includeQ;
    MODEL::Running_AlphaS * p_alphaS;
    std::vector<double>     m_masses;
    void   InitialiseTables();
    bool   SelectTable();
    bool   AddParton(const Flavour & flav, double & totmass);
    bool   DefineFlavours();
    double FixScale() const;
    double ModelAlphaS(const double & mu2) const;
    double ModelBeta0(const double & mu2) const;
    double AlphaSModification();
    size_t NumberOfGluons();
    bool   DistributeMomenta();
    bool   MakeColours();
    void   Test();
  public:
    XS_instanton(const External_ME_Args& args);
    ~XS_instanton() {}
    double operator()(const ATOOLS::Vec4D_Vector& mom) override;
    bool   SetColours(const Vec4D_Vector& mom) override;
    bool   FillFinalState(const std::vector<ATOOLS::Vec4D> & mom) override;

    // Report that this class has a non-standard AlphaS dependency, but offers
    // CustomRelativeVariationWeightForRenormalizationScaleFactor to calculate
    // it.
    int OrderQCD(const int&) const override {
      return NonfactorizingCoupling::WithCustomVariationWeight;
    };

    double CustomRelativeVariationWeightForRenormalizationScaleFactor(double scalefactor)
      const override;
  };
}


/*!
  Reads the settings, sets up the four tables of the selected model and fixes
  the instanton mass range from the table of this process's channel.
*/
XS_instanton::XS_instanton(const External_ME_Args& args) : ME2_Base(args)
{
  DEBUG_INFO("now entered EXTRAXS::XS_instanton ...");
  Settings& s       = Settings::GetMainSettings();
  m_model           = s["INSTANTON_MODEL"].SetDefault(1).Get<int>();
  if (m_model!=1 && m_model!=2)
    THROW(fatal_error,"INSTANTON_MODEL must be 1 or 2.");
  p_table           = NULL;
  m_norm            = 1./36.;
  m_Ehat            = 0.;
  m_mean_Ngluons    = 0.;
  m_nquarks         = 0;
  m_ngluons         = 0;
  m_scalechoice     = instantonScale::rho;
  InitialiseTables();
  if (!SelectTable())
    THROW(fatal_error,"No instanton cross section for incoming "+
	  m_flavs[0].IDName()+" "+m_flavs[1].IDName()+".");

  const double Ehatmin = Max(1.,p_table->Ehatmin());
  const double Ehatmax = Min(rpa->gen.Ecms(),p_table->Ehatmax());
  m_Ehatmin         = s["INSTANTON_MIN_MASS"].SetDefault(20.).Get<double>();
  m_Ehatmax         = s["INSTANTON_MAX_MASS"].SetDefault(Ehatmax).Get<double>();
  m_sprimemin       = sqr(m_Ehatmin);
  m_sprimemax       = sqr(m_Ehatmax);
  if (m_Ehatmin<Ehatmin || m_Ehatmax>Ehatmax) {
    msg_Error()<<"WARNING in "<<METHOD<<":\n"
	       <<"   mass range of simulation not fully captured by data:\n";
    if (m_Ehatmin<Ehatmin) {
      msg_Error()<<"   demand minimal instanton mass below smallest energy in data:\n"
		 <<"   "<<m_Ehatmin<<" < "<<Ehatmin
		 <<" -- the cross section vanishes there.\n";
    }
    if (m_Ehatmax>Ehatmax) {
      msg_Error()<<"   demand maximal instanton mass above largest energy in data:\n"
		 <<"   "<<m_Ehatmax<<" > "<<Ehatmax
		 <<" -- the cross section vanishes there.\n";
    }
  }
  m_Ngluons_factor  = s["INSTANTON_NGLUONS_MODIFIER"].SetDefault(1.0).Get<double>();
  m_includeQ        = s["INSTANTON_INCLUDE_QUARKS"].SetDefault(5).Get<int>();
  m_sigmahat_factor = s["INSTANTON_SIGMAHAT_MODIFIER"].SetDefault(1.0).Get<double>();
  m_alphaS_factor   = s["INSTANTON_ALPHAS_FACTOR"].SetDefault(1.0).Get<double>();
  const string choice = s["INSTANTON_SCALE_CHOICE"].SetDefault("1/rho").Get<string>();
  if      (choice=="shat")   m_scalechoice = instantonScale::Ehat;
  else if (choice=="shat/N") m_scalechoice = instantonScale::Ehat_by_sqrtN;
  m_scale_factor    = s["INSTANTON_SCALE_FACTOR"].SetDefault(1.).Get<double>();
  m_minscale        = s["INSTANTON_MIN_SCALE"].SetDefault(1.).Get<double>();
  const string variation = s["INSTANTON_VARIATION_ALPHAS"].SetDefault("Sherpa").Get<string>();
  if (variation!="Sherpa" && variation!="Model")
    THROW(fatal_error,"INSTANTON_VARIATION_ALPHAS must be Sherpa or Model.");
  m_modelvariation  = (variation=="Model");

  p_alphaS = dynamic_cast<Running_AlphaS *>(s_model->GetScalarFunction("alpha_S"));
  m_hasinternalscale = true;
  msg_Tracking()<<METHOD<<" for instanton production (model "<<m_model<<", "
		<<"channel "<<p_table->Name()<<") in the energy range "
		<<"["<<m_Ehatmin<<", "<<m_Ehatmax<<"]\n"
		<<"   Ngluons factor = "<<m_Ngluons_factor<<", "
		<<"sigmahat factor = "<<m_sigmahat_factor<<".\n";
}


/*!
  Fills the gg, qg, qq and qqbar tables: from the run card where given,
  otherwise from the built-in tables of the selected model.
*/
void XS_instanton::InitialiseTables() {
  const std::string names[4] = { "gg", "qg", "qq", "qqbar" };
  const std::string tags[4]  = { "INSTANTON_XSECS_GG", "INSTANTON_XSECS_QG",
				 "INSTANTON_XSECS_QQ", "INSTANTON_XSECS_QQBAR" };
  for (size_t i=0;i<4;i++) {
    const instantonChannel::code channel = instantonChannel::code(i);
    m_tables[i].SetName(names[i]);
    if (!m_tables[i].ReadTable(tags[i])) FillDefaultTable(m_tables[i],m_model,channel);
    m_tables[i].Finalise();
  }
}


/*!
  Points p_table to the table of the channel given by the incoming partons at
  positions 0 and 1; returns false if the channel has no instanton contribution.
*/
bool XS_instanton::SelectTable() {
  const instantonChannel::code channel = InstantonChannel(m_flavs[0],m_flavs[1]);
  if (channel==instantonChannel::none) { p_table = NULL; return false; }
  p_table = &m_tables[channel];
  return true;
}


/*!
  Partonic cross section for the incoming channel, multiplied with the
  normalisation and the inverse flux.
*/
double XS_instanton::operator()(const Vec4D_Vector& momenta) {
  if (!SelectTable()) return 0.;
  const double shat = momenta[2].Abs2();
  m_Ehat = sqrt(shat);
  if (m_Ehat<m_Ehatmin || m_Ehat>m_Ehatmax ||
      !p_table->Interpolate(m_Ehat)) return 0.;
  m_internalscale = Max(FixScale(), m_minscale);
  const double xsec = m_sigmahat_factor * p_table->Sigmahat() * (2.*shat) * m_norm;
  return AlphaSModification() * xsec;
}


/*!
  Scale choice: 1/rho, sqrt(s') or sqrt(s')/sqrt(<n_g>), times the scale
  factor.  The internal scale is this value, bounded from below by
  INSTANTON_MIN_SCALE.
*/
double XS_instanton::FixScale() const {
  return m_scale_factor *
    (m_scalechoice==instantonScale::Ehat?m_Ehat:
     (m_scalechoice==instantonScale::Ehat_by_sqrtN)?m_Ehat/sqrt(p_table->Ngluons()):
     p_table->InvRho());
}


/*!
  Reweighting of the cross section for a rescaled coupling.
*/
double XS_instanton::AlphaSModification() {
  if (dabs(m_alphaS_factor-1.)<1.e-3) return 1.;
  return pow(m_alphaS_factor,2.*p_alphaS->Beta0(sqr(p_table->InvRho())));
}


/*!
  Generates the partonic final state in the instanton rest frame and boosts it
  back; up to 1000 attempts.
*/
bool XS_instanton::FillFinalState(const std::vector<Vec4D> & mom) {
  if (!SelectTable()) return false;
  m_Ehat = sqrt(mom[2].Abs2());
  if (m_Ehat<m_Ehatmin || m_Ehat>m_Ehatmax ||
      !p_table->Interpolate(m_Ehat)) return false;
  Poincare boost(mom[2]);
  m_internalscale = Max(FixScale(), m_minscale);
  m_mean_Ngluons  = p_table->Ngluons();
  for (size_t trials=0;trials<1000;trials++) {
    if (!(DefineFlavours() && DistributeMomenta() && MakeColours())) continue;
    m_momenta[0] = mom[0];
    m_momenta[1] = mom[1];
    Vec4D sum = Vec4D(0.,0.,0.,0.);
    for (size_t i=2;i<m_flavours.size();i++) {
      boost.BoostBack(m_momenta[i]);
      sum += m_momenta[i];
    }  
    if (dabs((mom[2]-sum).Abs2())<1.e-6 && dabs(mom[2][0]-sum[0])<1.e-6) return true;
  }
  return false;
}


/*!
  Relative weight for a renormalisation-scale variation, based on the
  dominant scale dependence of the instanton cross section, cf. Eq. (2.30) of
  1911.09726.  The coupling and b_0 are Sherpa's running alpha_s, or, with
  INSTANTON_VARIATION_ALPHAS = Model, those of the selected coupling model.
*/
double XS_instanton::CustomRelativeVariationWeightForRenormalizationScaleFactor(double fac) const {
  if (dabs(fac-1.)<1.e-3) return 1.;
  const double scale2 = sqr(FixScale());
  if (m_modelvariation)
    return ( exp(-4.*M_PI * (1./ModelAlphaS(fac*scale2)-1./ModelAlphaS(scale2))) *
	     pow(sqrt(fac)/m_alphaS_factor,2.*ModelBeta0(fac*scale2)) );
  return ( exp(-4.*M_PI * (1./(*p_alphaS)(fac*scale2)-1./(*p_alphaS)(scale2))) *
	   pow(sqrt(fac)/m_alphaS_factor,2.*4.*p_alphaS->Beta0(fac*scale2)) );
}


/*!
  Coupling of the selected model at the scale mu2.  Model 1: one-loop running
  normalised to alpha_s(m_tau) = 0.32, with b_0 for N_f = 4 up to m_b and
  N_f = 5 above, frozen at 0.35 below 1.45 GeV.  Model 2: the same above
  1.5 GeV, and 4 pi/alpha_s = 2 b_0 log(sqrt(mu^2+mu_0^2)/Lambda) with b_0 = 9,
  Lambda = 0.201 GeV and mu_0 = Lambda exp(2/b_0) below.
*/
double XS_instanton::ModelAlphaS(const double & mu2) const {
  const double mu      = sqrt(mu2);
  const double mtau    = 1.777, mb = 4.2;
  const double b0_4    = 25./3., b0_5 = 23./3., b0_3 = 9.;
  const double Lambda  = 0.201;
  const double mu0     = Lambda*exp(2./b0_3);
  if (m_model==2 && mu<1.5)
    return 4.*M_PI/(2.*b0_3*log(sqrt(mu2+sqr(mu0))/Lambda));
  if (m_model==1 && mu<1.45) return 0.35;
  double inv = 4.*M_PI/0.32 + 2.*b0_4*log(Min(mu,mb)/mtau);
  if (mu>mb) inv += 2.*b0_5*log(mu/mb);
  return 4.*M_PI/inv;
}


/*!
  One-loop coefficient b_0 = 11 - 2 N_f/3 of the selected model at the scale
  mu2: N_f = 5 above m_b, N_f = 4 down to the end of the perturbative running
  (1.45 GeV in model 1, 1.5 GeV in model 2), N_f = 3 below.
*/
double XS_instanton::ModelBeta0(const double & mu2) const {
  const double mu    = sqrt(mu2);
  const double mb    = 4.2;
  const double mstop = (m_model==2) ? 1.5 : 1.45;
  if (mu>mb)    return 23./3.;
  if (mu>=mstop) return 25./3.;
  return 9.;
}


/*!
  Appends an outgoing parton if its mass still fits into the instanton mass.
*/
bool XS_instanton::AddParton(const Flavour & flav, double & totmass) {
  const double mass = flav.Mass(true);
  if (totmass+mass>m_Ehat) return false;
  m_flavours.push_back(flav);
  totmass += mass;
  if (flav.IsQuark()) m_nquarks++;
  return true;
}


/*!
  Fixes the flavours: the two incoming partons, then for u, d, s one quark and
  one antiquark, where an outgoing quark (antiquark) is dropped if its
  antiparticle (particle) is incoming.  Charm and bottom pairs are added with
  the tabulated probabilities, if they fit kinematically.  Gluons follow a
  Poisson distribution around the tabulated mean.
*/
bool XS_instanton::DefineFlavours() {
  m_flavours.clear();
  m_flavours.push_back(m_flavs[0]);
  m_flavours.push_back(m_flavs[1]);
  m_nquarks = 0;
  double totmass = 0.;

  const size_t nlight = Min(size_t(3),m_includeQ);
  for (size_t kf=1;kf<=nlight;kf++) {
    const Flavour quark     = Flavour(kf);
    const Flavour antiquark = quark.Bar();
    if (m_flavs[0]!=antiquark && m_flavs[1]!=antiquark &&
	!AddParton(quark,totmass))     return false;
    if (m_flavs[0]!=quark && m_flavs[1]!=quark &&
	!AddParton(antiquark,totmass)) return false;
  }

  const double probs[2] = { p_table->Pcc(), p_table->Pbb() };
  const size_t nheavy   = Min(size_t(5),m_includeQ);
  for (size_t kf=4;kf<=nheavy;kf++) {
    if (ran->Get()>=probs[kf-4]) continue;
    const Flavour quark = Flavour(kf);
    if (totmass+2.*quark.Mass(true)>m_Ehat) continue;
    AddParton(quark,totmass);
    AddParton(quark.Bar(),totmass);
  }

  do { m_ngluons = NumberOfGluons(); } while (m_ngluons+m_nquarks>=30);
  const Flavour gluon = Flavour(kf_gluon);
  for (size_t i=0;i<m_ngluons;i++) m_flavours.push_back(gluon);
  return true;
}


/*!
  Poisson-distributed number of gluons.
*/
size_t XS_instanton::NumberOfGluons() {
  return ran->Poissonian(m_Ngluons_factor * m_mean_Ngluons);
}


/*!
  Distributes the final-state momenta uniformly in phase space (Rambo) in the
  instanton rest frame.
*/
bool XS_instanton::DistributeMomenta() {
  m_momenta.clear();
  m_masses.clear();
  double totmass = 0.;
  for (size_t i=0;i<m_flavours.size();i++) {
    const double mass = m_flavours[i].Mass(true);
    m_masses.push_back(mass);
    if (i>1) totmass += mass;
  }
  if (totmass>m_Ehat) {
    msg_Error()<<"Error in "<<METHOD<<" not enough energy (Ecms = "<<m_Ehat<<") "
	       <<" in instanton to produce "<<(m_flavours.size()-2)<<" "
	       <<"partons in its decay,\n"
	       <<"   total partonic FS mass is "<<totmass<<"\n";
    return false;
  }
  Rambo rambo(2,m_masses);
  m_momenta = rambo.GeneratePoint(m_Ehat);
  return true;
}


/*!
  Random colour connections between all partons, with the incoming partons
  treated as crossed into the final state.
*/
bool XS_instanton::MakeColours() {
  for (size_t i=0;i<m_colours.size();i++) m_colours[i].clear();
  m_colours.clear();
  m_colours.resize(m_flavours.size());
  vector<size_t> cols[2];
  for (size_t i=0;i<m_flavours.size();i++) {
    const Flavour flav = m_flavours[i];
    if ((flav.IsQuark() && !flav.IsAnti()) || flav.IsGluon())
      cols[i<2?1:0].push_back(i);
    if ((flav.IsQuark() &&  flav.IsAnti()) || flav.IsGluon())
      cols[i<2?0:1].push_back(i);
    m_colours[i].resize(2);
  }
  size_t pos[2], parts[2], colindex = 500;
  do {
    do {
      for (size_t i=0;i<2;i++) {
	pos[i]   = size_t(0.999999999*cols[i].size()*ran->Get());
	parts[i] = cols[i][pos[i]];
      }
    } while (parts[0]==parts[1]);
    m_colours[parts[0]][0] = m_colours[parts[1]][1] = colindex++;
    for (size_t i=0;i<2;i++) { cols[i].erase(find(cols[i].begin(),cols[i].end(),parts[i])); }
  } while (cols[0].size()>1);
  if (cols[0][0]!=cols[1][0]) {
    m_colours[cols[0][0]][0] = m_colours[cols[1][0]][1] = colindex++;
  }
  else {
    if (m_colours[2][0]!=0) {
      m_colours[cols[0][0]][0] = m_colours[2][0];
      m_colours[2][0] = m_colours[cols[1][0]][1] = colindex++;
    }
    else if (m_colours[2][1]!=0) {
      m_colours[cols[1][0]][1] = m_colours[2][1];
      m_colours[2][1] = m_colours[cols[0][0]][0] = colindex++;
    }
  }
  for (size_t i=0;i<2;i++) {
    const size_t help = m_colours[i][0];
    m_colours[i][0]   = m_colours[i][1];
    m_colours[i][1]   = help;
  }
  return true;
}


/*!
  Checks the generated gluon multiplicity against the tabulated mean at a few
  table energies of the current channel.
*/
void XS_instanton::Test() {
  for (size_t i=0;i<p_table->Size();i+=2) {
    const double E = p_table->Energy(i);
    p_table->Interpolate(E);
    m_mean_Ngluons = p_table->Ngluons();
    const long int maxtrials = 1000000;
    long int totn = 0;
    for (long int trials=0;trials<maxtrials;trials++) totn += NumberOfGluons();
    msg_Out()<<"Run for E = "<<E<<": <ngluons> = "<<m_mean_Ngluons
	     <<" --> "<<double(totn)/double(maxtrials)<<" generated.\n";
  }
}


/*!
  Colours are set in FillFinalState; this method must not be used.
*/
bool XS_instanton::SetColours(const Vec4D_Vector& mom) {
  THROW(fatal_error,"XS_instanton::SetColours should never be called.");
}


DECLARE_TREEME2_GETTER(EXTRAXS::XS_instanton,"XS_instanton")
Tree_ME2_Base *ATOOLS::Getter<PHASIC::Tree_ME2_Base,PHASIC::External_ME_Args,EXTRAXS::XS_instanton>::
operator()(const External_ME_Args& args) const
{
  if (MODEL::s_model->Name()!="SM") return NULL;
  const Flavour_Vector fl=args.Flavours();
  if (fl.size()!=3) return NULL;
  if (fl[2]!=Flavour(kf_instanton)) return NULL;
  if (InstantonChannel(fl[0],fl[1])==instantonChannel::none) return NULL;
  return new XS_instanton(args);
}
