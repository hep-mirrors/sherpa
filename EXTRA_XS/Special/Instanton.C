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
    Interpolation between a and b at the fraction x of the interval in
    log(E): log-log if both are positive, otherwise linear in log(E).
  */
  double LogLog(const double & a, const double & b, const double & x) {
    if (a>0. && b>0.) return a*pow(b/a,x);
    return (1.-x)*a + x*b;
  }


  /*!
    Interpolates all quantities to the energy E, linearly in log(E): the
    cross section, 1/rho and <n_g> log-log, alpha_s and the heavy-flavour
    probabilities (which vanish at low E) linearly.  The cross section falls
    steeply and convexly, so linear interpolation in E overestimates it
    between the nodes.  Returns false outside the tabulated range.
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
    const double x  = log(E/lo.m_Ehat)/log(up.m_Ehat/lo.m_Ehat);
    const double xb = 1.-x;
    m_current.m_sigmahat = LogLog(lo.m_sigmahat, up.m_sigmahat, x);
    m_current.m_invrho   = LogLog(lo.m_invrho,   up.m_invrho,   x);
    m_current.m_Ngluons  = LogLog(lo.m_Ngluons,  up.m_Ngluons,  x);
    m_current.m_alphaS  = xb*lo.m_alphaS  + x*up.m_alphaS;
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
    1/rho [GeV], alpha_s, <n_g>, P(c cbar), P(b bbar)).  The qq table is the
    PRL's qq' and is also used for qqbar, which the PRL quotes as 1-2% larger.
    The cross sections are averaged over the colours and helicities of the
    incoming partons, i.e. they multiply the parton distributions directly;
    quark cross sections are per fixed initial flavour(s).  They are the sum
    of instanton and anti-instanton production, sigma(I)+sigma(Ibar).  User
    tables must follow the same convention.  For qg and qq, alpha_s is
    evaluated at the channel's own 1/rho from the gg relation between 1/rho
    and alpha_s, with 1/alpha_s interpolated linearly in log(1/rho), and
    extrapolated from the two largest gg values above them.
  */
  void FillDefaultTable(Data_Table & table, const int & model,
			const instantonChannel::code & channel) {
    static const double gg_model1[][7] = {
      {    5.,    7.26e9, 0.48, 0.350,  5.3, 0.00, 0.00 },
      {    6.,    5.04e9, 0.57, 0.350,  5.3, 0.00, 0.00 },
      {    7.,    3.71e9, 0.67, 0.350,  5.3, 0.00, 0.00 },
      {    8.,    2.84e9, 0.77, 0.350,  5.3, 0.00, 0.00 },
      {    9.,    2.25e9, 0.86, 0.350,  5.3, 0.00, 0.00 },
      {   10.,    1.84e9, 0.96, 0.350,  5.3, 0.00, 0.00 },
      {   11.,    1.55e9, 1.06, 0.350,  5.3, 0.00, 0.00 },
      {   12.,    1.33e9, 1.15, 0.350,  5.3, 0.01, 0.00 },
      {   13.,    1.16e9, 1.23, 0.350,  5.3, 0.02, 0.00 },
      {   14.,    1.01e9, 1.30, 0.350,  5.4, 0.03, 0.00 },
      {   15.,    8.61e8, 1.36, 0.350,  5.5, 0.05, 0.00 },
      {   16.,    7.06e8, 1.42, 0.350,  5.7, 0.07, 0.00 },
      {   17.,    5.56e8, 1.47, 0.349,  5.9, 0.08, 0.00 },
      {   18.,    4.20e8, 1.52, 0.343,  6.1, 0.10, 0.00 },
      {   19.,    3.10e8, 1.57, 0.338,  6.2, 0.11, 0.00 },
      {   20.,    2.25e8, 1.63, 0.332,  6.4, 0.12, 0.00 },
      {   25.,    5.08e7, 1.92, 0.310,  6.9, 0.16, 0.00 },
      {   30.,    1.43e7, 2.21, 0.293,  7.3, 0.20, 0.00 },
      {   40.,    1.78e6, 2.76, 0.270,  8.0, 0.28, 0.00 },
      {   50.,    3.36e5, 3.29, 0.254,  8.4, 0.35, 0.00 },
      {   70.,    3.40e4, 4.36, 0.232,  8.8, 0.47, 0.05 },
      {  100.,    1.92e3, 5.66, 0.216,  9.8, 0.61, 0.13 }
    };
    static const double qg_model1[][7] = {
      {    5.,    8.10e8, 0.52, 0.350,  5.6, 0.00, 0.00 },
      {    6.,    5.63e8, 0.62, 0.350,  5.6, 0.00, 0.00 },
      {    7.,    4.14e8, 0.73, 0.350,  5.6, 0.00, 0.00 },
      {    8.,    3.18e8, 0.83, 0.350,  5.6, 0.00, 0.00 },
      {    9.,    2.53e8, 0.93, 0.350,  5.6, 0.00, 0.00 },
      {   10.,    2.07e8, 1.03, 0.350,  5.6, 0.00, 0.00 },
      {   11.,    1.74e8, 1.13, 0.350,  5.6, 0.01, 0.00 },
      {   12.,    1.48e8, 1.21, 0.350,  5.6, 0.02, 0.00 },
      {   13.,    1.26e8, 1.29, 0.350,  5.7, 0.03, 0.00 },
      {   14.,    1.05e8, 1.35, 0.350,  5.8, 0.05, 0.00 },
      {   15.,    8.51e7, 1.40, 0.350,  6.0, 0.07, 0.00 },
      {   16.,    6.60e7, 1.45, 0.349,  6.2, 0.08, 0.00 },
      {   17.,    4.92e7, 1.50, 0.345,  6.4, 0.10, 0.00 },
      {   18.,    3.54e7, 1.55, 0.340,  6.6, 0.12, 0.00 },
      {   19.,    2.51e7, 1.61, 0.334,  6.8, 0.13, 0.00 },
      {   20.,    1.76e7, 1.67, 0.329,  6.9, 0.14, 0.00 },
      {   25.,    3.51e6, 1.97, 0.307,  7.4, 0.18, 0.00 },
      {   30.,    8.98e5, 2.26, 0.291,  7.8, 0.22, 0.00 },
      {   40.,    9.69e4, 2.82, 0.268,  8.5, 0.31, 0.00 },
      {   50.,    1.66e4, 3.38, 0.252,  8.9, 0.38, 0.00 },
      {   70.,    1.50e3, 4.44, 0.231,  9.3, 0.50, 0.06 },
      {  100.,    7.03e1, 5.78, 0.215, 10.3, 0.63, 0.14 }
    };
    static const double qq_model1[][7] = {
      {    5.,    1.09e8, 0.58, 0.350,  5.9, 0.00, 0.00 },
      {    6.,    7.57e7, 0.69, 0.350,  5.9, 0.00, 0.00 },
      {    7.,    5.57e7, 0.81, 0.350,  5.9, 0.00, 0.00 },
      {    8.,    4.28e7, 0.92, 0.350,  5.9, 0.00, 0.00 },
      {    9.,    3.39e7, 1.02, 0.350,  5.9, 0.00, 0.00 },
      {   10.,    2.75e7, 1.11, 0.350,  5.9, 0.01, 0.00 },
      {   11.,    2.27e7, 1.20, 0.350,  5.9, 0.02, 0.00 },
      {   12.,    1.87e7, 1.28, 0.350,  5.9, 0.03, 0.00 },
      {   13.,    1.52e7, 1.34, 0.350,  6.1, 0.05, 0.00 },
      {   14.,    1.20e7, 1.39, 0.350,  6.3, 0.07, 0.00 },
      {   15.,    9.10e6, 1.44, 0.350,  6.5, 0.09, 0.00 },
      {   16.,    6.64e6, 1.49, 0.347,  6.7, 0.10, 0.00 },
      {   17.,    4.66e6, 1.54, 0.341,  7.0, 0.12, 0.00 },
      {   18.,    3.20e6, 1.60, 0.335,  7.2, 0.13, 0.00 },
      {   19.,    2.17e6, 1.66, 0.329,  7.3, 0.15, 0.00 },
      {   20.,    1.48e6, 1.72, 0.324,  7.4, 0.16, 0.00 },
      {   25.,    2.59e5, 2.02, 0.304,  7.9, 0.20, 0.00 },
      {   30.,    6.00e4, 2.32, 0.288,  8.3, 0.25, 0.00 },
      {   40.,    5.61e3, 2.89, 0.266,  8.9, 0.33, 0.00 },
      {   50.,    8.74e2, 3.47, 0.250,  9.3, 0.40, 0.00 },
      {   70.,    6.99e1, 4.53, 0.230,  9.8, 0.52, 0.07 },
      {  100.,    2.73e0, 5.91, 0.214, 10.7, 0.65, 0.16 }
    };
    static const double gg_model2[][7] = {
      {    5.,   2.55e10, 0.66, 0.558,  2.7, 0.00, 0.00 },
      {    6.,   1.78e10, 0.74, 0.516,  3.2, 0.00, 0.00 },
      {    7.,   1.21e10, 0.81, 0.484,  3.5, 0.00, 0.00 },
      {    8.,    8.25e9, 0.89, 0.459,  3.9, 0.00, 0.00 },
      {    9.,    5.65e9, 0.96, 0.437,  4.2, 0.00, 0.00 },
      {   10.,    3.92e9, 1.03, 0.419,  4.4, 0.00, 0.00 },
      {   11.,    2.79e9, 1.10, 0.403,  4.7, 0.00, 0.00 },
      {   12.,    2.06e9, 1.18, 0.390,  4.8, 0.01, 0.00 },
      {   13.,    1.57e9, 1.25, 0.378,  5.0, 0.02, 0.00 },
      {   14.,    1.22e9, 1.31, 0.368,  5.2, 0.04, 0.00 },
      {   15.,    9.59e8, 1.37, 0.361,  5.4, 0.05, 0.00 },
      {   16.,    7.41e8, 1.42, 0.354,  5.6, 0.07, 0.00 },
      {   17.,    5.61e8, 1.47, 0.348,  5.8, 0.09, 0.00 },
      {   18.,    4.16e8, 1.52, 0.343,  6.0, 0.10, 0.00 },
      {   19.,    3.04e8, 1.58, 0.337,  6.2, 0.11, 0.00 },
      {   20.,    2.22e8, 1.63, 0.332,  6.3, 0.12, 0.00 },
      {   25.,    5.08e7, 1.92, 0.310,  6.9, 0.16, 0.00 },
      {   30.,    1.43e7, 2.21, 0.293,  7.3, 0.20, 0.00 },
      {   40.,    1.78e6, 2.76, 0.270,  8.0, 0.28, 0.00 },
      {   50.,    3.36e5, 3.29, 0.254,  8.4, 0.35, 0.00 },
      {   70.,    3.40e4, 4.36, 0.232,  8.8, 0.47, 0.05 },
      {  100.,    1.92e3, 5.66, 0.216,  9.8, 0.61, 0.13 }
    };
    static const double qg_model2[][7] = {
      {    5.,    6.23e9, 0.68, 0.546,  3.3, 0.00, 0.00 },
      {    6.,    3.63e9, 0.76, 0.506,  3.8, 0.00, 0.00 },
      {    7.,    2.15e9, 0.84, 0.474,  4.1, 0.00, 0.00 },
      {    8.,    1.30e9, 0.91, 0.452,  4.5, 0.00, 0.00 },
      {    9.,    8.10e8, 0.99, 0.429,  4.8, 0.00, 0.00 },
      {   10.,    5.20e8, 1.07, 0.410,  5.0, 0.00, 0.00 },
      {   11.,    3.48e8, 1.14, 0.396,  5.2, 0.01, 0.00 },
      {   12.,    2.42e8, 1.22, 0.383,  5.4, 0.02, 0.00 },
      {   13.,    1.76e8, 1.29, 0.371,  5.5, 0.03, 0.00 },
      {   14.,    1.30e8, 1.35, 0.363,  5.7, 0.05, 0.00 },
      {   15.,    9.58e7, 1.40, 0.357,  5.9, 0.07, 0.00 },
      {   16.,    6.98e7, 1.45, 0.350,  6.2, 0.09, 0.00 },
      {   17.,    5.00e7, 1.50, 0.345,  6.4, 0.10, 0.00 },
      {   18.,    3.53e7, 1.56, 0.339,  6.6, 0.12, 0.00 },
      {   19.,    2.48e7, 1.61, 0.334,  6.8, 0.13, 0.00 },
      {   20.,    1.74e7, 1.67, 0.329,  6.9, 0.14, 0.00 },
      {   25.,    3.51e6, 1.97, 0.307,  7.4, 0.18, 0.00 },
      {   30.,    8.98e5, 2.26, 0.291,  7.8, 0.22, 0.00 },
      {   40.,    9.69e4, 2.82, 0.268,  8.5, 0.31, 0.00 },
      {   50.,    1.66e4, 3.38, 0.252,  8.9, 0.38, 0.00 },
      {   70.,    1.50e3, 4.44, 0.231,  9.3, 0.50, 0.06 },
      {  100.,    7.03e1, 5.78, 0.215, 10.3, 0.63, 0.14 }
    };
    static const double qq_model2[][7] = {
      {    5.,    1.64e9, 0.71, 0.530,  3.9, 0.00, 0.00 },
      {    6.,    7.99e8, 0.79, 0.492,  4.4, 0.00, 0.00 },
      {    7.,    4.11e8, 0.87, 0.465,  4.7, 0.00, 0.00 },
      {    8.,    2.22e8, 0.95, 0.440,  5.1, 0.00, 0.00 },
      {    9.,    1.26e8, 1.03, 0.419,  5.3, 0.00, 0.00 },
      {   10.,    7.49e7, 1.11, 0.401,  5.6, 0.01, 0.00 },
      {   11.,    4.70e7, 1.18, 0.390,  5.7, 0.01, 0.00 },
      {   12.,    3.10e7, 1.26, 0.376,  5.9, 0.03, 0.00 },
      {   13.,    2.12e7, 1.32, 0.367,  6.0, 0.05, 0.00 },
      {   14.,    1.48e7, 1.38, 0.360,  6.3, 0.07, 0.00 },
      {   15.,    1.02e7, 1.43, 0.353,  6.5, 0.09, 0.00 },
      {   16.,    7.02e6, 1.49, 0.346,  6.8, 0.11, 0.00 },
      {   17.,    4.75e6, 1.54, 0.341,  7.0, 0.12, 0.00 },
      {   18.,    3.20e6, 1.60, 0.335,  7.1, 0.14, 0.00 },
      {   19.,    2.16e6, 1.66, 0.329,  7.3, 0.15, 0.00 },
      {   20.,    1.47e6, 1.72, 0.324,  7.4, 0.16, 0.00 },
      {   25.,    2.59e5, 2.02, 0.304,  7.9, 0.20, 0.00 },
      {   30.,    6.00e4, 2.32, 0.288,  8.3, 0.25, 0.00 },
      {   40.,    5.61e3, 2.89, 0.266,  8.9, 0.33, 0.00 },
      {   50.,    8.74e2, 3.47, 0.250,  9.3, 0.40, 0.00 },
      {   70.,    6.99e1, 4.53, 0.230,  9.8, 0.52, 0.07 },
      {  100.,    2.73e0, 5.91, 0.214, 10.7, 0.65, 0.16 }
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
    double       m_Ehatmin, m_Ehatmax, m_Ehat;
    double       m_Ngluons_factor, m_sigmahat_factor, m_alphaS_factor, m_scale_factor;
    double       m_minscale;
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
  m_sintt           = 0;
  Settings& s       = Settings::GetMainSettings();
  m_model           = s["INSTANTON_MODEL"].SetDefault(1).Get<int>();
  if (m_model!=1 && m_model!=2)
    THROW(fatal_error,"INSTANTON_MODEL must be 1 or 2.");
  p_table           = NULL;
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
  otherwise from the built-in tables of the selected model.  The former
  single table INSTANTON_XSECS has different columns and is rejected rather
  than ignored.
*/
void XS_instanton::InitialiseTables() {
  Settings& s = Settings::GetMainSettings();
  s.DeclareMatrixSettingsWithEmptyDefault({ "INSTANTON_XSECS" });
  if (!s["INSTANTON_XSECS"].GetMatrix<double>().empty())
    THROW(fatal_error,"INSTANTON_XSECS is no longer supported; give the tables "
	  "per channel as INSTANTON_XSECS_GG, _QG, _QQ, _QQBAR, with rows "
	  "(sqrt(s'), sigma, 1/rho, alpha_s, <n_g>, P(c cbar), P(b bbar)).");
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
  inverse flux.  The tables are already averaged over the initial state and
  include anti-instantons, so no colour, helicity or anti-instanton factor
  enters.
*/
double XS_instanton::operator()(const Vec4D_Vector& momenta) {
  if (!SelectTable()) return 0.;
  const double shat = momenta[2].Abs2();
  m_Ehat = sqrt(shat);
  if (m_Ehat<m_Ehatmin || m_Ehat>m_Ehatmax ||
      !p_table->Interpolate(m_Ehat)) return 0.;
  m_internalscale = Max(FixScale(), m_minscale);
  const double xsec = m_sigmahat_factor * p_table->Sigmahat() * (2.*shat);
  return AlphaSModification() * xsec;
}


/*!
  Scale choice: 1/rho, sqrt(s') or sqrt(s')/sqrt(<n_g>), times the scale
  factor.  For the last, <n_g> is the mean actually generated, i.e. including
  INSTANTON_NGLUONS_MODIFIER.  The internal scale is this value, bounded from
  below by INSTANTON_MIN_SCALE.
*/
double XS_instanton::FixScale() const {
  return m_scale_factor *
    (m_scalechoice==instantonScale::Ehat?m_Ehat:
     (m_scalechoice==instantonScale::Ehat_by_sqrtN)?
     m_Ehat/sqrt(m_Ngluons_factor*p_table->Ngluons()):
     p_table->InvRho());
}


/*!
  Reweighting of the cross section for a rescaled coupling.
*/
double XS_instanton::AlphaSModification() {
  if (dabs(m_alphaS_factor-1.)<1.e-3) return 1.;
  return pow(m_alphaS_factor,2.*4.*p_alphaS->Beta0(sqr(p_table->InvRho())));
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
  1911.09726, with Sherpa's running alpha_s and b_0.  It is not a variation
  of the instanton calculation, which fixes mu_R = 1/<rho>; that coupling's
  uncertainty is the spread between INSTANTON_MODEL = 1 and 2.
*/
double XS_instanton::CustomRelativeVariationWeightForRenormalizationScaleFactor(double fac) const {
  if (dabs(fac-1.)<1.e-3) return 1.;
  const double scale2 = sqr(FixScale());
  return ( exp(-4.*M_PI * (1./(*p_alphaS)(fac*scale2)-1./(*p_alphaS)(scale2))) *
	   pow(sqrt(fac)/m_alphaS_factor,2.*4.*p_alphaS->Beta0(fac*scale2)) );
}


/*!
  Appends an outgoing parton if its mass still fits into the instanton mass.
  Partons get the masses the rest of the event uses (Mass(), i.e. zero for
  flavours treated as massless), so that the shower receives them on its
  mass shell.  Charm and bottom keep their masses only if they are set
  massive in the run card.
*/
bool XS_instanton::AddParton(const Flavour & flav, double & totmass) {
  const double mass = flav.Mass();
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
    if (totmass+2.*quark.Mass()>m_Ehat) continue;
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
  instanton rest frame, with the masses of AddParton.
*/
bool XS_instanton::DistributeMomenta() {
  m_momenta.clear();
  m_masses.clear();
  double totmass = 0.;
  for (size_t i=0;i<m_flavours.size();i++) {
    const double mass = m_flavours[i].Mass();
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
  if (!args.m_source.empty() && args.m_source!="Internal") return NULL;
  if (MODEL::s_model->Name()!="SM") return NULL;
  const Flavour_Vector fl=args.Flavours();
  if (fl.size()!=3) return NULL;
  if (fl[2]!=Flavour(kf_instanton)) return NULL;
  if (InstantonChannel(fl[0],fl[1])==instantonChannel::none) return NULL;
  return new XS_instanton(args);
}
