#include "SPINDLE++/Tools/Constituents.H"
#include "ATOOLS/Org/Settings.H"
#include "ATOOLS/Org/Scoped_Settings.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Org/Message.H"
#include "ATOOLS/Org/Exception.H"
#include <cctype>

using namespace SPINDLE;
using namespace ATOOLS;

/*!
  This table: which flavours exist as constituents, and what they default to.
*/
std::vector<Constituents::Row> Constituents::Rows(const bool & diquarks) const {
  double sfrac = hadpars->Get("Strange_fraction");
  double bfrac = hadpars->Get("Baryon_fraction");
  double qssup = hadpars->Get("P_qs_by_P_qq");
  double sssup = hadpars->Get("P_ss_by_P_qq");
  double sp1sup = hadpars->Get("P_di_1_by_P_di_0");
  std::vector<Row> rows;
  /*!
    Quark defaults are explicit, diquarks are implicit (see comment in .H).
  */
  rows.push_back({kf_d,"D",1,1.,0.0047});
  rows.push_back({kf_u,"U",1,1.,0.0022});
  rows.push_back({kf_s,"S",1,sfrac,0.093});
  rows.push_back({kf_c,"C",1,0.,1.27});
  rows.push_back({kf_b,"B",1,0.,4.18});
  if (diquarks && bfrac>0.) {
    rows.push_back({kf_ud_0,"UD0",0,bfrac,0.});
    rows.push_back({kf_sd_0,"SD0",0,bfrac*qssup,0.});
    rows.push_back({kf_su_0,"SU0",0,bfrac*qssup,0.});
    rows.push_back({kf_uu_1,"UU1",2,bfrac*sp1sup,0.});
    rows.push_back({kf_ud_1,"UD1",2,bfrac*sp1sup,0.});
    rows.push_back({kf_dd_1,"DD1",2,bfrac*sp1sup,0.});
    rows.push_back({kf_su_1,"SU1",2,bfrac*qssup*sp1sup,0.});
    rows.push_back({kf_sd_1,"SD1",2,bfrac*qssup*sp1sup,0.});
    rows.push_back({kf_ss_1,"SS1",2,bfrac*sssup*sp1sup,0.});
  }
  return rows;
}

void Constituents::WarnOnMasslessConstituents() const {
  for (FlavCCMap::const_iterator it=CCMap.begin();it!=CCMap.end();it++) {
    if (it->first==Flavour(kf_gluon) || it->second->m_kinmass>0.) continue;
    msg_Error()<<METHOD<<": the kinematic mass of "<<it->first<<" is 0.\n"
               <<"   t_min = m^2/z(1-z) vanishes for it.\n"
	       <<"   Set MASS_KIN_<tag> in the SPINDLE block if this is unintended.\n";
  }
}

/*!
  Every number obtained from the card, one loop, one record per flavour.

    MASS_KIN_<tag>     default Flavour::Mass()      current mass
    MASS_DRESS_<tag>   default Flavour::HadMass()   constituent mass
    POP_WEIGHT_<tag>   default as Rows() gives it   popping weight,
                                                    normalised directly.
*/
Constituents::Constituents(bool diquarks)
{
  auto sp = Settings::GetMainSettings()["SPINDLE"];
  std::vector<Row> rows(Rows(diquarks));
  double total = 0.;
  std::vector<double> wt(rows.size(),0.);
  for (size_t i=0;i<rows.size();i++) {
    Flavour fl = (kf_code)(rows[i].kf);
    std::string t = rows[i].tag;
    double kin = sp[std::string("MASS_KIN_")+t].SetDefault(rows[i].defkin>0. ?
  							 rows[i].defkin :
  							 fl.Mass()).
  	       Get<double>();
    double dress = sp[std::string("MASS_DRESS_")+t].SetDefault(fl.HadMass()).
  		 Get<double>();
    double pw = sp[std::string("POP_WEIGHT_")+t].SetDefault(-1.).
  	      Get<double>();
    wt[i] = (pw<0.) ? rows[i].defwt : pw;
    if (wt[i]<0.) {
      msg_Error()<<METHOD<<": POP_WEIGHT_"<<t<<" = "
		 <<wt[i]<<" is negative; using 0 instead.\n";
      wt[i] = 0.;
    }
    total += wt[i];
    CCMap[fl] = new ConstituentCharacteristic(kin,dress,rows[i].ispin,wt[i]);
  }
  if (total<=0.) THROW(fatal_error,"Every popping weight is zero.");
  for (size_t i=0;i<rows.size();i++)
    CCMap[Flavour((kf_code)(rows[i].kf))]->m_weight = wt[i]/total;

  WarnOnMasslessConstituents();
}

Constituents::~Constituents() {
  for (FlavCCMap_Iterator it=CCMap.begin();it!=CCMap.end();it++) {
    if (it->second) { delete it->second; it->second = NULL; }
  }
  CCMap.clear();
}

double Constituents::Mass(const Flavour & fl) const {
  FlavCCMap::const_iterator it = CCMap.find(fl);
  if (it==CCMap.end()) it = CCMap.find(fl.Bar());
  return (it!=CCMap.end()) ? it->second->Mass() : fl.Mass();
}

double Constituents::DressedMass(const Flavour & fl) const {
  FlavCCMap::const_iterator it = CCMap.find(fl);
  if (it==CCMap.end()) it = CCMap.find(fl.Bar());
  return (it!=CCMap.end()) ? it->second->DressedMass() : fl.HadMass();
}

bool Constituents::HasHeavyFlavour(const ATOOLS::Flavour & flav) {
  long kf = labs(long(flav.Kfcode()));
  if (kf==4 || kf==5) return true;
  if (kf>=1000) {
    long q1 = (kf/1000)%10, q2 = (kf/100)%10, q3 = (kf/10)%10;
    if (q1==4 || q1==5 || q2==4 || q2==5 || q3==4 || q3==5) return true;
  }
  return false;
}

std::vector<Flavour> Constituents::BreakFlavours() const {
  std::vector<Flavour> flavs;
  for (FlavCCMap::const_iterator it=CCMap.begin();it!=CCMap.end();it++) {
    if (HasHeavyFlavour(it->first) || it->first.IsGluon()) continue;
    flavs.push_back(it->first);
  }
  return flavs;
}

double Constituents::TotWeight(const ATOOLS::Flavour & flav) {
  // charm and beauty are not popped, whatever the table or the card says
  if (HasHeavyFlavour(flav)) return 0.;
  FlavCCMap_Iterator     it = CCMap.find(flav);
  if (it==CCMap.end())   it = CCMap.find(flav.Bar());
  return (it!=CCMap.end()) ? it->second->TotWeight() : 0.;
}

int Constituents::ISpin(Flavour & flav) {
  FlavCCMap_Iterator     it = CCMap.find(flav);
  if (it==CCMap.end())   it = CCMap.find(flav.Bar());
  return (it!=CCMap.end()) ? it->second->ISpin() : 0;
}

