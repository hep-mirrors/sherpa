#include "PHASIC++/Selectors/Cut_Data.H"

#include "ATOOLS/Org/MyStrStream.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Message.H"

using namespace PHASIC;
using namespace ATOOLS;
using namespace std;


std::ostream & PHASIC::operator<<(std::ostream & s , Cut_Data & cd)
{
  s<<" Cut Data : "<<cd.ncut<<" \n"<<std::endl;
  for (int i=0;i<cd.ncut;++i) {
    for (int j=0;j<cd.ncut;++j) s<<cd.scut[i][j]<<"  ";
    s<<std::endl;
  }
  return s;
}


namespace {
  // the energy minimum of a leg before any selector raises it
  double InitialEnergyMin(const Flavour &fl)
  {
    return fl.IsKK()?0.0:Max(0.,fl.SelMass());
  }
}

Cut_Data::Cut_Data() {
  energymin = 0;
  etmin = 0;
  scut      = 0;
  ncut      = 0;
  smin      = 0.;
  m_groupsmin = -1.;
}

Cut_Data::~Cut_Data() {
  if (!scut) return;
  for (short int i=0;i<ncut;i++) {
    delete[] scut[i];
    delete[] scut_save[i];
    delete[] scut_set[i];
  }
  delete[] scut;
  delete[] scut_save;
  delete[] scut_set;
  delete[] energymin;
  delete[] energymin_save;
  delete[] etmin;
}

void Cut_Data::Init(int _nin,const Flavour_Vector &_fl) {
  if (energymin != 0) return;
  smin = 0.;
  m_groupsmin = -1.;
  nin            = _nin;
  ncut           = _fl.size();
  fl             = &_fl.front();
  energymin      = new double[ncut];
  energymin_save = new double[ncut];
  etmin          = new double[ncut];
  scut           = new double*[ncut];
  scut_save      = new double*[ncut];
  scut_set       = new int*[ncut];

  for (int i=0;i<ncut;i++) {
    scut[i]        = new double[ncut];
    scut_save[i]   = new double[ncut];
    scut_set[i]    = new int[ncut];
    energymin[i]   = InitialEnergyMin(fl[i]);
    energymin_save[i] = energymin[i];
    etmin[i]       = 0.;
  }

  for (int i=0;i<ncut;i++) {
    for (int j=i;j<ncut;j++) {
      scut[i][j] = scut[j][i] = scut_save[i][j] = 0.0;
      scut_set[i][j] = scut_set[j][i] = 0;
    }
  }
}

void Cut_Data::Init()
{
  // the selectors of the next process set their own s' minimum, energy
  // cuts and on-shell conditions
  smin = 0.;
  m_smin_map.clear();
  for (short int i=0;i<ncut;i++) {
    energymin[i] = InitialEnergyMin(fl[i]);
    for (short int j=0;j<ncut;j++) {
      scut[i][j]=0;
    }
  }
}

void Cut_Data::Complete()
{
  for (int i=0;i<ncut;i++) {
    for (int j=i+1;j<ncut;j++) {
      if ((i<nin)^(j<nin)) {
	// t-channel bounds, zero or negative and set in the upper triangle
	// (see IQ2_Selector): a group samples down to the least restrictive
	// bound of its processes
	if (scut_set[i][j]) scut[i][j] = Max(scut[i][j],scut_save[i][j]);
	scut_set[i][j] = 1;
	continue;
      }
      double ijmin=sqr(fl[i].SelMass()+fl[j].SelMass());
      scut[i][j] = scut[j][i] =Max(scut_set[i][j]?
				   Min(scut[i][j],scut_save[i][j]):scut[i][j],
				   ijmin);
      scut_set[i][j] = scut_set[j][i] = 1;
    }
  }

  size_t str(0);
  for (int i=0;i<ncut;i++) {
    energymin_save[i] = energymin[i];
    for (int j=i+1;j<ncut;j++) {
      scut_save[i][j]   = scut[i][j];
    }
    if (i>=2) str|=(1<<i);
  }
  double local_smin = 0.;
  double etmm = 0.;
  double e1=0.,e2=0.;
  for (int i=2;i<ncut;i++) {
    if (etmin[i]>etmm) etmm = etmin[i];
    local_smin += Max(etmin[i], energymin[i]);
    e1 += energymin[i];
  }
  local_smin = sqr(local_smin);
  local_smin = Max(local_smin,sqr(e1)-sqr(e2));
  local_smin = Max(local_smin,sqr(2.*etmm));
  local_smin = Max(local_smin,Getscut(str));
  // the bound the selectors of this process set, see Init()
  local_smin = Max(local_smin,smin);
  // a group samples s' down to the smallest minimum of its processes
  m_groupsmin = m_groupsmin>=0.0?Min(m_groupsmin,local_smin):local_smin;
  smin = m_groupsmin;

  msg_Tracking()<<"Cut_Data::Complete(): Q_{min} = "
		<<sqrt(smin)<<" <- "<<sqrt(local_smin)<<endl;
  m_smin_map.clear();
}

char Cut_Data::GetIndexID(int id)
{
  char c = id;
  c<10 ? c+=48 : c+=55;
  return c;
}

double Cut_Data::Getscut
(std::vector<int> pl,std::vector<int> pr,int n,int k,int li)
{
  if (n==k) {
    size_t idl=0, idr=0;
    for (size_t i(0);i<pl.size();++i) if (pl[i]) idl|=(1<<pl[i]);
    for (size_t i(0);i<pr.size();++i) if (pr[i]) idr|=(1<<pr[i]);
    double ml(sqrt(Getscut(idl))), mr(sqrt(Getscut(idr)));
#ifdef DEBUG__Cut_Data
    msg_Debugging()<<"m_"<<ID(idl)<<" + m_"<<ID(idr)<<" = "
		   <<ml<<" + "<<mr<<" = "<<ml+mr<<"\n";
#endif
    return sqr(ml+mr);
  }
  msg_Indent();
  double sc(0.0);
  for (size_t i(li+1);i<pl.size();++i) {
    std::swap<int>(pl[i],pr[i]);
    sc=Max(sc,Getscut(pl,pr,n,k+1,i));
    std::swap<int>(pl[i],pr[i]);
  }
  return sc;
}

double Cut_Data::GetscutAmegic(std::string str)
{
  size_t id(0);
  int length = str.length();
  for (int i=0;i<length;i++) {
    char cur = str[i];
    if (cur<58) id|=(1<<(cur-48));
    else id|=(1<<(cur-55));
  }
  return Getscut(id);
}

double Cut_Data::Getscut(size_t str)
{
  map<size_t,double>::iterator it = m_smin_map.find(str);
  if (it!=m_smin_map.end())
    if (it->second>=0.) return it->second;

  std::vector<int> pr(ID(str));
  double sc = 0.;

  if (pr.size()==1) {
    m_smin_map[str] = sc = sqr(fl[pr.front()].SelMass());
    return sc;
  }

  if (pr.size()==2) {
    m_smin_map[str] = sc = scut[pr[0]][pr[1]];
    return sc;
  }

  for (int i=0;i<pr.size();i++) sc += Getscut(1<<pr[i]);
  sc *= 2.-(double)pr.size();
  for (int i=0;i<pr.size();i++) {
    for (int j=i+1;j<pr.size();j++) {
      sc += Getscut((1<<pr[i])|(1<<pr[j]));
    }
  }

  std::vector<int> pl(pr.size(),0);
  for (int i(1);i<=pr.size()/2;++i) sc=Max(sc,Getscut(pl,pr,i,0,-1));

  m_smin_map[str] = sc;
  return sc;
}

void Cut_Data::Setscut(size_t str,double d)
{
  m_smin_map[str]=d;
}
