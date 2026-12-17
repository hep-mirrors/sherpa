#include "SPINDLE++/Tools/Isospin.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include <cstdlib>
#include <sstream>

using namespace SPINDLE;
using namespace ATOOLS;

/*!
  Mesons nq_a q_b(2J+1): q_a > q_b is q_a qbar_b when q_a is up-type (2, 4)
  and q_b qbar_a when it is down-type (3, 5), as in 211 = u dbar and
  321 = u sbar.  Baryons are three quarks.  The antiparticle swaps the two.
*/
void Isospin::Content(const Flavour & fl,int q[6],int qb[6]) {
  for (int i=0;i<6;i++) q[i] = qb[i] = 0;
  const long kf = labs(long(fl.Kfcode()));
  int * pq = fl.IsAnti() ? qb : q, * pb = fl.IsAnti() ? q : qb;
  if (fl.IsBaryon()) {
    const int d[3] = {int((kf/1000)%10),int((kf/100)%10),int((kf/10)%10)};
    for (int k=0;k<3;k++) if (d[k]>=1 && d[k]<=5) pq[d[k]]++;
    return;
  }
  const int a = int((kf/100)%10), b = int((kf/10)%10);
  if (a<1 || a>5 || b<1 || b>5) return;
  if (a==b) { pq[a]++; pb[a]++; return; }
  if (a%2==0) { pq[a]++; pb[b]++; }
  else        { pq[b]++; pb[a]++; }
}

/*!
  See the class description; the flavour-diagonal mesons are the only ones
  whose isospin the content does not fix.
*/
bool Isospin::Hadron(const Flavour & fl,const Hadron_Entry & e,
                     int & twoI,int & twoI3) {
  int q[6], qb[6];
  Content(fl,q,qb);
  twoI3 = (q[2]-qb[2])-(q[1]-qb[1]);
  const long kf = labs(long(fl.Kfcode()));
  const int nl = q[1]+q[2]+qb[1]+qb[2];
  if (!fl.IsBaryon()) {
    const int a = int((kf/100)%10), b = int((kf/10)%10);
    if (a==b) { twoI = a==1 ? 2 : 0; twoI3 = 0; return true; }
    twoI = nl;
    return true;
  }
  if (nl<=1) { twoI = nl; return true; }
  if (nl==2) {
    const int q2 = int((kf/100)%10), q3 = int((kf/10)%10);
    twoI = (q2<q3 && q2<=2 && q3<=2) ? 0 : 2;
    return true;
  }
  twoI = (e.twoJ==3 && e.L==0) ? 3 : 1;
  return true;
}

bool Isospin::Constituent(const Flavour & fl,int & twoI,int & twoI3) {
  const long kf = labs(long(fl.Kfcode()));
  const int s = fl.IsAnti() ? -1 : 1;
  if (fl.IsQuark()) {
    twoI  = (kf==1 || kf==2) ? 1 : 0;
    twoI3 = kf==2 ? s : (kf==1 ? -s : 0);
    return true;
  }
  if (!fl.IsDiQuark()) return false;
  const int a = int((kf/1000)%10), b = int((kf/100)%10);
  const int nu = int(a==2)+int(b==2), nd = int(a==1)+int(b==1);
  twoI3 = s*(nu-nd);
  if (nu+nd<2) twoI = nu+nd;
  else twoI = (a!=b && kf%10==1) ? 0 : 2;
  return true;
}

std::vector<std::pair<int,double> >
Isospin::Components(const Flavour & f0,const Flavour & f1,int & twoI3) {
  std::vector<std::pair<int,double> > out;
  int Ia = 0, Ma = 0, Ib = 0, Mb = 0;
  twoI3 = 0;
  if (!Constituent(f0,Ia,Ma) || !Constituent(f1,Ib,Mb)) return out;
  twoI3 = Ma+Mb;
  for (int I=abs(Ia-Ib);I<=Ia+Ib;I+=2) {
    if (abs(twoI3)>I) continue;
    const double c = Spin_Coupling::CG(Ia,Ma,Ib,Mb,I,twoI3);
    if (c*c>1.e-12) out.push_back(std::make_pair(I,c*c));
  }
  return out;
}

int Isospin::GParity(const Flavour & fl,const Hadron_Entry & e) {
  if (fl.IsBaryon()) return 0;
  int q[6], qb[6];
  Content(fl,q,qb);
  for (int f=3;f<=5;f++) if (q[f]!=qb[f]) return 0;
  if (q[4]+q[5]>0) return 0;
  int twoI = 0, twoI3 = 0;
  Hadron(fl,e,twoI,twoI3);
  const int Cn = ((e.L+e.twoS/2)%2) ? -1 : 1;
  return ((twoI/2)%2) ? -Cn : Cn;
}

bool Isospin::GCluster(Cluster * cl) {
  const Flavour & a = (*cl)[0]->Flavour(), & b = (*cl)[1]->Flavour();
  if (!a.IsQuark() || !b.IsQuark() || a.IsAnti()==b.IsAnti()) return false;
  const long ka = long(a.Kfcode()), kb = long(b.Kfcode());
  return ka<=2 && kb<=2;
}

std::string Isospin::Family(const Flavour & fl,const Hadron_Entry & e) {
  int q[6], qb[6], twoI = 0, twoI3 = 0;
  Content(fl,q,qb);
  Hadron(fl,e,twoI,twoI3);
  std::ostringstream key;
  key<<e.multiname<<"|"<<twoI<<"|"<<(fl.IsBaryon() ? (fl.IsAnti() ? -1 : 1) : 0);
  for (int f=3;f<=5;f++) key<<"|"<<q[f]<<","<<qb[f];
  return key.str();
}

/*!
  Without a cluster isospin, or a channel that does not conserve it at
  all, every factor is 1: the rules only remove components.
*/
std::vector<double>
Isospin::ChannelFactors(Cluster * cl,const Hadron_Entry & h1,const Flavour & fl1,
                        const Hadron_Entry & h2,const Flavour & fl2,
                        const std::vector<std::pair<int,int> > & LS) {
  std::vector<double> f(LS.size(),1.);
  int I3 = 0, I1 = 0, M1 = 0, I2 = 0, M2 = 0;
  const std::vector<std::pair<int,double> > comps =
    Components((*cl)[0]->Flavour(),(*cl)[1]->Flavour(),I3);
  if (comps.empty() || !Hadron(fl1,h1,I1,M1) || !Hadron(fl2,h2,I2,M2) ||
      M1+M2!=I3) return f;
  const int G1 = GParity(fl1,h1), G2 = GParity(fl2,h2);
  const bool gr = GCluster(cl) && G1!=0 && G2!=0;
  const bool bose = Family(fl1,h1)==Family(fl2,h2);
  std::vector<double> w;
  double tot = 0.;
  for (const std::pair<int,double> & c : comps) {
    const double cg = Spin_Coupling::CG(I1,M1,I2,M2,c.first,I3);
    w.push_back(c.second*cg*cg);
    tot += w.back();
  }
  if (tot<=1.e-12) return f;
  for (size_t k=0;k<LS.size();k++) {
    double keep = 0.;
    for (size_t i=0;i<comps.size();i++)
      if (Allowed(cl,comps[i].first,gr ? G1*G2 : 0,bose,h1,h2,I1,I2,LS[k]))
        keep += w[i];
    f[k] = keep/tot;
  }
  return f;
}

bool Isospin::Allowed(Cluster * cl,const int & I,const int & G12,const bool & bose,
                      const Hadron_Entry & h1,const Hadron_Entry & h2,
                      const int & I1,const int & I2,const std::pair<int,int> & ls) {
  const int l = int(cl->L()), S = cl->TwoS()/2;
  if (G12!=0 && G12!=(((l+S+I/2)%2) ? -1 : 1)) return false;
  if (!bose) return true;
  const int e2 = 2*ls.first+h1.twoJ+h2.twoJ-ls.second+I1+I2-I;
  return (((e2/2)%2) ? -1 : 1)==((h1.twoJ%2) ? -1 : 1);
}

bool Isospin::SingleAllowed(Cluster * cl,const Hadron_Entry & h,const Flavour & fl) {
  int I3 = 0, Ih = 0, Mh = 0;
  const std::vector<std::pair<int,double> > comps =
    Components((*cl)[0]->Flavour(),(*cl)[1]->Flavour(),I3);
  if (comps.empty() || !Hadron(fl,h,Ih,Mh)) return true;
  bool found = false;
  for (const std::pair<int,double> & c : comps) if (c.first==Ih) found = true;
  if (!found) return false;
  const int G = GParity(fl,h);
  if (!GCluster(cl) || G==0) return true;
  const int l = int(cl->L()), S = cl->TwoS()/2;
  return G==(((l+S+Ih/2)%2) ? -1 : 1);
}
