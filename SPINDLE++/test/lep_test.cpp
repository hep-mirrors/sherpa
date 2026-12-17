// Toy LEP test of SPINDLE++: e+e- -> q qbar at 91.2 GeV with a toy
// kT-ordered gluon cascade in the large-Nc colour chain, then the production
// pipeline -- translation, the mass shift, gluon decays and cluster
// decays -- and a summary of the hadrons.  SET=key=value,... overrides any
// registered setting; ANALYSIS=1 there writes Spindle_Analysis/.
#include "SPINDLE++/Formation/Parton_Translator.H"
#include "ATOOLS/Phys/Blob.H"
#include "SPINDLE++/Formation/Singlet_Former.H"
#include "SPINDLE++/Formation/Singlet_Mass_Shifter.H"
#include "SPINDLE++/Formation/Gluon_Decayer.H"
#include "SPINDLE++/Decays/Cluster_Decays.H"
#include "SPINDLE++/Tools/Angular_Momentum.H"
#include "SPINDLE++/Tools/Formation_Time.H"
#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/Poincare.H"
#include <cstdio>
#include <ctime>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <map>
#include <string>
namespace ATOOLS { Random * ran = new Random(20260827); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE;
using namespace ATOOLS;

static double CurrentMass(const Flavour & f) {
  switch (f.Kfcode()) {
  case kf_d: return 0.0047; case kf_u: return 0.0022; case kf_s: return 0.093;
  case kf_c: return 1.27;   case kf_b: return 4.18;   case kf_gluon: return 0.;
  default: return f.Mass(); }
}

// --- toy cascade: split the chain repeatedly, kT-ordered, until kT < Q0 -------
/*!
  t = the squared scale at which this parton was produced -- what a real shower
  reports through Particle::tProd(), here the kt of the emission, so that
  formation_mode 2 has a scale to work with instead of Lambda.
*/
struct Parton { Flavour fl; Vec4D p; double t; };

static void Cascade(std::vector<Parton> & chain,double Q0,double Ecm) {
  double kt(Ecm/2.);
  while (true) {
    kt *= pow(ran->Get(),1./(6.0*std::max(log(kt/Q0),0.05)));   // toy Sudakov
    if (kt<Q0 || chain.size()>80) break;
    size_t i(size_t(ran->Get()*(chain.size()-1)));               // a dipole leg
    Vec4D pij(chain[i].p), pk(chain[i+1].p);
    double s(2.*(pij[0]*pk[0]-pij[1]*pk[1]-pij[2]*pk[2]-pij[3]*pk[3]));
    if (s<=0.) continue;
    double zt(ran->Get()), y(kt*kt/(zt*(1.-zt)*s));
    if (y<=0. || y>=1.) continue;
    // Catani-Seymour forward map: all three partons exactly on shell
    Vec4D Q(pij+pk);
    Poincare cms(Q);
    Vec4D a(pij); cms.Boost(a);
    Vec3D n{Vec3D(a)}; n = n/n.Abs();
    Vec3D t(std::fabs(n[0])>0.9?Vec3D(0,1,0):Vec3D(1,0,0));
    Vec3D e1(cross(n,t)); e1 = e1/e1.Abs();
    Vec3D e2(cross(n,e1));
    double phi(2.*M_PI*ran->Get());
    double ktv2(zt*(1.-zt)*y*s);
    Vec3D kv(sqrt(std::max(ktv2,0.))*(cos(phi)*e1+sin(phi)*e2));
    Vec4D ktv(0.,kv); cms.BoostBack(ktv);
    Vec4D pnew(zt*pij + ((1.-zt)*y)*pk + ktv);
    Vec4D g   ((1.-zt)*pij + (zt*y)*pk - ktv);
    Vec4D pknew((1.-y)*pk);
    if (pnew[0]<0.||g[0]<0.||pknew[0]<0.) continue;
    chain[i].p = pnew; chain[i+1].p = pknew;
    chain.insert(chain.begin()+i+1,Parton{Flavour(kf_gluon),g,kt*kt});
    // both legs of the dipole were re-made at this scale too
    chain[i].t = kt*kt; chain[i+1+1].t = kt*kt;
  }
}

//! SET=key=value,key=value: override registered settings
static void ApplySettings() {
  const char * e(getenv("SET"));
  if (e==NULL) return;
  std::string all(e);
  size_t pos(0);
  while (pos<all.size()) {
    size_t comma(all.find(',',pos));
    if (comma==std::string::npos) comma = all.size();
    const std::string kv(all.substr(pos,comma-pos));
    const size_t eq(kv.find('='));
    if (eq!=std::string::npos) {
      hadpars->Set(kv.substr(0,eq),atof(kv.substr(eq+1).c_str()));
      printf("  SET %s = %g\n",kv.substr(0,eq).c_str(),atof(kv.substr(eq+1).c_str()));
    }
    pos = comma+1;
  }
}

//! the hadron counts of the run
struct Summary {
  long ev=0, failed=0, had=0, charged=0, pi=0, K=0, baryons=0, V=0, P=0;
  long badp=0, badq=0, nb=0, nb88=0;
  double xb=0., xb2=0.;
  void Add(const Proto_Particle * h,Multiplet_Table & table) {
    const Flavour f(h->Flavour());
    const long k(long(f.Kfcode()));
    had++;
    if (f.IntCharge()!=0) charged++;
    if (k==211 || k==111) pi++;
    if (k==321 || k==311 || k==310 || k==130) K++;
    if (k>=1000 && k<10000) baryons++;
    const Hadron_Entry * e(table.Entry(f));
    if (e!=NULL && k<1000 && e->twoJ==2) V++;
    if (e!=NULL && k<1000 && e->twoJ==0) P++;
    bool bq(false);
    for (long q=k/10;q>0;q/=10) if (q%10==5) bq = true;
    if (bq && k>=100) { const double x(2.*h->Momentum()[0]/91.2); nb++; if (x>0.88) nb88++; xb += x; xb2 += x*x; }
  }
  void Print() const {
    const double n(Max(double(ev-failed),1.));
    printf("  events %ld, failed %ld\n",ev,failed);
    printf("  species: %.2f had/ev  %.2f charged  %.2f pi  %.2f K  %.3f baryons\n",
           had/n,charged/n,pi/n,K/n,baryons/n);
    printf("  V/P %.3f\n",P>0 ? double(V)/double(P) : 0.);
    if (nb>0)
      printf("  B hadrons: %ld, <x_E> = %.4f +- %.4f\n",nb,xb/nb,
             std::sqrt(Max(xb2/nb-std::pow(xb/nb,2),0.)/nb));
    if (nb>0) printf("  B hadrons above x_E 0.88: %.3f\n",double(nb88)/nb);
    printf("  momentum violations: %ld   charge violations: %ld\n",badp,badq);
  }
};

//! one event: the cascade, the pipeline, the checks
static bool Event(Singlet_Former & former,Singlet_Mass_Shifter & shifter,
                  Gluon_Decayer & decayer,Cluster_Decays & decays,
                  std::list<Singlet *> & singlets,Cluster_List & clusters,
                  std::list<Proto_Particle *> & hadrons) {
  const double Ecm(91.2), Q0(getenv("Q0") ? atof(getenv("Q0")) : 1.0);
  const kf_code flavs[5] = {kf_d,kf_u,kf_s,kf_c,kf_b};
  const Flavour q(flavs[size_t(ran->Get()*5)]);
  const double m(CurrentMass(q)), pz(sqrt(Max(sqr(Ecm/2.)-m*m,0.)));
  std::vector<Parton> chain{Parton{q,Vec4D(Ecm/2.,0.,0.,pz),Ecm*Ecm},
                            Parton{q.Bar(),Vec4D(Ecm/2.,0.,0.,-pz),Ecm*Ecm}};
  Cascade(chain,Q0,Ecm);
  //! the chain as shower partons on one colour line, through the production
  //! path: q (c1,0), g (c_{i+1},c_i), ..., qbar (0,c_n)
  Blob blob;
  std::vector<Particle *> parts;
  for (size_t i=0;i<chain.size();i++) {
    Particle * p(new Particle(-1,chain[i].fl,chain[i].p));
    p->SetTProd(chain[i].t);
    p->SetFlow(1,i+1<chain.size() ? 501+i : 0);
    p->SetFlow(2,i>0 ? 500+i : 0);
    parts.push_back(p);
    blob.AddToInParticles(p);
  }
  const bool ok(former(&blob) && shifter() && decayer(&singlets) &&
                decays());
  for (Particle * p : parts) delete p;
  return ok;
}

int main(int argc,char** argv) {
  const size_t NEV(argc>1 ? atoi(argv[1]) : 2000);
  ApplySettings();
  Multiplet_Table table; table.Init();
  Formation_Time formtime; formtime.Init();
  Parton_Translator translator(&formtime); translator.Init();
  std::list<Singlet *> singlets;
  Cluster_List clusters;
  std::list<Proto_Particle *> hadrons;
  Singlet_Former former(&singlets,&translator); former.Init();
  Singlet_Mass_Shifter shifter(&singlets,&hadrons); shifter.Init();
  Split_Tools tools; tools.Init(&formtime);
  Gluon_Decayer decayer(&clusters); decayer.Init(tools);
  Angular_Momentum::Init();
  Cluster_Decays decays(&clusters,&hadrons);
  decays.Init(&table);
  Spindle_Analysis::Instance().Init(hadpars->Switch("analysis"));
  Summary sum;
  for (size_t ev=0;ev<NEV;ev++) {
    sum.ev++;
    const clock_t t0(clock());
    const bool ok(Event(former,shifter,decayer,decays,singlets,clusters,hadrons));
    const double dt(double(clock()-t0)/CLOCKS_PER_SEC);
    if (dt>1.) printf("  event %zu took %.1f s\n",ev,dt);
    if (!ok) sum.failed++;
    Vec4D ptot(0.,0.,0.,0.); int qtot(0);
    for (Proto_Particle * h : hadrons) {
      ptot += h->Momentum(); qtot += h->Flavour().IntCharge();
      if (ok) sum.Add(h,table);
    }
    if (ok && Vec3D(ptot).Abs()+std::fabs(ptot[0]-91.2)>1.e-6) sum.badp++;
    if (ok && qtot!=0) sum.badq++;
    for (Proto_Particle * h : hadrons) delete h;
    hadrons.clear();
    for (Singlet * x : singlets) delete x;
    singlets.clear();
    Cluster::DeleteAll(clusters);
  }
  sum.Print();
  Spindle_Analysis::Instance().Write();
  return 0;
}
