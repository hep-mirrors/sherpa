#include "SPINDLE++/Formation/Gluon_Ring_Decay.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Org/Message.H"

using namespace SPINDLE;
using namespace ATOOLS;

Gluon_Ring_Decay::Gluon_Ring_Decay() :
  p_table(NULL) {}

void Gluon_Ring_Decay::Init(Multiplet_Table * table) {
  if (table==NULL) {
    msg_Error()<<METHOD<<": no Multiplet_Table -- Spindle must own one and"
               <<" pass it in.\n";
    return;
  }
  p_table = table;
  m_neutral.clear();
  const std::vector<Hadron_Entry> & E = p_table->Entries();
  for (size_t i=0;i<E.size();i++)
    if (!E[i].baryon && E[i].q1==E[i].q2) m_neutral.push_back(&E[i]);
  msg_Info()<<"SPINDLE Gluon_Ring_Decay: "<<m_neutral.size()
            <<" flavour-neutral hadrons available.\n";
}

bool Gluon_Ring_Decay::IsRing(Singlet * s) {
  if (!s || s->empty()) return false;
  for (Singlet::iterator it=s->begin();it!=s->end();it++)
    if (!(*it)->Flavour().IsGluon()) return false;
  return true;
}

//! isotropic two-body decay of P -- a ring has no orientation to decay along
void Gluon_Ring_Decay::TwoBody(const Vec4D & P,const double & m1,const double & m2,
                               Vec4D & p1,Vec4D & p2) const {
  double s = Max(P.Abs2(),0.), rs = sqrt(s);
  double lam = (s-sqr(m1+m2))*(s-sqr(m1-m2));
  double q = sqrt(Max(lam,0.))/(2.*rs);
  double ct = 2.*ran->Get()-1., st = sqrt(Max(1.-ct*ct,0.)), phi = 2.*M_PI*ran->Get();
  Vec3D n(st*cos(phi),st*sin(phi),ct);
  p1 = Vec4D(sqrt(m1*m1+q*q), q*n);
  Poincare(P).BoostBack(p1);
  p2 = P-p1;                                  // exact by construction
}

/*!
  A low-mass exit, in order: two flavour-neutral hadrons, the heaviest pair
  that fits; else the heaviest neutral hadron and a photon; else two photons,
  always possible.  A ring above 2 GeV that no gluon split could open is
  reported.
*/
bool Gluon_Ring_Decay::operator()(Singlet * s,std::vector<Flavour> & fl,
                                  std::vector<Vec4D> & p) {
  fl.clear(); p.clear();
  const Vec4D P = s->Momentum();
  if (P.Abs2()<=0.) return false;
  const double M = sqrt(P.Abs2());
  if (M>2.) msg_Error()<<METHOD<<": gluon ring of mass "<<M
                       <<" GeV could not be cut open and takes the low-mass exit.\n";
  const Hadron_Entry * a = NULL, * b = NULL;
  const Flavour gam = kf_photon;
  if (HeaviestPair(M,a,b)) Emit(P,a->flav,a->mass,b->flav,b->mass,fl,p);
  else if (const Hadron_Entry * h = HeaviestSingle(M)) Emit(P,h->flav,h->mass,gam,0.,fl,p);
  else Emit(P,gam,0.,gam,0.,fl,p);
  return true;
}

bool Gluon_Ring_Decay::HeaviestPair(const double & M,const Hadron_Entry * & a,
                                    const Hadron_Entry * & b) const {
  double best = -1.;
  for (size_t i=0;i<m_neutral.size();i++)
    for (size_t j=i;j<m_neutral.size();j++) {
      const double tot = m_neutral[i]->mass+m_neutral[j]->mass;
      if (tot>=M || tot<=best) continue;
      best = tot; a = m_neutral[i]; b = m_neutral[j];
    }
  return a!=NULL && b!=NULL;
}

const Hadron_Entry * Gluon_Ring_Decay::HeaviestSingle(const double & M) const {
  const Hadron_Entry * h = NULL;
  for (const Hadron_Entry * e : m_neutral)
    if (e->mass<M && (h==NULL || e->mass>h->mass)) h = e;
  return h;
}

void Gluon_Ring_Decay::Emit(const Vec4D & P,const Flavour & f1,const double & m1,
                            const Flavour & f2,const double & m2,
                            std::vector<Flavour> & fl,std::vector<Vec4D> & p) const {
  Vec4D p1, p2;
  TwoBody(P,m1,m2,p1,p2);
  fl.push_back(f1); fl.push_back(f2);
  p.push_back(p1); p.push_back(p2);
}
