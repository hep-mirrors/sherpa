#include "SPINDLE++/Tools/Endpoint_Emission.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Message.H"
#include "SPINDLE++/Tools/Formation_Time.H"

using namespace SPINDLE;
using namespace ATOOLS;

Endpoint_Emission::Endpoint_Emission() :
  p_formation(NULL), p_emission(NULL), m_entangle(true), m_pairmodel(0), m_pair3p0kt2(1.), m_spinrot(true),
  m_sampled(true) {}

void Endpoint_Emission::Init(const Formation_Time & formation,
                             const Cluster_Emission & emission) {
  m_classifier.Init();
  p_formation = &formation;
  p_emission = &emission;
  m_spin.Init();
  m_entangle = hadpars->Switch("pair_entanglement");
  m_pairmodel  = hadpars->Option("pair_spin_model");
  m_pair3p0kt2 = hadpars->Get("pair_3p0_kt2");
  m_spinrot    = hadpars->Switch("spin_recoil_rotation");
  m_sampled    = hadpars->Switch("endpoint_sampled");
}

bool Endpoint_Emission::TwoBody(const Vec4D & Q,const double & m1,
                                const double & m2,const Vec3D & n,
                                Vec4D & p1,Vec4D & p2) {
  double S = Q.Abs2();
  if (S<=0.) return false;
  double rs = sqrt(S);
  if (rs<m1+m2) return false;
  double e1 = (S+m1*m1-m2*m2)/(2.*rs);
  double q2 = e1*e1-m1*m1;
  if (q2<0.) return false;
  double q = sqrt(q2), na = n.Abs();
  if (na<1.e-12) return false;
  Vec3D u = n/na;
  p1 = Vec4D(e1,q*u);
  p2 = Vec4D(rs-e1,(-q)*u);
  Poincare rest(Q);
  rest.BoostBack(p1);
  rest.BoostBack(p2);
  return true;
}

double Endpoint_Emission::SideMass(const Split_Choice & c,
                                   const Split_Classifier::Trio & geo,
                                   const double & mf2,const double & z,
                                   const bool & left) const {
  const Flavour & h = left?c.m_hl:c.m_hr;
  if (h.Kfcode()!=kf_none) return h.HadMass();
  double m2 = left ? Split_Classifier::MassL2(geo,mf2,z,0.)
                   : Split_Classifier::MassR2(geo,mf2,z,0.);
  return (m2>0.) ? sqrt(m2) : -1.;
}

/*!
  A cluster side opened into its two constituents.

  The side has a fixed mass and holds the spectator and the gluon daughter, so
  this is again a two-body decay with the direction fixed by kT = 0 -- the
  daughter along the gluon, the spectator opposite.  The spectator keeps its
  flavour and mass and is given the new momentum; the daughter is new.
*/
bool Endpoint_Emission::SideKinematics(const Proto_Particle * spec,
                                       const Vec4D & pside,
                                       const Flavour & popped,
                                       const Vec3D & axis,Flavour & fd,
                                       double & md,Vec4D & pd,
                                       Vec4D & pn) const {
  fd = Hadron_Emission::Partner(spec->Flavour(),popped);
  md = hadpars->KinMass(fd);
  return TwoBody(pside,md,spec->CurrentMass(),axis,pd,pn);
}

Proto_Particle * Endpoint_Emission::MakeDaughter(const Flavour & fd,
                                                const double & md,
                                                const Vec4D & pd) const {
  Proto_Particle * d = new Proto_Particle(fd,pd);
  d->SetCurrentMass(md);
  return d;
}

Cluster * Endpoint_Emission::FinishSide(Proto_Particle * spec,
                                        Proto_Particle * d,const Vec4D & pn,
                                        const double & s2,
                                        const Proto_Particle * gluon,
                                        const Vec4D & Q) const {
  Spin_Transport::Move(spec,pn,Q,m_spinrot);
  //! the new daughter starts where the gluon was; the spectator stays where it is
  const double kt2 =
    Splitting_Kinematics::PairKT2(d->Momentum(),spec->Momentum());
  (*p_formation)(d,gluon,s2,kt2,s2);
  Cluster * cl = new Cluster(spec,d);
  m_spin(cl);
  return cl;
}

/*!
  Both daughters, before either side is finished, so that a 3P0 pair is
  linked before the first of its clusters is given its spin.  Otherwise each
  takes the helicity PairHelicities chose; a helicity its spin cannot carry
  is reported.  A daughter the kernel could not decide is left unpolarised.
*/
void Endpoint_Emission::MakeDaughters(const Split_Choice & c,
                                      const bool & hl,const bool & hr,
                                      const Flavour & fdl,const Flavour & fdr,
                                      const double & mdl,const double & mdr,
                                      const Vec4D & pdl,const Vec4D & pdr,
                                      const Proto_Particle * gluon,
                                      Proto_Particle * & dl,
                                      Proto_Particle * & dr) const {
  dl = hl ? NULL : MakeDaughter(fdl,mdl,pdl);
  dr = hr ? NULL : MakeDaughter(fdr,mdr,pdr);
  int l2 = 0, r2 = 0;
  const int how = PairHelicities(c,hl,hr,fdl,fdr,pdl,pdr,mdl,mdr,gluon,l2,r2);
  if (how==1) { Pair_Spin::Link3P0(dl,dr,pdl,pdr); return; }
  if (how==2) return;
  if (how==3) {
    if (Pair_Spin::LinkPerturbative(gluon,dl,pdl,dr,pdr)) return;
    if (!Pair_Kernel::Draw(1,gluon,pdl,pdr,mdl,mdr,l2,r2)) return;
  }
  SetHelicities(dl,l2);
  SetHelicities(dr,r2);
}

//! a daughter's helicity, reported if its spin cannot carry it
void Endpoint_Emission::SetHelicities(Proto_Particle * d,const int & lam2) const {
  if (d==NULL) return;
  if (!Spin_Coupling::Carries(Spin_Coupling::TwoSpin(d->Flavour()),lam2))
    msg_Error()<<METHOD<<": daughter "<<d->Flavour()<<" given 2lam = "<<lam2
               <<", which its spin cannot carry.\n";
  d->SetHelicity(lam2);
}

/*!
  The helicities the choice did not fix.

  CC has no hadron on either side, so nothing constrains the two daughters
  and Split_Classifier leaves both at 0 to say so.  For a quark or
  vector-diquark pair both come from the polarised g -> q qbar or V -> VV
  kernel (Pair_Kernel), at the pair's own z and kT: the kT = 0 of this
  construction is relative to each side's axis, not to the pair.  A scalar
  pair carries none.  Where the classifier fixed the signs, for a hadron
  formed directly, the daughters take those.  A side that is a hadron gets
  no daughter and keeps 0.
*/
int Endpoint_Emission::PairHelicities(const Split_Choice & c,
                                       const bool & hl,const bool & hr,
                                       const Flavour & fdl,
                                       const Flavour & fdr,
                                       const Vec4D & pdl,const Vec4D & pdr,
                                       const double & mdl,const double & mdr,
                                       const Proto_Particle * gluon,
                                       int & l2,int & r2) const {
  l2 = r2 = 0;
  const int laml = c.m_lamleft, lamr = c.m_lamright;
  const int s2 = hl ? 0 : Spin_Coupling::TwoSpin(fdl);
  if (!hl && !hr && laml==0 && lamr==0 && (s2==1 || s2==2)) {
    if (Pair_Spin::Applies3P0(m_pairmodel,s2,
                              Splitting_Kinematics::PairKT2(pdl,pdr),
                              m_pair3p0kt2)) return 1;
    if (s2==1 && m_entangle) return 3;
    return Pair_Kernel::Draw(s2,gluon,pdl,pdr,mdl,mdr,l2,r2) ? 0 : 2;
  }
  int sl = laml, sr = lamr;
  if (sl==0 || sr==0) { sl = (ran->Get()<0.5) ? 1 : -1; sr = -sl; }
  if (!hl) l2 = Spin_Coupling::Transverse(fdl,sl);
  if (!hr) r2 = Spin_Coupling::Transverse(fdr,sr);
  return 0;
}

bool Endpoint_Emission::operator()(Proto_Particle * left,
                                   Proto_Particle * gluon,
                                   Proto_Particle * right,
                                   Cluster_List & clusters,
                                   std::list<Proto_Particle *> & hadrons) const {
  if (left==NULL || gluon==NULL || right==NULL) return false;
  if (m_sampled && SampledCC(left,gluon,right,NULL,clusters)) {
    Spindle_Analysis::Instance().FillStaged("endpoint",
                                            double(int(Split_Type::CC)));
    Record(left,gluon,right,0);
    return true;
  }
  const Split_Choice c = Choose(left,gluon,right);
  if (c.m_type==Split_Type::none) return false;
  return Make(left,gluon,right,c,clusters,hadrons);
}

/*!
  The classifier's choice, recorded per stage for the analysis.
*/
Split_Choice Endpoint_Emission::Choose(Proto_Particle * left,
                                       Proto_Particle * gluon,
                                       Proto_Particle * right) const {
  const Split_Choice c = m_classifier.Select(left,gluon,right);
  if (c.m_type!=Split_Type::none)
    Spindle_Analysis::Instance().FillStaged("endpoint",double(int(c.m_type)));
  return c;
}

/*!
  The choice built: two clusters as a sampled splitting at the choice's
  flavour, unless endpoint_sampled has already tried that, and the two-body
  construction at kT = 0 if it fails and for everything else.
*/
bool Endpoint_Emission::Make(Proto_Particle * left,Proto_Particle * gluon,
                             Proto_Particle * right,const Split_Choice & c,
                             Cluster_List & clusters,
                             std::list<Proto_Particle *> & hadrons) const {
  const Split_Classifier::Trio geo = Split_Classifier::Geometry(left,gluon,right);
  if (!geo.Valid()) return false;
  if (c.m_type==Split_Type::CC && !m_sampled &&
      SampledCC(left,gluon,right,&c.m_popped,clusters)) {
    Record(left,gluon,right,0);
    return true;
  }
  Record(left,gluon,right,c.m_type==Split_Type::CC ? 1 : 2);
  return TwoBodyEndpoint(left,gluon,right,c,geo,clusters,hadrons);
}

/*!
  Route 0 two clusters, sampled with kT; 1 two clusters at kT = 0; 2 a
  hadron side.
*/
void Endpoint_Emission::Record(Proto_Particle * left,Proto_Particle * gluon,
                               Proto_Particle * right,const int & route) const {
  const Vec4D Q = left->Momentum()+gluon->Momentum()+right->Momentum();
  Spindle_Analysis::Instance().FillEndpoint(route,Q);
}

/*!
  Two clusters as a sampled splitting at flavour f, or one drawn by its
  popping weight if f is NULL: the gluon splits against one of its
  neighbours chosen at random, the other daughter joining the other; with
  endpoint_sampled the other neighbour as spectator if that fails.
*/
bool Endpoint_Emission::SampledCC(Proto_Particle * left,Proto_Particle * gluon,
                                  Proto_Particle * right,const Flavour * f,
                                  Cluster_List & clusters) const {
  const bool first = ran->Get()<0.5;
  for (const bool lspec : {first,!first}) {
    if (lspec!=first && !m_sampled) break;
    Cluster * cs = NULL, * co = NULL;
    if (!p_emission->EndpointSplit(lspec ? left : right,gluon,
                                  lspec ? right : left,f,cs,co))
      continue;
    clusters.push_back(cs);
    clusters.push_back(co);
    return true;
  }
  return false;
}

/*!
  The two-body construction at kT = 0: the left object along the left
  spectator's direction, z drawn in the CC window or fixed by the hadron;
  each side then a hadron or a cluster.
*/
bool Endpoint_Emission::TwoBodyEndpoint(Proto_Particle * left,Proto_Particle * gluon,
                                        Proto_Particle * right,const Split_Choice & c,
                                        const Split_Classifier::Trio & geo,
                                        Cluster_List & clusters,
                                        std::list<Proto_Particle *> & hadrons) const {
  const double mf2 = sqr(hadpars->KinMass(c.m_popped));
  const double z = (c.m_zmax>c.m_zmin) ? c.m_zmin+(c.m_zmax-c.m_zmin)*ran->Get()
                                       : c.m_zmin;
  const double ml = SideMass(c,geo,mf2,z,true);
  const double mr = SideMass(c,geo,mf2,z,false);
  if (ml<0. || mr<0.) return false;
  const Vec4D Q = left->Momentum()+gluon->Momentum()+right->Momentum();
  Vec4D pl,pr;
  if (!TwoBody(Q,ml,mr,Vec3D(left->Momentum()),pl,pr)) return false;
  const Vec3D axis = gluon->Momentum();
  const bool hl = c.m_hl.Kfcode()!=kf_none, hr = c.m_hr.Kfcode()!=kf_none;
  Flavour fdl, fdr; double mdl = 0., mdr = 0.; Vec4D pdl, pnl, pdr, pnr;
  if (!hl && !SideKinematics(left,pl,c.m_popped,axis,fdl,mdl,pdl,pnl))
    return false;
  if (!hr && !SideKinematics(right,pr,c.m_popped,(-1.)*axis,fdr,mdr,pdr,pnr))
    return false;
  Proto_Particle * dl = NULL, * dr = NULL;
  MakeDaughters(c,hl,hr,fdl,fdr,mdl,mdr,pdl,pdr,gluon,dl,dr);
  AddSide(left,hl,c.m_hl,pl,dl,pnl,gluon,Q,clusters,hadrons);
  AddSide(right,hr,c.m_hr,pr,dr,pnr,gluon,Q,clusters,hadrons);
  return true;
}

//! one side: a hadron where its two partons were, which consumes the
//! spectator, or the cluster, which takes it over
void Endpoint_Emission::AddSide(Proto_Particle * spec,const bool & ishadron,
                                const Flavour & h,const Vec4D & p,
                                Proto_Particle * d,const Vec4D & pn,
                                Proto_Particle * gluon,const Vec4D & Q,
                                Cluster_List & clusters,
                                std::list<Proto_Particle *> & hadrons) const {
  if (!ishadron) {
    clusters.push_back(FinishSide(spec,d,pn,p.Abs2(),gluon,Q));
    return;
  }
  hadrons.push_back(new Proto_Particle(h,p));
  Spindle_Analysis::Instance().
    FillHadron(long(h.Kfcode()),Spindle_Analysis::Origin::endpoint,p);
  hadrons.back()->SetPosition(Proto_Particle::MeanPosition({spec,gluon}));
  hadrons.back()->Inherit(spec);
  //! the spectator is now part of the hadron
  delete spec;
}
