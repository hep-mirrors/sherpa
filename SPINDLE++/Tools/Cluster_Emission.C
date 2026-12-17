#include "SPINDLE++/Tools/Cluster_Emission.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/MathTools.H"

using namespace SPINDLE;
using namespace ATOOLS;

Cluster_Emission::Cluster_Emission() :
  p_dtransitions(NULL), p_stransitions(NULL), p_splitter(NULL),
  m_pairmodel(0), m_pair3p0kt2(1.), m_spinrot(true),
  m_entangle(true) {}

/*!
  Built on the shared splitter.
*/
void Cluster_Emission::Init(const Gluon_Splitter & splitter) {
  p_dtransitions = hadpars->GetDoubleTransitions();
  p_stransitions = hadpars->GetSingleTransitions();
  p_splitter = &splitter;
  m_spin.Init();
  m_pairmodel  = hadpars->Option("pair_spin_model");
  m_spinrot    = hadpars->Switch("spin_recoil_rotation");
  m_entangle   = hadpars->Switch("pair_entanglement");
  m_pair3p0kt2 = hadpars->Get("pair_3p0_kt2");
}

/*!
  The lightest two-hadron mass of the spectator's content with f; -1 if
  there is none.
*/
double Cluster_Emission::TwoHadronMass(const Flavour & spec,
                                       const Flavour & f) const {
  if (p_dtransitions==NULL) return -1.;
  return p_dtransitions->GetLightestMass(
           Flavour_Tools::OrderedPair(spec,Flavour_Tools::Partner(spec,f)));
}

/*!
  The cluster and the surviving daughter.

  Helicity is conserved along the quark line, so the two daughters are
  opposite; which one is which is settled by the cluster's own decay.  The
  production points matter as much as the momenta: without them the cluster's
  two constituents have no transverse separation and Angular_Momentum assigns
  no l at all.
*/
void Cluster_Emission::Assemble(Proto_Particle * spec,Proto_Particle * gluon,
                                const Split_Result & split,
                                Cluster * & cluster,
                                Proto_Particle * & daughter) const {
  Proto_Particle * b = NULL;
  MakePair(spec,gluon,Flavour_Tools::Partner(spec->Flavour(),split.f),
           split,b,daughter);
  cluster = new Cluster(spec,b);
  //! after Place, which gives the constituents the separation the triad needs
  m_spin(cluster);
}

/*!
  The daughters on shell, the spectator moved with its spin, the pair's
  spins and production points: everything of a split but the cluster.
*/
void Cluster_Emission::MakePair(Proto_Particle * spec,Proto_Particle * gluon,
                                const Flavour & bf,const Split_Result & split,
                                Proto_Particle * & b,
                                Proto_Particle * & a) const {
  b = new Proto_Particle(bf,split.pb);
  b->SetCurrentMass(hadpars->KinMass(b->Flavour()));
  Spin_Transport::Move(spec,split.psn,spec->Momentum()+gluon->Momentum(),
                       m_spinrot);
  a = new Proto_Particle(b->Flavour().Bar(),split.pa);
  a->SetCurrentMass(hadpars->KinMass(a->Flavour()));
  Pair_Spin::Assign(gluon,b,a,split.pb,split.pa,b->CurrentMass(),
                    a->CurrentMass(),
                    Splitting_Kinematics::PairKT2(split.pb,split.pa),
                    m_pairmodel,m_pair3p0kt2,m_entangle);
  p_splitter->Place(b,a,gluon,(split.pa+split.pb).Abs2(),split.s);
}

/*!
  No cluster is made with the spectator, so no threshold: a split the
  kinematics allows is accepted.
*/
bool Cluster_Emission::DrawPair(Proto_Particle * spec,Proto_Particle * gluon,
                                const std::vector<Proto_Particle *> * system,
                                Split_Result & split) const {
  if (spec==NULL || gluon==NULL || !gluon->Flavour().IsGluon()) return false;
  const Split_Threshold none = [](const Flavour &)->double { return 1.e-9; };
  const Split_Accept yes = [](const Split_Result &)->bool { return true; };
  Split_Request request(gluon,spec,none,yes);
  request.system = system;
  return (*p_splitter)(request,split);
}

/*!
  The formation split against the two-hadron threshold of the cluster it
  makes; in the virtual mass a third parton of the system has to make its
  own cluster with the other daughter.
*/
bool Cluster_Emission::DrawCluster(Proto_Particle * spec,Proto_Particle * gluon,
                                   const std::vector<Proto_Particle *> * system,
                                   Split_Result & split) const {
  if (spec==NULL || gluon==NULL || !gluon->Flavour().IsGluon()) return false;
  const Split_Threshold threshold =
    [this,spec](const Flavour & f)->double {
      return TwoHadronMass(spec->Flavour(),f);
    };
  const Proto_Particle * third = NULL;
  if (system!=NULL &&
      system->size()==3)
    for (Proto_Particle * p : *system) if (p!=spec && p!=gluon) third = p;
  const Split_Accept accept = [this,spec,third](const Split_Result & r) {
    return ThirdClears(spec,third,r);
  };
  Split_Request request(gluon,spec,threshold,accept);
  request.system = system;
  return (*p_splitter)(request,split);
}

/*!
  The third parton and the daughter pa above their two-hadron threshold;
  true without a third.
*/
bool Cluster_Emission::ThirdClears(const Proto_Particle * spec,
                                   const Proto_Particle * third,
                                   const Split_Result & split) const {
  if (third==NULL || p_dtransitions==NULL) return true;
  const Flavour af = Flavour_Tools::Partner(spec->Flavour(),split.f).Bar();
  const double m3 =
    p_dtransitions->GetLightestMass(
      Flavour_Tools::OrderedPair(third->Flavour(),af));
  return m3>0. && sqrt(Max((third->Momentum()+split.pa).Abs2(),0.))>=m3;
}

void Cluster_Emission::BuildCluster(Proto_Particle * spec,
                                    Proto_Particle * gluon,
                                    const Split_Result & split,
                                    Cluster * & cluster,
                                    Proto_Particle * & daughter) const {
  Assemble(spec,gluon,split,cluster,daughter);
}

/*!
  The last gluon of a chain split, for the endpoint, at the flavour f or,
  if f is NULL, at one drawn as in every other split, in the mode
  gluon_split_mode says: in the virtual mass the three partons
  pay, in the dipole `spec` recoils and `other` is untouched.  The daughter
  on the spectator's side forms its cluster with it, the other joins
  `other`, and both clusters must clear their two-hadron thresholds.  `co`
  is given its spin after `cs`, so a linked pair is resolved in that order.
*/
bool Cluster_Emission::EndpointSplit(Proto_Particle * spec,
                                     Proto_Particle * gluon,
                                     Proto_Particle * other,const Flavour * f,
                                     Cluster * & cs,Cluster * & co) const {
  cs = co = NULL;
  if (spec==NULL || gluon==NULL || other==NULL) return false;
  const double s = (spec->Momentum()+gluon->Momentum()).Abs2();
  if (s<=0. || sqrt(s)<=spec->CurrentMass()) return false;
  if (f!=NULL && (TwoHadronMass(other->Flavour(),*f)<=0. ||
                  TwoHadronMass(spec->Flavour(),*f)<=0.)) return false;
  const Split_Threshold threshold = [this,spec](const Flavour & fl)->double {
    return TwoHadronMass(spec->Flavour(),fl);
  };
  const Split_Accept accept = [this,other](const Split_Result & r)->bool {
    const double mother = TwoHadronMass(other->Flavour(),r.f);
    return mother>0. &&
           sqrt(Max((other->Momentum()+r.pa).Abs2(),0.))>=mother;
  };
  const std::vector<Proto_Particle *> system{spec,gluon,other};
  Split_Request request(gluon,spec,threshold,accept);
  request.system = &system;
  request.fixed  = f;
  Split_Result split;
  if (!(*p_splitter)(request,split)) return false;
  Proto_Particle * daughter = NULL;
  Assemble(spec,gluon,split,cs,daughter);
  co = new Cluster(other,daughter);
  m_spin(co);
  return true;
}
