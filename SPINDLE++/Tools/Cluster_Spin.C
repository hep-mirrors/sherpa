#include "SPINDLE++/Tools/Cluster_Spin.H"
#include "SPINDLE++/Tools/Spindle_Analysis.H"
#include "SPINDLE++/Tools/Pair_Spin.H"
#include "SPINDLE++/Tools/Spin_Transport.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "SPINDLE++/Tools/Spin_Coupling.H"
#include <complex>
#include <vector>
#include "ATOOLS/Math/Random.H"
#include "ATOOLS/Org/Message.H"
#include <cmath>

using namespace SPINDLE;
using namespace ATOOLS;

Cluster_Spin::Cluster_Spin() :
  m_lcapmode(0),
  m_lcapradius(1./0.1973269804), m_isotropic(false) {}

void Cluster_Spin::Init() {
  m_isotropic  = (hadpars->Option("position_smearing_mode")==1);
  m_lcapmode   = hadpars->Option("orbital_cap");
  //! the radius is given in fm, used in 1/GeV
  m_lcapradius = hadpars->Get("orbital_cap_radius")/0.1973269804;
}

/*!
  Classically l = |b x p*| <= p* R for constituents within R of each other.
*/
size_t Cluster_Spin::LCap(const Angular_Momentum & am) const {
  if (m_lcapmode==0) return Angular_Momentum::LMax();
  const double lc = std::floor(am.PStar()*m_lcapradius);
  if (!(lc>=0.)) return 0;
  return size_t(Min(lc,double(Angular_Momentum::LMax())));
}

void Cluster_Spin::Orbitals(Cluster * cl,std::vector<int> & ls,
                            std::vector<double> & pl) const {
  ls.clear(); pl.clear();
  const Angular_Momentum & am = cl->AngularMomentum();
  if (!am.Valid() || am.Waves().empty()) {
    ls.push_back(int(cl->L())); pl.push_back(1.);
    return;
  }
  const std::vector<double> & w = am.Waves();
  const size_t cap = Min(LCap(am),w.size()-1);
  double tot = 0.;
  for (size_t l=0;l<=cap;l++) tot += w[l];
  if (tot<=0.) { ls.push_back(int(cl->L())); pl.push_back(1.); return; }
  double sum = 0.;
  for (size_t l=0;l<=cap && sum<1.-1.e-4;l++) {
    if (w[l]<=0.) continue;
    ls.push_back(int(l)); pl.push_back(w[l]/tot);
    sum += w[l]/tot;
  }
}

std::complex<double> Cluster_Spin::OrbitalAmplitude(const size_t & l,const int & m,
                                                   const double & pm) {
  const double d = Spin_Coupling::WignerD(2*int(l),2*m,0,M_PI/2.);
  const double ph = -0.5*M_PI*m;
  return std::sqrt(pm)*(d<0. ? -1. : 1.)*std::complex<double>(std::cos(ph),std::sin(ph));
}

std::vector<std::complex<double> >
Cluster_Spin::StateAmplitudes(Cluster * cl,const size_t & l,const int & J2) {
  typedef std::complex<double> C;
  const int n = J2+1, S2 = cl->TwoS(), MS2 = cl->TwoMS(), L2 = 2*int(l);
  std::vector<C> a(size_t(Max(n,0)),C(0.));
  if (n<=0) return a;
  const Angular_Momentum & am = cl->AngularMomentum();
  const std::vector<double> pm = am.Valid() ? am.MWeights(l) : std::vector<double>(1,1.);
  double norm = 0.;
  for (size_t i=0;i<pm.size();i++) {
    const int m = am.Valid() ? -int(l)+2*int(i) : cl->M(), MJ2 = 2*m+MS2;
    if (abs(MJ2)>J2 || pm[i]<=0.) continue;
    const double cg = Spin_Coupling::CG(L2,2*m,S2,MS2,J2,MJ2);
    if (cg!=0.) a[size_t((J2-MJ2)/2)] += OrbitalAmplitude(l,m,pm[i])*cg;
  }
  for (const C & x : a) norm += std::norm(x);
  if (norm>0.) {
    for (C & x : a) x /= std::sqrt(norm);
    return a;
  }
  const int MJ2 = Max(-J2,Min(J2,2*cl->M()+MS2));
  a[size_t((J2-MJ2)/2)] = 1.;
  return a;
}

/*!
  The relative coordinate of two partons with position spreads s0, s1 (per
  component) and momentum spreads 1/(2 s_i) has
      Dx^2 = s0^2 + s1^2,   Dp^2 = w0^2/(4 s0^2) + w1^2/(4 s1^2),
  with w0 = E1* / (E0* + E1*) and w1 = E0* / (E0* + E1*) the weights
  that p* = w0 p0 - w1 p1 takes in the rest frame (the reduced-mass
  weights, with energies for masses).
  Dx Dp >= 1/2, with equality only for equal s and E: otherwise, once the
  pair's centre of mass is traced out, the relative state is mixed.
  It is written as pure minimum-uncertainty packets of width
      sigma = 1/(2 Dp)
  whose centres are spread classically by delta^2 = Dx^2 - sigma^2 per
  component.  Prob(l) is linear in the density matrix, so every such
  decomposition gives the same Prob(l); this one leaves the momentum centre
  at the kinematic p*.  For equal s and E, delta = 0 and sigma^2 = s0^2+s1^2.
  A parton with no recorded smearing is taken as sharp: it adds to neither.
  Free evolution leaves Prob(l) as it is -- H depends on |p*| only and
  commutes with the relative L -- so the packet's spreading between
  production and cluster formation needs no correction.
*/

double Cluster_Spin::Width(Cluster * cl,const double & b,
                           const double & p) const {
  return std::sqrt(b/(2.*p));
}

bool Cluster_Spin::AssignOrbital(Cluster * cl,size_t & l,int & m) const {
  Angular_Momentum & am = cl->AngularMomentum();
  l = 0; m = 0;
  const bool oriented = SetClusterGeometry(cl,am);
  Spindle_Analysis & ana = Spindle_Analysis::Instance();
  if (oriented) {
    const double sigma = Width(cl,am.BPerp(),am.PStar());
    //! no width only happens for a centred packet, whose limit is l = 0
    if (sigma>0. ? am.SetWidth(sigma) : am.SetSWave()) {
      l = am.SampleL(LCap(am));
      m = am.SampleM(l);
    }
    const int how = sigma<=0. ? 1 :
                    (am.Beyond() ? 4 : (am.Truncated() ? 3 : 0));
    ana.FillOrbital(how,am.BPerp(),am.PStar(),sigma,am.LBar(),
                    Vec3D((*cl)[0]->Position()).Abs(),
                    Vec3D((*cl)[1]->Position()).Abs());
  }
  else ana.FillOrbital(2,0.,0.,0.,0.,0.,0.);
  cl->SetLM(l,m);
  return oriented;
}

/*!
  b and p*, from positions drawn from the partons' packets.
*/
bool Cluster_Spin::SetClusterGeometry(Cluster * cl,Angular_Momentum & am) const {
  Proto_Particle * a = (*cl)[0], * b = (*cl)[1];
  return am.SetGeometry(a->Position()+Drawn(a),a->Momentum(),
                        b->Position()+Drawn(b),b->Momentum());
}

/*!
  A position drawn from the particle's packet: a Gaussian of its variance in
  the two directions perpendicular to its momentum, and along it too with
  position_smearing_mode 1 (isotropic); zero without a spread or a momentum.
*/
Vec4D Cluster_Spin::Drawn(const Proto_Particle * q) const {
  const double sig = std::sqrt(Max(q->SmearVariance(),0.));
  Vec3D n = q->Momentum();
  const double na = n.Abs();
  if (sig<=0. || na<1.e-12) return Vec4D(0.,0.,0.,0.);
  n = n/na;
  const Vec3D t1 = std::fabs(n[0])>0.9 ? Vec3D(0.,1.,0.) : Vec3D(1.,0.,0.);
  Vec3D e1 = cross(n,t1);
  e1 = e1/e1.Abs();
  const Vec3D e2 = cross(n,e1);
  Vec3D d = sig*(ran->GetGaussian()*e1+ran->GetGaussian()*e2);
  if (m_isotropic) d += sig*ran->GetGaussian()*n;
  return Vec4D(0.,d);
}

/*!
  The polar and azimuthal angles, in the triad, of a parton's spin axis as
  seen from its rest frame reached from the cluster's.

  Massless, and every gluon, the axis is the momentum: a helicity is frame
  independent and the parton moves along +e2 (parton 0) or -e2 (parton 1).
  Massive, the stored canonical axis n is turned into the polarisation
  vector s = L(p)(0,n) in the event frame, s boosted to the cluster frame,
  and the boost to the parton's rest frame undone there:
      s = (p.n/m, n + (p.n) p/(m(E+m))),   n_C = s_C - s_C^0 p_C/(E_C+m).
  The difference between n_C and the momentum direction is the Wigner
  rotation; it vanishes as m/|p| -> 0.
*/
void Cluster_Spin::AxisAngles(const Proto_Particle * p,const int & which,
                              const Angular_Momentum & am,
                              double & theta,double & phi) const {
  const Vec4D q = p->Momentum();
  const double m2 = q.Abs2();
  const Vec3D & ax = p->Spin().Axis();
  Vec3D n = which==0 ? am.E2() : (-1.)*am.E2();
  if (!p->Flavour().IsGluon() && m2>1.e-12 && ax.Abs()>0.)
    n = Spin_Transport::ToFrame(ax,q,am.PairMomentum());
  double x = n*am.E1(), y = n*am.E2(), z = n*am.E3();
  theta = std::acos(std::max(-1.,std::min(1.,z)));
  phi   = std::atan2(y,x);
}

bool Cluster_Spin::AssignSpin(Cluster * cl,const size_t & l,const int & m,
                              const bool & oriented,int & S2) const {
  int MS2 = 0, J2 = 0;
  //! parton 0 moves along +e2 in the rest frame, parton 1 along -e2.  A
  //! helicity only means something along a direction, so without one both
  //! partons are unpolarised, as is any parton whose helicity was never set.
  const Proto_Particle * p0 = (*cl)[0], * p1 = (*cl)[1];
  bool pol0 = oriented && p0->Spin().HasHelicity(), pol1 = oriented && p1->Spin().HasHelicity();
  double th0 = M_PI/2., ph0 = M_PI/2., th1 = M_PI/2., ph1 = -M_PI/2.;
  if (oriented) {
    const Angular_Momentum & am = cl->AngularMomentum();
    AxisAngles(p0,0,am,th0,ph0);
    AxisAngles(p1,1,am,th1,ph1);
  }
  if (!Spin_Coupling::Couple(int(l),m,p0->Flavour(),p0->Spin().Helicity(),th0,ph0,
                             p1->Flavour(),p1->Spin().Helicity(),th1,ph1,S2,MS2,J2,
                             pol0,pol1)) {
    //! cannot happen for unpolarised partons: every (S, M_S) is open
    if (!Spin_Coupling::Couple(int(l),m,p0->Flavour(),0,p1->Flavour(),0,
                               S2,MS2,J2,false,false)) return false;
  }
  cl->SetSpin(S2,MS2,J2);
  return true;
}

void Cluster_Spin::AssignParities(Cluster * cl,const size_t & l,
                                  const int & S2) const {
  int P = 0, C = 0;
  Spin_Coupling::QuantumNumbers((*cl)[0]->Flavour(),(*cl)[1]->Flavour(),
                                int(l),S2,P,C);
  cl->SetPC(P,C);
}

/*!
  The canonical event-frame axis of a parton whose spin points along n_C as
  seen from its rest frame reached from the cluster's: the inverse of
  AxisAngles.  n_C is turned into the polarisation vector s_C = L(p_C)(0,n_C)
  in the cluster frame, s_C boosted back to the event frame, and the boost to
  the parton's rest frame undone there,
      s_C = (p_C.n_C/m, n_C + (p_C.n_C) p_C/(m(E_C+m))),
      n   = s - s^0 p/(E+m).
  A massless parton has no rest frame and keeps n_C.
*/
Vec3D Cluster_Spin::EventAxis(const Proto_Particle * p,const Vec3D & nc,
                              const Angular_Momentum & am) const {
  return Spin_Transport::FromFrame(nc,p->Momentum(),am.PairMomentum());
}

/*!
  A parton still entangled with its 3P0 partner is given its spin here, in
  the basis the coupling uses: projection +-1/2 on the cluster's e3, the sign
  drawn at random as the coupling would for an unpolarised parton, and its
  partner the conditional state (Pair_Spin::Resolve).  Without an
  orientation there is no basis, and the link is dropped with both left
  unpolarised.
*/
void Cluster_Spin::ResolvePairs(Cluster * cl,const bool & oriented) const {
  for (size_t i=0;i<2;i++) {
    Proto_Particle * p = (*cl)[i];
    if (p->Spin().Partner()==NULL || p->Spin().HasHelicity()) continue;
    if (!oriented) {
      //! no basis from the cluster: p is resolved along its own reduced
      //! state's axis, which unravels it without a preferred direction
      ATOOLS::Vec3D b = p->Spin().Pair()->Marginal(p->Spin().Slot());
      if (b.Abs()<1.e-9) b = p->Spin().PairAxis();
      Pair_Spin::Resolve(p,b/b.Abs());

      continue;
    }
    const Angular_Momentum & am = cl->AngularMomentum();
    Pair_Spin::Resolve(p,EventAxis(p,am.E3(),am));
  }
}

void Cluster_Spin::operator()(Cluster * cl) const {
  if (cl==NULL) return;
  size_t l = 0; int m = 0, S2 = 0;
  bool oriented = AssignOrbital(cl,l,m);
  ResolvePairs(cl,oriented);
  if (!AssignSpin(cl,l,m,oriented,S2)) {
    msg_Error()<<METHOD<<": no spin channel for "<<(*cl)[0]->Flavour()<<" "
               <<(*cl)[1]->Flavour()<<"; the cluster keeps S = J = 0.\n";
    return;
  }
  AssignParities(cl,l,S2);
  cl->SetAmplitudes(StateAmplitudes(cl,l,cl->TwoJ()));
}
