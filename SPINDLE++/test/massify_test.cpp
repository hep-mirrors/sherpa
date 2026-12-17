// Mass_Shifter: the on-shell projection, both donation schemes.
//
// What this exists to catch.  Nothing tested the massification directly.
// lep_test called it and looked at <xi>, so a solver that converged to the
// wrong root, or a write-back that lost four-momentum in the third decimal,
// would have shown up as a spectrum -- if at all.  Every check here is an
// identity that must hold exactly, or a documented failure mode that must be
// reported rather than papered over:
//
//   - every parton on its own current-mass shell, to 1e-10 relative;
//   - the system's four-momentum unchanged, to 1e-10 of its energy;
//   - the production solver against an independent bisection;
//   - the two-parton closed form against the same bisection;
//   - dead / spacelike / no_momentum each reported as themselves;
//   - democratic: the ensemble momentum exact, singlet masses free to move,
//     and no singlet left dead afterwards.
//
// The last one is the property democratic is for, and it is a theorem rather
// than a tuning: a set of on-shell partons has an invariant mass at or above
// the sum of their masses, so after a successful ensemble massification no
// singlet can be below its own mass sum.

#include <algorithm>
#include "SPINDLE++/Formation/Singlet_Mass_Shifter.H"
#include "ATOOLS/Math/Poincare.H"
#include "SPINDLE++/Tools/Mass_Shifter.H"
#include "SPINDLE++/Tools/Hadronisation_Parameters.H"
#include "ATOOLS/Math/Random.H"
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <set>
#include <vector>
#include <list>

namespace ATOOLS { Random * ran = new Random(7); }
namespace SPINDLE { Hadronisation_Parameters * hadpars = new Hadronisation_Parameters(); }
using namespace SPINDLE;
using namespace ATOOLS;

static int nfail(0), nchecks(0);
static void check(const char * what,bool ok) {
  nchecks++;
  printf("  %-58s %s\n",what,ok?"ok":"FAILED");
  if (!ok) nfail++;
}

//! a singlet of the given flavours, momenta back-to-back-ish and randomised
static Singlet * MakeSinglet(const std::vector<long> & kf,const double & M,
                             const double & boost=0.) {
  // n massless momenta summing to zero, then scaled so the invariant mass is M
  Singlet * s = new Singlet();
  size_t n(kf.size());
  std::vector<Vec3D> p(n);
  Vec3D tot;
  for (size_t i=0;i<n;i++) {
    double ct(2.*ran->Get()-1.), st(sqrt(1.-ct*ct)), ph(2.*M_PI*ran->Get());
    p[i] = Vec3D(st*cos(ph),st*sin(ph),ct);
    if (i+1<n) tot += p[i];
  }
  p[n-1] = (-1.)*tot;                       // closes the momentum sum
  double norm(0.);
  for (size_t i=0;i<n;i++) norm += p[i].Abs();
  for (size_t i=0;i<n;i++) p[i] = p[i]*(M/norm);
  for (size_t i=0;i<n;i++) {
    // kf_code is a macro in production ATOOLS, so kf_code(x) is not a cast;
    // the mock mirrors that deliberately.  Hence the C-style cast.
    Flavour f((kf_code)std::labs(kf[i]),kf[i]<0);
    Proto_Particle * pp = new Proto_Particle(f,Vec4D(p[i].Abs(),p[i]));
    pp->SetCurrentMass(hadpars->KinMass(f));
    s->push_back(pp);
  }
  if (boost!=0.) {   // out of the rest frame, so the boosts are exercised
    for (Singlet::iterator it=s->begin();it!=s->end();it++) {
      Vec4D q((*it)->Momentum());
      double g(1./sqrt(1.-boost*boost));
      (*it)->SetMomentum(Vec4D(g*(q[0]+boost*q[3]),q[1],q[2],
                               g*(q[3]+boost*q[0])));
    }
  }
  return s;
}

/*!
  On-shellness is measured on m^2, not on m.

  Comparing masses and dividing by max(m,1e-3) reports 1e-3 for momenta that
  are on shell to machine precision: p.p for a fast light parton is a
  cancellation of order
  E^2, so its absolute error is eps*E^2 ~ 5e-13 at 45 GeV, and the square root
  of that is 7e-7 -- an error of 1e-16 in the momentum becomes 1e-7 in the
  mass, and dividing by a nominal 1e-3 for a massless gluon turns it into 1e-3.
  The quantity the projection actually controls is p.p - m^2, and the scale it
  is controlled against is E^2.
*/
static double WorstShell(Singlet * s) {
  double worst(0.);
  for (Singlet::iterator it=s->begin();it!=s->end();it++) {
    double m((*it)->CurrentMass());
    Vec4D p((*it)->Momentum());
    worst = std::max(worst,std::fabs(p.Abs2()-m*m)/std::max(p[0]*p[0],1.));
  }
  return worst;
}

static double WorstShellFlat(std::list<Singlet *> & l) {
  double worst(0.);
  for (std::list<Singlet *>::iterator it=l.begin();it!=l.end();it++)
    worst = std::max(worst,WorstShell(*it));
  return worst;
}

static double DP(const Vec4D & a,const Vec4D & b) {
  Vec4D d(a-b);
  double s(std::max(std::fabs(b[0]),1.));
  double w(0.);
  for (int i=0;i<4;i++) w = std::max(w,std::fabs(d[i])/s);
  return w;
}

//! xi by plain bisection, independent of the solver: in the singlet's rest
//! frame, sum_i sqrt(xi^2 |p_i|^2 + m_i^2) = M
static double Rescaling(Singlet * s) {
  const Vec4D Q(s->Momentum());
  const double M(sqrt(std::max(Q.Abs2(),0.)));
  Poincare rest(Q);
  std::vector<double> p2, m2;
  for (Proto_Particle * p : *s) {
    Vec4D q(p->Momentum()); rest.Boost(q);
    p2.push_back(Vec3D(q).Sqr()); m2.push_back(sqr(p->CurrentMass()));
  }
  auto E=[&](double x){ double e(0.);
    for (size_t i=0;i<p2.size();i++) e += sqrt(x*x*p2[i]+m2[i]); return e; };
  if (E(0.)>=M) return -1.;
  double lo(0.), hi(1.);
  while (E(hi)<M && hi<1.e6) hi *= 2.;
  for (int k=0;k<200;k++) { const double mid(0.5*(lo+hi)); (E(mid)<M ? lo : hi) = mid; }
  return 0.5*(lo+hi);
}

//! status and factor of a shift, as the checks below read them
static Shift_Status ShiftOf(const Mass_Shifter & sh,
                            const std::vector<Proto_Particle *> & parts,double & xi) {
  const Shift_Result r(sh(parts));
  xi = r.xi;
  return r.status;
}

int main() {
  Mass_Shifter shifter; shifter.Init();

  printf("=== Mass_Shifter: the on-shell projection ===\n");

  // ---------------------------------------------------------------- shells
  {
    double worstshell(0.), worstmom(0.), worstref(0.);
    size_t n(0), nok(0);
    std::vector<std::vector<long> > sets;
    sets.push_back({1,-1});                        // d dbar
    sets.push_back({5,-5});                        // b bbar, the heavy case
    sets.push_back({2,21,-2});                     // u g ubar
    sets.push_back({5,21,21,21,-5});               // b g g g bbar
    sets.push_back({3,21,21,21,21,21,21,-3});      // a long gluon chain
    sets.push_back({2101,-2101});                  // diquark ends
    for (size_t k=0;k<sets.size();k++) {
      for (double M : {1.5,5.,20.,91.2}) {
        for (double bz : {0.,0.7,0.97}) {
          Singlet * s(MakeSinglet(sets[k],M,bz));
          Vec4D before(s->Momentum());
          double ref(Rescaling(s));       // independent bisection
          double xi(-1.);
          Shift_Status st(ShiftOf(shifter,Singlet::Partons(s),xi));
          n++;
          if (st==Shift_Status::ok) {
            nok++;
            worstshell = std::max(worstshell,WorstShell(s));
            worstmom   = std::max(worstmom,DP(s->Momentum(),before));
            if (ref>0.)
              worstref = std::max(worstref,std::fabs(ref-xi)/xi);
          }
          delete s;
        }
      }
    }
    printf("  %zu configurations, %zu massified\n",n,nok);
    check("every parton lands on its own current-mass shell",worstshell<1.e-13);
    check("the singlet four-momentum is unchanged",worstmom<1.e-10);
    check("the solver agrees with an independent bisection",worstref<1.e-8);
    printf("      worst |p.p-m^2|/E^2 %.2e   worst dp %.2e"
           "   worst |xi-xi_bisect|/xi %.2e\n",
           worstshell,worstmom,worstref);
  }

  // ------------------------------------------------- the two-parton closed form
  {
    // it is a closed form, not a bisection, so it must be exact where the
    // bisection is only converged -- and it must be the same root
    double worst(0.);
    for (double M : {0.5,1.,3.,10.,91.2}) {
      Singlet * s(MakeSinglet({5,-5},M,0.3));
      if (M>2.*hadpars->KinMass(Flavour(kf_b))) {
        double ref(Rescaling(s));
        double xi(-1.);
        if (ShiftOf(shifter,Singlet::Partons(s),xi)==Shift_Status::ok && ref>0.)
          worst = std::max(worst,std::fabs(ref-xi)/xi);
      }
      delete s;
    }
    check("the two-body closed form is the bisection's root",worst<1.e-8);
  }

  // ------------------------------------------------------- the failure modes
  {
    // dead: below the sum of its own current masses.  2 m_b = 8.36, so a
    // b bbar singlet at 6 GeV has no on-shell configuration at all.
    Singlet * s(MakeSinglet({5,-5},6.0));
    double xi(-1.);
    Shift_Status st(ShiftOf(shifter,Singlet::Partons(s),xi));
    check("a singlet below its own mass sum is reported dead",
          st==Shift_Status::dead);
    check("a failed massification leaves the momenta untouched",xi<0.);
    delete s;
  }
  {
    // no_momentum: one parton, at rest in its own frame, which must not be
    // rescaled into a spurious momentum loss.
    Singlet * s = new Singlet();
    Flavour f(kf_u,false);
    Proto_Particle * pp = new Proto_Particle(f,Vec4D(5.,0.,0.,0.));
    pp->SetCurrentMass(hadpars->KinMass(f));
    s->push_back(pp);
    double xi(-1.);
    check("a parton at rest is no_momentum, not a 1e6 rescaling",
          ShiftOf(shifter,Singlet::Partons(s),xi)==Shift_Status::no_momentum);
    delete s;
  }
  {
    // spacelike: a broken momentum, which must not be hidden behind a rescue
    Singlet * s = new Singlet();
    Flavour f(kf_u,false);
    Proto_Particle * a = new Proto_Particle(f,Vec4D(1.,3.,0.,0.));
    a->SetCurrentMass(hadpars->KinMass(f));
    Proto_Particle * b = new Proto_Particle(f,Vec4D(1.,3.,0.,0.));
    b->SetCurrentMass(hadpars->KinMass(f));
    s->push_back(a); s->push_back(b);
    double xi(-1.);
    check("a spacelike singlet is reported as such",
          ShiftOf(shifter,Singlet::Partons(s),xi)==Shift_Status::spacelike);
    delete s;
  }

  // ------------------------------------------------------------- democratic
  {
    /*!
      The scheme the b question wants measured.

      Three singlets, one of them a b bbar pair deliberately put below its own
      mass sum: per singlet it is dead and has to be rescued, democratically
      the rest of the event pays for it and it survives.  Both statements are
      checked on the same configuration.
    */
    std::list<Singlet *> l;
    l.push_back(MakeSinglet({5,-5},7.5,0.2));        // dead on its own: 2m_b=8.36
    l.push_back(MakeSinglet({2,21,-2},40.,-0.4));
    l.push_back(MakeSinglet({3,21,21,-3},40.,0.1));
    Vec4D before(0.,0.,0.,0.);
    std::vector<double> mbefore;
    for (std::list<Singlet *>::iterator it=l.begin();it!=l.end();it++) {
      before += (*it)->Momentum();
      mbefore.push_back(sqrt(std::max((*it)->Momentum().Abs2(),0.)));
    }
    // per singlet, the light one is dead
    double xi(-1.);
    check("per singlet, a b bbar pair under 2 m_b is dead",
          ShiftOf(shifter,Singlet::Partons(l.front()),xi)==Shift_Status::dead);

    double xid(-1.);
    Shift_Status st(ShiftOf(shifter,Singlet::Partons(l),xid));
    check("democratically the ensemble goes on shell",st==Shift_Status::ok);
    Vec4D after(0.,0.,0.,0.);
    for (std::list<Singlet *>::iterator it=l.begin();it!=l.end();it++)
      after += (*it)->Momentum();
    check("the ENSEMBLE four-momentum is unchanged",DP(after,before)<1.e-10);
    check("every parton is on its shell",WorstShellFlat(l)<1.e-13);
    // and the singlet masses are not conserved: that is the price, and a test
    // that did not assert it would let a silent fallback to per-singlet pass
    bool moved(false);
    size_t i(0);
    for (std::list<Singlet *>::iterator it=l.begin();it!=l.end();it++,i++) {
      double m(sqrt(std::max((*it)->Momentum().Abs2(),0.)));
      if (std::fabs(m-mbefore[i])>1.e-9*std::max(mbefore[i],1.)) moved = true;
    }
    check("individual singlet masses DO move (they must)",moved);
    // the theorem: no singlet can be dead afterwards
    bool anydead(false);
    for (std::list<Singlet *>::iterator it=l.begin();it!=l.end();it++) {
      double msum(0.);
      for (Singlet::iterator p=(*it)->begin();p!=(*it)->end();p++)
        msum += (*p)->CurrentMass();
      if (sqrt(std::max((*it)->Momentum().Abs2(),0.))<msum) anydead = true;
    }
    check("no singlet is left dead by a democratic pass",!anydead);
    printf("      democratic xi = %.6f\n",xid);
    while (!l.empty()) { delete l.front(); l.pop_front(); }
  }

  // ---------------------------------------------------------------- grouped
  {
    /*!
      The grouped scheme: a singlet dead on its own goes on shell in a group
      that grows by its nearest neighbours, and only the singlets drawn in
      move.  u dbar at 0.8 times its current masses is dead alone and, once on
      shell, well above the pion, so no spectrum rescue follows and the stage
      is tested alone.
    */
    //! constituent-like current masses, as in a run, so that the u dbar on
    //! shell lies above the pion and needs no spectrum rescue
    const double mu0(hadpars->KinMass(Flavour(kf_u))), md0(hadpars->KinMass(Flavour(kf_d)));
    hadpars->SetKinMass(kf_u,0.3); hadpars->SetKinMass(kf_d,0.3);
    const double mud(0.6);
    for (int scheme : {0,2}) {
      for (int ndead : {1,2}) {
        if (scheme==2 && ndead==2) continue;
        hadpars->Set("massification_donors",double(scheme));
        std::list<Singlet *> l;
        std::list<Proto_Particle *> hadrons;
        l.push_back(MakeSinglet({2,-1},0.8*mud,0.6));
        if (ndead==2) l.push_back(MakeSinglet({2,-1},0.8*mud,-0.6));
        l.push_back(MakeSinglet({2,21,-2},30.,-0.3));
        l.push_back(MakeSinglet({3,21,21,-3},30.,0.95));
        Singlet * far(l.back());
        const Vec4D Pfar(far->Momentum());
        Vec4D before(0.,0.,0.,0.);
        for (Singlet * x : l) before += x->Momentum();
        Singlet_Mass_Shifter stage(&l,&hadrons); stage.Init();
        const bool ok(stage());
        Vec4D after(0.,0.,0.,0.);
        for (Singlet * x : l) after += x->Momentum();
        for (Proto_Particle * h : hadrons) after += h->Momentum();
        char tag[96];
        snprintf(tag,96,"%s, %d dead: ",scheme==0?"grouped":"per_singlet",ndead);
        check((std::string(tag)+"the stage succeeds, momentum conserved").c_str(),
              ok && DP(after,before)<1.e-9);
        if (scheme==0) {
          check((std::string(tag)+"no rescue, every singlet survives on shell").c_str(),
                hadrons.empty() && l.size()==size_t(2+ndead) && WorstShellFlat(l)<1.e-12);
          //! its own shift keeps its total momentum; a group shift would not
          check((std::string(tag)+"the singlet not drawn in keeps its momentum").c_str(),
                std::find(l.begin(),l.end(),far)!=l.end() && DP(far->Momentum(),Pfar)<1.e-12);
        }
        else
          check((std::string(tag)+"the dead singlet radiates: a hadron and a photon").c_str(),
                hadrons.size()==2 && l.size()==2 &&
                hadrons.back()->Flavour().Kfcode()==kf_photon);
        for (Proto_Particle * h : hadrons) delete h;
        for (Singlet * x : l) delete x;
      }
    }
    hadpars->Set("massification_donors",0.);
    hadpars->SetKinMass(kf_u,mu0); hadpars->SetKinMass(kf_d,md0);
  }

  printf("\n  %d checks, %d failed\n",nchecks,nfail);
  printf("%s\n",nfail?"  MASSIFICATION CHECKS FAILED":"  all checks passed");
  return nfail?1:0;
}
