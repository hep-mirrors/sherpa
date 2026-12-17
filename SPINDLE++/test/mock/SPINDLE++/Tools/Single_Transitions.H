#include <cmath>
#ifndef SPINDLE_Tools_Single_Transitions_H
#define SPINDLE_Tools_Single_Transitions_H
/*
   Stand-in for Sherpa's Single_Transitions / Double_Transitions.

   A real implementation, not a lookup of ground-state masses, because
   Cluster_To_Hadrons selects from these tables: a stub that only knew the
   lightest mass would let the code under test compile and then choose from an
   empty list.  Construction mirrors the real FillMap --

     single:  for every hadron, for every wave component (f1,f2),
              weight = multiplet x spin x extra x |component|^2
     double:  for every pair of singles sharing a popped flavour,
              weight = w1 x w2 x the popping weight of that flavour

   -- and, like the real ones, it normalises per flavour pair and keeps the
   total so RawWeight can undo it.
*/
#include "ATOOLS/Phys/Flavour.H"
// HadMass() is defined in KF_Table.H
#include "ATOOLS/Phys/KF_Table.H"
#include "SPINDLE++/Tools/Wave_Function.H"
#include "SPINDLE++/Tools/Flavour_Tools.H"
#include <map>
#include <utility>
#include <cstdlib>
#include <algorithm>

namespace SPINDLE {
  typedef std::pair<ATOOLS::Flavour,ATOOLS::Flavour> Flavour_Pair;

  struct FP_Less {
    bool operator()(const Flavour_Pair & a,const Flavour_Pair & b) const {
      long a1(long(a.first.Kfcode())*(a.first.IsAnti()?-1:1));
      long b1(long(b.first.Kfcode())*(b.first.IsAnti()?-1:1));
      if (a1!=b1) return a1<b1;
      long a2(long(a.second.Kfcode())*(a.second.IsAnti()?-1:1));
      long b2(long(b.second.Kfcode())*(b.second.IsAnti()?-1:1));
      return a2<b2;
    }
  };
  struct FL_Less {
    bool operator()(const ATOOLS::Flavour & a,const ATOOLS::Flavour & b) const {
      long ka(long(a.Kfcode())*(a.IsAnti()?-1:1));
      long kb(long(b.Kfcode())*(b.IsAnti()?-1:1));
      return ka<kb;
    }
  };
  typedef std::map<ATOOLS::Flavour,double,FL_Less>  Single_Transition_List;
  typedef std::map<Flavour_Pair,double,FP_Less>     Double_Transition_List;

  //! popping weights: 1 for light, 0 for anything carrying a c or a b
  inline double MockPopWeight(const ATOOLS::Flavour & f) {
    long kf(labs(long(f.Kfcode())));
    if (kf==4 || kf==5) return 0.;
    if (kf>=1000) {
      long q1((kf/1000)%10), q2((kf/100)%10), q3((kf/10)%10);
      if (q1==4||q1==5||q2==4||q2==5||q3==4||q3==5) return 0.;
    }
    return 1.;
  }

  class Single_Transitions {
    std::map<Flavour_Pair,Single_Transition_List,FP_Less> m_t;
    std::map<Flavour_Pair,ATOOLS::Flavour,FP_Less> m_lightest, m_heaviest;
    std::map<Flavour_Pair,double,FP_Less> m_norms;
  public:
    void Build(Wave_Functions * waves) {
      if (!m_t.empty() || waves==NULL) return;
      for (Wave_Functions::iterator w=waves->begin();w!=waves->end();w++) {
        if (!w->second) continue;
        double wt(w->second->MultipletWeight()*w->second->SpinWeight()*
                  w->second->ExtraWeight());
        if (wt<1.e-6) continue;
        WaveComponents * wc(w->second->GetWaves());
        for (WaveComponents::iterator c=wc->begin();c!=wc->end();c++) {
          if (c->second==0.) continue;
          /*!
            Key on (triplet, antitriplet), always.

            Multiplet_Constructor registers the conjugate wave functions too,
            and their components come out in the opposite order: pi+ is stored
            as (u, dbar) and pi- as (ubar, d).  Keying on the order as given
            puts the two charges in different halves of the map, and the pairing
            loop below -- which looks for an entry whose first flavour is the
            conjugate of the popped one -- then never finds pi-, and a u ubar
            cluster makes no pi+ pi- at all.

            The test is the colour representation, not IsAnti.  The two agree
            for mesons -- (quark, antiquark) -- and disagree for antibaryons.
            An antibaryon's components are (antiquark, antidiquark), both anti,
            so "f1.IsAnti() && !f2.IsAnti()" is false and no swap happened; but
            an antidiquark is a 3, so Cluster puts it first and the cluster
            arrives as [3103b, ub] against a key of (ubar, sd_1bar).  No match,
            for every antidiquark-first content: [3103b,ub], [2203b,db],
            [2103b,sb], [3201b,db].  Keying on the representation reproduces
            Cluster's own ordering by construction.
          */
          ATOOLS::Flavour f1(c->first->first), f2(c->first->second);
          if (!Flavour_Tools::IsColourTriplet(f1)) std::swap(f1,f2);
          Flavour_Pair p(f1,f2);
          m_t[p][w->first] += wt*c->second*c->second;
        }
      }
      for (std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
             e=m_t.begin();e!=m_t.end();e++) {
        double tot(0.);
        for (Single_Transition_List::iterator h=e->second.begin();
             h!=e->second.end();h++) tot += h->second;
        if (tot<=0.) continue;
        m_norms[e->first] = tot;
        for (Single_Transition_List::iterator h=e->second.begin();
             h!=e->second.end();h++) h->second /= tot;
      }
    }
    std::map<Flavour_Pair,Single_Transition_List,FP_Less> * GetMap() { return &m_t; }
    //! mirrors production: a miss is an error there ("Illegal flavour
    //! combination"), counted here so that the tests can see it
    Single_Transition_List * operator[](const Flavour_Pair & fp) {
      Single_Transition_List * l = Known(fp);
      if (l==NULL) s_misses++;
      return l;
    }
    //! the same lookup without the complaint, as in production
    Single_Transition_List * Known(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      return (it==m_t.end()) ? NULL : &it->second;
    }
    //! lookups through operator[] that missed
    inline static long s_misses = 0;
    double Norm(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,double,FP_Less>::iterator it(m_norms.find(fp));
      return (it==m_norms.end()) ? 0. : it->second;
    }
    double RawWeight(const Flavour_Pair & fp,const ATOOLS::Flavour & h) {
      std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it==m_t.end()) return 0.;
      Single_Transition_List::iterator hh(it->second.find(h));
      return (hh==it->second.end()) ? 0. : hh->second*Norm(fp);
    }
    //! the heaviest hadron this pair can become; kf_none if it cannot; found
    //! once per pair and kept
    ATOOLS::Flavour GetHeaviestTransition(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,ATOOLS::Flavour,FP_Less>::iterator
        c(m_heaviest.find(fp));
      if (c!=m_heaviest.end()) return c->second;
      ATOOLS::Flavour best(kf_none); double bm(-1.);
      std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it!=m_t.end())
        for (Single_Transition_List::iterator h=it->second.begin();
             h!=it->second.end();h++)
          if (h->first.HadMass()>bm) { bm = h->first.HadMass(); best = h->first; }
      m_heaviest[fp] = best;
      return best;
    }
    double GetHeaviestMass(const Flavour_Pair & fp) {
      ATOOLS::Flavour h(GetHeaviestTransition(fp));
      return (h.Kfcode()==kf_none) ? -1. : h.HadMass();
    }
    //! heaviest hadron of this pair with mass <= M; -1 if there is none
    double GetHeaviestMassBelow(const Flavour_Pair & fp,const double & M) {
      std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it==m_t.end()) return -1.;
      double best(-1.);
      for (Single_Transition_List::iterator h=it->second.begin();
           h!=it->second.end();h++)
        if (h->first.HadMass()<=M && h->first.HadMass()>best)
          best = h->first.HadMass();
      return best;
    }
    double GetLightestMass(const Flavour_Pair & fp) {
      ATOOLS::Flavour h(GetLightestTransition(fp));
      return (h.Kfcode()==kf_none) ? -1. : h.HadMass();
    }
    /*!
      The lightest hadron this pair can become; kf_none if it cannot.  Found
      once per pair by scanning its list and kept, so a lookup costs one map
      search, as production's mass-sorted list does.  The lists do not change
      after Build.
    */
    ATOOLS::Flavour GetLightestTransition(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,ATOOLS::Flavour,FP_Less>::iterator
        c(m_lightest.find(fp));
      if (c!=m_lightest.end()) return c->second;
      ATOOLS::Flavour best(kf_none); double bm(-1.);
      std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it!=m_t.end())
        for (Single_Transition_List::iterator h=it->second.begin();
             h!=it->second.end();h++)
          if (bm<0. || h->first.HadMass()<bm) { bm = h->first.HadMass(); best = h->first; }
      m_lightest[fp] = best;
      return best;
    }
  };

  class Double_Transitions {
    std::map<Flavour_Pair,Double_Transition_List,FP_Less> m_t;
    std::map<Flavour_Pair,double,FP_Less> m_lightmass, m_heavymass;
    std::map<Flavour_Pair,double,FP_Less> m_norms;
  public:
    void Build(Single_Transitions * s) {
      if (!m_t.empty() || s==NULL) return;
      std::map<Flavour_Pair,Single_Transition_List,FP_Less> * si(s->GetMap());
      for (std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
             e1=si->begin();e1!=si->end();e1++) {
        ATOOLS::Flavour popped(e1->first.second);
        double pw(MockPopWeight(popped));
        if (pw<=0.) continue;
        for (std::map<Flavour_Pair,Single_Transition_List,FP_Less>::iterator
               e2=si->begin();e2!=si->end();e2++) {
          if (!(e2->first.first==popped.Bar())) continue;
          Flavour_Pair cl(e1->first.first,e2->first.second);
          for (Single_Transition_List::iterator h1=e1->second.begin();
               h1!=e1->second.end();h1++)
            for (Single_Transition_List::iterator h2=e2->second.begin();
                 h2!=e2->second.end();h2++)
              m_t[cl][Flavour_Pair(h1->first,h2->first)] +=
                pw*h1->second*s->Norm(e1->first)*h2->second*s->Norm(e2->first);
        }
      }
      for (std::map<Flavour_Pair,Double_Transition_List,FP_Less>::iterator
             e=m_t.begin();e!=m_t.end();e++) {
        double tot(0.);
        for (Double_Transition_List::iterator h=e->second.begin();
             h!=e->second.end();h++) tot += h->second;
        if (tot<=0.) continue;
        m_norms[e->first] = tot;
        for (Double_Transition_List::iterator h=e->second.begin();
             h!=e->second.end();h++) h->second /= tot;
      }
    }
    Double_Transition_List * operator[](const Flavour_Pair & fp) {
      std::map<Flavour_Pair,Double_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      return (it==m_t.end()) ? NULL : &it->second;
    }
    double Norm(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,double,FP_Less>::iterator it(m_norms.find(fp));
      return (it==m_norms.end()) ? 0. : it->second;
    }
    double RawWeight(const Flavour_Pair & fp,const Flavour_Pair & hh) {
      std::map<Flavour_Pair,Double_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it==m_t.end()) return 0.;
      Double_Transition_List::iterator h(it->second.find(hh));
      return (h==it->second.end()) ? 0. : h->second*Norm(fp);
    }
    //! the heaviest two-hadron threshold of this content, -1 if none; found
    //! once per pair and kept
    double GetHeaviestMass(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,double,FP_Less>::iterator c(m_heavymass.find(fp));
      if (c!=m_heavymass.end()) return c->second;
      double best(-1.);
      std::map<Flavour_Pair,Double_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it!=m_t.end())
        for (Double_Transition_List::iterator h=it->second.begin();
             h!=it->second.end();h++) {
          double m(h->first.first.HadMass()+h->first.second.HadMass());
          if (m>best) best = m;
        }
      m_heavymass[fp] = best;
      return best;
    }
    //! the lightest two-hadron mass of this pair, -1 if it has none; found
    //! once per pair and kept, as for Single_Transitions
    double GetLightestMass(const Flavour_Pair & fp) {
      std::map<Flavour_Pair,double,FP_Less>::iterator c(m_lightmass.find(fp));
      if (c!=m_lightmass.end()) return c->second;
      double best(-1.);
      std::map<Flavour_Pair,Double_Transition_List,FP_Less>::iterator
        it(m_t.find(fp));
      if (it!=m_t.end())
        for (Double_Transition_List::iterator h=it->second.begin();
             h!=it->second.end();h++) {
          double m(h->first.first.HadMass()+h->first.second.HadMass());
          if (best<0. || m<best) best = m;
        }
      m_lightmass[fp] = best;
      return best;
    }
  };

}
#endif
