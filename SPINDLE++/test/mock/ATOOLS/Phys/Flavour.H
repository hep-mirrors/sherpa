#ifndef MOCK_FLAVOUR_H
#define MOCK_FLAVOUR_H
#include "ATOOLS/Math/MathTools.H"   // as Sherpa's Flavour.H does
#define kf_code long unsigned int
#include <string>
#include <ostream>
#include <cstdio>
namespace ATOOLS {
  // Sherpa defines kf_code as a macro, not a typedef:
  //     #define kf_code long unsigned int
  // so `kf_code(x)` is not a valid functional cast, and the mock follows suit
  // so that such a cast fails here as it does there.
}
/*!
  And the codes themselves are macros, as they are in ATOOLS.

  They were enumerators here, and that is not a harmless difference: with an
  enumerator, `Flavour flav(Flavour(kf_d));` is a most vexing parse -- the inner
  reads as a parameter declaration named kf_d -- so the line declares a function
  and every use of `flav` afterwards fails.  With a macro the inner expands to a
  cast and cannot be a declaration, which is why the identical line compiles in
  Sherpa and did not compile here.

  That difference kept Constituents.C out of compile_all.sh's checkable set on a
  false failure, and the false failure is worse than the gap: it is the reason
  the file went unchecked, and unchecked is where a real most-vexing-parse of
  mine then sat in Multiplet_Constructor.C.

  Defined outside the namespace, as macros are, and spelled with the cast so
  they carry the right type wherever they are used.
*/
#define kf_none   ((kf_code)0)
#define kf_d      ((kf_code)1)
#define kf_u      ((kf_code)2)
#define kf_s      ((kf_code)3)
#define kf_c      ((kf_code)4)
#define kf_b      ((kf_code)5)
#define kf_gluon  ((kf_code)21)
#define kf_photon ((kf_code)22)
#define kf_pi     ((kf_code)111)
#define kf_pi_plus ((kf_code)211)
#define kf_eta     ((kf_code)221)
#define kf_ud_0   ((kf_code)2101)
#define kf_uu_1   ((kf_code)2203)
#define kf_ud_1   ((kf_code)2103)
#define kf_dd_1   ((kf_code)1103)
#define kf_su_0   ((kf_code)3201)
#define kf_sd_0   ((kf_code)3101)
#define kf_su_1   ((kf_code)3203)
#define kf_sd_1   ((kf_code)3103)
#define kf_ss_1   ((kf_code)3303)
namespace ATOOLS {
  class Flavour {
    kf_code m_kf; bool m_anti;
  public:
    // One constructor, as Sherpa has: a second long overload made every
    // Flavour(kf_u) call ambiguous once kf_code became a macro.
    Flavour(kf_code kf=kf_none,bool anti=false):m_kf(kf),m_anti(anti){}
    kf_code Kfcode() const {return m_kf;}
    bool IsAnti()    const {return m_anti;}
    bool IsGluon()   const {return m_kf==kf_gluon;}
    bool IsQuark()   const {return m_kf>=kf_d && m_kf<=kf_b;}
    bool IsDiQuark() const {return m_kf>=1103 && m_kf<=5503 && (m_kf%10==1||m_kf%10==3)
                                   && ((m_kf/10)%10)==0;}
    bool operator<(const Flavour&o) const {
      if (m_kf!=o.m_kf) return m_kf<o.m_kf;
      return m_anti<o.m_anti;
    }
    //! 3 x electric charge, as Sherpa's Flavour::IntCharge()
    int IntCharge() const {
      long kf = long(m_kf); int q = 0;   // Not long kf(...) -- vexing parse
      //  d,s,b: -1/3   u,c,t: +2/3   (in units of 1/3)
      auto qq = [](int d)->int { return (d==2||d==4||d==6) ? 2 : -1; };
      if (kf==21 || kf==22) return 0;
      if (kf<10) q = qq(int(kf));
      else if (IsDiQuark())
        q = qq(int((kf/1000)%10)) + qq(int((kf/100)%10));
      else if (((kf/1000)%10) && ((kf/100)%10) && ((kf/10)%10))   // baryon
        q = qq(int((kf/1000)%10)) + qq(int((kf/100)%10)) + qq(int((kf/10)%10));
      else {                                                      // meson
        // PDG: the heavier flavour is listed first, and it appears as the
        // Antiquark when it is down-type.  Hence 321 = K+ is u sbar, not s ubar
        // -- getting this backwards makes every strange and beauty meson come
        // out with the wrong sign.
        int n1(int((kf/100)%10)), n2(int((kf/10)%10));
        q = (n1%2) ? qq(n2)-qq(n1) : qq(n1)-qq(n2);
      }
      return m_anti ? -q : q;
    }
    bool IsHadron()  const {return m_kf>=111 && !IsDiQuark();}
    //! a baryon's kf carries three non-zero quark digits (fl3 fl2 fl1 spin2)
    bool IsBaryon()  const {return IsHadron() && (m_kf/1000)%10!=0;}
    /*!
      Whether the particle is enabled in the run.  Always true here: the mock
      has no particle-data switches, and a syntax check does not need them.
      A harness that linked this would see every hadron enabled, which is why
      Multiplet_Constructor.C is syntax-checked and not linked.
    */
    bool IsOn()      const {return true;}
    //! mirrors production; SPINDLE reads both in Spindle.C
    bool IsLepton() const { long k(labs(long(m_kf))); return k>=11 && k<=16; }
    bool IsNone()   const { return m_kf==kf_none; }
    //! a hadron whose heaviest quark digit is c or b.  Real logic, not a stub:
    //! Soft_Cluster_Handler branches on these and a syntax check that got the
    //! sense backwards would still compile, so the mock may as well be right.
    bool IsB_Hadron() const {
      if (!IsHadron()) return false;
      for (int d=1;d<=3;d++) { long q((m_kf/(d==1?10:(d==2?100:1000)))%10);
        if (q==5) return true; }
      return false;
    }
    bool IsC_Hadron() const {
      if (!IsHadron() || IsB_Hadron()) return false;
      for (int d=1;d<=3;d++) { long q((m_kf/(d==1?10:(d==2?100:1000)))%10);
        if (q==4) return true; }
      return false;
    }
    double HadMass() const;   // defined in KF_Table.H once the table is known
    double Width() const;     // likewise
    /*!
      2J, as in ATOOLS: Flavour::Spin() there is m_spin/2, IsVector() is
      IntSpin()==2 and IsScalar() is IntSpin()==0.

      Deliberately wrong for quarks, as the real build is, so the test keeps
      exercising Spin_Coupling::TwoSpin's fallback; right for hadrons, as the
      real build is.  A mock may be wrong on purpose; it may not be wrong
      somewhere else by accident.

      For a hadron the last digit of the PDG code is 2J+1: pi+ 211 -> 0,
      rho+ 213 -> 2, p 2212 -> 1, Delta++ 2224 -> 3.  Exact, and needs no table.
    */
    int  IntSpin()   const { return IsHadron() ? (m_kf%10)-1 : 0; }
    /*!
      Self-conjugate states must satisfy Bar()==*this, or Cluster_To_Hadrons'
      BuildIndex guard  `if (k==1 && hs[1]==hs[0]) continue;`  never fires and
      every neutral qqbar meson is indexed twice.  That inflated pi0, eta, rho0,
      omega and phi by 2x in this harness only -- i.e. it masked a real vector
      deficit by half.  Real ATOOLS::Flavour gets this right.
    */
    static bool SelfConj(kf_code kf) {
      switch (kf) {
      case kf_gluon: case 22: case 23: case 25:
      case 111: case 221: case 331:                 // pi0, eta, eta'
      case 113: case 223: case 333:                 // rho0, omega, phi
      case 130: case 310:                           // K0S, K0L
      case 441: case 443: case 551: case 553:       // etac, J/psi, etab, Upsilon
      case 115: case 225: case 335:                 // a2(0), f2, f2'
        return true;
      default: return false;
      }
    }
    Flavour Bar()    const {return Flavour(m_kf,SelfConj(m_kf)?false:!m_anti);}
    double Mass()    const {
      switch(m_kf){case kf_d:return 0.0047;case kf_u:return 0.0022;case kf_s:return 0.093;
      case kf_c:return 1.27;case kf_b:return 4.18;case kf_gluon:return 0.;
      case kf_ud_0:return 0.5793;case kf_ud_1:case kf_uu_1:case kf_dd_1:return 0.7713;case kf_su_0:case kf_sd_0:return 0.8047;
      case kf_su_1:case kf_sd_1:return 0.9295;case kf_ss_1:return 1.0936;default:return 0.;}
    }
    bool operator==(const Flavour&o)const{return m_kf==o.m_kf&&m_anti==o.m_anti;}
    bool operator!=(const Flavour&o)const{return !(*this==o);}
    std::string Name() const {
      std::string n;
      switch(m_kf){case kf_d:n="d";break;case kf_u:n="u";break;case kf_s:n="s";break;
      case kf_c:n="c";break;case kf_b:n="b";break;case kf_gluon:return "g";
      default: { char b[16]; snprintf(b,16,"%d",int(m_kf)); n=b; }}
      return m_anti?n+"b":n;
    }
  };
  inline std::ostream & operator<<(std::ostream & s,const Flavour & f) {
    return s<<f.Name();
  }
}
#endif
