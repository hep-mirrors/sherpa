#ifndef METOOLS__Currents__YFS_Stable_Current_H
#define METOOLS__Currents__YFS_Stable_Current_H

#include "METOOLS/Explicit/Current.H"
#include "ATOOLS/Math/DDouble.H"
#include <cmath>

namespace METOOLS {

  // Dot product from exactly known virtualities: p- = p[0]-p[3] cancels
  // when formed by subtraction, as Vec4::LCDot does.
  inline ATOOLS::DDouble YFSExactLCDot(const ATOOLS::Vec4<ATOOLS::DDouble> &p,
                                       const ATOOLS::DDouble &p2,
                                       const ATOOLS::Vec4<ATOOLS::DDouble> &q,
                                       const ATOOLS::DDouble &q2)
  {
    typedef ATOOLS::DDouble DD;
    const DD ptt(p[1]*p[1]+p[2]*p[2]), qtt(q[1]*q[1]+q[2]*q[2]);
    DD pp(p[0]+p[3]), pm(p[0]-p[3]);
    DD qp(q[0]+q[3]), qm(q[0]-q[3]);
    // rebuild the cancelling component from p^2
    if (abs(pp)>abs(pm)) { if (pp!=DD(0.0)) pm=(p2+ptt)/pp; }
    else                 { if (pm!=DD(0.0)) pp=(p2+ptt)/pm; }
    if (abs(qp)>abs(qm)) { if (qp!=DD(0.0)) qm=(q2+qtt)/qp; }
    else                 { if (qm!=DD(0.0)) qp=(q2+qtt)/qm; }
    return DD(0.5)*(pp*qm+pm*qp)-p[1]*q[1]-p[2]*q[2];
  }

  class YFS_Stable_Current {
  public:
    typedef ATOOLS::DDouble DD;
  protected:
    ATOOLS::Vec4<DD> m_ph;
    DD m_p2;
    // projected wide momentum from Amplitude, wins over per-leg reconstruction
    ATOOLS::Vec4<DD> m_phx;
    bool m_hasphx=false;
    std::vector<const YFS_Stable_Current*> m_subs;
    bool m_subsset=false;
    // pole at a fixed scale instead of p^2, <= 0 for none
    double m_p2prop=-1.0;
    // pole at (p + d)^2, p the all-outgoing momentum
    ATOOLS::Vec4D m_pshift;
    bool m_haveshift=false;
    // propagator times exp(a ln((M~^2 - q^2)/M~^2)), M~^2 = M^2 - i M Gamma,
    // or the linear 1 + a ln(...) if m_reslinear
    double m_resexp=0.;
    bool m_reslinear=false;
    // a vetoed line has zero propagator
    bool m_propveto=false;

    void SetPWide(const ATOOLS::Vec4D &p)
    {
      if (m_hasphx) { m_ph=m_phx; return; }
      DD pp(DD(p[0])+DD(p[3])), pm(DD(p[0])-DD(p[3]));
      const DD pt2(DD(p[1])*DD(p[1])+DD(p[2])*DD(p[2]));
      if (abs(pp)>abs(pm)) { if (pp!=DD(0.0)) pm=(m_p2+pt2)/pp; }
      else                 { if (pm!=DD(0.0)) pp=(m_p2+pt2)/pm; }
      m_ph=ATOOLS::Vec4<DD>(DD(0.5)*(pp+pm),DD(p[1]),DD(p[2]),DD(0.5)*(pp-pm));
    }
    void SetExternal(const ATOOLS::Vec4D &p,const double &m)
    { m_p2=DD(m*m); SetPWide(p); }

    // virtuality as sum p_i^2 + 2 sum p_i.p_j, narrowed to double once at the end
    void SumWideMomenta(const Current_Vector &js,ATOOLS::Vec4D &p)
    {
      if (!m_subsset) {
        m_subs.resize(js.size());
        for (size_t i(0);i<js.size();++i)
          m_subs[i]=dynamic_cast<const YFS_Stable_Current*>(js[i]);
        m_subsset=true;
      }
      std::vector<ATOOLS::Vec4<DD> > ph(js.size());
      std::vector<DD> p2(js.size());
      for (size_t i(0);i<js.size();++i) {
        if (m_subs[i]) { ph[i]=m_subs[i]->m_ph; p2[i]=m_subs[i]->m_p2; }
        else {
          const ATOOLS::Vec4D q(js[i]->P());
          ph[i]=ATOOLS::Vec4<DD>(DD(q[0]),DD(q[1]),DD(q[2]),DD(q[3]));
          p2[i]=DD(q.Abs2());
        }
      }
      m_ph=ATOOLS::Vec4<DD>();
      m_p2=DD(0.0);
      for (size_t i(0);i<js.size();++i) {
        m_p2+=p2[i];
        for (size_t j(i+1);j<js.size();++j)
          m_p2+=DD(2.0)*YFSExactLCDot(ph[i],p2[i],ph[j],p2[j]);
        m_ph+=ph[i];
      }
      p=ATOOLS::Vec4D((double)m_ph[0],(double)m_ph[1],
                      (double)m_ph[2],(double)m_ph[3]);
    }

  public:
    YFS_Stable_Current(const double &m): m_p2(m*m) {}
    virtual ~YFS_Stable_Current() {}

    inline void SetPWideExt(const ATOOLS::Vec4<DD> &ph)
    { m_phx=ph; m_hasphx=true; }

    inline void SetPropScale(const double &s) { m_p2prop=s; }
    inline void SetPropShift(const ATOOLS::Vec4D &d)
    { m_pshift=d; m_haveshift=(d[0]!=0.||d[1]!=0.||d[2]!=0.||d[3]!=0.); }
    inline void SetResonanceExponent(const double a,const bool linear=false)
    { m_resexp=a; m_reslinear=linear; }
    inline void SetPropVeto(const bool v) { m_propveto=v; }

    inline double PropScale() const { return m_p2prop; }
    inline const ATOOLS::Vec4D &PropShift() const { return m_pshift; }
    inline bool HavePropShift() const { return m_haveshift; }
    inline double ResonanceExponent() const { return m_resexp; }
    inline bool PropVeto() const { return m_propveto; }
  };// end of class YFS_Stable_Current

}// end of namespace METOOLS

#endif
