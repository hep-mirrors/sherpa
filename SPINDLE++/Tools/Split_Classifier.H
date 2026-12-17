#ifndef SPINDLE_Tools_Split_Classifier_H
#define SPINDLE_Tools_Split_Classifier_H

//! for Partner, which is one rule and belongs in one place
#include "SPINDLE++/Tools/Hadron_Emission.H"
#include <string>
#include <vector>

namespace SPINDLE {
  class Double_Transitions;
  enum class Split_Type { CC = 0, CH, HC, HH, none };
  std::string ToString(const Split_Type & t);

  struct Split_Choice {
    Split_Type      m_type;
    ATOOLS::Flavour m_popped;     //!< what the gluon broke into
    ATOOLS::Flavour m_hl, m_hr;   //!< the hadrons, where a side is one
    double          m_zmin, m_zmax;
    double          m_weight;
    int             m_lamleft, m_lamright;
    Split_Choice() : m_type(Split_Type::none), m_zmin(1.), m_zmax(0.),
                     m_weight(0.), m_lamleft(0), m_lamright(0) {}
  };

  class Split_Classifier {
  public:
    /*!
      The invariants of one L-g-R system, gathered once so the mass relations
      below can be written in them.
    */
    struct Trio {
      double m_ml2, m_mr2;    //!< the two spectator masses
      double m_sl, m_sr;      //!< (p_L+p_g)^2 and (p_g+p_R)^2
      double m_slr, m_stot;   //!< (p_L+p_R)^2 and the whole system
      Trio() : m_ml2(0.), m_mr2(0.), m_sl(0.), m_sr(0.), m_slr(0.),
               m_stot(0.) {}
      bool Valid() const
      { return m_sl>m_ml2 && m_sr>m_mr2 && m_stot>0.; }
    };
  private:
    Single_Transitions      * p_stransitions;
    Double_Transitions      * p_dtransitions;
    Gluon_Splitting_Function  m_kernel;
    std::vector<ATOOLS::Flavour> m_flavs;

    double TwoHadronMass(const ATOOLS::Flavour & spec,
                         const ATOOLS::Flavour & f) const;
    //! the species of this content and their wave-function weights
    Single_Transition_List * Species(const ATOOLS::Flavour & spec,
                                     const ATOOLS::Flavour & f) const;
    //! the kernel at the z a fixed mass implies, with kT = 0
    double KernelAt(const ATOOLS::Flavour & f,const double & z,
                    const double & stot,const double & mf2) const;
    //! the CC entry for one flavour: a range where both sides clear their
    //! two-hadron thresholds
    void AddCC(std::vector<Split_Choice> & out,const Trio & geo,
               const ATOOLS::Flavour & f,const double & mf2,
               const double & zcl,const double & zcr) const;
    /*!
      The CH and HC entries for one flavour, one per species of the hadron
      side.  `left` says which side is the hadron; the two differ by which
      spectator's content is looked up and which way the z bound runs, so
      they are one method rather than two mirrored ones.
    */
    void AddCH(std::vector<Split_Choice> & out,const Trio & geo,
               const ATOOLS::Flavour & spec,const ATOOLS::Flavour & f,
               const double & mf2,const int & lamspec,const double & zbound,
               const bool & left) const;
    //! the HH entries for one flavour: every species pair that fits and whose
    //! helicity demands can be met at once
    void AddHH(std::vector<Split_Choice> & out,const Trio & geo,
               const ATOOLS::Flavour & fl,const ATOOLS::Flavour & fr,
               const ATOOLS::Flavour & f,const double & mf2,
               const int & laml,const int & lamr) const;
  public:
    Split_Classifier();
    void Init();

    static Trio Geometry(Proto_Particle * left,Proto_Particle * gluon,
                         Proto_Particle * right);
    /*!
      The side masses at finite kT.

      Writing the daughter in a Sudakov basis with kT orthogonal to both
      spectators, p_b = z p_g + beta p_R + k_T with beta fixed by p_b^2 = m_f^2,

          M_L^2 = m_L^2 + m_f^2 + z (s_Lg - m_L^2)
                  + (m_f^2 + kT^2)(s_LR - m_L^2 - m_R^2) / (z (s_gR - m_R^2))

      and similar for the right.  The last term is what kT costs, and it
      does not vanish at kT = 0: a massive daughter cannot be exactly collinear,
      so the m_f^2 in it is there even then.
    */
    static double MassL2(const Trio & t,const double & mf2,const double & z,
                         const double & kt2);
    static double MassR2(const Trio & t,const double & mf2,const double & z,
                         const double & kt2);
    /*!
      The largest kT^2 at this z that still leaves the two sides inside the
      system, M_L + M_R <= sqrt(s_tot), capped at ktcap if that is smaller.
    */
    static double KTMax(const Trio & t,const double & mf2,const double & z,
                        const double & ktcap);
    //! the z at which the left (right) side has mass M, at this kT^2; -1 if
    //! there is no root in (0,1).  Quadratic, because the kT term goes as 1/z.
    static double ZForMassL(const Trio & t,const double & mf2,
                            const double & M,const double & kt2);
    static double ZForMassR(const Trio & t,const double & mf2,
                            const double & M,const double & kt2);
    /*!
      Every option this system admits, one entry per (type, flavour) that is
      open, in the order CC, CH, HC, HH.
    */
    std::vector<Split_Choice>
    Options(Proto_Particle * left,Proto_Particle * gluon,
            Proto_Particle * right) const;
    /*!
      One option, by the priority CC, then CH against HC, then HH.
    */
    Split_Choice Select(Proto_Particle * left,Proto_Particle * gluon,
                        Proto_Particle * right) const;
  };
}
#endif
