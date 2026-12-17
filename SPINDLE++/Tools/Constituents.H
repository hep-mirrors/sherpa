#ifndef SPINDLE_Tools_Constituents_H
#define SPINDLE_Tools_Constituents_H

#include "ATOOLS/Phys/Flavour.H"
#include <map>
#include <string>
#include <vector>

namespace SPINDLE {
  /*!
    ConstituentCharacteristic:

      m_kinmass    MASS_KIN_<tag>    current mass
                                     used for kernels, maps, phase space
      m_dressmass  MASS_DRESS_<tag>  constituent mass
                                     used for tunnelling exponents etc.
      m_ispin  is twice the spin
      m_weight is the popping weight, normalised over the set at construction.
         The default weights are the ones the model has always used:
         -  u, d quarks:   \f$wt = 1\f$
         -  s quarks: \f$wt = \chi_S\f$
         -  \f$ud_0\f$ diquarks: \f$wt = \chi_B\f$
         -  \f$sd_0\f$, \f$su_0\f$ diquarks: \f$wt = \chi_{SQ}\chi_B\f$
         -  \f$dd_1\f$, \f$uu_1\f$ diquarks: \f$wt = \chi_1\chi_B\f$
         -  \f$sd_1\f$, \f$su_1\f$ diquarks: \f$wt = \chi_1\chi_{SQ}\chi_B\f$
         -  \f$ss_1\f$ diquarks: \f$wt = \chi_1\chi_{SS}\chi_B\f$
         with \f$\chi_{B,S}\f$ the baryon and strangeness suppressions and
         \f$\chi_{SQ},\chi_{SS},\chi_1\f$ the single-strange, double-strange and
         spin-1 diquark suppressions.  Each is overridable per flavour by
         POP_WEIGHT_<tag>, and the set is normalised to unit sum after reading.
  */
  class ConstituentCharacteristic {
  public:
    double m_kinmass, m_dressmass;
    int    m_ispin;
    double m_weight, m_smearing;
    ConstituentCharacteristic(double kin=0.,double dress=0.,int is=-1,
                              double wt=0.) :
      m_kinmass(kin), m_dressmass(dress), m_ispin(is), m_weight(wt),
      m_smearing(0.) {}

    double Mass()        const { return m_kinmass;   }
    double DressedMass() const { return m_dressmass; }
    double TotWeight()   const { return m_weight;    }
    int    ISpin()       const { return m_ispin;     }
  };

  typedef std::map<ATOOLS::Flavour,ConstituentCharacteristic *> FlavCCMap;
  typedef FlavCCMap::iterator FlavCCMap_Iterator;

  class Constituents {
    /*!
      One row per settable flavour: kf, settings tag, spin multiplicity, and
      the default popping weight, and the default kinematic mass (larger than
      0 in all cases).  A default mass of 0 means none given: take
      Flavour::Mass(), which is right for the diquarks.
    */
    struct Row { long kf; const char * tag; int ispin; double defwt;
                 double defkin; };
    std::vector<Row> Rows(const bool & diquarks) const;
  public:
    FlavCCMap CCMap;
    Constituents(bool=true);
    ~Constituents();

    //! complain about any constituent left at m_kin = 0; see the definition
    void   WarnOnMasslessConstituents() const;
    double Mass(const ATOOLS::Flavour & flav) const;
    double DressedMass(const ATOOLS::Flavour & flav) const;
    /*!
      The popping weight of a flavour or its antiflavour, normalised to unit
      sum over the table; zero for charm and beauty, and for a flavour not
      in the table.
    */
    double TotWeight(const ATOOLS::Flavour & flav);
    /*!
      The flavours a break-up can make: every entry of the table but the
      gluon and those with c or b.
    */
    std::vector<ATOOLS::Flavour> BreakFlavours() const;
    //! true if this flavour is, or contains, a c or a b -- never popped
    static bool HasHeavyFlavour(const ATOOLS::Flavour & flav);
    int    ISpin(ATOOLS::Flavour & flav);

  };
}

#endif
