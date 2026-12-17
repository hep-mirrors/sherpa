#ifndef SPINDLE_Tools_Hadron_Emission_H
#define SPINDLE_Tools_Hadron_Emission_H

#include "SPINDLE++/Tools/Single_Transitions.H"
#include "SPINDLE++/Tools/Gluon_Splitting_Function.H"
#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "SPINDLE++/Tools/Proto_Particle.H"
#include <vector>

namespace SPINDLE {
  class Formation_Time;

  /*!
    An accepted hadron emission, drawn but not yet built: the popped flavour
    and the hadron, its z, the hadron's and the daughter's momenta, the
    daughter's helicity, and the pair's invariant S.
  */
  struct Hadron_Split {
    ATOOLS::Flavour popped, hadron;
    double          z = -1., S = 0.;
    ATOOLS::Vec4D   ph, pd;
    int             lamdaughter = 0;
  };

  /*!
    One hadron straight out of a (spectator, gluon) pair, with the surviving
    gluon daughter left behind.  Choosing the hadron species fixes everything else,
    when we assume that kT = 0 in the gluon splitting into two quarks/diquarks.
    The two constituents of the hadron are back to back in its own rest frame,
    so their spin projections on the common axis are lam_spec and -lam_partner: a
    pseudoscalar needs S_z = 0 and therefore equal helicities, which fixes the
    helicity of the gluon daughter that stays outside the hadron.
  */
  class Hadron_Emission {
  private:
    Single_Transitions * p_stransitions;
    //! the pair kernel and its propagator, shared with the splitter
    const Gluon_Splitting_Function * p_kernel;
    //! where partons form, for the daughter
    const Formation_Time           * p_formation;
    //! the flavours a break-up can make
    std::vector<ATOOLS::Flavour>     m_flavs;
    double HadronWeight(const ATOOLS::Flavour & kf,const ATOOLS::Flavour & h,
                        const double & wt,const double & S,const double & mspec,
                        const double & mf,double & zh) const;
    bool TwoBody(const ATOOLS::Vec4D & Q,const ATOOLS::Vec4D & pgluon,
                 const double & mh,const double & mf,ATOOLS::Vec4D & phadron,
                 ATOOLS::Vec4D & pd) const;
  public:
    Hadron_Emission();

    /*!
      Takes the pair kernel and where partons form, and reads the break-up
      flavours.
    */
    void Init(const Gluon_Splitting_Function & kernel,
              const Formation_Time & formation);

    //! the flavour entering the hadron.
    static ATOOLS::Flavour Partner(const ATOOLS::Flavour & spec,
                                   const ATOOLS::Flavour & f);
    //! the lightest hadron of this content
    ATOOLS::Flavour LightestHadron(const ATOOLS::Flavour & spec,
                                   const ATOOLS::Flavour & partner) const;
    /*!
      The species this content becomes, at a fixed popped flavour, chosen by

          w_wave x P(z,y) x 1/(t + t0) ,

      with z implied by the species' own mass and t = m_f^2/z(1-z) at kT = 0.
      kf_none if nothing fits.  z comes back for the species chosen.
    */
    ATOOLS::Flavour SelectHadron(const ATOOLS::Flavour & spec,
                                 const ATOOLS::Flavour & partner,
                                 const double & S,const double & mspec,
                                 const double & mf,double & z) const;
    /*!
      The popped flavour and the species together, by the same weight summed
      over both.

      The flavour has to be drawn and not taken in list order, and the factor
      that makes the difference is the propagator: at kT = 0 the virtuality is
      t = m_f^2/z(1-z), which is at least 4 m_f^2, so 1/(t + t0) suppresses a
      heavy flavour by roughly 1/4m_f^2 against a light one.  Without it a
      diquark is as likely as a down quark whenever both clear the threshold.
    */
    bool SelectFlavour(const ATOOLS::Flavour & spec,const double & S,
                       const double & mspec,ATOOLS::Flavour & popped,
                       ATOOLS::Flavour & hadron,double & z) const;
    //! the light-cone fraction the daughter takes, for a given hadron mass.
    //! Closed form: the two-body kinematics has no freedom left once kT = 0.
    static double ZFor(const double & S,const double & mspec,
                       const double & mh,const double & mf);
    //! the pair mass this emission needs, or -1 if the content has no hadron
    double Threshold(const ATOOLS::Flavour & spec,
                     const ATOOLS::Flavour & popped) const;
    /*!
      Build the hadron and the daughter.  The popped flavour is chosen here
      rather than passed in -- it is fixed by the same weight that picks the
      species, and the caller reads it off the daughter.  Both come back as
      new Proto_Particles carrying flavour, momentum, mass and helicity, and
      the caller owns both.  The daughter is placed where the gluon splits,
      as Cluster_Emission places its daughters, with the gluon's spread and
      its own; an end with no helicity leaves the daughter without
      one, i.e. unpolarised.  z is the light-cone fraction the daughter took of
      the gluon -- implied by the kinematics rather than solved for, and
      returned only for comparison with the (t,z) branch.

      False if the content has no hadron or the pair cannot reach
      m_hadron + m_daughter.
    */
    bool operator()(Proto_Particle * end,Proto_Particle * gluon,
                    Proto_Particle * & hadron,Proto_Particle * & daughter,
                    double & z) const;

    /*!
      Draw the emission: flavour and hadron, the two-body kinematics and the
      daughter's helicity; false if the pair cannot make it.
    */
    bool DrawHadron(Proto_Particle * end,Proto_Particle * gluon,
                    Hadron_Split & split) const;

    /*!
      Build a drawn emission: the hadron, and the daughter placed where the
      gluon splits.
    */
    void BuildHadron(Proto_Particle * end,Proto_Particle * gluon,
                     const Hadron_Split & split,Proto_Particle * & hadron,
                     Proto_Particle * & daughter) const;
    /*!
      The helicity the hadron's other constituent carries, given the end's,
      and hence the daughter's, all doubled.  The two constituents of spins
      s_end and s_partner are back to back in the hadron's rest frame, so the
      hadron's projection is M = lam_end - lam_partner, and lam_partner is
      drawn with |<s_end lam_end; s_partner, -lam_partner | J M>|^2: equal
      helicities for a pseudoscalar of two spin-1/2, one M = 0 against two
      M = +-1 for a vector, and the same rule for a baryon of a quark and a
      diquark.  An end helicity its spin cannot have is treated as
      unpolarised.  False if no projection couples to J.
    */
    static bool Helicities(const ATOOLS::Flavour & hadron,
                           const ATOOLS::Flavour & end,
                           const ATOOLS::Flavour & partner,
                           const int & lamspec,int & lampartner,
                           int & lamdaughter);
    /*!
      Which partner helicities this species admits with that end helicity,
      without choosing one: those with a nonzero coupling to J, the one equal
      to lam_end first if it is among them.  Used where the answer has to be
      a rule rather than a draw: with both sides of a splitting becoming
      hadrons, the two daughters are tied together and the pair of species is
      allowed only if the two lists can be satisfied at once.  Returns how
      many, writing them into lam[3].
    */
    static int PartnerHelicities(const ATOOLS::Flavour & hadron,
                                 const ATOOLS::Flavour & end,
                                 const ATOOLS::Flavour & partner,
                                 const int & lamspec,int lam[3]);
  };
}
#endif
