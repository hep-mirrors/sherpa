#ifndef SPINDLE_Tools_Isospin_H
#define SPINDLE_Tools_Isospin_H

#include "SPINDLE++/Tools/Multiplet_Table.H"
#include "SPINDLE++/Tools/Cluster.H"
#include <string>
#include <utility>
#include <vector>

namespace SPINDLE {
  /*!
    Isospin, G-parity and the generalised Bose symmetry of two hadrons, as
    selection rules on a cluster's decays.  Isospins are doubled.

    Isospin comes from the quark content alone (Hadron, Constituent):
    - mesons: two light (u, d) quarks give I = 1, one gives 1/2, none 0;
      a flavour-diagonal code is I = 1 for 11x (pi0, rho0, ...) and I = 0
      otherwise (eta, omega, eta', phi, ...);
    - baryons: no light quark gives 0, one 1/2; two give the Lambda type,
      I = 0, when the code's digits run q2 < q3, and I = 1 otherwise; three
      give I = 3/2 for J = 3/2 at L = 0 (the Delta) and 1/2 otherwise;
    - partons: u and d are I = 1/2, a diquark of two light quarks I = 1
      except the spin-0 ud, I = 0.
    I3 = (n_u - n_d)/2 counted with antiquarks negative.

    A cluster is a mixture of isospins: its constituents couple to I with
    |<I_a I3_a; I_b I3_b|I I3>|^2 (Components).  The decays treat the
    components incoherently: a two-hadron channel at (L', S') keeps the
    fraction of its isospin content that the rules allow (ChannelFactors),
          f = sum_{I allowed} c_I |<I1 I3_1; I2 I3_2|I I3>|^2
              / sum_I c_I |<I1 I3_1; I2 I3_2|I I3>|^2,
    with
    - G-parity, for a cluster of a light quark and a light antiquark and
      two non-strange mesons: G1 G2 = (-1)^(l + S + I), G_h = C_n (-1)^I_h
      with C_n = (-1)^(L + S) the C-parity of the neutral member;
    - generalised Bose symmetry, for two members of one isospin multiplet
      (Family): (-1)^(L' + s1 + s2 - S' + I1 + I2 - I) = +1, which is the
      Bose symmetry L' + S' even of two identical hadrons as well.
    Derivations: spindle_algorithms.tex, section on selection rules.
  */
  class Isospin {
  public:
    /*!
      The signed quark content of a hadron: quarks +1, antiquarks -1, per
      flavour d, u, s, c, b at index 1-5; a flavour-diagonal meson counts
      one quark and one antiquark of its flavour.
    */
    static void Content(const ATOOLS::Flavour & fl,int q[6],int qb[6]);

    //! 2I and 2I3 of a hadron; e gives J and L for three light quarks
    static bool Hadron(const ATOOLS::Flavour & fl,const Hadron_Entry & e,
                       int & twoI,int & twoI3);

    //! 2I and 2I3 of a quark, antiquark or (anti)diquark; false otherwise
    static bool Constituent(const ATOOLS::Flavour & fl,int & twoI,int & twoI3);

    //! the cluster's isospin components: (2I, c_I) at its 2I3, c summing to 1
    static std::vector<std::pair<int,double> >
    Components(const ATOOLS::Flavour & f0,const ATOOLS::Flavour & f1,
               int & twoI3);

    /*!
      G-parity of a non-strange meson whose content is u, d (or a diagonal
      ss): C_n (-1)^I; 0 if it has none.
    */
    static int GParity(const ATOOLS::Flavour & fl,const Hadron_Entry & e);

    //! a cluster of a light quark and a light antiquark, the G eigenstates
    static bool GCluster(Cluster * cl);

    /*!
      The isospin multiplet a hadron belongs to: its multiplet, I, baryon
      number and non-light content; two hadrons of one family differ only
      in I3.
    */
    static std::string Family(const ATOOLS::Flavour & fl,const Hadron_Entry & e);

    //! the fraction f per (L', S') of the channel, in the order of LS
    static std::vector<double>
    ChannelFactors(Cluster * cl,const Hadron_Entry & h1,const ATOOLS::Flavour & fl1,
                   const Hadron_Entry & h2,const ATOOLS::Flavour & fl2,
                   const std::vector<std::pair<int,int> > & LS);

    /*!
      Whether the component of isospin 2I survives at (L', S'): G-parity
      when G12 = G1 G2 is not 0, the generalised Bose symmetry when bose.
    */
    static bool Allowed(Cluster * cl,const int & I,const int & G12,const bool & bose,
                        const Hadron_Entry & h1,const Hadron_Entry & h2,
                        const int & I1,const int & I2,const std::pair<int,int> & ls);

    /*!
      A single hadron the cluster may become as far as isospin and
      G-parity go: the cluster has a component at the hadron's I, and for a
      G eigenstate G_h = (-1)^(l + S + I_h).
    */
    static bool SingleAllowed(Cluster * cl,const Hadron_Entry & h,
                              const ATOOLS::Flavour & fl);
  };
}
#endif
