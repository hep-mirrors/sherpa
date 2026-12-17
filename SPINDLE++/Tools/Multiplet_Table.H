#ifndef SPINDLE_Tools_Multiplet_Table_H
#define SPINDLE_Tools_Multiplet_Table_H

#include "ATOOLS/Phys/Flavour.H"
#include <vector>
#include <utility>
#include <string>
#include <set>

namespace SPINDLE {

  /*!
    Hadron_Entry is a container tracing quark content, mass, and quantum
    numbers (J, P, C, L, S, Baryon) of a hadron, plus the name of the
    multiplet it belongs to.
  */
  struct Hadron_Entry {
    ATOOLS::Flavour flav;
    double mass;
    int    twoJ;         //!< 2J
    int    P;            //!< +-1
    int    C;            //!< +-1, or 0 when undefined
    int    L, twoS;      //!< the multiplet's orbital and spin labels
    int    q1,q2,q3;     //!< quark content digits; q3 = 0 for a meson
    bool   baryon;
    /*!
      The multiplet this hadron belongs to, from MultipletNameOf(kf).  Carried
      here so Wanted() and Multiplet_Constructor use the one classification
      rather than each re-deriving membership from (L, twoS, twoJ).
    */
    std::string multiname;
  };

  /*!
    The hadron multiplets SPINDLE may decay a cluster into, identified by the
    structure of the PDG code and \f$J^{PC}\f$:
    - Mesons (last digit = 2J+1, preceding two digits the quark content):

      xx1        L=0 S=0   0-+     pi, K, eta, D, B, eta_c ...
      xx3        L=0 S=1   1--     rho, K*, omega, phi, J/psi, Upsilon ...
      xx5        L=1 S=1   2++     a_2, K_2*, f_2, chi_c2 ...
      xx7        L=2 S=1   3--     rho_3, omega_3, phi_3 ...
      10xx1      L=1 S=1   0++     a_0(1450), K_0*(1430), f_0(1370) ...
      10xx3      L=1 S=0   1+-     b_1, h_1, K_1(1270), h_c ...
      20xx3      L=1 S=1   1++     a_1, f_1, K_1(1400), chi_c1 ...
      100xx1     L=0 S=0   0-+     radial excitations, eta_c(2S) ...
      9000xx1    L=1 S=1   0++     a_0(980), f_0(980), K_0* ...

      and the rest of the PDG's table up to J = 3 (MesonLS).

    - Baryons (last digit = 2J+1, preceding three the quark content):

      xxx2       J=1/2 P=+   N, Lambda, Sigma, Xi, Lambda_c, Lambda_b ...
      xxx4       J=3/2 P=+   Delta, Sigma*, Xi*, Omega ...
      10xxx2     J=1/2 P=-   L=1 excitations
      10xxx4     J=3/2 P=-   L=1 excitations

    C is only defined for a self-conjugate content; it is set to 0 otherwise.
  */
  class Multiplet_Table {
  private:
    //! a list of all hadrons
    std::vector<Hadron_Entry> m_entries;
    //! multiplets the table can classify that no anchor claims; reported once
    mutable std::set<std::string> m_unanchored;
    //! anchors in the particle table whose multiplet came out empty
    mutable std::set<long> m_badanchors;

    /*!
      Fill the Hadron_Entry e for the hadron flavour fl: its multiplet name,
      mass, 2J and quark content, then L, S, P (and C) from ClassifyMeson or
      ClassifyBaryon.  False if fl cannot be classified.
    */
    bool Classify(const ATOOLS::Flavour & fl,Hadron_Entry & e) const;

    /*!
      Classifying a meson from two things in its kf code: the orbital digit
      n_L (the ten-thousands) and 2J, the last digit minus one, looked up in
      the PDG's table (MesonLS); the radial digit does not enter.  Classify
      strips the iso flag (the 9000000) before and passes it as iso, which
      makes the meson a 0++ scalar at n_L = 0; f_0(980) = 9010221, whose 1 is
      a counter, is a scalar like a_0(980) = 9000111.  The quark digits are the
      hundreds and the tens; a code with either of them 0 is not a meson.
      C = (-1)^(L+S) is set for a diagonal content (both digits equal) only,
      and stays 0 otherwise.  A pair not in the table is not classified.
    */
    bool ClassifyMeson(const long & kf,const bool & iso,Hadron_Entry & entry) const;

    /*!
      Classifying a baryon: L comes from the n_L digit and parity from it,
      (-1)^L.  S is the smallest of 1/2 and 3/2 that can couple to J, and a
      J neither can reach is refused rather than mis-assigned (see the .C
      file for the details).
    */
    bool ClassifyBaryon(const ATOOLS::Flavour & fl,const long & kf,
                        Hadron_Entry & entry) const;

    /*!
      Report every anchor with a non-zero weight whose multiplet came out
      empty: a weight that switches on nothing.  An anchor at weight 0 is
      off on purpose and not reported.
    */
    void CheckAnchors() const;
  public:
    /*!
      L, 2S and P of a meson from its n_L digit and 2J, the PDG's numbering:

        n_L   2J    L  2S   P     J^PC (neutral)   e.g.
         0     0    0   0   -     0-+              pi, K, eta, D, B
         0     2    0   2   -     1--              rho, K*, omega, phi
         0     4    1   2   +     2++              a_2, K_2*, f_2
         0     6    2   2   -     3--              rho_3, omega_3
         1     0    1   2   +     0++              a_0(1450), K_0*(1430)
         1     2    1   0   +     1+-              b_1, h_1, K_1B
         2     2    1   2   +     1++              a_1, f_1, K_1A
         3     2    2   2   -     1--              rho(1700)
         1     4    2   0   -     2-+              pi_2
         2     4    2   2   -     2--              K_2(1820)
         3     4    3   2   +     2++              f_2(2050)

      and L = 1, 2S = 2, P = + for n_L = 0 and J = 0 with the iso flag (the
      light scalars, f_0(980) folded in by Classify).  False for any other
      pair, so eta(1405) = 9020221 is not taken for a scalar.
    */
    static bool MesonLS(const int & nL,const int & twoJ,const bool & iso,
                        int & L,int & twoS,int & P);
    //! the anchor hadrons whose multiplets the multiplet weights switch on
    static const std::vector<long> & Anchors();
    //! anchors in the particle table whose multiplet came out empty
    const std::set<long> & BadAnchors() const { return m_badanchors; }

    /*!
      The multiplet a hadron belongs to, according to its kf code:

        meson   M_[I<iso>_]R<n_r>_L<L>_S<S>_J<J>   J  = (spin2-1)/2
        baryon  B_[I<iso>_]R<n_r>_L<n_L>_2J<2J>    2J = spin2-1

      with a meson's L and S from MesonLS, so that a_2 is M_R0_L1_S1_J2 and
      a_1 M_R0_L1_S1_J1; a meson MesonLS cannot place keeps its digit,
      M_R<n_r>_N<n_L>_J<J>, and the iso-flagged ones keep theirs as
      M_I<iso>_R<n_r>_L<n_L>_J<J>, the PDG numbering them by mass.  Systematic: every hadron gets a name, because
      the name is built from the digits rather than matched against a list
      of cases.  The one exception is f_0(980) (IsSecondScalar), named with
      the light scalars.
      One decoder, used by both Multiplet_Constructor (to weight and build) and
      Multiplet_Table (to decide membership).
    */
    static std::string MultipletNameOf(const long & kf);

    /*!
      f_0(980), 9010221: the second isoscalar of the light scalar nonet, the 1
      in its ten thousands a counter rather than an orbital excitation.
    */
    static bool IsSecondScalar(const long & kf);

    /*!
      Allowed (L,S) of a pair of hadrons for a given total angular momentum J
      and parity P (of a cluster), with the hadrons' intrinsic parities P1
      and P2 for the flavours in hand (Parity: an antibaryon's is opposite
      to its baryon's).

      The parity condition is (-1)^L = P_cluster * P_1 * P_2, and the triangle
      |L-S| <= J <= L+S on the doubled arguments.  Nothing else enters: no mass,
      no barrier, no radius; C-parity, Bose symmetry and isospin are applied
      by the caller (Cluster_To_Hadrons::MakeChannel).
    */
    static std::vector<std::pair<int,int> >
    AllowedLS(const int & twoJ,const int & P,
              const Hadron_Entry & h1,const Hadron_Entry & h2,
              const int & P1,const int & P2);

    /*!
      An empty table; Init fills it.
    */
    Multiplet_Table();

    /*!
      Build the table of all multiplets: scans Sherpa's kf table, keeps every
      hadron that can be classified and whose multiplet is wanted, sorted by
      mass, and reports unanchored multiplets and empty anchors.
    */
    void Init();

    /*!
      Is this entry in a multiplet whose weight is non-zero?  An entry whose
      multiplet no anchor claims is not, and is remembered for the report.
    */
    bool Wanted(const Hadron_Entry & e) const;

    /*!
      The entry for a hadron flavour, or NULL; an antiparticle resolves to
      its own entry.
    */
    const Hadron_Entry * Entry(const ATOOLS::Flavour & h) const;

    /*!
      All entries, sorted by mass.
    */
    const std::vector<Hadron_Entry> & Entries() const { return m_entries; }

    /*!
      The intrinsic parity of the hadron fl, whose entry is e: the entry's
      parity, opposite for an antibaryon.
    */
    static int Parity(const Hadron_Entry & e,const ATOOLS::Flavour & fl) {
      return (e.baryon && fl.IsAnti()) ? -e.P : e.P;
    }
  };
}
#endif
