#ifndef SPINDLE_Tools_Multiplet_Constructor_H
#define SPINDLE_Tools_Multiplet_Constructor_H

#include "SPINDLE++/Tools/Wave_Function.H"
#include <string>
#include <set>
#include <vector>
#include <map>

namespace SPINDLE {
  /*!
    What the kf code of one hadron says, decoded by
    Multiplet_Constructor::ExtractInfo, and the weights it is built with.
  */
  struct HadInfo {
    ATOOLS::Flavour flav;
    int         iso;              //!< 1 for the 9000xxx codes, else 0
    int         exr, exl;         //!< radial and orbital excitation digits
    int         fl3, fl2, fl1;    //!< quark digits; fl3 = 0 for a meson
    int         spin2;            //!< the last digit, 2J+1
    bool        barrable;         //!< has a distinct antiparticle
    std::string multiname;        //!< Multiplet_Table::MultipletNameOf(kf)
    double      multiwt;          //!< the multiplet's weight
    double      extrawt;          //!< hadron-specific factors on top of it

    /*!
      One line per hadron, for the test output.
    */
    friend std::ostream & operator<<(std::ostream & s,const HadInfo & info);
  };

  class Multiplet_Constructor {
  private:
    bool    m_test;
    //! Singlet_Weight: the weight of an isoscalar's flavour-singlet part
    //! relative to its octet part, sin^2 and cos^2 of the mixing angle; above
    //! 1 it enhances the singlet
    double  m_singletweight;
    double  m_etam, m_etapm, m_cse, m_bse, m_bce, m_hcbe, m_hbbe, m_sbm;
    HadInfo m_info;

    std::map<std::string,std::set<ATOOLS::Flavour> > m_multiplets;
    //! hadrons in anchored multiplets whose wave function could not be built;
    //! reported at the end of construction rather than skipped in silence
    std::vector<ATOOLS::Flavour> m_nowavefn;
    Wave_Functions m_wavefunctions;

    /*!
      This is where the work gets organised:
      - iterate over all hadrons in Hadron_Init:
        - extract flavour, spin and excitation information,
        - attach hard-coded quark-diquark wavefunctions
        - put the hadrons in multiplets.
        - add "anti-mesons" in same multiplet
        - add anti-baryons in separate multiplets
    */
    void CreateMultiplets();

    /*!
      Put the hadron in m_info into its multiplet, with its conjugate for a
      meson; a baryon's antibaryon gets its own wave function and its own
      "Anti-" multiplet.
    */
    void AddToMultiplets();

    /*!
      List the hadrons of anchored multiplets that got no wave function,
      once, at the end of the construction.
    */
    void ReportMissing() const;

    /*!
      The c-s, b-s and b-c enhancements of a meson containing both flavours,
      multiplied into its extra weight.
    */
    void HeavyEnhancement();

    /*!
      An isoscalar of the light scalar nonet, f_0(500) or f_0(980), as the
      singlet- or octet-like state at Mixing_0++, with its extra weight.
    */
    void ScalarIsoscalar();

    /*!
      The charm- and beauty-baryon enhancements, and the heavy-strange and
      heavy-heavy ones, multiplied into a baryon's extra weight.
    */
    void BaryonEnhancement();

    /*!
      The wave function of an octet-like baryon (spin 1/2, and the radially
      excited spin 3/2), chosen by the ordering of its quark digits.
    */
    void OctetLike();

    /*!
      The wave function of a decuplet-like baryon (spin 3/2); the heavy ones
      are practically unknown and get the simplest form.
    */
    void DecupletLike();

    /*!
      extracting the information from the kfcode:
      - flavour content, spin, excitations (L, R), iso-flag (the 9000's)
      - adding a multiplet name base on the kf-code (see Multiplet_Table)
    */
    bool        ExtractInfo(const kf_code & kfc);

    /*!
      reading and attaching a multiplet-specific weight to all hadrons
      in the multiplet
    */
    void        FillMultipletWeights();

    /*!
      The multiplet's singlet-octet mixing angle, by J: Mixing_0+, 1-, 2+,
      and Mixing_0++ for the light scalars.
    */
    double      MixingAngle();

    /*!
      Constructing wave functions and (if relevant), add hadron-specific
      "extra" weights to the HadInfo.
    */
    bool ConstructWaveFunction();

    /*!
      Identifying which kind of meson the kfcode in m_info describes
      and, if necessary, adding meson-type-specific weights.
    */
    bool ConstructMesonWaveFunction();

    /*!
      Meson wave functions for \f$q_i\bar{q}_j\f$ for \f$i\ne j\f$ or
      for both quarks being heavy flavours:
      \f[\psi = |q_i\bar{q}_j\rangle\f]
    */
    Wave_Function * TrivialMesonWaveFunction();

    /*!
      Meson wave functions for \f$q_i\bar{q}_j\f$ for \f$i=j=1\f$:
      \f[\psi = \frac{1}{\sqrt{2}}|u\bar{u}-d\bar{d}\rangle\f]
    */
    Wave_Function * Pi0WaveFunction();

    /*! meson wave functions for \f$q_i\bar{q}_j\f$ for \f$i=j=2\f$:
        \f[\psi =
           \left(\frac{\cos\theta}{\sqrt{6}}-\frac{\sin\theta}{\sqrt{3}}\right)
           \cdot|u\bar{u}+d\bar{d}\rangle
           -
          \left(\frac{2\cos\theta}{\sqrt{6}}+\frac{\sin\theta}{\sqrt{3}}\right)
           \cdot|s\bar{s}\rangle\,,
        \f]
        where \f$\theta\f$ is the singlet-octet mixing angle in the respective
        meson multiplet.
    */
    Wave_Function * OctetMesonWaveFunction();

    /*! meson wave functions for \f$q_i\bar{q}_j\f$ for \f$i=j=3\f$:
        \f[\psi =
           \left(\frac{\sin\theta}{\sqrt{6}}+\frac{\cos\theta}{\sqrt{3}}\right)
           \cdot|u\bar{u}+d\bar{d}\rangle
           -
          \left(\frac{2\sin\theta}{\sqrt{6}}-\frac{\cos\theta}{\sqrt{3}}\right)
           \cdot|s\bar{s}\rangle\,,
        \f]
        where \f$\theta\f$ is the singlet-octet mixing angle in the respective
        meson multiplet.
    */
    Wave_Function * SingletMesonWaveFunction();

    /*! constructing wave functions and (if relevant), add hadron-specific
        "extra" weights to the HadInfo:
       SU(3) baryon wave functions according to
             Lichtenberg, Namgung, Wills & Predazzi
       Octet like -- there are two kinds of multiplets here:
       the 56-plet and the 70-plet: the former have one Lambda in SU(3), the
       latter have two Lambda's, the extra on being a singlet, with no or little
       missing with the "normal" Sigma and Lambda - quite often the heavies
       are unknown
    */
    bool ConstructBaryonWaveFunction();

    /*!
      "Barring" the baryon wave functions: the antibaryon's from the
      baryon's, every component conjugated.
    */
    bool ConstructAntiBaryonWaveFunction(ATOOLS::Flavour & flav);

    /*!
      codes 2112
      \f[
      \psi = \frac{1}{\sqrt{3}} |u(dd)_1\rangle +
             \frac{1}{\sqrt{6}} |d(ud)_1\rangle +
	     \frac{1}{\sqrt{2}} |d(ud)_0\rangle
      \f]
    */
    Wave_Function * NeutronWaveFunction();

    /*!
      codes 2212
      \f[
      \psi = \frac{1}{\sqrt{3}} |d(uu)_1\rangle +
             \frac{1}{\sqrt{6}} |u(ud)_1\rangle +
	     \frac{1}{\sqrt{2}} |u(ud)_0\rangle
      \f]
    */
    Wave_Function * ProtonWaveFunction();

    /*!
      codes 3212
      \f[
      \psi = \frac{1}{\sqrt{3}}  |s(ud)_1\rangle +
             \frac{1}{\sqrt{12}} |d(su)_1\rangle +
             \frac{1}{\sqrt{4}}  |d(su)_0\rangle +
             \frac{1}{\sqrt{12}} |u(sd)_1\rangle +
	     \frac{1}{\sqrt{4}}  |u(sd)_0\rangle
      \f]
    */
    Wave_Function * SigmaWaveFunction();

    /*!
      codes 3122
      \f[
      \psi = \frac{1}{\sqrt{3}}  |s(ud)_0\rangle +
             \frac{1}{\sqrt{12}} |d(su)_0\rangle +
             \frac{1}{\sqrt{4}}  |d(su)_1\rangle +
             \frac{1}{\sqrt{12}} |u(sd)_0\rangle +
	     \frac{1}{\sqrt{4}}  |u(sd)_1\rangle
      \f]
    */
    Wave_Function * LambdaWaveFunction();

    /*!
      codes 2132 - assumed singlet
      \f[
      \psi = \frac{1}{\sqrt{3}} |s(ud)_0\rangle +
             \frac{1}{\sqrt{3}} |d(su)_0\rangle +
             \frac{1}{\sqrt{3}} |u(sd)_0\rangle
      \f]
    */
    Wave_Function * Lambda1WaveFunction();

    /*!
      codes Qxy2 with x,y light quarks and x>=y.  this is a wild guess ...
      \f[
      \psi = |Q(xy)_1\rangle
      \f]
    */
    Wave_Function * SigmaHWaveFunction();

    /*!
      codes Qxy2 with x,y light quarks and x<y.  this is a wild guess ...
      \f[
      \psi = |Q(yx)_0\rangle
      \f]
    */
    Wave_Function * LambdaHWaveFunction();

    /*!
      codes qqq4
      \f[
      \psi = |q(qq)_1\rangle
      \f]
    */
    Wave_Function * DeltaPPWaveFunction();

    /*!
      codes 2214, 3314, 3324 write it as qqx4
      \f[
      \psi = \frac{1}{\sqrt{3}} |x(qq)_1\rangle +
             \sqrt{\frac{2}{3}} |q(qx)_1\rangle
      \f]
    */
    Wave_Function * DeltaPWaveFunction();

    /*!
      codes 2114, 3114, 3224, write it as qxx4
      \f[
      \psi = \frac{1}{\sqrt{3}} |q(xx)_1\rangle +
             \sqrt{\frac{2}{3}} |x(qx)_1\rangle
      \f]
    */
    Wave_Function * Delta0WaveFunction();

    /*!
      codes 3214
      \f[
      \psi = \frac{1}{\sqrt{3}} |s(ud)_1\rangle +
             \frac{1}{\sqrt{3}} |d(su)_1\rangle +
	     \frac{1}{\sqrt{3}} |u(sd)_1\rangle 
      \f]
    */
    Wave_Function * DecupletSigmaWaveFunction();

    /*!
      codes Qxy4 
      \f[
      \psi = |Q(xy)_1\rangle 
      \f]
    */
    Wave_Function * HeavyDecupletWaveFunction();
  public:
    /*!
      Reads the weights and builds every multiplet and wave function at
      once; test=true is for testing the construction with the transitions.
    */
    Multiplet_Constructor(bool test=false);

    /*!
      Deletes the wave functions.
    */
    ~Multiplet_Constructor();

    /*!
      The wave functions of all hadrons built, by flavour.
    */
    Wave_Functions * GetWaveFunctions() { return &m_wavefunctions; }
  };
}

#endif
