#ifndef METOOLS_Current_Library_VA_0_FF_H
#define METOOLS_Current_Library_VA_0_FF_H

#include "METOOLS/HadronCurrents/Current_Base.H"

namespace METOOLS {
  //////////////////////////////////////////////////////////////////////////
  /// Elementary fermion-antifermion V-A current
  ///
  ///     J^mu = i ubar(p_0) gamma^mu [ v + a gamma_5 ] u(p_1)
  ///          = ubar(p_0) gamma^mu [ cR P_R + cL P_L ] u(p_1),
  ///     cR = i(v+a), cL = i(v-a),  P_{R,L} = (1 +- gamma_5)/2.
  ///
  /// The defaults v = 1, a = -1 give cR = 0, i.e. i gamma^mu (1-gamma_5):
  /// the purely left-handed Standard-Model current. (An earlier version
  /// of this comment wrote [v - a gamma_5], which with these defaults
  /// would be right-handed; the code has always been left-handed.) The
  /// global i is a convention shared with the hadronic currents and
  /// cancels in every rate.
  ///
  /// IN A SEMILEPTONIC D DECAY, e.g. D0 -> K- nu_e e+ with flavour list
  /// "-321,12,-11" (leg 0 = D0, 1 = K-, 2 = nu_e, 3 = e+), the block
  ///
  ///     J1: {Type: VA_0_FF, Indices: [2, 3]}
  ///
  /// builds the lepton current L^mu = ubar(nu_e) gamma^mu (1-gamma_5)
  /// v(e+) of the note's Sec. 1, one four-vector per combination of the
  /// two lepton helicities (2 x 2 = 4 entries). Exchange_ME contracts it
  /// with the hadronic J2 (VA_P_P etc.) and supplies G_F/sqrt(2). Slot 0
  /// must be the barred spinor (here the outgoing neutrino), slot 1 the
  /// unbarred one (the outgoing positron, a v spinor); CheckTopology
  /// throws on a swapped pair. The lepton mass is kept exactly (XYZFunc
  /// takes it from the momenta), which is what lets the f0 term of the
  /// hadronic current show up for muons. Nothing here is a tuning
  /// parameter for D decays: v and a are fixed by the Standard Model.
  ///
  /// NAMING. This directory's convention is <in>_<out>: VA_0_PP is
  /// "nothing in, two pseudoscalars out", VA_P_V is "pseudoscalar in,
  /// vector out". The legacy tag VA_F_F therefore reads as "one
  /// fermion in, one fermion out" - which is right for a tau -> nu_tau
  /// transition current, and wrong for the lepton pair of a
  /// semileptonic decay, where BOTH legs are outgoing. The class is
  /// named VA_0_FF after the latter, which is the topology the charm
  /// table uses throughout.
  ///
  /// The distinction is not cosmetic. The two topologies need
  /// different spinor types (an incoming u versus an outgoing v), and
  /// the existing decay tables already exercise both through this one
  /// class: the tau table has 30 entries of the form Indices: [N, 0] -
  /// index 0 being the decaying particle, i.e. genuinely F -> F - and
  /// 2 entries Indices: [3, 2] with both legs outgoing. XYZFunc
  /// resolves the spinor types itself, so a single implementation is
  /// correct for both; what was missing was any check that the tag
  /// matches the topology actually supplied.
  ///
  /// All THREE tags are registered against this class, and the topology
  /// is measured from how many of the current's legs are incoming rather
  /// than assumed:
  ///   VA_FF_0 : both legs incoming  - an annihilating pair, e.g. the
  ///             e+e- side of e+e- -> mu+mu-.
  ///   VA_F_F  : one in, one out     - a fermion line passing through,
  ///             e.g. tau -> nu_tau, or a t-channel lepton line.
  ///   VA_0_FF : both legs outgoing  - a produced pair, e.g. the lepton
  ///             pair of a semileptonic decay.
  /// A mismatched tag warns; it cannot change the answer, since one
  /// implementation serves all three. What DOES throw is a current whose
  /// two legs are not the same fermion line, which no later stage can
  /// detect and which silently computes a process that does not exist.
  ///
  /// Index order is unchanged: 0 = the BARRED spinor, 1 = the unbarred
  /// one. Parameters: v (default 1), a (default -1).
  ///
  /// OPTIONAL PHOTON, index 2. A third leg must be an outgoing photon,
  /// listed last -- where the Currents: block's Photon: key puts it. The
  /// current then returns the line with that photon radiated from each of
  /// its charged legs,
  ///
  ///   J^mu(h0,h1,lambda) = e sum_i Q_i [ eta_i (p_i.eps*)/(p_i.k) J0^mu
  ///                                      + S_i^mu / (2 p_i.k) ],
  ///   S_0 = ubar_0 eps*-slash k-slash Gamma^mu u_1,
  ///   S_1 = ubar_0 Gamma^mu k-slash eps*-slash u_1,
  ///
  /// with Gamma^mu = gamma^mu (cR P_R + cL P_L). The fermion propagator never
  /// appears: the Dirac equation on the external spinor removes its
  /// p-slash + m exactly, for any sign of the propagator's virtuality, and
  /// leaves one k-slash, which is written as sum_s u(k,s) ubar(k,s) -- the
  /// spin sum runs over a massless pseudo-leg carrying the photon's
  /// momentum. Every spinor comes from the same XYZFunc as the photon-less
  /// current, which keeps the phase conventions of the two in step: that is
  /// what makes the interference between a diagram with the photon here and
  /// one with it elsewhere correct.
  ///
  /// Not handled: an incoming photon, a second photon on the same line, and
  /// the charge-conjugated evaluation (anti = true) the decay path uses.
  /// Each throws.
  ///
  /// Ported from HADRONS++/Current_Library/VA_F_F.{H,C}. Two latent
  /// bugs were fixed rather than transcribed: p_ff was never
  /// initialised although the destructor unconditionally deleted it
  /// (the dead FF_Base/Simple_FF scaffolding is gone, which removes it
  /// by construction), and an unrecognised V_A_FORM_FACTOR called
  /// Abort() instead of throwing.
  //////////////////////////////////////////////////////////////////////////
  class VA_0_FF : public Current_Base {
  private:
    Complex m_cR, m_cL;
  public:
    /// Validate the tag against the topology actually supplied, and that
    /// the two legs really are one fermion line. Called via
    /// Current_Base::SetNIn, not from the constructor: which legs are
    /// incoming is context the constructor does not have.
    void CheckTopology() const override;
    /// A pointlike line: its couplings are exactly v and a. See
    /// Current_Base::UsesVA. The aliases below inherit this.
    inline bool UsesVA() const override { return true; }
    /// Zero couplings (v = a = 0), e.g. a photon on a neutrino line. See
    /// Current_Base::Vanishes and the check in Exchange_ME.
    inline bool Vanishes() const override
    { return m_cR==Complex(0.,0.) && m_cL==Complex(0.,0.); }
    VA_0_FF(const ATOOLS::Flavour_Vector& flavs,
            const std::vector<int>& indices,
            const std::string& name);
    ~VA_0_FF() {}
    void SetModelParameters(struct GeneralModel model) override;
    void Calc(const ATOOLS::Vec4D_Vector& moms, bool anti) override;
  private:
    void CalcWithPhoton(const ATOOLS::Vec4D_Vector& moms, bool anti);
  };

  /// Aliases for the other two topologies. Same implementation; they
  /// exist only so that all three can carry honest, separately checkable
  /// tags. Trivial derived classes rather than further
  /// DEFINE_CURRENT_GETTERs on VA_0_FF, because that macro specialises
  /// Getter<...> on the class and so can only be used once per class.

  /// One leg in, one out: tau -> nu_tau, b -> c, a t-channel lepton line.
  class VA_F_F : public VA_0_FF {
  public:
    VA_F_F(const ATOOLS::Flavour_Vector& flavs,
           const std::vector<int>& indices,
           const std::string& name) :
      VA_0_FF(flavs,indices,name) {}
  };

  /// Both legs in: an annihilating pair, e.g. the e+e- side of
  /// e+e- -> mu+mu-. Only reachable in a scattering process.
  class VA_FF_0 : public VA_0_FF {
  public:
    VA_FF_0(const ATOOLS::Flavour_Vector& flavs,
            const std::vector<int>& indices,
            const std::string& name) :
      VA_0_FF(flavs,indices,name) {}
  };
}

#endif
