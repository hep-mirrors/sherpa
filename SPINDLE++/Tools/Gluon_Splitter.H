#ifndef SPINDLE_Tools_Gluon_Splitter_H
#define SPINDLE_Tools_Gluon_Splitter_H

#include "SPINDLE++/Tools/Singlet_Tools.H"
#include "SPINDLE++/Tools/Gluon_Splitting_Function.H"
#include "SPINDLE++/Tools/Splitting_Kinematics.H"
#include "SPINDLE++/Tools/Mass_Shifter.H"
#include <functional>
#include <vector>

namespace SPINDLE {
  class Formation_Time;

  /*!
    A split, drawn but not yet built: the pair's flavour, z and kT^2, the
    gluon's mass squared, the daughter on the spectator's side (pb), the
    other (pa), the spectator's new momentum (psn), and the invariant s of
    spectator and gluon.  The gluon's momentum and linear polarisation as it
    split (pg, lpol).
  */
  struct Split_Result {
    ATOOLS::Flavour f;
    double          z, kt2, ms2, s;
    ATOOLS::Vec4D   pb, pa, psn, pg;
    ATOOLS::Vec3D   lpol;

    /*!
      An empty result, z = -1.
    */
    Split_Result();
  };

  //! the mass the cluster of a popped flavour must reach
  typedef std::function<double(const ATOOLS::Flavour &)> Split_Threshold;
  //! whether a split is accepted, given its momenta
  typedef std::function<bool(const Split_Result &)> Split_Accept;

  /*!
    What to split and how.  The gluon and the spectator, whose cluster the
    daughter pb joins; the mass each flavour's cluster must reach
    (threshold) and any further condition on the split (accept).

    The system that pays the virtual mass (NULL: spectator and gluon).  A
    fixed flavour restricts the split to that flavour.
  */
  struct Split_Request {
    Proto_Particle * gluon, * spectator;
    const std::vector<Proto_Particle *> * system;
    const ATOOLS::Flavour * fixed;
    Split_Threshold  threshold;
    Split_Accept     accept;

    /*!
      The required parts; no system or fixed flavour.
    */
    Split_Request(Proto_Particle * gl,Proto_Particle * spec,
                  const Split_Threshold & thr,
                  const Split_Accept & acc);
  };

  /*!
    Splits a gluon into a flavour pair f fbar: the one place where this
    happens.  A Split_Request says which gluon, against which spectator,
    and what the clusters must reach; the operator returns the
    accepted split as a Split_Result, which the caller builds.

    What it decides: the flavour, by its popping weight (the constituent
    table's, Constituents::TotWeight); the pair's light-cone fraction z,
    from the pair kernel; and its relative transverse momentum kT.  What it
    builds: the pair's momenta, and the daughters' production points
    (Place).

    The virtual-mass split (VirtualSplit): the gluon gets the virtual mass
    of its pair,

        m*^2 = (kT^2 + m_f^2) / (z(1-z)),

    paid by the system it belongs to (System_Payer), and decays in its rest
    frame.

  */
  class Gluon_Splitter {
  private:
    const Gluon_Splitting_Function * p_kernel;
    const Formation_Time           * p_formation;
    Splitting_Kinematics       m_kinematics;
    //! the flavours a break-up can make, from the constituent table
    std::vector<ATOOLS::Flavour> m_flavs;
    //! gluon_kt2max: the ceiling of every split's kT^2, GeV^2;
    //! none at 0 or below
    double m_kt2max;
    //! gluon_trials: the trials of a draw
    size_t m_trials;
    //! rescales a paying system onto the gluon's virtual mass
    Mass_Shifter m_shifter;

    //! the test harness's access to the dipole draw's overestimator

    /*!
      Who pays a gluon's virtual mass in SplitVirtual: how much mass it can
      pay, the gluon it makes of that mass, and how a refused trial is
      undone.
    */
    class Payer {
    public:
      /*!
        A payer is used through this interface only.
      */
      virtual ~Payer() {}

      /*!
        The largest mass the gluon can take.
      */
      virtual double Capacity() const = 0;

      /*!
        The gluon at mass squared ms2: in the result its momentum, linear
        polarisation, the spectator's new momentum and s; the frame Q its
        decay axis is taken in, and the linear polarisation its decay uses.
        False if it cannot be made.
      */
      virtual bool Pay(const double & ms2,Split_Result & result,
                       ATOOLS::Vec4D & Q,ATOOLS::Vec3D & lpol) = 0;

      /*!
        Undo a refused trial.
      */
      virtual void Restore() = 0;
    };

    /*!
      Formation's payer: the gluon exists, and a system it belongs to is
      rescaled by the Mass_Shifter onto the gluon's new mass.  A refused
      trial restores every momentum and the gluon's mass.
    */
    class System_Payer : public Payer {
    private:
      const Mass_Shifter                  & m_shifter;
      const std::vector<Proto_Particle *> & m_system;
      Proto_Particle                      * p_gluon, * p_spectator;
      double                                m_mass0;
      std::vector<ATOOLS::Vec4D>            m_keep;
      std::vector<Spin_State>               m_spins;
    public:
      /*!
        The gluon in its paying system, with its mass at the start, and the
        spectator whose cluster the daughter pb joins.
      */
      System_Payer(const Mass_Shifter & shifter,
                   const std::vector<Proto_Particle *> & system,
                   Proto_Particle * gluon,Proto_Particle * spectator);

      /*!
        The system's mass less every other parton's own; -1 for fewer than
        two partons.
      */
      double Capacity() const;

      /*!
        The gluon on its new mass, the system rescaled around it; the decay
        axis in the system's frame, the gluon's own polarisation.
      */
      bool Pay(const double & ms2,Split_Result & result,ATOOLS::Vec4D & Q,
               ATOOLS::Vec3D & lpol);

      /*!
        Every momentum and the gluon's mass as before the trial.
      */
      void Restore();
    };

    /*!
      z of a pair of flavour f, from its kernel (GLUON_SPLIT_Z).
    */
    double DrawZ(const ATOOLS::Flavour & f) const;

    /*!
      kT^2 from 1/(kT^2 + t_0(z)), t_0(z) = m^2 + z(1-z) GLUON_T0, up to
      kt2max and GLUON_KT2MAX, by inverse transform; -1 if the range is
      empty.  m^2 is m_f^2 for a pair, (1-z)^2 m_e^2 for an emission.
    */
    double DrawKT2(const double & z,const double & m2,
                   const double & kt2max) const;

    /*!
      A flavour drawn by weight.
    */
    ATOOLS::Flavour DrawFlavour(const std::vector<ATOOLS::Flavour> & fl,
                                const std::vector<double> & w) const;

    /*!
      z and kT^2 of the pair, kT within what a gluon of mass up to msmax
      allows, and the virtual mass squared that follows.
    */
    bool DrawPair(const ATOOLS::Flavour & f,const double & msmax,
                  double & z,double & kt2,double & ms2) const;

    /*!
      The gluon at P decays in its rest frame into the pair, z along its
      direction of motion in Q's frame; the azimuth weighted by the linear
      polarisation eps.  pb carries the fraction z.
    */
    bool DecayGluon(const ATOOLS::Vec4D & P,const ATOOLS::Vec4D & Q,
                    const ATOOLS::Flavour & f,const double & z,
                    const double & kt2,const ATOOLS::Vec3D & eps,
                    ATOOLS::Vec4D & pb,ATOOLS::Vec4D & pa) const;

    /*!
      cos 2 dphi: the angle between the pair's transverse momentum and the
      gluon's polarisation axis; 0 without one.
    */
    static double Cos2DPhi(const ATOOLS::Vec4D & pg,const ATOOLS::Vec3D & eps,
                           const ATOOLS::Vec4D & pb);

    /*!
      t_0(z) = m^2 + z(1-z) GLUON_T0, the regulator of the kT draw; m^2 is
      m_f^2 for a pair, (1-z)^2 m_e^2 for an emission off a massive emitter.
    */
    double T0(const double & z,const double & mf2) const;

    /*!
      The polarisation weight of a pair built along pb: at most 1 plus the
      gluon's linear degree |eps|, which is what its acceptance divides by.
    */
    double PolFactor(const ATOOLS::Flavour & f,const ATOOLS::Vec4D & pg,
                     const ATOOLS::Vec3D & eps,const ATOOLS::Vec4D & pb,
                     const double & z,const double & kt2,
                     const double & mf2) const;

    /*!
      Whether the cluster of the spectator's new momentum and pb reaches the
      threshold of the result's flavour.
    */
    static bool Clears(const Split_Request & request,
                       const Split_Result & result);

    /*!
      The split's z and kT, and the angle of its plane to the gluon's
      linear polarisation.
    */
    static void FillAnalysis(const Split_Result & result);

    /*!
      The flavours and their popping weights, or the one fixed flavour;
      returns the sum of the weights.
    */
    double PoppingFlavours(const ATOOLS::Flavour * fixed,
                           std::vector<ATOOLS::Flavour> & fl,
                           std::vector<double> & w) const;

    /*!
      The virtual-mass split, paid by the system.
    */
    bool VirtualSplit(const Split_Request & request,
                      Split_Result & result) const;

    /*!
      The gluon's mass paid by its system (System_Payer).  The kept partons
      stay out of the paying system for the first half of the trials and
      join it only if none succeeds.
    */
    bool SystemSplit(const Split_Request & request,
                     const std::vector<ATOOLS::Flavour> & fl,
                     const std::vector<double> & w,
                     Split_Result & result) const;

    /*!
      The paying system without c and b, which keep their momenta.
    */
    std::vector<Proto_Particle *>
    PayingSystem(const std::vector<Proto_Particle *> & system,
                 const Proto_Particle * gluon) const;

    /*!
      Up to ntrials trials: a flavour, the pair's z and kT and so the
      gluon's mass, paid by the payer, the gluon decayed, the thresholds and
      the request's acceptance checked; a refused trial is undone by the
      payer.
    */
    bool SplitVirtual(Payer & payer,const Split_Request & request,
                      const std::vector<ATOOLS::Flavour> & fl,
                      const std::vector<double> & w,
                      const size_t & ntrials,Split_Result & result) const;
  public:
    /*!
      Unusable until Init.
    */
    Gluon_Splitter();

    /*!
      Takes the pair kernel and where partons form, and reads the settings
      and the break-up flavours.
    */
    void Init(const Gluon_Splitting_Function & kernel,
              const Formation_Time & formation);

    /*!
      Split the gluon of the request; false if no trial is accepted, and
      nothing then moved.
    */
    bool operator()(const Split_Request & request,Split_Result & result) const;

    /*!
      The daughters' production points: from the gluon's, at production
      scale virt, with their relative kT^2 and the system's stot.
    */
    void Place(Proto_Particle * qa,Proto_Particle * qb,
               const Proto_Particle * gluon,const double & virt,
               const double & stot) const;
  };
}
#endif
