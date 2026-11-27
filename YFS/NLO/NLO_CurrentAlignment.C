/*
  The Born current's alignment with the beams, for loop providers that need it
  (Virtual_ME2_Base::NeedsCurrentAlignment, e.g. Loop_Generator: ISR).

  If every Born diagram joins the two leptons at one vertex, the amplitude is
  L_mu(p1, p2) J^mu(Q), Q = p1 + p2. In the rest frame of Q the current J is
  spatial (Q.J = 0) and H = J J^* a Hermitian 3x3 matrix h. A Born evaluation
  with probe leptons l1,2 = (M/2, +-|l| d) (Q^2 = M^2, the lepton mass kept) has
  the lepton tensor l1 l2 + l2 l1 - (l1.l2 + m^2) g for a vector coupling, so
    sum_hel |M|^2(d) = c [ (M^2/2) Tr h - 2|l|^2 d.h.d ],
  with an unknown constant c. An axial coupling (Z exchange) changes the
  constant and adds a term odd in d (the V x A part, from Im h), so the probes
  use the even part (S(d) + S(-d))/2, a quadratic form d.Q.d in d.

  A lepton line in the t-channel (neutrino or electron exchange, e.g. W+W-, ZZ)
  breaks the factorisation: the amplitude then depends on the lepton direction
  through propagators, and S(d) is no quadratic form. The first Born points of
  each process test this on directions beyond the ones that fix Q.

  Squared amplitudes only: no spinor phase convention enters.
*/
#include "YFS/NLO/NLO_Base.H"

#include "ATOOLS/Math/MathTools.H"
#include "ATOOLS/Math/Poincare.H"
#include "ATOOLS/Org/Exception.H"
#include "METOOLS/Main/Spin_Structure.H"
#include "PHASIC++/Process/Process_Base.H"

using namespace YFS;
using namespace ATOOLS;

namespace {

  //! Born points per process on which the factorised form is tested
  const long s_factorisation_checks(1000);
  //! largest deviation from the factorised form, relative to Tr Q
  const double s_factorisation_tolerance(1.e-6);

  //! the beam direction n and two directions e1, e2 orthogonal to it
  struct Probe_Frame { Vec3D n, e1, e2; };

  Probe_Frame MakeProbeFrame(const Vec3D &beam)
  {
    Probe_Frame f;
    f.n = beam/beam.Abs();
    const Vec3D t(dabs(f.n[1]) < 0.9 ? Vec3D(1., 0., 0.) : Vec3D(0., 1., 0.));
    const Vec3D c1(cross(f.n, t));
    f.e1 = c1/c1.Abs();
    f.e2 = cross(f.n, f.e1);
    return f;
  }

  /*!
    The probe kinematics: the lepton pair (M/2, +-pl d) in the rest frame of Q,
    boosted back to the frame of the Born point, whose final state q[2..] is
    kept as it is. |M|^2 is Lorentz invariant, and the final state stays the
    one that passed the cuts (a boost to the Q rest frame would move it).
  */
  struct Probe_Kinematics {
    PHASIC::Process_Base *proc;
    Vec4D_Vector q;
    Poincare rest;
    double M, pl;
  };

  //! sum_hel |M|^2 of the Born at the probe leptons along d
  bool ProbeBorn(Probe_Kinematics &k, const Vec3D &d, double &sum)
  {
    Vec4D_Vector &q(k.q);
    q[0] = Vec4D(0.5*k.M, k.pl*d[1], k.pl*d[2], k.pl*d[3]);
    q[1] = Vec4D(0.5*k.M, -k.pl*d[1], -k.pl*d[2], -k.pl*d[3]);
    k.rest.BoostBack(q[0]);
    k.rest.BoostBack(q[1]);
    PHASIC::Process_Base *proc(k.proc);
    std::vector<METOOLS::Spin_Amplitudes> amps;
    double me2(0.);
    if (!proc->BornSpinAmplitudes(q, amps, &me2) || amps.size() != 1) return false;
    const METOOLS::Spin_Amplitudes &sa(amps[0]);
    sum = 0.;
    for (size_t i(0); i < sa.size(); ++i) sum += std::norm(sa[i]);
    return !IsBad(sum);
  }

  //! the part of sum_hel |M|^2 even in the lepton direction, (S(d) + S(-d))/2
  bool EvenProbe(Probe_Kinematics &k, const Vec3D &d, double &even)
  {
    double forward(0.), backward(0.);
    if (!ProbeBorn(k, d, forward) || !ProbeBorn(k, -d, backward)) return false;
    even = 0.5*(forward + backward);
    return even >= 0.;
  }

  /*!
    How far the even probe part is from a quadratic form d.Q.d, relative to
    Tr Q. The diagonal of Q in (n, e1, e2) is given (qdiag); the off-diagonal
    entries follow from the three directions (a + b)/sqrt(2), and the form is
    then tested on (n + e1 + e2)/sqrt(3) and (n - e1 + e2)/sqrt(3).
  */
  bool FactorisationResidual(Probe_Kinematics &k, const Probe_Frame &f,
                             const double qdiag[3], double &residual)
  {
    const Vec3D axis[3] = {f.n, f.e1, f.e2};
    double qoff[3][3] = {{0.}};
    for (int a(0); a < 3; ++a)
      for (int b(a + 1); b < 3; ++b) {
        double s(0.);
        if (!EvenProbe(k, (axis[a] + axis[b])/sqrt(2.), s)) return false;
        qoff[a][b] = qoff[b][a] = s - 0.5*(qdiag[a] + qdiag[b]);
      }
    const double trace(qdiag[0] + qdiag[1] + qdiag[2]);
    const double signs[2][3] = {{1., 1., 1.}, {1., -1., 1.}};
    residual = 0.;
    for (const auto &sg : signs) {
      double predicted(0.);
      for (int a(0); a < 3; ++a)
        for (int b(0); b < 3; ++b)
          predicted += sg[a]*sg[b]*(a == b ? qdiag[a] : qoff[a][b]);
      predicted /= 3.;
      const Vec3D d((sg[0]*axis[0] + sg[1]*axis[1] + sg[2]*axis[2])/sqrt(3.));
      double measured(0.);
      if (!EvenProbe(k, d, measured)) return false;
      residual = Max(residual, dabs(measured - predicted)/trace);
    }
    return true;
  }

}

/*
  x = n.h.n / Tr h in the rest frame of p0 + p1 (n along the l- beam), for the
  Pauli term of the initial-state vertex. With the probe relation above, three
  orthogonal directions (n, e1, e2) give c Tr h = (S_n + S_e1 + S_e2)/(3a - b)
  and c n.h.n = (a c Tr h - S_n)/b; the unknown c cancels.
*/
bool NLO_Base::CurrentAlignment(const Vec4D_Vector &p, double &x)
{
  x = 0.;
  const size_t nb(m_flavs.size());
  if (p_bornproc == nullptr || nb < 3 || p.size() != nb) return false;
  const Vec4D P(p[0] + p[1]);
  const double M2(P.Abs2()), ml(m_flavs[0].Mass()), pl2(0.25*M2 - ml*ml);
  if (!(M2 > 0.) || !(pl2 > 0.)) return false;
  Probe_Kinematics k{p_bornproc, p, Poincare(P), sqrt(M2), sqrt(pl2)};
  Vec4D bm(p[0]);
  k.rest.Boost(bm);
  const Probe_Frame f(MakeProbeFrame(Vec3D(bm)));
  double qdiag[3];
  if (!EvenProbe(k, f.n, qdiag[0]) || !EvenProbe(k, f.e1, qdiag[1]) ||
      !EvenProbe(k, f.e2, qdiag[2])) return false;
  const double trace(qdiag[0] + qdiag[1] + qdiag[2]);
  // a vanishing Born at this point (e.g. a Comix colour configuration with zero
  // amplitude): the virtual V = v B vanishes for any x, and nothing is tested
  if (trace == 0.) return true;
  if (m_alignment_checks[p_bornproc]++ < s_factorisation_checks) {
    double residual(0.);
    if (!FactorisationResidual(k, f, qdiag, residual)) return false;
    if (residual > s_factorisation_tolerance)
      THROW(fatal_error, "The loop provider (Loop_Generator ISR) needs a Born that "
            "factorises into the lepton current times one current of Q = p1 + p2, "
            "but the Born of " + p_bornproc->Name() + " does not (relative deviation "
            + ToString(residual) + " from the factorised form). It has a lepton line "
            "in the t-channel (neutrino or electron exchange, e.g. W+W- or ZZ), where "
            "the initial-state vertex alone is not a gauge-invariant correction. Use "
            "YFS: MODE ISRFSR with a full one-loop provider (Loop_Generator: OpenLoops "
            "or Recola).");
  }
  const double a(0.5*M2), b(2.*pl2);
  const double ctr(trace/(3.*a - b));
  if (!(ctr > 0.)) return false;
  x = Max(0., Min(1., (a*ctr - qdiag[0])/(b*ctr)));
  return !IsBad(x);
}
