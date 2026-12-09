#ifndef METOOLS_Current_Library_VA_N_NPi_H
#define METOOLS_Current_Library_VA_N_NPi_H

#include "METOOLS/HadronCurrents/Current_Base.H"

namespace METOOLS {
  class FF_N_N;
  class FF_N_NPi;
  class FF_N_Nprime;
  class Total_Width_Base;

  class VA_N_NPi : public Current_Base {
  private:
    // one spin-1/2 resonance: NR and CNR vertices (F1', F2', FA', FP'),
    // - lineshapes of the charge states in NR and CNR withvertex cutoff lambda
    // - vsign of the vector FFs allows us to set the sign, where it is not set by theory or experiment (e.g. N(1440) 1/2+).
    struct NStar {
      kf_code kf;
      bool    pos;
      double  mR, gpiNR, lambda, vsign;
      Total_Width_Base *lsNP, *lsCNP;
      FF_N_Nprime      *NP[4], *CNP[4];
    };
    FF_N_N   *p_NP[4], *p_CNP[4], *p_F1V;
    FF_N_NPi *p_gpiNN, *p_FPiPole;
    ATOOLS::Flavour_Vector m_ffflavs;
    kf_code m_boson;
    std::vector<NStar> m_res;
    int     m_pipolearg, m_lstype;
    double  m_mN, m_norm, m_s2, m_gA, m_fpi;
    double  m_mNP, m_mCNP, m_mex2, m_mpole2;
    double  m_cNP, m_cCNP, m_cPF, m_cX, m_cCT;
    bool    m_born, m_onPF, m_wardcheck, m_crossing;

    double CPi(const int Qin,const int Qout) const;
    template <class FF>
    void   MakeVertexFF(FF * ff[4],const int iout,const int iin,
                        const int vff,const int aff,GeneralModel & md,
                        const std::string & suffix="");
    void   SetResonances(const GeneralModel & model,const int QR,const int QRC,
                         GeneralModel & mX);
    void   CheckWard(const ATOOLS::Vec4D & q,const ATOOLS::Vec4C amp[2][2]);
  public:
    VA_N_NPi(const ATOOLS::Flavour_Vector& flavs,
             const std::vector<int>& indices,
             const std::string& name);
    ~VA_N_NPi();
    void CheckTopology() const override;
    void SetModelParameters(struct GeneralModel model) override;
    void Calc(const ATOOLS::Vec4D_Vector& moms, bool anti) override;
  };
}

//////////////////////////////////////////////////////////////////////////
/// Single-pion production off a nucleon, N(p2) + X(q) -> N'(p4) + pi(p5),
///   X = gamma, Z, W+/-

///
///   NP  : ubar4 V_piNN S_N(p2+q) V^mu_XNN u2      (pion after absorption)
///   CNP : ubar4 V^mu_XNN S_N(p4-q) V_piNN u2      (pion before absorption)
///   PF  : ubar4 V_piNN u2 S_pi(p2-p4) V^mu_Xpipi
///   CT  : ubar4 V^mu_XpiNN u2                     (arXiv:2610.40866, (94))
///   NR  : ubar4 V_piNR S_R(p2+q) V^mu_XNR u2      (resonance, s channel)
///   CNR : ubar4 Vbar^mu_XNR S_R(p4-q) V_piNR u2   (resonance, u channel)
///
/// with
///      V_piNN = -c_pi g_piNN/(2m_N) (pslash_Nout - pslash_Nin) g5
///         S_N = i(pslash_N + m_N)/(p_N^2-m_N^2)
///        S_pi = i/(p_pi^2-m_pi^2)
///    V^mu_XNN = i Gamma^mu = i (F1 g^mu + F2/(2m_N) i sigma^{mu nu} q_nu - FA g^mu g5 - FP/(2m_N) q^mu g5)
///                  the VA_N_N vertex, q = p_Nout - p_Nin, Q^2 = -q^2, form factors from FF_N_N:
///                    photon : F_i = F_i^N,                     F_A = F_P = 0
///                    Z      : F_i = T3 F_i^V - 2 s_W^2 F_i^N,  F_A -> T3 F_A
///                    W      : F_i = F_i^V, times V_ud
///                  F^V = F^p - F^n, F_P = 4 m_N^2/(Q^2+m_pi^2) F_A (PCAC).
///                  No Gordon identity (as in VA_N_N): one nucleon is internal, off shell.

/// Spin-1/2 resonances N(1440) 1/2+, N(1535) 1/2- are included (NR, CNR);
/// spin-3/2 (Delta) diagrams are not yet included.
///
/// REDUCTION TO XYZ FUNCTIONS.
///   ubar4 p4slash = m4 ubar4,  p2slash u2 = m2 u2,
///   i sigma^{mu nu} q_nu = q^mu - g^mu qslash = -q^mu + qslash g^mu,
///   p5slash g^mu p5slash = 2 p5^mu p5slash - m_pi^2 g^mu,
///   q = p4 + p5 - p2 (exact for m_p != m_n)

///   Defn: chi = {1, g5} for vector/axial,
///   Y : ubar4 chi u2           X : ubar4 p5slash chi u2
///   L : ubar4 g^mu chi u2      W : ubar4 g^mu p5slash chi u2
///   Y, X, L, W = chi 1;  Y5, X5, L5, W5 = chi g5
///   J^mu = m_norm (J_NP + J_CNP + J_PF + J_CT + sum_R (J_NR + J_CNR)), per (h0,h1)
///   in Calc: Y  = F.Y(0,h0,1,h1,1.,1.),     Y5 = F.Y(0,h0,1,h1,1.,-1.)
///            X  = F.X(0,h0,p5,1,h1,1.,1.),  X5 = F.X(0,h0,p5,1,h1,1.,-1.)
///            L  = F.L(0,h0,1,h1,1.,1.),     L5 = F.L(0,h0,1,h1,1.,-1.)
///            W  = F.W(0,h0,p5,1,h1,1.,1.),  W5 = F.W(0,h0,p5,1,h1,1.,-1.)
///            amp[h0][h1] = m_norm*J
///
/// THE BORN CURRENTS ((-1) i i = +1 from the three Feynman rules of each:
/// V_piNN carries no i, implementation_res.tex App. A; the CT vertex likewise).
///
///  NP : N(p2) + X -> N(p) -> N(p4) + pi(p5),  p = p4+p5, intermediate mass m
///    J_NP = G D ubar4 (-p5slash) g5 (pslash + m) Gamma^mu u2
///         = G D ubar4 g5 (A + B p5slash) Gamma^mu u2
///    A = p^2 - m4^2,  B = m4 + m,  D = 1/(p^2 - m^2),  G = c_pi g_piNN(-m_pi^2)/(2m_N)
///    term by term, with P(y,l,w) = + 2B p5^mu *y -A *l  - B *w
///      F1 g^mu               ->  F1 P(Y5,L5,W5)
///      -FA g^mu g5           -> -FA P(Y,L,W)
///      -FP/(2m_N) q^mu g5    -> -FP/(2m_N) (A Y - B X) q^mu
///      F2/(2m_N) (q^mu - g^mu qslash), with qslash u2 = (p4slash + p5slash - m2) u2
///                            ->  F2/(2m_N) [ (A Y5 - B X5) q^mu + m2 P(Y5,L5,W5)
///                                  - A (2 p4^mu Y5 - m4 L5)
///                                  - B (-2 p4^mu X5 + 2 p4.p5 L5 - m4 (2 p5^mu Y5 - W5))
///                                  - (A W5 - 2B p5^mu X5 + B m_pi^2 L5) ]
///    full current:
///      J_NP = G D [ F1 P(Y5,L5,W5) - FA P(Y,L,W) + F2/(2m_N) [F2 bracket]
///                   - FP/(2m_N) (A Y - B X) q^mu ]
///    in Calc, one Pole per NP-type diagram (d.B = B, d.GD = G*D, d.F1 ... d.FP = F1 ... FP,
///    d.den = 2m_N, m_mNP = m, d.tr = false): (d.den since we use same loops to calculate N*)
///      P   = -A*l + (2.*B*y)*p5 - B*w
///      sig = (A*Y5-B*X5)*q + m2*P(Y5,L5,W5)
///            - ( A*((2.*Y5)*p4-m4*L5) + B*((-2.*X5)*p4+2.*p4p5*L5-m4*((2.*Y5)*p5-W5)) )
///            - ( A*W5-(2.*B*X5)*p5+B*mpi2*L5 )
///      J  += d.GD*( F1*T(P(Y5,L5,W5)) - FA*P(Y,L,W) + (F2/den)*sig - (FP/den*(A*Y-B*X))*q )
///
///  CNP : N(p2) -> N(p') + pi(p5), N(p') + X -> N(p4),  p' = p2-p5, intermediate mass m'
///    J_CNP = G D' ubar4 Gamma^mu (p'slash + m') (-p5slash) g5 u2
///          = G D' ubar4 Gamma^mu (A' + B' p5slash) g5 u2
///    A' = p'^2 - m2^2,  B' = -(m' + m2),  D' = 1/(p'^2 - m'^2)
///    term by term, with P'(l,w) = A' *l + B' *w:
///      F1' g^mu              ->  F1' P'(L5,W5)
///      -FA' g^mu g5          -> -FA' P'(L,-W)
///      -FP'/(2m_N) q^mu g5   -> -FP'/(2m_N) (A' Y - B' X) q^mu
///      F2'/(2m_N) (-q^mu + qslash g^mu),
///                            ->  F2'/(2m_N) [ -(A' Y5 + B' X5) q^mu + m4 P'(L5,W5)
///                                   + A' (2 p5^mu Y5 - W5) + B' (2 p5^mu X5 - m_pi^2 L5)
///                                   - A' (2 p2^mu Y5 + m2 L5)
///                                   - B' (2 p2^mu X5 - 2 p2.p5 L5 - m2 W5) ]
///    full current:
///      J_CNP = G D' [ F1' P'(L5,W5) - FA' P'(L,-W) + F2'/(2m_N) [F2' bracket]
///                     - FP'/(2m_N) (A' Y - B' X) q^mu ]
///    in Calc, one Pole per CNP-type diagram (Ac = A', d.B = B', d.GD = G D',
///    m_mCNP = m', d.F1..d.FP = F1'..FP', d.den = 2m_N, d.tr = false):
///      sig = (-(Ac*Y5+Bc*X5))*q + m4*(Ac*L5+Bc*W5)
///            + Ac*((2.*Y5)*p5-W5) + Bc*((2.*X5)*p5-mpi2*L5)
///            - ( Ac*((2.*Y5)*p2+m2*L5) + Bc*((2.*X5)*p2-2.*p2p5*L5-m2*W5) )
///      J  += d.GD*( F1c*T(Ac*L5+Bc*W5) - FAc*(Ac*L-Bc*W) + (F2c/den)*sig
///                   - (FPc/den*(Ac*Y-Bc*X))*q )
///
///  PF : X hits the exchanged pion,  t = (p2-p4)^2
///    J_PF = G_PF Y5 (p2 - p4 + p5)^mu,      [ubar4 (p4slash - p2slash) g5 u2 = (m4+m2) Y5]
///    G_PF = c_pi g_piNN(-t)/(2m_N) (m4+m2) c_X F1V / (t - m_pi,ex^2)
///    full current:
///      J_PF = c_pi g_piNN(-t)/(2m_N) (m4+m2) c_X F1V / (t - m_pi,ex^2) Y5 (p2 - p4 + p5)^mu
///    in Calc (m_cPF = c_pi, m_cX = c_X, m_mex2 = m_pi,ex^2, K = p2-p4+p5):
///      GPF = m_cPF*p_gpiNN->FF_Assigner(-t)/m2N*(m4+m2)/(t-m_mex2)*m_cX*F1V
///      J  += (GPF*Y5)*K
///
///  CT : contact (Kroll-Ruderman), arXiv:2610.40866 Eq. (94), k_pi = +p5
///    J_CT = K_R L5 - F_R [ L + ((m4-m2) Y + 2 X) q^mu / (2(Q^2 + m_pole^2)) ]
///                                [ubar4 (qslash + p5slash) u2 = (m4-m2) Y + 2 X]
///    K_R = c_hat g_A F1V / f_pi   (x (1 - 2 s_W^2) for Z)
///    F_R = c_hat F_PiPole / f_pi     (Z, W only; F_PiPole at Q^2, or -t for PIPOLE_FF_ARG 1)
///    full current:
///      J_CT = c_hat/f_pi [ g_A F1V L5 - F_PiPole ( L + ((m4-m2) Y + 2 X) q^mu / (2(Q^2 + m_pole^2)) ) ]
///      (g_A term x (1 - 2 s_W^2) for Z; F_PiPole term for Z, W only)
///    in Calc (m_cCT = c_hat, m_mpole2 = m_pole^2, m_s2 = s_W^2, p_FPiPole = F_PiPole):
///      KR  = m_cCT*m_gA/m_fpi*F1V*(m_boson==kf_Z ? 1.-2.*m_s2 : 1.)
///      FR  = m_cCT/m_fpi*p_FPiPole->FF_Assigner(m_pipolearg ? -t : Q2)
///      J  += KR*L5
///      J  -= FR*( L+(((m4-m2)*Y+2.*X)/(2.*(Q2+m_mpole2)))*q )   (not photon)
///
/// THE SPIN-1/2 RESONANCE CURRENTS (implementation_res.tex, Spin-1/2 resonances).
/// The 1/2- field is gamma5-rotated, psi' = g5 psi, so its propagator is
/// i(pslash - m_R)/(...) and every vertex keeps the 1/2+ form. NR and CNR are
/// then NP and CNP with
///    m -> +-m_R:   B = m4 +- m_R (NR),  B' = -(m2 +- m_R) (CNR),  +- = parity;
///                  A, A' do not depend on the intermediate mass,
///                  ubar4 g5 p5slash (p4slash + p5slash + m) = ubar4 g5 [(p^2-m4^2) + (m4+m) p5slash]
///    G D -> c_pi F_piNR f/(m_N+m_R) / (x - m_R^2 + i m_R Gamma_R(x)),  x = s (NR), u (CNR)
///                  c_pi as for the nucleon (I = 1/2), Gamma_R(x) from Line_Shapes
///                  (NStar_Lineshape; zero below the N pi threshold, so CNR is real;
///                  phenomenological, no f^2 on it)
///                  f = f_R(s) (NR), f_R(u) (CNR), or fhat = f_R(s)+f_R(u)-f_R(s)f_R(u)
///                  on both (RESONANCE_CROSSING); f_R, fhat in Line_Shapes.H
///    2m_N -> m_N + m_R in the F2' and FP' terms (d.den)
///    F1' -> F1' (g^mu - q^mu qslash/q^2), T(v) = v - (q.v/q^2) q in Calc (d.tr = true):
///                  each resonance diagram is then transverse on its own
///    F1'..FP' from FF_N_Nprime (photon, Z, W, as FF_N_N), all in the rotated
///                  basis (the MAID 1/2- F2' -> -F2' is done there), F1', F2' x vsign
///    CNR uses the reversed vertex Vbar; F1', F2', FA', FP' are unchanged by it
///    (only the second-class F_S, F_T flip, and both vanish).
///  g_piNR (= F_piNR = F' with M = m_R + m_N), from
///    Gamma_R BR(N pi) = 3 g_eff^2 k (E_N -+ m_N)/(4 pi m_R),
///    g_eff = F_piNR (m_R +- m_N)/(m_R + m_N)  (on shell, pslash u_R = +-m_R u_R),
///    the same |M|^2 as the N pi width in NStar_Lineshape.
///    A literature coupling g (vertex g/(m_R +- m_N)) converts as
///    F' = g (m_R + m_N)/(m_R +- m_N); Lalakulich's g is first divided by sqrt(3):
///    g = 6.29 (N(1440)), 0.647 (N(1535))  ->  F' = 6.29, 2.68.
///  in Calc:
///      NR  : d.B  = m4 + sg*mR
///            d.GD = m_cNP *gpiNR*f/den/Complex(s-mR^2, mR*Gamma(s))
///      CNR : d.B  = -(m2 + sg*mR)
///            d.GD = m_cCNP*gpiNR*f/den/Complex(u-mR^2, mR*Gamma(u))
///      both: d.F1 = vsign*F1', d.F2 = vsign*F2', d.FA = FA', d.FP = FP',
///            d.den = den, d.tr = true
///      sg = +-1 = parity, den = m_N + m_R, f as above

// // SPIN 3/2 currents
// // TODO: add spin-3/2 s- and u-channel J^mu pieces here (using Y, Y5, X, X5, L, L5, W, W5)
// // written separatly as s-channel (CN) and u-channel (CNP)
// // The current is broken down into 7 parts for both
// // (Vector terms) 1. G1 g_muv    2. G1 gamma_mu gamma_v    3. G2 q.pr (g_muv G1 part 1)  4. G2 pr^mu (g_muv G1 part 2)   5. G2 gamma_mu gamma_v
// // (Axial terms)  6. F_A g_muv    7. F_A gamma_mu gamma_v
// // The currents are written out without form factors or specific constants (e.g. h_D, F_pi, I_CG, f_pi, m_delta...)
// // or the constants required for the different W and Z interctions (cos(theta_W), sin^2(theta_W)...)

// // CN (s-channel) N(p2) + X(q) -> N*(p) -> N(p4) + pi(p5)
// mR = mass of resonance (aquire from p_masses[?])
// // q, p, pc, p4, p2, p5, m2, m4, m5^2 defined as above

// const double p2p4 = p2 * p4;
// const double p2p5 = p2 * p5;
// const double p4p5 = p4 * p5;
// const double p5q  = p5 * q;
// const double pq   = p * q;
// const double pp   = p * p;
// const double p4q  = p4 * q;
// const double p4pc = p4 * pc;
// const double p5pc = p5 * pc;
// const double pcq  = pc * q;
// const double pcpc = pc * pc;
// const double qpc  = q * pc;
// const double qq   = q * q;

// const Vec4C p4C(p4);
// const Vec4C p2C(p2);
// const Vec4C p5C(p5);
// const Vec4C pC(p);
// const Vec4C pcC(pc);
// const Complex im(0., 1.);

// // Vector terms
// // 1. G1 g_muv
// const Vec4C  As = Vec4C(pq * p5 - (p5q) * p);
// const Vec4C  Bs = Vec4C((p5 * p) * p - pp * p5);
// const double Cs = p5q*pp - (p5 * p)*pq;
// Vec4C J1s =
//     mR * (As*(m4*Y5 + X5) + Bs*((m4+m2)*Y5 + X5) + Cs*L5)
//     - As*(m4*X5 + mpi2*Y5)
//     - Bs*(m4*X5 + mpi2*Y5)
//     + Bs*(2.*p2p5*Y5 + m2*X5)
//     - Cs*W5
//     + As*((-sqr(m4) - 2.*p4p5)*Y5 + m4*X5)
//     + Bs*(((m4*m2) - sqr(m4) + 2.*p2p4 - 2.*p4p5)*Y5 + m4*X5)
//     + Cs*(-2.*Y5*p4C + m4*L5);

// // 2. G1 gamma_mu gamma_v
// const Complex Ds = 2.*im*(m4*(mpi2 + p4p5) + mR*p4p5);
// const Complex Es = -2.*im*(sqr(m4) + p4p5 + m4*mR);
// Vec4C J2s =
//     Ds * ((-p2C*m4 + m2*(p4C - p5C))*Y5 + m2*W5 - p2C*X5 + (p2*(p4+p5) - m2*m4)*L5)
//   + Es * (-p2C*(2.*p4p5 + mpi2)*Y5 + 2.*p5C*(p2*(p4+p5) + m2*m4)*Y5
//           + m4*p2C*X5 + m2*(p4C + p5C)*X5 - (p2*(p4+p5) + m2*m4)*W5 - m2*(2.*p4p5 + mpi2)*L5);

// // 3. G2 q.pr (g_muv G1 part 1)
// Vec4C J3s = pq*(mR*(p4p5*L5 - p4C*X5 + m4*W5 - m4*p5C*Y5)
//                   + (p4p5 + sqr(m4))*W5 - (mpi2*p4C + sqr(m4)*p5C)*Y5
//                   + m4*(p4p5 + mpi2)*L5 - m4*(p4C + p5C)*X5);

// // 4. G2 pr^mu (g_muv G1 part 2)
// Vec4C J4s = pC* (mR*((m4*p2p5-m2*p4p5)*Y5 + (m2*m4 - p2p4)*X5)
//             -(p2p4*mpi2 - 2.*p4p5*p2p5 - p2p5*sqr(m4) + p4p5*m4*m2 + m2*m4*mpi2)*Y5
//             - (m4*p2p4 + m4*p2p5 - m2*p4p5 - m2*sqr(m4))*X5);

// // 5. G2 gamma_mu gamma_v
// Vec4C J5s = Ds*(pq*L5 - pC*((m4+m2)*Y5 + X5))
//           + Es*(2.*pq*p5C*Y5 - pq*W5 - pC*((2.*p4p5+mpi2)*Y5 + (m2-m4)*X5));

// // Total Vector current
// Vec4C JVs = im*G1*J1s - (1./3.)*G1*J2s + im*G2*J3s + im*G2*J4s - G2*(1./3.)*J5s;

// // Axial terms
// // 6. F_A g_muv
// Vec4C J6s = (2.*(sqr(m4) + p4p5) + m4*mR)*p5C*X
//       + (3.*m4*sqr(m4) + 4.*m4*p4p5 + m4*mpi2 + 3.*mR*sqr(m4) + 2.*mR*p4p5)*p5C*Y
//       + (sqr(m4) + m4*mR - mpi2)*p4C*X
//       - (2.*m4*(mpi2+p4p5) + mR*mpi2 + 2.*mR*p4p5)*p4C*Y
//       - ((m4+mR)*(sqr(m4) + p4p5) + m4*(p4p5 + mpi2))*W
//       + (mpi2*(sqr(m4)+p4p5) - (p4p5 + mpi2)*(2.*p4p5 + sqr(m4) + m4*mR))*L;

// // 7. F_A gamma_mu gamma_v
// const double S = -2.*(p4p5*(m4+mR) + m4*mpi2);
// const double T = 2.*(p4p5 + sqr(m4) + m4*mR);
// Vec4C J7s = 2.*S*(W + (p4C - p5C)*Y - m4*L)
//       + T*(2.*(p5C + p4C)*X - 2.*(mpi2 + 2.*p4p5)*L + 4.*m4*p5C*Y - 2.*m4*W);

// // Total Axial current
// Vec4C JAs = J6s - (1./3.)*J7s;

// // Total NC current
// // likely have an if photon, Z or W and form factors
// Vec4C Js = $consts$ * JVs - im*  $consts$ * JAs;

// // NPC (u-channel) N(p2) -> N*(pc) + pi(p5), then N*(pc) + X(q) -> N(p4)
// // mR = mass of resonance (aquire from p_masses[?])
// // q, p, pc, p4, p2, p5, m2, m4, m5^2 defined as above

// // Vector terms
// // 1. G1 g_muv
// const Vec4C  Au = Vec4C(pcq * p5 - (p5q) * pc);
// const Vec4C  Bu = Vec4C(p5pc * pc - pcpc * p5);
// const double Cu = p5q*pcpc - p5pc*pcq;
// Vec4C J1u =
//     mR * (Au*(-m2*Y5 - X5) + Bu*((m4+m2)*Y5 + X5) + Cu*L5)
//   + Au*pcpc*Y5
//   + Bu*((m4*(m4+m2) - qq)*Y5 + m4*X5)
//   + Cu*(m2*L5 + 2.*pcC*Y5 + W5);

// // 2. G1 gamma_mu gamma_v
// const Complex Du = -2.*im*(m2*mpi2 -(m2+mR)*p2p5);
// const Complex Eu = -2.*im*(sqr(m2) - p2p5 + m2*mR);
// Vec4C J2u =
//     Du * ((p4*(p2-p5) - m2*m4)*L5 + (p4C*m2 + m4*(p5C - p2C))*Y5 - m4*W5 + p4C*X5)
//   + Eu * (p4C*(2.*p2p5 - mpi2)*Y5 + (m2*p4C + m4*(pcC))*X5
//            + (-p4pc - m2*m4)*W5 + m4*(-2.*p2p5 + mpi2)*L5);

// // 3. G2 q.pr (g_muv G1 part 1)
// Vec4C J3u = qpc*((m2*(m2 + mR) - p2p5)*W5 + ((m2+mR)*p2p5 - m2*mpi2)*L5
//             -((m2+mR)*X5 + mpi2*Y5)*p2C + ((2.*p2p5 - m2*(m2+mR))*Y5 +m2*X5)*p5C);

// // 4. G2 pr^mu (g_muv G1 part 2)
// Vec4C J4u = pcC* (((m2 + mR)*p2p4 - m2*p4p5 + m4*p2p5 - m4*m2*(m2+mR))*X5
//                   +(p2p4*mpi2 +m2*(mR + m2)*p4p5 - (2.*p4p5 +m4*(m2+mR))*p2p5 + m4*m2*mpi2)*Y5);

// // 5. G2 gamma_mu gamma_v
// Vec4C J5u = Du*((m4+m2)*pcC*Y5 - qpc*L5 + pcC*X5)
//           + Eu*((2.*p2p5 -mpi2)*pcC*Y5 + qpc*W5 + pcC*(m2-m4)*X5);

// // Total Vector current
// Vec4C JVu = im*G1*J1u - (1./3.)*G1*J2u + im*G2*J3u + im*G2*J4u - G2*(1./3.)*J5u;

// // Axial terms
// // 6. F_A g_muv
// Vec4C J6u = mR * ((p2C*(mpi2 - 2.*p2p5) + p5C*sqr(m2))*Y + m2*pcC*X
//               +(sqr(m2) - p2p5)*W + m2*(mpi2 - p2p5)*L)
//               +(p2C*(2.*m2*mpi2 - 2.*m2*p2p5) + p5C*m2*(sqr(m2) - mpi2))*Y
//               +(p2C*(sqr(m2) - mpi2) - p5C*(2.*sqr(m2) - 2.*p2p5))*X
//               +m2*(sqr(m2) + mpi2 -2.*p2p5)*W + p2p5*(2.*p2p5 -sqr(m2) - mpi2)*L;

// // 7. F_A gamma_mu gamma_v
// const double F = -2.*(m2*mpi2 - p2p5*(m2+mR));
// const double G = -2.*(-p2p5 + sqr(m2) + m2*mR);
// Vec4C J7u = 2.*F*(-W -pcC*Y + m2*L)
//       + G*(2.*pcC*X + 2.*(mpi2 - 2.*p2p5)*L + 2.*m2*W);

// // Total Axial current
// Vec4C JAu = J6u - (1./3.)*J7u;

// // Total NPC current
// // likely have an if photon, Z or W
// Vec4C Ju = $consts$ * JVu - im*  $consts$ * JAu;

///
/// ISOSPIN AND CHARGE (algorithmic, from Flavour::Charge()):
///   Q_X = Q4 + Q_pi - Q2; a diagram is kept only if every vertex is
///   charge allowed: NP needs Q2+Q_X in {0,1}, CNP needs Q2-Q_pi in {0,1}.
///   c_pi  = +1 (p, pi0), -1 (n, pi0), sqrt2 (charged pion)
///   c_X   (PF) : photon Q_pi, Z Q_pi (1-2 s_W^2),
///                W sqrt2 c_W, c_W = +1 (W pi^-+ -> pi0), -1 (W pi0 -> pi^+-)
///   c_hat (CT) : photon, Z Q_pi/sqrt2; W 1 for a pi0, else
///                +-1/sqrt2 (W+: n -> n pi+ +, p -> p pi+ -; W- by p<->n).
/// The couplings e, g/(2c_W), g/(2sqrt2) are on the Exchange_ME line;
/// the W carries |V_ud| = |CKM_0_0| here, as in VA_N_N.
///
/// Resonances are summed over iteratively, with NR and CNR diagrams for each
/// resonance (m_res); a diagram exists when the Born NP / CNP one does (I = 1/2).
///
/// Index order: 0 = outgoing nucleon, 1 = incoming nucleon, 2 = pion.
/// Parameters:
///   BOSON       22, 23, 24 (default 24 if the charges need a W, else 22)
///   RESONANCE   required, no default; a scalar or a list of
///                 Born       the Born diagrams NP, CNP, PF, CT
///                 Inclusive  Born + every implemented resonance
///                 kf codes   202112/202212 N(1440) 1/2+, 102112/102212 N(1535) 1/2-
///               e.g. RESONANCE: [Born, 202212]. Without Born only NR, CNR are kept.
///   RESONANCE_VECTOR_FF_<kf>  FF_N_Nprime vector model: 10 MAID (default), 11 LPP for
///                      N(1440); 20 MAID (default), 21 LPP for N(1535)
///   RESONANCE_AXIAL_FF FF_N_Nprime axial model, Z and W: 30 PCAC (default),
///                      31 LPP F_A(0)
///   MA_R               their axial mass (1.05 GeV)
///   gpiNR_<kf>         override of g_piNR = F' (M = m_R + m_N; default from the
///                      width and BR(N pi)), <kf> the neutral code
///   RESONANCE_LINESHAPE   vertex f_R: 0 none (default), 1 dipole, 2 Gaussian,
///                         3 Gaussian x dipole
///   RESONANCE_CROSSING    1: fhat on NR and CNR (default), 0: f_R(s), f_R(u)
///   RESONANCE_LAMBDA_<kf> cutoff of f_R (1.2 GeV, spin 1/2; arXiv:1612.05511)
///   RESONANCE_VSIGN_<kf>  sign of F1', F2' relative to the pion coupling,
///                         +1 (default) or -1
///   VECTOR_FF, AXIAL_FF   as for VA_N_N (FF_N_N models)
///   PION_NN_FF  FF_N_NPi FpiNN model (default 1, Goldberger-Treiman)
///   gpiNN       g_piNN(0), normalises every PION_NN_FF model (default GT,
///               gA m_N/fpi); g_piNR per N* is gpiNR_<kf> above
///   PIPOLE_FF      FF_N_NPi FPiPole model: 0, 1, 11 rho dominance (default), 12 F1V
///   PIPOLE_FF_ARG  0: x = Q^2 (default), 1: x = -t (HNV)
///   gA (Tools::gA), fpi (Tools::fpi, f_pi+ convention; f_pi = fpi/sqrt(2) internally)
///
/// m_wardcheck: if true, the first photon event checks q.J = 0 and
/// prints |q.J|/(|q||J|). Exact for m_p = m_n; with Sherpa's masses the
/// charged channels carry O((m_n-m_p)/m_N) differences.
//////////////////////////////////////////////////////////////////////////

#endif
