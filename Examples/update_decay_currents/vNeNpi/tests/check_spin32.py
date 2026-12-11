#!/usr/bin/env python3
"""
Brute-force Dirac-algebra check of the spin-3/2 currents in
METOOLS/HadronCurrents/VA_N_NPi.C (ND, s channel, and CND, u channel).

Run:  python3 check_spin32.py        (numpy only)

1. XYLW reduction. The C++ parts J1..J7 (transcribed below, line by line, from
   VA_N_NPi.C::Calc) are compared with the explicit 4x4 chains
     ND : ubar4 E^a(p5,p) g5 (pslash + m) P_ab Gamma^{b mu}(p,q) u2,   p  = p4+p5
     CND: ubar4 Gamma^{a mu}(pc,q) (pcslash + m) P_ab E^b(p5,pc) g5 u2, pc = p2-p5
   E^a(k,p) = eps^{a rho sigma delta} k_rho g_sigma p_delta,  eps^{0123} = +1,
   P_ab = g_ab - g_a g_b/3, and, without C_V, C_A,
     Gamma_V^{b mu} = i G1 eps^{k b l mu} p_k q_l + G2 (g^{b mu} q.p - q^b p^mu) g5
     Gamma_A^{b mu} = eps^{l mu r b} p_r g_l g5.
   In the code (VA_N_NPi.H doc block) these chains are
     G1:  i J1 (g_ab part),  -J2/3 (g_a g_b/3 part)
     G2:  i (J3 + J4),       -J5/3
     FA:  J6,                -J7/3
   so every ratio  code / chain  printed below must be 1, for m = +m_R (3/2+)
   and m = -m_R (3/2- in the rotated basis), on random off-shell kinematics.
   ubar4 and u2 are arbitrary solutions of the Dirac equation, so the check
   does not depend on spinor phases or normalisations.

2. 3/2- basis (information). Compares the code with m = -m_R against the chain
   with gamma5 moved to the boson side, ubar4 E (pslash + m_R) P Gamma g5 u2.
   Dirac algebra predicts -1 for the vector and +1 for the axial part: the
   relative V/A sign of a 3/2- state depends on the basis, so C5A(0) for
   N(1520) must be taken in the basis of the code (see the final message).

3. Helicity amplitudes. gamma N -> R at rest with explicit Rarita-Schwinger
   spinors; compares A1/2/A3/2 with the relations in FF_N_Delta::PDG_1520:
     3/2+:  A3/2 = K (-G1 + xi G2),  A1/2 = K (-G1 - xi G2)/sqrt3
     3/2-:  A3/2 = K ( G2 - xi G1),  A1/2 = K ( G2 + xi G1)/sqrt3
   and prints E2/M1 of the Delta for the main.tex couplings (G2 -> -G2, eta).

4. Numbers to compare with the Sherpa tracking output: Gamma(Delta -> N pi)
   from h_D, C5A(0) = sqrt(2/3) h_D, G1, G2 of N(1520) from the PDG 2024 A's.
"""
import itertools
import numpy as np

rng = np.random.default_rng(12345)

# ---------------------------------------------------------------- Dirac algebra
g = np.diag([1., -1., -1., -1.])
I2, Z2 = np.eye(2), np.zeros((2, 2))
pauli = [np.array([[0, 1], [1, 0]], complex),
         np.array([[0, -1j], [1j, 0]], complex),
         np.array([[1, 0], [0, -1]], complex)]
gam = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + \
      [np.block([[Z2, s], [-s, Z2]]) for s in pauli]      # Dirac representation
gl = [g[m, m]*gam[m] for m in range(4)]                     # lower index
g5 = 1j*gam[0] @ gam[1] @ gam[2] @ gam[3]
one = np.eye(4, dtype=complex)

eps = np.zeros((4, 4, 4, 4))                                # eps^{0123} = +1
for perm in itertools.permutations(range(4)):
    sgn = 1
    for i in range(4):
        for j in range(i+1, 4):
            if perm[i] > perm[j]:
                sgn = -sgn
    eps[perm] = sgn
EPS_IDX = [idx for idx in itertools.product(range(4), repeat=4) if eps[idx] != 0]


def low(v):
    return g @ v


def dot(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3]


def sl(p):
    return sum(gl[m]*p[m] for m in range(4))


def onshell(m, scale=0.5):
    k = rng.normal(0., scale, 3)
    return np.array([np.sqrt(m*m + k @ k), *k])


def E_vec(k, p):
    """E^a = eps^{a r s d} k_r g_s p_d (upper a)."""
    kl, pl = low(k), low(p)
    E = [np.zeros((4, 4), complex) for _ in range(4)]
    for a, r, s, d in EPS_IDX:
        E[a] = E[a] + eps[a, r, s, d]*kl[r]*pl[d]*gl[s]
    return E


def vertices(p, q):
    """Gamma^{b mu} pieces (upper b, mu) as 4x4 matrices: G1, G2 part 3, G2 part 4, FA."""
    pl, ql = low(p), low(q)
    V1 = [[np.zeros((4, 4), complex) for _ in range(4)] for _ in range(4)]
    VA = [[np.zeros((4, 4), complex) for _ in range(4)] for _ in range(4)]
    for k, b, l, mu in EPS_IDX:
        V1[b][mu] = V1[b][mu] + 1j*eps[k, b, l, mu]*pl[k]*ql[l]*one
    for l, mu, r, b in EPS_IDX:
        VA[b][mu] = VA[b][mu] + eps[l, mu, r, b]*pl[r]*(gl[l] @ g5)
    V3 = [[g[b, mu]*dot(q, p)*g5 for mu in range(4)] for b in range(4)]
    V4 = [[-q[b]*p[mu]*g5 for mu in range(4)] for b in range(4)]
    return V1, V3, V4, VA


def proj(part):
    """P_ab (lower a, b): 'g' = g_ab, 'gg' = -g_a g_b/3."""
    if part == 'g':
        return lambda a, b: g[a, b]*one
    return lambda a, b: -(gl[a] @ gl[b])/3.


def chain_s(ub, u, p, m, E, V, part, right=None):
    P, num = proj(part), sl(p) + m*one
    R = one if right is None else right
    out = np.zeros(4, complex)
    for mu in range(4):
        out[mu] = sum(ub @ E[a] @ g5 @ num @ P(a, b) @ V[b][mu] @ R @ u
                      for a in range(4) for b in range(4))
    return out


def chain_s_alt(ub, u, p, m, E, V, part):
    """3/2- with g5 on the boson side: ubar E (pslash + m) P Gamma g5 u."""
    P, num = proj(part), sl(p) + m*one
    out = np.zeros(4, complex)
    for mu in range(4):
        out[mu] = sum(ub @ E[a] @ num @ P(a, b) @ V[b][mu] @ g5 @ u
                      for a in range(4) for b in range(4))
    return out


def chain_u(ub, u, pc, m, E, V, part):
    P, num = proj(part), sl(pc) + m*one
    out = np.zeros(4, complex)
    for mu in range(4):
        out[mu] = sum(ub @ V[a][mu] @ num @ P(a, b) @ E[b] @ g5 @ u
                      for a in range(4) for b in range(4))
    return out


def addv(*vs):
    return sum(vs[1:], vs[0])


# ------------------------------------------------- C++ code, VA_N_NPi.C::Calc
def code_s(m4, m2, mpi2, mR, p2, p4, p5, q, Y, Y5, X, X5, L, L5, W, W5):
    sqr = lambda x: x*x
    im = 1j
    p = p4 + p5
    p2p4, p4p5, p2p5 = dot(p2, p4), dot(p4, p5), dot(p2, p5)
    p5q, pq, pp = dot(p5, q), dot(p, q), dot(p, p)
    p4C, p2C, p5C, pC = p4, p2, p5, p
    As = pq*p5 - p5q*p
    Bs = dot(p5, p)*p - pp*p5
    Cs = p5q*pp - dot(p5, p)*pq
    J1s = (mR * (As*(m4*Y5 + X5) + Bs*((m4+m2)*Y5 + X5) + Cs*L5)
           - As*(m4*X5 + mpi2*Y5)
           - Bs*(m4*X5 + mpi2*Y5)
           + Bs*(2.*p2p5*Y5 + m2*X5)
           - Cs*W5
           + As*((-sqr(m4) - 2.*p4p5)*Y5 + m4*X5)
           + Bs*(((m4*m2) - sqr(m4) + 2.*p2p4 - 2.*p4p5)*Y5 + m4*X5)
           + Cs*(-2.*Y5*p4C + m4*L5))
    Ds = 2.*im*(m4*(mpi2 + p4p5) + mR*p4p5)
    Es = -2.*im*(sqr(m4) + p4p5 + m4*mR)
    p2p45 = dot(p2, p4 + p5)
    J2s = (Ds * ((-p2C*m4 + m2*(p4C - p5C))*Y5 + m2*W5 - p2C*X5 + (p2p45 - m2*m4)*L5)
           + Es * (-p2C*(2.*p4p5 + mpi2)*Y5 + 2.*p5C*(p2p45 + m2*m4)*Y5
                   + m4*p2C*X5 + m2*(p4C + p5C)*X5 - (p2p45 + m2*m4)*W5
                   - m2*(2.*p4p5 + mpi2)*L5))
    J3s = pq*(mR*(p4p5*L5 - p4C*X5 + m4*W5 - m4*p5C*Y5)
              + (p4p5 + sqr(m4))*W5 - (mpi2*p4C + sqr(m4)*p5C)*Y5
              + m4*(p4p5 + mpi2)*L5 - m4*(p4C + p5C)*X5)
    J4s = pC*(mR*((m4*p2p5 - m2*p4p5)*Y5 + (m2*m4 - p2p4)*X5)
              - (p2p4*mpi2 - 2.*p4p5*p2p5 - p2p5*sqr(m4) + p4p5*m4*m2 + m2*m4*mpi2)*Y5
              - (m4*p2p4 + m4*p2p5 - m2*p4p5 - m2*sqr(m4))*X5)
    J5s = (Ds*(pq*L5 - pC*((m4+m2)*Y5 + X5))
           + Es*(2.*pq*p5C*Y5 - pq*W5 - pC*((2.*p4p5 + mpi2)*Y5 + (m2 - m4)*X5)))
    J6s = ((2.*(sqr(m4) + p4p5) + m4*mR)*p5C*X
           + (3.*m4*sqr(m4) + 4.*m4*p4p5 + m4*mpi2 + 3.*mR*sqr(m4) + 2.*mR*p4p5)*p5C*Y
           + (sqr(m4) + m4*mR - mpi2)*p4C*X
           - (2.*m4*(mpi2 + p4p5) + mR*mpi2 + 2.*mR*p4p5)*p4C*Y
           - ((m4 + mR)*(sqr(m4) + p4p5) + m4*(p4p5 + mpi2))*W
           + (mpi2*(sqr(m4) + p4p5) - (p4p5 + mpi2)*(2.*p4p5 + sqr(m4) + m4*mR))*L)
    S7s = -2.*(p4p5*(m4 + mR) + m4*mpi2)
    T7s = 2.*(p4p5 + sqr(m4) + m4*mR)
    J7s = (2.*S7s*(W + (p4C - p5C)*Y - m4*L)
           + T7s*(2.*(p5C + p4C)*X - 2.*(mpi2 + 2.*p4p5)*L + 4.*m4*p5C*Y - 2.*m4*W))
    return dict(J1=J1s, J2=J2s, J3=J3s, J4=J4s, J5=J5s, J6=J6s, J7=J7s)


def code_u(m4, m2, mpi2, mR, p2, p4, p5, q, Y, Y5, X, X5, L, L5, W, W5):
    sqr = lambda x: x*x
    im = 1j
    pc = p2 - p5
    p2p4, p4p5, p2p5 = dot(p2, p4), dot(p4, p5), dot(p2, p5)
    p5q, p4pc, p5pc = dot(p5, q), dot(p4, pc), dot(p5, pc)
    pcq, pcpc, qpc, qq = dot(pc, q), dot(pc, pc), dot(q, pc), dot(q, q)
    p4C, p2C, p5C, pcC = p4, p2, p5, pc
    Au = pcq*p5 - p5q*pc
    Bu = p5pc*pc - pcpc*p5
    Cu = p5q*pcpc - p5pc*pcq
    J1u = (mR * (Au*(-m2*Y5 - X5) + Bu*((m4+m2)*Y5 + X5) + Cu*L5)
           + Au*pcpc*Y5
           + Bu*((m4*(m4+m2) - qq)*Y5 + m4*X5)
           + Cu*(m2*L5 + 2.*pcC*Y5 + W5))
    Du = -2.*im*(m2*mpi2 - (m2 + mR)*p2p5)
    Eu = -2.*im*(sqr(m2) - p2p5 + m2*mR)
    J2u = (Du * ((dot(p4, p2 - p5) - m2*m4)*L5 + (p4C*m2 + m4*(p5C - p2C))*Y5 - m4*W5 + p4C*X5)
           + Eu * (p4C*(2.*p2p5 - mpi2)*Y5 + (m2*p4C + m4*pcC)*X5
                   + (-p4pc - m2*m4)*W5 + m4*(-2.*p2p5 + mpi2)*L5))
    J3u = qpc*((m2*(m2 + mR) - p2p5)*W5 + ((m2 + mR)*p2p5 - m2*mpi2)*L5
               - ((m2 + mR)*X5 + mpi2*Y5)*p2C + ((2.*p2p5 - m2*(m2 + mR))*Y5 + m2*X5)*p5C)
    J4u = pcC*(((m2 + mR)*p2p4 - m2*p4p5 + m4*p2p5 - m4*m2*(m2 + mR))*X5
               + (p2p4*mpi2 + m2*(mR + m2)*p4p5 - (2.*p4p5 + m4*(m2 + mR))*p2p5
                  + m4*m2*mpi2)*Y5)
    J5u = (Du*((m4 + m2)*pcC*Y5 - qpc*L5 + pcC*X5)
           + Eu*((2.*p2p5 - mpi2)*pcC*Y5 + qpc*W5 + pcC*(m2 - m4)*X5))
    J6u = (mR * ((p2C*(mpi2 - 2.*p2p5) + p5C*sqr(m2))*Y + m2*pcC*X
                 + (sqr(m2) - p2p5)*W + m2*(mpi2 - p2p5)*L)
           + (p2C*(2.*m2*mpi2 - 2.*m2*p2p5) + p5C*m2*(sqr(m2) - mpi2))*Y
           + (p2C*(sqr(m2) - mpi2) - p5C*(2.*sqr(m2) - 2.*p2p5))*X
           + m2*(sqr(m2) + mpi2 - 2.*p2p5)*W + p2p5*(2.*p2p5 - sqr(m2) - mpi2)*L)
    F7u = -2.*(m2*mpi2 - p2p5*(m2 + mR))
    G7u = -2.*(-p2p5 + sqr(m2) + m2*mR)
    J7u = (2.*F7u*(-W - pcC*Y + m2*L)
           + G7u*(2.*pcC*X + 2.*(mpi2 - 2.*p2p5)*L + 2.*m2*W))
    return dict(J1=J1u, J2=J2u, J3=J3u, J4=J4u, J5=J5u, J6=J6u, J7=J7u)


# --------------------------------------------------------------- comparisons
def fit(code, chain):
    """Best c with code = c chain over all samples; relative residual."""
    a, b = np.concatenate(code), np.concatenate(chain)
    c = np.vdot(b, a)/np.vdot(b, b)
    res = np.linalg.norm(a - c*b)/max(np.linalg.norm(a), 1e-300)
    return c, res


def fmt(c):
    return f"{c.real:+.6f}{c.imag:+.6f}i"


TOL = 1e-9
failures = []


def report(label, c, res, expect=1.):
    ok = abs(c - expect) < TOL and res < TOL
    if not ok:
        failures.append(label)
    print(f"  {label:34s} code/chain = {fmt(c)}  resid {res:.1e}  "
          f"{'OK' if ok else f'FAIL (expected {expect:+g})'}")


m2, m4, mpi = 0.939565, 0.938272, 0.139570      # n in, p out, pi+
mpi2 = mpi*mpi
MR = 1.232
NSAMP = 6

print("1. XYLW reduction of the spin-3/2 chains, eps^{0123} = +1")
for sg in (+1., -1.):
    mRn = sg*MR
    print(f" numerator mass m = {mRn:+.3f} ({'3/2+' if sg > 0 else '3/2- rotated basis'})")
    for chan in ('s', 'u'):
        acc = {k: ([], []) for k in ('G1 g_ab', 'G1 g_a g_b', 'G2 g_ab', 'G2 part 3',
                                     'G2 part 4', 'G2 g_a g_b', 'FA g_ab', 'FA g_a g_b')}
        for _ in range(NSAMP):
            p2, p4, p5 = onshell(m2), onshell(m4), onshell(mpi)
            q = p4 + p5 - p2
            u2 = (sl(p2) + m2*one) @ (rng.normal(size=4) + 1j*rng.normal(size=4))
            ub4 = (rng.normal(size=4) + 1j*rng.normal(size=4)) @ gam[0] @ (sl(p4) + m4*one)
            bil = lambda M: ub4 @ M @ u2
            Y, Y5 = bil(one), bil(g5)
            X, X5 = bil(sl(p5)), bil(sl(p5) @ g5)
            L = np.array([bil(gam[m]) for m in range(4)])
            L5 = np.array([bil(gam[m] @ g5) for m in range(4)])
            W = np.array([bil(gam[m] @ sl(p5)) for m in range(4)])
            W5 = np.array([bil(gam[m] @ sl(p5) @ g5) for m in range(4)])
            args = (m4, m2, mpi2, mRn, p2, p4, p5, q, Y, Y5, X, X5, L, L5, W, W5)
            if chan == 's':
                pR = p4 + p5
                J = code_s(*args)
                chain = lambda V, part: chain_s(ub4, u2, pR, mRn, E_vec(p5, pR), V, part)
            else:
                pR = p2 - p5
                J = code_u(*args)
                chain = lambda V, part: chain_u(ub4, u2, pR, mRn, E_vec(p5, pR), V, part)
            V1, V3, V4, VA = vertices(pR, q)
            V34 = [[V3[b][m] + V4[b][m] for m in range(4)] for b in range(4)]
            pairs = {'G1 g_ab':    (1j*J['J1'],             chain(V1, 'g')),
                     'G1 g_a g_b': (-J['J2']/3.,            chain(V1, 'gg')),
                     'G2 g_ab':    (1j*(J['J3'] + J['J4']), chain(V34, 'g')),
                     'G2 part 3':  (1j*J['J3'],             chain(V3, 'g')),
                     'G2 part 4':  (1j*J['J4'],             chain(V4, 'g')),
                     'G2 g_a g_b': (-J['J5']/3.,            chain(V34, 'gg')),
                     'FA g_ab':    (J['J6'],                chain(VA, 'g')),
                     'FA g_a g_b': (-J['J7']/3.,            chain(VA, 'gg'))}
            for k, (a, b) in pairs.items():
                acc[k][0].append(a)
                acc[k][1].append(b)
        print(f"  {'ND (s)' if chan == 's' else 'CND (u)'}:")
        for k, (a, b) in acc.items():
            c, res = fit(a, b)
            if 'part' in k:     # how 3 and 4 split g^{b mu} q.p - q^b p^mu: information
                print(f"  {chan + ': ' + k:34s} code/chain = {fmt(c)}  resid {res:.1e}  (info)")
            else:
                report(f"{chan}: {k}", c, res)

print("\n2. 3/2-: code (m = -m_R) vs gamma5 on the boson side (information)")
cv, ca = ([], []), ([], [])
for _ in range(NSAMP):
    p2, p4, p5 = onshell(m2), onshell(m4), onshell(mpi)
    q, pR = p4 + p5 - p2, p4 + p5
    u2 = (sl(p2) + m2*one) @ (rng.normal(size=4) + 1j*rng.normal(size=4))
    ub4 = (rng.normal(size=4) + 1j*rng.normal(size=4)) @ gam[0] @ (sl(p4) + m4*one)
    E = E_vec(p5, pR)
    V1, V3, V4, VA = vertices(pR, q)
    VV = [[V1[b][m] + V3[b][m] + V4[b][m] for m in range(4)] for b in range(4)]
    for part in ('g', 'gg'):
        cv[0].append(chain_s(ub4, u2, pR, -MR, E, VV, part))
        cv[1].append(chain_s_alt(ub4, u2, pR, MR, E, VV, part))
        ca[0].append(chain_s(ub4, u2, pR, -MR, E, VA, part))
        ca[1].append(chain_s_alt(ub4, u2, pR, MR, E, VA, part))
c, res = fit(*cv)
print(f"  vector: code/alt = {fmt(c)}  resid {res:.1e}   (Dirac algebra: -1)")
c, res = fit(*ca)
print(f"  axial : code/alt = {fmt(c)}  resid {res:.1e}   (Dirac algebra: +1)")


# ------------------------------------------------------ helicity amplitudes
def helicity(G1, G2, M, mN, parity):
    """M(3/2), M(1/2) for gamma(+z, lambda = +1) N(-z) -> R at rest, vector vertex."""
    k = (M*M - mN*mN)/(2.*M)
    pR, q = np.array([M, 0., 0., 0.]), np.array([k, 0., 0., k])
    pN = pR - q
    epsp = -np.array([0., 1., 1j, 0.])/np.sqrt(2.)      # photon lambda = +1
    eps0 = np.array([0., 0., 0., 1.])
    chi = {+1: np.array([1., 0., 0., 0.], complex), -1: np.array([0., 1., 0., 0.], complex)}
    uN = {s: (sl(pN) + mN*one) @ chi[s] for s in (+1, -1)}
    uR = {3: [epsp[a]*chi[+1] for a in range(4)],
          1: [np.sqrt(2./3.)*eps0[a]*chi[+1] + np.sqrt(1./3.)*epsp[a]*chi[-1] for a in range(4)]}
    V1, V3, V4, _ = vertices(pR, q)
    Gam = [[G1*V1[b][m] + G2*(V3[b][m] + V4[b][m]) for m in range(4)] for b in range(4)]
    left = one if parity > 0 else g5                     # rotated basis: ubar_R g5
    def amp(J, s):
        return sum(uR[J][b].conj() @ gam[0] @ left @ Gam[b][m] @ uN[s]
                   * g[b, b]*g[m, m]*epsp[m] for b in range(4) for m in range(4))
    return amp(3, +1), amp(1, -1)


print("\n3. Helicity amplitudes, A1/2/A3/2 (explicit Rarita-Schwinger spinors)")
mN = 0.938919
for parity, label, M in ((+1, '3/2+', 1.232), (-1, '3/2-', 1.515)):
    xi = (M - mN)/(M + mN)
    for G1, G2 in ((1.0, 0.0), (0.0, 1.0), (3.07, -1.22), (rng.normal(), rng.normal())):
        a32, a12 = helicity(G1, G2, M, mN, parity)
        if parity > 0:
            pred = (-G1 - xi*G2)/(np.sqrt(3.)*(-G1 + xi*G2))
        else:
            pred = (G2 + xi*G1)/(np.sqrt(3.)*(G2 - xi*G1))
        r = a12/a32
        ok = abs(r - pred) < 1e-9*max(1., abs(pred))
        if not ok:
            failures.append(f"helicity {label} G1={G1:.3f} G2={G2:.3f}")
        print(f"  {label} G1 {G1:+.3f} G2 {G2:+.3f}: numeric {fmt(r)}  "
              f"formula {pred:+.6f}  {'OK' if ok else 'FAIL'}")
for M in (1.232, 1.209):
    a32, a12 = helicity(3.07, -1.22, M, mN, +1)
    REM = ((a12 - a32/np.sqrt(3.))/(a12 + np.sqrt(3.)*a32)).real
    print(f"  Delta, main.tex G1 = 3.07, G2 = 1.22 (code G2 = -1.22), m_R = {M}: "
          f"E2/M1 = {100.*REM:+.2f}%  (main.tex: about -2.5%)")

# ---------------------------------------------------------- normalisations
print("\n4. Numbers to compare with the Sherpa tracking output")
fpi = 0.1302/np.sqrt(2.)          # Tools::fpi/sqrt(2)
mpiav = 0.138
hD = 1.557
for M in (1.232, 1.209):
    k = np.sqrt((M*M - (mN + mpiav)**2)*(M*M - (mN - mpiav)**2))/(2.*M)
    EN = np.sqrt(mN*mN + k*k)
    G = hD**2*k**3*(EN + mN)/(12.*np.pi*fpi**2*M)
    print(f"  Gamma(Delta -> N pi), h_D = {hD}, m_R = {M}: {1e3*G:.1f} MeV")
print(f"  C5A(0) = sqrt(2/3) h_D = {np.sqrt(2./3.)*hD:.4f}")
alpha = 1./137.035999
e = np.sqrt(4.*np.pi*alpha)
M = 1.515
k = (M*M - mN*mN)/(2.*M)
xi = (M - mN)/(M + mN)
K = 3.*e*M*k/(2.*mN*np.sqrt(8.*k*mN*M))
r3 = np.sqrt(3.)
for name, A12, A32 in (("p", -0.025, 0.140), ("n", -0.050, -0.115)):
    G1 = (r3*A12 - A32)/(2.*K*xi)
    G2 = (A32 + r3*A12)/(2.*K)
    print(f"  N(1520) {name}: G1 = {G1:+.3f}, G2 = {G2:+.3f}  (PDG 2024 A1/2 = {A12}, "
          f"A3/2 = {A32} GeV^-1/2; alpha_QED = 1/137 here, Sherpa uses its own)")

print("\nALL CHECKS PASSED" if not failures else f"\n{len(failures)} FAILED: {failures}")
