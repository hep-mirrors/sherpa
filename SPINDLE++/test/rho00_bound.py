from math import sqrt, lgamma, exp, isclose
import itertools, numpy as np

def fac(n): return exp(lgamma(n+1))
def CG(j1,m1,j2,m2,J,M):
    # all arguments integer or half-integer, doubled internally
    if abs(m1)>j1 or abs(m2)>j2 or abs(M)>J: return 0.
    if m1+m2!=M: return 0.
    if not (abs(j1-j2)<=J<=j1+j2): return 0.
    pref = sqrt((2*J+1)*fac(J+j1-j2)*fac(J-j1+j2)*fac(j1+j2-J)/fac(j1+j2+J+1))
    pref*= sqrt(fac(J+M)*fac(J-M)*fac(j1-m1)*fac(j1+m1)*fac(j2-m2)*fac(j2+m2))
    s=0.
    for k in range(0,int(2*(j1+j2+J))+2):
        a=[j1+j2-J-k, j1-m1-k, j2+m2-k, J-j2+m1+k, J-j1-m2+k]
        if any(x<-1e-9 for x in a): continue
        d=fac(k)*fac(a[0])*fac(a[1])*fac(a[2])*fac(a[3])*fac(a[4])
        s += (-1)**k/d
    return pref*s

def rho00_range(J, Lset, s1=1):
    """V(s1=1)+P(s2=0).  H_lam = sum_L c[L,lam] G_L ;  rho00 = |H_0|^2 / sum_lam |H_lam|^2"""
    lams=[-1,0,1]
    c=np.zeros((len(Lset),len(lams)))
    for i,L in enumerate(Lset):
        for a,lam in enumerate(lams):
            c[i,a]=sqrt((2*L+1)/(2*J+1))*CG(L,0,s1,lam,J,lam)
    A=np.outer(c[:,1],c[:,1])                 # numerator, lam=0
    B=c@c.T                                   # denominator, all lam
    # generalised eigenvalues of A v = r B v ; B is PSD
    w,V=np.linalg.eigh(B)
    keep=w>1e-12
    Bi=V[:,keep]@np.diag(1/np.sqrt(w[keep]))@V[:,keep].T
    M=Bi@A@Bi
    ev=np.linalg.eigvalsh(M)
    return max(ev.min(),0.), min(ev.max(),1.), c

print("V + P final state, angle-integrated rho_00 = |H_0|^2 / sum_lam |H_lam|^2")
print(f"{'J':>2} {'P_C':>4}  {'L-waves':<10} {'rho00 min':>10} {'rho00 max':>10}   comment")
cases=[]
for J in [0,1,2,3,4]:
    for par in ['+','-']:
        # (-1)^L' = P_C * P_1 * P_2 ; for V+P (both negative parity) P_1 P_2 = +1
        want = 0 if par=='+' else 1
        Ls=[L for L in range(abs(J-1),J+2) if L%2==want and L>=0]
        if not Ls: continue
        lo,hi,c=rho00_range(J,Ls)
        cases.append((J,par,Ls,lo,hi))
        note = "single wave: FIXED" if len(Ls)==1 else f"{len(Ls)} waves: free"
        print(f"{J:>2} {par:>4}  {str(Ls):<10} {lo:10.4f} {hi:10.4f}   {note}")
print()
print("unaligned reference: 1/3 = 0.3333")

# ---- where does the barrier ansatz sit inside the allowed range? -------------
def BW2(L,x):                     # von Hippel-Quigg squared, x = q* R
    z=x*x
    return {0:1.,
            1:2*z/(1+z),
            2:13*z**2/(9+3*z+z**2),
            3:277*z**3/(225+45*z+6*z**2+z**3),
            4:12746*z**4/(11025+1575*z+135*z**2+10*z**3+z**4)}[L]

print()
print("barrier ansatz  ghat_L ~ (q*R)^L B_L  inside the allowed window")
print(f"{'J':>2} {'P_C':>4} {'waves':<8} {'q*R':>5} {'rho00(ansatz)':>14} {'window':>16}")
for J,par,Ls,lo,hi in cases:
    if len(Ls)<2: continue
    for x in [0.5,1.0,2.0,5.0]:
        _,_,c = rho00_range(J,Ls)
        g=np.array([ (x**L)*sqrt(BW2(L,x)) for L in Ls])
        g/=np.linalg.norm(g)
        H=g@c
        print(f"{J:>2} {par:>4} {str(Ls):<8} {x:5.1f} {H[1]**2/ (H**2).sum():14.4f}"
              f"   [{lo:.3f},{hi:.3f}]")
