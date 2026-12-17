import numpy as np
from scipy.integrate import quad

# popping set as the code prints it: (name, m_kin, 2J+1)
F=[("u",0.0022,2),("d",0.0047,2),("s",0.093,2),
   ("(ud)_0",0.5793,1),("(su)_0",0.8047,1),("(sd)_0",0.8047,1),
   ("(ud)_1",0.7713,3),("(uu)_1",0.7713,3),("(dd)_1",0.7713,3),
   ("(su)_1",0.9295,3),("(sd)_1",0.9295,3),("(ss)_1",1.0936,3)]

def weight(m,t0,tmax,n,z):
    """int dt/(t+t0^2) [1-(t/tmax)^n] from t_min = m^2/z(1-z) to tmax"""
    zz=z*(1-z)
    tmin=max(m*m/zz,1e-6)
    if tmin>=tmax: return 0.
    f=lambda t: (1.-(t/tmax)**n)/(t+t0*t0)
    return quad(f,tmin,tmax,limit=200)[0]

def table(t0,tmax,n,label):
    # average over z with the g->qq kernel z^2+(1-z)^2
    zs=np.linspace(0.02,0.98,49); kz=zs**2+(1-zs)**2
    tot=0.; q=0.; dq=0.
    rows=[]
    for name,m,g in F:
        w=np.array([weight(m,t0,tmax,n,z) for z in zs])
        v=g*np.trapezoid(w*kz,zs)/np.trapezoid(kz,zs)
        rows.append((name,v)); tot+=v
        if '(' in name: dq+=v
        else: q+=v
    print(f"\n{label}:  t0={t0}  tmax={tmax}  n={n}")
    print("   "+"  ".join(f"{nm}:{v/tot*100:5.2f}%" for nm,v in rows[:3]))
    print(f"   quarks {q/tot*100:5.2f}%   diquarks {dq/tot*100:5.2f}%"
          f"   -> diquark/quark = {dq/q:.4f}")
    return dq/q

print("Diquark share of the popping, from the t phase space alone.")
print("(2J+1 weights included; no other suppression exists in the code.)")
base=table(1.0,4.0,2.,"AS SHIPPED")
for lab,a in [("cap raised",(1.0,20.,2.)),("no damping",(1.0,4.,0.)),
              ("softer t0", (0.3,4.,2.)),("both",(0.5,20.,1.))]:
    r=table(*a,lab); print(f"   ratio vs shipped: x{r/base:.2f}")
