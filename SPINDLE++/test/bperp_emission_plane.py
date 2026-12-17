"""
IS b_perp CORRELATED WITH THE EMISSION PLANE, AND IS THE EMISSION PLANE
CORRELATED WITH THE QUARK'S TRANSVERSE SPIN?

The first is yes and strongly; the second is no, by symmetry.  Together they say
the space-time picture supplies no T-odd correlation and the phase in G_{L'S'}
is unavoidable.  See cluster_oam.tex, "Open questions".

The geometry: q along +z emits a gluon with kT along +x, so the emission plane
is z-x; the gluon is displaced by dx = p/Lambda^2 and splits there into q qbar
with its own azimuth; a cluster is formed from the recoil quark and one
daughter, boosted to its rest frame, and the longitudinal part of dx projected
out as Sec. 4.5 prescribes.

DELIBERATELY NOT THE CODE PATH.  No Catani-Seymour map, no mass shift, no
formation-time fluctuation, no colour bookkeeping.  It answers a geometry
question and the numbers are indicative of the SIZE of the correlation, not of
what SPINDLE itself produces.  Reimplementing it inside the harness against the
real Gluon_Splitter would be the way to make them the model's own.

    python3 bperp_emission_plane.py
"""
import numpy as np
rng=np.random.default_rng(7)
LAM2=1.0            # Lambda^2, sets dx = p/Lambda^2; drops out of any ANGLE

def boost_to_rest(P, vecs):
    """boost a list of 4-vectors into the rest frame of P (E,px,py,pz)"""
    M=np.sqrt(max(P[0]**2-P[1:]@P[1:],1e-12)); b=P[1:]/P[0]; g=P[0]/M
    out=[]
    for v in vecs:
        bv=b@v[1:]
        E=g*(v[0]-bv)
        p=v[1:]+((g-1)*bv/(b@b if b@b>0 else 1)-g*v[0])*b
        out.append(np.concatenate(([E],p)))
    return out

def run(N, zeta=0.0, phi_pol=0.0):
    """q0 along +z emits g with kT along +x (emission plane = z-x).
       g -> q qbar with azimuth phi_s about the gluon axis.
       zeta = degree of LINEAR gluon polarisation; the g->qqbar azimuth then
       carries 1 + zeta*cos(2(phi_s - phi_pol)), the Sec 2.8 term."""
    phis=[]
    for _ in range(N):
        E0=20.0
        # --- emission: gluon takes z fraction xg, kT along +x
        xg=rng.uniform(0.15,0.6); kT=rng.uniform(0.3,2.0)
        pg=np.array([xg*E0, kT, 0.0, np.sqrt(max((xg*E0)**2-kT**2,1e-9))])
        pq1=np.array([E0,0,0,E0])-pg          # recoiling quark, also in z-x
        # --- gluon splits at its formation point
        xgpos=pg/LAM2
        # azimuth of the g->qqbar plane about the gluon direction
        if zeta==0.: ps=rng.uniform(0,2*np.pi)
        else:
            while True:
                ps=rng.uniform(0,2*np.pi)
                if rng.uniform(0,1+abs(zeta))<1+zeta*np.cos(2*(ps-phi_pol)): break
        z=rng.uniform(0.2,0.8); kt2=rng.uniform(0.2,1.5)
        # build daughters in the gluon frame: axis n along pg, two transverse axes
        n=pg[1:]/np.linalg.norm(pg[1:])
        e1=np.cross(n,[0,0,1.0]); 
        if np.linalg.norm(e1)<1e-9: e1=np.array([1.0,0,0])
        e1/=np.linalg.norm(e1); e2=np.cross(n,e1)
        kt=kt2*(np.cos(ps)*e1+np.sin(ps)*e2)
        pa3=z*pg[1:]+kt; pb3=(1-z)*pg[1:]-kt
        pa=np.concatenate(([np.linalg.norm(pa3)],pa3))
        pb=np.concatenate(([np.linalg.norm(pb3)],pb3))
        # --- positions: gluon already displaced, daughters from the split point
        xa=xgpos+pa/LAM2; xb=xgpos+pb/LAM2
        xq1=pq1/LAM2
        # --- cluster = (recoil quark, one daughter)
        P=pq1+pb
        rq,rb = boost_to_rest(P,[pq1,pb])
        Xq,Xb=boost_to_rest(P,[xq1,xb])
        dx=(Xq-Xb)[1:]; pstar=rq[1:]
        u=pstar/np.linalg.norm(pstar)
        b=dx-(dx@u)*u                       # gauge: strip the longitudinal part
        if np.linalg.norm(b)<1e-12: continue
        phis.append(np.arctan2(b[1],b[0]))  # azimuth of b_perp about the z axis
    phis=np.array(phis)
    return phis

for zeta,lab in [(0.0,"unpolarised gluon (what SPINDLE does now)"),
                 (0.8,"gluon linearly polarised IN the emission plane")]:
    ph=run(40000,zeta=zeta,phi_pol=0.0)
    print(f"{lab}")
    print(f"   <cos 2phi_b> = {np.mean(np.cos(2*ph)):+.4f}   "
          f"<cos phi_b> = {np.mean(np.cos(ph)):+.4f}   "
          f"<sin phi_b> = {np.mean(np.sin(ph)):+.4f}   N={len(ph)}")
