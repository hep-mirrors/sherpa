#!/usr/bin/env python3
# Plots the 12 JLAB_2014_I625669 tables against W, MC vs data. rivet-mkhtml cannot draw them:
# they are 2D (W, epsilon-label) objects where only the diagonal (W_i, eps_i) is filled.
# Usage: ./plot_JLAB_2014_I625669.py <rivet output .yoda.gz> [reference .yoda]
import sys, os, yoda
import matplotlib.pyplot as plt

ana = "JLAB_2014_I625669"
mcfile = sys.argv[1]
reffile = sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser(f"~/code_analysis/MyRivetAnalyses/{ana}.yoda")
mc, ref = yoda.read(mcfile), yoda.read(reffile)

def table(ao):   # {(W, eps): (value, error)} for a Histo (MC) or Estimate (data) with discrete axes
    out = {}
    for b in ao.bins():
        v, e = (b.sumW(), b.errW()) if hasattr(b, "sumW") else (b.val(), b.totalErrAvg())
        out[(b.xEdge(), b.yEdge())] = (v, e)
    return out

obs = [r"$\sigma_T + \epsilon\sigma_L$", r"$\sigma_{LT}$", r"$\sigma_{TT}$"]
cos = [-0.975, -0.925, -0.875, -0.825]
fig, axs = plt.subplots(3, 4, figsize=(16, 10), sharex=True)
for i in range(12):
    name = f"d{i+1:02d}-x01-y01"
    d, m = table(ref[f"/REF/{ana}/{name}"]), table(mc[f"/{ana}/{name}"])
    keys = sorted(k for k, (v, e) in d.items() if v == v)   # filled (non-nan) data points
    ax = axs[i // 4][i % 4]
    ax.errorbar([k[0] for k in keys], [d[k][0] for k in keys], [d[k][1] for k in keys], fmt="k.", label="Data")
    ax.errorbar([k[0] for k in keys], [m.get(k, (0, 0))[0] for k in keys], [m.get(k, (0, 0))[1] for k in keys],
                fmt="r_", label="MC")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_title(rf"{obs[i // 4]}, $\cos\theta^* = {cos[i % 4]}$", fontsize=10)
    if i % 4 == 0: ax.set_ylabel(r"[$\mu$b/sr]")
    if i // 4 == 2: ax.set_xlabel(r"$W$ [MeV]")
axs[0][0].legend()
fig.tight_layout()
fig.savefig(f"{ana}.pdf")
print(f"wrote {ana}.pdf")
