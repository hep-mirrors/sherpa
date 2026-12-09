#!/usr/bin/env python3
# Writes ref1d/JLAB_2014_I625669.yoda: the original reference objects plus a 1D copy of each
# table vs W ("_W"), so rivet-mkhtml has data for the analysis' _W plots. The original
# reference file is not touched; point RIVET_DATA_PATH at ref1d/ when plotting.
# Usage: ./mkref1d_JLAB_2014_I625669.py [reference .yoda]
import sys, os, yoda

ana = "JLAB_2014_I625669"
reffile = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(f"~/code_analysis/MyRivetAnalyses/{ana}.yoda")
ref = yoda.read(reffile)

edges = [1100 + 20*i for i in range(44)]
out = list(ref.values())
for i in range(12):
    name = f"d{i+1:02d}-x01-y01"
    e = yoda.Estimate1D(edges, f"/REF/{ana}/{name}_W")
    e.setAnnotation("IsRef", "1")
    for b in ref[f"/REF/{ana}/{name}"].bins():
        if b.val() == b.val():   # filled (non-nan) diagonal point
            eb = e.binAt(b.xEdge())
            eb.setVal(b.val())
            eb.setErr(b.totalErrAvg())
    out.append(e)

os.makedirs("ref1d", exist_ok=True)
yoda.write(out, f"ref1d/{ana}.yoda")
print(f"wrote ref1d/{ana}.yoda")
