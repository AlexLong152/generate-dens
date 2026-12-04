"""Kinematic points of the two-nucleon density files of a nucleus in the density index.

  python -I list_2N_kin.py INDEX.h5 Z N LAMBDANN > kin.dat

One line per distinct point: omega (MeV), theta (deg); as comments the number of index rows without and with SRG.
"""
import sys
import pandas as pd
idx, Z, N, lam = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
d = pd.read_hdf(idx, "densityfiles")
h = d[(d["Z"] == Z) & (d["N"] == N) & (d["LambdaNN"] == lam) & (d["kind"] == "two")]
pts = {}
for _, r in h.iterrows():
    k = (round(float(r["omega"]), 3), round(float(r["theta"]), 2))
    pts.setdefault(k, [0, 0])[1 if float(r["lambdaSRGNN"]) > 0 else 0] += 1
print("# %d index rows, %d distinct points; columns: omega (MeV), theta (deg)   # rows bare, rows SRG" % (len(h), len(pts)))
for k in sorted(pts):
    print("%9.3f %7.2f   # %d %d" % (k[0], k[1], pts[k][0], pts[k][1]))
