"""Three-nucleon density of rho3_export (PREFIX_rho3q.bin, moments) evaluated at one momentum transfer q, for one
   kinematic point.   rho3q_at.py PREFIX Q(fm^-1) ENERGY(MeV) ANGLE(deg) OUT.bin
   OUT.bin: the layout of PREFIX_rho3q.bin (INTERFACE.md) with the moments replaced by the values, magic 27185:
     int32   27185, 1, A, 3, twoJ, par, twoT, twoMT, ntot, nchan, nblk
     float64 omega [MeV], b [fm], q [fm^-1], energy [MeV], angle [deg], E [MeV]
     per channel (as in PREFIX_states.bin): int32 twoJ, par, twoT, nst
     per block: int32 cb, ck, K, L, k, twoT_s;  float64 R(nst_cb, nst_ck)      (R^{KLk}_{T_s}(a', a; q))
   Use with PREFIX_states.bin of the same prefix."""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from read_rhoq import read_rhoq, evaluate

pre, q, energy, angle, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
r = read_rhoq(pre + "_rho3q.bin")
f = open(pre + "_rho3q.bin", "rb"); h = np.fromfile(f, "<i4", 11); f.close()
keys = sorted(r["blocks"])
with open(out, "wb") as o:
    np.array([27185, 1] + [int(x) for x in h[2:10]] + [len(keys)], "<i4").tofile(o)
    np.array([r["omega"], r["b"], q, energy, angle, r["E"]], "<f8").tofile(o)
    for c in r["chans"]:
        np.array(c, "<i4").tofile(o)
    for key in keys:
        np.array(key, "<i4").tofile(o)
        evaluate(r, key, q).T.astype("<f8").tofile(o)          # Fortran order
ff = sum(np.sqrt(4 * np.pi * (r["chans"][k[0] - 1][0] + 1) / (r["twoJ"] + 1)) * np.trace(evaluate(r, k, q))
         for k in keys if k[0] == k[1] and k[2:5] == (0, 0, 0))
print(f"{out}: q = {q} fm^-1, {len(keys)} blocks; <exp(i q.(R_3 - R))> = {ff:.10f}")
