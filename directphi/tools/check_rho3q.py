"""Checks of OUT_rho3q.bin (rho3_export): q = 0 limit against the weights of OUT_states.bin, scalar form factor
   <exp(i q.(R_3 - R))>, exchange symmetry R(a, a') = (-1)^(J_a - J_a' + K + k) R(a', a)^T.
   check_rho3q.py OUT   (files OUT_rho3q.bin, OUT_states.bin)"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from read_rhoq import read_rhoq, evaluate
from read_rho3 import read_states

r = read_rhoq(sys.argv[1] + "_rho3q.bin")
st = read_states(sys.argv[1] + "_states.bin")["chans"]
B = r["blocks"]
ch = r["chans"]
J1 = r["twoJ"] + 1
d0 = 0.0
for ic, c in enumerate(st, 1):
    assert (c["twoJ"], c["par"], c["twoT"], c["nst"]) == ch[ic - 1]
    if c["nst"] == 0:
        continue
    s = sum(evaluate(r, key, 0.0) for key in B if key[:5] == (ic, ic, 0, 0, 0))
    d0 = max(d0, np.abs(s * np.sqrt(4 * np.pi * (c["twoJ"] + 1) / J1) - np.diag(c["occ"])).max())
print(f"q = 0: largest |sqrt(4 pi) J_a^/J^ sum_Ts R^000 - diag(w)| = {d0:.2e}")
ff = []
for q in (0.0, 0.5, 1.0, 2.0, 3.0):
    ff.append(sum(np.sqrt(4 * np.pi * (ch[k[0] - 1][0] + 1) / J1) * np.trace(evaluate(r, k, q)) for k in B
                  if k[0] == k[1] and k[2:5] == (0, 0, 0)))
print("<exp(i q.(R_3 - R))> at q = 0, 0.5, 1, 2, 3 fm^-1:", " ".join(f"{x:.10f}" for x in ff))
ds = 0.0
for (cb, ck, K, L, k, ts), c in B.items():
    o = B.get((ck, cb, K, L, k, ts))
    eta = (-1) ** ((ch[cb - 1][0] - ch[ck - 1][0]) // 2 + K + k)
    ds = max(ds, np.abs(c - eta * o.transpose(1, 0, 2)).max() if o is not None else np.abs(c).max())
print(f"exchange symmetry: largest deviation {ds:.2e}; {len(B)} blocks, "
      f"{sum(c.size for c in B.values()) * 8 / 1e6:.1f} MB, moments per block <= {max(c.shape[2] for c in B.values())}")
