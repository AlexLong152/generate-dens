"""compare_phi.py A_phi.bin B_phi.bin: two Phi_3 files (layout of OUT_phi.bin of ../inductiveN/src/nucl_rho.f90) compared.

Sectors are matched by their labels (cs, N_s, n_r, l_r, 2G, ca, N_a).  Printed:
  - norms, overlap, largest |A - sign B| over all entries, relative to the largest |A|;
  - the density of the active triple at q = 0 summed over the spectators,
      rho(ca; N_a' i', N_a i) = sum_{cs N_s n_r l_r G} Phi(i'; ..) Phi(i; ..),
    which does not depend on the overall sign: largest difference relative to the largest element, and the trace.
"""
import sys
import numpy as np


def read(fn):
    with open(fn, "rb") as f:
        n, ns = np.fromfile(f, "<i4", 2)
        lab = np.fromfile(f, "<i4", 7 * ns).reshape(ns, 7)
        sec = {}
        for k in range(ns):
            r, c = np.fromfile(f, "<i4", 2)
            sec[tuple(lab[k])] = np.fromfile(f, "<f8", r * c).reshape(c, r).T
        assert f.read(1) == b""
    return n, sec


def rho(sec):
    acc = {}
    for (cs, nsq, nr, lr, g, ca, na), m in sec.items():
        acc.setdefault((ca, (cs, nsq, nr, lr, g)), {})[na] = m
    out = {}
    for (ca, _), d in acc.items():
        for n1, m1 in d.items():
            for n2, m2 in d.items():
                key = (ca, n1, n2)
                out[key] = out.get(key, 0) + m1 @ m2.T
    return out


na, a = read(sys.argv[1]); nb, b = read(sys.argv[2])
keys = sorted(set(a) | set(b))
zero = lambda d, k, o: d[k] if k in d else np.zeros_like(o[k])
ov = sum(np.vdot(zero(a, k, b), zero(b, k, a)) for k in keys)
sgn = 1.0 if ov >= 0 else -1.0
dmax = max(abs(zero(a, k, b) - sgn * zero(b, k, a)).max() for k in keys)
amax = max(abs(m).max() for m in a.values())
norm = lambda d: sum((m * m).sum() for m in d.values())
print(f"n = {na}, {nb}; sectors {len(a)}, {len(b)}, common {len(set(a) & set(b))}; entries {sum(m.size for m in a.values())}")
print(f"norm - 1: {norm(a) - 1:.2e}, {norm(b) - 1:.2e}; 1 - |overlap| = {1 - abs(ov):.2e}")
print(f"Phi_3: largest |A - sign B| = {dmax:.2e}, largest |A| = {amax:.3e}, ratio {dmax / amax:.2e}")
ra, rb = rho(a), rho(b)
rk = sorted(set(ra) | set(rb))
rd = max(abs(ra[k] - rb[k]).max() for k in rk)
rm = max(abs(m).max() for m in ra.values())
tr = lambda r: sum(np.trace(m) for (c, n1, n2), m in r.items() if n1 == n2)
print(f"rho_3(q = 0): {len(rk)} blocks, largest difference {rd:.2e}, largest element {rm:.3e}, ratio {rd / rm:.2e}")
print(f"trace - 1: {tr(ra) - 1:.2e}, {tr(rb) - 1:.2e}")
