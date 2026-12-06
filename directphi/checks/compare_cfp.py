"""compare_cfp.py DIR_A DIR_B: the three-nucleon blocks cfp_T<2T>_N<N>_L<L>_S<2S>.bin of two cache folders compared.
A block holds an orthonormal basis of the antisymmetric states (eigenvectors of a degenerate eigenvalue), so a
recomputed block can be another basis of the same space.  Printed per (2T, N): number of common blocks, of blocks
that are equal to rounding (|A - B| < 1e-9), and of blocks that span the same space in another basis; the largest
|A^T B - 1| and the largest distance between the spaces |A A^T - B B^T|."""
import os, re, sys
import numpy as np

a, b = sys.argv[1], sys.argv[2]
def rd(fn):
    with open(fn, "rb") as f:
        dna, d = np.fromfile(f, "<i4", 2)
        return np.fromfile(f, "<f8", dna * d).reshape(d, dna).T
res = {}
for f in sorted(set(os.listdir(a)) & set(os.listdir(b))):
    m = re.match(r"cfp_T(\d+)_N(\d+)_L(\d+)_S(\d+)\.bin$", f)
    if not m: continue
    x, y = rd(f"{a}/{f}"), rd(f"{b}/{f}")
    key = (int(m[1]), int(m[2]))
    r = res.setdefault(key, [0, 0, 0, 0.0, 0.0])
    r[0] += 1
    if x.shape != y.shape:
        print("shapes differ:", f); continue
    if x.size == 0 or abs(x - y).max() < 1e-9:
        r[1] += 1; continue
    r[2] += 1
    r[3] = max(r[3], abs(x.T @ y - np.eye(x.shape[1])).max())
    r[4] = max(r[4], abs(x @ x.T - y @ y.T).max())
print("2T   N  blocks  equal  other basis  |A^T B - 1|  |A A^T - B B^T|")
for (t, n), r in sorted(res.items()):
    if r[2]: print(f"{t:2d} {n:3d} {r[0]:6d} {r[1]:6d} {r[2]:8d}      {r[3]:.2e}     {r[4]:.2e}")
print("blocks:", sum(r[0] for r in res.values()), "equal:", sum(r[1] for r in res.values()), "other basis:", sum(r[2] for r in res.values()))
