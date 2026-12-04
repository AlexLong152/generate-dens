"""Compare two folders of cached blocks (jtower): the antisymmetric subspaces must agree although the basis
vectors differ.  For B1, B2 (rows x d, orthonormal columns): M = B1^T B2 must be orthogonal; reported
max |M^T M - 1| and |d1 - d2| per file.      compare_towers.py DIR1 DIR2"""
import os, sys
import numpy as np


def read(fn):
    with open(fn, "rb") as f:
        dd, d4, ng = np.fromfile(f, "<i4", 3)
        b = np.fromfile(f, "<f8", dd * d4).reshape(d4, dd).T
    return b


d1, d2 = sys.argv[1], sys.argv[2]
worst, nfile, ndiff = 0.0, 0, 0
for fn in sorted(os.listdir(d1)):
    if not fn.endswith(".bin") or not os.path.exists(os.path.join(d2, fn)):
        continue
    b1, b2 = read(os.path.join(d1, fn)), read(os.path.join(d2, fn))
    nfile += 1
    if b1.shape != b2.shape:
        ndiff += 1
        print("shape differs", fn, b1.shape, b2.shape)
        continue
    if b1.shape[1] == 0:
        continue
    m = b1.T @ b2
    dev = np.abs(m.T @ m - np.eye(m.shape[1])).max()
    worst = max(worst, dev)
print(f"{nfile} blocks compared, {ndiff} with different dimensions, largest |M^T M - 1| = {worst:.2e}")
