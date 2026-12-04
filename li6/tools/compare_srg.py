"""Compare two three-nucleon evolution files (layout of a3_srg): max |H1 - H2| (MeV) and max |U1 - U2|.
   compare_srg.py FILE1 FILE2"""
import sys
import numpy as np


def read(fn):
    with open(fn, "rb") as f:
        hd = np.fromfile(f, "<i4", 6)
        rh = np.fromfile(f, "<f8", 4)
        d, dl = int(hd[4]), int(hd[5])
        lab = np.fromfile(f, "<i4", 4 * d)
        h = np.fromfile(f, "<f8", dl * dl).reshape(dl, dl)
        t = np.fromfile(f, "<f8", dl * dl).reshape(dl, dl)
        u = np.fromfile(f, "<f8", dl * d).reshape(d, dl).T
    return hd, rh, lab, h, t, u


a, b = read(sys.argv[1]), read(sys.argv[2])
assert (a[0] == b[0]).all() and (a[2] == b[2]).all()
print(f"d = {a[0][4]}, low {a[0][5]}: max |H1 - H2| = {np.abs(a[3] - b[3]).max():.2e} MeV (max |H| {np.abs(a[3]).max():.1f}), "
      f"max |U1 - U2| = {np.abs(a[5] - b[5]).max():.2e}, E0(lambda) {a[1][3]:.10f} {b[1][3]:.10f}")
