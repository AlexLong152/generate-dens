"""Back-transformed two-nucleon density with three-nucleon clusters, as a table of ../hobasis/rho2_table (layout
of ../hobasis/tools/write_2N_h5.py):  rho_back = (A-2) rho_2[U_3] - (A-3) rho_2[U_2].
  combine_2n_tables.py A JMAX TABLE_U3 TABLE_U2 OUT
TABLE_U3: table 'stored' of rho2_table for the pair density inside the transformed triples (rho2_from3, pair j <= JMAX).
TABLE_U2: table 'backpairs' of rho2_table for the same kinematics.  Entries with a pair j > JMAX (outgoing or incoming)
keep the value of TABLE_U2 (no three-nucleon correction there)."""
import sys
import numpy as np

A, jmax, f3, f2, fo = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]


def read(fn):
    """Reads a table written by rho2_table: sizes, kinematics, channels, index, mesh, density."""
    with open(fn, "rb") as f:
        h = np.fromfile(f, "<i4", 3)
        nch, npp, nidx = (int(x) for x in h)
        kin = np.fromfile(f, "<f8", 4)
        qn = np.fromfile(f, "<i4", 7 * nch).reshape(nch, 7)
        idx = np.fromfile(f, "<i4", nch * nch).reshape(nch, nch)      # C order [in, out] = Fortran (out, in)
        pw = np.fromfile(f, "<f8", 2 * npp)
        rho = np.fromfile(f, "<f8", nidx * npp * npp).reshape(nidx, npp, npp)
    return h, kin, qn, idx, pw, rho


h3, k3, qn3, i3, p3, r3 = read(f3)
h2, k2, qn2, i2, p2, r2 = read(f2)
assert (h3 == h2).all() and np.allclose(k3, k2) and (qn3 == qn2).all() and (i3 == i2).all() and np.allclose(p3, p2)
small = np.zeros(r3.shape[0], bool)                     # index pairs with both pair j <= jmax
for a_in in range(qn3.shape[0]):
    for a_out in range(qn3.shape[0]):
        k = i3[a_in, a_out]
        if k > 0 and qn3[a_out, 2] <= jmax and qn3[a_in, 2] <= jmax:
            small[k - 1] = True
out = r2.copy()
out[small] = (A - 2) * r3[small] - (A - 3) * r2[small]
with open(fo, "wb") as f:
    h3.tofile(f)
    k3.tofile(f)
    qn3.tofile(f)
    i3.tofile(f)
    p3.tofile(f)
    out.astype("<f8").tofile(f)
print(f"{fo}: {small.sum()} of {len(small)} index pairs with j <= {jmax} combined as {A - 2} U3 - {A - 3} U2")
