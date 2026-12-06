"""compare_rhoq.py A_rhoq_n<n>.bin B_rhoq_n<n>.bin: two files of density moments (layout of rhoq_write of
src/rhoq.f90) compared block by block.  Printed: number of blocks, largest |A - B| over all moments and the
largest |A|, their ratio; the same for the moments p = 0 alone (the density at q -> 0 times s^L).  Blocks may differ
in the number of moments (Phi_1 of phi3_dens has the Pauli-forbidden product states with N_s = 0 in its basis, so its
rho_1(q) has one more moment, which must vanish): the common moments are compared, the others printed."""
import sys
import numpy as np


def blocks(fn):
    with open(fn, "rb") as f:
        hd = np.fromfile(f, "<i4", 11); rh = np.fromfile(f, "<f8", 4)
        assert hd[0] == 27183, "not a file of moments"
        ch = np.fromfile(f, "<i4", 4 * hd[9]).reshape(hd[9], 4)
        yield hd, rh, ch
        for _ in range(hd[10]):
            b = np.fromfile(f, "<i4", 7)
            n = ch[b[0] - 1, 3] * ch[b[1] - 1, 3] * b[6]
            yield tuple(b), np.fromfile(f, "<f8", n).reshape(b[6], -1)
        assert f.read(1) == b""


ga, gb = blocks(sys.argv[1]), blocks(sys.argv[2])
(ha, ra, ca), (hb, rb, cb) = next(ga), next(gb)
assert (ha == hb).all() and (ca == cb).all(), "headers or channels differ"
dmax = amax = d0 = a0 = extra = 0.0; nb = 0; size = 0
for (la, ma), (lb, mb) in zip(ga, gb):
    assert la[:6] == lb[:6], f"block labels differ: {la} {lb}"
    nb += 1; size += ma.size
    p = min(len(ma), len(mb))
    for m in (ma, mb):
        if len(m) > p: extra = max(extra, abs(m[p:]).max())
    ma, mb = ma[:p], mb[:p]
    dmax = max(dmax, abs(ma - mb).max()); amax = max(amax, abs(ma).max())
    d0 = max(d0, abs(ma[0] - mb[0]).max()); a0 = max(a0, abs(ma[0]).max())
print(f"A = {ha[2]}, n = {ha[3]}, N <= {ha[8]}: {ha[9]} channels, {nb} blocks, {size} numbers ({size * 8 / 1e9:.3f} GB)")
print(f"header reals (omega, b, scale, E): largest difference {abs(ra - rb).max():.2e}")
print(f"all moments: largest |A - B| = {dmax:.2e}, largest |A| = {amax:.3e}, ratio {dmax / amax:.2e}")
print(f"moments p = 0: largest |A - B| = {d0:.2e}, largest |A| = {a0:.3e}, ratio {d0 / a0:.2e}")
if extra: print(f"moments present in one file only: largest {extra:.2e}")
