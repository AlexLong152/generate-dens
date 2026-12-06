"""compare_rhoq_any.py A_rhoq.bin B_rhoq.bin: as compare_rhoq.py, for files whose blocks are in different orders
(the blocks of B are indexed first; B is held in memory)."""
import sys
import numpy as np


def blocks(fn):
    with open(fn, "rb") as f:
        hd = np.fromfile(f, "<i4", 11); rh = np.fromfile(f, "<f8", 4)
        assert hd[0] == 27183
        ch = np.fromfile(f, "<i4", 4 * hd[9]).reshape(hd[9], 4)
        yield hd, rh, ch
        for _ in range(hd[10]):
            b = np.fromfile(f, "<i4", 7)
            yield tuple(int(v) for v in b), np.fromfile(f, "<f8", int(ch[b[0] - 1, 3]) * int(ch[b[1] - 1, 3]) * int(b[6]))
        assert f.read(1) == b""


gb = blocks(sys.argv[2]); hb, rb, cb = next(gb); B = dict(gb)
ga = blocks(sys.argv[1]); ha, ra, ca = next(ga)
assert (ha == hb).all() and (ca == cb).all(), "headers or channels differ"
dmax = amax = 0.0; n = 0
for lab, m in ga:
    assert lab in B, f"block {lab} only in A"
    dmax = max(dmax, abs(m - B.pop(lab)).max()); amax = max(amax, abs(m).max()); n += 1
assert not B, f"{len(B)} blocks only in B"
print(f"{n} blocks, same set of labels; largest |A - B| = {dmax:.2e}, largest |A| = {amax:.3e}, ratio {dmax / amax:.2e}; header reals {abs(ra - rb).max():.1e}")
