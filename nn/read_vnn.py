"""
read_vnn.py -- reader of the potential file of SPEC.md Sec. 3 (written by make_vnn.py).

  python3 read_vnn.py FILE [WEIGHTFILE]

Prints the header of every block, a checksum (sum of all elements, same number as read_vnn.f90) and
the largest asymmetry.  With WEIGHTFILE (momentum and weight per line, from make_mesh.py) the deuteron
energy is computed from the block j=1, s=1, t=0 with (hbar^2/m_N) p^2, hbar^2/m_N = 41.4710 MeV fm^2.
"""
import struct
import sys

import numpy as np

HB2M = 197.327**2 / 938.918


def read_vnn(fn):
    """Returns p (fm^-1) and a list of (header dict, V) with V[row, col] in MeV fm^3."""
    with open(fn, "rb") as f:
        npts, = struct.unpack("<i", f.read(4))
        p = np.frombuffer(f.read(8 * npts), dtype="<f8")
        nblocks, = struct.unpack("<i", f.read(4))
        blocks = []
        for _ in range(nblocks):
            j, s, t, mt, ncoup, l1, l2 = struct.unpack("<7i", f.read(28))
            n = ncoup * npts
            V = np.frombuffer(f.read(8 * n * n), dtype="<f8").reshape((n, n), order="F")
            blocks.append((dict(j=j, s=s, t=t, mt=mt, ncoup=ncoup, l1=l1, l2=l2), V))
        rest = f.read()
    if rest:
        raise ValueError("%d bytes left at the end of the file" % len(rest))
    return p, blocks


if __name__ == "__main__":
    p, blocks = read_vnn(sys.argv[1])
    print("file %s: npts = %d, p = %.6e .. %.6f fm^-1, nblocks = %d" % (sys.argv[1], p.size, p[0], p[-1], len(blocks)))
    print("  #  j s t mt nc l1 l2          sum(V)              V(1,1)         V(n,n)      asym")
    for i, (h, V) in enumerate(blocks):
        asym = np.max(np.abs(V - V.T))
        print("%3d %2d %d %d %2d %2d %2d %2d %22.14e %18.10e %14.6e %9.1e" % (
            i + 1, h["j"], h["s"], h["t"], h["mt"], h["ncoup"], h["l1"], h["l2"], V.sum(), V[0, 0], V[-1, -1], asym))
    if len(sys.argv) > 2:
        pw = np.loadtxt(sys.argv[2])
        assert np.max(np.abs(pw[:, 0] - p)) < 1e-13, "mesh of the weight file differs"
        w = pw[:, 1]
        V = [V for h, V in blocks if (h["j"], h["s"], h["t"], h["mt"]) == (1, 1, 0, 0)][0]
        sw = np.concatenate([np.sqrt(w) * p] * 2)
        H = V * sw[:, None] * sw[None, :]
        H[np.diag_indices(2 * p.size)] += HB2M * np.concatenate([p**2, p**2])
        ev, U = np.linalg.eigh(H)
        print("deuteron from the file: E = %.6f MeV, P_D = %.4f %%  (hbar^2/m_N = %.6f MeV fm^2)"
              % (ev[0], 100 * np.sum(U[p.size:, 0]**2), HB2M))
