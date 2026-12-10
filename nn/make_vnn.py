#!/usr/bin/env python3
"""
make_vnn.py -- potential file of SPEC.md Sec. 3 for the SMS N4LO+ potential (np, pp, nn).

  python3 make_vnn.py --mesh MESHFILE --lambda 450 --out OUTFILE [--ppset default|lo|hi]

MESHFILE: text file, one momentum (fm^-1) per line (lines starting with # and empty lines are ignored).
OUTFILE : binary stream, little endian
            int32   npts
            float64 p(npts)
            int32   nblocks
            per block:  int32 j, s, t, mt, ncoup, l1, l2      (mt = -1 nn, 0 np, +1 pp; l2 = -1 if ncoup = 1)
                        float64 V(ncoup*npts, ncoup*npts)     column-major, index (ic-1)*npts + ip,
                                                              V(row, col) = <p_row l_row| V |p_col l_col>, MeV fm^3
          blocks for all j <= jmax (default 6); t = 0: mt = 0; t = 1: mt = -1, 0, +1.
Strong interaction only.  Basis of SPEC.md Sec. 2 (no factors i^l); to be used with (hbar^2/m_N) p^2.

--ppset selects the refitted 1S0 constants of pp and nn (file ppnn_lecs.json written by fit_pp_nn.py):
default, or the two alternative sets lo / hi spanning their uncertainty.  These constants are refitted
here, they are not the authors' values (which are published to three decimals only).
"""
import argparse
import json
import os
import struct
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from smsnn import SMS, channel_list, block_name, HBARC, MN, MT_NAME  # noqa: E402


def read_mesh(fn):
    """Momenta of a mesh file (first column; # starts a comment)."""
    p = []
    with open(fn) as f:
        for line in f:
            line = line.split("#")[0].strip()
            if line:
                p.append(float(line.split()[0]))
    p = np.array(p)
    if p.size == 0 or np.any(p <= 0):
        raise SystemExit("mesh file must contain positive momenta")
    return p


def load_ppnn(lam, ppset, fn=None):
    """The 1S0 contact constants of pp and nn for the cutoff lam and the set ppset (ppnn_lecs.json)."""
    fn = os.path.join(HERE, "ppnn_lecs.json") if fn is None else fn
    with open(fn) as f:
        d = json.load(f)
    s = d[str(lam)][ppset]
    return {"pp": (s["Ct_pp"], s["C_ppnn"]), "nn": (s["Ct_nn"], s["C_ppnn"])}, s


def write_vnn(fn, p, blocks):
    """Writes the potential file: mesh, number of blocks, and each block as header (7 integers) and matrix."""
    with open(fn, "wb") as f:
        f.write(struct.pack("<i", p.size))
        f.write(np.asarray(p, dtype="<f8").tobytes())
        f.write(struct.pack("<i", len(blocks)))
        for hdr, V in blocks:
            f.write(struct.pack("<7i", *hdr))
            f.write(np.asarray(V, dtype="<f8").tobytes(order="F"))


def main():
    """Command line: computes the np, pp and nn blocks on the mesh and writes the potential file."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--lambda", dest="lam", type=int, required=True, choices=(450, 500))
    ap.add_argument("--out", required=True)
    ap.add_argument("--ppset", default="default", choices=("default", "lo", "hi"))
    ap.add_argument("--jmax", type=int, default=6)
    ap.add_argument("--n-ang", type=int, default=96, help="Gauss-Legendre points of the angular (q) integration")
    ap.add_argument("--n-spl", type=int, default=12000, help="spline points of the long-range functions (0: none)")
    ap.add_argument("--lecfile", default=None, help="json file with the pp/nn 1S0 constants")
    ap.add_argument("--ct-nn", type=float, default=None,
                    help="override of Ct_1S0^nn (10^4 GeV^-2); default: value of the set, fitted to a_nn = -18.90 fm")
    a = ap.parse_args()

    t0 = time.time()
    p = read_mesh(a.mesh)
    iso, info = load_ppnn(a.lam, a.ppset, a.lecfile)
    if a.ct_nn is not None:
        iso["nn"] = (a.ct_nn, iso["nn"][1])
    print("make_vnn.py  %s" % time.strftime("%Y-%m-%d %H:%M:%S"))
    print("command: " + " ".join(sys.argv))
    print("mesh %s: %d points, %.6e .. %.6f fm^-1" % (a.mesh, p.size, p.min(), p.max()))
    print("Lambda = %d MeV, N4LO+; hbar c = %.3f MeV fm, m_N = %.3f MeV" % (a.lam, HBARC, MN))
    print("1S0 constants (10^4 GeV^-2, 10^4 GeV^-4), set '%s' (refitted, not the authors' values):" % a.ppset)
    print("   pp: Ct = %.8f  C = %.8f     nn: Ct = %.8f  C = %.8f" % (iso["pp"] + iso["nn"]))
    S = SMS(a.lam, iso1s0=iso, n_ang=a.n_ang, n_spl=a.n_spl)
    print("   np: Ct = %.8f  C = %.8f     D (all) = %.8f" % (S.lecs["Ct_1S0"], S.lecs["C_1S0"], S.lecs["D_1S0"]))
    M = S.moments(p * S.hbarc * 1e-3)
    blocks = []
    worst_asym = 0.0
    print("%-4s %-10s %2s %2s %2s %3s %5s %3s %3s  %12s %12s %10s" % ("#", "block", "j", "s", "t", "mt", "ncoup", "l1", "l2",
                                                                    "min V", "max V", "asym"))
    for blk in channel_list(a.jmax):
        j, s, t, ncoup, l1, l2 = blk
        for mt in ((0,) if t == 0 else (-1, 0, 1)):
            V = S.block(blk, mt, p, M=M)
            asym = np.max(np.abs(V - V.T)) / max(np.max(np.abs(V)), 1e-300)
            worst_asym = max(worst_asym, asym)
            V = 0.5 * (V + V.T)
            assert np.all(np.isfinite(V))
            blocks.append(((j, s, t, mt, ncoup, l1, l2), V))
            print("%-4d %-10s %2d %2d %2d %3d %5d %3d %3d  %12.5e %12.5e %10.1e" % (
                len(blocks), block_name(*blk) + " " + MT_NAME[mt], j, s, t, mt, ncoup, l1, l2, V.min(), V.max(), asym))
    write_vnn(a.out, p, blocks)
    print("largest relative asymmetry max|V - V^T|/max|V| before symmetrisation: %.1e" % worst_asym)
    print("wrote %s: %d blocks, %d bytes, %.1f s" % (a.out, len(blocks), os.path.getsize(a.out), time.time() - t0))


if __name__ == "__main__":
    main()
