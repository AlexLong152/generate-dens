"""Pair density of phi3_dens (OUT_rhoq_n2.bin, qmom = .true.) at one momentum transfer q -> reduced-density file in
   the layout of ../hobasis (rd_read of src/rdens.f90), read by rho2_table (load).
   rhoq_to_rd.py RHOQ_N2 Q(fm^-1) ENERGY(MeV) ANGLE(deg) Z N OUT [JD [QDIR]]
   Q: the momentum transfer of the kinematics (the q stored in the dump of the downloaded file).  JD: largest pair j
   written (default 5).
   QDIR: +1 (default) or -1. -1 reverses the direction of q, i.e. multiplies each block by (-1)^L
   (Y_L(-q^) = (-1)^L Y_L(q^)). The downloaded 6Li two-body files (NCSM) take q opposite to the 3He/4He files,
   which rho2_table follows: use -1 for 6Li. Found from the entries with l12 + l12' odd (all s12' != s12),
   sign -0.975 without it, +0.975 with it; no other entry changes.
   Isospin: iso = (2 T_s, 2T, 2T) with T_s the isospin of the A-2 spectators and T that of the nucleus."""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from read_rhoq import read_rhoq, evaluate

fin, q, energy, angle, Z, N, fout = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), \
    int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
jd = int(sys.argv[8]) if len(sys.argv) > 8 else 5
qdir = int(sys.argv[9]) if len(sys.argv) > 9 else 1
assert qdir in (1, -1)
r = read_rhoq(fin)
assert r["n"] == 2
nq = r["ntot"]


def states(ch):
    """(n, l, s) of the pair states of the channel ch = (2J, parity, 2T, d) of level 2, in the order of jtower."""
    twoJ, par, twoT, d = ch
    J = twoJ // 2
    out = []
    for NN in range(nq + 1):
        if NN % 2 != par:
            continue
        for l in range(max(0, J - 1), min(J + 1, NN) + 1):
            if l % 2 != par:
                continue
            for s in (0, 1):
                if not abs(l - s) <= J <= l + s:
                    continue
                if (l + s + twoT // 2) % 2 == 0:
                    continue
                out.append(((NN - l) // 2, l, s))
    assert len(out) == d
    return out


def rows(j, s, par):
    """(n, l) of the class (j, s, parity) in the order of the module rdens: l ascending, then n."""
    return [(n, l) for l in range(abs(j - s), j + s + 1) if l % 2 == par for n in range(0, (nq - l) // 2 + 1)]


iso = sorted({(k[5], r["twoT"], r["twoT"]) for k in r["blocks"]})
blocks = []
lmx = 0
for key in sorted(r["blocks"]):
    cb, ck, K, L, k, ts = key
    chb, chk = r["chans"][cb - 1], r["chans"][ck - 1]
    jp, j = chb[0] // 2, chk[0] // 2
    if jp > jd or j > jd:
        continue
    m = evaluate(r, key, q) * (qdir ** L)
    sb, sk = states(chb), states(chk)
    # a channel (J, par, T) of level 2 is one class (j, s, par, t) of the module rdens: s fixed by J, par, T
    sp, s = sb[0][2], sk[0][2]
    assert all(x[2] == sp for x in sb) and all(x[2] == s for x in sk)
    ib = {(n, l): i for i, (n, l, _) in enumerate(sb)}
    ik = {(n, l): i for i, (n, l, _) in enumerate(sk)}
    rb, rk = rows(jp, sp, chb[1]), rows(j, s, chk[1])
    x = np.array([[m[ib[a], ik[c]] for c in rk] for a in rb])
    blocks.append(((jp, sp, chb[1], chb[2] // 2, j, s, chk[1], chk[2] // 2, K, L, k, iso.index((ts, r["twoT"], r["twoT"])) + 1), x))
    lmx = max(lmx, L)
lmx = max(lmx, 2 * jd + r["twoJ"])          # largest multipole L
with open(fout, "wb") as f:
    np.array([2, Z, N, r["twoJ"], r["twoMT"], jd, nq, len(blocks), len(iso), lmx], "<i4").tofile(f)
    np.array([energy, angle, q, r["b"]], "<f8").tofile(f)
    np.array(iso, "<i4").tofile(f)                       # iso(3, niso) in Fortran order = rows of (2tc, 2T', 2T)
    for lab, x in blocks:
        np.array(list(lab) + list(x.shape), "<i4").tofile(f)
        x.T.astype("<f8").tofile(f)                    # Fortran order
print(f"{fout}: q = {q} fm^-1 (direction {qdir:+d}), {len(blocks)} blocks (j <= {jd}), {len(iso)} isospin combinations {iso}, nq = {nq}, L <= {lmx}")
