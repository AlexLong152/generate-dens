"""Pair density at momentum transfer q: OUT_rhoq_n2.bin of nucl_rho against a file of ../he4/rho2_ind (rd_write)
   for the same state.   compare_rho2q.py RHOQ_N2 RHO2_IND_FILE"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from read_rhoq import read_rhoq, evaluate

mine = read_rhoq(sys.argv[1])
f = open(sys.argv[2], "rb")
h = np.fromfile(f, "<i4", 10); energy, angle, q, b = np.fromfile(f, "<f8", 4)
niso, nq = int(h[8]), int(h[6])
iso = np.fromfile(f, "<i4", 3 * niso).reshape(niso, 3)
theirs = {}
for _ in range(int(h[7])):
    lab = [int(x) for x in np.fromfile(f, "<i4", 14)]
    m = np.fromfile(f, "<f8", lab[12] * lab[13]).reshape(lab[13], lab[12]).T
    theirs[tuple(lab[:12])] = m
print(f"q = {q:.7f} fm^-1, b = {b:.6f} (mine {mine['b']:.6f}); blocks: theirs {len(theirs)}, mine {len(mine['blocks'])}")


def states(ch):                       # (n, l, s) of my level-2 channel, order of jtower
    twoJ, par, twoT, d = ch; J = twoJ // 2; out = []
    for N in range(mine["ntot"] + 1):
        if N % 2 != par: continue
        for l in range(max(0, J - 1), min(J + 1, N) + 1):
            if l % 2 != par: continue
            for s in (0, 1):
                if not abs(l - s) <= J <= l + s: continue
                if (l + s + twoT // 2) % 2 == 0: continue
                out.append(((N - l) // 2, l, s))
    assert len(out) == d
    return out


def rows(j, s, par, nqq):             # their order: l ascending, then n
    return [(n, l) for l in range(abs(j - s), j + s + 1) if l % 2 == par for n in range(0, (nqq - l) // 2 + 1)]


dmax = vmax = 0.0; nfound = nmiss = 0
for key, m in theirs.items():
    jp, sp, pp, tp, j, s, p, t, K, L, k, ii = key
    tc = iso[ii - 1][0]
    cb = [i for i, c in enumerate(mine["chans"]) if c[:3] == (2 * jp, pp, 2 * tp)]
    ck = [i for i, c in enumerate(mine["chans"]) if c[:3] == (2 * j, p, 2 * t)]
    mk = (cb[0] + 1, ck[0] + 1, K, L, k, tc) if cb and ck else None
    vmax = max(vmax, np.abs(m).max())
    if mk not in mine["blocks"]:
        nmiss += 1; dmax = max(dmax, np.abs(m).max()); continue
    nfound += 1
    r = evaluate(mine, mk, q)
    sb = {(n, l): i for i, (n, l, ss) in enumerate(states(mine["chans"][cb[0]])) if ss == sp}
    sk = {(n, l): i for i, (n, l, ss) in enumerate(states(mine["chans"][ck[0]])) if ss == s}
    rb, rk = rows(jp, sp, pp, nq), rows(j, s, p, nq)
    x = np.zeros_like(m)
    for a, nl1 in enumerate(rb):
        for c, nl2 in enumerate(rk):
            if nl1 in sb and nl2 in sk: x[a, c] = r[sb[nl1], sk[nl2]]
    dmax = max(dmax, np.abs(x - m).max())
print(f"blocks compared {nfound}, of theirs not in mine {nmiss}; largest |mine - theirs| = {dmax:.2e} (largest entry {vmax:.3e})")
