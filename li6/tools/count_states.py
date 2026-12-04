"""Exact number of antisymmetric internal oscillator states of K nucleons per (N, 2J, 2T): Slater determinants
(generating function over single-particle states) minus the centre-of-mass excitations.

  count_states.py FILE      compares with the list of tower_test (lines: level N 2J 2T dim)
"""
import sys
from math import comb
import numpy as np


def lab_counts(K, nmax):
    moff = 2 * nmax + K
    cnt = [np.zeros((nmax + 1, 2 * moff + 1, 2 * K + 1), dtype=np.int64) for _ in range(K + 1)]
    cnt[0][0, moff, K] = 1
    groups = {}
    for e in range(nmax + 1):
        for l in range(e % 2, e + 1, 2):
            for twoj in (2 * l - 1, 2 * l + 1):
                if twoj < 0:
                    continue
                for twom in range(-twoj, twoj + 1, 2):
                    for twomt in (-1, 1):
                        groups[(e, twom, twomt)] = groups.get((e, twom, twomt), 0) + 1
    for (e, twom, twomt), g in groups.items():
        for k in range(K, 0, -1):
            for c in range(1, min(k, g) + 1):
                dn, dm, dt = c * e, c * twom, c * twomt
                if dn > nmax:
                    break
                src, dst = cnt[k - c], cnt[k]
                n0 = nmax + 1 - dn
                ms = slice(max(0, -dm), src.shape[1] - max(0, dm))
                md = slice(max(0, dm), src.shape[1] - max(0, -dm))
                ts = slice(max(0, -dt), src.shape[2] - max(0, dt))
                td = slice(max(0, dt), src.shape[2] - max(0, -dt))
                dst[dn:, md, td] += comb(g, c) * src[:n0, ms, ts]
    return cnt[K], moff


def internal(lab):
    nmax = lab.shape[0] - 1
    d = np.zeros_like(lab)
    for n in range(nmax + 1):
        acc = lab[n].copy()
        for ncm in range(1, n + 1):
            for L in range(ncm % 2, ncm + 1, 2):
                for ml in range(-L, L + 1):
                    s = 2 * ml
                    src = d[n - ncm]
                    ms = slice(max(0, -s), src.shape[0] - max(0, s))
                    md = slice(max(0, s), src.shape[0] - max(0, -s))
                    acc[md] -= src[ms]
        d[n] = acc
    return d


def jt_dims(K, nmax):
    lab, moff = lab_counts(K, nmax)
    dint = internal(lab)
    out = {}

    def D(n, m2, t2):
        i, j = m2 + moff, t2 + K
        if i >= dint.shape[1] or j >= dint.shape[2]:
            return 0
        return int(dint[n, i, j])
    for n in range(nmax + 1):
        for j2 in range(K % 2, 2 * n + K + 1, 2):
            for t2 in range(K % 2, K + 1, 2):
                v = D(n, j2, t2) - D(n, j2 + 2, t2) - D(n, j2, t2 + 2) + D(n, j2 + 2, t2 + 2)
                if v:
                    out[(n, j2, t2)] = v
    return out


if __name__ == "__main__":
    got = {}
    for line in open(sys.argv[1]):
        lev, n, j2, t2, d = map(int, line.split())
        got.setdefault(lev, {})[(n, j2, t2)] = d
    for lev in sorted(got):
        nmax = max(k[0] for k in got[lev])
        ts = sorted({k[2] for k in got[lev]})
        chans = sorted({(k[1], k[0] % 2, k[2]) for k in got[lev]})
        exact = jt_dims(lev, nmax)
        if lev == max(got) and lev >= 4:      # top level: only the channels listed
            exact = {k: v for k, v in exact.items() if (k[1], k[0] % 2, k[2]) in chans}
        else:
            exact = {k: v for k, v in exact.items() if k[2] in ts}
        bad = [(k, got[lev].get(k, 0), exact.get(k, 0)) for k in sorted(set(got[lev]) | set(exact))
               if got[lev].get(k, 0) != exact.get(k, 0)]
        print(f"level {lev}: N <= {nmax}, 2T in {ts}: {sum(got[lev].values())} states, exact {sum(exact.values())}, "
              f"{len(got[lev])} blocks, {len(bad)} differ")
        for b in bad[:8]:
            print("   (N, 2J, 2T), found, exact:", b)
