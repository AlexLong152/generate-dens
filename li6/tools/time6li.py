"""6Li, n = 3: sizes of the files to keep and operation counts of the steps (exact state counts)."""
import sys, time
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


def human(nbytes):
    for u in ("B", "kB", "MB", "GB", "TB", "PB"):
        if nbytes < 1000:
            return f"{nbytes:.3g} {u}"
        nbytes /= 1000
    return f"{nbytes:.3g} EB"


def hms(s):
    if s < 90:
        return f"{s:.0f} s"
    if s < 5400:
        return f"{s / 60:.0f} min"
    if s < 2 * 86400:
        return f"{s / 3600:.1f} h"
    return f"{s / 86400:.1f} d"


N3FULL, NP = 36, 22
d3 = jt_dims(3, N3FULL)
d4 = jt_dims(4, 14)
d5 = jt_dims(5, 14)
d6 = jt_dims(6, 14)

# ---- machine: dense symmetric eigenproblem and matrix product
rng = np.random.default_rng(1)
n = 3000
a = rng.standard_normal((n, n)); a = a + a.T
t0 = time.time(); np.linalg.eigh(a); t_eigh = time.time() - t0
b = rng.standard_normal((4000, 4000))
t0 = time.time(); b @ b; t_mm = time.time() - t0
c_eigh = t_eigh / n**3                       # seconds per D^3 for eigh with vectors
gflops = 2 * 4000**3 / t_mm / 1e9
print(f"machine: eigh(3000) {t_eigh:.1f} s = {c_eigh:.2e} s per D^3; matrix product {gflops:.0f} Gflop/s")

full, nmin = {}, {}
for (nq, j, t), v in d3.items():
    key = (j, nq % 2, t)
    full[key] = full.get(key, 0) + v
    nmin[key] = min(nmin.get(key, 99), nq)


def n_I(ja2, js2, lam):
    lo, hi = abs(ja2 - js2) // 2, (ja2 + js2) // 2
    return sum(1 for I in range(lo, hi + 1) if abs(I - lam) <= 1 <= I + lam)


def npw(J2, par, T2, j12max, l3max):
    """three-nucleon partial waves (l12 s12 j12 t12)(l3 j3) of a channel"""
    m = 0
    for l12 in range(0, j12max + 2):
        for s12 in (0, 1):
            for j12 in range(abs(l12 - s12), l12 + s12 + 1):
                if j12 > j12max:
                    continue
                for t12 in (0, 1):
                    if (l12 + s12 + t12) % 2 == 0 or (T2 == 3 and t12 == 0):
                        continue
                    for l3 in range(l3max + 1):
                        if (l12 + l3) % 2 != par:
                            continue
                        for j3 in (2 * l3 - 1, 2 * l3 + 1):
                            if j3 >= 0 and abs(2 * j12 - j3) <= J2 <= 2 * j12 + j3:
                                m += 1
    return m


def ablock(dprev, N, J2, T2):
    """dimension of [A-1 antisymmetric] x [nucleon] coupled to (N, J, T)"""
    D = 0
    for (n1, j1, t1), v in dprev.items():
        if n1 > N or abs(t1 - T2) != 1:
            continue
        for l in range((N - n1) % 2, N - n1 + 1, 2):
            for j in (2 * l - 1, 2 * l + 1):
                if j >= 0 and abs(j1 - j) <= J2 <= j1 + j:
                    D += v
    return D


for (j12max, l3max) in ((2, 2), (2, 4)):
    print(f"\npartial waves of the active triple: j12 <= {j12max}, l3 <= {l3max}; mesh {NP} x {NP}; active space N <= {N3FULL}")
    print(f"{'Nmax':>4} {'Phi_3':>8} {'W (basis on mesh)':>18} {'Phi_3 back on mesh':>19} {'flops W':>9} {'flops W.Phi_3':>14}")
    for nmax in (6, 8, 10, 12):
        ntot = nmax + 2
        by_n = {}
        for (nq, j, t), v in d3.items():
            if nq <= ntot:
                by_n.setdefault(nq, []).append((j, t, v))
        nphi = 0
        for na in range(ntot + 1):
            for ns in range(ntot + 1 - na):
                for nl in range(ntot + 1 - na - ns):
                    if (na + ns + nl) % 2 or na + ns + nl < 2:
                        continue
                    for (ja, ta, va) in by_n.get(na, []):
                        for (js, ts, vs) in by_n.get(ns, []):
                            if ts == ta:
                                nphi += va * vs * sum(n_I(ja, js, lam) for lam in range(nl % 2, nl + 1, 2))
        wbytes = mesh = fl_w = fl_wphi = 0
        for (ja, pa, ta), nf in full.items():
            if nmin[(ja, pa, ta)] > ntot:
                continue
            p = npw(ja, pa, ta, j12max, l3max)
            if p == 0:
                continue
            low = sum(v for (nq, j, t), v in d3.items() if nq <= ntot and (j, nq % 2, t) == (ja, pa, ta))
            ncf = 0
            for ns in range(ntot + 1):
                for nl in range(ntot + 1 - ns):
                    if (ns + nl) % 2 != pa or ns + nl + nmin[(ja, pa, ta)] > ntot:
                        continue
                    for (js, ts, vs) in by_n.get(ns, []):
                        if ts == ta:
                            ncf += vs * sum(n_I(ja, js, lam) for lam in range(nl % 2, nl + 1, 2))
            rows = p * NP * NP
            wbytes += 8 * rows * low
            mesh += 8 * rows * ncf
            nfull = nf if ja <= 9 else low
            fl_w += 2 * rows * nfull * low + 6 * NP * NP * nfull * nfull
            fl_wphi += 2 * rows * low * ncf
        print(f"{nmax:>4} {human(8 * nphi):>8} {human(wbytes):>18} {human(mesh):>19} {fl_w:>9.1e} {fl_wphi:>14.1e}"
              f"   -> {hms(fl_w / gflops / 1e9)}, {hms(fl_wphi / gflops / 1e9)}")

print("\nparentage tables: blocks [A-1 antisymmetric] x [nucleon], largest block D and sum of D^3")
print(f"{'Nmax':>4} {'A=4 (T=0,1)':>22} {'A=5 (T=1/2)':>22} {'A=6 (J=1,T=0)':>22} {'time, 3 x eigh':>15} {'largest D^2':>12}")
for nmax in (6, 8, 10, 12):
    ntot = nmax + 2
    res, tsum, dbig = [], 0.0, 0
    for A, dprev, js, ts in ((4, d3, range(0, 2 * ntot + 5, 2), (0, 2)), (5, d4, range(1, 2 * ntot + 6, 2), (1,)), (6, d5, (2,), (0,))):
        dmax = s3 = 0
        for N in range(ntot + 1):
            if A == 6 and N % 2:
                continue
            for J2 in js:
                for T2 in ts:
                    D = ablock(dprev, N, J2, T2)
                    dmax = max(dmax, D); s3 += D**3
        res.append(f"{dmax:>9} {s3:>10.2e}")
        tsum += 3 * c_eigh * s3
        dbig = max(dbig, dmax)
    print(f"{nmax:>4} {res[0]:>22} {res[1]:>22} {res[2]:>22} {hms(tsum):>15} {human(8 * dbig * dbig):>12}")

print("\nthree-nucleon evolution, T3 = 3/2, N cut of the T3 = 1/2 production set (4.0e-10 s per D^3 per step, 60 steps)")
cuts = {(1, 0): 36, (1, 1): 33, (3, 1): 27, (3, 0): 26, (5, 0): 26, (5, 1): 25, (7, 1): 25, (7, 0): 24, (9, 0): 24, (9, 1): 23}
tt = 0.0
for (j, p), ncut in cuts.items():
    D = sum(v for (nq, jj, t), v in d3.items() if nq <= ncut and (jj, nq % 2, t) == (j, p, 3))
    tt += 4.0e-10 * D**3 * 60
    print(f"  J = {j}/2{'+-'[p]}, N <= {ncut}: dimension {D}")
print(f"  total {hms(tt)}")
