"""Sizes of Phi_3 and rho_3 for 6Li (J=1, T=0) in an oscillator cluster basis: exact state counts.

Antisymmetric A-nucleon states with the centre of mass removed are counted from Slater determinants
(generating function over single-particle states) minus the centre-of-mass excitations.
"""
import sys
from math import comb
import numpy as np


def lab_counts(K, nmax):
    """cnt[N, 2M+Moff, 2MT+K]: number of K-nucleon Slater determinants with N quanta."""
    moff = 2 * nmax + K
    cnt = [np.zeros((nmax + 1, 2 * moff + 1, 2 * K + 1), dtype=object if False else np.int64) for _ in range(K + 1)]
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
                src = cnt[k - c]
                dst = cnt[k]
                n0 = nmax + 1 - dn
                ms = slice(max(0, -dm), src.shape[1] - max(0, dm))
                md = slice(max(0, dm), src.shape[1] - max(0, -dm))
                ts = slice(max(0, -dt), src.shape[2] - max(0, dt))
                td = slice(max(0, dt), src.shape[2] - max(0, -dt))
                dst[dn:, md, td] += comb(g, c) * src[:n0, ms, ts]
    return cnt[K], moff


def internal(lab, moff):
    """Remove the centre-of-mass excitations (N_cm quanta, L = N_cm, N_cm-2, ...)."""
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


def jt_dims(dint, moff, K):
    """dims[(N, 2J, 2T)] of the internal antisymmetric states."""
    out = {}
    nmax = dint.shape[0] - 1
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


N3FULL = int(sys.argv[1]) if len(sys.argv) > 1 else 36
NT_MAX = 14

lab3, m3 = lab_counts(3, N3FULL)
d3 = jt_dims(internal(lab3, m3), m3, 3)
lab6, m6 = lab_counts(6, NT_MAX)
int6 = internal(lab6, m6)
d6 = jt_dims(int6, m6, 6)

print("checks")
print("  3N, N=0:", {k: v for k, v in d3.items() if k[0] == 0}, " expected {(0,1,1): 1}")
print("  3N, N=1:", {k: v for k, v in d3.items() if k[0] == 1}, " expected J=1/2,3/2,5/2 T=1/2: 2,2,1; T=3/2: 1,1")
print("  6Li, N=2, J=1, T=0:", d6.get((2, 2, 0)), " expected 3")
for nm in (2, 4, 6, 8, 10, 12):
    tot = sum(int(lab6[n, m6, 6]) for n in range(2, nm + 3, 2))
    print(f"  6Li m-scheme dimension (M=0, MT=0), Nmax={nm}: {tot}")

print("\nthree-nucleon antisymmetric states, all J, T")
for nt in (8, 10, 12, 14):
    print(f"  N <= {nt}: {sum(v for (n, j, t), v in d3.items() if n <= nt)}")

# channel tables of the three-nucleon states
def chan_low(nt):
    """{(2J, parity, 2T): number of states with N <= nt}"""
    c = {}
    for (n, j, t), v in d3.items():
        if n <= nt:
            c[(j, n % 2, t)] = c.get((j, n % 2, t), 0) + v
    return c

def n_I(ja2, js2, lam):
    lo, hi = abs(ja2 - js2) // 2, (ja2 + js2) // 2
    return sum(1 for I in range(lo, hi + 1) if abs(I - lam) <= 1 <= I + lam)

print("\n6Li, J=1, T=0, internal quanta N_tot = 2 + Nmax")
print(f"{'Nmax':>4} {'antisym. dim':>13} {'Phi_3 numbers':>14} {'Phi_3':>9} {'rho_3 numbers':>14} {'rho_3 low':>10} "
      f"{'Phi_3 back':>11} {'rho_3 back':>11}")
for nmax in (6, 8, 10, 12):
    ntot = nmax + 2
    dim6 = sum(d6.get((n, 2, 0), 0) for n in range(2, ntot + 1, 2))
    # Phi_3: [active triple] x [spectator triple] x relative motion, coupled to J = 1, T = 0
    by_n = {}
    for (n, j, t), v in d3.items():
        if n <= ntot:
            by_n.setdefault(n, []).append((j, t, v))
    nphi = 0
    cfg = {}                                   # (2Ja, parity_a, 2Ta, Na_max) -> spectator x relative configurations
    for na in range(ntot + 1):
        for ns in range(ntot + 1 - na):
            for nl in range(ntot + 1 - na - ns):
                if (na + ns + nl) % 2 or na + ns + nl < 2:
                    continue
                for (ja, ta, va) in by_n.get(na, []):
                    for (js, ts, vs) in by_n.get(ns, []):
                        if ts != ta:
                            continue
                        w = sum(n_I(ja, js, lam) for lam in range(nl % 2, nl + 1, 2))
                        nphi += va * vs * w
    # back-transformed Phi_3: the active triple in the full space N <= N3FULL (channels J <= 9/2), every
    # spectator x relative configuration that occurs with the channel
    nback = 0
    full = {}
    for (n, j, t), v in d3.items():
        full[(j, n % 2, t)] = full.get((j, n % 2, t), 0) + v
    nmin = {}
    for (n, j, t), v in d3.items():
        key = (j, n % 2, t)
        nmin[key] = min(nmin.get(key, 99), n)
    for (ja, pa, ta), nf in full.items():
        if ja > 9 or nmin[(ja, pa, ta)] > ntot:
            continue
        ncf = 0
        for ns in range(ntot + 1):
            for nl in range(ntot + 1 - ns):
                if (ns + nl) % 2 != pa or ns + nl + nmin[(ja, pa, ta)] > ntot:
                    continue
                for (js, ts, vs) in by_n.get(ns, []):
                    if ts != ta:
                        continue
                    ncf += vs * sum(n_I(ja, js, lam) for lam in range(nl % 2, nl + 1, 2))
        nback += nf * ncf
    # rho_3, reduced densities R^{K L k}(a', a): k = 0, 1, 2 (J = 1), same T_a, parity of L from the two states
    def nrho(ch):
        tot = 0
        for (j1, p1, t1), n1 in ch.items():
            for (j2, p2, t2), n2 in ch.items():
                if t1 != t2:
                    continue
                m = 0
                for K in range(abs(j1 - j2) // 2, (j1 + j2) // 2 + 1):
                    for k in range(3):
                        m += sum(1 for L in range(abs(K - k), K + k + 1) if L % 2 == (p1 + p2) % 2)
                tot += n1 * n2 * m
        return tot
    low = chan_low(ntot)
    nr_low = nrho(low)
    back = {k: (full[k] if k[0] <= 9 else v) for k, v in low.items()}
    nr_back = nrho(back)
    print(f"{nmax:>4} {dim6:>13} {nphi:>14.3e} {human(8 * nphi):>9} {nr_low:>14.3e} {human(8 * nr_low):>10} "
          f"{human(8 * nback):>11} {human(8 * nr_back):>11}")

print(f"\nfull three-nucleon space N <= {N3FULL}: states per channel (2J, parity, 2T), J <= 9/2")
for key in sorted(k for k in full if k[0] <= 9):
    print(f"  {key}: {full[key]}")

# momentum-space layout of the existing files: (alpha_3 with m_3, p_2, p_3)^2 for every (M', M), complex
print("\nmomentum-space layout, 22 x 22 momentum points, 9 (M', M), complex double")
for j12max, l3max in ((1, 2), (2, 2), (2, 4)):
    nal = {1: 0, 3: 0}                      # by 2|m_T|: channels (with m_3) that have this projection
    for l12 in range(0, j12max + 2):
        for s12 in (0, 1):
            for j12 in range(abs(l12 - s12), l12 + s12 + 1):
                if j12 > j12max:
                    continue
                for t12 in (0, 1):
                    if (l12 + s12 + t12) % 2 == 0:
                        continue
                    for l3 in range(l3max + 1):
                        for j3x2 in (2 * l3 - 1, 2 * l3 + 1):
                            if j3x2 < 0:
                                continue
                            for J2 in range(abs(2 * j12 - j3x2), 2 * j12 + j3x2 + 1, 2):
                                for T2 in ((1,) if t12 == 0 else (1, 3)):
                                    nal[1] += J2 + 1
                                    if T2 == 3:
                                        nal[3] += J2 + 1
    ent = sum(2 * (n * 22 * 22) ** 2 * 9 for n in nal.values())
    print(f"  j12 <= {j12max}, l3 <= {l3max}: {nal[1]} channels with m_3 (|m_T| = 1/2), {nal[3]} (3/2): {human(16 * ent)}")
