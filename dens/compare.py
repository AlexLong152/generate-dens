"""Compare the densities written by he3dens (output/*.bin) with the downloaded one- and two-nucleon density files.

  python compare.py DENSFILE ONEBODYFILE TWOBODYFILE [--label TEXT]

The orientation of the stored arrays (which index is the outgoing state) and possible sign conventions
((-1)^(l+l'), i.e. the direction of q; (-1)^((l-l')/2), i.e. factors i^l in the basis) are not assumed: all
variants are tried and the residuals of each are printed.  Read-only on the density folder.
"""
import argparse
import itertools
import numpy as np


def read_dens(fn):
    """Reads a density file of this folder (output/*.bin): kinematics, mesh, channels, densities."""
    with open(fn, 'rb') as f:
        twoMT, npp, na2, nc2, jdens, has2 = np.fromfile(f, '<i4', 6)
        om, th = np.fromfile(f, '<f8', 2)
        qv = np.fromfile(f, '<f8', 3)
        pg = np.fromfile(f, '<f8', npp)
        wpg = np.fromfile(f, '<f8', npp)
        c2 = np.fromfile(f, '<i4', 4 * nc2).reshape(4, nc2)          # l, s, j, t
        a2 = np.fromfile(f, '<i4', 3 * na2).reshape(3, na2)          # pair channel (1-based), 2 m12, 2 mt12
        r1 = np.fromfile(f, '<c16', 32).reshape((2, 2, 2, 2, 2), order='F')    # (ms3', ms3, mt3, M', M); index 0 = +1/2
        r1k = np.fromfile(f, '<c16', 96).reshape((3, 2, 2, 2, 2, 2), order='F')  # (kappa = -1, 0, 1; ms3', ms3, mt3, M', M)
        r2 = None
        if has2:
            n = na2 * npp
            r2 = np.fromfile(f, '<f8', n * n * 4).reshape((n, n, 2, 2), order='F')   # (row', row, M', M)
    return dict(twoMT=int(twoMT), np=int(npp), na2=int(na2), jdens=int(jdens), om=om, th=th, qv=qv, pg=pg, wpg=wpg,
                c2=c2, a2=a2, r1=r1, r1k=r1k, r2=r2)


def read1N(fn):
    """Reads a downloaded one-nucleon density file (namelists book1Ndim and book1Ndata)."""
    import f90nml
    nml = f90nml.read(fn)
    n = nml['book1ndim']['maxrho1bindex']
    ix = np.array(nml['book1ndata']['rho1bindx']).reshape(n, 8)
    with open(fn) as f:
        lines = f.read().splitlines()
    i = next(k for k, x in enumerate(lines) if 'book1ndata' in x.lower())
    j = next(k for k in range(i, len(lines)) if lines[k].strip().endswith('/'))
    tok = np.array(' '.join(lines[j + 1:]).split(), dtype=float)
    return ix, tok[4:], tok[:4]


def idx(two):
    """Array index of twice a spin or isospin projection: 0 for +1, 1 for -1."""
    return (1 - two) // 2


def compare_1N(d, fn, verbose=True):
    """Entry-by-entry comparison with a one-nucleon file.  File columns: 2ms, 2mt, 2M, 2ms', 2mt', 2M', kappa, K."""
    ix, rho, kin = read1N(fn)
    r1, r1k = d['r1'], d['r1k']

    def ours(ms, mt, M, msp, Mp, kap, K, swap):
        """Our one-nucleon density for the quantum numbers of an entry of the file; swap exchanges the two states."""
        a = (msp, ms, Mp, M) if not swap else (ms, msp, M, Mp)
        if K == 0:
            return r1[idx(a[0]), idx(a[1]), idx(mt), idx(a[2]), idx(a[3])]
        return r1k[kap + 1, idx(a[0]), idx(a[1]), idx(mt), idx(a[2]), idx(a[3])]

    res = {}
    for swap in (False, True):
        for K in (0, 1):
            dv = [abs(ours(ms, mt, M, msp, Mp, kap, K, swap) - v) for (ms, mt, M, msp, mtp, Mp, kap, KK), v in zip(ix, rho) if KK == K and mt == mtp]
            res[(swap, K)] = max(dv) if dv else 0.0
    swap = res[(True, 0)] + res[(True, 1)] < res[(False, 0)] + res[(False, 1)]
    big = {K: max(abs(v) for row, v in zip(ix, rho) if row[7] == K) for K in (0, 1)}
    imag = max(abs(ours(ms, mt, M, msp, Mp, kap, K, swap).imag) for (ms, mt, M, msp, mtp, Mp, kap, K) in ix if mt == mtp)

    def sel(mtv):
        """Form factor f1b of the file for the isospin projection mtv / 2: sum of the diagonal entries with K = 0 over 2J + 1."""
        return sum(v for (ms, mt, M, msp, mtp, Mp, kap, K), v in zip(ix, rho)
                   if K == 0 and ms == msp and M == Mp and mt == mtp == mtv) / 2

    def osel(mtv):
        """The same sum of our density."""
        return sum(ours(ms, mt, M, msp, Mp, kap, K, swap).real for (ms, mt, M, msp, mtp, Mp, kap, K) in ix
                   if K == 0 and ms == msp and M == Mp and mt == mtp == mtv) / 2

    out = dict(dev0=res[(swap, 0)], dev1=res[(swap, 1)], big0=big[0], big1=big[1], imag=imag, f1bp=(sel(1), osel(1)), f1bn=(sel(-1), osel(-1)),
               swap=swap, other=(res[(not swap, 0)], res[(not swap, 1)]), kin=kin)
    if verbose:
        print(f'ONE-NUCLEON DENSITY  file: omega={kin[0]:.7f} fm^-1 theta={kin[1]:.6f} rad q={kin[2]:.7f};  '
              f'ours: omega={d["om"]:.7f} theta={d["th"]:.6f} q={np.linalg.norm(d["qv"]):.7f}')
        print(f'   primed columns of the file = {"incoming" if swap else "outgoing"} state '
              f'(other orientation: {out["other"][0]:.2e}, {out["other"][1]:.2e})')
        print(f'   K = 0: max |ours - file| = {out["dev0"]:.3e}  (largest entry {big[0]:.5f});   '
              f'K = 1: {out["dev1"]:.3e}  (largest entry {big[1]:.5f});   largest imaginary part of ours {imag:.1e}')
        print(f'   f1bp: file {out["f1bp"][0]:.7f}  ours {out["f1bp"][1]:.7f}   f1bn: file {out["f1bn"][0]:.7f}  ours {out["f1bn"][1]:.7f}')
        print("   largest entries:   K kappa 2M' 2M 2mt 2ms' 2ms       file         ours        difference")
        order = np.argsort(-np.abs(rho))
        shown = 0
        for i in order:
            ms, mt, M, msp, mtp, Mp, kap, K = ix[i]
            if mt != mtp:
                continue
            o = ours(ms, mt, M, msp, Mp, kap, K, swap)
            a = (msp, ms, Mp, M) if not swap else (ms, msp, M, Mp)
            print(f'      {K:3d} {kap:3d} {a[2]:3d} {a[3]:3d} {mt:3d} {a[0]:3d} {a[1]:3d}   {rho[i]:12.7f} {o.real:12.7f}   {o.real - rho[i]:10.2e}')
            shown += 1
            if shown >= 14:
                break
    return out


def compare_2N(d, fn):
    """Compares our two-nucleon density d with the downloaded HDF5 file fn and prints the deviations."""
    import hdf5plugin  # noqa: F401  (registers the ZFP filter when it is imported)
    import h5py
    with h5py.File(fn, 'r') as hf:
        g = hf[[k for k in hf.keys() if k.startswith('RHO')][0]]
        rho = g['RHO'][()]
        q = float(g['qval'][()])
        th = float(g['thetaval'][()])
        om = float(g['omval'][()])
        qn = hf['qn2Nchan'][()]
        ri = hf['rhoindx'][()]
        p = hf['p12p'][()]
        w = hf['p12w'][()]
    print(f'TWO-NUCLEON DENSITY  file: omega={om:.7f} fm^-1 theta={th:.6f} rad q={q:.7f};  mesh {len(p)} points')
    npp = d['np']
    if len(p) != npp or np.abs(p - d['pg']).max() > 1e-8:
        print(f'   p12 meshes differ (file {len(p)} points, ours {npp}; max difference '
              f'{np.abs(p[:min(npp, len(p))] - d["pg"][:min(npp, len(p))]).max():.2e}): no comparison')
        return None
    c2, a2, r2 = d['c2'], d['a2'], d['r2']
    key = {tuple(int(v) for v in x): a for a, x in enumerate(qn)}
    # our alpha_2 (per M) -> file channel index for 2M = +1, -1
    fch = np.zeros((d['na2'], 2), int)
    for ia in range(d['na2']):
        ic = a2[0, ia] - 1
        for iM, twoM in enumerate((1, -1)):
            fch[ia, iM] = key[(c2[0, ic], c2[1, ic], c2[2, ic], c2[3, ic], a2[2, ia] // 2, a2[1, ia] // 2, twoM)]
    lch = c2[0, a2[0] - 1]
    wt = p * p * w
    variants = {}
    for orient, sgnq, sgni in itertools.product(('rhoindx[a\',a], RHO[.,p\',p]', 'rhoindx[a\',a], RHO[.,p,p\']', 'rhoindx[a,a\'], RHO[.,p\',p]',
                                                 'rhoindx[a,a\'], RHO[.,p,p\']'), (1, -1), (1, -1)):
        variants[(orient, sgnq, sgni)] = [0.0, 0.0, 0]
    big = 0.0
    for iMp in range(2):
        for iM in range(2):
            for iap in range(d['na2']):
                for ia in range(d['na2']):
                    if a2[2, iap] != a2[2, ia]:
                        continue
                    ours = r2[iap * npp:(iap + 1) * npp, ia * npp:(ia + 1) * npp, iMp, iM]          # (p', p)
                    fa, fb = fch[iap, iMp], fch[ia, iM]
                    lp, l = int(lch[iap]), int(lch[ia])
                    for (orient, sgnq, sgni), acc in variants.items():
                        first_out = "a',a" in orient
                        k = ri[fa, fb] if first_out else ri[fb, fa]
                        if k == 0:
                            acc[0] = max(acc[0], np.abs(ours).max())
                            continue
                        x = rho[k - 1]
                        if "p,p'" in orient:
                            x = x.T
                        s = (1 if sgnq == 1 else (-1) ** (l + lp)) * (1 if sgni == 1 or (l - lp) % 2 else (-1) ** ((l - lp) // 2))
                        dv = np.abs(ours - s * x)
                        acc[0] = max(acc[0], dv.max())
                        acc[1] += float(np.einsum('ij,i,j->', dv**2, wt, wt))
                        acc[2] += 1
                    big = max(big, np.abs(ours).max())
    print(f'   largest element of ours {big:.4f};  variants (orientation of the file arrays, sign (-1)^(l+l\'), sign (-1)^((l-l\')/2)):')
    order = sorted(variants.items(), key=lambda kv: kv[1][0])
    for (orient, sgnq, sgni), acc in order:
        print(f'     {orient:30s} {"+" if sgnq == 1 else "(-1)^(l+l\')":12s} {"+" if sgni == 1 else "(-1)^((l-l\')/2)":17s}  '
              f'max |ours - file| = {acc[0]:.3e}   weighted rms = {np.sqrt(acc[1]):.3e}')
    (orient, sgnq, sgni), acc = order[0]
    # details for the best variant: deviation by pair of pair channels
    first_out = "a',a" in orient
    stats = {}
    for iMp in range(2):
        for iM in range(2):
            for iap in range(d['na2']):
                for ia in range(d['na2']):
                    if a2[2, iap] != a2[2, ia]:
                        continue
                    ours = r2[iap * npp:(iap + 1) * npp, ia * npp:(ia + 1) * npp, iMp, iM]
                    fa, fb = fch[iap, iMp], fch[ia, iM]
                    k = ri[fa, fb] if first_out else ri[fb, fa]
                    if k == 0:
                        continue
                    x = rho[k - 1]
                    if "p,p'" in orient:
                        x = x.T
                    lp, l = int(lch[iap]), int(lch[ia])
                    s = (1 if sgnq == 1 else (-1) ** (l + lp)) * (1 if sgni == 1 or (l - lp) % 2 else (-1) ** ((l - lp) // 2))
                    kk = (int(a2[0, iap]), int(a2[0, ia]))
                    st = stats.setdefault(kk, [0.0, 0.0])
                    st[0] = max(st[0], np.abs(ours - s * x).max())
                    st[1] = max(st[1], np.abs(x).max())

    def name(ic):
        """Spectroscopic name (2s+1)l_j of the pair channel ic."""
        return f'{2 * c2[1, ic] + 1}{"SPDFGHIK"[c2[0, ic]]}{c2[2, ic]}'

    print('   best variant, largest deviations by pair-channel combination (channel\' channel: max deviation / largest file element):')
    for (a, b), st in sorted(stats.items(), key=lambda kv: -kv[1][0])[:12]:
        print(f'     {name(a - 1):4s} {name(b - 1):4s}   {st[0]:.3e} / {st[1]:.4f}')
    rel = sorted((st[0] / st[1] for st in stats.values() if st[1] > 1e-3), reverse=True)
    if rel:
        print(f'   relative deviation (max deviation / largest element) over {len(rel)} combinations '
              f'with elements > 1e-3: max {rel[0]:.3e}, median {rel[len(rel) // 2]:.3e}')
    return order[0][1][0]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('dens')
    ap.add_argument('onebody')
    ap.add_argument('twobody')
    ap.add_argument('--label', default='')
    a = ap.parse_args()
    d = read_dens(a.dens)
    print(f'{a.label}  ours: 2M_T={d["twoMT"]}, j12 <= {d["jdens"]}, alpha_2 = {d["na2"]}, p12 points {d["np"]}')
    if a.onebody != '-':
        compare_1N(d, a.onebody)
    if a.twobody != '-' and d['r2'] is not None:
        compare_2N(d, a.twobody)
