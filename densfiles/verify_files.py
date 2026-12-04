# Verify the 3He density files at 132 MeV: normalisation sums against the index (f1b*, f2b*), completeness of the spin
# projections, and the reflection symmetry (xz-plane) relating (M', M) to (-M', -M).  Read-only on the density folder.
import glob, re, os, sys, io, contextlib
import numpy as np, pandas as pd, hdf5plugin, h5py
from nucdens import access
idx = {r['hashname']: r for _, r in pd.read_pickle('db/rows_132MeV_3He.pkl').iterrows()}
base = (os.environ.get('DENSITIES_ROOT') or os.path.normpath(os.path.join(os.path.dirname(os.path.realpath(__file__)), '../..'))) + '/densities-3He/'
done = set(); allok = True
class read1N:
    """One-nucleon density file (ASCII namelists in either dialect, followed by the kinematics and the values)."""
    def __init__(self, fn):
        import f90nml
        nml = f90nml.read(fn)
        n = nml['book1ndim']['maxrho1bindex']
        self.rho1bindx = np.array(nml['book1ndata']['rho1bindx']).reshape(n, 8)
        lines = open(fn).read().splitlines()
        i = next(k for k, x in enumerate(lines) if 'book1ndata' in x.lower())
        j = next(k for k in range(i, len(lines)) if lines[k].strip().endswith('/'))
        tok = np.array(' '.join(lines[j + 1:]).split(), dtype=float)
        assert len(tok) == 4 + n, (len(tok), n)
        self.omval, self.thetaval, self.qval, self.thetaqval = tok[:4]; self.rho1b = tok[4:]
def flag(ok): 
    global allok; allok = allok and ok; return 'ok' if ok else 'FAIL'
print('ONE-NUCLEON FILES')
for f in sorted(glob.glob(base + '1Ndensities/132MeV/**/*.h5', recursive=True)):
    h = re.search(r'denshash=([0-9a-f]+)', f).group(1)
    if h in done: continue
    done.add(h); r = idx[h]
    d = read1N(f)
    ix = d.rho1bindx; rho = d.rho1b
    ms, mt, M, msp, mtp, Mp, k, K = ix.T
    sel = (K == 0) & (k == 0) & (ms == msp) & (mt == mtp) & (M == Mp)
    fp = rho[sel & (mt == 1)].sum() / 2; fn = rho[sel & (mt == -1)].sum() / 2      # index values carry 1/(2J+1)
    # completeness: every (ms, ms', M, M') for each mt, K = 0 and K = 1 with kappa = -K..K
    combos = {(a, b, c, e, kk, KK) for a, b, c, e, kk, KK in zip(ms, msp, M, Mp, k, K)}
    spins_ok = set(ms) == {-1, 1} and set(M) == {-1, 1} and set(Mp) == {-1, 1} and set(mt) == {-1, 1} and (mt == mtp).all()
    perM = [rho[sel & (M == m)].sum() for m in (1, -1)]
    # reflection symmetry: rho(-ms',-M'; -ms,-M; K,-kappa) = (-1)^(...) rho(ms',M'; ms,M; K,kappa): test on absolute values and find the sign rule
    table = {(a, b, c, e, g, hh, kk, KK): v for a, b, c, e, g, hh, kk, KK, v in zip(ms, mt, M, msp, mtp, Mp, k, K, rho)}
    dev = 0.0; devsign = 0.0; n = 0
    for (a, b, c, e, g, hh, kk, KK), v in table.items():
        w = table.get((-a, b, -c, -e, g, -hh, -kk, KK))
        if w is None: dev = 9.9; continue
        dev = max(dev, abs(abs(v) - abs(w)))
        s = 1 - 2 * ((int(a - e) // 2 + int(c - hh) // 2 + int(kk)) % 2)        # (-1)^(ms-ms' + M-M' + kappa)
        devsign = max(devsign, abs(v - s * w)); n += 1
    print(f' {h[:8]} L={int(r["LambdaNN"])} th={d.thetaval*180/np.pi:6.2f} q={d.qval:.5f}  entries {len(rho)}  f1bn {fn:.6f} (index {r["f1bn"]:.6f}) f1bp {fp:.6f} (index {r["f1bp"]:.6f}) '
          f'{flag(abs(fn - r["f1bn"]) < 2e-6 and abs(fp - r["f1bp"]) < 2e-6)} | spin projections complete: {flag(spins_ok)} | per M: {perM[0]:.6f} {perM[1]:.6f} | '
          f'|rho| under (M,ms,kappa)->-(M,ms,kappa): {dev:.1e} {flag(dev < 1e-6)}; with sign (-1)^(ms-ms\'+M-M\'+kappa): {devsign:.1e}')
print('TWO-NUCLEON FILES')
for f in sorted(glob.glob(base + '2Ndensities/132MeV/**/*.h5', recursive=True)):
    h = re.search(r'denshash=([0-9a-f]+)', f).group(1)
    if h in done: continue
    done.add(h); r = idx[h]
    with h5py.File(f, 'r') as hf:
        g = hf[[k for k in hf.keys() if k.startswith('RHO')][0]]
        rho = g['RHO'][()]; q = float(g['qval'][()]); th = float(g['thetaval'][()])
        qn = hf['qn2Nchan'][()]; ri = hf['rhoindx'][()]; p = hf['p12p'][()]; w = hf['p12w'][()]
    l, s, j, t, mt, m, M = qn.T; n = len(l); wt = p * p * w
    diag = np.array([np.einsum('ii,i->', rho[ri[a, a] - 1], wt) if ri[a, a] > 0 else 0.0 for a in range(n)])
    f2 = {x: diag[mt == x].sum() / 2 for x in (-1, 0, 1)}
    perM = [diag[M == x].sum() for x in (1, -1)]
    okn = abs(f2[0] - r['f2bnp']) < 3e-6 and abs(f2[1] - r['f2bpp']) < 3e-6 and abs(f2[-1]) < 1e-6
    # reflection partner of each channel
    key = {tuple(x): a for a, x in enumerate(qn.tolist())}
    part = np.array([key[(l[a], s[a], j[a], t[a], mt[a], -m[a], -M[a])] for a in range(n)])
    dev = 0.0; devs = 0.0; big = 0.0; nan = int(np.isnan(rho).sum())
    A, B = np.nonzero(ri > 0)
    step = max(1, len(A) // 6000)
    for a, b in zip(A[::step], B[::step]):
        x = rho[ri[a, b] - 1]; i2 = ri[part[a], part[b]]
        if i2 == 0: dev = 9.9; continue
        y = rho[i2 - 1]
        sg = 1 - 2 * ((int(j[a] - m[a] + j[b] - m[b] + l[a] + l[b]) + int(2 - M[a] - M[b]) // 2) % 2)
        dev = max(dev, np.abs(np.abs(x) - np.abs(y)).max()); devs = max(devs, np.abs(x - sg * y).max()); big = max(big, np.abs(x).max())
    print(f' {h[:8]} L={int(r["LambdaNN"])} th={th*180/np.pi:6.2f} q={q:.5f}  f2bnp {f2[0]:.6f} ({r["f2bnp"]:.6f}) f2bpp {f2[1]:.6f} ({r["f2bpp"]:.6f}) f2bnn {f2[-1]:.1e} {flag(okn)} | '
          f'per M: {perM[0]:.6f} {perM[1]:.6f} | NaN {nan} | max|rho| {big:.3f}; |rho| under m12,M -> -m12,-M: {dev:.1e} {flag(dev < 2e-5)}; with sign rule: {devs:.1e}')
    del rho
print('ALL OK' if allok else 'SOME CHECKS FAILED')
