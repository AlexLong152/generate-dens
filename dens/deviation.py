#!/usr/bin/env python3
# |downloaded - ours| / G, with G = the largest absolute value in the whole density (downloaded or ours):
# maximum, rms, numbers of values above thresholds, percentiles.  Read-only.
#
#   deviation.py OURS.bin DOWNLOADED_1N [DOWNLOADED_2N]
#   deviation.py --bin A.bin B.bin                 two files in the layout of he3dens (e.g. gen. classic, gen. inductive)
#
# OURS.bin: density file in the layout of he3dens (construct --out).  The kinematics of the files are printed first;
# they have to agree for the comparison to mean anything.
import sys, os, numpy as np, hdf5plugin, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare
TH = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)

def two_bin(fa, fb):
    a = compare.read_dens(fa); b = compare.read_dens(fb)
    assert np.array_equal(a['a2'], b['a2']) and np.array_equal(a['c2'], b['c2']) and np.allclose(a['pg'], b['pg'], rtol=0, atol=1e-13)
    print(f'A = {fa}\nB = {fb}')
    print(f'kinematics: A omega {a["om"] * 197.327:.4f} MeV, theta {np.degrees(a["th"]):.4f} deg; B omega {b["om"] * 197.327:.4f} MeV, theta {np.degrees(b["th"]):.4f} deg')
    for k, lab in (('r1', 'rho_1, K=0'), ('r1k', 'rho_1, K=1')):
        if a[k] is None or b[k] is None: continue
        d = np.abs(a[k] - b[k]).ravel(); G = max(np.abs(a[k]).max(), np.abs(b[k]).max())
        print(f'{lab}: {d.size} values, G = {G:.6g}, max |A - B| / G = {d.max() / G:.3e}, rms = {np.sqrt((d * d).mean()) / G:.3e}, '
              + ', '.join(f'>{t:g}: {int((d > t * G).sum())}' for t in TH))
    if a['r2'] is None or b['r2'] is None: return
    A = a['r2']; B = b['r2']; npp = len(a['pg']); c = a['a2'][0] - 1; mt = a['a2'][2]; m12 = a['a2'][1]; na2 = len(c)
    l12, s12, j12, t12 = a['c2']; w = a['wpg'] * a['pg']**2
    G = max(float(np.abs(A).max()), float(np.abs(B).max()))
    n = 0; dmax = 0.0; ssq = 0.0; cnt = np.zeros(len(TH), np.int64); where = None
    edges = np.array([0.0] + [10.0**e for e in range(-12, 1)]); hist = np.zeros(len(edges) - 1, np.int64)
    same = (mt[:, None] == mt[None, :])
    for iMp in range(2):
        for iM in range(2):
            for ia in range(na2):
                cols = np.nonzero(same[ia])[0]
                blk = np.abs(A[ia * npp:(ia + 1) * npp, :, iMp, iM] - B[ia * npp:(ia + 1) * npp, :, iMp, iM]).reshape(npp, na2, npp)[:, cols, :]
                n += blk.size; ssq += float((blk * blk).sum()); cnt += [int((blk > t * G).sum()) for t in TH]
                hist += np.histogram(blk.ravel() / G, bins=edges)[0]
                if blk.max() > dmax:
                    dmax = float(blk.max()); i, j, k = np.unravel_index(int(blk.argmax()), blk.shape); where = (ia, i, int(cols[j]), k, iMp, iM)
    print(f"rho_2: {n} values (equal mt12), largest |value| A {np.abs(A).max():.6f}, B {np.abs(B).max():.6f}; max |A - B| / G = {dmax / G:.3e}, "
          f"rms = {np.sqrt(ssq / n) / G:.3e}, " + ', '.join(f'>{t:g}: {int(x)} ({100.0 * x / n:.3g}%)' for t, x in zip(TH, cnt)))
    cum = np.cumsum(hist) / n
    print('   ' + ', '.join(f'{100 * q:g}% below {edges[int(np.searchsorted(cum, q)) + 1]:.0e}' for q in (0.5, 0.9, 0.99, 0.999, 0.9999)))
    ch = lambda ia: f"{2 * s12[c[ia]] + 1}{'SPDFGHIKLMNO'[l12[c[ia]]]}{j12[c[ia]]} (t {t12[c[ia]]}, 2m {m12[ia]}, 2mt {mt[ia]})"
    ia, i, ib, k, iMp, iM = where
    print(f"   largest difference: outgoing {ch(ia)} p12 = {a['pg'][i]:.4f}, incoming {ch(ib)} p12 = {a['pg'][k]:.4f} fm^-1, M' = {1 - 2 * iMp}/2, M = {1 - 2 * iM}/2: "
          f"A {A[ia * npp + i, ib * npp + k, iMp, iM]:.6f}, B {B[ia * npp + i, ib * npp + k, iMp, iM]:.6f}")
    for lab, R in (('A', A), ('B', B)):
        f2 = {}
        for iM in range(2):
            for ia in range(na2):
                f2[int(mt[ia])] = f2.get(int(mt[ia]), 0.0) + 0.5 * float(np.sum(w * np.diag(R[ia * npp:(ia + 1) * npp, ia * npp:(ia + 1) * npp, iM, iM])))
        print(f'   {lab}: diagonal sums / (2J+1) by 2 mt12: ' + ', '.join(f'{k:+d}: {v:.8f}' for k, v in sorted(f2.items())) + f';  total {sum(f2.values()):.8f}')
    # Frobenius norm with the integration weights (norm of the paper, step 5 of the test procedure)
    sw = np.sqrt(np.tile(w, na2)); num = 0.0; den = 0.0
    for iMp in range(2):
        for iM in range(2):
            Aw = A[:, :, iMp, iM] * sw[:, None]; Aw *= sw[None, :]
            Bw = B[:, :, iMp, iM] * sw[:, None]; Bw *= sw[None, :]
            num += float(((Aw - Bw)**2).sum()); den += float((Aw**2).sum())
    print(f'   weighted norm ||A - B|| / ||A|| = {np.sqrt(num / den):.3e}')

if sys.argv[1] == '--bin':
    two_bin(sys.argv[2], sys.argv[3]); sys.exit()
F1 = sys.argv[2]; F2 = sys.argv[3] if len(sys.argv) > 3 else None
d0 = compare.read_dens(sys.argv[1])
r1 = dict(r1=d0['r1'], r1k=d0['r1k'])
r2 = dict(r2=d0['r2'], chan=d0['a2'][0] - 1, twom12=d0['a2'][1], twomt12=d0['a2'][2], l12=d0['c2'][0], s12=d0['c2'][1], j12=d0['c2'][2], t12=d0['c2'][3])
TH = (1e-4, 1e-5, 1e-6, 1e-7, 1e-8)        # thresholds for the comparison with the downloaded files
def line(label, n, G, dmax, ssq, cnt):
    print(f'{label}: {n} values, G = {G:.6g}, max = {dmax / G:.3e}, rms = {np.sqrt(ssq / n) / G:.3e}, '
          + ', '.join(f'>{t:g}: {c} ({100.0 * c / n:.3g}%)' for t, c in zip(TH, cnt)), flush=True)
ix, rho, kin = compare.read1N(F1)
print(f'kinematics: ours omega {d0["om"] * 197.327:.4f} MeV, theta {np.degrees(d0["th"]):.4f} deg, |q| {np.linalg.norm(d0["qv"]):.7f} fm^-1; '
      f'downloaded omega {kin[0] * 197.327:.4f} MeV, theta {np.degrees(kin[1]):.4f} deg, q {kin[2]:.7f} fm^-1')
idx = lambda two: (1 - two) // 2
ours = np.array([(r1['r1'][idx(msp), idx(ms), idx(mt), idx(Mp), idx(M)] if K == 0 else r1['r1k'][kap + 1, idx(msp), idx(ms), idx(mt), idx(Mp), idx(M)])
                 for (ms, mt, M, msp, mtp, Mp, kap, K) in ix]).real
for lab, s in (('rho_1, all 128 entries', np.ones(len(rho), bool)), ('rho_1, K=0', ix[:, 7] == 0), ('rho_1, K=1', ix[:, 7] == 1)):
    d = np.abs(ours[s] - rho[s]); G = max(np.abs(ours[s]).max(), np.abs(rho[s]).max())
    line(lab, int(s.sum()), G, d.max(), float((d**2).sum()), [int((d > t * G).sum()) for t in TH])
    print('   median', np.median(d) / G, ' median over entries that are nonzero in either', np.median(d[(np.abs(ours[s]) > 0) | (np.abs(rho[s]) > 0)]) / G)
K1 = ix[:, 7] == 1; d = np.abs(ours[K1] - rho[K1]); G0 = max(np.abs(ours).max(), np.abs(rho).max())
print(f'   K=1 entries divided by G of the whole file ({G0:.6g}): max = {d.max() / G0:.3e}')
if F2 is None: sys.exit()
with h5py.File(F2, 'r') as hf:
    g = hf[[k for k in hf.keys() if k.startswith('RHO')][0]]
    frho = g['RHO'][()]; qn = hf['qn2Nchan'][()]; ri = hf['rhoindx'][()]; p = hf['p12p'][()]
R2 = r2['r2']
G = max(float(np.abs(frho).max()), float(np.abs(R2).max()))
print(f'rho_2: largest |value| downloaded {np.abs(frho).max():.6f}, ours {np.abs(R2).max():.6f}; file blocks {frho.shape}, ours {R2.shape}', flush=True)
key = {tuple(int(v) for v in x): a for a, x in enumerate(qn)}
npp = len(p); c = r2['chan']; na2 = len(c); l12 = r2['l12']; s12 = r2['s12']; j12 = r2['j12']; t12 = r2['t12']; mt12 = r2['twomt12']; m12 = r2['twom12']
fch = lambda ia, twoM: key[(int(l12[c[ia]]), int(s12[c[ia]]), int(j12[c[ia]]), int(t12[c[ia]]), int(mt12[ia]) // 2, int(m12[ia]) // 2, twoM)]
n = 0; dmax = 0.0; ssq = 0.0; cnt = np.zeros(len(TH), np.int64); used = set(); nours_only = 0; dmax_ours_only = 0.0
edges = np.array([0.0] + [10.0**e for e in range(-12, 1)]); hist = np.zeros(len(edges) - 1, np.int64)
for iMp, tMp in enumerate((1, -1)):
    for iM, tM in enumerate((1, -1)):
        for iap in range(na2):
            for ia in range(na2):
                if mt12[iap] != mt12[ia]: continue
                blk = R2[iap * npp:(iap + 1) * npp, ia * npp:(ia + 1) * npp, iMp, iM]
                k = ri[fch(ia, tM), fch(iap, tMp)]
                if k == 0:                       # not stored in the file: counts as zero there
                    d = np.abs(blk); nours_only += 1; dmax_ours_only = max(dmax_ours_only, float(d.max()))
                else:
                    d = np.abs(blk - frho[k - 1].T); used.add(int(k))
                n += d.size; dmax = max(dmax, float(d.max())); ssq += float((d * d).sum())
                cnt += [int((d > t * G).sum()) for t in TH]
                hist += np.histogram(d.ravel() / G, bins=edges)[0]
line('rho_2, all (alpha_2 p12, alpha_2\' p12\', M\', M) with equal mt12', n, G, dmax, ssq, cnt)
print(f'   blocks of ours without a block in the file: {nours_only} (largest |ours| there {dmax_ours_only:.3e}); file blocks used {len(used)} of {frho.shape[0]}')
cum = np.cumsum(hist) / n
for q in (0.5, 0.9, 0.99, 0.999, 0.9999):
    i = int(np.searchsorted(cum, q)); print(f'   {100 * q:g}% of the values are below {edges[i + 1]:.0e}')
