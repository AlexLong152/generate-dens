# Norm of the wave function by pair channel (l s j t) and mt12: wave-function file against the diagonal of a
# two-nucleon density file at q = 0.   python channel_norms.py WFFILE TWOBODYFILE [--show N]
import sys, numpy as np, argparse
from math import sqrt
from sympy.physics.quantum.cg import CG
from sympy import Rational as R
ap = argparse.ArgumentParser(); ap.add_argument('wf'); ap.add_argument('f2'); ap.add_argument('--show', type=int, default=30)
a = ap.parse_args()
with open(a.wf, 'rb') as f:
    twoMT, npp, nq, nch = np.fromfile(f, '<i4', 4)
    E, ekin, evnn, ev3n = np.fromfile(f, '<f8', 4)
    p = np.fromfile(f, '<f8', npp); wp = np.fromfile(f, '<f8', npp); q = np.fromfile(f, '<f8', nq); wq = np.fromfile(f, '<f8', nq)
    l, s, j, t, lam, twoI, twoT = (np.fromfile(f, '<i4', nch) for _ in range(7))
    psi = np.fromfile(f, '<f8', npp * nq * nch).reshape((npp, nq, nch), order='F')
cgf = lambda tt, mt, T2: float(CG(tt, mt, R(1, 2), R(twoMT, 2) - mt, R(T2, 2), R(twoMT, 2)).doit())
ours = {}
for k in range(nch):
    for k2 in range(nch):
        if (l[k], s[k], j[k], t[k], lam[k], twoI[k]) != (l[k2], s[k2], j[k2], t[k2], lam[k2], twoI[k2]): continue
        dens = np.einsum('pq,pq,q->p', psi[:, :, k], psi[:, :, k2], wq * q * q)
        for mt in range(-t[k], t[k] + 1):
            if abs(2 * mt - twoMT) != 1: continue
            c = cgf(int(t[k]), mt, int(twoT[k])) * cgf(int(t[k]), mt, int(twoT[k2]))
            key = (int(l[k]), int(s[k]), int(j[k]), int(t[k]), mt)
            ours[key] = ours.get(key, 0) + c * dens
import hdf5plugin, h5py
with h5py.File(a.f2, 'r') as hf:
    g = hf[[k for k in hf.keys() if k.startswith('RHO')][0]]
    rho = g['RHO'][()]; qn = hf['qn2Nchan'][()]; ri = hf['rhoindx'][()]; pf = hf['p12p'][()]; wf = hf['p12w'][()]
    print('file: q =', float(g['qval'][()]), ' RHO dtype', g['RHO'].dtype, ' channels', len(qn), ' mesh', len(pf), ' max |p - p_ours|', np.abs(pf - p).max())
ref = {}
for ia, x in enumerate(qn):
    ll, ss, jj, tt, mt, m, twoM = (int(v) for v in x)
    k = ri[ia, ia]
    if k == 0: continue
    key = (ll, ss, jj, tt, mt)
    ref[key] = ref.get(key, 0) + 0.5 * np.diag(rho[k - 1])
wt = wp * p * p
name = lambda k: f'{2 * k[1] + 1}{"SPDFGHIKL"[k[0]]}{k[2]} t={k[3]} mt={k[4]:+d}'
rows = []
for key in sorted(set(ours) | set(ref), key=lambda k: (k[2], k[0], k[1], k[4])):
    o = ours.get(key, np.zeros(npp)); r = ref.get(key, np.zeros(npp))
    rows.append((key, float(wt @ o), float(wt @ r), float(np.abs(o - r).max()), float(np.abs(r).max()), int(np.abs(o - r).argmax())))
print(f'total norm: ours {sum(x[1] for x in rows):.7f}   file {sum(x[2] for x in rows):.7f}   difference {sum(x[1] - x[2] for x in rows):+.2e}')
for mt in (0, 1, -1):
    sel = [x for x in rows if x[0][4] == mt]
    if sel: print(f'  mt12 = {mt:+d}: ours {sum(x[1] for x in sel):.7f}   file {sum(x[2] for x in sel):.7f}   difference {sum(x[1] - x[2] for x in sel):+.2e}')
for jj in range(0, 7):
    sel = [x for x in rows if x[0][2] == jj]
    if sel: print(f'  j12 = {jj}: ours {sum(x[1] for x in sel):.7f}   file {sum(x[2] for x in sel):.7f}   difference {sum(x[1] - x[2] for x in sel):+.2e}')
print(' channel            norm ours     norm file    ours-file   | max pointwise |ours-file| of the p12 density / its max (at p12)')
for key, o, r, dm, rm, im in sorted(rows, key=lambda x: -abs(x[1] - x[2]))[:a.show]:
    print(f'  {name(key):18s} {o:.7f}   {r:.7f}   {o - r:+.2e}   |  {dm:.2e} / {rm:.3e}   ({p[im]:.3f})')
