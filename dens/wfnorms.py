# Norm of a wave-function file (SPEC Sec. 4) by pair channel (l s j t) and mt12.
import numpy as np
from sympy.physics.quantum.cg import CG
from sympy import Rational as R
def read_wf(fn):
    with open(fn, 'rb') as f:
        twoMT, npp, nq, nch = np.fromfile(f, '<i4', 4)
        E, ekin, evnn, ev3n = np.fromfile(f, '<f8', 4)
        p = np.fromfile(f, '<f8', npp); wp = np.fromfile(f, '<f8', npp); q = np.fromfile(f, '<f8', nq); wq = np.fromfile(f, '<f8', nq)
        l, s, j, t, lam, twoI, twoT = (np.fromfile(f, '<i4', nch) for _ in range(7))
        psi = np.fromfile(f, '<f8', npp * nq * nch).reshape((npp, nq, nch), order='F')
    return dict(twoMT=int(twoMT), E=E, p=p, wp=wp, q=q, wq=wq, l=l, s=s, j=j, t=t, lam=lam, twoI=twoI, twoT=twoT, psi=psi)
def channel_density(w):
    """dict (l, s, j, t, mt12) -> density in p12 (array over the p mesh); its integral with wp p^2 is the norm."""
    twoMT = w['twoMT']; out = {}
    cgf = lambda tt, mt, T2: float(CG(tt, mt, R(1, 2), R(twoMT, 2) - mt, R(T2, 2), R(twoMT, 2)).doit())
    n = len(w['l'])
    for k in range(n):
        for k2 in range(n):
            if any(w[x][k] != w[x][k2] for x in ('l', 's', 'j', 't', 'lam', 'twoI')): continue
            dens = np.einsum('pq,pq,q->p', w['psi'][:, :, k], w['psi'][:, :, k2], w['wq'] * w['q']**2)
            for mt in range(-w['t'][k], w['t'][k] + 1):
                if abs(2 * mt - twoMT) != 1: continue
                c = cgf(int(w['t'][k]), mt, int(w['twoT'][k])) * cgf(int(w['t'][k]), mt, int(w['twoT'][k2]))
                key = (int(w['l'][k]), int(w['s'][k]), int(w['j'][k]), int(w['t'][k]), mt)
                out[key] = out.get(key, 0) + c * dens
    return out
def channel_norms(w):
    wt = w['wp'] * w['p']**2
    return {k: float(wt @ v) for k, v in channel_density(w).items()}
name = lambda k: f'{2 * k[1] + 1}{"SPDFGHIKL"[k[0]]}{k[2]} t={k[3]} mt={k[4]:+d}'
