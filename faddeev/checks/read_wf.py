"""Reads a wave-function file of SPEC Sec. 4 and prints its header, the channel table and
   sum_alpha int dp p^2 int dq q^2 Psi_alpha(p, q)^2 (total, per T, per pair j).
   Usage: python read_wf.py file.wf [--channels]"""
import sys
import numpy as np

def read_wf(fname):
    with open(fname, 'rb') as f:
        twoMT, n_p, n_q, nch = np.fromfile(f, '<i4', 4)
        e, ekin, evnn, ev3n = np.fromfile(f, '<f8', 4)
        p = np.fromfile(f, '<f8', n_p); wp = np.fromfile(f, '<f8', n_p)
        q = np.fromfile(f, '<f8', n_q); wq = np.fromfile(f, '<f8', n_q)
        tab = np.fromfile(f, '<i4', 7 * nch).reshape(7, nch)      # l, s, j, t, lam, 2I, 2T
        psi = np.fromfile(f, '<f8', n_p * n_q * nch).reshape((n_p, n_q, nch), order='F')
        rest = f.read()
    assert len(rest) == 0, 'unexpected trailing bytes'
    return dict(twoMT=twoMT, e=e, ekin=ekin, evnn=evnn, ev3n=ev3n, p=p, wp=wp, q=q, wq=wq, tab=tab, psi=psi)

if __name__ == '__main__':
    d = read_wf(sys.argv[1])
    psi, tab = d['psi'], d['tab']
    print(f"2M_T = {d['twoMT']}, np = {len(d['p'])}, nq = {len(d['q'])}, nch = {tab.shape[1]}")
    print(f"E = {d['e']:.7f}, <T> = {d['ekin']:.6f}, <V_NN> = {d['evnn']:.6f}, <V_3N> = {d['ev3n']:.6f} MeV")
    print(f"p: {d['p'][0]:.6e} ... {d['p'][-1]:.6f} fm^-1, q: {d['q'][0]:.6e} ... {d['q'][-1]:.6f} fm^-1")
    w = (d['wp'] * d['p']**2)[:, None] * (d['wq'] * d['q']**2)[None, :]
    nrm = np.einsum('pq,pqc->c', w, psi**2)
    print(f"norm = {nrm.sum():.9f};  T=1/2: {nrm[tab[6] == 1].sum():.9f},  T=3/2: {nrm[tab[6] == 3].sum():.3e}")
    print("norm per pair j:", ", ".join(f"j={j}: {nrm[tab[2] == j].sum():.6f}" for j in sorted(set(tab[2]))))
    pauli = np.all((tab[0] + tab[1] + tab[3]) % 2 == 1); parity = np.all((tab[0] + tab[4]) % 2 == 0)
    print(f"Pauli (-1)^(l+s+t) = -1 in all channels: {pauli};  parity (-1)^(l+lam) = +1: {parity}")
    if '--channels' in sys.argv:
        print("  ch   l   s   j   t lam  2I  2T        norm")
        for k in range(tab.shape[1]):
            print(f"{k + 1:4d}" + "".join(f"{v:4d}" for v in tab[:, k]) + f"  {nrm[k]:.3e}")
