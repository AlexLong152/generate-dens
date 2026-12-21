"""Readers for the amplitude files of this directory, and the conversion of a wave-function file to HDF5.
  python phi_io.py pack WFFILE OUT.h5 NUCLEUS SET
"""
import sys
import numpy as np


def read_wf(fn):
    """Wave-function file of the Faddeev solver (SPEC Sec. 4)."""
    with open(fn, 'rb') as f:
        twoMT, npp, nq, nch = (int(v) for v in np.fromfile(f, '<i4', 4))
        E, ekin, evnn, ev3n = np.fromfile(f, '<f8', 4)
        p = np.fromfile(f, '<f8', npp)
        wp = np.fromfile(f, '<f8', npp)
        q = np.fromfile(f, '<f8', nq)
        wq = np.fromfile(f, '<f8', nq)
        l, s, j, t, lam, twoI, twoT = (np.fromfile(f, '<i4', nch) for _ in range(7))
        psi = np.fromfile(f, '<f8', npp * nq * nch).reshape((npp, nq, nch), order='F')
        assert f.read(1) == b''
    return dict(twoMT=twoMT, E=E, ekin=ekin, evnn=evnn, ev3n=ev3n, p12=p, w12=wp, p3=q, w3=wq, l12=l, s12=s, j12=j, t12=t,
                l3=lam, twoj3=twoI, twoT=twoT, psi=psi)


def read_phi3(fn):
    """Reads a Phi file (HDF5): all datasets and attributes in one dictionary."""
    import h5py
    with h5py.File(fn, 'r') as hf:
        d = {k: hf[k][()] for k in hf.keys()}
        d.update({k: v for k, v in hf.attrs.items()})
    return d


def read_phi2(fn, shells=None):
    """Phi_2 file. Returns the header and a memory map th[ip3, M, ms3, angle, p12, alpha_2]
    (M and ms3: index 0 = +1/2, 1 = -1/2).  th is Phi_2(p12 alpha_2 | p3 vector, ms3, mt3 = M_T - mt12; M)."""
    with open(fn, 'rb') as f:
        twoMT, npp, na2, nc2, np3, nang = (int(v) for v in np.fromfile(f, '<i4', 6))
        p12 = np.fromfile(f, '<f8', npp)
        w12 = np.fromfile(f, '<f8', npp)
        p3 = np.fromfile(f, '<f8', np3)
        w3 = np.fromfile(f, '<f8', np3)
        adir = np.fromfile(f, '<f8', 3 * nang).reshape((3, nang), order='F')
        aw = np.fromfile(f, '<f8', nang)
        c2 = np.fromfile(f, '<i4', 4 * nc2).reshape((4, nc2))
        a2 = np.fromfile(f, '<i4', 3 * na2).reshape((3, na2))
        off = f.tell()
    th = np.memmap(fn, dtype='<c16', mode='r', offset=off, shape=(np3, 2, 2, nang, npp, na2))
    return dict(twoMT=twoMT, p12=p12, w12=w12, p3=p3, w3=w3, dir=adir.T, wang=aw, l12=c2[0], s12=c2[1], j12=c2[2], t12=c2[3],
                chan=a2[0] - 1, twom12=a2[1], twomt12=a2[2], th=th)


if __name__ == '__main__' and sys.argv[1] == 'pack':
    import h5py
    w = read_wf(sys.argv[2])
    with h5py.File(sys.argv[3], 'w') as hf:
        for k in ('p12', 'w12', 'p3', 'w3', 'l12', 's12', 'j12', 't12', 'l3', 'twoj3', 'twoT'):
            hf[k] = w[k]
        hf.create_dataset('psi', data=np.ascontiguousarray(w['psi'].transpose(2, 0, 1)))        # (channel, p12, p3)
        hf.attrs['nucleus'] = sys.argv[4]
        hf.attrs['set'] = sys.argv[5]
        hf.attrs['twoMT'] = w['twoMT']
        hf.attrs['E_MeV'] = w['E']
        hf.attrs['T_MeV'] = w['ekin']
        hf.attrs['VNN_MeV'] = w['evnn']
        hf.attrs['V3N_MeV'] = w['ev3n']
        wt = np.einsum('p,q->pq', w['w12'] * w['p12']**2, w['w3'] * w['p3']**2)
        hf.attrs['norm'] = float(np.einsum('pqc,pqc,pq->', w['psi'], w['psi'], wt))
        hf.attrs['description'] = ('psi[alpha, i, k] = <p12_i p3_k alpha | Psi>, alpha = [(l12 s12) j12, (l3 1/2) j3] J = 1/2, (t12 1/2) T; '
                                   'pair (1,2), spectator 3; real, no factor i^l; sum_alpha int p12^2 dp12 p3^2 dp3 psi^2 = norm; momenta in fm^-1')
    print(sys.argv[3], ' E =', w['E'], ' channels', len(w['l12']), ' norm', float(np.einsum('pqc,pqc,pq->', w['psi'], w['psi'], wt)))
