"""Reader of OUT_rhoq_n<n>.bin (phi3_dens, qmom = .true.): moments C_p of the reduced densities R^{K L k}_{T_s}(a', a; q)
   = exp(-Y) s^L sum_p Y^p C_p,  s = q * scale,  Y = s^2/4  (definitions: src/rhoq.f90)."""
import numpy as np


def read_rhoq(fn):
    """Reads a file of the moments of rho_n(q) (phi3_dens, rho3_export): header, channels, blocks of coefficients."""
    with open(fn, "rb") as f:
        h = np.fromfile(f, "<i4", 11)
        assert h[0] in (27183, 27184)          # 27184: between the natural states of rho3_export (d = number of states)
        A, n, twoJ, par, twoT, twoMT, ntot, nch, nb = (int(x) for x in h[2:])
        omega, b, scale, e0 = np.fromfile(f, "<f8", 4)
        chans = [tuple(int(x) for x in np.fromfile(f, "<i4", 4)) for _ in range(nch)]   # twoJ par twoT d
        blocks = {}
        for _ in range(nb):
            cb, ck, K, L, k, twoTs, npm = (int(x) for x in np.fromfile(f, "<i4", 7))
            db, dk = chans[cb - 1][3], chans[ck - 1][3]
            c = np.fromfile(f, "<f8", db * dk * npm).reshape(npm, dk, db).transpose(2, 1, 0)
            blocks[(cb, ck, K, L, k, twoTs)] = c
        assert f.read(1) == b""
    return dict(A=A, n=n, twoJ=twoJ, par=par, twoT=twoT, twoMT=twoMT, ntot=ntot, omega=omega, b=b, scale=scale, E=e0,
                chans=chans, blocks=blocks)


def evaluate(r, key, q):
    """The block key at the momentum transfer q: exp(-y) s^L sum_p c_p y^p with s = q scale, y = s^2 / 4."""
    c = r["blocks"][key]
    s = q * r["scale"]
    y = s * s / 4
    return np.exp(-y) * s ** key[3] * sum(c[:, :, p] * y ** p for p in range(c.shape[2]))
