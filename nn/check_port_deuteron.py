"""
check_port_deuteron.py -- effect of the port's own numerics (64 Gauss-Legendre points in the angle,
200-point spline of the long-range functions) on the deuteron energy.

The unmodified port computes the 3S1-3D1 matrix on a 108-point mesh (pure Python, a few minutes);
smsnn.SMS computes the same matrix with its own angular integration and spline.  Both with the
port's constants, both with the paper's constants (set as module globals; the port file is unchanged).

Run:  python3 check_port_deuteron.py > logs/check_port_deuteron.log
"""
import contextlib, io, sys, time
import numpy as np
from math import pi, sqrt
import smsnn, nnscatt
from smsnn import SMS, HBARC, MN

def eig(V, p, w, hb2m):
    N = p.size
    sw = np.concatenate([np.sqrt(w) * p] * 2)
    H = V * sw[:, None] * sw[None, :]
    H = 0.5 * (H + H.T)
    H[np.diag_indices(2 * N)] += hb2m * np.concatenate([p**2, p**2])
    return np.linalg.eigvalsh(H)[0]

edges = [0.0, 0.1, 0.3, 0.7, 1.5, 3.0, 6.0, 12.0, 24.0, 48.0]
p, w = nnscatt.panel_mesh(edges, 12)
N = p.size
print("check_port_deuteron.py", time.strftime("%Y-%m-%d %H:%M:%S"), " mesh points:", N)
for lam in (450, 500):
    for const in ("port", "paper"):
        m = smsnn.set_port_constants(const)
        import port.constants as pc
        hbarc = pc.hbar_c
        mN = m.Mn_GeV * 1e3
        with contextlib.redirect_stdout(io.StringIO()):
            P = m.SMSChiralPotential(5, "np", {450: 2, 500: 3}[lam])
            t0 = time.time()
            spec, cont = P.get_chiral_potential(p, 1)
        tport = time.time() - t0
        unit = hbarc**3 * 1e-6 * 2 / pi
        l = smsnn.np_lecs(lam)
        s, c = spec[1] * unit, cont[1] * unit
        Vport = np.block([[s[2] + l["Ct_3S1"] * c[4] + l["C_3S1"] * c[5] + l["D_3S1"] * c[6],
                           s[3] + l["C_e1"] * c[7] + l["D_e1"] * c[8]],
                          [s[4] + l["C_e1"] * c[9] + l["D_e1"] * c[10], s[5] + l["D_3D1"] * c[11]]])
        S = SMS(lam, constants=const, hbarc=hbarc)
        Vown = S.block((1, 1, 0, 2, 0, 2), 0, p)
        hb2m = hbarc**2 / mN
        Ep, Eo = eig(Vport, p, w, hb2m), eig(Vown, p, w, hb2m)
        B = lambda E: 2 * mN - 2 * sqrt(mN**2 + mN * E)
        print("Lambda=%d constants=%-5s  port: E=%.7f B_rel=%.7f | smsnn: E=%.7f B_rel=%.7f | E(port)-E(smsnn) = %+.2e MeV"
              "  max|dV|/max|V| = %.1e  asym(port) = %.1e  (port call %.0f s)"
              % (lam, const, Ep, B(Ep), Eo, B(Eo), Ep - Eo, np.max(np.abs(Vport - Vown)) / np.max(np.abs(Vown)),
                 np.max(np.abs(Vport - Vport.T)) / np.max(np.abs(Vport)), tport), flush=True)
print("done", time.strftime("%H:%M:%S"))
