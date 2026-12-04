"""
check_port_1s0.py -- np 1S0 scattering length and effective range with the matrix elements of the
unmodified port (its own numerics: 64 Gauss-Legendre points in the angle, 200-point spline) against
smsnn.SMS, same mesh, same constants (those of the paper).  Shows how much of the difference between
this work and the numbers printed in the paper can come from the numerics of the matrix elements.

Run:  python3 check_port_1s0.py > logs/check_port_1s0.log
"""
import contextlib
import io
import time
from math import pi

import numpy as np

import nnscatt
import paper_tables as PT
import smsnn
from nnscatt import kmatrix_onshell, khat
from smsnn import SMS

print("check_port_1s0.py", time.strftime("%Y-%m-%d %H:%M:%S"))
edges = nnscatt.DEFAULT_EDGES
p, w = nnscatt.panel_mesh(edges, 12)
N = p.size
ks = np.linspace(0.01, 0.12, 12)
BLK = (0, 0, 1, 1, 0, -1)


def ere(V):
    """V on the nodes (p_1..p_N, k_1..k_12)."""
    y = []
    for i, k in enumerate(ks):
        idx = np.concatenate([np.arange(N), [N + i]])
        Kon = kmatrix_onshell(V[np.ix_(idx, idx)], p, w, k, m_MeV, 1, float(edges[-1]))
        y.append(k / khat(Kon, k, m_MeV)[0, 0])
    c = np.polynomial.polynomial.polyfit(ks**2, np.array(y), 3)
    return -1.0 / c[0], 2.0 * c[1]


for lam in (450, 500):
    m = smsnn.set_port_constants("paper")
    import port.constants as pc
    m_MeV = m.Mn_GeV * 1e3
    nodes = np.concatenate([p, ks])
    t0 = time.time()
    with contextlib.redirect_stdout(io.StringIO()):
        P = m.SMSChiralPotential(5, "np", {450: 2, 500: 3}[lam])
        spec, cont = P.get_chiral_potential(nodes, 0)
    unit = pc.hbar_c**3 * 1e-6 * 2 / pi
    l = smsnn.np_lecs(lam)
    Vport = unit * (spec[0, 0] + l["Ct_1S0"] * cont[0, 0] + l["C_1S0"] * cont[0, 1] + l["D_1S0"] * cont[0, 2])
    S = SMS(lam, hbarc=pc.hbar_c)      # same hbar c as the port in the conversion of the momenta
    Vown = S.block(BLK, 0, nodes)
    ap, rp = ere(Vport)
    ao, ro = ere(Vown)
    e = PT.ERE[lam]
    print("Lambda = %d: np 1S0  port numerics: a = %.4f, r = %.4f | smsnn: a = %.4f, r = %.4f | paper: a = %.3f, r = %.3f fm"
          "   max|dV|/max|V| = %.1e  (%.0f s)" % (lam, ap, rp, ao, ro, e["a_np"], e["r_np"],
                                                  np.max(np.abs(Vport - Vown)) / np.max(np.abs(Vown)), time.time() - t0), flush=True)
# the port's own constants (more digits of the masses, M_pi = (M_pi0 + 2 M_pi+-)/3), smsnn numerics
for lam in (450, 500):
    m = smsnn.set_port_constants("port")
    m_MeV = m.Mn_GeV * 1e3
    S = SMS(lam, constants="port")
    ao, ro = ere(S.block(BLK, 0, np.concatenate([p, ks])))
    e = PT.ERE[lam]
    print("Lambda = %d: np 1S0  constants of the port (smsnn numerics): a = %.4f, r = %.4f | paper: a = %.3f, r = %.3f fm"
          % (lam, ao, ro, e["a_np"], e["r_np"]), flush=True)
print("done", time.strftime("%H:%M:%S"))
