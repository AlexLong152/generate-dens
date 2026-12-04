"""
check_port_highp.py -- the port's own partial-wave projection (64 Gauss-Legendre points in cos(theta),
200-point spline) at high momenta, against smsnn (integration in the momentum transfer, converged, see
check_convergence.py).  Long-range part, np, diagonal elements p' = p of 1S0, 1P1, 3S1 and <3S1|V|3D1>.

Run:  python3 check_port_highp.py > logs/check_port_highp.log
"""
import contextlib
import io
import time
from math import pi

import numpy as np

import smsnn
from smsnn import SMS

print("check_port_highp.py", time.strftime("%Y-%m-%d %H:%M:%S"))
nodes = np.array([1.0, 3.0, 6.0, 10.0, 15.0, 20.0, 28.0, 34.9])
for lam in (450, 500):
    m = smsnn.set_port_constants("paper")
    import port.constants as pc
    with contextlib.redirect_stdout(io.StringIO()):
        P = m.SMSChiralPotential(5, "np", {450: 2, 500: 3}[lam])
        spec, cont = P.get_chiral_potential(nodes, 1)
    unit = pc.hbar_c**3 * 1e-6 * 2 / pi
    S = SMS(lam, hbarc=pc.hbar_c)
    S2 = SMS(lam, hbarc=pc.hbar_c, n_ang=192, n_spl=0)
    n = nodes.size
    own = {"1S0": S.block((0, 0, 1, 1, 0, -1), 0, nodes, parts=True)[0], "1P1": S.block((1, 0, 0, 1, 1, -1), 0, nodes, parts=True)[0]}
    own2 = {"1S0": S2.block((0, 0, 1, 1, 0, -1), 0, nodes, parts=True)[0], "1P1": S2.block((1, 0, 0, 1, 1, -1), 0, nodes, parts=True)[0]}
    c = S.block((1, 1, 0, 2, 0, 2), 0, nodes, parts=True)[0]
    c2 = S2.block((1, 1, 0, 2, 0, 2), 0, nodes, parts=True)[0]
    own["3S1"], own["<3S1|V|3D1>"] = c[:n, :n], c[:n, n:]
    own2["3S1"], own2["<3S1|V|3D1>"] = c2[:n, :n], c2[:n, n:]
    prt = {"1S0": unit * spec[0, 0], "1P1": unit * spec[1, 0], "3S1": unit * spec[1, 2], "<3S1|V|3D1>": unit * spec[1, 3]}
    print("\nLambda = %d MeV: long-range part, diagonal elements V(p, p) in MeV fm^3; port/smsnn - 1; "
          "last column: smsnn with n_ang = 192 and no spline against the default, largest relative difference" % lam)
    print("  %-12s" % "p (fm^-1)" + "".join("%11.1f" % x for x in nodes))
    for k in ("1S0", "1P1", "3S1", "<3S1|V|3D1>"):
        d = np.diag(own[k])
        print("  %-12s" % k + "".join("%11.3e" % x for x in d))
        print("  %-12s" % "  port" + "".join("%+11.1e" % x for x in np.diag(prt[k]) / d - 1)
              + "   %.1e" % np.max(np.abs(np.diag(own2[k]) / d - 1)))
print("\ndone", time.strftime("%H:%M:%S"))
